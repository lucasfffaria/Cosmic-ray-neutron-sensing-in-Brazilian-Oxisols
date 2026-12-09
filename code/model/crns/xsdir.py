# -*- coding: utf-8 -*-
"""
Reader of the MCNP xsdir and choice of the cross-section tables available
in the local installation (avoids the fatal error "cross-section tables
missing").

Rules:
  * neutrons: for each isotope, the first suffix available in
    PREFERRED_NEUTRON_SUFFIXES at ~293.6 K (ENDF/B-VIII.0 .00c >
    ENDF/B-VII.1 .80c > ...); if the isotope does not exist, the natural
    element (ZZZ000) and, as a last resort, its abundance is added to the
    most abundant isotope available (with a warning);
  * S(alpha,beta): h-h2o.xxt / lwtr.xxt (water) and h-poly / poly
    (polyethylene) at room temperature;
  * photons: ZZZ000.xxp (eprdata14 .14p > mcplib84 .84p > ...).
Without an xsdir (e.g. when the inputs are generated on another computer) a
default mapping compatible with MCNP 6.3 (.00c and lwtr.20t) is used.
"""
import os
import re

from .constants import (ABUNDANCE, KT_293K_MEV, SAB_WATER_PREFIXES,
                         SAB_POLY_PREFIXES, SAB_DEFAULT,
                         PREFERRED_PHOTON_SUFFIXES, PREFERRED_NEUTRON_SUFFIXES,
                         Z)


def xsdir_candidates(datapath_cfg=None, exe=None):
    """List of candidate paths of the xsdir file."""
    cands = []
    dps = []
    if datapath_cfg:
        dps.append(datapath_cfg)
    env = os.environ.get('DATAPATH')
    if env:
        dps.extend([p for p in env.split(os.pathsep) if p])
    if exe:
        b = os.path.dirname(os.path.abspath(exe))
        for rel in ['..', os.path.join('..', '..'), os.path.join('..', '..', '..')]:
            base = os.path.normpath(os.path.join(b, rel))
            dps.extend([os.path.join(base, 'MCNP_DATA'), os.path.join(base, 'data'),
                        os.path.join(base, 'xs'), base])
    for d in ['C:/MCNP/MCNP_DATA', 'C:/MCNP6/MCNP_DATA', 'C:/MCNP/data',
              'C:/Program Files/MCNP/MCNP_DATA', 'C:/LANL/MCNP_DATA',
              'C:/my_mcnp/MCNP_DATA', 'D:/MCNP/MCNP_DATA',
              os.path.expanduser('~/MCNP/MCNP_DATA'),
              os.path.expanduser('~/MCNP_DATA'), '/opt/MCNP/MCNP_DATA']:
        dps.append(d)
    for d in dps:
        if os.path.isfile(d):
            cands.append(d)
            continue
        for name in ['xsdir', 'xsdir_mcnp6.3', 'xsdir_mcnp6.2', 'XSDIR']:
            cands.append(os.path.join(d, name))
    seen, out = set(), []
    for c in cands:
        k = os.path.normcase(os.path.abspath(c))
        if k not in seen:
            seen.add(k)
            out.append(c)
    return out


class Xsdir(object):
    def __init__(self, path=None):
        self.path = path
        self.tables = {}     # name -> temperature (MeV) or None
        self.warnings = []
        self.unavailable = set()   # tables refused by MCNP
        if path:
            self._read(path)

    @property
    def ok(self):
        return bool(self.tables)

    def _read(self, path):
        with open(path, 'r', errors='replace') as f:
            lines = f.read().splitlines()
        i0 = None
        for i, l in enumerate(lines):
            if l.strip().lower().startswith('directory'):
                i0 = i + 1
                break
        if i0 is None:
            self.warnings.append('xsdir without a "directory" section: %s' % path)
            return
        buf = ''
        for l in lines[i0:]:
            s = l.strip()
            if not s:
                continue
            if buf:
                buf += ' ' + s
            else:
                buf = s
            if buf.endswith('+'):
                buf = buf[:-1]
                continue
            tok = buf.split()
            buf = ''
            if len(tok) < 3:
                continue
            name = tok[0].lower()
            temp = None
            if len(tok) >= 10:
                try:
                    temp = float(tok[9])
                except ValueError:
                    temp = None
            # keep the first occurrence (same rule as MCNP)
            if name not in self.tables:
                self.tables[name] = temp

    # ------------------------------------------------------------------
    def has(self, name):
        n = name.lower()
        return n in self.tables and n not in self.unavailable

    def _temp_ok(self, name):
        t = self.tables.get(name.lower())
        if t is None or t == 0:
            return True
        return abs(t - KT_293K_MEV) / KT_293K_MEV < 0.08

    def neutron_zaid(self, zaid_base):
        """zaid_base: 'ZZZAAA' (str). Returns the full ZAID or None."""
        if not self.ok:
            for suf in PREFERRED_NEUTRON_SUFFIXES:
                n = '%s.%s' % (zaid_base, suf)
                if n not in self.unavailable:
                    return n
            return None
        for suf in PREFERRED_NEUTRON_SUFFIXES:
            n = '%s.%s' % (zaid_base, suf)
            if self.has(n) and self._temp_ok(n):
                return n
        # any ...c suffix at room temperature
        pat = re.compile(r'^%s\.\d\dc$' % re.escape(zaid_base))
        for n in self.tables:
            if pat.match(n) and self._temp_ok(n) and n not in self.unavailable:
                return n
        return None

    # explicit order: ENDF/B-VIII.0 (.40t) > ENDF/B-VII.1 (.20t) >
    # ENDF/B-VII.0 (.10t) > older (.01t, .60t ...)
    _PREF_SAB = {
        'water': ['h-h2o.40t', 'hh2o.40t', 'lwtr.20t', 'lwtr.10t', 'lwtr.01t',
                 'lwtr.60t'],
        'poly': ['h-poly.40t', 'hpoly.40t', 'poly.20t', 'poly.10t', 'poly.01t',
                 'poly.60t'],
    }

    def sab(self, kind):
        prefs = SAB_WATER_PREFIXES if kind == 'water' else SAB_POLY_PREFIXES
        if not self.ok:
            p = SAB_DEFAULT[kind]
            return None if p in self.unavailable else p
        for name in self._PREF_SAB[kind]:
            if self.has(name) and self._temp_ok(name):
                return name
        best_tables = []
        for name, t in self.tables.items():
            m = re.match(r'^([a-z0-9\-]+)\.(\d\d)t$', name)
            if not m or m.group(1) not in prefs:
                continue
            if not self._temp_ok(name) or name in self.unavailable:
                continue
            rank = prefs.index(m.group(1))
            best_tables.append((rank, m.group(2), name))
        if not best_tables:
            return None
        best_tables.sort()
        return best_tables[0][2]

    def photon_zaid(self, z):
        base = '%d000' % z
        if not self.ok:
            return None   # let MCNP choose
        if getattr(self, 'photons_without_suffix', False):
            return None
        for suf in PREFERRED_PHOTON_SUFFIXES:
            n = '%s.%s' % (base, suf)
            if self.has(n):
                return n
        return None


def expand_isotopes(element_atomic_fractions, xs, warnings=None, prefer_natural=False):
    """Converts {element: atom fraction} into {zaid: atom fraction}, choosing
    the available tables. Elements without any table are dropped with a
    warning (this only happens with trace elements)."""
    warnings = warnings if warnings is not None else []
    out = {}
    for el, fa in element_atomic_fractions.items():
        if fa <= 0:
            continue
        z = Z[el]
        nat = xs.neutron_zaid('%d000' % z) if (prefer_natural and xs.ok) else None
        if nat:
            out[nat] = out.get(nat, 0.0) + fa
            continue
        abund = ABUNDANCE.get(el, {})
        chosen = {}
        missing = 0.0
        for a, ab in abund.items():
            zz = xs.neutron_zaid('%d%03d' % (z, a))
            if zz:
                chosen[zz] = chosen.get(zz, 0.0) + fa * ab
            else:
                missing += fa * ab
        if missing > 0:
            if not chosen:
                nat = xs.neutron_zaid('%d000' % z) if xs.ok else None
                if nat:
                    out[nat] = out.get(nat, 0.0) + fa
                    warnings.append('%s: no isotopes in the xsdir; %s used' % (el, nat))
                    continue
                warnings.append('%s: NO neutron table in the xsdir; '
                              'element omitted (atom fraction %.2e)' % (el, fa))
                continue
            # add what is missing to the most abundant isotope available
            zmax = max(chosen, key=lambda k: chosen[k])
            chosen[zmax] += missing
            warnings.append('%s: %.3g%% of the atoms without an isotopic table, added to %s'
                          % (el, 100 * missing / fa, zmax))
        for k, v in chosen.items():
            out[k] = out.get(k, 0.0) + v
    return out

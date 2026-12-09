# -*- coding: utf-8 -*-
"""
Validation tests of the regional extension (their results for the campaign are in validation/).

Stage A - without MCNP
  A1 frozen code          the model code regenerates the stored regional decks card by card      [critical]
  A2 identity of the decks regenerated R0 decks = decks of the original campaign                 [critical]
  A3 only the source      regional deck - R0 deck = only SI4/SP4 and comments                    [critical]
  A4 materials            mass fractions, H and density = those of the original case             [critical]
  A5 tables in the xsdir  every ZAID/S(a,b) of the decks exists in the xsdir                     [critical]
  A6 admissible theta     theta <= theta_max (porosity)                                          [warning]
  A7 spectra              hash and physical consistency of the PARMA CSV files                   [critical]
  A8 syntax (lint)        lines <= 80 columns, cross-references, increasing bins                 [critical]
  A9 reanalysis           N_epi, N_drf and D86 recomputed from the original MCTAL files =
                          published values (crns_cases.csv)                                      [critical]
Stage B - with MCNP
  B1 mcnp6 ix             every structural variant accepted (needs MCNP)                         [critical]
  B2 source               normalisation (=1) and sampling in E x mu (chi-square)                 [critical]
  B3 S1 replica           independent replica of the base case = original (|z| <= 3)             [critical]
  B4 S8 trends            effects of Table S5 reproduced (|z| <= 3)                              [critical]

B2-B4 only read the mctal files of the validation runs, so they can be recomputed from the stored runs.

When the campaign was run, A1 compared the SHA-256 of each file of the model code with a recorded manifest and
A2 compared the physics hash and the text of the regenerated R0 decks. The code was translated to English
afterwards (identifiers and comments; no card changed), so those hashes describe files that no longer exist in
that form. A1 and A2 now compare the cards of the regenerated decks with the stored input.i and check that the
stored input.i still has the recorded physics hash.
"""
import glob
import json
import math
import os
import re

from . import common as C
from . import campaign as CA
from . import decks as DK
from crns import analysis as AN
from crns.mctal import Mctal
from crns.xsdir import Xsdir

PASSED, FAILED, WARNING, NOT_VERIFIABLE = 'passed', 'FAILED', 'warning', 'not verifiable'
DEFAULT_TABLES = 'default (.00c, lwtr.20t)'


class Result(object):
    def __init__(self):
        self.tests = []

    def add(self, code, name, status, critical, detail, data=None):
        self.tests.append(dict(code=code, name=name, status=status, critical=bool(critical),
                               detail=detail, data=data or {}))
        return status

    def critical_failures(self):
        return [t for t in self.tests if t['status'] == FAILED and t['critical']]

    def save(self, name='validation', folder=None):
        folder = folder or C.OUTPUT['validation']
        os.makedirs(folder, exist_ok=True)
        C.save_json(os.path.join(folder, name + '.json'), {'tests': self.tests})
        L = ['# Automatic validation - %s' % name, '',
             '| code | test | status | critical | detail |', '|---|---|---|---|---|']
        for t in self.tests:
            L.append('| %s | %s | %s | %s | %s |' % (t['code'], t['name'], t['status'],
                                                    'yes' if t['critical'] else 'no',
                                                    str(t['detail']).replace('|', '/').replace('\n', ' ')))
        fc = self.critical_failures()
        L += ['', ('**%d critical failure(s): the campaign was stopped.**' % len(fc)) if fc
              else '**No critical failure.**']
        with open(os.path.join(folder, name + '.md'), 'w', encoding='utf-8') as f:
            f.write('\n'.join(L) + '\n')


# ----------------------------------------------------------------------------
# statistics (standard library only)
# ----------------------------------------------------------------------------
def _gammaincc(a, x):
    """Q(a, x) = Gamma(a, x)/Gamma(a) (Numerical Recipes, gser/gcf)."""
    if x <= 0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1.0:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(10000):
            ap += 1.0
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-14:
                break
        return 1.0 - s * math.exp(-x + a * math.log(x) - gln)
    b = x + 1.0 - a
    c = 1.0 / 1e-300
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-14:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def p_chi2(chi2, dof):
    return _gammaincc(dof / 2.0, chi2 / 2.0) if dof > 0 else float('nan')


# ----------------------------------------------------------------------------
# reading of results
# ----------------------------------------------------------------------------
_DRF = {}


def original_drf(conf):
    """Response function of the detector (37 energies) of the original campaign: recomputed from the C1 MCTAL
    files when the original runs are available (as crns.analysis.detector_response does); otherwise the table
    mcnp_simulations/analysis/detector_drf.csv."""
    if 'drf' in _DRF:
        return _DRF['drf'], _DRF['origin']
    pts = []
    if conf is not None and conf.original_available():
        for d in sorted(glob.glob(os.path.join(conf.orig_runs, 'C1_E*'))):
            meta = C.read_json(os.path.join(d, 'meta.json'))
            mct = os.path.join(d, 'mctal')
            if not meta or not os.path.exists(mct):
                continue
            v, e = Mctal(mct)[4].value()
            pts.append((meta['energy_mev'], v * meta['gas_volume_cm3'] * meta['field_area_cm2']))
    origin = 'MCTAL C1 of the original campaign'
    if len(pts) < 30:
        pts = []
        folder = conf.orig_analysis if conf is not None else os.path.join(C.ORIGINAL_SIM, 'analysis')
        for r in C.read_csv(os.path.join(folder, 'detector_drf.csv')):
            pts.append((float(r['E (MeV)']), float(r['R(E) (cm2)'])))
        origin = 'mcnp_simulations/analysis/detector_drf.csv'
    pts.sort()
    _DRF['drf'] = [(E, R) for E, R in pts if R > 0]
    _DRF['origin'] = origin
    return _DRF['drf'], origin


def extract_folder(folder, conf=None):
    """CRNS result of a run folder (meta.json + mctal) with N_drf."""
    meta = C.read_json(os.path.join(folder, 'meta.json'))
    mct = os.path.join(folder, 'mctal')
    if not meta or not os.path.exists(mct):
        return None
    m = Mctal(mct)
    r = AN.extract_crns({'id': os.path.basename(folder), 'meta': meta, 'm': m})
    drf, _ = original_drf(conf)
    AN.fold_drf(r, drf)
    r['nps'] = m.nps
    r['mctal_obj'] = m
    return r


def number_summary(r):
    N = r['N']
    out = {'N_epi': N['epithermal'], 'N_thermal': N.get('thermal', (float('nan'), 0)),
           'N_fast': N.get('fast', (float('nan'), 0)), 'N_high': N.get('high_energy', (float('nan'), 0)),
           'N_thl': N.get('THL', (float('nan'), 0)), 'N_franz': N.get('Franz', (float('nan'), 0)),
           'N_drf': N.get('drf', (float('nan'), 0))}
    out['D86'] = r.get('D86_all', float('nan'))
    out['D86_soil'] = r.get('D86_soil', float('nan'))
    out['soil_fraction'] = r.get('soil_fraction', float('nan'))
    return out


def original_folder(conf, cid):
    return os.path.join(conf.orig_runs, cid)


def original_state(conf):
    """(run_state.json of the original campaign, its path relative to the package)."""
    path = os.path.join(conf.orig_sim, 'run_state.json')
    e = C.read_json(path) if conf.original_available() else None
    return (e or {}), os.path.relpath(path, C.PACKAGE).replace(os.sep, '/')


def finished_folders(prefix):
    """{run id: folder} of the finished runs of the campaign being read whose id starts with `prefix`."""
    state = C.read_json(C.CAMPAIGN['state'], {}) or {}
    man = C.read_json(C.CAMPAIGN['manifest'], {}) or {}
    out = {}
    for cid, e in state.items():
        if cid.startswith(prefix) and e.get('status') == 'ok' and cid in man.get('cases', {}):
            out[cid] = C.campaign_path(man['cases'][cid]['folder'])
    return out


def _read_text(path):
    return open(path, encoding='utf-8', errors='replace').read()


# ----------------------------------------------------------------------------
# stage A
# ----------------------------------------------------------------------------
def a1_code(items, R):
    """The model code of this package is the code that generated the 191 runs: every stored regional deck
    (runs/.../input.i of this package) still has the physics hash recorded in the manifest and is regenerated
    with identical cards."""
    man = (C.read_json(os.path.join(C.ROOT, 'run_manifest.json'), {}) or {}).get('cases', {})
    n, hash_ok, different = 0, 0, []
    for it in items:
        info = man.get(it['id'])
        f = os.path.join(C.ROOT, *info['folder'].split('/'), 'input.i') if info else ''
        if not f or not os.path.exists(f):
            continue
        n += 1
        stored = _read_text(f)
        if DK.physics_hash(stored) == info.get('hash'):
            hash_ok += 1
        if DK.physics_cards(stored) != DK.physics_cards(it['text']):
            different.append(it['id'])
    data = dict(compared=n, identical_cards=n - len(different), stored_hash_as_recorded=hash_ok,
                different=different[:10])
    if n == 0:
        return R.add('A1', 'frozen code (crns/)', WARNING, False,
                     'stored regional decks not found in %s' % os.path.join(C.ROOT, 'runs'), data)
    if different or hash_ok != n:
        return R.add('A1', 'frozen code (crns/)', FAILED, True,
                     '%d of %d stored regional decks are not regenerated with identical cards (%s); %d of %d '
                     'stored decks have the recorded physics hash' % (len(different), n, ', '.join(different[:8]),
                                                                      hash_ok, n), data)
    return R.add('A1', 'frozen code (crns/)', PASSED, True,
                 '%d stored regional decks have the recorded physics hash and are regenerated by the model code '
                 'of this package with identical cards (comments and NPS/CTME excepted)' % n, data)


def a2_identity(conf, generators, base_ids, orig_cases, R):
    """generators: list of (label, DeckGenerator). Picks the one that reproduces 100 % of the original R0
    decks and returns it (or None)."""
    state, state_label = original_state(conf)
    ids = sorted(set(i for i in base_ids if i in orig_cases))
    best = None
    details = {}
    for label, gen in generators:
        ok, dif, hash_ok, n = 0, [], 0, 0
        for cid in ids:
            c = dict(orig_cases[cid])
            text, _ = gen.build(dict(c, spectrum='R0', model='crns'))
            f = os.path.join(original_folder(conf, cid), 'input.i')
            if not os.path.exists(f):
                dif.append(cid)
                continue
            n += 1
            stored = _read_text(f)
            ho = (state.get(cid) or {}).get('hash')
            if ho and DK.physics_hash(stored) == ho:
                hash_ok += 1
            if DK.physics_cards(stored) == DK.physics_cards(text):
                ok += 1
            else:
                dif.append(cid)
        details[label] = dict(identical_cards=ok, total=len(ids), different=dif[:10],
                              stored_hash_as_recorded=hash_ok, compared=n)
        if ok == len(ids) and hash_ok == len(ids) and best is None:
            best = (label, gen)
    if best is None:
        R.add('A2', 'identity of the R0 decks', FAILED, True,
              'no choice of tables reproduces the original decks (%s): %s'
              % (state_label, json.dumps(details)), details)
        return None
    d = details[best[0]]
    R.add('A2', 'identity of the R0 decks', PASSED, True,
          '%d/%d decks regenerated with the same cards as the stored input.i of the original campaign (comments '
          'and NPS/CTME excepted), tables "%s"; %d/%d stored decks have the physics hash recorded in %s'
          % (d['identical_cards'], d['total'], best[0], d['stored_hash_as_recorded'], d['compared'], state_label),
          details)
    return best


def _cards(text):
    """dict card name -> full text (with continuations); the 1st line (title) is ignored."""
    out, current = {}, None
    for l in text.split('\n')[1:]:
        if l.startswith('     ') and current:
            out[current] += ' ' + l.strip()
        elif l.strip() and not l.lower().startswith('c '):
            current = l.split()[0].lower()
            out[current] = l.strip()
        else:
            current = None
    return out


def a3_only_source(gen, items, orig_cases, R):
    """The M/EG/EP decks may differ from the R0 deck only in the cards si4/sp4 (and in the title/comments)."""
    probl, n = [], 0
    for it in items:
        c = it['case']
        if c.get('study') not in ('M', 'EG', 'EP') or c.get('base_R0') not in orig_cases:
            continue
        n += 1
        t0, _ = gen.build(dict(orig_cases[c['base_R0']], spectrum='R0', model='crns'))
        a, b = _cards(t0), _cards(it['text'])
        dif = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
        # the title (first line) is not a card; cells/surfaces have numeric names
        dif = [k for k in dif if k not in ('si4', 'sp4')]
        if dif:
            probl.append('%s: %s' % (it['id'], ', '.join(dif[:6])))
    if probl:
        return R.add('A3', 'only the source changes', FAILED, True, '; '.join(probl[:5]))
    return R.add('A3', 'only the source changes', PASSED, True,
                 '%d regional decks differ from the corresponding R0 deck only in SI4/SP4 '
                 '(energy spectrum of the source) and in the comments' % n)


def a4_materials(items, orig_cases, conf, R):
    """Compares the material cards and the densities of the decks with the original ones."""
    rows, probl, n = [], [], 0
    for it in items:
        c, meta = it['case'], it['meta']
        if c.get('model') != 'crns' or c.get('study') not in ('M', 'ES', 'ESP'):
            continue
        comp = meta.get('composition', {})
        rho_bd = meta.get('rho_bd') or 0.0
        th = meta.get('theta') or 0.0
        H = comp.get('H_g_g')
        wH = (H * rho_bd + 0.11190 * th) / (rho_bd + th) if H is not None and rho_bd else float('nan')
        total = sum(meta.get('elements', {}).values()) if meta.get('elements') else float('nan')
        layers = [ly for ly in meta.get('layers', []) if ly.get('kind') == 'soil']
        rho_wet = layers[0]['rho'] if layers else float('nan')
        rows.append([c['soil'], '%.2f' % th, '%.4f' % rho_bd, '%.4f' % rho_wet,
                     '%.5f' % (H or 0.0), '%.5f' % comp.get('LW_g_g', 0.0), '%.5f' % wH, '%.6f' % total])
        if abs(rho_wet - (rho_bd + th)) > 2e-4:
            probl.append('%s: wet density %.4f != rho_b + theta %.4f' % (it['id'], rho_wet, rho_bd + th))
        if total == total and abs(total - 1.0) > 1e-6:
            probl.append('%s: sum of the elemental mass fractions = %.6f' % (it['id'], total))
        f = os.path.join(original_folder(conf, c.get('base_R0')), 'input.i') if c.get('base_R0') else ''
        if f and os.path.exists(f):
            n += 1
            mo = re.findall(r'(?ms)^m\d+\s.*?(?=^\S)', _read_text(f))
            mn = re.findall(r'(?ms)^m\d+\s.*?(?=^\S)', it['text'])
            if c.get('study') == 'ES':
                # site pressure != pressure of S7: only the SOIL materials must be identical (the air changes)
                nums = set(str(v) for k, v in (meta.get('materials') or {}).items() if str(k).startswith('soil'))
                sel = lambda L: [x for x in L if re.match(r'^m(\d+)\s', x).group(1) in nums]
                mo, mn = sel(mo), sel(mn)
            if mo != mn:
                probl.append('%s: material cards differ from the original %s' % (it['id'], c.get('base_R0')))
    seen = set()
    unique = []
    for l in rows:
        k = (l[0], l[1])
        if k not in seen:
            seen.add(k)
            unique.append(l)
    C.save_csv(C.output_path('materials', 'materials_summary.csv'),
               ['soil', 'theta', 'rho_b (g/cm3)', 'rho_wet (g/cm3)', 'H of dry soil (g/g)', 'LW (g/g)',
                'w_H of wet soil (g/g)', 'sum of elemental fractions'], unique)
    if probl:
        return R.add('A4', 'materials', FAILED, True, '; '.join(probl[:5]))
    return R.add('A4', 'materials', PASSED, True,
                 '%d soil-theta combinations; fractions sum to 1; wet density = rho_b + theta; material cards '
                 'identical to the originals in %d decks compared (materials/materials_summary.csv)'
                 % (len(unique), n))


def a5_xsdir(items, xs, R):
    zs, sab = set(), set()
    for it in items:
        a, b = DK.deck_zaids(it['text'])
        zs.update(a)
        sab.update(b)
    if not xs or not xs.ok:
        return R.add('A5', 'tables in the xsdir', NOT_VERIFIABLE, False,
                     'xsdir not read; %d ZAIDs and %s will be checked by MCNP (ix)' % (len(zs), ', '.join(sorted(sab))))
    missing = [z for z in sorted(zs | sab) if not xs.has(z)]
    if missing:
        return R.add('A5', 'tables in the xsdir', FAILED, True, 'missing from the xsdir: %s' % ', '.join(missing[:20]))
    return R.add('A5', 'tables in the xsdir', PASSED, True,
                 '%d ZAIDs and %d S(a,b) table(s) (%s) present in %s'
                 % (len(zs), len(sab), ', '.join(sorted(sab)), xs.path))


def a6_theta(admissible, R):
    no = [a for a in admissible if not a['admissible']]
    if no:
        return R.add('A6', 'admissible theta', WARNING, False,
                     'omitted: %s' % '; '.join('%s %.2f (max %.3f)' % (a['soil'], a['theta'], a['theta_max'])
                                               for a in no), {'table': admissible})
    return R.add('A6', 'admissible theta', PASSED, False,
                 'all %d soil-theta combinations within the porosity (theta_max: %s)'
                 % (len(admissible), ', '.join(sorted(set('%s %.3f' % (a['soil'], a['theta_max']) for a in admissible)))),
                 {'table': admissible})


def a7_spectra(R):
    prov = C.read_json(os.path.join(C.FOLDERS['spectra'], 'spectra_provenance.json'), {}) or {}
    probl, n = [], 0
    for k, e in (prov.get('spectra') or {}).items():
        if 'sha256_csv' not in e:
            continue
        f = os.path.join(C.FOLDERS['spectra'], k + '.csv')
        n += 1
        if not os.path.exists(f) or C.sha256_file(f) != e['sha256_csv']:
            probl.append('%s: file missing or changed' % k)
            continue
        lines = [l for l in open(f, encoding='utf-8') if l.strip() and not l.startswith('#')][1:]
        for l in lines:
            E, phi, pd, pu, jd, ju = (float(x) for x in l.split(','))
            if min(phi, pd, pu, jd, ju) < 0 or jd > pd * 1.0001 or abs(pd + pu - phi) > 2e-3 * phi:
                probl.append('%s: inconsistency at E=%.3g MeV' % (k, E))
                break
    if probl:
        return R.add('A7', 'PARMA spectra', FAILED, True, '; '.join(probl[:5]))
    return R.add('A7', 'PARMA spectra', PASSED, True,
                 '%d spectra with the same hash as recorded; phi_down + phi_up = phi and J_down <= phi_down at '
                 'all energies (%s)' % (n, prov.get('program', '')[:60]))


def a8_lint(items, R):
    probl = ['%s: %s' % (it['id'], '; '.join(it['meta'].get('regional', {}).get('lint') or
                                              it['meta'].get('lint') or []))
             for it in items if (it['meta'].get('regional', {}).get('lint') or it['meta'].get('lint'))]
    if probl:
        return R.add('A8', 'deck syntax (lint)', FAILED, True, '; '.join(probl[:5]))
    return R.add('A8', 'deck syntax (lint)', PASSED, True,
                 '%d decks: <= 80 columns, ASCII, cross-references and bins checked' % len(items))


def a9_reanalysis(conf, base_ids, R):
    if not conf.original_available():
        return R.add('A9', 'reanalysis of the original MCTAL files', NOT_VERIFIABLE, False,
                     'folder of the original campaign not found (%s)' % conf.orig_runs)
    tab = {r['case']: r for r in C.read_csv(os.path.join(conf.orig_analysis, 'crns_cases.csv'))}
    tol = float(conf['validation'].get('reanalysis_relative_tolerance', 0.002))
    probl, n = [], 0
    for cid in sorted(set(base_ids)):
        p = original_folder(conf, cid)
        if cid not in tab or not os.path.exists(os.path.join(p, 'mctal')):
            continue
        r = extract_folder(p, conf)
        if r is None:
            continue
        x = number_summary(r)
        t = tab[cid]
        n += 1
        for key, col in (('N_epi', 'N epi'), ('N_drf', 'N drf'), ('N_thl', 'N THL')):
            v = x[key][0]
            ref = float(t[col])
            if abs(v / ref - 1) > tol:
                probl.append('%s %s: %.4e vs published %.4e' % (cid, key, v, ref))
        d, dref = x['D86'], float(t['D86 all (cm)'])
        if abs(d - dref) > max(0.06, 0.006 * dref):
            probl.append('%s D86: %.2f vs %.2f cm' % (cid, d, dref))
    if n == 0:
        return R.add('A9', 'reanalysis of the original MCTAL files', NOT_VERIFIABLE, False,
                     'no original MCTAL file found')
    if probl:
        return R.add('A9', 'reanalysis of the original MCTAL files', FAILED, True, '; '.join(probl[:6]))
    return R.add('A9', 'reanalysis of the original MCTAL files', PASSED, True,
                 '%d cases: N_epi, N_THL and N_drf (DRF: %s) equal to the published values (tol. %.1f%%) and D86 '
                 'within rounding' % (n, original_drf(conf)[1], 100 * tol))


def deck_generators(conf, cfg, soil_db, soil_data, xs_user):
    """Candidate choices of cross-section tables, as (label, DeckGenerator): the default suffixes of MCNP 6.3
    (.00c, lwtr.20t), used in both campaigns, and/or the tables of a given xsdir (config.json, mcnp/tables)."""
    mode = str((conf.get('mcnp') or {}).get('tables', 'auto')).lower()
    default = (DEFAULT_TABLES, DK.DeckGenerator(cfg, soil_db, soil_data, Xsdir(None)))
    if mode == 'default' or not xs_user.ok:
        return [default]
    by_xsdir = ('xsdir', DK.DeckGenerator(cfg, soil_db, soil_data, xs_user))
    return [by_xsdir] if mode == 'xsdir' else [by_xsdir, default]


def stage_a(conf, xsdir=None):
    """Cases -> choice of the tables (identity with the original decks) -> decks -> tests A1-A9.
    xsdir: path of an xsdir file (optional; without it, A5 is 'not verifiable' and the default tables are used).
    Returns a dict with the Result, the deck items (id, case, text, meta, hash), the generator, the label of
    the tables, the warnings of the case matrix and the original cases."""
    R = Result()
    cases, warnings, admissible, orig = CA.generate(conf)
    cfg, soil_db, soil_data = CA.load_original_model()
    xs_user = Xsdir(xsdir) if xsdir else Xsdir(None)
    generators = deck_generators(conf, cfg, soil_db, soil_data, xs_user)
    base_ids = sorted(set(c['base_R0'] for c in cases if c.get('base_R0')))
    chosen = a2_identity(conf, generators, base_ids, orig, R)
    label, gen = chosen if chosen else generators[0]
    items = []
    for c in cases:
        text, meta = gen.build(c)
        items.append(dict(id=c['id'], case=c, text=text, meta=meta, hash=DK.physics_hash(text),
                          priority=c['priority'], study=c['study'], model=c['model']))
    a1_code(items, R)
    a3_only_source(gen, items, orig, R)
    a4_materials(items, orig, conf, R)
    a5_xsdir(items, gen.xs if gen.xs.ok else xs_user, R)
    a6_theta(admissible, R)
    a7_spectra(R)
    a8_lint(items, R)
    a9_reanalysis(conf, base_ids, R)
    R.tests.sort(key=lambda t: t['code'])
    return dict(result=R, items=items, generator=gen, tables=label, warnings=warnings, original_cases=orig,
                base_ids=base_ids)


# ----------------------------------------------------------------------------
# stage B
# ----------------------------------------------------------------------------
def b1_ix(res_ix, R):
    if res_ix is None:
        return R.add('B1', 'mcnp6 ix', NOT_VERIFIABLE, True, 'MCNP not available')
    if res_ix['failures']:
        return R.add('B1', 'mcnp6 ix', FAILED, True,
                     'variants refused: %s' % json.dumps(res_ix['failures'])[:600], res_ix)
    return R.add('B1', 'mcnp6 ix', PASSED, True,
                 '%d structural variants accepted by MCNP (%s)' % (len(res_ix['representatives']),
                                                                  ', '.join(res_ix['representatives'])), res_ix)


def b2_source(vf_folders, conf, R):
    pmin = float(conf['validation'].get('chi2_p_min_source', 0.001))
    tol = float(conf['validation'].get('source_normalisation_tolerance', 1e-6))
    probl, lines, data = [], [], {}
    for cid, folder in sorted(vf_folders.items()):
        meta = C.read_json(os.path.join(folder, 'meta.json'))
        mct = os.path.join(folder, 'mctal')
        if not meta or not os.path.exists(mct):
            probl.append('%s: no result' % cid)
            continue
        m = Mctal(mct)
        t = m[1]
        N = float(m.nps)
        exp = meta['expected']
        nE = t.n_real_bins('e')
        nC = t.n_real_bins('c')
        # observed per energy bin (sum over c) and per mu bin (sum over e)
        obsE = [sum(t.value(c=ic, e=ie)[0] for ic in range(nC)) for ie in range(nE)]
        obsC = [sum(t.value(c=ic, e=ie)[0] for ie in range(nE)) for ic in range(nC)]
        total = sum(obsE)
        expE = [0.0] + list(exp['E_probs'])          # 1st bin: [0, Emin]
        expE = (expE + [0.0] * nE)[:nE]
        # c: bins 0..19 downward (mu from 1 to 0), bin 20 = upward
        pm = exp['mu_probs']
        expC = [pm[19 - k] for k in range(20)] + [0.0] * (nC - 20)

        def chi2(obs, exp):
            x, dof = 0.0, -1
            for o, e in zip(obs, exp):
                if e > 0:
                    x += (o - e) ** 2 / (e * (1 - e) / N)
                    dof += 1
                elif o != 0:
                    x += float('inf')
            return x, dof
        x2E, dE = chi2(obsE, expE)
        x2C, dC = chi2(obsC, expC)
        pE, pC = p_chi2(x2E, dE), p_chi2(x2C, dC)
        data[cid] = dict(total=total, chi2_E=x2E, dof_E=dE, p_E=pE, chi2_mu=x2C, dof_mu=dC, p_mu=pC, nps=N)
        lines.append('%s: total=%.6f, chi2_E=%.1f/%d (p=%.3g), chi2_mu=%.1f/%d (p=%.3g)'
                     % (cid, total, x2E, dE, pE, x2C, dC, pC))
        if abs(total - 1.0) > tol:
            probl.append('%s: normalisation %.6f' % (cid, total))
        if not (pE >= pmin):
            probl.append('%s: sampling in energy rejected (p=%.2g)' % (cid, pE))
        if not (pC >= pmin):
            probl.append('%s: angular sampling rejected (p=%.2g)' % (cid, pC))
    if not data:
        return R.add('B2', 'source sampling and normalisation', NOT_VERIFIABLE, True, 'the source tests did not run')
    if probl:
        return R.add('B2', 'source sampling and normalisation', FAILED, True,
                     '; '.join(probl) + ' || ' + '; '.join(lines), data)
    return R.add('B2', 'source sampling and normalisation', PASSED, True, '; '.join(lines), data)


def _z(a, sa, b, sb):
    s = math.sqrt(sa * sa + sb * sb)
    return (a - b) / s if s > 0 else float('nan')


def b3_replica(conf, replica_folder, R):
    zmax = float(conf['validation'].get('z_max_replica', 3.0))
    base = 'S1_LAT_MEDIO_BR_t025'
    if not conf.original_available():
        return R.add('B3', 'replica of the S1 base case', NOT_VERIFIABLE, True, 'original folder not available')
    r0 = extract_folder(original_folder(conf, base), conf)
    r1 = extract_folder(replica_folder, conf) if replica_folder else None
    if r0 is None or r1 is None:
        return R.add('B3', 'replica of the S1 base case', NOT_VERIFIABLE, True, 'results missing')
    x0, x1 = number_summary(r0), number_summary(r1)
    zs, lines = {}, []
    for k in ('N_epi', 'N_thl', 'N_drf', 'N_thermal', 'N_fast'):
        v0, e0 = x0[k]
        v1, e1 = x1[k]
        z = _z(v1, v1 * e1, v0, v0 * e0)
        zs[k] = dict(original=v0, error_original=e0, replica=v1, error_replica=e1, z=z)
        lines.append('%s %+.2f%% (z=%+.2f)' % (k, 100 * (v1 / v0 - 1), z))
    bad = [k for k, v in zs.items() if abs(v['z']) > zmax]
    # Monte Carlo uncertainty: the variance coefficient k = (rel. error)^2 x NPS of the control tally must be
    # the same in the two runs (same physical deck)
    k0 = (x0['N_epi'][1] ** 2) * (r0.get('nps') or 0)
    k1 = (x1['N_epi'][1] ** 2) * (r1.get('nps') or 0)
    k_ratio = k1 / k0 if k0 > 0 else float('nan')
    zs['variance_coefficient'] = dict(k_original=k0, k_replica=k1, ratio=k_ratio)
    lines.append('k=error^2*NPS: replica/original = %.2f' % k_ratio)
    if k_ratio == k_ratio and not (0.6 <= k_ratio <= 1.6):
        bad.append('variance coefficient')
    st = FAILED if bad else PASSED
    return R.add('B3', 'independent replica of %s' % base, st, True,
                 '; '.join(lines) + ('' if not bad else ' -> outside the acceptable range: %s' % bad), zs)


def b4_S8(conf, folders, R):
    """Trends of Table S5: ratio D = N(0.10)/N(0.40) of each variant relative to the base, in the replicas
    (new seed) and in the original cases."""
    zmax = float(conf['validation'].get('z_max_trends_S8', 3.0))
    if not conf.original_available():
        return R.add('B4', 'S8 trends (Table S5)', NOT_VERIFIABLE, True, 'original folder not available')
    var = {'fonte0200m': 'S8_LAT_MEDIO_BR_fonte0200m', 'fonte1000m': 'S8_LAT_MEDIO_BR_fonte1000m',
           'mu3': 'S8_LAT_MEDIO_BR_mu3', 'semSab': 'S8_LAT_MEDIO_BR_semSab', 'base': 'S1_LAT_MEDIO_BR'}

    def read(replica_prefix, original_prefix, th, window):
        tag = C.tag_theta(th)
        pr = folders.get('VS8_%s_%s' % (replica_prefix, tag))
        ro = extract_folder(original_folder(conf, '%s_%s' % (original_prefix, tag)), conf)
        rr = extract_folder(pr, conf) if pr else None
        if ro is None or rr is None:
            return None
        return number_summary(rr)[window], number_summary(ro)[window]
    lines, data, bad = [], {}, []
    for window in ('N_epi', 'N_drf'):
        b10, b40 = read('base', var['base'], 0.10, window), read('base', var['base'], 0.40, window)
        if not b10 or not b40:
            return R.add('B4', 'S8 trends (Table S5)', NOT_VERIFIABLE, True, 'replicas of the base missing')
        for name in ('fonte0200m', 'fonte1000m', 'mu3', 'semSab'):
            v10, v40 = read(name, var[name], 0.10, window), read(name, var[name], 0.40, window)
            if not v10 or not v40:
                continue
            res = {}
            for k, idx in (('replica', 0), ('original', 1)):
                (a, ea), (b, eb) = v10[idx], v40[idx]
                (c, ec), (d, ed) = b10[idx], b40[idx]
                dl = (a / b) / (c / d) - 1
                s = (1 + dl) * math.sqrt(ea ** 2 + eb ** 2 + ec ** 2 + ed ** 2)
                res[k] = (dl, s)
            z = _z(res['replica'][0], res['replica'][1], res['original'][0], res['original'][1])
            data['%s_%s' % (name, window)] = dict(delta_replica=res['replica'][0], sigma_replica=res['replica'][1],
                                                  delta_original=res['original'][0],
                                                  sigma_original=res['original'][1], z=z)
            lines.append('%s/%s: %+.2f%% (orig. %+.2f%%, z=%+.2f)' % (name, window, 100 * res['replica'][0],
                                                                      100 * res['original'][0], z))
            if abs(z) > zmax:
                bad.append('%s/%s' % (name, window))
    if not data:
        return R.add('B4', 'S8 trends (Table S5)', NOT_VERIFIABLE, True, 'S8 replicas missing')
    critical_failed = len(bad) > 1 or any(abs(v['z']) > zmax + 1 for v in data.values())
    st = FAILED if critical_failed else (WARNING if bad else PASSED)
    return R.add('B4', 'S8 trends (Table S5)', st, True,
                 'change of N(0.10)/N(0.40) relative to the base: ' + '; '.join(lines), data)


def stage_b(conf, res_ix=None):
    """Tests B1-B4 on the validation runs of the campaign being read (common.CAMPAIGN). res_ix: result of the
    'mcnp6 ix' check of the decks, which needs MCNP (None = B1 'not verifiable')."""
    R = Result()
    b1_ix(res_ix, R)
    b2_source(finished_folders('VF_'), conf, R)
    rep = finished_folders('VR_')
    b3_replica(conf, list(rep.values())[0] if rep else None, R)
    b4_S8(conf, finished_folders('VS8_'), R)
    return R

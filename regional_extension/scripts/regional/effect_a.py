# -*- coding: utf-8 -*-
"""
Effect A: absolute intensity of the incident field at the sites relative to the reference location (sea level,
Rc of the Gordon/NYC conditions).

Three independent estimates (none of them is a measurement at the sites):
  1. PARMA 4.10 (this work): downward current J_down(E > 0.1 MeV) and flux above 10 MeV in the free field
     (g = 10) at the atmospheric depth of the ground of each site, with the same W (solar modulation) at the
     site and at the reference.
  2. Gordon et al. (2004) / JEDEC JESD89A: F_alt(d) = exp[(1033.7 - d)/131.3] (eq. 4) x Dorman function of
     Belov, Struminsky and Yanke (eqs. A-1 to A-6; mean modulation). It reproduces Table A-I within 1.2 %.
  3. Hertle et al. (2026): Dorman function fitted to the counts of a CRNS sensor (Quaesta) in a latitude
     survey at sea level (Table 2; southbound and northbound surveys) x the same F_alt with L = 131.3 g/cm2
     (Gordon et al., 2004) and L = 137.4 g/cm2 (Becker et al., 2026).
The factor multiplies the reference rate R_ref of the manuscript (defined at sea level at the reference
location) to give the rate at the site. The spread between the methods is the model uncertainty of Effect A.

Writes tables/effect_A_intensity.csv and .json (in the output folder set with common.set_output).
"""
import math
import os

from . import common as C
from . import sources as SRC

D_SL_GORDON = 1033.7
L_GORDON = 131.3
L_BECKER = 137.4
HERTLE = {'southbound': (8.52, 0.847), 'northbound': (12.24, 0.985)}


def f_alt(d, L=L_GORDON):
    return math.exp((D_SL_GORDON - d) / L)


def bsyd(Rc, d, modulation='mid'):
    """Gordon et al. (2004), eqs. A-1 to A-6 (h in bar = 9.8025e-4 d)."""
    h = 9.8025e-4 * d
    a1 = math.exp(1.84 + 0.094 * h - 0.09 * math.exp(-1.1 * h))
    k1 = 1.4 - 0.56 * h + 0.24 * math.exp(-8.8 * h)
    a2 = math.exp(1.93 + 0.15 * h - 0.18 * math.exp(-10.0 * h))
    k2 = 1.32 - 0.49 * h + 0.18 * math.exp(-9.5 * h)
    Rc = max(Rc, 1e-6)
    fmin = 1.098 * (1 - math.exp(-a1 / Rc ** k1))
    fmax = 1.098 * (1 - math.exp(-a2 / Rc ** k2)) * (1 - math.exp(-a1 / 50 ** k1)) / (1 - math.exp(-a2 / 50 ** k2))
    return {'min': fmin, 'max': fmax, 'mid': 0.5 * (fmin + fmax)}[modulation]


def dorman_hertle(Rc, survey):
    a, k = HERTLE[survey]
    return 1 - math.exp(-a * Rc ** (-k))


def _integral(spectrum_id, column, a, b):
    e = SRC.read_spectrum(spectrum_id)
    f = SRC._interp_loglog(e['E_MeV'], e[column])
    n = int(round(math.log10(b / a) * 40))
    bounds = [a * (b / a) ** (i / float(n)) for i in range(n + 1)]
    return sum(SRC._integral_log(f, bounds[i], bounds[i + 1], 8) for i in range(n))


def compute():
    sites = C.read_json(os.path.join(C.FOLDERS['data'], 'sites_epochs.json'))['sites']
    prov = C.read_json(os.path.join(C.FOLDERS['spectra'], 'spectra_provenance.json'))
    d_ground = prov['depths_g_cm2']['ground']
    ref = 'NYC'
    rows, out = [], {}
    pairs = {'BA': ('G2_BA_ground_g10', 'G1_NYC_ground_g10_WBA'), 'GO': ('G3_GO_ground_g10', 'G1_NYC_ground_g10_WGO')}
    for s, (spec_s, spec_r) in pairs.items():
        r = {}
        r['PARMA J_down >0.1 MeV (ground, g=10)'] = _integral(spec_s, 'J_down', 0.1, 1e4) / _integral(spec_r, 'J_down', 0.1, 1e4)
        r['PARMA flux >10 MeV (ground, g=10)'] = _integral(spec_s, 'phi', 10.0, 1e4) / _integral(spec_r, 'phi', 10.0, 1e4)
        r['PARMA flux 1 eV-10 keV (ground, g=10)'] = _integral(spec_s, 'phi', 1e-6, 1e-2) / _integral(spec_r, 'phi', 1e-6, 1e-2)
        Rs, Rr = sites[s]['Rc_GV'], sites[ref]['Rc_GV']
        ds, dr = d_ground[s], d_ground[ref]
        r['Gordon/JEDEC: F_alt x BSYD (mean modulation)'] = (f_alt(ds) * bsyd(Rs, ds)) / (f_alt(dr) * bsyd(Rr, dr))
        for v in ('southbound', 'northbound'):
            for name_L, L in (('L=131.3', L_GORDON), ('L=137.4', L_BECKER)):
                r['Hertle et al. (2026) Dorman CRNS (%s) x F_alt %s' % (v, name_L)] = \
                    (dorman_hertle(Rs, v) / dorman_hertle(Rr, v)) * (f_alt(ds, L) / f_alt(dr, L))
        vals = list(r.values())
        out[s] = dict(factors=r, min=min(vals), max=max(vals), parma=r['PARMA J_down >0.1 MeV (ground, g=10)'],
                      Rc=Rs, Rc_ref=Rr, d=ds, d_ref=dr)
        for k, v in r.items():
            rows.append([s, k, '%.4f' % v])
    # solar cycle (PARMA, ground, g=10): maximum/minimum at the sites and at the reference
    cycle = {}
    for s, (a, b) in {'BA': ('G2_BA_ground_g10_Wmin', 'G2_BA_ground_g10_Wmax'),
                      'NYC': ('G1_NYC_ground_g10_Wmin', 'G1_NYC_ground_g10_Wmax')}.items():
        x, y = _integral(a, 'J_down', 0.1, 1e4), _integral(b, 'J_down', 0.1, 1e4)
        cycle[s] = dict(min_over_max=x / y, half_amplitude=0.5 * (x - y) / (0.5 * (x + y)))
        rows.append([s, 'PARMA solar cycle: J_down(W min)/J_down(W max)', '%.4f' % (x / y)])
    out['solar_cycle'] = cycle
    # components (PARMA): Rc only, altitude only, W only (with the spectra of the source plane)
    comp = {}
    J = lambda k: _integral(k, 'J_down', 0.1, 1e4)
    comp['altitude_only (Rc and W of Bahia)'] = J('R2_BA') / J('X_BA_RcBA_sealevel')
    comp['Rc_only (altitude and W of Bahia)'] = J('R2_BA') / J('X_NYC_RcNYC_altBA')
    comp['W_only (NYC, 2023 vs Nov 2002)'] = J('X_NYC_W2023') / J('R1_NYC')
    comp['R2/R1 at the source plane'] = J('R2_BA') / J('R1_NYC')
    comp['R3/R1 at the source plane'] = J('R3_GO') / J('R1_NYC')
    for k, v in comp.items():
        rows.append(['decomposition', k, '%.4f' % v])
    out['source_plane_decomposition'] = comp
    C.save_csv(C.output_path('tables', 'effect_A_intensity.csv'),
               ['site', 'method', 'factor (site / sea-level reference)'], rows)
    C.save_json(C.output_path('tables', 'effect_A_intensity.json'), out)
    return out


def gordon_table_A1():
    """Checks the implementation against Table A-I of Gordon et al. (2004)."""
    tab = {0: 1.019, 2: 1.002, 4: 0.920, 6: 0.828, 8: 0.747, 10: 0.679, 11: 0.650, 12: 0.623, 14: 0.576,
           16: 0.536, 17: 0.518}
    d0 = 1.01325 / 9.8025e-4
    n = bsyd(2.0, d0)
    return {Rc: (v, bsyd(Rc, d0) / n * 1.002) for Rc, v in tab.items()}

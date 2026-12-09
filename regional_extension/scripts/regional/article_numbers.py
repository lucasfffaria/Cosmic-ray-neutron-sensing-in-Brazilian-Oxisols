# -*- coding: utf-8 -*-
"""
Numbers of the regional extension quoted in the article and in the supplementary document.

Reads the tables of regional_extension/tables (analysis of the regional campaign of 191 cases), the state of the
campaign and the validation, and writes data/tables/numbers_regional.json with every number quoted in the text.
Nothing is typed by hand in the text: the text quotes this JSON.

Usage (from any folder; the default paths are relative to the package, not to the current folder):
    python scripts/regional/article_numbers.py
    python scripts/regional/article_numbers.py --tables tables --state run_state.json \
        --validation validation/validation_stage_B.json \
        --originals ../mcnp_simulations/analysis/<table of the original cases>.csv \
        --output ../data/tables/numbers_regional.json
"""
import argparse
import csv
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))            # regional_extension
PACKAGE = os.path.abspath(os.path.join(ROOT, '..'))               # Supplementary_Material


def _original_cases():
    """Table of the cases of the original campaign (the only crns_*.csv in mcnp_simulations/analysis)."""
    found = sorted(glob.glob(os.path.join(PACKAGE, 'mcnp_simulations', 'analysis', 'crns_*.csv')))
    return found[0] if found else ''


_ap = argparse.ArgumentParser(description='Numbers of the regional extension quoted in the article')
_ap.add_argument('--tables', default=os.path.join(ROOT, 'tables'))
_ap.add_argument('--state', default=os.path.join(ROOT, 'run_state.json'))
_ap.add_argument('--validation', default=os.path.join(ROOT, 'validation', 'validation_stage_B.json'))
_ap.add_argument('--originals', default=_original_cases())
_ap.add_argument('--output', default=os.path.join(PACKAGE, 'data', 'tables', 'numbers_regional.json'))
ARGS = _ap.parse_args()
TAB, OUTPUT = ARGS.tables, ARGS.output

OXISOLS = ['LAT_MEDIO_BR', 'P2_LVdf_SP', 'F4_LVd_MG']
H_POOR = ['REF_SILICA', 'NEOSSOLO_QUARTZ']
NAME = {'LAT_MEDIO_BR': 'Average Oxisol', 'P2_LVdf_SP': 'LVdf, SP', 'F4_LVd_MG': 'LVAd-4, MG',
        'NEOSSOLO_QUARTZ': 'Quartzipsamment', 'REF_SILICA': 'Quartz matrix'}
SPECTRA = ['R1_NYC', 'R2_BA', 'R3_GO']


def read(name):
    with open(os.path.join(TAB, name), encoding='utf-8-sig') as f:
        return list(csv.DictReader([l for l in f if l.strip()], delimiter=';'))


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


def span(v, nd=1):
    v = [x for x in v if x == x]
    return [round(min(v), nd), round(max(v), nd)]


N = {}

# ---------------------------------------------------------------- Effect A (incident intensity)
efA = {(r['site'], r['method']): fl(r['factor (site / sea-level reference)'])
       for r in read('effect_A_intensity.csv')}
for s in ('BA', 'GO'):
    v = {m: x for (ss, m), x in efA.items() if ss == s}
    parma = v['PARMA J_down >0.1 MeV (ground, g=10)']
    gordon = v['Gordon/JEDEC: F_alt x BSYD (mean modulation)']
    hertle = [x for m, x in v.items() if m.startswith('Hertle')]
    every = [parma, gordon] + hertle
    N['efA_' + s] = dict(parma=round(parma, 3), gordon=round(gordon, 3), hertle=span(hertle, 3),
                         range=span(every, 2), parma_flux_10MeV=round(v['PARMA flux >10 MeV (ground, g=10)'], 3),
                         parma_1eV_10keV=round(v['PARMA flux 1 eV-10 keV (ground, g=10)'], 3))
N['efA_decomposition'] = {m: round(x, 3) for (s, m), x in efA.items() if s == 'decomposition'}
N['efA_solar_cycle'] = {s: round(x, 3) for (s, m), x in efA.items() if 'solar cycle' in m}
# decomposition at the ground from the PARMA grid (Fig. 8b; scripts/parma/generate_fa_grid.py): rigidity of the site at
# sea level, then altitude of the site at the rigidity of the site; the product is the F_A of the site
_grid = os.path.join(TAB, 'effect_A_parma_grid.json')
if os.path.isfile(_grid):
    _g = json.load(open(_grid, encoding='utf-8'))
    N['efA_decomposition_ground'] = dict(_g['decomposition'], check_table_S11=_g['check'])


def _rc_brazil(map_folder):
    """Range of Rc of the OTSO map (Fig. 8a) at the points of the 1-degree grid inside Brazil (Natural Earth)."""
    import numpy as np
    from matplotlib.path import Path
    geo = json.load(open(os.path.join(map_folder, 'south_america.geojson'), encoding='utf-8'))
    rings = []
    for f in geo['features']:
        if f['properties'].get('ADM0_A3') == 'BRA':
            g, c = f['geometry']['type'], f['geometry']['coordinates']
            rings += [c[0]] if g == 'Polygon' else [p[0] for p in c]
    M = np.genfromtxt(os.path.join(map_folder, 'rc_otso_2023-09-15.csv'), delimiter=',', names=True)
    xy = np.c_[M['lon'], M['lat']]
    inside = np.zeros(len(xy), bool)
    for a in rings:
        inside |= Path(np.asarray(a)).contains_points(xy)
    return float(M['Rc_GV'][inside].min()), float(M['Rc_GV'][inside].max()), int(inside.sum())


def _altitude_FA_1(rc, path):
    """Altitude (m) at which the F_A of the PARMA grid (Fig. 8b) equals 1, for the rigidity rc (interpolation in ln F)."""
    G = {}
    for r in read(os.path.basename(path)):
        if r['label'].startswith('g_'):
            G[(float(r['Rc_GV']), float(r['altitude_m']))] = float(r['F_A (relative to 2.15 GV at sea level, same W)'])
    rcs, alts = sorted({k[0] for k in G}), sorted({k[1] for k in G})
    i = max(1, min(len(rcs) - 1, sum(1 for x in rcs if x <= rc)))
    zs = []
    for col in (rcs[i - 1], rcs[i]):
        f = [G[(col, a)] for a in alts]
        j = next(k for k, v in enumerate(f) if v >= 1.0)
        za, zb, fa, fb = alts[j - 1], alts[j], math.log(f[j - 1]), math.log(f[j])
        zs.append(za - fa / (fb - fa) * (zb - za))
    t = (rc - rcs[i - 1]) / (rcs[i] - rcs[i - 1])
    return zs[0] + t * (zs[1] - zs[0])


_map = os.path.join(os.path.dirname(os.path.abspath(TAB)), 'data', 'map')
if not os.path.isdir(_map):                      # tables recomputed in another folder: the map of the package
    _map = os.path.join(ROOT, 'data', 'map')
if os.path.isdir(_map):
    try:
        lo, hi, npt = _rc_brazil(_map)
        N['rc_brazil'] = dict(min=round(lo, 2), max=round(hi, 2), points=npt, times_NYC=[round(lo / 2.15, 1), round(hi / 2.15, 1)])
        _path = os.path.join(TAB, 'effect_A_parma_grid.csv')
        if os.path.isfile(_path):
            N['rc_brazil']['altitude_FA_1_m'] = [round(_altitude_FA_1(lo, _path)), round(_altitude_FA_1(hi, _path))]
    except ImportError:
        pass

# ---------------------------------------------------------------- Effect B (spectral shape): dynamic range and ratios
shape = read('effect_B_shape.csv')
dD = {(r['soil'], r['spectrum'], r['window']): (fl(r['change of D (%)']), fl(r['sigma (%)'])) for r in shape}
N['dD_drf'] = {NAME[s]: {k: round(dD[(s, k, 'N_drf')][0], 2) for k in SPECTRA} for s in OXISOLS + H_POOR}
N['dD_sigma'] = span([dD[(s, k, 'N_drf')][1] for s in OXISOLS + H_POOR for k in SPECTRA], 2)
reg = {}
for s in OXISOLS + H_POOR:
    for k in ('R2_BA', 'R3_GO'):
        reg[(s, k)] = 100 * ((1 + dD[(s, k, 'N_drf')][0] / 100) / (1 + dD[(s, 'R1_NYC', 'N_drf')][0] / 100) - 1)
N['dD_drf_ranges'] = dict(
    R1_vs_R0_oxisols=span([dD[(s, 'R1_NYC', 'N_drf')][0] for s in OXISOLS], 1),
    R1_vs_R0_H_poor=span([dD[(s, 'R1_NYC', 'N_drf')][0] for s in H_POOR], 1),
    R23_vs_R0_oxisols=span([dD[(s, k, 'N_drf')][0] for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 1),
    R23_vs_R0_H_poor=span([dD[(s, k, 'N_drf')][0] for s in H_POOR for k in ('R2_BA', 'R3_GO')], 1),
    R23_vs_R1_oxisols=span([reg[(s, k)] for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 1),
    R23_vs_R1_H_poor=span([reg[(s, k)] for s in H_POOR for k in ('R2_BA', 'R3_GO')], 1),
    R23_vs_R0_all_N_epi=span([dD[(s, k, 'N_epi')][0] for s in OXISOLS + H_POOR for k in ('R2_BA', 'R3_GO')], 1))
ratios = read('effect_B_ratios.csv')
r_k1 = [fl(r['N_k/N_R1']) for r in ratios if r['window'] == 'N_drf' and r['spectrum'] in ('R2_BA', 'R3_GO')]
r_k0 = [fl(r['N_k/N_R0']) for r in ratios if r['window'] == 'N_drf' and r['spectrum'] == 'R1_NYC']
N['count_per_neutron'] = dict(R23_over_R1=span(r_k1, 3), R1_over_R0=span(r_k0, 3))

# ---------------------------------------------------------------- irrigation
irr = read('irrigation.csv')
I = {}
for r in irr:
    I[(r['soil'], r['spectrum'], r['window'])] = r
T = {}
TR = {}   # unrounded values, for the ranges
for s in OXISOLS + ['NEOSSOLO_QUARTZ']:
    for win in ('N_drf', 'N_epi'):
        for k in ['R0'] + SPECTRA:
            r = I[(s, k, win)]
            a, b = r['hours 1000 cph (range of F_A)'].split('-')
            TR[(s, win, k)] = dict(dN=fl(r['dN/N FC->threshold (%)']), S=fl(r['S (% per 0.01)']),
                                   t1000=fl(r['hours R_ref=1000 cph']), t1000_Amin=fl(a), t1000_Amax=fl(b),
                                   t1000_noA=fl(r['hours 1000 cph without F_A']))
for s in OXISOLS + ['NEOSSOLO_QUARTZ']:
    for win in ('N_drf', 'N_epi'):
        row = {}
        for k in ['R0'] + SPECTRA:
            r = I[(s, k, win)]
            a, b = r['hours 1000 cph (range of F_A)'].split('-')
            row[k] = dict(dN=round(fl(r['dN/N FC->threshold (%)']), 2), p16=round(fl(r['p16']), 2),
                          p84=round(fl(r['p84']), 2), S=round(fl(r['S (% per 0.01)']), 3),
                          t500=round(fl(r['hours R_ref=500 cph']), 1), t1000=round(fl(r['hours R_ref=1000 cph']), 1),
                          t2000=round(fl(r['hours R_ref=2000 cph']), 1), t1000_Amin=round(fl(a), 1),
                          t1000_Amax=round(fl(b), 1), t1000_noA=round(fl(r['hours 1000 cph without F_A']), 1),
                          thlim=fl(r['theta threshold']), fc=fl(r['FC']), pwp=fl(r['PWP']))
        T[(s, win)] = row
N['irrigation'] = {NAME[s] + ' ' + win: T[(s, win)] for (s, win) in T}


def rel(s, k, key, ref='R0', win='N_drf'):
    return 100 * (TR[(s, win, k)][key] / TR[(s, win, ref)][key] - 1)


N['irrigation_ranges'] = dict(
    signal_R1_vs_R0_oxisols=span([rel(s, 'R1_NYC', 'dN') for s in OXISOLS], 0),
    signal_R23_vs_R1_oxisols=span([rel(s, k, 'dN', 'R1_NYC') for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 1),
    signal_R23_vs_R0_oxisols=span([rel(s, k, 'dN') for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0),
    signal_R23_vs_R0_quartzipsamment=span([rel('NEOSSOLO_QUARTZ', k, 'dN') for k in ('R2_BA', 'R3_GO')], 1),
    t_R1_vs_R0_oxisols=span([rel(s, 'R1_NYC', 't1000') for s in OXISOLS], 0),
    t_noA_R23_vs_R1_oxisols=span([rel(s, k, 't1000_noA', 'R1_NYC') for s in OXISOLS
                                  for k in ('R2_BA', 'R3_GO')], 0),
    t_parma_R23_vs_R0_oxisols=span([rel(s, k, 't1000') for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0),
    t_Amax_R23_vs_R0_oxisols=span([100 * (TR[(s, 'N_drf', k)]['t1000_Amin'] / TR[(s, 'N_drf', 'R0')]['t1000'] - 1)
                                   for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0),
    t_all_R23_vs_R0_oxisols=span([rel(s, k, 't1000') for s in OXISOLS for k in ('R2_BA', 'R3_GO')] +
                                 [100 * (TR[(s, 'N_drf', k)]['t1000_Amin'] / TR[(s, 'N_drf', 'R0')]['t1000'] - 1)
                                  for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0),
    ratio_t_site_R0_parma=span([TR[(s, 'N_drf', k)]['t1000'] / TR[(s, 'N_drf', 'R0')]['t1000']
                                for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 2),
    ratio_t_site_R0_Amax=span([TR[(s, 'N_drf', k)]['t1000_Amin'] / TR[(s, 'N_drf', 'R0')]['t1000']
                               for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 2),
    S_R23_vs_R0_oxisols=span([rel(s, k, 'S') for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0),
    t_oxisols_sites_parma=span([TR[(s, 'N_drf', k)]['t1000'] for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 1),
    t_oxisols_sites_Amax=span([TR[(s, 'N_drf', k)]['t1000_Amin'] for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 1),
    t_oxisols_R0=span([TR[(s, 'N_drf', 'R0')]['t1000'] for s in OXISOLS], 1),
    signal_R1_vs_R0_quartzipsamment=round(rel('NEOSSOLO_QUARTZ', 'R1_NYC', 'dN'), 1),
    signal_R23_vs_R0_epi_oxisols=span([rel(s, k, 'dN', win='N_epi') for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 0))

# ---------------------------------------------------------------- D86 (neutrons that touched the soil)
d86 = read('D86.csv')
N['D86'] = dict(
    R1_vs_R0_cm=span([fl(r['difference (cm)']) for r in d86 if r['spectrum'] == 'R1_NYC'], 1),
    R1_vs_R0_pct=span([fl(r['difference (%)']) for r in d86 if r['spectrum'] == 'R1_NYC'], 0),
    R23_vs_R0_cm=span([fl(r['difference (cm)']) for r in d86 if r['spectrum'] in ('R2_BA', 'R3_GO')], 1),
    R23_vs_R0_pct=span([fl(r['difference (%)']) for r in d86 if r['spectrum'] in ('R2_BA', 'R3_GO')], 0))
m = {(r['soil'], r['theta'], r['spectrum']): fl(r['D86 (cm)']) for r in d86}
N['D86']['R23_vs_R1_pct'] = span([100 * (m[(s, t, k)] / m[(s, t, 'R1_NYC')] - 1)
                                  for (s, t, k) in m if k in ('R2_BA', 'R3_GO')], 1)
N['D86']['average_oxisol_025'] = {r['spectrum']: [fl(r['D86 R0 (cm)']), fl(r['D86 (cm)'])] for r in d86
                                  if r['soil'] == 'LAT_MEDIO_BR' and r['theta'] in ('0.25',)}

# ---------------------------------------------------------------- universal curve in w_H
uw = {(r['spectrum'], r['window']): r for r in read('universal_wH.csv')}
N['universal_wH'] = {k: dict(rms_fixed=round(fl(uw[(k, 'N_drf')]['rms residual (%)']), 2),
                             max_fixed=round(fl(uw[(k, 'N_drf')]['max |residual| (%)']), 1),
                             a=round(fl(uw[(k, 'N_drf')]['a free']), 5), q=round(fl(uw[(k, 'N_drf')]['q free']), 3),
                             rms_free=round(fl(uw[(k, 'N_drf')]['rms residual a,q free (%)']), 2))
                     for k in ['R0'] + SPECTRA}

# ---------------------------------------------------------------- Desilets / UTS
du = {(r['soil'], r['spectrum'], r['window']): r for r in read('desilets_uts.csv')}
N['desilets_rmse_drf'] = {NAME[s]: {k: round(fl(du[(s, k, 'N_drf')]['RMSE Desilets/TECDOC with LW']), 3)
                                    for k in ['R0'] + SPECTRA} for s in OXISOLS}
N['uts_rmse_drf'] = {NAME[s]: {k: round(fl(du[(s, k, 'N_drf')]['RMSE UTS']), 3) for k in ['R0'] + SPECTRA}
                     for s in OXISOLS}

# ---------------------------------------------------------------- energy groups
ge = [r for r in read('energy_groups.csv') if r['window'] == 'N_drf']
cont = {}
for r in ge:
    if r['soil'] == 'LAT_MEDIO_BR' and r['theta'] == '0.25' and r['spectrum'] in ('R0', 'R1_NYC', 'R2_BA'):
        cont[r['spectrum']] = {g: round(100 * fl(r['contribution ' + g]), 1) for g in ('G3', 'G4', 'G5', 'G6', 'G7')}
N['groups_contrib_average_025'] = cont
add = [100 * (fl(r['N including G1-G2 (full range)']) / fl(r['N folded (>=0.1 MeV)']) - 1) for r in ge
       if r['spectrum'] in SPECTRA and r['N including G1-G2 (full range)'] not in ('', 'nan')]
N['groups_G1G2_increase_pct'] = span(add, 2)
g6 = [100 * fl(r['contribution G6']) for r in ge if r['spectrum'] in SPECTRA]
N['groups_G6_range_pct'] = span(g6, 0)
fold = read('groups_folded_vs_direct.csv')
N['folded_vs_direct'] = {k: span([fl(r['difference (%)']) for r in fold if r['spectrum'] == k and r['window'] == 'N_drf'], 1)
                         for k in ['R0'] + SPECTRA}
N['folded_vs_direct_z_R1'] = span([abs(fl(r['z'])) for r in fold if r['spectrum'] == 'R1_NYC' and r['window'] == 'N_drf'], 1)
xs = {}
for r in ge:
    if r['soil'] == 'LAT_MEDIO_BR' and r['window'] == 'N_drf':
        xs.setdefault(r['spectrum'], {})[r['theta']] = fl(r['N folded (>=0.1 MeV)'])
N['scenarios_folded_D'] = {k: round(100 * ((v['0.1'] / v['0.4']) / (xs['R1_NYC']['0.1'] / xs['R1_NYC']['0.4']) - 1), 2)
                           for k, v in xs.items() if '0.1' in v and '0.4' in v}

# ---------------------------------------------------------------- sites
sit = read('sites_irrigation.csv')
S = {}
for r in sit:
    if r['window'] != 'N_drf':
        continue
    a, b = r['hours 1000 cph (range of F_A)'].split('-')
    key = '%s|%s|%s|%s' % (r['site'], r['spectrum'], r['soil'], 'Cunha' if 'Cunha' in r['retention'] else 'database')
    S[key] = dict(config=r['configuration'], P=fl(r['pressure (hPa)']), thlim=fl(r['theta threshold']), fc=fl(r['FC']),
                  pwp=fl(r['PWP']), dN=round(fl(r['dN/N FC->threshold (%)']), 2), p16=round(fl(r['p16']), 2),
                  p84=round(fl(r['p84']), 2), S=round(fl(r['S (% per 0.01)']), 3),
                  t1000=round(fl(r['hours R_ref=1000 cph']), 2), t1000_Amin=round(fl(a), 2),
                  t1000_Amax=round(fl(b), 2), t500=round(fl(r['hours R_ref=500 cph']), 2),
                  t2000=round(fl(r['hours R_ref=2000 cph']), 2), noA=round(fl(r['hours 1000 cph without F_A']), 2),
                  D86=round(fl(r['D86 at threshold (cm)']), 1), fatm=round(fl(r['atm. factor (S6)']), 3))
N['sites'] = S

# ---------------------------------------------------------------- validation and campaign
vb = json.load(open(ARGS.validation, encoding='utf-8'))
N['validation_B'] = {t['code']: dict(status=t['status'], detail=t['detail']) for t in vb['tests']}
state = json.load(open(ARGS.state, encoding='utf-8'))
ok = [x for x in state.values() if x.get('status') == 'ok']
camp = {k: x for k, x in state.items() if x.get('status') == 'ok'}
N['campaign'] = dict(cases=len(ok), histories=sum(int(x.get('nps') or 0) for x in ok),
                     cpu_hours=round(sum(float(x.get('time_s') or 0) for x in ok) / 3600.0, 0),
                     truncated=sum(1 for x in ok if x.get('accepted_lower_precision')),
                     error_M=span([100 * x['rel_error'] for k, x in camp.items() if k.startswith('M_')], 2),
                     error_sites=span([100 * x['rel_error'] for k, x in camp.items() if k.startswith(('ES_', 'ESP_'))], 2),
                     nps_M=span([x['nps'] / 1e6 for k, x in camp.items() if k.startswith('M_')], 1),
                     nps_sites=span([x['nps'] / 1e6 for k, x in camp.items() if k.startswith(('ES_', 'ESP_'))], 1),
                     nps_EG=span([x['nps'] / 1e6 for k, x in camp.items() if k.startswith('EG_')], 2))

# ---------------------------------------------------------------- additional numbers quoted in the text
X = {}
# (1) gap to the UTS 'MCNP drf' in quartz: N(0.10)/N(0.40) = 1.508 in the UTS (manuscript, Section 3.1)
D_UTS = 1.508
Dq = {r['spectrum']: fl(r['D spectrum']) for r in shape if r['soil'] == 'REF_SILICA' and r['window'] == 'N_drf'}
Dq['R0'] = [fl(r['D R0 = N(low)/N(high)']) for r in shape if r['soil'] == 'REF_SILICA' and r['window'] == 'N_drf'][0]
X['quartz_D_drf'] = {k: round(v, 3) for k, v in Dq.items()}
X['quartz_less_than_UTS_pct'] = {k: round(100 * (1 - (v - 1) / (D_UTS - 1)), 0) for k, v in Dq.items()}
# (2) decomposition of the counting time in the average Oxisol: model (R0 -> R1), regional shape (R1 -> Rk without F_A),
#     intensity (F_A)
dec = {}
for s in OXISOLS:
    for k in ('R2_BA', 'R3_GO'):
        t0 = TR[(s, 'N_drf', 'R0')]['t1000']
        t1 = TR[(s, 'N_drf', 'R1_NYC')]['t1000']
        ts = TR[(s, 'N_drf', k)]['t1000_noA']
        tp = TR[(s, 'N_drf', k)]['t1000']
        tm = TR[(s, 'N_drf', k)]['t1000_Amin']
        dec['%s|%s' % (NAME[s], k)] = dict(R0=round(t0, 1), R1=round(t1, 1), no_A=round(ts, 1), PARMA=round(tp, 1),
                                           A_max=round(tm, 1),
                                           model_pct=round(100 * (t1 / t0 - 1), 1),
                                           regional_shape_pct=round(100 * (ts / t1 - 1), 1),
                                           intensity_PARMA_pct=round(100 * (tp / ts - 1), 1),
                                           intensity_max_pct=round(100 * (tm / ts - 1), 1))
X['time_decomposition'] = dec
# (3) fraction of the direct change of shape (D) reproduced by the folding by groups (average Oxisol, N_drf)
Dm = {r['spectrum']: fl(r['D spectrum']) for r in shape if r['soil'] == 'LAT_MEDIO_BR' and r['window'] == 'N_drf'}
Dm['R0'] = [fl(r['D R0 = N(low)/N(high)']) for r in shape if r['soil'] == 'LAT_MEDIO_BR' and r['window'] == 'N_drf'][0]
dir_ = {k: 100 * (Dm[k] / Dm['R1_NYC'] - 1) for k in ('R0', 'R2_BA', 'R3_GO')}
X['D_direct_vs_folded'] = {k: dict(direct=round(dir_[k], 2), folded=N['scenarios_folded_D'][k],
                                   fraction=round(N['scenarios_folded_D'][k] / dir_[k], 2)) for k in dir_}
# (4) RMSE of Desilets and of the UTS in the H-poor soils
X['desilets_rmse_drf_H_poor'] = {NAME[s]: {k: round(fl(du[(s, k, 'N_drf')]['RMSE Desilets/TECDOC with LW']), 3)
                                           for k in ['R0'] + SPECTRA} for s in H_POOR}
X['uts_rmse_drf_H_poor'] = {NAME[s]: {k: round(fl(du[(s, k, 'N_drf')]['RMSE UTS']), 3) for k in ['R0'] + SPECTRA}
                            for s in H_POOR}
X['desilets_reduction_oxisols'] = span([fl(du[(s, 'R0', 'N_drf')]['RMSE Desilets/TECDOC with LW']) -
                                        fl(du[(s, k, 'N_drf')]['RMSE Desilets/TECDOC with LW'])
                                        for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 3)
X['uts_reduction_oxisols'] = span([fl(du[(s, 'R0', 'N_drf')]['RMSE UTS']) - fl(du[(s, k, 'N_drf')]['RMSE UTS'])
                                   for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 3)
X['desilets_oxisols_sites'] = span([fl(du[(s, k, 'N_drf')]['RMSE Desilets/TECDOC with LW'])
                                    for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 3)
X['uts_oxisols_sites'] = span([fl(du[(s, k, 'N_drf')]['RMSE UTS']) for s in OXISOLS for k in ('R2_BA', 'R3_GO')], 3)
X['desilets_oxisols_R0'] = span([fl(du[(s, 'R0', 'N_drf')]['RMSE Desilets/TECDOC with LW']) for s in OXISOLS], 3)
X['uts_oxisols_R0'] = span([fl(du[(s, 'R0', 'N_drf')]['RMSE UTS']) for s in OXISOLS], 3)
# (5) contribution of R3 in the average Oxisol, theta = 0.25
for r in ge:
    if r['soil'] == 'LAT_MEDIO_BR' and r['theta'] == '0.25' and r['spectrum'] == 'R3_GO':
        N['groups_contrib_average_025']['R3_GO'] = {g: round(100 * fl(r['contribution ' + g]), 1)
                                                    for g in ('G3', 'G4', 'G5', 'G6', 'G7')}
# (6) D86: Oxisols only and H-poor soils only
X['D86_R23_vs_R0_oxisols_pct'] = span([fl(r['difference (%)']) for r in d86 if r['spectrum'] in ('R2_BA', 'R3_GO')
                                       and r['soil'] in OXISOLS], 0)
X['D86_R23_vs_R0_oxisols_cm'] = span([fl(r['difference (cm)']) for r in d86 if r['spectrum'] in ('R2_BA', 'R3_GO')
                                      and r['soil'] in OXISOLS], 1)
X['D86_R23_vs_R0_H_poor_pct'] = span([fl(r['difference (%)']) for r in d86 if r['spectrum'] in ('R2_BA', 'R3_GO')
                                      and r['soil'] in H_POOR], 0)
# (7) counting time of the Quartzipsamment with the fields of the sites
X['t_quartzipsamment'] = {k: round(TR[('NEOSSOLO_QUARTZ', 'N_drf', k)]['t1000'], 2) for k in ['R0'] + SPECTRA}
X['t_quartzipsamment_R23_vs_R0_pct'] = span([rel('NEOSSOLO_QUARTZ', k, 't1000') for k in ('R2_BA', 'R3_GO')], 0)
# (8) replicas (another seed, current installation) against the published original cases (table of the original
#     campaign, 4 significant figures). In that table the first column is the case ID; the detector counts are the
#     columns 'N drf' and 'N epi'.
ORIG = ARGS.originals
if ORIG and os.path.exists(ORIG):
    with open(ORIG, encoding='utf-8-sig') as fo:
        _rd = csv.DictReader(fo, delimiter=';')
        _id = _rd.fieldnames[0]
        _col = {c.lower().replace('_', ' '): c for c in _rd.fieldnames}
        orig = {r[_id]: r for r in _rd}
    N_DRF, N_EPI = _col['n drf'], _col['n epi']
    reg_ = {r['id']: r for r in read('regional_cases.csv')}
    rep = {}
    for rid in ('VR_S1_LAT_MEDIO_BR_t025', 'VS8_base_t010', 'VS8_base_t040'):
        r = reg_[rid]
        o = orig[r['R0 base']]
        rep[rid] = dict(drf_pct=round(100 * (fl(r['N_drf']) / fl(o[N_DRF]) - 1), 2),
                        epi_pct=round(100 * (fl(r['N_epi']) / fl(o[N_EPI]) - 1), 2))
    b10, b40 = reg_['VS8_base_t010'], reg_['VS8_base_t040']
    o10, o40 = orig['S1_LAT_MEDIO_BR_t010'], orig['S1_LAT_MEDIO_BR_t040']
    rep['D_drf_replica_over_original_pct'] = round(100 * ((fl(b10['N_drf']) / fl(b40['N_drf'])) /
                                                         (fl(o10[N_DRF]) / fl(o40[N_DRF])) - 1), 2)
    rep['D_epi_replica_over_original_pct'] = round(100 * ((fl(b10['N_epi']) / fl(b40['N_epi'])) /
                                                         (fl(o10[N_EPI]) / fl(o40[N_EPI])) - 1), 2)
    X['replicas_vs_original'] = rep
N['extra'] = X

json.dump(N, open(OUTPUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('written:', OUTPUT)

"""Further numbers quoted in the text: S2 counterfactual, agronomic metrics, D86/z* by group, deviation from the
universal calibration of Franz et al. (2013), excluded dry cases, S6/S8 detector numbers, counting-time
uncertainty and the irrigation signal under the published functions. Prints a digest and stores them in
data/tables/numbers_main.json under 'additional'."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, csv
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa
import numpy as np

NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
R = {}
rng = lambda v: (float(np.min(v)), float(np.max(v)), float(np.median(v)))

# --- S2 counterfactual: hydrogen removed and remaining
s2 = {}
for soil in ('LAT_MEDIO_BR', 'F4_LVd_MG', 'P2_LVdf_SP', 'P3_LVwf_SP'):
    c1 = [c for c in cs if c['soil'] == soil and c['study'] == 'S1'][0]
    c2 = [c for c in cs if c['soil'] == soil and c['study'] == 'S2'][0]
    th2 = sorted(set(c['theta'] for c in cs if c['soil'] == soil and c['study'] == 'S2'))
    s2[soil] = dict(LW=c1['LW'], H_dry_gkg=1000 * c1['H_gg'], H_removed_gkg=1000 * (c1['H_gg'] - c2['H_gg']),
                    H_left_gkg=1000 * c2['H_gg'], LW_S2=c2['LW'], theta_S2=th2, rho=c1['rho_bd'])
R['S2'] = s2
print('S2', json.dumps(s2, indent=0, default=float))

# --- agronomic metrics
ag = NUM['agro']
ox = [l for l in ag if l['group'] == 'oxisol' and l['soil'] != 'P4_LBd_PR']
oxm = [l for l in ox if not l['estimated_retention']]
oxe = [l for l in ox if l['estimated_retention']]
def col(ls, f): return [f(l) for l in ls]
A = {}
for name, ls in (('ox12', ox), ('ox_measured', oxm), ('ox_estimated', oxe)):
    A[name] = dict(n=len(ls), soils=[l['soil'] for l in ls],
                   dN=rng(col(ls, lambda l: l['N_drf']['dN_pct'])), dN_epi=rng(col(ls, lambda l: l['N_epi']['dN_pct'])),
                   S=rng(col(ls, lambda l: l['N_drf']['S_pct_per_001'])),
                   h1000=rng(col(ls, lambda l: l['N_drf']['hours']['1000'])), h500=rng(col(ls, lambda l: l['N_drf']['hours']['500'])),
                   h2000=rng(col(ls, lambda l: l['N_drf']['hours']['2000'])),
                   epi_ratio=rng(col(ls, lambda l: l['N_epi']['hours']['1000'] / l['N_drf']['hours']['1000'])),
                   sig_theta=rng(col(ls, lambda l: l['N_drf']['sig_theta_24h']['1000'])),
                   sig_mm=rng(col(ls, lambda l: l['N_drf']['sig_mm_24h']['1000'])),
                   aw_mm=rng(col(ls, lambda l: l['aw'] * l['D86_lim'] * 10)),
                   band2s_pct=rng(col(ls, lambda l: 100 * 2 * l['N_drf']['sig_mm_24h']['1000'] / (l['aw'] * l['D86_lim'] * 10))),
                   D86lim=rng(col(ls, lambda l: l['D86_lim'])),
                   bias_with=rng(col(ls, lambda l: l['N_drf']['bias_lim_with_LW'])), bias_without=rng(col(ls, lambda l: l['N_drf']['bias_lim_no_LW'])),
                   bias_with_pct=rng(col(ls, lambda l: 100 * l['N_drf']['bias_lim_with_LW'] / (l['fc'] - l['theta_lim']))),
                   bias_without_pct=rng(col(ls, lambda l: 100 * l['N_drf']['bias_lim_no_LW'] / (l['fc'] - l['theta_lim']))),
                   rmse_with=rng(col(ls, lambda l: l['N_drf']['rmse_range_with_LW'])), rmse_without=rng(col(ls, lambda l: l['N_drf']['rmse_range_no_LW'])),
                   epi_bias_with=rng(col(ls, lambda l: l['N_epi']['bias_lim_with_LW'])), epi_bias_without=rng(col(ls, lambda l: l['N_epi']['bias_lim_no_LW'])))
alls = [l for l in ag if l['soil'] != 'P4_LBd_PR']
A['all16_epi_ratio'] = rng(col(alls, lambda l: l['N_epi']['hours']['1000'] / l['N_drf']['hours']['1000']))
oth = {l['soil']: dict(dN=l['N_drf']['dN_pct'], h1000=l['N_drf']['hours']['1000'], h500=l['N_drf']['hours']['500'], h2000=l['N_drf']['hours']['2000'],
                       epi_h=l['N_epi']['hours']['1000'], sig_theta=l['N_drf']['sig_theta_24h']['1000'], sig_mm=l['N_drf']['sig_mm_24h']['1000'],
                       aw_mm=l['aw'] * l['D86_lim'] * 10, band2s_pct=100 * 2 * l['N_drf']['sig_mm_24h']['1000'] / (l['aw'] * l['D86_lim'] * 10),
                       D86lim=l['D86_lim'], dN_epi=l['N_epi']['dN_pct'], S=l['N_drf']['S_pct_per_001'])
       for l in ag if l['group'] != 'oxisol' or l['soil'] == 'P4_LBd_PR'}
A['others'] = oth
R['agro'] = A
for k, v in A.items():
    print(k, json.dumps(v, default=float)[:1500])

# --- D86/z* by group
G = {}
for c in cs:
    if c['study'] in ('S0', 'S1') and c['zstar'] == c['zstar'] and c['D86s'] == c['D86s'] and c['theta'] > 0:
        g = soil_db[c['soil']].get('group') if c['soil'] in soil_db else '?'
        G.setdefault(g, []).append((c['D86s'] / c['zstar'], c['rho_bd'], c['soil'], c['theta']))
R['d86_z'] = {g: dict(n=len(v), mean=float(np.mean([x[0] for x in v])), min=float(min(x[0] for x in v)), max=float(max(x[0] for x in v)))
              for g, v in G.items()}
lowr = [x for x in G['oxisol'] if x[1] < 0.95]
R['d86_z_lowrho'] = [(x[2], x[3], round(x[0], 3)) for x in lowr]
print('D86/z*', R['d86_z'])
print('low rho', R['d86_z_lowrho'])

# --- Franz deviation (from franz_hmf.csv), Brazilian theta >= 0.05 and dry
fr = list(csv.DictReader(open(_os.path.join(_ROOT, 'mcnp_simulations') + '/analysis/franz_hmf.csv',
                              encoding='utf-8-sig'), delimiter=';'))
print('franz cols', list(fr[0].keys()))
def fz(r, k):
    try: return float(r[k])
    except Exception: return float('nan')
us = [fz(r, 'deviation (%)') for r in fr if r['study'] == 'S0']
br = [r for r in fr if r['study'] in ('S1', 'S2')]
thk = [k for k in fr[0].keys() if 'theta' in k.lower()][0]
brw = [fz(r, 'deviation (%)') for r in br if fz(r, thk) >= 0.05]
brd = [fz(r, 'deviation (%)') for r in br if fz(r, thk) < 0.05]
R['franz'] = dict(us=rng(us) + (float(np.mean(us)),), br_wet=rng(brw) + (float(np.mean(brw)),), br_dry=rng(brd) + (float(np.mean(brd)),), n=(len(us), len(brw), len(brd)))
print('franz', R['franz'])

# --- excluded dry cases (wH <= 0.4 %)
p = NUM['universal_drf']['p']
exc = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') is not None and c['soil'] != 'AGUA'
       and not c['meta'].get('theta_profile') and c['wH'] <= 0.004]
R['excluded'] = sorted([(c['id'], 100 * c['wH'], 100 * (c['N_drf'] / hyp(c['wH'], *p) - 1)) for c in exc], key=lambda t: t[1])
print('excluded', R['excluded'])

# --- S8 / S6 detector numbers
def ratio(cid1, cid2, win): return by[cid1][win] / by[cid2][win]
s8 = {}
for c in cs:
    if c['study'] == 'S8':
        s8.setdefault(c['id'].rsplit('_t', 1)[0], {})[c['theta']] = c
base = {c['theta']: c for c in cs if c['soil'] == 'LAT_MEDIO_BR' and c['study'] == 'S1'}
S8 = {}
for k, d in s8.items():
    if 0.1 in d and 0.4 in d:
        for win in ('N_drf', 'N_epi', 'N_thl', 'N_therm'):
            rb_ = base[0.1][win] / base[0.4][win]; rv = d[0.1][win] / d[0.4][win]
            S8.setdefault(k, {})[win] = dict(base=rb_, var=rv, change_pct=100 * (rv / rb_ - 1))
        S8[k]['D86'] = (base[0.1]['D86s'], d[0.1]['D86s'])
R['S8'] = S8
for k, v in S8.items():
    print('S8', k, {j: round(x['change_pct'], 2) for j, x in v.items() if j != 'D86'}, v['D86'])
S6 = {}
for c in cs:
    if c['study'] == 'S6':
        b = base.get(c['theta'])
        if b:
            S6[c['id']] = {win: 100 * (c[win] / b[win] - 1) for win in ('N_drf', 'N_epi', 'N_thl', 'N_therm')}
R['S6'] = S6
for k, v in S6.items():
    print('S6', k, {j: round(x, 2) for j, x in v.items()})

# --- counting-time uncertainty from the simulation statistics (perturb N within 1 sigma, refit)
rs = np.random.default_rng(1)
unc = {}
for l in ox + [l for l in ag if l['group'] != 'oxisol']:
    if l['study'] != 'S1':
        continue
    pts = series(l['soil'], 'S1', 'N_drf')
    th = np.array([q[0] for q in pts]); N = np.array([q[1] for q in pts]); e = np.array([q[2] for q in pts])
    tl, fc = l['theta_lim'], l['fc']
    ts = []
    for _ in range(300):
        Np = N * (1 + e * rs.standard_normal(len(N)))
        try:
            pp = fit_hyperbola([(a, b) for a, b in zip(th, Np)])
        except Exception:
            continue
        dN = hyp(tl, *pp) / hyp(fc, *pp) - 1
        ts.append((2 / dN) ** 2)
    ts = np.array(ts)
    t0 = (2 / (l['N_drf']['dN_pct'] / 100)) ** 2
    unc[l['soil']] = dict(n_pts=len(th), rel_sd_pct=100 * ts.std() / t0, p16=100 * (np.percentile(ts, 16) / t0 - 1), p84=100 * (np.percentile(ts, 84) / t0 - 1))
R['t_uncertainty'] = unc
for k, v in unc.items():
    print('t unc', k, {a: round(b, 1) for a, b in v.items()})

# --- sensitivity of the irrigation signal under the published functions (additive LW, SOC)
sf = {}
for l in ag:
    rb, lw, soc, fc, tl = l['rho_bd'], l['LW'], l['SOCeq'] or 0, l['fc'], l['theta_lim']
    dsim = l['N_drf']['dN_pct'] / 100
    du = uts(tl, rb, lw, soc, 'MCNP drf') / uts(fc, rb, lw, soc, 'MCNP drf') - 1
    dd = desilets_g(tl, rb, lw, soc) / desilets_g(fc, rb, lw, soc) - 1
    sf[l['soil']] = dict(group=l['group'], dN_sim=dsim, dN_uts=du, dN_des=dd, t_uts_over_sim=(dsim / du) ** 2, t_des_over_sim=(dsim / dd) ** 2)
R['signal_published'] = sf
oxk = [k for k, v in sf.items() if v['group'] == 'oxisol' and k != 'P4_LBd_PR']
print('UTS/sim time factor Oxisols', rng([sf[k]['t_uts_over_sim'] for k in oxk]), 'dN ratio', rng([sf[k]['dN_uts'] / sf[k]['dN_sim'] for k in oxk]))
print('Des/sim time factor Oxisols', rng([sf[k]['t_des_over_sim'] for k in oxk]), 'dN ratio', rng([sf[k]['dN_des'] / sf[k]['dN_sim'] for k in oxk]))
print('others', {k: (round(v['t_uts_over_sim'], 2), round(v['t_des_over_sim'], 2)) for k, v in sf.items() if v['group'] != 'oxisol'})

NUM['additional'] = R
json.dump(NUM, open(OUT + '/tables/numbers_main.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)

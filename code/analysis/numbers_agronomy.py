"""Agronomic feasibility, structural water, sensing depth and confounders (adds to data/tables/numbers_main.json)."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, csv
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa
soil_db, _mod = S.load_soil_db(P + '/soil_data')
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))

SIGNALS = {'N_drf': 'moderated detector (drf)', 'N_epi': 'epithermal flux'}
REF = {j: {p[0]: p[1] for p in series('REF_SILICA', window=j)}[0.2] for j in SIGNALS}
F_DEP, K = 0.5, 2.0
RATES = (500.0, 1000.0, 2000.0)

def d86_at(soil, th, study='S1'):
    pts = sorted([(c['theta'], c['D86s']) for c in cs if c['soil'] == soil and c['study'] == study
                  and not c['meta'].get('theta_profile')])
    return float(np.interp(th, [p[0] for p in pts], [p[1] for p in pts]))

# --- S7 site runs used local pressure/humidity; with a fixed source this only changes the air
# transport (S6). Rescale their absolute rate to the reference atmosphere (1013.25 hPa, 15 g m-3).
def _r(cid, win):
    return by[cid][win]
def atm_factor(win, P, h):
    rP = np.mean([_r('S6_LAT_MEDIO_BR_p925_t010', win) / _r('S1_LAT_MEDIO_BR_t010', win),
                  _r('S6_LAT_MEDIO_BR_p925_t030', win) / _r('S1_LAT_MEDIO_BR_t030', win)])
    r20 = _r('S6_LAT_MEDIO_BR_h20_t030', win) / _r('S1_LAT_MEDIO_BR_t030', win)
    r10 = _r('S6_LAT_MEDIO_BR_h10_t030', win) / _r('S1_LAT_MEDIO_BR_t030', win)
    fP = 1 + (rP - 1) * (1013.25 - P) / (1013.25 - 925.0)
    fh = 1 + (r20 - 1) * (h - 15.0) / 5.0 if h >= 15 else 1 + (r10 - 1) * (15.0 - h) / 5.0
    return fP * fh
ATM = {}
agro = []
for study in ('S1', 'S7'):
    soils = sorted(set(c['soil'] for c in cs if c['study'] == study))
    for soil in soils:
        s = soil_db[soil]
        if s.get('group') == 'reference':
            continue
        estimated = s.get('pwp') is None
        if estimated:
            r = _mod.estimated_retention(s.get('clay', 300), s.get('group', 'oxisol'))
            pwp, fc = r['pwp'], r['fc10']
        else:
            pwp, fc = s.get('pwp'), s.get('fc10')
        aw = fc - pwp; tl = fc - F_DEP * aw
        comp = [c for c in cs if c['soil'] == soil and c['study'] == study][0]
        row = dict(study=study, soil=soil, group=s.get('group'), estimated_retention=estimated, name=s.get('name'), source=s.get('source'),
                   clay=s.get('clay'), rho_bd=s.get('rho_bd'), LW=comp['LW'], SOCeq=comp['SOCeq'],
                   LW_vol=comp['LW'] * s.get('rho_bd'), Fe_gkg=comp['Fe'] * 1000, pwp=pwp, fc=fc, aw=aw, theta_lim=tl,
                   wH_fc=(comp['H_gg'] * s.get('rho_bd') + 0.1119 * fc) / (s.get('rho_bd') + fc),
                   D86_lim=d86_at(soil, tl, study))
        for j in SIGNALS:
            pts = series(soil, study, j)
            p = fit_hyperbola(pts)
            f = lambda t: hyp(t, *p)
            dN = f(tl) / f(fc) - 1
            sens = -(f(tl + 1e-3) - f(tl - 1e-3)) / 2e-3 / f(tl)          # per m3/m3
            n = (K / dN) ** 2
            rel = f(tl) / REF[j]                                        # rate relative to the reference soil (0.20)
            if study == 'S7':
                at = comp['meta'].get('atmosphere', {})
                fa = atm_factor(j, at.get('pressure_hpa', 1013.25), at.get('humidity_g_m3', 15.0))
                ATM[(soil, j)] = fa
                rel = rel / fa
            row[j] = dict(dN_pct=100 * dN, S_pct_per_001=100 * sens * 0.01, counts=n, rel_rate=rel,
                          hours={str(int(R)): n / (R * rel) for R in RATES},
                          sig_theta_24h={str(int(R)): (1 / math.sqrt(R * rel * 24)) / sens for R in RATES},
                          sig_mm_24h={str(int(R)): (1 / math.sqrt(R * rel * 24)) / sens * row['D86_lim'] * 10 for R in RATES})
            # standard function (TECDOC) with and without LW, calibrated at one point (FC)
            rb = s.get('rho_bd'); lw = comp['LW']; soc = comp['SOCeq']
            for tag, lw_ in (('with_LW', lw), ('no_LW', 0.0)):
                N0 = f(fc) / desilets_g(fc, rb, lw_, soc)
                x = f(tl) / N0 - A.TECDOC_1809[1]
                est = rb * (A.TECDOC_1809[0] / x - A.TECDOC_1809[2] - lw_ - soc) if x > 0 else float('nan')
                row[j]['bias_lim_' + tag] = est - tl
                # RMSE over the whole simulated range with fitted N0
                th = np.array([q[0] for q in pts]); N = np.array([q[1] for q in pts])
                g = np.array([desilets_g(t, rb, lw_, soc) for t in th])
                N0f = np.sum(N * g / N**2) / np.sum(g * g / N**2)
                xs = N / N0f - A.TECDOC_1809[1]
                e = rb * (A.TECDOC_1809[0] / xs - A.TECDOC_1809[2] - lw_ - soc) - th
                row[j]['rmse_range_' + tag] = float(np.sqrt(np.mean(e[th > 0.0]**2))) if np.any(th > 0) else float('nan')
        agro.append(row)

# ---------------------------------------------------------------- structural water: equivalence factor
def inv_interp(pts, n):
    """theta at which the series (increasing theta, decreasing N) equals n; interpolation in log N."""
    th = np.array([p[0] for p in pts]); lN = np.log([p[1] for p in pts])
    if not (lN[-1] <= math.log(n) <= lN[0]):
        return float('nan')
    return float(np.interp(-math.log(n), -lN, th))
eqv = []
for soil in ('LAT_MEDIO_BR', 'F4_LVd_MG', 'P2_LVdf_SP', 'P3_LVwf_SP'):
    for j in ('N_epi', 'N_drf'):
        with_lw = series(soil, 'S1', j); no_lw = [q for q in series(soil, 'S2', j) if q[0] > 0]
        c0 = with_lw[0][3]; rb = c0['rho_bd']; Hg = c0['H_gg']; Hg_no_lw = no_lw[0][3]['H_gg']
        expected = (Hg - Hg_no_lw) * rb / 0.1119
        p_no_lw = fit_hyperbola(no_lw)
        def inv_fit(n, p=p_no_lw):
            try:
                return brentq(lambda t: hyp(t, *p) - n, 0.0, 1.5)
            except ValueError:
                return float('nan')
        for th, n, e, c in with_lw:
            th_eq = inv_fit(n)
            wH = (Hg * rb + 0.1119 * th) / (rb + th)
            th_pred = (wH * rb - Hg_no_lw * rb) / (0.1119 - wH)
            eqv.append(dict(soil=soil, window=j, theta=th, theta_eq=th_eq, factor_sim=(th_eq - th) / expected,
                            factor_wH=(th_pred - th) / expected, LW_vol=expected,
                            theta_eq_interp=inv_interp(no_lw, n), inside=bool(th_eq <= max(q[0] for q in no_lw) + 1e-9)))

# ---------------------------------------------------------------- conversion function in the hydrogen mass fraction (leave one soil out)
def g_w(w, a, q):
    return (a + q * w) / (a + w)
def conv_test(window):
    base = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA'
            and not c['meta'].get('theta_profile') and c['wH'] > 0.004]
    out = []
    test_soils = sorted(set(c['soil'] for c in base if c['study'] in ('S0', 'S1')))
    for st in test_soils:
        training = [c for c in base if c['soil'] != st]
        x = np.array([c['wH'] for c in training]); y = np.array([c[window] for c in training])
        yscale = y.max()
        pu, _ = curve_fit(hyp, x, y / yscale, p0=[1.0, 0.006, 0.25], maxfev=50000); pu[0] *= yscale
        a, q = pu[1], pu[2]
        test = sorted([c for c in base if c['soil'] == st and c['study'] in ('S0', 'S1')], key=lambda c: c['theta'])
        if len(test) < 3:
            continue
        sb = soil_db[st]; rb = test[0]['rho_bd']; Hg = test[0]['H_gg']
        if sb.get('pwp') is not None:
            tcal = sb.get('fc10')
        else:
            tcal = 0.25
        # calibration point = case closest to tcal
        ccal = min(test, key=lambda c: abs(c['theta'] - tcal))
        Ns = ccal[window] / g_w(ccal['wH'], a, q)
        errs_w, errs_d, errs_u = [], [], []
        lw, soc = test[0]['LW'] or 0.0, test[0]['SOCeq'] or 0.0
        Nd = ccal[window] / desilets_g(ccal['theta'], rb, lw, soc)
        Nu = ccal[window] / uts(ccal['theta'], rb, lw, soc, 'MCNP drf')
        for c in test:
            if c is ccal or c['theta'] < 0.05:
                continue
            N = c[window]
            w = a * (Ns - N) / (N - q * Ns)
            th_w = rb * (w - Hg) / (0.1119 - w)
            errs_w.append(th_w - c['theta'])
            xx = N / Nd - A.TECDOC_1809[1]
            errs_d.append(rb * (A.TECDOC_1809[0] / xx - A.TECDOC_1809[2] - lw - soc) - c['theta'] if xx > 0 else float('nan'))
            try:
                errs_u.append(brentq(lambda t: Nu * uts(t, rb, lw, soc, 'MCNP drf') - N, -0.02, 2.0) - c['theta'])
            except ValueError:
                errs_u.append(float('nan'))
        rm = lambda v: float(np.sqrt(np.nanmean(np.array(v)**2))) if v else float('nan')
        out.append(dict(soil=st, group=sb.get('group'), n=len(errs_w), theta_cal=ccal['theta'],
                        rmse_wH=rm(errs_w), rmse_desilets=rm(errs_d), rmse_uts=rm(errs_u),
                        max_wH=float(np.nanmax(np.abs(errs_w))) if errs_w else float('nan'),
                        max_desilets=float(np.nanmax(np.abs(errs_d))) if errs_d else float('nan')))
    return out
conversion = {j: conv_test(j) for j in ('N_drf', 'N_epi')}

# ---------------------------------------------------------------- sensing depth
depths = []
for c in cs:
    if c['study'] == 'S1' and c['soil'] in soil_db and soil_db[c['soil']].get('group') != 'reference':
        depths.append(dict(soil=c['soil'], group=soil_db[c['soil']].get('group'), theta=c['theta'], D86=c['D86s'], zstar=c['zstar']))
# weights of the top layer (S4)
s4 = list(csv.DictReader(open(_os.path.join(_ROOT, 'mcnp_simulations') + '/analysis/profiles.csv', encoding='utf-8-sig'), delimiter=';'))
weights = []
for r in s4:
    top = r['profile'].split(':')[0]; zt = float(top.split('-')[1].replace(' cm', ''))
    vals = r['profile'].split(':')[1].split('/')
    th_top = float(vals[0]); th_bot = float(vals[1].replace('bottom', ''))
    th_eq = float(r['equivalent theta (from the S1 curve)'])
    weights.append(dict(case=r['case'], soil=r['case'].split('_')[1] if 'LAT' not in r['case'] else 'LAT_MEDIO_BR',
                      layer_cm=zt, theta_top=th_top, theta_bottom=th_bot, theta_eq=th_eq,
                      top_weight=(th_eq - th_bot) / (th_top - th_bot), D86=float(r['D86 soil (cm)'])))

# ---------------------------------------------------------------- biomass, litter, Fe
base = {c['theta']: c for c in cs if c['soil'] == 'LAT_MEDIO_BR' and c['study'] == 'S1'}
veg = []
for c in cs:
    if c['study'] == 'S5':
        b = base[c['theta']]
        opts = c['meta']['case']
        veg.append(dict(case=c['id'], theta=c['theta'], bwe_mm=opts.get('vegetation', {}).get('bwe_mm') if isinstance(opts.get('vegetation'), dict) else None,
                        litter=opts.get('litter'), dN_drf=100 * (c['N_drf'] / b['N_drf'] - 1), dN_epi=100 * (c['N_epi'] / b['N_epi'] - 1),
                        dN_therm=100 * (c['N_therm'] / b['N_therm'] - 1), err=100 * math.hypot(c['err'], b['err'])))
fe = []
for c in cs:
    if c['study'] == 'S3':
        b = {x['theta']: x for x in cs if x['soil'] == c['soil'] and x['study'] == 'S1'}.get(c['theta'])
        if b:
            fe.append(dict(case=c['id'], soil=c['soil'], theta=c['theta'], variant=json.dumps(c['opts']),
                           dN_drf=100 * (c['N_drf'] / b['N_drf'] - 1), dN_epi=100 * (c['N_epi'] / b['N_epi'] - 1),
                           dN_therm=100 * (c['N_therm'] / b['N_therm'] - 1), err=100 * math.hypot(c['err'], b['err'])))

NUM['atm_factor_S7'] = {'%s|%s' % k: v for k, v in ATM.items()}
NUM.update(agro=agro, equivalence=eqv, conversion=conversion, surface_weights=weights, vegetation=veg, iron=fe, depth=depths,
           ref_rate_def='R_ref = count rate over reference quartz soil (rho_b 1.40) at theta 0.20')
json.dump(NUM, open(OUT + '/tables/numbers_main.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)

for l in agro:
    d, e = l['N_drf'], l['N_epi']
    print('%-3s %-18s LW=%.3f LWv=%.3f AW=%.3f D86=%.1f | drf dN=%.2f%% S=%.2f h1000=%.1f s24=%.4f mm=%.1f bias with/without LW %.3f/%.3f rmse %.3f/%.3f | epi dN=%.2f%% h1000=%.1f' % (
        l['study'], l['soil'][:18], l['LW'], l['LW_vol'], l['aw'], l['D86_lim'], d['dN_pct'], d['S_pct_per_001'], d['hours']['1000'],
        d['sig_theta_24h']['1000'], d['sig_mm_24h']['1000'], d['bias_lim_with_LW'], d['bias_lim_no_LW'], d['rmse_range_with_LW'], d['rmse_range_no_LW'], e['dN_pct'], e['hours']['1000']))
print()
for q in eqv:
    print('%-14s %s th=%.2f eq=%.3f factor_sim=%.2f factor_wH=%.2f' % (q['soil'], q['window'], q['theta'], q['theta_eq'], q['factor_sim'], q['factor_wH']))
for j, v in conversion.items():
    print(j)
    for r in v:
        print('   %-18s %-10s n=%d cal=%.2f  rmse wH %.4f | Desilets %.4f | UTS %.4f   max wH %.3f Des %.3f' % (r['soil'], r['group'], r['n'], r['theta_cal'], r['rmse_wH'], r['rmse_desilets'], r['rmse_uts'], r['max_wH'], r['max_desilets']))
print()
for p in weights: print(p)
for v in veg: print(v)
for x in fe: print(x)

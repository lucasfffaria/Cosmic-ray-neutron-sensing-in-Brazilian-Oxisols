"""Numbers of the article computed from the campaign results: validation against the published functions, sensing
depth against z*, deviation from the universal calibration of Franz et al. (2013) and the universal function in
the hydrogen mass fraction. First script of the chain: creates data/tables/numbers_main.json."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, csv
import numpy as np
from scipy.optimize import curve_fit, brentq
sys.path.insert(0, os.path.dirname(__file__))
P = _os.path.join(_ROOT, 'code', 'model')
sys.path.insert(0, P)
from load_cases import crns_cases
from crns import analysis as A
from crns import soils as S

OUT = _os.path.join(_ROOT, 'data')
os.makedirs(OUT + '/tables', exist_ok=True)
soil_db, _ = S.load_soil_db(P + '/soil_data')
cs = crns_cases()
by = {c['id']: c for c in cs}
NUM = {}

def series(soil, study='S1', window='N_drf'):
    pts = sorted([(c['theta'], c[window], c['err'], c) for c in cs if c['soil'] == soil and c['study'] == study
                  and not c['meta'].get('theta_profile') and c['theta'] == c['theta']], key=lambda p: p[0])
    return pts

def hyp(x, N0, a, q):
    return N0 * (a + q * x) / (a + x)

def fit_hyperbola(pts):
    """Hyperbola N = N0 (a + q th)/(a + th) fitted with N normalized (good conditioning)."""
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    yscale = y.max()
    p, _ = curve_fit(hyp, x, y / yscale, p0=[1.05, 0.12, 0.3], bounds=([0, 1e-4, 0], [np.inf, 5, 0.99]), maxfev=50000)
    p[0] *= yscale
    return p

# ---------------------------------------------------------------- validation
def desilets_g(th, rb, lw, soc, coef=A.TECDOC_1809):
    a0, a1, a2 = coef
    return a0 / (th / rb + lw + soc + a2) + a1

def uts(th, rb, lw, soc, param_set, h=15.0):
    p0, p1, p2, p3, p4, p5, p6, p7 = A.UTS[param_set]
    ts = A.RHO_UTS * (th / rb + lw + soc)
    return (p1 + p2 * ts) / (p1 + ts) * (p0 + p6 * h + p7 * h * h) + math.exp(-p3 * ts) * (p4 + p5 * h)

def rmse_theta(pts, func, rb):
    """N0 by relative least squares; RMSE of the reconstructed theta."""
    th = np.array([p[0] for p in pts]); N = np.array([p[1] for p in pts])
    g = np.array([func(t) for t in th])
    N0 = np.sum(N * g / N**2) / np.sum(g * g / N**2)
    est = []
    for t, n in zip(th, N):
        try:
            est.append(brentq(lambda x: N0 * func(x) - n, -0.02, 2.0) - t)
        except ValueError:
            est.append(np.nan)
    est = np.array(est)
    return float(np.sqrt(np.nanmean(est**2))), float(est[np.nanargmax(np.abs(est))]), est

val = []
for soil in ('REF_SILICA', 'REF_KOHLI'):
    s = soil_db[soil]; rb = s.get('rho_bd')
    for win in ('N_drf', 'N_epi', 'N_thl'):
        pts = [p for p in series(soil, window=win) if p[0] >= 0.05]
        for name, func in (('Desilets/TECDOC', lambda t: desilets_g(t, rb, 0, 0)),
                           ('Desilets 2010', lambda t: desilets_g(t, rb, 0, 0, A.DESILETS_2010)),
                           ('UTS drf', lambda t: uts(t, rb, 0, 0, 'MCNP drf')),
                           ('UTS THL', lambda t: uts(t, rb, 0, 0, 'MCNP THL'))):
            r, b, _ = rmse_theta(pts, func, rb)
            val.append(dict(soil=soil, window=win, function=name, n=len(pts), rmse=r, max_bias=b))
NUM['validation'] = val
# ratio N(0.10)/N(0.40) in the reference soil
for win in ('N_drf', 'N_epi'):
    d = {p[0]: p[1] for p in series('REF_SILICA', window=win)}
    NUM['ref_ratio_010_040_' + win] = d[0.1] / d[0.4]
rb = 1.4
NUM['ref_ratio_010_040_desilets'] = desilets_g(0.1, rb, 0, 0) / desilets_g(0.4, rb, 0, 0)
NUM['ref_ratio_010_040_uts_drf'] = uts(0.1, rb, 0, 0, 'MCNP drf') / uts(0.4, rb, 0, 0, 'MCNP drf')
NUM['ref_ratio_010_040_uts_thl'] = uts(0.1, rb, 0, 0, 'MCNP THL') / uts(0.4, rb, 0, 0, 'MCNP THL')

# D86 against z* of Franz
dz = [(c['D86s'], c['zstar'], c['soil'], c['theta']) for c in cs if c['study'] in ('S0', 'S1') and c['zstar'] == c['zstar'] and c['D86s'] == c['D86s'] and c['theta'] > 0]
d = np.array([x[0] for x in dz]); z = np.array([x[1] for x in dz])
NUM['d86_vs_zstar'] = dict(n=len(dz), ratio_mean=float(np.mean(d / z)), ratio_min=float(np.min(d / z)), ratio_max=float(np.max(d / z)),
                           rmse_cm=float(np.sqrt(np.mean((d - z)**2))), r2=float(np.corrcoef(d, z)[0, 1]**2))

# Franz: ratio dry silica / water; deviation from eq. 5 in the US soils
water = by['S0_AGUA']
NUM['dry_silica_over_water_franz'] = by['S1_REF_SILICA_t000']['N_franz'] / water['N_franz']
NUM['dry_silica_over_water_drf'] = by['S1_REF_SILICA_t000']['N_drf'] / water['N_drf']
fr = list(csv.DictReader(open(_os.path.join(_ROOT, 'mcnp_simulations') + '/analysis/franz_hmf.csv',
                              encoding='utf-8-sig'), delimiter=';'))
dev = {}
for r in fr:
    dev.setdefault(r['study'], []).append(float(r['deviation (%)']))
NUM['franz_deviation'] = {k: dict(mean=float(np.mean(v)), min=float(np.min(v)), max=float(np.max(v)), n=len(v)) for k, v in dev.items()}

# ---------------------------------------------------------------- universal wH
def univ(window):
    sel = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA'
           and not c['meta'].get('theta_profile') and c['wH'] > 0.004]
    x = np.array([c['wH'] for c in sel]); y = np.array([c[window] for c in sel])
    yscale = y.max()
    p, _ = curve_fit(hyp, x, y / yscale, p0=[1.0, 0.005, 0.2], maxfev=50000); p[0] *= yscale
    res = (y / hyp(x, *p) - 1) * 100
    xv = np.array([c['H_vol'] for c in sel])
    pv, _ = curve_fit(hyp, xv, y / yscale, p0=[1.0, 0.005, 0.2], maxfev=50000); pv[0] *= yscale
    resv = (y / hyp(xv, *pv) - 1) * 100
    grp = {}
    for c, r in zip(sel, res):
        g = 'no_LW' if c['study'] == 'S2' else (soil_db[c['soil']].get('group') if c['soil'] in soil_db else '?')
        grp.setdefault(g, []).append(r)
    return dict(p=p.tolist(), n=len(sel), rms=float(np.sqrt(np.mean(res**2))), max=float(np.max(np.abs(res))),
                rms_vol=float(np.sqrt(np.mean(resv**2))), max_vol=float(np.max(np.abs(resv))),
                by_group={g: dict(n=len(v), mean=float(np.mean(v)), rms=float(np.sqrt(np.mean(np.array(v)**2)))) for g, v in grp.items()})
NUM['universal_drf'] = univ('N_drf')
NUM['universal_epi'] = univ('N_epi')
NUM['universal_therm'] = univ('N_therm')

json.dump(NUM, open(OUT + '/tables/numbers_main.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)
print(json.dumps(NUM, indent=1, default=float)[:6000])

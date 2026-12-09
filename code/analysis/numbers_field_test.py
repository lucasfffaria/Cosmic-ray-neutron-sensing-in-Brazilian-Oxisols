"""External test with published field calibrations (Sections 2.8 and 3.10, Fig. 10, Table S17, Text S3).

Data: data/external/heistermann2024/caldata.csv, the calibration data compiled by Heistermann et al. (2024) from four
European datasets (130 calibration dates at 75 locations; neutron counts corrected for pressure, humidity, incoming
flux, biomass and detector sensitivity; water content from soil sampling; water equivalent of lattice water and
organic matter).

Functions compared, each with one free scale parameter:
  D10-ad   Desilets et al. (2010) coefficients, additive convention      x  = theta/rho_b + w
  D10-mf   the same function in the mass-fraction form                   x' = x/(1 - w)
  IAEA-ad, IAEA-mf   the same with the coefficients of IAEA (2017)
  SIM-ad   curve refitted to the simulated detector in x (all S0-S2 cases, as the curve of Fig. 3b)
  SIM-wH   curve of Section 3.2 in the hydrogen mass fraction of the wet soil
  UTS      universal transport solution of Koehli et al. (2021), 'MCNP drf' set, with the humidity of each date
where w is the gravimetric water equivalent of lattice water and organic matter (weq/rho_b).

Tests:
  1. transfer between campaigns (19 locations with two or more dates): the scale is set on one date and the water
     content of every other date is predicted, with the soil properties of the calibration date;
  2. general calibration (the 104 dates used by Heistermann et al., 2024): one scale for all locations (minimum mean
     absolute error), which reproduces their N0 for D10-ad; residuals against the excess predicted by the
     mass-fraction form for the additive convention, rho_b w x'.

Writes data/tables/numbers_field_test.json."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, csv, io, re, itertools, warnings
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa
import numpy as np
from scipy.optimize import curve_fit, brentq

warnings.filterwarnings('ignore')
KH = 0.1119
DATA_FILE = _os.path.join(_ROOT, 'data', 'external', 'heistermann2024', 'caldata.csv')
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))

# ---------------------------------------------------------------- data
lines = [l for l in open(DATA_FILE, encoding='utf-8').read().splitlines() if not l.startswith('#')]
D = list(csv.DictReader(io.StringIO('\n'.join(lines)), delimiter=';'))
for r in D:
    for k in list(r):
        if k not in ('id', 'date', 'landuse', 'tocal'):
            r[k] = float(r[k])
    r['tocal'] = r['tocal'] == 'True'
    r['rb'] = r['bd'] / 1000.0                 # g cm-3
    r['w'] = r['weq'] / r['rb']                # g g-1, lattice water + organic matter
    r['x'] = r['theta'] / r['rb'] + r['w']
    r['xl'] = r['x'] / (1 - r['w'])
    r['excess'] = r['rb'] * r['w'] * r['xl']  # excess predicted for the additive convention
    network = re.sub(r'[\d_]+$', '', r['id'])
    r['network'] = {'FENDT': 'Fendt', 'MQ': 'Marquardt'}.get(network, 'Wuestebach' if network.startswith('WUEST') else 'COSMOS-Europe')

# ---------------------------------------------------------------- curves refitted to the simulated detector
base = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA'
        and not c['meta'].get('theta_profile') and c['wH'] > 0.004]
_y = np.array([c['N_drf'] for c in base]); _x = np.array([c['theta'] / c['rho_bd'] + (c['LW'] or 0) + (c['SOCeq'] or 0) for c in base])
_p, _ = curve_fit(hyp, _x, _y / _y.max(), p0=[1.0, 0.05, 0.3], maxfev=100000)
SIM_AD = (float(_p[1]), float(_p[2]))
SIM_WH = (float(NUM['universal_drf']['p'][1]), float(NUM['universal_drf']['p'][2]))
SIM_X_MAX = float(_x.max())


def h_inv(n, a, q):
    return np.where(n > q, a * (1 - n) / np.maximum(n - q, 1e-12), np.inf)


def d_inv(n, coef):
    a0, a1, a2 = coef
    return np.where(n > a1, a0 / np.maximum(n - a1, 1e-12) - a2, np.inf)


def th_ad(x, rb, w):
    return rb * (x - w)


def th_mf(x, rb, w):
    return rb * (x * (1 - w) - w)


def th_wH(wH, rb, w):
    return np.where(wH < KH, (wH * rb - KH * w * rb) / np.maximum(KH - wH, 1e-12), np.inf)


def uts_shape(theta, rb, w, h):
    return uts(theta, rb, w, 0.0, 'MCNP drf', h=h)


def uts_inv(n, rb, w, h):
    f = lambda t: uts_shape(t, rb, w, h) - n
    try:
        return brentq(f, -w * rb + 1e-6, 3.0)
    except ValueError:
        return float('inf')


# name: (shape at (theta, rb, w), inverse theta(n, rb, w))
FUN = {
    'D10-ad': (lambda t, rb, w: desilets_g(t, rb, w, 0.0, A.DESILETS_2010), lambda n, rb, w: th_ad(d_inv(n, A.DESILETS_2010), rb, w)),
    'D10-mf': (lambda t, rb, w: A.DESILETS_2010[0] / ((t / rb + w) / (1 - w) + A.DESILETS_2010[2]) + A.DESILETS_2010[1],
               lambda n, rb, w: th_mf(d_inv(n, A.DESILETS_2010), rb, w)),
    'IAEA-ad': (lambda t, rb, w: desilets_g(t, rb, w, 0.0), lambda n, rb, w: th_ad(d_inv(n, A.TECDOC_1809), rb, w)),
    'IAEA-mf': (lambda t, rb, w: A.TECDOC_1809[0] / ((t / rb + w) / (1 - w) + A.TECDOC_1809[2]) + A.TECDOC_1809[1],
                lambda n, rb, w: th_mf(d_inv(n, A.TECDOC_1809), rb, w)),
    'SIM-ad': (lambda t, rb, w: (SIM_AD[0] + SIM_AD[1] * (t / rb + w)) / (SIM_AD[0] + t / rb + w), lambda n, rb, w: th_ad(h_inv(n, *SIM_AD), rb, w)),
    'SIM-wH': (lambda t, rb, w: (SIM_WH[0] + SIM_WH[1] * KH * (t + w * rb) / (rb + t)) / (SIM_WH[0] + KH * (t + w * rb) / (rb + t)),
               lambda n, rb, w: th_wH(h_inv(n, *SIM_WH), rb, w)),
}
NAMES = list(FUN) + ['UTS']


def est(name, n, rb, w, h=None):
    if name == 'UTS':
        return uts_inv(float(n), rb, w, h)
    return float(FUN[name][1](np.float64(n), rb, w))


def shape(name, t, rb, w, h=None):
    if name == 'UTS':
        return uts_shape(t, rb, w, h)
    return float(FUN[name][0](t, rb, w))


def count_rate(r, name, col):
    """The UTS carries the humidity itself, so the humidity correction of the dataset is undone for it."""
    return r[col] / r['fh'] if name == 'UTS' else r[col]


# ---------------------------------------------------------------- 1. transfer between campaigns
by_site = {}
for r in D:
    by_site.setdefault(r['id'], []).append(r)
multi = {k: v for k, v in by_site.items() if len(v) > 1}
transfer = {}
for props in ('calibration', 'test'):
    T = {}
    for sid, v in multi.items():
        row = dict(n_dates=len(v), n_pairs=len(v) * (len(v) - 1), network=v[0]['network'], landuse=v[0]['landuse'],
                   theta_min=min(x['theta'] for x in v), theta_max=max(x['theta'] for x in v),
                   rb=float(np.mean([x['rb'] for x in v])), w=float(np.mean([x['w'] for x in v])))
        for name in NAMES:
            e, dx = [], []
            for i, j in itertools.permutations(range(len(v)), 2):
                ri, rj = v[i], v[j]
                s = count_rate(ri, name, 'Nvegc') / shape(name, ri['theta'], ri['rb'], ri['w'], ri['abshum'])
                rb, w = (ri['rb'], ri['w']) if props == 'calibration' else (rj['rb'], rj['w'])
                e.append(est(name, count_rate(rj, name, 'Nvegc') / s, rb, w, rj['abshum']) - rj['theta'])
                dx.append(rj['theta'] - ri['theta'])
            e = np.array(e)
            row[name] = dict(rmse=float(np.sqrt(np.mean(e**2))), mae=float(np.mean(np.abs(e))), bias=float(np.mean(e)), n_invalid=int((~np.isfinite(e)).sum()))
        T[sid] = row
    res = {}
    for name in NAMES:
        v = np.array([T[s][name]['rmse'] for s in T])
        res[name] = dict(rmse_median=float(np.median(v)), rmse_q25=float(np.percentile(v, 25)), rmse_q75=float(np.percentile(v, 75)),
                         rmse_mean=float(v.mean()), mae_median=float(np.median([T[s][name]['mae'] for s in T])))
    diffs = {}
    for a_, b_ in (('D10-mf', 'D10-ad'), ('IAEA-mf', 'IAEA-ad'), ('SIM-wH', 'SIM-ad'), ('SIM-ad', 'D10-ad'), ('SIM-wH', 'D10-ad'), ('UTS', 'D10-ad'), ('IAEA-ad', 'D10-ad')):
        d = np.array([T[s][a_]['rmse'] - T[s][b_]['rmse'] for s in T])
        diffs['%s minus %s' % (a_, b_)] = dict(median=float(np.median(d)), min=float(d.min()), max=float(d.max()), n_lower=int((d < 0).sum()), n=int(len(d)),
                                             max_abs=float(np.abs(d).max()))
    transfer[props] = dict(locations=T, summary=res, differences=diffs)

# ---------------------------------------------------------------- 2. general calibration
cal = [r for r in D if r['tocal']]
GRID = np.arange(1200.0, 6000.5, 1.0)


def grid_errors(name, sel):
    """Matrix (dates x scales) of estimate minus sampled water content."""
    if name == 'UTS':
        return None
    rb = np.array([r['rb'] for r in sel])[:, None]; w = np.array([r['w'] for r in sel])[:, None]
    n = np.array([r['Nscaled'] for r in sel])[:, None] / GRID[None, :]
    e = FUN[name][1](n, rb, w) - np.array([r['theta'] for r in sel])[:, None]
    return np.where(np.isfinite(e), e, 5.0)


def best(E, idx=None):
    M = np.mean(np.abs(E if idx is None else E[idx]), axis=0)
    k = int(np.argmin(M))
    return k, float(M[k])


general = {}
EG = {}
ids = sorted(set(r['id'] for r in cal)); pos = {i: [k for k, r in enumerate(cal) if r['id'] == i] for i in ids}
rs = np.random.default_rng(20261208)
BOOT = [np.concatenate([pos[ids[i]] for i in rs.choice(len(ids), len(ids))]) for _ in range(2000)]
pred = np.array([r['excess'] for r in cal]); xad = np.array([r['x'] for r in cal])
for name in FUN:
    E = grid_errors(name, cal); EG[name] = E
    k, m = best(E)
    e = E[:, k]
    sl, ic = np.polyfit(pred, e, 1)
    bs = []
    for b in BOOT:
        kb, _ = best(E, b)
        bs.append(np.polyfit(pred[b], E[b, kb], 1)[0])
    dom = xad <= SIM_X_MAX
    kd, md = best(E, np.where(dom)[0])
    sld = np.polyfit(pred[dom], E[dom, kd], 1)[0]
    bsd = []
    for b in BOOT:
        b = b[dom[b]]
        kb, _ = best(E, b)
        bsd.append(np.polyfit(pred[b], E[b, kb], 1)[0])
    general[name] = dict(scale=float(GRID[k]), mae=m, rmse=float(np.sqrt(np.mean(e**2))), median_abs=float(np.median(np.abs(e))), bias=float(np.mean(e)),
                       residual=e.tolist(),
                       slope_vs_excess=dict(value=float(sl), ic95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], r=float(np.corrcoef(pred, e)[0, 1])),
                       simulated_domain=dict(n=int(dom.sum()), scale=float(GRID[kd]), mae=md,
                                             slope_vs_excess=dict(value=float(sld), ic95=[float(np.percentile(bsd, 2.5)), float(np.percentile(bsd, 97.5))])))
diffs_general = {}
for a_, b_ in (('D10-mf', 'D10-ad'), ('IAEA-mf', 'IAEA-ad'), ('SIM-ad', 'D10-ad'), ('SIM-wH', 'D10-ad'), ('SIM-wH', 'SIM-ad')):
    d = [best(EG[a_], b)[1] - best(EG[b_], b)[1] for b in BOOT]
    diffs_general['%s minus %s' % (a_, b_)] = dict(value=general[a_]['mae'] - general[b_]['mae'], ic95=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))])
by_network = {}
for network in ('COSMOS-Europe', 'Fendt', 'Wuestebach', 'Marquardt'):
    sel = np.array([k for k, r in enumerate(cal) if r['network'] == network])
    e = EG['D10-ad'][sel, int(np.argmin(np.mean(np.abs(EG['D10-ad']), axis=0)))]
    by_network[network] = dict(n=int(len(sel)), w_min=float(min(cal[k]['w'] for k in sel)), w_max=float(max(cal[k]['w'] for k in sel)),
                          excess_min=float(pred[sel].min()), excess_max=float(pred[sel].max()), mae_D10_ad=float(np.mean(np.abs(e))), bias_D10_ad=float(np.mean(e)))
# response of the field data against the curves: free hyperbola in x
yN = np.array([r['Nscaled'] for r in cal])
pf, _ = curve_fit(lambda v, N0, a, q: N0 * (a + q * v) / (a + v), xad, yN, p0=[3500, 0.1, 0.35], maxfev=100000)
ratio = lambda a, q, x1=0.15, x2=0.60: ((a + q * x1) / (a + x1)) / ((a + q * x2) / (a + x2))
d10 = (A.DESILETS_2010[2], A.DESILETS_2010[1] / (A.DESILETS_2010[1] + A.DESILETS_2010[0] / A.DESILETS_2010[2]))
response = dict(x1=0.15, x2=0.60, field_free_hyperbola=dict(N0=float(pf[0]), a=float(pf[1]), q=float(pf[2]), ratio=float(ratio(pf[1], pf[2])),
                                                           rms_pct=100 * float(np.sqrt(np.mean((yN / (pf[0] * (pf[1] + pf[2] * xad) / (pf[1] + xad)) - 1)**2)))),
                desilets_2010=dict(a=d10[0], q=d10[1], ratio=float(ratio(*d10))), simulated_x=dict(a=SIM_AD[0], q=SIM_AD[1], ratio=float(ratio(*SIM_AD))))


def quantiles(v):
    v = np.array(v, float)
    return dict(min=float(v.min()), q10=float(np.percentile(v, 10)), q25=float(np.percentile(v, 25)), median=float(np.median(v)),
                q75=float(np.percentile(v, 75)), q90=float(np.percentile(v, 90)), max=float(v.max()))


OUTPUT = dict(
    source='Heistermann et al. (2024), https://doi.org/10.5194/hess-28-989-2024; data/caldata.csv of https://doi.org/10.5281/zenodo.10696179',
    data=dict(n_dates=len(D), n_locations=len(by_site), n_dates_general_calibration=len(cal), n_locations_general_calibration=len(ids), n_locations_repeated=len(multi),
               n_dates_repeated=sum(len(v) for v in multi.values()),
               rho_b=quantiles([r['rb'] for r in D]), theta=quantiles([r['theta'] for r in D]), w=quantiles([r['w'] for r in D]), x=quantiles([r['x'] for r in D]),
               predicted_excess=quantiles([r['excess'] for r in D]), n_excess_above_002=int(sum(r['excess'] > 0.02 for r in D)),
               repeated=dict(w=quantiles([x['w'] for v in multi.values() for x in v]), predicted_excess=quantiles([x['excess'] for v in multi.values() for x in v]),
                              theta=quantiles([x['theta'] for v in multi.values() for x in v]))),
    simulated_curves=dict(x=dict(a=SIM_AD[0], q=SIM_AD[1], x_max=SIM_X_MAX), wH=dict(a=SIM_WH[0], q=SIM_WH[1])),
    transfer=transfer,
    general_calibration=dict(functions=general, mae_differences=diffs_general, by_network=by_network, response=response,
                          dates=[dict(id=r['id'], network=r['network'], landuse=r['landuse'], x=r['x'], w=r['w'], rb=r['rb'], theta=r['theta'], Nscaled=r['Nscaled'],
                                      excess=r['excess']) for r in cal]))
json.dump(OUTPUT, open(OUT + '/tables/numbers_field_test.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)

if __name__ == '__main__':
    d = OUTPUT['data']
    print('data: %d dates, %d locations; general calibration %d dates at %d locations; %d locations with repeated dates (%d dates)' % (
        d['n_dates'], d['n_locations'], d['n_dates_general_calibration'], d['n_locations_general_calibration'], d['n_locations_repeated'], d['n_dates_repeated']))
    for k in ('rho_b', 'theta', 'w', 'x', 'predicted_excess'):
        print('   %-16s' % k, {a: round(b, 3) for a, b in d[k].items()})
    print('   repeated: w', {a: round(b, 3) for a, b in d['repeated']['w'].items()}, '| excess', {a: round(b, 4) for a, b in d['repeated']['predicted_excess'].items()})
    print('   dates with predicted excess > 0.02: %d' % d['n_excess_above_002'])
    print('simulated curves: x a=%.4f q=%.4f (x up to %.2f); wH a=%.5f q=%.4f' % (SIM_AD + (SIM_X_MAX,) + SIM_WH))
    for props in ('calibration', 'test'):
        print('transfer between campaigns, soil properties of the %s date' % props)
        for name, v in transfer[props]['summary'].items():
            print('   %-8s site RMSE median %.4f (IQR %.4f-%.4f; mean %.4f)  MAE median %.4f' % (name, v['rmse_median'], v['rmse_q25'], v['rmse_q75'], v['rmse_mean'], v['mae_median']))
        for k, v in transfer[props]['differences'].items():
            print('   %-22s median %+.4f (%+.4f..%+.4f), lower at %d of %d' % (k, v['median'], v['min'], v['max'], v['n_lower'], v['n']))
    print('general calibration')
    for name, v in general.items():
        s = v['slope_vs_excess']; dm = v['simulated_domain']
        print('   %-8s scale %.0f MAE %.4f RMSE %.4f median|e| %.4f bias %+.4f | slope vs predicted excess %+.2f (%.2f..%.2f) | x<=%.2f (n=%d): MAE %.4f slope %+.2f (%.2f..%.2f)' % (
            name, v['scale'], v['mae'], v['rmse'], v['median_abs'], v['bias'], s['value'], s['ic95'][0], s['ic95'][1], SIM_X_MAX, dm['n'], dm['mae'],
            dm['slope_vs_excess']['value'], dm['slope_vs_excess']['ic95'][0], dm['slope_vs_excess']['ic95'][1]))
    for k, v in diffs_general.items():
        print('   MAE %-20s %+.4f (95%% %+.4f..%+.4f)' % (k, v['value'], v['ic95'][0], v['ic95'][1]))
    print('   by network:', {k: {a: round(b, 3) for a, b in v.items()} for k, v in by_network.items()})
    print('   response N(x=0.15)/N(x=0.60): field free fit %.3f (rms %.1f%%), Desilets 2010 %.3f, simulated %.3f' % (
        response['field_free_hyperbola']['ratio'], response['field_free_hyperbola']['rms_pct'], response['desilets_2010']['ratio'], response['simulated_x']['ratio']))

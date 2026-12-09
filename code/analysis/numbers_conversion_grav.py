"""Conversion test in gravimetric water (leave one soil out): the curve N = Ns (a + q x)/(a + x), with
x = theta/rho_b + LW + SOCeq, is refitted without the tested soil and calibrated at one point; adds the key
'conversion_grav' to data/tables/numbers_main.json (compared with the w_H curve of numbers_agronomy.py)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from scipy.optimize import curve_fit, brentq
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
base = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA' and not c['meta'].get('theta_profile') and c['wH'] > 0.004]
def gtot(c): return c['theta'] / c['rho_bd'] + (c['LW'] or 0) + (c['SOCeq'] or 0)
out = {}
for win in ('N_drf', 'N_epi'):
    res = []
    for st in sorted(set(c['soil'] for c in base if c['study'] in ('S0', 'S1'))):
        training = [c for c in base if c['soil'] != st]
        x = np.array([gtot(c) for c in training]); y = np.array([c[win] for c in training]); yscale = y.max()
        p, _ = curve_fit(hyp, x, y / yscale, p0=[1.0, 0.05, 0.3], maxfev=100000)
        a, q = p[1], p[2]
        test = sorted([c for c in base if c['soil'] == st and c['study'] in ('S0', 'S1')], key=lambda c: c['theta'])
        if len(test) < 3: continue
        sb = soil_db[st]; tcal = sb.get('fc10') if sb.get('pwp') is not None else 0.25
        ccal = min(test, key=lambda c: abs(c['theta'] - tcal))
        g = lambda v: (a + q * v) / (a + v)
        Ns = ccal[win] / g(gtot(ccal))
        rb = test[0]['rho_bd']; lw = test[0]['LW'] or 0; soc = test[0]['SOCeq'] or 0
        e = []
        for c in test:
            if c is ccal or c['theta'] < 0.05: continue
            N = c[win]; gg = a * (Ns - N) / (N - q * Ns)
            e.append(rb * (gg - lw - soc) - c['theta'])
        res.append(dict(soil=st, group=sb.get('group'), rmse_grav=float(np.sqrt(np.mean(np.square(e))))))
    out[win] = res
    conv = {r['soil']: r for r in NUM['conversion'][win]}
    for gname in ('oxisol', 'ultisol', 'sand', 'us', 'reference'):
        v = [r['rmse_grav'] for r in res if r['group'] == gname]
        w = [conv[r['soil']]['rmse_wH'] for r in res if r['group'] == gname and r['soil'] in conv]
        if v: print(win, gname, len(v), 'grav refit med %.4f (%.4f-%.4f)' % (np.median(v), min(v), max(v)), '| wH med %.4f' % np.median(w))
NUM['conversion_grav'] = out
json.dump(NUM, open(OUT + '/tables/numbers_main.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)

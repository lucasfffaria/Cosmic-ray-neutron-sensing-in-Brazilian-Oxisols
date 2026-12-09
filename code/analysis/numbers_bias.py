"""Bias of the additive structural-water correction (Sections 2.5 and 3.4, Table 2, Fig. 4c-d, Table S16).

The additive convention of the published functions adds structural water (LW) and the water equivalent of organic
matter (SOCeq) to gravimetric pore water, per unit dry mass:           x  = theta/rho_b + LW + SOCeq.
The mass-fraction form keeps the same total water but refers it to the mass of soil without that water:
                                                                        x' = x / (1 - LW - SOCeq),
which is the hydrogen mass fraction of the wet soil in another unit, w_H = 0.1119 x'/(1 + x').

Two situations are evaluated for every soil with retention data, with the simulated count of the soil as the truth:
  T  transferred calibration: the curve N = N* (a + q v)/(a + v), with v = x or w_H, is fitted to the 46 simulated
     cases without structural water (reference matrices, Oxisols with the structural hydrogen removed and the
     Quartzipsamment) and applied to the soil without any local sample;
  L  one local sample at field capacity: the scale of each function is set at field capacity and the water content
     is recovered at the irrigation threshold and at the wilting point. Functions: Desilets (IAEA, 2017) with and
     without LW, the curve of T in x (with and without LW) and in w_H.
The four Oxisols with counterfactual runs (S2) give a paired check that uses no curve fitted to other soils.
Closed form from the mass-fraction form: excess of the additive convention = rho_b LW x'.

Reads data/tables/numbers_main.json (key 'agro', written by numbers_agronomy.py) and writes data/tables/numbers_bias.json
and data/tables/Table2_bias.csv."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, warnings
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa
import numpy as np
from scipy.optimize import curve_fit

warnings.filterwarnings('ignore', message='Covariance of the parameters')
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
KH = 0.1119                                  # hydrogen mass fraction of water
PAIRS = ('LAT_MEDIO_BR', 'F4_LVd_MG', 'P2_LVdf_SP', 'P3_LVwf_SP')
NO_LW_GROUPS = ('no_LW', 'reference', 'sand')   # groups without structural water (training set of the transferred curve)
base = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA'
        and not c['meta'].get('theta_profile') and c['wH'] > 0.004]


def group(c):
    return 'no_LW' if c['study'] == 'S2' else soil_db[c['soil']].get('group')


def x_ad(th, rb, lw, soc):
    return th / rb + lw + soc


def x_mf(th, rb, lw, soc):
    return (th / rb + lw + soc) / (1 - lw - soc)


def gtot(c):
    return x_ad(c['theta'], c['rho_bd'], c['LW'] or 0.0, c['SOCeq'] or 0.0)


def fit3(x, y, p0):
    yscale = y.max()
    p, _ = curve_fit(hyp, x, y / yscale, p0=p0, maxfev=100000)
    return float(p[0] * yscale), float(p[1]), float(p[2])


def inv_h(n_rel, a, q):
    """v such that (a + q v)/(a + v) = n_rel"""
    return a * (1 - n_rel) / (n_rel - q)


def training(win, left_out=None):
    """Curves in x and in w_H fitted to the cases without structural water (optionally without the S2 series of one soil)."""
    low = [c for c in base if group(c) in NO_LW_GROUPS and not (left_out and c['study'] == 'S2' and c['soil'] == left_out)]
    y = np.array([c[win] for c in low])
    xg = np.array([gtot(c) for c in low]); xw = np.array([c['wH'] for c in low])
    G = fit3(xg, y, [1.0, 0.05, 0.3]); W = fit3(xw, y, [1.0, 0.006, 0.25])
    rG = y / hyp(xg, *G) - 1; rW = y / hyp(xw, *W) - 1
    comp = {}
    for c in low:
        comp[group(c)] = comp.get(group(c), 0) + 1
    return dict(n=len(low), groups=comp, grav=dict(Ns=G[0], a=G[1], q=G[2], rms_pct=100 * float(np.sqrt(np.mean(rG**2)))),
                wH=dict(Ns=W[0], a=W[1], q=W[2], rms_pct=100 * float(np.sqrt(np.mean(rW**2)))),
                LW_max=max(c['LW'] or 0.0 for c in low), x_min=float(xg.min()), x_max=float(xg.max()))


def estimators(T, rb, lw, soc, Hg):
    """Water content from a count ratio n = N/scale for each function."""
    aG, qG, aW, qW = T['grav']['a'], T['grav']['q'], T['wH']['a'], T['wH']['q']
    a0, a1, a2 = A.TECDOC_1809

    def grav(n, lw_=lw):
        return rb * (inv_h(n, aG, qG) - lw_ - soc)

    def wH(n):
        w = inv_h(n, aW, qW)
        return rb * (w - Hg) / (KH - w)

    def des(n, lw_=lw):
        return rb * (a0 / (n - a1) - a2 - lw_ - soc)
    g_grav = lambda t, lw_=lw: (aG + qG * x_ad(t, rb, lw_, soc)) / (aG + x_ad(t, rb, lw_, soc))
    g_wH = lambda t: (aW + qW * (Hg * rb + KH * t) / (rb + t)) / (aW + (Hg * rb + KH * t) / (rb + t))
    g_des = lambda t, lw_=lw: desilets_g(t, rb, lw_, soc)
    return dict(grav=(grav, g_grav), wH=(wH, g_wH), des=(des, g_des))


def analyse(win):
    T = training(win)
    rows = []
    for l in NUM['agro']:
        soil, study = l['soil'], l['study']
        pts = series(soil, study, win)
        p = fit_hyperbola(pts)
        f = lambda t, p=p: hyp(t, *p)
        c0 = pts[0][3]
        rb, lw, soc, Hg = l['rho_bd'], l['LW'], l['SOCeq'] or 0.0, c0['H_gg']
        fc, tl, pwp = l['fc'], l['theta_lim'], l['pwp']
        r = dict(soil=soil, study=study, group=l['group'], estimated_retention=bool(l['estimated_retention']), rho_bd=rb, LW=lw, SOCeq=soc,
                 LW_vol=rb * lw, fc=fc, theta_lim=tl, pwp=pwp, aw=fc - pwp, depletion=fc - tl,
                 H_gg=Hg, H_equiv_check=Hg / (KH * (lw + soc)) - 1)
        E = estimators(T, rb, lw, soc, Hg)
        points = (('fc', fc), ('lim', tl), ('pwp', pwp))
        # closed form: excess of the additive convention = rho_b LW x'
        for nm, t in points:
            r['xprime_' + nm] = x_mf(t, rb, lw, soc)
            r['closed_' + nm] = rb * lw * x_mf(t, rb, lw, soc)
        # ---- T: transferred calibration (not for the site runs, simulated at local pressure and humidity)
        if study == 'S1':
            for nm, t in points:
                r['T_ad_' + nm] = E['grav'][0](f(t) / T['grav']['Ns']) - t
                r['T_ad_noLW_' + nm] = E['grav'][0](f(t) / T['grav']['Ns'], 0.0) - t
                r['T_mf_' + nm] = E['wH'][0](f(t) / T['wH']['Ns']) - t
                # the curve in x evaluated with x' (mass-fraction form of the same gravimetric curve)
                r['T_mfx_' + nm] = rb * (inv_h(f(t) / T['grav']['Ns'], T['grav']['a'], T['grav']['q']) * (1 - lw - soc) - lw - soc) - t
        # ---- L: one local sample at field capacity
        for key, (inv, g) in (('ad', E['grav']), ('des', E['des'])):
            for tag, lw_ in (('', lw), ('_noLW', 0.0)):
                s = f(fc) / g(fc, lw_)
                for nm, t in points[1:]:
                    r['L_%s%s_%s' % (key, tag, nm)] = inv(f(t) / s, lw_) - t
        s = f(fc) / E['wH'][1](fc)
        for nm, t in points[1:]:
            r['L_mf_' + nm] = E['wH'][0](f(t) / s) - t
        # ---- paired check with the soil's own counterfactual (S2)
        if soil in PAIRS:
            no_lw = [q for q in series(soil, 'S2', win) if q[0] > 0]
            ps = fit_hyperbola(no_lw)
            dlw = (lw - (no_lw[0][3]['LW'] or 0.0)) * rb
            inv_cf = lambda n, ps=ps: inv_h(n / ps[0], ps[1], ps[2])
            for nm, t in points:
                r['P_T_' + nm] = inv_cf(f(t)) - dlw - t
            s = hyp(fc + dlw, *ps) / f(fc)
            for nm, t in points[1:]:
                r['P_L_' + nm] = inv_cf(f(t) * s) - dlw - t
            # the transferred curve refitted without this soil's counterfactual
            Tl = training(win, left_out=soil)
            El = estimators(Tl, rb, lw, soc, Hg)
            r['T_ad_lim_without_pair'] = El['grav'][0](f(tl) / Tl['grav']['Ns']) - tl
            r['T_mf_lim_without_pair'] = El['wH'][0](f(tl) / Tl['wH']['Ns']) - tl
            # error against pore water (grid), transferred and after the local sample
            th_max = max(q[0] for q in pts)
            grid = [round(0.05 * k, 2) for k in range(1, 11) if 0.05 * k <= th_max + 1e-9]
            r['curve'] = dict(theta=grid,
                              P_T=[inv_cf(f(t)) - dlw - t for t in grid], P_L=[inv_cf(f(t) * s) - dlw - t for t in grid],
                              T_ad=[E['grav'][0](f(t) / T['grav']['Ns']) - t for t in grid],
                              closed=[rb * lw * x_mf(t, rb, lw, soc) for t in grid])
        rows.append(r)
    # ---- US soils (measured LW), at the simulated water contents
    us = []
    for c in sorted([c for c in base if group(c) == 'us'], key=lambda c: (c['soil'], c['theta'])):
        rb, lw, soc, Hg, t = c['rho_bd'], c['LW'] or 0.0, c['SOCeq'] or 0.0, c['H_gg'], c['theta']
        E = estimators(T, rb, lw, soc, Hg)
        us.append(dict(soil=c['soil'], theta=t, rho_bd=rb, LW=lw, SOCeq=soc, LW_vol=rb * lw,
                        T_ad=E['grav'][0](c[win] / T['grav']['Ns']) - t, T_mf=E['wH'][0](c[win] / T['wH']['Ns']) - t,
                        closed=rb * lw * x_mf(t, rb, lw, soc)))
    return T, rows, us


def value_range(v):
    v = np.array(v, float)
    return dict(min=float(v.min()), max=float(v.max()), median=float(np.median(v)), n=int(len(v)))


def summary(rows, us):
    ox = [r for r in rows if r['group'] == 'oxisol']
    ox12 = [r for r in ox if r['soil'] != 'P4_LBd_PR']                # the Bruno Oxisol has 0.02 m3 m-3 of available water
    R = dict(n_oxisols=len(ox))
    for k in ('T_ad_fc', 'T_ad_lim', 'T_ad_noLW_lim', 'T_mf_fc', 'T_mf_lim', 'T_mfx_lim', 'closed_fc', 'closed_lim',
              'L_des_lim', 'L_des_noLW_lim', 'L_ad_lim', 'L_ad_noLW_lim', 'L_mf_lim', 'L_des_pwp', 'L_ad_pwp', 'L_mf_pwp'):
        R[k] = value_range([r[k] for r in ox])
        den = 'aw' if (k.startswith(('T_', 'closed')) or k.endswith('pwp')) else 'depletion'
        R[k + '_pct'] = dict(base='available water' if den == 'aw' else 'depletion to the threshold',
                             ox13=value_range([100 * r[k] / r[den] for r in ox]), ox12=value_range([100 * r[k] / r[den] for r in ox12]))
    x = np.array([r['LW_vol'] for r in ox])
    for k in ('T_ad_fc', 'T_ad_lim', 'L_des_lim', 'L_ad_lim', 'L_mf_lim'):
        y = np.array([r[k] for r in ox])
        a, b = np.polyfit(x, y, 1)
        R['regression_' + k] = dict(r=float(np.corrcoef(x, y)[0, 1]), slope=float(a), intercept=float(b))
    # additive minus mass-fraction against the closed form
    for nm in ('fc', 'lim'):
        d = np.array([r['T_ad_' + nm] - r['T_mf_' + nm] for r in ox]); f_ = np.array([r['closed_' + nm] for r in ox])
        R['excess_vs_closed_' + nm] = dict(ratio=value_range(d / f_), rms_diff=float(np.sqrt(np.mean((d - f_)**2))), r=float(np.corrcoef(d, f_)[0, 1]))
    pair = [r for r in rows if r['soil'] in PAIRS]
    R['pairs'] = {k: value_range([r[k] for r in pair]) for k in ('P_T_fc', 'P_T_lim', 'P_L_lim', 'P_L_pwp', 'T_ad_fc', 'T_ad_lim', 'L_ad_lim', 'L_ad_pwp',
                                                         'T_ad_lim_without_pair', 'T_mf_lim_without_pair', 'T_mf_lim')}
    R['pairs']['P_T_fc_over_closed'] = value_range([r['P_T_fc'] / r['closed_fc'] for r in pair])
    R['pairs']['P_L_lim_pct_depletion'] = value_range([100 * r['P_L_lim'] / r['depletion'] for r in pair])
    R['pairs']['diff_T_ad_minus_pair_lim'] = value_range([r['T_ad_lim'] - r['P_T_lim'] for r in pair])
    R['pairs']['diff_L_ad_minus_pair_lim'] = value_range([r['L_ad_lim'] - r['P_L_lim'] for r in pair])
    others = {r['soil']: {k: r.get(k) for k in ('LW_vol', 'aw', 'depletion', 'T_ad_fc', 'T_ad_lim', 'T_mf_fc', 'T_mf_lim', 'closed_lim', 'L_des_lim',
                                                'L_des_noLW_lim', 'L_ad_lim', 'L_mf_lim')}
              for r in rows if r['group'] != 'oxisol'}
    R['others'] = others
    e20 = [e for e in us if abs(e['theta'] - 0.20) < 1e-9]
    R['us_theta_020'] = dict(LW=value_range([e['LW'] for e in e20]), T_ad=value_range([e['T_ad'] for e in e20]), T_mf=value_range([e['T_mf'] for e in e20]),
                              closed=value_range([e['closed'] for e in e20]))
    R['H_equiv_check_max'] = float(max(abs(r['H_equiv_check']) for r in rows))
    return R


def lw_threshold(rb=1.2, theta=0.30, soc=0.01, target=0.02):
    """Structural water at which the closed-form excess reaches the target, for a soil of bulk density rb at theta."""
    lo, hi = 0.0, 0.5
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if rb * m * x_mf(theta, rb, m, soc) < target:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


OUTPUT = dict(definitions=dict(
    T='transferred calibration: curve fitted to the simulated cases without structural water, no local sample',
    L='one local sample at field capacity',
    ad='additive convention, x = theta/rho_b + LW + SOCeq', mf='mass-fraction form (curve in w_H)',
    mfx="curve in x evaluated with x' = x/(1 - LW - SOCeq)", des='Desilets function, IAEA (2017) coefficients',
    noLW='structural water omitted', closed="closed form rho_b LW x'", P='paired counterfactual of the same soil (S2)',
    fc='field capacity', lim='irrigation threshold', pwp='wilting point', unit='m3 m-3 (estimate minus true)'))
for win in ('N_drf', 'N_epi'):
    T, rows, us = analyse(win)
    OUTPUT[win] = dict(training=T, soils=rows, us=us, summary=summary(rows, us))
OUTPUT['LW_threshold_excess_002'] = {('rho_b %.1f, theta %.2f' % (rb, th)): lw_threshold(rb, th) for rb in (1.0, 1.2, 1.4) for th in (0.20, 0.30, 0.40)}
json.dump(OUTPUT, open(OUT + '/tables/numbers_bias.json', 'w', encoding='utf-8', newline='\n'), indent=1, default=float)

# ---- Table 2 of the article (moderated detector), unrounded, and its Markdown rows
NAMES = {'LAT_MEDIO_BR': 'Average Oxisol', 'FERRALSOL_HYBRAS': 'Oxisol, HYBRAS mean', 'P1_LAdx_BA': 'LAdx, BA', 'P2_LVdf_SP': 'LVdf, SP', 'P3_LVwf_SP': 'LVwf, SP',
         'P4_LBd_PR': 'LBd, PR', 'F1_LEd_MG': 'LVd-1, MG', 'F2_LRd_MG': 'LVdf-2, MG', 'F3_LEd_MG': 'LVd-3, MG', 'F4_LVd_MG': 'LVAd-4, MG', 'F5_LAa_ES': 'LAd-5, ES',
         'F6_LEd_MG': 'LVd-6, MG', 'F7_LUd_MG': 'LVAd-7, MG', 'ARGISSOLO_HYBRAS': 'Ultisol, HYBRAS mean', 'NEOSSOLO_QUARTZ': 'Quartzipsamment',
         'SITIO_BA_PIVO': 'Site: Bahia pivot', 'SITIO_GO_ARROZ': 'Site: Goiás rain-fed field'}
COLS = ('LW_vol', 'aw', 'depletion', 'T_ad_lim', 'T_mf_lim', 'closed_lim', 'P_T_lim', 'L_des_noLW_lim', 'L_des_lim', 'L_ad_lim', 'L_mf_lim', 'P_L_lim')
ORD = sorted(OUTPUT['N_drf']['soils'], key=lambda r: r['LW_vol'])
with open(OUT + '/tables/Table2_bias.csv', 'w', encoding='utf-8', newline='\n') as out_file:
    out_file.write('# estimate minus true water content (m3 m-3), moderated detector; T = transferred calibration, L = one local sample at field capacity,\n')
    out_file.write('# both evaluated at the irrigation threshold (lim); see numbers_bias.json (definitions)\n')
    out_file.write('id,soil,' + ','.join(COLS) + '\n')
    for r in ORD:
        out_file.write('%s,"%s",' % (r['soil'], NAMES[r['soil']]) + ','.join('' if r.get(k) is None else '%.6g' % r[k] for k in COLS) + '\n')


def table2_md():
    signed = lambda v, nd=3: ('%+.*f' % (nd, v) if round(v, nd) != 0 else '%.*f' % (nd, 0.0)).replace('-', '−')
    L = ['| Soil | ρ~b~·LW (m³ m⁻³) | Transferred: additive LW | Transferred: mass fraction | Local sample: Desilets, LW omitted | Local sample: Desilets, additive LW | Local sample: matched curve, additive LW | Local sample: matched curve, mass fraction |',
         '|:------------------|-----:|:-----------|:-----------|:-----------|:-----------|:-----------|:-----------|']
    for r in ORD:
        t = lambda k, den: '–' if r.get(k) is None else '%s (%s)' % (signed(r[k]), signed(100 * r[k] / r[den], 0).lstrip('+'))
        L.append('| %s%s | %.3f | %s | %s | %s | %s | %s | %s |' % (NAMES[r['soil']], ' †' if r['estimated_retention'] else '', r['LW_vol'], t('T_ad_lim', 'aw'), t('T_mf_lim', 'aw'),
                                                            t('L_des_noLW_lim', 'depletion'), t('L_des_lim', 'depletion'), t('L_ad_lim', 'depletion'), t('L_mf_lim', 'depletion')))
    return '\n'.join(L)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'table2':
        sys.stdout.reconfigure(encoding='utf-8')
        print(table2_md())
        sys.exit(0)
    for win in ('N_drf', 'N_epi'):
        S_ = OUTPUT[win]; T = S_['training']; R = S_['summary']
        print('==', win, 'training n=%d %s | x: a=%.5f q=%.4f rms %.2f%% | wH: a=%.5f q=%.4f rms %.2f%%' % (
            T['n'], T['groups'], T['grav']['a'], T['grav']['q'], T['grav']['rms_pct'], T['wH']['a'], T['wH']['q'], T['wH']['rms_pct']))
        for k in ('T_ad_fc', 'T_ad_lim', 'T_mf_fc', 'T_mf_lim', 'closed_lim', 'L_des_noLW_lim', 'L_des_lim', 'L_ad_lim', 'L_mf_lim', 'L_des_pwp', 'L_ad_pwp', 'L_mf_pwp'):
            v, p = R[k], R[k + '_pct']
            print('  %-16s %+.4f..%+.4f median %+.4f | %% of %s: 13 Oxisols %.0f..%.0f (median %.0f); without LBd %.0f..%.0f' % (
                k, v['min'], v['max'], v['median'], p['base'], p['ox13']['min'], p['ox13']['max'], p['ox13']['median'], p['ox12']['min'], p['ox12']['max']))
        for k in ('T_ad_fc', 'T_ad_lim', 'L_des_lim', 'L_ad_lim'):
            g = R['regression_' + k]
            print('  %s against rho_b LW: r = %.2f, slope %.3f, intercept %+.4f' % (k, g['r'], g['slope'], g['intercept']))
        print('  additive minus mass-fraction over closed form (lim):', {k: round(v, 3) for k, v in R['excess_vs_closed_lim']['ratio'].items()},
              'rms diff %.4f' % R['excess_vs_closed_lim']['rms_diff'])
        print('  pairs:', {k: (round(v['min'], 4), round(v['max'], 4)) for k, v in R['pairs'].items()})
        print('  US soils at 0.20:', {k: (round(v['min'], 4), round(v['max'], 4)) for k, v in R['us_theta_020'].items()})
        print('  others:', {k: {a: (round(b, 4) if b is not None else None) for a, b in v.items() if a in ('T_ad_lim', 'T_mf_lim', 'L_des_lim', 'L_ad_lim', 'L_mf_lim')} for k, v in R['others'].items()})
        print('  max |H_gg/(0.1119 (LW+SOCeq)) - 1| = %.4f' % R['H_equiv_check_max'])
    print('LW for a closed-form excess of 0.02:', {k: round(v, 3) for k, v in OUTPUT['LW_threshold_excess_002'].items()})

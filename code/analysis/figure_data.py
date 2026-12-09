"""Export the data plotted in each figure of the article (one JSON per figure, data/figdata/figN.json).
Numbers are taken from the campaign outputs and from numbers_main.json, numbers_bias.json (Fig. 4c-d) and
numbers_field_test.json (Fig. 10); nothing is re-modelled here. Figs. 8 and 9 come from the regional extension."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, math, csv
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa: F401,F403  (cs, soil_db, series, hyp, fit_hyperbola, desilets_g, uts, A ...)
import numpy as np
from scipy.optimize import curve_fit
from crns.mctal import Mctal

NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
DR = _os.path.join(_ROOT, 'mcnp_simulations')
FD = _os.path.join(_ROOT, 'data', 'figdata')
os.makedirs(FD, exist_ok=True)
GROUP_LABEL = {'oxisol': 'Oxisols (Latossolos)', 'ultisol': 'Ultisol (Argissolo)', 'sand': 'Quartzipsamment',
         'us': 'US COSMOS soils', 'reference': 'Reference matrices', 'site': 'COSMIC-SWAMP sites'}


def group(soil):
    return soil_db[soil].get('group') if soil in soil_db else '?'


def r6(x):
    if isinstance(x, (list, tuple, np.ndarray)):
        return [r6(v) for v in x]
    if isinstance(x, dict):
        return {k: r6(v) for k, v in x.items()}
    if isinstance(x, (float, np.floating)):
        if x != x:
            return None
        return float('%.6g' % x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


def save(name, d):
    json.dump(r6(d), open(os.path.join(FD, name + '.json'), 'w', encoding='utf-8', newline='\n'), ensure_ascii=False, indent=1)
    print('saved', name)


# ------------------------------------------------------------------ Fig 1
def fig1():
    drf = [(float(r['E (MeV)']) * 1e6, float(r['R(E) (cm2)'])) for r in
           csv.DictReader(open(DR + '/analysis/detector_drf.csv', encoding='utf-8-sig'), delimiter=';')]
    curve_list = []
    for cid, tag in (('S1_LAT_MEDIO_BR_t010', 'Average Oxisol, θ = 0.10'), ('S1_LAT_MEDIO_BR_t040', 'Average Oxisol, θ = 0.40'),
                     ('S1_NEOSSOLO_QUARTZ_t010', 'Quartzipsamment, θ = 0.10')):
        m = Mctal(DR + '/runs/%s/mctal' % cid); meta = json.load(open(DR + '/runs/%s/meta.json' % cid, encoding='utf-8'))
        r = A.extract_crns({'id': cid, 'meta': meta, 'm': m}); spec = r['spectra'][0]
        E = np.array(spec['E']); v = np.array(spec['v'])
        lo = np.concatenate([[1e-11], E[:-1]]); Em = np.sqrt(lo * E); du = np.log(E / lo)
        curve_list.append(dict(id=cid, label=tag, E_eV=(Em[1:] * 1e6).tolist(), phi=(v / du)[1:].tolist()))
    yref = max(curve_list[0]['phi'])
    for c in curve_list:
        c['phi_rel'] = [y / yref for y in c.pop('phi')]
    save('fig1', dict(spectra=curve_list, drf_E_eV=[e for e, _ in drf], drf_R_cm2=[r_ for _, r_ in drf],
                         note='Lethargy flux at 1.5 m per source particle, normalized to the maximum of the average Oxisol at theta = 0.10'))


# ------------------------------------------------------------------ Fig 2
def fit_N0(th, N, func):
    g = np.array([func(t) for t in th])
    return np.sum(N * g / N**2) / np.sum(g * g / N**2)


def fig2():
    rb = 1.4
    out = {}
    tt = np.linspace(0.04, 0.42, 120)
    for key, win in (('drf', 'N_drf'), ('thl', 'N_thl')):
        pts = series('REF_SILICA', window=win)
        th = np.array([p[0] for p in pts]); N = np.array([p[1] for p in pts])
        ref = N[np.isclose(th, 0.2)][0]; sel = th >= 0.05
        d = dict(theta=th[sel].tolist(), N_rel=(N[sel] / ref).tolist(), curves={})
        funcs = {'drf': (('Desilets/TECDOC', lambda t: desilets_g(t, rb, 0, 0)), ('UTS drf', lambda t: uts(t, rb, 0, 0, 'MCNP drf'))),
                 'thl': (('UTS THL', lambda t: uts(t, rb, 0, 0, 'MCNP THL')),)}[key]
        for name, func in funcs:
            N0 = fit_N0(th[sel], N[sel], func)
            rm = [v for v in NUM['validation'] if v['soil'] == 'REF_SILICA' and v['window'] == win and v['function'] == name][0]['rmse']
            d['curves'][name] = dict(theta=tt.tolist(), N_rel=(N0 * np.array([func(t) for t in tt]) / ref).tolist(), rmse=rm)
        out[key] = d
    pts = []
    for c in cs:
        if c['study'] in ('S0', 'S1') and c['zstar'] == c['zstar'] and c['D86s'] == c['D86s'] and c['theta'] > 0:
            pts.append(dict(zstar=c['zstar'], D86=c['D86s'], group=GROUP_LABEL[group(c['soil'])]))
    out['d86'] = dict(points=pts, stats=NUM['d86_vs_zstar'])
    out['ratios_010_040'] = {k: NUM[k] for k in NUM if k.startswith('ref_ratio')}
    th = {p[0]: p[1] for p in series('REF_SILICA', window='N_thl')}
    out['ratios_010_040']['ref_ratio_010_040_N_thl'] = th[0.1] / th[0.4]
    save('fig2', out)


# ------------------------------------------------------------------ Fig 3
def fig3():
    U = NUM['universal_drf']; pu = U['p']
    sel = [c for c in cs if c['study'] in ('S0', 'S1', 'S2') and c.get('wH') and c['soil'] != 'AGUA'
           and not c['meta'].get('theta_profile') and c['wH'] > 0.004]
    x1 = np.array([c['wH'] for c in sel]); x2 = np.array([c['H_vol'] for c in sel]); y = np.array([c['N_drf'] for c in sel])
    x3 = np.array([c['theta'] / c['rho_bd'] + (c['LW'] or 0) + (c['SOCeq'] or 0) for c in sel])
    r1 = (y / hyp(x1, *pu) - 1) * 100
    yscale = y.max()
    pv, _ = curve_fit(hyp, x2, y / yscale, p0=[1.0, 0.005, 0.2], maxfev=50000); pv[0] *= yscale
    r2 = (y / hyp(x2, *pv) - 1) * 100
    pg, _ = curve_fit(hyp, x3, y / yscale, p0=[1.0, 0.05, 0.3], maxfev=50000); pg[0] *= yscale
    r3 = (y / hyp(x3, *pg) - 1) * 100
    pts = [dict(wH_pct=100 * c['wH'], N_rel=c['N_drf'] / pu[0], group=GROUP_LABEL[group(c['soil'])], no_structural_H=(c['study'] == 'S2'))
           for c in sel]
    w = np.linspace(0.4, 5.0, 200) / 100
    save('fig3', dict(points=pts, curve=dict(wH_pct=(100 * w).tolist(), N_rel=(hyp(w, *pu) / pu[0]).tolist()),
                         a=pu[1], q=pu[2], rms_wH=U['rms'], n=U['n'],
                         residuals_pct={'volumetric_H': r2.tolist(), 'gravimetric_water': r3.tolist(), 'wH': r1.tolist()}))


# ------------------------------------------------------------------ Fig 4
def fig4():
    with_lw = series('LAT_MEDIO_BR', 'S1', 'N_drf'); no_lw = series('LAT_MEDIO_BR', 'S2', 'N_drf')
    ref = [p[1] for p in with_lw if abs(p[0] - 0.3) < 1e-9][0]
    q = [x for x in NUM['equivalence'] if x['soil'] == 'LAT_MEDIO_BR' and x['window'] == 'N_drf' and abs(x['theta'] - 0.2) < 1e-6][0]
    n02 = [p[1] for p in with_lw if abs(p[0] - 0.2) < 1e-6][0] / ref
    a = dict(with_LW=dict(theta=[p[0] for p in with_lw], N_rel=[p[1] / ref for p in with_lw]),
             without_LW=dict(theta=[p[0] for p in no_lw if p[0] > 0], N_rel=[p[1] / ref for p in no_lw if p[0] > 0]),
             arrow=dict(theta_from=0.2, theta_to=q['theta_eq'], N_rel=n02, dtheta_eq=q['theta_eq'] - 0.2, rhoLW=q['LW_vol']),
             LW=with_lw[0][3]['LW'])
    soils = []
    for soil, name in (('LAT_MEDIO_BR', 'Average Oxisol'), ('F4_LVd_MG', 'LVAd-4 (MG)'), ('P2_LVdf_SP', 'LVdf (SP)'), ('P3_LVwf_SP', 'LVwf (SP)')):
        qq = [x for x in NUM['equivalence'] if x['soil'] == soil and x['window'] == 'N_drf' and x['theta'] <= 0.35 + 1e-9]
        soils.append(dict(name=name, theta_pred=[x['theta'] for x in qq], F_wH=[x['factor_wH'] for x in qq],
                          theta_sim=[x['theta'] for x in qq if x['inside']], F_sim=[x['factor_sim'] for x in qq if x['inside']]))
    # (c), (d): bias of the additive correction, soil by soil (numbers_bias.json, written by numbers_bias.py)
    V = json.load(open(OUT + '/tables/numbers_bias.json', encoding='utf-8'))['N_drf']
    short = {'LAT_MEDIO_BR': 'Average Oxisol', 'FERRALSOL_HYBRAS': 'Oxisol, HYBRAS', 'P1_LAdx_BA': 'LAdx (BA)', 'P2_LVdf_SP': 'LVdf (SP)',
             'P3_LVwf_SP': 'LVwf (SP)', 'P4_LBd_PR': 'LBd (PR)', 'F1_LEd_MG': 'LVd-1 (MG)', 'F2_LRd_MG': 'LVdf-2 (MG)', 'F3_LEd_MG': 'LVd-3 (MG)',
             'F4_LVd_MG': 'LVAd-4 (MG)', 'F5_LAa_ES': 'LAd-5 (ES)', 'F6_LEd_MG': 'LVd-6 (MG)', 'F7_LUd_MG': 'LVAd-7 (MG)',
             'ARGISSOLO_HYBRAS': 'Ultisol', 'NEOSSOLO_QUARTZ': 'Quartzipsamment', 'SITIO_BA_PIVO': 'Site: Bahia pivot', 'SITIO_GO_ARROZ': 'Site: Goiás field'}
    c = dict(soils=[dict(name=short[r['soil']], group=GROUP_LABEL[r['group']], rhoLW=r['LW_vol'], additive=r['T_ad_lim'], mass_fraction=r['T_mf_lim'],
                         closed_form=r['closed_lim'], paired=r.get('P_T_lim')) for r in V['soils'] if r['study'] == 'S1'],
             us_soils=[dict(name=e['soil'], rhoLW=e['LW_vol'], additive=e['T_ad'], mass_fraction=e['T_mf'], closed_form=e['closed'])
                       for e in V['us'] if abs(e['theta'] - 0.20) < 1e-9],
             note='estimate minus true water content (m3 m-3) at the irrigation threshold (US soils at theta = 0.20), calibration transferred '
                  'from the simulated soils without structural water')
    d = [dict(name=short[r['soil']], group=GROUP_LABEL[r['group']], rhoLW=r['LW_vol'], depletion=r['depletion'],
              desilets_no_LW_pct=100 * r['L_des_noLW_lim'] / r['depletion'], desilets_pct=100 * r['L_des_lim'] / r['depletion'],
              additive_pct=100 * r['L_ad_lim'] / r['depletion'], mass_fraction_pct=100 * r['L_mf_lim'] / r['depletion'],
              desilets_no_LW=r['L_des_noLW_lim'], desilets=r['L_des_lim'], additive=r['L_ad_lim'], mass_fraction=r['L_mf_lim'])
         for r in sorted(V['soils'], key=lambda r: r['LW_vol'])]
    save('fig4', dict(a=a, b=soils, c=c, d=d))


# ------------------------------------------------------------------ Fig 10 (external test, numbers_field_test.json, written by numbers_field_test.py)
def fig10():
    X = json.load(open(OUT + '/tables/numbers_field_test.json', encoding='utf-8'))
    G = X['general_calibration']; F = G['functions']
    xx = np.linspace(0.10, 1.35, 126)
    a0, a1, a2 = A.DESILETS_2010
    sa, sq = X['simulated_curves']['x']['a'], X['simulated_curves']['x']['q']
    a = dict(points=[dict(x=p['x'], N=p['Nscaled'], network=p['network']) for p in G['dates']],
             curves={'Desilets et al. (2010)': dict(x=xx.tolist(), N=(F['D10-ad']['scale'] * (a0 / (xx + a2) + a1)).tolist(), mae=F['D10-ad']['mae']),
                     'Simulated detector': dict(x=xx.tolist(), N=(F['SIM-ad']['scale'] * (sa + sq * xx) / (sa + xx)).tolist(), mae=F['SIM-ad']['mae'])},
             x_max_simulated=X['simulated_curves']['x']['x_max'])
    T = X['transfer']['calibration']
    tag = (('D10-ad', 'Desilets,\nadditive'), ('D10-mf', 'Desilets,\nmass fraction'), ('UTS', 'UTS'), ('SIM-ad', 'Simulated,\nadditive'),
           ('SIM-wH', 'Simulated,\nw$_H$'))
    b = [dict(key=k, label=lab, rmse=[T['locations'][s][k]['rmse'] for s in T['locations']], median=T['summary'][k]['rmse_median']) for k, lab in tag]
    c = dict(points=[dict(excess=p['excess'], residual=e, network=p['network']) for p, e in zip(G['dates'], F['D10-ad']['residual'])],
             slope=F['D10-ad']['slope_vs_excess'], mean_residual=F['D10-ad']['bias'],
             mean_excess=float(np.mean([p['excess'] for p in G['dates']])))
    save('fig10', dict(a=a, b=b, sites=list(T['locations']), c=c))


# ------------------------------------------------------------------ Fig 5
NAMES = {'ARGISSOLO_HYBRAS': 'Ultisol (HYBRAS mean)', 'FERRALSOL_HYBRAS': 'Oxisol (HYBRAS mean)', 'LAT_MEDIO_BR': 'Average Oxisol (Bw, n = 96)',
         'NEOSSOLO_QUARTZ': 'Quartzipsamment', 'P1_LAdx_BA': 'LAdx, Bahia', 'P2_LVdf_SP': 'LVdf, São Paulo', 'P3_LVwf_SP': 'LVwf, São Paulo',
         'P4_LBd_PR': 'LBd, Paraná', 'F1_LEd_MG': 'LVd-1, Minas Gerais', 'F2_LRd_MG': 'LVdf-2, Minas Gerais', 'F3_LEd_MG': 'LVd-3, Minas Gerais',
         'F4_LVd_MG': 'LVAd-4, Minas Gerais', 'F5_LAa_ES': 'LAd-5, Espírito Santo', 'F6_LEd_MG': 'LVd-6, Minas Gerais', 'F7_LUd_MG': 'LVAd-7, Minas Gerais',
         'SITIO_BA_PIVO': 'Site: Bahia centre pivot', 'SITIO_GO_ARROZ': 'Site: Goiás rain-fed field'}


def fig5():
    rows = []
    for l in NUM['agro']:
        if l['soil'] == 'P4_LBd_PR':
            continue
        rows.append(dict(name=NAMES[l['soil']], group=GROUP_LABEL[l['group']], retention_estimated=bool(l['estimated_retention']),
                         t_drf_h={k: l['N_drf']['hours'][k] for k in ('500', '1000', '2000')}, t_epi_1000_h=l['N_epi']['hours']['1000'],
                         AW_in_D86_mm=l['aw'] * l['D86_lim'] * 10, two_sigma_24h_mm=2 * l['N_drf']['sig_mm_24h']['1000']))
    rows.sort(key=lambda r: r['t_drf_h']['1000'])
    p4 = [l for l in NUM['agro'] if l['soil'] == 'P4_LBd_PR'][0]
    save('fig5', dict(rows=rows, omitted=dict(name=NAMES['P4_LBd_PR'], t_drf_1000_h=p4['N_drf']['hours']['1000'])))


# ------------------------------------------------------------------ Fig 6
def fig6():
    a = []
    for soil, tag in (('NEOSSOLO_QUARTZ', 'Quartzipsamment (ρb 1.59, LW 0.006)'), ('ARGISSOLO_HYBRAS', 'Ultisol (1.50, 0.039)'),
                      ('LAT_MEDIO_BR', 'Average Oxisol (1.19, 0.118)'), ('F4_LVd_MG', 'LVAd-4 (1.10, 0.165)')):
        pts = sorted([(c['theta'], c['D86s']) for c in cs if c['soil'] == soil and c['study'] == 'S1' and c['theta'] > 0])
        a.append(dict(label=tag, theta=[p[0] for p in pts], D86=[p[1] for p in pts]))
    b = []
    for p in NUM['surface_weights']:
        b.append(dict(soil='Average Oxisol' if p['soil'] == 'LAT_MEDIO_BR' else 'Quartzipsamment', top_layer_cm=p['layer_cm'],
                      theta_top=p['theta_top'], theta_bottom=p['theta_bottom'], weight_top_pct=100 * p['top_weight']))
    save('fig6', dict(a=a, b=b))


# ------------------------------------------------------------------ Fig 7
def fig7():
    V = [v for v in NUM['vegetation'] if v['bwe_mm']]
    alt = {}
    for c in cs:
        if c['study'] == 'S5' and isinstance(c['meta']['case'].get('vegetation'), dict):
            veg = c['meta']['case']['vegetation']; alt[veg['bwe_mm']] = veg['height_m']
    a = []
    for win, tag in (('dN_drf', 'Moderated detector'), ('dN_epi', 'Epithermal flux')):
        for th in (0.25, 0.35):
            vv = sorted([(v['bwe_mm'], v[win], v['err']) for v in V if abs(v['theta'] - th) < 1e-6])
            a.append(dict(signal=tag, theta=th, bwe_mm=[x for x, _, _ in vv], dN_pct=[y for _, y, _ in vv], err_pct=[e for _, _, e in vv]))
    ag = [l for l in NUM['agro'] if l['group'] == 'oxisol' and l['soil'] != 'P4_LBd_PR']
    band = dict(lo=min(l['N_drf']['dN_pct'] for l in ag), hi=max(l['N_drf']['dN_pct'] for l in ag))
    F = NUM['iron']
    b = []
    for tag, key in (('Fe → Si', 'fe_substitute'), ('Traces removed', 'no_traces'), ('Traces × 3', 'trace_factor')):
        ff = [f for f in F if key in f['variant']]
        d = dict(variant=tag, n=len(ff))
        for win in ('dN_epi', 'dN_drf', 'dN_therm'):
            v = [f[win] for f in ff]
            d[win] = dict(mean=float(np.mean(v)), min=min(v), max=max(v), values=v)
        b.append(d)
    save('fig7', dict(a=a, canopy_height_m={str(k): v for k, v in sorted(alt.items())}, signal_band_pct=band, b=b))


if __name__ == '__main__':
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig10):
        f()

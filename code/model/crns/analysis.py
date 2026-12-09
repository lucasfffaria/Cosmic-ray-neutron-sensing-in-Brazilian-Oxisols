# -*- coding: utf-8 -*-
"""
ANALYSIS of the campaign results (Python standard library only).

Reads the MCTAL files of the stored runs, extracts the quantities of each
model and builds the six campaign tables read by the analysis scripts of the
article (mcnp_simulations/analysis/*.csv):

 CRNS  counts per case at the detector (epithermal band, THL and Franz
       windows, thermal band, and the count of the modelled detector obtained
       by folding the fine spectrum with its response function); sensing
       depth D86 from the cell-flagging tallies; published calibration
       functions: 3-parameter hyperbola (Koehli et al., 2021, eq. 14),
       Desilets with the coefficients of IAEA-TECDOC-1809 and of 2010, UTS
       (Koehli et al., 2021, Table A1) and the universal calibration of
       Franz et al. (2013, hmf); two-layer profiles (S4) and atmosphere (S6).
 DRF   response function of the detector (C1).
 GAMMA photon transmission, MCNP against Beer-Lambert (XCOM) (T0).
"""
import glob
import math
import os

from . import util
from .mctal import Mctal
from . import gamma_model

NAN = float('nan')
BANDS = ['thermal', 'epithermal', 'fast', 'high_energy']
DESILETS_2010 = (0.0808, 0.372, 0.115)
TECDOC_1809 = (0.0869, 0.3720, 0.1236)
UTS = {  # Koehli et al. (2021), Table A1: p0..p7
    'MCNP drf': (1.0940, 0.0280, 0.254, 3.537, 0.139, -0.00140, -0.0088, 0.0001150),
    'MCNP THL': (1.2650, 0.0259, 0.135, 1.237, 0.063, -0.00021, -0.0117, 0.0001200),
}
RHO_UTS = 1.43


def franz_eq5(hmf):
    return 4.486 * math.exp(-48.1 * hmf) + 4.195 * math.exp(-6.181 * hmf)


def z_star_franz(rho_bd, lw, soc, theta):
    """Effective depth (cm) of Franz et al. (2012a, 2013), eq. 3."""
    return 5.8 / (rho_bd * (lw + soc) + theta + 0.0829)


def hmf_franz(theta, rho_bd, lw, soc, P_hpa=1013.25, T_C=25.0, r_m=335.0):
    """Hydrogen molar fraction in the support volume (Franz et al., 2013, eq. 4):
    air hemisphere (radius 335 m; air = 79 % N + 21 % O by mass) + soil
    cylinder (radius 335 m, depth z*); soil = SiO2 + structural water +
    SOC equivalent + pore water."""
    rho_air = P_hpa * 100.0 * 0.0289647 / (8.314462618 * (T_C + 273.15))  # kg/m3
    m_air = 2.0 / 3.0 * math.pi * r_m ** 3 * rho_air * 1000.0               # g
    n_air = m_air * (0.79 / 14.007 + 0.21 / 15.999)
    z = z_star_franz(rho_bd, lw, soc, theta) / 100.0                   # m
    V = math.pi * r_m ** 2 * z * 1e6                                       # cm3
    m_soil = rho_bd * V
    n_si = 3.0 * m_soil * max(0.0, 1 - lw - soc) / 60.084
    m_h2o = m_soil * (lw + soc) + theta * V
    n_h2o = 3.0 * m_h2o / 18.015
    H = 2.0 * m_h2o / 18.015
    return H / (n_air + n_si + n_h2o)


# ---------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------
def load_cases(run_dirs, state=None, checked_dir=None):
    """Reads mctal and meta.json of every run folder found in `run_dirs`.

    state: content of run_state.json ({run id: record}); the runs of `checked_dir` whose status is not 'ok' are
    skipped. Returns ({run id: dict(id, meta, m, state, dir)}, warnings)."""
    state = state or {}
    cases, warnings = {}, []
    for base in run_dirs:
        for d in sorted(glob.glob(os.path.join(base, '*'))):
            cid = os.path.basename(d)
            mct = os.path.join(d, 'mctal')
            meta = util.read_json(os.path.join(d, 'meta.json'))
            if not os.path.exists(mct):
                cand = sorted(glob.glob(os.path.join(d, 'mcta?')))
                mct = cand[-1] if cand else None
            if not mct:
                continue
            if meta is None:
                continue
            e = state.get(cid, {})
            if base == checked_dir and e.get('status') not in ('ok', None):
                continue
            try:
                m = Mctal(mct)
            except Exception as ex:
                warnings.append('%s: unreadable MCTAL (%s)' % (cid, ex))
                continue
            cases[cid] = {'id': cid, 'meta': meta, 'm': m, 'state': e, 'dir': d}
    return cases, warnings


# ---------------------------------------------------------------------------
# CRNS
# ---------------------------------------------------------------------------
def _crossing(xs, ys, level):
    """first x at which y (decreasing) crosses `level` (log-linear interpolation)."""
    pts = [(x, y) for x, y in zip(xs, ys) if y == y and y > 0]
    if not pts:
        return NAN
    if pts[0][1] <= level:
        return pts[0][0] * pts[0][1] / level if pts[0][1] > 0 else NAN
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if y0 >= level >= y1:
            if y1 <= 0 or y0 == y1:
                return x1
            return x0 + (x1 - x0) * math.log(y0 / level) / math.log(y0 / y1)
    return NAN


def extract_crns(c):
    meta, m = c['meta'], c['m']
    r = {'id': c['id'], 'meta': meta, 'N': {}, 'warnings': []}
    t4 = m[4]
    nb = t4.n_real_bins('e')
    for i, b in enumerate(BANDS[:nb]):
        r['N'][b] = t4.value(e=i)
    for name, num in (('THL', 34), ('Franz', 44)):
        if num in m:
            r['N'][name] = m[num].value(e=1)
    # fine spectra
    r['spectra'] = []
    for spec in meta['tallies'].get('spectra', []):
        if spec['num'] in m:
            t = m[spec['num']]
            n = t.n_real_bins('e')
            E = list(t.bins['e'][:n]) if len(t.bins['e']) >= n else list(spec['e'])[:n]
            vals = [t.value(e=i) for i in range(n)]
            r['spectra'].append({'height_m': spec['height_m'], 'E': E,
                                   'v': [v for v, _ in vals], 'r': [e for _, e in vals]})
    # cell flagging. MCNP writes 2 "d" bins in a tally with CF. Instead of
    # assuming their order, the bin (or the sum) that is the TOTAL is
    # identified - it must equal the control tally F4 (same cell, same bins) -
    # and whether the other one is "flagged" (fraction falls with depth) or
    # "unflagged".
    ctrl = r['N']['epithermal'][0]
    mode = 'd0=total'
    if 94 in m and m[94].n['d'] >= 2 and ctrl > 0:
        a, b = m[94].value(d=0, e=1)[0], m[94].value(d=1, e=1)[0]
        if abs(a - ctrl) <= 2e-4 * ctrl:
            mode = 'd0=total'
        elif abs(b - ctrl) <= 2e-4 * ctrl:
            mode = 'd1=total'
        elif abs(a + b - ctrl) <= 2e-3 * ctrl:
            mode = 'sum=total'
        else:
            r['warnings'].append('the CF bins do not match the control tally')

    def pair(t, ie):
        """(other, total) for the energy bin ie."""
        if t.n['d'] < 2:
            return NAN, NAN
        a, b = t.value(d=0, e=ie)[0], t.value(d=1, e=ie)[0]
        if mode == 'd1=total':
            return a, b
        if mode == 'sum=total':
            return b, a + b
        return b, a
    raw = []
    for p in meta['tallies'].get('depth', []):
        if p['num'] in m:
            raw.append((p['depth_cm'], pair(m[p['num']], 1), pair(m[p['num']], 0)))
    fr_ep0 = [o / t if t else NAN for _, (o, t), _ in raw]
    inverted = len(fr_ep0) > 2 and fr_ep0[-1] > fr_ep0[0]
    if inverted:
        r['warnings'].append('CF: the written bin is the "unflagged" one (handled automatically)')

    def fraction(o, t):
        if not t:
            return NAN
        return 1.0 - o / t if inverted else o / t
    depth_list = [d for d, _, _ in raw]
    fr_epi = [fraction(*pe) for _, pe, _ in raw]
    fr_ter = [fraction(*pt) for _, _, pt in raw]
    if 94 in m:
        r['soil_fraction'] = fraction(*pair(m[94], 1))
        r['soil_fraction_thermal'] = fraction(*pair(m[94], 0))
    r['cf'] = {'depths': depth_list, 'epi': fr_epi, 'therm': fr_ter, 'mode': mode + (' inverted' if inverted else '')}
    r['D86_all'] = _crossing(depth_list, fr_epi, 0.14)
    fs = r.get('soil_fraction', NAN)
    r['D86_soil'] = _crossing(depth_list, [x / fs for x in fr_epi], 0.14) if fs and fs == fs else NAN
    r['D86_thermal'] = _crossing(depth_list, [x / r['soil_fraction_thermal'] for x in fr_ter], 0.14) \
        if r.get('soil_fraction_thermal') else NAN
    # soil profile, current, air profile
    try:
        ps = meta['tallies']['soil_profile']
        t = m[ps['num']]
        r['soil_profile'] = [(a, b, t.value(f=i, e=0)[0], t.value(f=i, e=1)[0])
                            for i, (a, b) in enumerate(ps['depths'])]
    except Exception:
        r['soil_profile'] = []
    try:
        t = m[701]
        r['current'] = (t.value(c=0, e=1)[0], t.value(c=1, e=1)[0])
    except Exception:
        r['current'] = (NAN, NAN)
    try:
        pa = meta['tallies']['air_profile']
        t = m[pa['num']]
        r['air_profile'] = [(zb, zt, t.value(f=i, e=1)[0]) for i, (zb, zt) in enumerate(pa['z'])]
    except Exception:
        r['air_profile'] = []
    return r


def fold_drf(r, drf):
    """N_drf = sum phi_i R(E_i) with the fine spectrum at 1.5 m."""
    if not drf or not r.get('spectra'):
        return
    spec = r['spectra'][0]
    Es = [p[0] for p in drf]
    Rs = [p[1] for p in drf]
    lo = 1e-11
    tot, var = 0.0, 0.0
    for E, v, e in zip(spec['E'], spec['v'], spec['r']):
        Em = math.sqrt(lo * E) if lo > 0 else E / 2
        lo = E
        if Em < Es[0]:
            R = Rs[0]
        elif Em > Es[-1]:
            R = Rs[-1]
        else:
            R = util.interp(Em, Es, Rs, log_x=True, log_y=True)
        tot += v * R
        var += (v * e * R) ** 2
    if tot > 0:
        r['N']['drf'] = (tot, math.sqrt(var) / tot)


def soil_properties(meta, soil_db=None):
    comp = meta.get('composition', {})
    case = meta.get('case', {})
    soil = soil_db.get(meta.get('soil')) if soil_db else None
    return dict(rho_bd=meta.get('rho_bd') or 0.0, LW=comp.get('LW_g_g', 0.0),
                SOCeq=comp.get('SOCeq_g_g', 0.0), Corg=comp.get('Corg_g_g', 0.0),
                h=meta.get('atmosphere', {}).get('humidity_g_m3', 15.0),
                P=meta.get('atmosphere', {}).get('pressure_hpa', 1013.25),
                T=meta.get('atmosphere', {}).get('temperature_C', 25.0),
                soil=soil, case=case)


def hyperbola(theta, p):
    Nmax, a, q = p
    return Nmax * (a + q * theta) / (a + theta)


def inv_hyperbola(N, p):
    Nmax, a, q = p
    den = N - q * Nmax
    return a * (Nmax - N) / den if den else NAN


def fit_series(pts, props):
    """pts: list (theta, N, rel_error). Returns a dict of fits."""
    pts = [p for p in pts if p[1] > 0]
    if len(pts) < 3:
        return {}
    th = [p[0] for p in pts]
    N = [p[1] for p in pts]
    sg = [max(p[1] * p[2], 1e-6 * p[1]) for p in pts]
    out = {}
    i0 = min(range(len(th)), key=lambda i: th[i])
    fit = util.lm_fit(lambda x, p: hyperbola(x, p), [N[i0] * 1.05, 0.12, 0.3], th, N, sg,
                         bounds=[(0, None), (1e-4, 5.0), (0.0, 0.99)])
    if fit['ok']:
        p = fit['p']
        res = [inv_hyperbola(n, p) - t for t, n in zip(th, N)]
        out['hyperbola'] = dict(p=p, ep=fit['ep'], chi2_red=fit['chi2_red'],
                                rmse_theta=math.sqrt(sum(x * x for x in res) / len(res)))
    rb, lw, soc = props['rho_bd'], props['LW'], props['SOCeq']
    for name, (a0, a1, a2) in (('Desilets/TECDOC', TECDOC_1809), ('Desilets 2010', DESILETS_2010)):
        if rb <= 0:
            continue
        for label, lw_, soc_ in ((name, lw, soc), (name + ' no LW', 0.0, soc)):
            g = [a0 / (t / rb + lw_ + soc_ + a2) + a1 for t in th]
            w = [1.0 / s ** 2 for s in sg]
            N0 = sum(wi * n * gi for wi, n, gi in zip(w, N, g)) / sum(wi * gi * gi for wi, gi in zip(w, g))
            res = []
            for t, n in zip(th, N):
                x = n / N0 - a1
                est = rb * (a0 / x - a2 - lw_ - soc_) if x > 0 else NAN
                res.append(est - t)
            ok = [x for x in res if x == x]
            out[label] = dict(N0=N0, residuals=res,
                               rmse_theta=math.sqrt(sum(x * x for x in ok) / len(ok)) if ok else NAN,
                               max_bias=max(ok, key=abs) if ok else NAN)
    return out


def fit_uts(pts, props, param_set):
    p0, p1, p2, p3, p4, p5, p6, p7 = UTS[param_set]
    rb, lw, soc, h = props['rho_bd'], props['LW'], props['SOCeq'], props['h']
    if rb <= 0 or len(pts) < 2:
        return None

    def f(t):
        ts = RHO_UTS * (t / rb + lw + soc)
        return (p1 + p2 * ts) / (p1 + ts) * (p0 + p6 * h + p7 * h * h) + math.exp(-p3 * ts) * (p4 + p5 * h)
    th = [p[0] for p in pts]
    N = [p[1] for p in pts]
    g = [f(t) for t in th]
    ND = sum(n * gi for n, gi in zip(N, g)) / sum(gi * gi for gi in g)
    # domain: above the pole of the hyperbola (ts > -p1)
    lo = max(-0.3, rb * ((-p1 + 1e-4) / RHO_UTS - lw - soc))
    res = []
    for t, n in zip(th, N):
        est = util.bisection_root(lambda x: ND * f(x) - n, lo, 2.0)
        res.append((est - t) if est is not None else NAN)
    ok = [x for x in res if x == x]
    return dict(ND=ND, residuals=res, rmse_theta=math.sqrt(sum(x * x for x in ok) / len(ok)) if ok else NAN,
                curve=f)


def group_series(R):
    S = {}
    for cid, r in R.items():
        meta = r['meta']
        g = meta.get('study')
        if g not in ('S0', 'S1', 'S2', 'S7') or meta.get('theta') is None:
            continue
        key = (g, meta.get('soil'))
        S.setdefault(key, []).append(r)
    for k in S:
        S[k].sort(key=lambda r: r['meta']['theta'])
    return S


def series_points(srs, window):
    out = []
    for r in srs:
        if window in r['N']:
            v, e = r['N'][window]
            out.append((r['meta']['theta'], v, e))
    return out


def _f(x, nd=4):
    if x is None:
        return ''
    if isinstance(x, str):
        return x
    if x != x:
        return '-'
    if x == 0:
        return '0'
    if abs(x) >= 1e5 or abs(x) < 10 ** (-nd):
        return ('%.' + str(max(1, nd - 1)) + 'e') % x
    return ('%.' + str(nd) + 'g') % x


# ---------------------------------------------------------------------------
# campaign tables (header, rows of formatted cells); written with util.save_csv
# ---------------------------------------------------------------------------
def gamma_test_table(cases, xcom_path, tol=0.02):
    """T0: uncollided transmission, MCNP against Beer-Lambert with mu/rho of XCOM.
    Returns (header, rows, all_ok)."""
    Es, tab = gamma_model.read_xcom(xcom_path)
    rows, all_ok = [], True
    for c in sorted(cases, key=lambda c: c['id']):
        meta, t = c['meta'], c['m'][5]
        ie = t.n['e'] - 1
        direct_v = t.value(d=1, e=ie)[0] if t.n['d'] > 1 else NAN
        tot_v = t.value(d=0, e=ie)[0]
        r = meta['total_distance_cm']
        T_mc = direct_v * 4 * math.pi * r * r
        mu = gamma_model.mu_rho_mixture(meta['mass_fractions'], meta['energy_mev'], Es, tab)
        T_bl = math.exp(-mu * meta['rho_total'] * meta['thickness_cm'])
        ratio = T_mc / T_bl if T_bl > 0 else NAN
        ok = abs(ratio - 1) <= tol
        all_ok &= ok
        rows.append([c['id'], _f(meta['rho_total']), _f(mu), _f(T_bl), _f(T_mc), _f(ratio, 5),
                     _f(tot_v / direct_v if direct_v else NAN), 'OK' if ok else 'FAILED'])
    header = ['case', 'total rho (g/cm3)', 'mu/rho XCOM (cm2/g)', 'T Beer-Lambert', 'T MCNP (uncollided)',
              'MCNP/BL', 'buildup (total/uncollided)', 'result']
    return header, rows, all_ok


def detector_response(cases):
    """C1: sorted list (E in MeV, R(E) in cm2, relative error) of the detector response function."""
    pts = []
    for c in cases:
        meta = c['meta']
        v, e = c['m'][4].value()
        R = v * meta['gas_volume_cm3'] * meta['field_area_cm2']
        pts.append((meta['energy_mev'], R, e))
    pts.sort()
    return pts


def detector_drf_table(pts):
    rows = [[_f(E), _f(R), _f(100 * e, 3)] for E, R, e in pts]
    header = ['E (MeV)', 'R(E) (cm2)', 'error (%)']
    return header, rows


def extract_campaign(cases, drf, soil_db=None, warnings=None):
    """extract_crns + fold_drf + soil_properties for every CRNS case: {run id: record}."""
    R = {}
    for c in cases:
        try:
            r = extract_crns(c)
            fold_drf(r, drf)
            r['props'] = soil_properties(c['meta'], soil_db)
            R[c['id']] = r
        except Exception as e:
            if warnings is not None:
                warnings.append('%s: extraction failed (%s)' % (c['id'], e))
    return R


def crns_cases_table(R):
    """Quantities per case (fluxes per source particle)."""
    header = ['case', 'study', 'soil', 'theta', 'rho_bd', 'LW (g/g)', 'N epi', 'error %', 'N THL', 'N Franz',
              'N thermal', 'N drf', 'soil fraction', 'D86 all (cm)', 'D86 soil (cm)', 'z* Franz (cm)']
    rows = []
    for cid in sorted(R):
        r = R[cid]
        pr = r['props']
        th = r['meta'].get('theta')
        zf = z_star_franz(pr['rho_bd'], pr['LW'], pr['Corg'], th) if th is not None and pr['rho_bd'] else NAN
        rows.append([cid, r['meta'].get('study'), r['meta'].get('soil'), _f(th) if th is not None else '-',
                     _f(pr['rho_bd']), _f(pr['LW']), _f(r['N']['epithermal'][0]),
                     _f(100 * r['N']['epithermal'][1], 3), _f(r['N'].get('THL', (NAN,))[0]),
                     _f(r['N'].get('Franz', (NAN,))[0]), _f(r['N']['thermal'][0]),
                     _f(r['N'].get('drf', (NAN,))[0]), _f(r.get('soil_fraction', NAN), 3),
                     _f(r['D86_all'], 3), _f(r['D86_soil'], 3), _f(zf, 3)])
    return header, rows


def franz_hmf_table(R, series):
    """Universal calibration of Franz et al. (2013): N/Ns against hmf. Ns is the flux over the simulated water
    half-space (case S0_AGUA). Returns (header, rows, points) with points = {soil: [(hmf, N/Ns)]} for S0 and S1,
    or None when the water case is missing."""
    water = [r for r in R.values() if r['meta'].get('soil') == 'AGUA']
    if not water or 'Franz' not in water[0]['N']:
        return None
    Ns = water[0]['N']['Franz'][0]
    rows, points = [], {}
    for (g, soil), srs in sorted(series.items()):
        for r in srs:
            pr = r['props']
            if 'Franz' not in r['N'] or not pr['rho_bd']:
                continue
            hmf = hmf_franz(r['meta']['theta'], pr['rho_bd'], pr['LW'], pr['Corg'], pr['P'], pr['T'])
            y = r['N']['Franz'][0] / Ns
            prev = franz_eq5(hmf)
            rows.append([g, soil, _f(r['meta']['theta']), _f(hmf, 4), _f(y, 4), _f(prev, 4),
                         _f(100 * (y / prev - 1), 3)])
            if g in ('S1', 'S0'):
                points.setdefault(soil, []).append((hmf, y))
    header = ['study', 'soil', 'theta', 'hmf', 'N/Ns MCNP', 'N/Ns Franz eq.5', 'deviation (%)']
    return header, rows, points


def base_cases(R):
    """S1 cases indexed by (soil, theta): the reference of the S3, S5 and S6 variants."""
    base = {}
    for r in R.values():
        m = r['meta']
        if m.get('study') == 'S1' and m.get('theta') is not None:
            base[(m['soil'], round(m['theta'], 3))] = r
    return base


def atmosphere_table(R):
    """S6: count relative to the base case and the prediction of Rosolem et al. (2013) for air humidity."""
    base = base_cases(R)
    rows = []
    for r in sorted(R.values(), key=lambda r: r['id']):
        m = r['meta']
        b = base.get((m.get('soil'), round(m.get('theta') or -1, 3)))
        if not b:
            continue
        rel = r['N']['epithermal'][0] / b['N']['epithermal'][0]
        if m.get('study') == 'S6':
            atm = m.get('atmosphere', {})
            h = atm.get('humidity_g_m3')
            h0 = b['meta'].get('atmosphere', {}).get('humidity_g_m3', 15.0)
            prev = 1.0 / (1 + 0.0054 * (h - h0)) if h != h0 else 1.0
            rows.append([r['id'], _f(m['theta']), _f(h), _f(atm.get('pressure_hpa')), _f(rel, 5),
                         _f(prev, 5) if atm.get('pressure_hpa', 1013.25) > 1000 else '-'])
    header = ['case', 'theta', 'air humidity (g/m3)', 'pressure (hPa)', 'N/N(base)',
              'predicted Rosolem 2013']
    return header, rows


def profiles_table(R, series):
    """S4 (two-layer profiles): the uniform water content that gives the same count (from the S1 curve of the
    soil), the mean weighted by the depth sensitivity of the case itself (CF tallies) and the simple mean over D86."""
    rows = []
    for r in sorted(R.values(), key=lambda r: r['id']):
        m = r['meta']
        if m.get('study') != 'S4':
            continue
        srs = series.get(('S1', m['soil']))
        if not srs:
            continue
        pts = series_points(srs, 'epithermal')
        pair = sorted((p[1], p[0]) for p in pts)
        th_eq = util.interp(r['N']['epithermal'][0], [a for a, b in pair], [b for a, b in pair])
        per = m.get('theta_profile') or []
        bottom = m['case'].get('theta_bottom')
        # means weighted by the sensitivity of the case itself (CF)
        d = r['cf']['depths']
        fr = [x / r['soil_fraction'] for x in r['cf']['epi']] if r.get('soil_fraction') else []

        def th_at(z):
            for (a, b, t) in per:
                if a <= z < b:
                    return t
            return bottom
        if fr:
            weights, val, prev_d, prev_f = 0.0, 0.0, 0.0, 1.0
            for di, fi in zip(d, fr):
                w = max(0.0, prev_f - fi)
                val += w * th_at(0.5 * (prev_d + di))
                weights += w
                prev_d, prev_f = di, fi
            val += prev_f * bottom
            weights += prev_f
            th_cf = val / weights
        else:
            th_cf = NAN
        D = r['D86_soil'] if r['D86_soil'] == r['D86_soil'] else 20.0
        th_lin = sum(th_at(z + 0.5) for z in range(int(D))) / max(1, int(D))
        rows.append([r['id'], '; '.join('%g-%g cm: %.3f' % tuple(p) for p in per) + ' / bottom %.3f' % bottom,
                     _f(th_eq, 4), _f(th_cf, 4), _f(th_lin, 4), _f(r['D86_soil'], 3)])
    header = ['case', 'profile', 'equivalent theta (from the S1 curve)', 'CF-weighted mean',
              'simple mean 0-D86', 'D86 soil (cm)']
    return header, rows


def campaign_tables(cases, xcom_path, tol=0.02, soil_db=None, warnings=None):
    """The six tables of mcnp_simulations/analysis from the loaded cases: {file stem: (header, rows)}."""
    by_model = {}
    for c in cases.values():
        by_model.setdefault(c['meta'].get('model'), []).append(c)
    out = {}
    if by_model.get('gamma'):
        header, rows, _ = gamma_test_table(by_model['gamma'], xcom_path, tol)
        out['gamma_test'] = (header, rows)
    drf = None
    if by_model.get('detector'):
        pts = detector_response(by_model['detector'])
        drf = [(E, R) for E, R, _ in pts if R > 0]
        out['detector_drf'] = detector_drf_table(pts)
    if by_model.get('crns'):
        R = extract_campaign(by_model['crns'], drf, soil_db, warnings)
        series = group_series(R)
        out['crns_cases'] = crns_cases_table(R)
        fz = franz_hmf_table(R, series)
        if fz:
            out['franz_hmf'] = fz[:2]
        out['profiles'] = profiles_table(R, series)
        out['atmosphere'] = atmosphere_table(R)
    return out

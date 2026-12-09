# -*- coding: utf-8 -*-
"""
Post-processing of the regional extension (needs numpy and scipy).

Reads the regional runs (runs/), the R0 cases of the original campaign (read-only) and the spectra, and builds
the tables of tables/:

  regional_cases.csv         N per window (epithermal, THL, Franz, thermal, fast, high energy, drf), D86, soil fraction
  effect_B_ratios.csv        N_k/N_R0 and N_k/N_R1 per soil and theta (with 1 sigma)
  effect_B_shape.csv         dynamic range N(theta_low)/N(theta_high), slope of the ratio
  irrigation.csv             signal FC->threshold, sensitivity, counting time (R_ref x Effect A)
  sites_irrigation.csv       the same for the COSMIC-SWAMP sites (method of S7 of the manuscript)
  reproduction_TableS4.csv   R0 against the published Table S4
  universal_wH.csv           N/N* = (a + q wH)/(a + wH) per spectrum (residuals and parameters)
  desilets_uts.csv           RMSE in theta of the Desilets and UTS functions per spectrum
  D86.csv                    sensing depth per spectrum
  energy_groups.csv          responses per energy group of the source, folded with R0-R3 and the scenarios
  groups_folded_vs_direct.csv  folded responses against the direct runs
  extended_campaign.csv      site cases (and source-plane height, flux/current convention, when run)

Conventions: N is the tally per source particle (each spectrum normalised to its own current J_down >= Emin);
comparisons of SHAPE use ratios between water contents of the same spectrum; the absolute rate enters only
through R_ref x Effect A.
"""
import csv
import math
import os

import numpy as np
from scipy.optimize import brentq, curve_fit

from . import common as C
from . import public_soils as PS
from . import sources as SRC
from . import validation as V
from .campaign import load_original_model, original_cases
from crns import analysis as AN
from crns import studies as ST
from crns.source import phi_jedec

WINDOWS = [('N_drf', 'detector (DRF)'), ('N_epi', 'epithermal flux'), ('N_thl', '1 eV-10 keV window')]
UNIV_A, UNIV_Q = 0.00772, 0.305      # manuscript, N_drf, S0-S2 with wH > 0.4 %


def hyp(x, N0, a, q):
    return N0 * (a + q * x) / (a + x)


def fit_hyp(th, N):
    th, N = np.asarray(th, float), np.asarray(N, float)
    scale = N.max()
    p, _ = curve_fit(hyp, th, N / scale, p0=[1.05, 0.12, 0.3], bounds=([0, 1e-4, 0], [np.inf, 5, 0.99]),
                     maxfev=50000)
    p[0] *= scale
    return p


def desilets_g(th, rb, lw, soc, coef=AN.TECDOC_1809):
    a0, a1, a2 = coef
    return a0 / (th / rb + lw + soc + a2) + a1


def uts_g(th, rb, lw, soc, param_set='MCNP drf', h=15.0):
    p0, p1, p2, p3, p4, p5, p6, p7 = AN.UTS[param_set]
    ts = AN.RHO_UTS * (th / rb + lw + soc)
    return (p1 + p2 * ts) / (p1 + ts) * (p0 + p6 * h + p7 * h * h) + math.exp(-p3 * ts) * (p4 + p5 * h)


def rmse_theta(th, N, func):
    th, N = np.asarray(th, float), np.asarray(N, float)
    g = np.array([func(t) for t in th])
    N0 = np.sum(N * g / N ** 2) / np.sum(g * g / N ** 2)
    est = []
    for t, n in zip(th, N):
        try:
            est.append(brentq(lambda x: N0 * func(x) - n, -0.02, 2.0) - t)
        except ValueError:
            est.append(np.nan)
    est = np.array(est)
    return float(np.sqrt(np.nanmean(est ** 2))), est


# ----------------------------------------------------------------------------
# loading
# ----------------------------------------------------------------------------
class Data(object):
    def __init__(self, conf):
        self.conf = conf
        self.cfg_orig, self.soil_db, self.soil_data = load_original_model()
        self.orig_cases = original_cases(self.cfg_orig, self.soil_db, self.soil_data)
        self.manifest = C.read_json(C.CAMPAIGN['manifest'], {}) or {}
        self.state = C.read_json(C.CAMPAIGN['state'], {}) or {}
        self.orig_table = {r['case']: r for r in C.read_csv(os.path.join(conf.orig_analysis, 'crns_cases.csv'))}
        self.reg = {}
        self.orig = {}

    def load(self):
        for cid, info in (self.manifest.get('cases') or {}).items():
            if (self.state.get(cid) or {}).get('status') != 'ok':
                continue
            folder = C.campaign_path(info['folder'])
            r = V.extract_folder(folder, self.conf) if info.get('model') == 'crns' else None
            if r is None:
                continue
            x = V.number_summary(r)
            x['case'] = info
            x['spectra'] = r.get('spectra', [])
            x['cf'] = r.get('cf')
            x['control_error'] = (self.state.get(cid) or {}).get('rel_error')
            x['simulated'] = bool((self.state.get(cid) or {}).get('simulated'))
            self.reg[cid] = x
        return self

    def original(self, cid):
        """Original R0 result (MCTAL when available; otherwise crns_cases.csv)."""
        if cid in self.orig:
            return self.orig[cid]
        x = None
        p = V.original_folder(self.conf, cid)
        if os.path.exists(os.path.join(p, 'mctal')):
            r = V.extract_folder(p, self.conf)
            if r is not None:
                x = V.number_summary(r)
                x['spectra'] = r.get('spectra', [])
                x['data_source'] = 'original MCTAL'
        if x is None and cid in self.orig_table:
            t = self.orig_table[cid]
            e = float(t['error %']) / 100
            f = lambda k: float(t[k]) if t[k] not in ('-', '') else float('nan')
            x = {'N_epi': (f('N epi'), e), 'N_thl': (f('N THL'), e), 'N_franz': (f('N Franz'), e),
                 'N_thermal': (f('N thermal'), e), 'N_drf': (f('N drf'), e), 'D86': f('D86 all (cm)'),
                 'D86_soil': f('D86 soil (cm)'), 'soil_fraction': f('soil fraction'), 'spectra': [],
                 'data_source': 'crns_cases.csv (published)'}
        self.orig[cid] = x
        return x

    def series_R0(self, soil, window, study='S1'):
        """Full series (theta, N, error) of the original S1 for the fit of the hyperbola."""
        pts = []
        for cid, t in self.orig_table.items():
            if t['study'] != study or t['soil'] != soil or t['theta'] in ('-', ''):
                continue
            x = self.original(cid)
            if x is None:
                continue
            pts.append((float(t['theta']), x[window][0], x[window][1]))
        return sorted(pts)

    def props(self, soil):
        s = self.soil_db[soil]
        comp = ST.composition_of(soil, self.soil_db, self.soil_data)
        return dict(rho_bd=s.get('rho_bd'), LW=comp.LW, SOCeq=comp.SOCeq, H_gg=comp.elements.get('H', 0.0),
                    soil=s)

    def retention(self, soil):
        """(PWP, FC, estimated?) of the soil; estimated from the clay content when not measured."""
        s = self.soil_db[soil]
        key = self.conf['agronomy'].get('field_capacity', 'fc10')
        if s.get('pwp') is None:
            r = self.soil_data.estimated_retention(s.get('clay', 300), s.get('group', 'oxisol'))
            return r['pwp'], r[key] if key in r else r['fc10'], True
        return s.get('pwp'), s.get(key) or s.get('fc33'), False

    def regional(self, study, spectrum=None, soil=None):
        out = []
        for cid, x in self.reg.items():
            c = x['case']
            if c.get('study') != study:
                continue
            if spectrum and c.get('spectrum') != spectrum:
                continue
            if soil and c.get('soil') != soil:
                continue
            out.append(x)
        return sorted(out, key=lambda x: (x['case'].get('soil'), x['case'].get('theta')))


def wH(Hgg, rb, th):
    return (Hgg * rb + 0.11190 * th) / (rb + th)


def ratio(a, b):
    """(v, relative error) of a/b with independent relative errors."""
    return a[0] / b[0], math.sqrt(a[1] ** 2 + b[1] ** 2)


# ----------------------------------------------------------------------------
# analyses
# ----------------------------------------------------------------------------
def cases_table(D):
    header = ['id', 'study', 'spectrum', 'energy_group', 'soil', 'theta', 'w_H'] + \
             sum([[k, k + ' error'] for k in ('N_epi', 'N_thl', 'N_franz', 'N_thermal', 'N_fast', 'N_high', 'N_drf')], []) + \
             ['D86 (cm)', 'D86 soil (cm)', 'soil fraction', 'R0 base']
    L = []
    for cid, x in sorted(D.reg.items()):
        c = x['case']
        pr = D.props(c['soil']) if c.get('soil') in D.soil_db else None
        L.append([cid, c.get('study'), c.get('spectrum'), c.get('energy_group') or '', c.get('soil'),
                  c.get('theta'), '%.5f' % wH(pr['H_gg'], pr['rho_bd'], c['theta']) if pr else ''] +
                 sum([['%.5e' % x[k][0], '%.5f' % x[k][1]] for k in
                      ('N_epi', 'N_thl', 'N_franz', 'N_thermal', 'N_fast', 'N_high', 'N_drf')], []) +
                 ['%.2f' % x['D86'], '%.2f' % x['D86_soil'], '%.4f' % x['soil_fraction'], c.get('R0_base', '')])
    C.save_csv(C.output_path('tables', 'regional_cases.csv'), header, L)


def effect_B(D):
    """Ratios between spectra per soil and theta, and change of the dynamic range."""
    ratios, shape = [], []
    res = {}
    for soil in C.SOILS:
        for spec in C.MINIMAL_SPECTRA:
            pts = D.regional('M', spec, soil)
            if not pts:
                continue
            for win, _ in WINDOWS:
                series = []
                for x in pts:
                    c = x['case']
                    r0 = D.original(c['R0_base'])
                    if r0 is None:
                        continue
                    rk = ratio(x[win], r0[win])
                    r1x = [y for y in D.regional('M', 'R1_NYC', soil) if abs(y['case']['theta'] - c['theta']) < 1e-9]
                    r1 = ratio(x[win], r1x[0][win]) if r1x else (float('nan'), float('nan'))
                    series.append((c['theta'], rk[0], rk[1], r1[0], r1[1], x[win][0], x[win][1], r0[win][0], r0[win][1]))
                    ratios.append([soil, spec, win, c['theta'], '%.6f' % rk[0], '%.6f' % (rk[0] * rk[1]),
                                   '%.6f' % r1[0], '%.6f' % (r1[0] * r1[1])])
                if len(series) < 2:
                    continue
                th = np.array([s[0] for s in series])
                r = np.array([s[1] for s in series])
                sr = np.array([s[1] * s[2] for s in series])
                # weighted linear fit r(theta) = r0 + r1 theta
                W = 1 / sr ** 2
                A = np.vstack([np.ones_like(th), th]).T
                cov = np.linalg.inv(A.T @ (A * W[:, None]))
                beta = cov @ (A.T @ (W * r))
                chi2 = float(np.sum(W * (r - A @ beta) ** 2))
                # model used in the curves: polynomial of degree min(2, n-1) (exact with 3 points), because
                # the ratio has a significant curvature in the H-poor soils (high linear chi2)
                degree = min(2, len(th) - 1)
                A2 = np.vstack([th ** g for g in range(degree + 1)]).T
                cov2 = np.linalg.inv(A2.T @ (A2 * W[:, None]))
                beta2 = cov2 @ (A2.T @ (W * r))
                chi2q = float(np.sum(W * (r - A2 @ beta2) ** 2))
                # dynamic range: N(theta min)/N(theta max) of spectrum k vs R0
                i0, i1 = int(np.argmin(th)), int(np.argmax(th))
                Dk = series[i0][5] / series[i1][5]
                D0 = series[i0][7] / series[i1][7]
                dD = Dk / D0 - 1
                sdD = (1 + dD) * math.sqrt(series[i0][6] ** 2 + series[i1][6] ** 2 + series[i0][8] ** 2 + series[i1][8] ** 2)
                res[(soil, spec, win)] = dict(theta=th.tolist(), r=r.tolist(), sr=sr.tolist(), beta=beta.tolist(),
                                              cov=cov.tolist(), chi2=chi2, dof=len(th) - 2, dD=dD, sdD=sdD,
                                              beta2=beta2.tolist(), cov2=cov2.tolist(), chi2_quad=chi2q,
                                              dof_quad=len(th) - degree - 1,
                                              theta_low=float(th[i0]), theta_high=float(th[i1]))
                shape.append([soil, spec, win, '%.2f' % th[i0], '%.2f' % th[i1], '%.5f' % D0, '%.5f' % Dk,
                              '%.3f' % (100 * dD), '%.3f' % (100 * sdD), '%.6f' % beta[0],
                              '%.6f' % beta[1], '%.6f' % math.sqrt(cov[1][1]), '%.2f' % chi2, len(th) - 2,
                              '%.2f' % chi2q, len(th) - degree - 1])
    C.save_csv(C.output_path('tables', 'effect_B_ratios.csv'),
               ['soil', 'spectrum', 'window', 'theta', 'N_k/N_R0', 'sigma', 'N_k/N_R1', 'sigma'], ratios)
    C.save_csv(C.output_path('tables', 'effect_B_shape.csv'),
               ['soil', 'spectrum', 'window', 'theta low', 'theta high', 'D R0 = N(low)/N(high)', 'D spectrum',
                'change of D (%)', 'sigma (%)', 'ratio N_k/N_R0 at theta=0', 'slope (per m3/m3)',
                'sigma slope', 'chi2 linear', 'dof', 'chi2 quadratic (model of the curves)', 'dof quadratic'],
               shape)
    return res


def ratio_k(e, t):
    """r_k(theta) from the interpolation polynomial (degree up to 2) fitted in effect_B."""
    b = e.get('beta2', e['beta'])
    return sum(bk * t ** g for g, bk in enumerate(b))


def regional_curve(D, soil, spec, win, efB, nboot=0, rng=None):
    """f_k(theta) = R0 hyperbola x ratio r_k(theta) (polynomial of degree up to 2 through the simulated
    points). With nboot>0 it also returns samples of the ratio (uncertainty)."""
    pts = D.series_R0(soil, win)
    p = fit_hyp([q[0] for q in pts], [q[1] for q in pts])
    f0 = lambda t: hyp(t, *p)
    if spec == 'R0':
        return f0, []
    e = efB.get((soil, spec, win))
    if not e:
        return None, []
    b = np.array(e.get('beta2', e['beta']))
    cv = np.array(e.get('cov2', e['cov']))
    pol = lambda t, b: sum(bk * t ** g for g, bk in enumerate(b))
    f = lambda t, b=b: f0(t) * pol(t, b)
    samples = []
    if nboot:
        rng = rng or np.random.default_rng(12345)
        L = np.linalg.cholesky(cv + 1e-18 * np.eye(len(b)))
        for _ in range(nboot):
            bb = b + L @ rng.standard_normal(len(b))
            samples.append(lambda t, bb=bb: f0(t) * pol(t, bb))
    return f, samples


def irrigation(D, efB, efA):
    """Signal FC -> threshold, sensitivity and counting time per soil and spectrum (definitions of the
    manuscript, ../../code/analysis/numbers_agronomy.py), with Effect A applied to R_ref."""
    ag = D.conf['agronomy']
    F_DEP, K = float(ag['depletion_fraction']), float(ag['k_sigma'])
    RATES = [float(x) for x in ag['R_ref_cph']]
    factor_A = {'R0': (1.0, 1.0, 1.0), 'R1_NYC': (1.0, 1.0, 1.0)}
    for spec, s in (('R2_BA', 'BA'), ('R3_GO', 'GO')):
        if efA and s in efA:
            factor_A[spec] = (efA[s]['parma'], efA[s]['min'], efA[s]['max'])
    L, out = [], {}
    rng = np.random.default_rng(2026)
    for win, _ in WINDOWS[:2]:
        # R_ref is defined over quartz at theta = 0.20; as in numbers_agronomy.py of the manuscript, the S1
        # case simulated at that point is used (not the value of the hyperbola), scaled by the ratio r_k(0.20)
        # of each spectrum
        f0q, _ = regional_curve(D, 'REF_SILICA', 'R0', win, efB)
        n20 = [q[1] for q in D.series_R0('REF_SILICA', win) if abs(q[0] - 0.20) < 1e-9]
        corr = n20[0] / f0q(0.20) if (n20 and f0q is not None) else 1.0
        refs = {}
        for spec in ['R0'] + C.MINIMAL_SPECTRA:
            fq, amq = regional_curve(D, 'REF_SILICA', spec, win, efB, nboot=400, rng=rng)
            if fq is not None:
                refs[spec] = (lambda t, fq=fq: fq(t) * corr, [lambda t, a=a: a(t) * corr for a in amq])
        for soil in C.SOILS:
            if soil == 'REF_SILICA':
                continue
            pwp, fc, est = D.retention(soil)
            tl = fc - F_DEP * (fc - pwp)
            for spec in ['R0'] + C.MINIMAL_SPECTRA:
                f, am = regional_curve(D, soil, spec, win, efB, nboot=400, rng=rng)
                if f is None or spec not in refs:
                    continue
                fq, amq = refs[spec]

                def metr(f, fq):
                    dN = f(tl) / f(fc) - 1
                    sens = -(f(tl + 1e-3) - f(tl - 1e-3)) / 2e-3 / f(tl)
                    n = (K / dN) ** 2
                    rel = f(tl) / fq(0.20)
                    return dN, sens, n, rel
                dN, sens, n, rel = metr(f, fq)
                boot = np.array([metr(a, b) for a, b in zip(am, amq)]) if am and amq else None
                fa, fmin, fmax = factor_A.get(spec, (1.0, 1.0, 1.0))
                lin = dict(soil=soil, spectrum=spec, window=win, pwp=pwp, fc=fc, theta_lim=tl,
                           retention_estimated=est, dN_pct=100 * dN, S_pct_per_001=100 * sens * 0.01, counts=n,
                           rel_rate=rel, F_A=fa, F_A_min=fmin, F_A_max=fmax)
                if boot is not None and len(boot):
                    lin['dN_pct_p16'], lin['dN_pct_p84'] = (100 * np.percentile(boot[:, 0], [16, 84])).tolist()
                    lin['S_p16'], lin['S_p84'] = (100 * 0.01 * np.percentile(boot[:, 1], [16, 84])).tolist()
                for R in RATES:
                    lin['hours_%d' % int(R)] = n / (R * rel * fa)
                    lin['hours_%d_Amin' % int(R)] = n / (R * rel * fmax)
                    lin['hours_%d_Amax' % int(R)] = n / (R * rel * fmin)
                    lin['hours_%d_noA' % int(R)] = n / (R * rel)
                out[(soil, spec, win)] = lin
                L.append([soil, spec, win, '%.3f' % pwp, '%.3f' % fc, '%.3f' % tl, 'yes' if est else 'no',
                          '%.3f' % lin['dN_pct'], '%.3f' % lin.get('dN_pct_p16', float('nan')),
                          '%.3f' % lin.get('dN_pct_p84', float('nan')), '%.3f' % lin['S_pct_per_001'],
                          '%.4g' % n, '%.4f' % rel, '%.3f' % fa, '%.3f-%.3f' % (fmin, fmax)] +
                         ['%.3f' % lin['hours_%d' % int(R)] for R in RATES] +
                         ['%.3f-%.3f' % (lin['hours_1000_Amin'], lin['hours_1000_Amax']),
                          '%.3f' % lin['hours_1000_noA']])
    C.save_csv(C.output_path('tables', 'irrigation.csv'),
               ['soil', 'spectrum', 'window', 'PWP', 'FC', 'theta threshold', 'retention estimated',
                'dN/N FC->threshold (%)', 'p16', 'p84', 'S (% per 0.01)', 'counts (2 sigma)',
                'rate rel. to quartz 0.20', 'F_A (PARMA)', 'F_A (range)'] +
               ['hours R_ref=%d cph' % int(R) for R in RATES] +
               ['hours 1000 cph (range of F_A)', 'hours 1000 cph without F_A'], L)
    return out


def reproduction_S4(irr, sit=None):
    """Checks that R0 reproduces the published Table S4 (same definitions and fit as numbers_agronomy.py).
    Returns the largest relative difference and writes tables/reproduction_TableS4.csv."""
    path = os.path.join(C.FOLDERS['data'], 'original_TableS4_irrigation.csv')
    if not os.path.exists(path):
        return None
    with open(path, encoding='utf-8-sig') as f:
        lines = [l for l in f if l.strip() and not l.startswith('#')]
    L, diffs = [], []
    for r in csv.DictReader(lines, delimiter=';'):
        for win, cdn, ct in (('N_drf', 'dN/N drf (%)', 't drf 1000 cph (h)'),
                             ('N_epi', 'dN/N epi (%)', 't epi 1000 cph (h)')):
            x = irr.get((r['soil'], 'R0', win))
            if not x and sit:
                x = next((v for k, v in sit.items() if k[1] == 'S7' and k[3] == r['soil'] and k[4] == win), None)
            if not x:
                continue
            pub_dn, pub_t = float(r[cdn]), float(r[ct])
            # Table S4 has 3 digits: the difference is judged against the published rounding
            d_dn = abs(round(x['dN_pct'], 2) - pub_dn)
            d_t = abs(round(x['hours_1000_noA'], 1) - pub_t)
            diffs.append(max(d_dn / pub_dn, d_t / pub_t))
            L.append([r['soil'], win, '%.3f' % x['dN_pct'], '%.2f' % pub_dn, '%.2f' % x['hours_1000_noA'], '%.1f' % pub_t,
                      'yes' if (d_dn <= 0.011 and d_t <= 0.11) else 'NO'])
    C.save_csv(C.output_path('tables', 'reproduction_TableS4.csv'),
               ['soil', 'window', 'dN/N R0 (%)', 'dN/N Table S4 (%)', 'hours 1000 cph R0', 'hours Table S4',
                'equal within rounding'], L)
    return {'n': len(L), 'equal': sum(1 for l in L if l[-1] == 'yes'), 'max_rel_diff': max(diffs) if diffs else None}


# ----------------------------------------------------------------------------
# COSMIC-SWAMP sites (method of S7 of the manuscript, numbers_agronomy.py)
# ----------------------------------------------------------------------------
SITE_ANALYSIS = [
    # (site, label, study, spectrum, soil, atmosphere (P hPa, h g/m3) or None = that of the case, Effect A,
    #  alternative retention (key of public_soils.alternative_retentions) or None = that of the database)
    ('BA', 'S7 as published (R0, assumed profile)', 'S7', 'R0', 'SITIO_BA_PIVO', None, None, None),
    ('BA', 'ES: S7 profile + site spectrum', 'ES', 'R2_BA', 'SITIO_BA_PIVO', None, 'BA', None),
    ('GO', 'S7 as published (R0, assumed profile)', 'S7', 'R0', 'SITIO_GO_ARROZ', None, None, None),
    ('GO', 'ES: S7 profile + site spectrum', 'ES', 'R3_GO', 'SITIO_GO_ARROZ', None, 'GO', None),
    ('GO', 'ESP: soil from public data + R0 source', 'ESP', 'R0', 'SITIO_GO_PUB', None, None, None),
    ('GO', 'ESP: soil from public data + site spectrum', 'ESP', 'R3_GO', 'SITIO_GO_PUB', None, 'GO', None),
    ('GO', 'ESP: soil from public data + site spectrum; retention of Cunha et al. (2010)', 'ESP', 'R3_GO',
     'SITIO_GO_PUB', None, 'GO', 'cunha2010'),
]


def atm_factor(D, win, P, h):
    """Rescaling of the counts of a case at the pressure/humidity of the site to the reference atmosphere
    (1013.25 hPa, 15 g/m3), with the original S6 cases - identical to numbers_agronomy.py of the manuscript."""
    r = lambda a, b: D.original(a)[win][0] / D.original(b)[win][0]
    rP = 0.5 * (r('S6_LAT_MEDIO_BR_p925_t010', 'S1_LAT_MEDIO_BR_t010') + r('S6_LAT_MEDIO_BR_p925_t030', 'S1_LAT_MEDIO_BR_t030'))
    r20 = r('S6_LAT_MEDIO_BR_h20_t030', 'S1_LAT_MEDIO_BR_t030')
    r10 = r('S6_LAT_MEDIO_BR_h10_t030', 'S1_LAT_MEDIO_BR_t030')
    fP = 1 + (rP - 1) * (1013.25 - P) / (1013.25 - 925.0)
    fh = 1 + (r20 - 1) * (h - 15.0) / 5.0 if h >= 15 else 1 + (r10 - 1) * (15.0 - h) / 5.0
    return fP * fh


def _site_series(D, study, spectrum, soil, win):
    """[(theta, N, rel. error, D86, P, h)] of the configuration."""
    if study == 'S7':
        out = []
        for cid, t in D.orig_table.items():
            if t['study'] != 'S7' or t['soil'] != soil or t['theta'] in ('-', ''):
                continue
            x = D.original(cid)
            c = D.orig_cases.get(cid, {})
            out.append((float(t['theta']), x[win][0], x[win][1], x.get('D86_soil'), c.get('pressure_hpa'),
                        c.get('air_humidity_g_m3')))
        return sorted(out)
    return [(p['case']['theta'], p[win][0], p[win][1], p.get('D86_soil'), p['case'].get('pressure_hpa'),
             p['case'].get('air_humidity_g_m3')) for p in D.regional(study, spectrum, soil)]


def sites(D, efB, efA):
    """Irrigation metrics at the sites (original S7, ES and ESP) with the definitions of the manuscript."""
    ag = D.conf['agronomy']
    F_DEP, K = float(ag['depletion_fraction']), float(ag['k_sigma'])
    RATES = [float(x) for x in ag['R_ref_cph']]
    rng = np.random.default_rng(2027)
    L, out = [], {}
    for win in ('N_drf', 'N_epi'):
        n20 = [q[1] for q in D.series_R0('REF_SILICA', win) if abs(q[0] - 0.20) < 1e-9]
        if not n20:
            continue
        for site, label, study, spec, soil, atm, siteA, ret in SITE_ANALYSIS:
            if soil not in D.soil_db:
                continue
            alt = PS.alternative_retentions().get(soil, {}).get(ret) if ret else None
            if ret and not alt:
                continue
            soil_key = soil if not ret else '%s|%s' % (soil, ret)
            series = _site_series(D, study, spec, soil, win)
            if len(series) < 4:
                continue
            th = np.array([q[0] for q in series])
            N = np.array([q[1] for q in series])
            sN = np.array([q[2] for q in series]) * N
            P = float(np.median([q[4] for q in series if q[4]]))
            h = float(np.median([q[5] for q in series if q[5]]))
            # quartz at 0.20 with the same spectrum: published S1 point x ratio r_k(0.20) of the M campaign
            if spec == 'R0':
                ref = n20[0]
            else:
                e = efB.get(('REF_SILICA', spec, win))
                if not e:
                    continue
                ref = n20[0] * ratio_k(e, 0.20)
            pwp, fc, est = D.retention(soil)
            if alt:
                pwp, fc, est = alt['pwp'], alt.get(D.conf['agronomy'].get('field_capacity', 'fc10')) or alt['fc33'], False
            tl = fc - F_DEP * (fc - pwp)
            fa_atm = atm_factor(D, win, P, h)
            fA, fmin, fmax = (1.0, 1.0, 1.0)
            if siteA and efA and siteA in efA:
                fA, fmin, fmax = efA[siteA]['parma'], efA[siteA]['min'], efA[siteA]['max']

            def metr(Nv):
                p = fit_hyp(th, Nv)
                f = lambda t: hyp(t, *p)
                dN = f(tl) / f(fc) - 1
                sens = -(f(tl + 1e-3) - f(tl - 1e-3)) / 2e-3 / f(tl)
                return dN, sens, (K / dN) ** 2, f(tl) / ref / fa_atm
            dN, sens, n, rel = metr(N)
            boot = []
            for _ in range(300):
                try:
                    boot.append(metr(N + rng.standard_normal(len(N)) * sN)[0])
                except Exception:
                    pass
            p16, p84 = (np.percentile(boot, [16, 84]) * 100).tolist() if len(boot) > 20 else (float('nan'),) * 2
            d86 = [q[3] for q in series if q[3] == q[3] and q[3] is not None]
            d86_lim = float(np.interp(tl, th, [q[3] for q in series])) if len(d86) == len(series) else float('nan')
            lin = dict(site=site, configuration=label, study=study, spectrum=spec, soil=soil, window=win, P_hPa=P,
                       retention=(alt['source'] if alt else 'soil database'),
                       humidity=h, pwp=pwp, fc=fc, theta_lim=tl, retention_estimated=est, n_points=len(series),
                       dN_pct=100 * dN, dN_p16=p16, dN_p84=p84, S_pct_per_001=100 * sens * 0.01, counts=n,
                       atm_factor=fa_atm, rel_rate=rel, F_A=fA, F_A_min=fmin, F_A_max=fmax,
                       D86_lim=d86_lim)
            for R in RATES:
                lin['hours_%d' % int(R)] = n / (R * rel * fA)
            lin['hours_1000_Amin'] = n / (1000.0 * rel * fmax)
            lin['hours_1000_Amax'] = n / (1000.0 * rel * fmin)
            lin['hours_1000_noA'] = n / (1000.0 * rel)
            out[(site, study, spec, soil_key, win)] = lin
            L.append([site, label, spec, soil, lin['retention'], win, '%.1f' % P, '%.0f' % h, len(series), '%.3f' % pwp, '%.3f' % fc,
                      '%.3f' % tl, '%.2f' % lin['dN_pct'], '%.2f' % p16, '%.2f' % p84, '%.3f' % lin['S_pct_per_001'],
                      '%.4g' % n, '%.4f' % fa_atm, '%.4f' % rel, '%.3f' % fA, '%.3f-%.3f' % (fmin, fmax)] +
                     ['%.2f' % lin['hours_%d' % int(R)] for R in RATES] +
                     ['%.2f-%.2f' % (lin['hours_1000_Amin'], lin['hours_1000_Amax']), '%.2f' % lin['hours_1000_noA'],
                      '%.1f' % d86_lim])
    if L:
        C.save_csv(C.output_path('tables', 'sites_irrigation.csv'),
                   ['site', 'configuration', 'spectrum', 'soil', 'retention', 'window', 'pressure (hPa)',
                    'humidity (g/m3)', 'points', 'PWP', 'FC', 'theta threshold', 'dN/N FC->threshold (%)', 'p16',
                    'p84', 'S (% per 0.01)', 'counts (2 sigma)', 'atm. factor (S6)', 'rate rel. to quartz 0.20',
                    'F_A (PARMA)', 'F_A (range)'] + ['hours R_ref=%d cph' % int(R) for R in RATES] +
                   ['hours 1000 cph (range of F_A)', 'hours 1000 cph without F_A', 'D86 at threshold (cm)'], L)
    return out


def universal_wH(D):
    """For each spectrum: N/N* with a and q of the manuscript (only N* free) and with a, q free."""
    L, out = [], {}
    for spec in ['R0'] + C.MINIMAL_SPECTRA:
        for win in ('N_drf', 'N_epi'):
            x, y = [], []
            for soil in C.SOILS:
                pr = D.props(soil)
                if spec == 'R0':
                    ths = [p['case']['theta'] for p in D.regional('M', 'R1_NYC', soil)] or \
                          [t for t in C.SPECIAL_THETAS.get(soil, C.DEFAULT_THETAS)]
                    for th in ths:
                        r0 = D.original('S1_%s_%s' % (soil, C.tag_theta(th)))
                        if r0:
                            x.append(wH(pr['H_gg'], pr['rho_bd'], th))
                            y.append(r0[win][0])
                else:
                    for p in D.regional('M', spec, soil):
                        x.append(wH(pr['H_gg'], pr['rho_bd'], p['case']['theta']))
                        y.append(p[win][0])
            x, y = np.array(x), np.array(y)
            sel = x > 0.004
            if sel.sum() < 4:
                continue
            x, y = x[sel], y[sel]
            g = (UNIV_A + UNIV_Q * x) / (UNIV_A + x)
            Ns = np.sum(y * g / y ** 2) / np.sum(g * g / y ** 2)
            res_fixed = (y / (Ns * g) - 1) * 100
            try:
                scale = y.max()
                p, _ = curve_fit(hyp, x, y / scale, p0=[1.0, 0.008, 0.3], maxfev=50000)
                res_free = (y / (hyp(x, *p) * scale) - 1) * 100
                a, q = p[1], p[2]
            except Exception:
                a = q = float('nan')
                res_free = np.full_like(y, np.nan)
            out[(spec, win)] = dict(wH=x.tolist(), N=y.tolist(), Nstar=Ns, res_fixed=res_fixed.tolist(),
                                    a=a, q=q, res_free=res_free.tolist())
            L.append([spec, win, int(sel.sum()), '%.4e' % Ns, '%.3f' % float(np.sqrt(np.mean(res_fixed ** 2))),
                      '%.3f' % float(np.max(np.abs(res_fixed))), '%.5f' % a, '%.4f' % q,
                      '%.3f' % float(np.sqrt(np.nanmean(res_free ** 2)))])
    C.save_csv(C.output_path('tables', 'universal_wH.csv'),
               ['spectrum', 'window', 'n', 'N* (a, q of the manuscript)', 'rms residual (%)', 'max |residual| (%)',
                'a free', 'q free', 'rms residual a,q free (%)'], L)
    return out


def desilets_uts(D):
    L = []
    for soil in C.SOILS:
        pr = D.props(soil)
        for spec in ['R0'] + C.MINIMAL_SPECTRA:
            for win in ('N_drf', 'N_thl', 'N_epi'):
                if spec == 'R0':
                    ths = [p['case']['theta'] for p in D.regional('M', 'R1_NYC', soil)] or \
                          C.SPECIAL_THETAS.get(soil, C.DEFAULT_THETAS)
                    N = [(D.original('S1_%s_%s' % (soil, C.tag_theta(t))) or {}).get(win, (np.nan,))[0] for t in ths]
                else:
                    pts = D.regional('M', spec, soil)
                    ths = [p['case']['theta'] for p in pts]
                    N = [p[win][0] for p in pts]
                if len(ths) < 2 or any(not (n == n) for n in N):
                    continue
                rb, lw, soc = pr['rho_bd'], pr['LW'], pr['SOCeq']
                rd, _ = rmse_theta(ths, N, lambda t: desilets_g(t, rb, lw, soc))
                rd0, _ = rmse_theta(ths, N, lambda t: desilets_g(t, rb, 0.0, soc))
                param_set = 'MCNP THL' if win == 'N_thl' else 'MCNP drf'
                ru, _ = rmse_theta(ths, N, lambda t: uts_g(t, rb, lw, soc, param_set))
                L.append([soil, spec, win, len(ths), '%.4f' % rd, '%.4f' % rd0, param_set, '%.4f' % ru])
    C.save_csv(C.output_path('tables', 'desilets_uts.csv'),
               ['soil', 'spectrum', 'window', 'points', 'RMSE Desilets/TECDOC with LW', 'RMSE Desilets without LW',
                'UTS set', 'RMSE UTS'], L)


def d86(D):
    L = []
    for soil in C.SOILS:
        for spec in C.MINIMAL_SPECTRA:
            for p in D.regional('M', spec, soil):
                r0 = D.original(p['case']['R0_base']) or {}
                d0 = r0.get('D86_soil', np.nan)
                L.append([soil, spec, p['case']['theta'], '%.2f' % p['D86_soil'], '%.2f' % d0,
                          '%.2f' % (p['D86_soil'] - d0), '%.2f' % (100 * (p['D86_soil'] / d0 - 1)),
                          '%.2f' % p['D86'], '%.2f' % r0.get('D86', np.nan),
                          '%.4f' % p['soil_fraction'], '%.4f' % r0.get('soil_fraction', np.nan)])
    # D86 = depth of 86 % of the detected neutrons that touched the soil (definition of the manuscript);
    # 'all' includes those that did not touch the soil (counted at the surface)
    C.save_csv(C.output_path('tables', 'D86.csv'),
               ['soil', 'spectrum', 'theta', 'D86 (cm)', 'D86 R0 (cm)', 'difference (cm)', 'difference (%)',
                'D86 all (cm)', 'D86 all R0 (cm)', 'fraction that touched the soil', 'fraction R0'], L)


def group_weights(spectrum_id, column='J_down', emin_total=0.1):
    """Weight of each energy group (integral of J_down in the group / integral above emin_total)."""
    if spectrum_id == 'R0':
        f = lambda e: phi_jedec(e)
    else:
        spec = SRC.read_spectrum(spectrum_id)
        f = SRC._interp_loglog(spec['E_MeV'], spec[column])
    w = {}
    for g, a, b in C.ENERGY_GROUPS:
        n = max(1, int(round(math.log10(b / a) * 20)))
        bounds = [a * (b / a) ** (i / float(n)) for i in range(n + 1)]
        w[g] = sum(SRC._integral_log(f, bounds[i], bounds[i + 1], 20) for i in range(n))
    tot = sum(v for g, v in w.items() if dict((x[0], x[1]) for x in C.ENERGY_GROUPS)[g] >= emin_total - 1e-12)
    return {g: v / tot for g, v in w.items()}


def groups(D):
    """Responses per group (EG) folded with the spectra (weighted sum).
    T_g = tally per source particle of group g (shape of R1 inside the group).
    N_k = sum_g w_kg T_g, with w_kg the fraction of J_down(>0.1 MeV) of spectrum k in group g."""
    if not D.regional('EG'):
        return None
    spectra = ['R0', 'R1_NYC', 'R2_BA', 'R3_GO', 'X_BA_RcBA_sealevel', 'X_NYC_RcNYC_altBA', 'X_NYC_W2023',
               'X_BA_Wmin', 'X_BA_Wmax']
    W = {}
    for k in spectra:
        try:
            W[k] = group_weights(k, 'phi' if k == 'R0' else 'J_down')
        except Exception:
            pass
    L, out = [], {}
    for soil in C.SOILS:
        ths = sorted(set(p['case']['theta'] for p in D.regional('EG', soil=soil)))
        for th in ths:
            T = {}
            for p in D.regional('EG', soil=soil):
                if abs(p['case']['theta'] - th) < 1e-9:
                    T[p['case']['energy_group']] = p
            for win, _ in WINDOWS:
                for k, w in W.items():
                    gs = [g for g, a, b in C.ENERGY_GROUPS if a >= 0.1 - 1e-12]
                    if not all(g in T for g in gs):
                        continue
                    v = sum(w[g] * T[g][win][0] for g in gs)
                    s = math.sqrt(sum((w[g] * T[g][win][0] * T[g][win][1]) ** 2 for g in gs))
                    contrib = {g: w[g] * T[g][win][0] / v for g in gs}
                    vfull = None
                    if all(g in T for g, _, _ in C.ENERGY_GROUPS) and k != 'R0':
                        vfull = sum(w[g] * T[g][win][0] for g, _, _ in C.ENERGY_GROUPS)
                    out[(soil, th, win, k)] = dict(N=v, s=s, contrib=contrib, N_full_range=vfull)
                    L.append([soil, th, win, k, '%.5e' % v, '%.5f' % (s / v)] +
                             ['%.4f' % contrib[g] for g in gs] +
                             ['%.5e' % vfull if vfull else ''])
    gs = [g for g, a, b in C.ENERGY_GROUPS if a >= 0.1 - 1e-12]
    C.save_csv(C.output_path('tables', 'energy_groups.csv'),
               ['soil', 'theta', 'window', 'spectrum', 'N folded (>=0.1 MeV)', 'rel. error'] +
               ['contribution %s' % g for g in gs] + ['N including G1-G2 (full range)'], L)
    # folded against direct (R1-R3) and folded against original (R0)
    Lc = []
    for (soil, th, win, k), v in out.items():
        if k == 'R0':
            r0 = D.original('S1_%s_%s' % (soil, C.tag_theta(th)))
            if r0:
                z = (v['N'] - r0[win][0]) / math.hypot(v['s'], r0[win][0] * r0[win][1])
                Lc.append([soil, th, win, k, '%.5e' % v['N'], '%.5e' % r0[win][0], '%.3f' % (100 * (v['N'] / r0[win][0] - 1)), '%.2f' % z])
        elif k in C.MINIMAL_SPECTRA:
            d = [p for p in D.regional('M', k, soil) if abs(p['case']['theta'] - th) < 1e-9]
            if d:
                z = (v['N'] - d[0][win][0]) / math.hypot(v['s'], d[0][win][0] * d[0][win][1])
                Lc.append([soil, th, win, k, '%.5e' % v['N'], '%.5e' % d[0][win][0], '%.3f' % (100 * (v['N'] / d[0][win][0] - 1)), '%.2f' % z])
    C.save_csv(C.output_path('tables', 'groups_folded_vs_direct.csv'),
               ['soil', 'theta', 'window', 'spectrum', 'N folded', 'N direct (M or original R0)', 'difference (%)', 'z'], Lc)
    return out


def extras(D):
    """Extended campaign: height of the source plane, sites and flux/current convention."""
    L = []
    for study in ('EH', 'ES', 'EP'):
        for p in D.regional(study):
            c = p['case']
            r0 = D.original(c['R0_base'])
            if not r0:
                continue
            m = [q for q in D.regional('M', 'R2_BA' if study == 'EH' else c['spectrum'], c['soil'])
                 if abs(q['case']['theta'] - c['theta']) < 1e-9] if study != 'ES' else []
            for win, _ in WINDOWS:
                rr0 = ratio(p[win], r0[win])
                rm = ratio(p[win], m[0][win]) if m else (np.nan, np.nan)
                L.append([study, c['id'], c.get('spectrum'), c.get('soil'), c.get('theta'), c.get('source_height_m'),
                          c.get('pressure_hpa', ''), win, '%.5e' % p[win][0], '%.5f' % p[win][1],
                          '%.5f' % rr0[0], '%.5f' % (rr0[0] * rr0[1]), '%.5f' % rm[0],
                          '%.5f' % (rm[0] * rm[1] if rm[0] == rm[0] else np.nan), '%.2f' % p['D86_soil']])
    if L:
        C.save_csv(C.output_path('tables', 'extended_campaign.csv'),
                   ['study', 'id', 'spectrum', 'soil', 'theta', 'plane height (m)', 'pressure (hPa)', 'window', 'N',
                    'error', 'N/N_R0 (original case)', 'sigma', 'N/N_M (same spectrum, 500 m, sea level)',
                    'sigma', 'D86 (cm)'], L)


def analyse(conf, efA=None, warn=None):
    """Builds every table in the output folder (common.set_output) from the campaign being read
    (common.CAMPAIGN). efA: result of effect_a.compute(). warn: function called with each warning message.
    Returns a dict with the loaded data and the results of each analysis (None when there is no finished run)."""
    warn = warn or (lambda msg: None)
    D = Data(conf).load()
    if not D.reg:
        warn('No finished regional case yet: nothing to analyse.')
        return None
    if any(x.get('simulated') for x in D.reg.values()):
        warn('ATTENTION: the campaign state flags results that did not come from MCNP (test of the tool chain): '
             'the numbers are FICTITIOUS.')
    cases_table(D)
    efB = effect_B(D)
    out = {'D': D, 'efB': efB}
    try:
        out['irr'] = irrigation(D, efB, efA)
    except Exception as e:
        warn('irrigation: %s' % e)
    try:
        out['sites'] = sites(D, efB, efA)
    except Exception as e:
        warn('sites: %s' % e)
    try:
        out['S4'] = reproduction_S4(out.get('irr') or {}, out.get('sites'))
    except Exception as e:
        warn('Table S4: %s' % e)
    for name, f in (('univ', universal_wH), ('desil', desilets_uts), ('d86', d86), ('groups', groups),
                    ('extras', extras)):
        try:
            out[name] = f(D)
        except Exception as e:
            warn('%s: %s' % (name, e))
    return out

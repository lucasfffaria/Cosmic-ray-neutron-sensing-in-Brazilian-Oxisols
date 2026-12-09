"""Shared setup of the analysis scripts: paths, campaign cases, soil database, fitting and calibration functions.

Order of the scripts (each one reads what the previous ones wrote; none of them needs MCNP):
  campaign_tables.py          mcnp_simulations/analysis/*.csv from the stored mctal and meta.json files (optional)
  numbers_validation.py       data/tables/numbers_main.json: validation, sensing depth, universal function in w_H
  numbers_agronomy.py         + irrigation feasibility, structural water, conversion test, confounders
  numbers_conversion_grav.py  + conversion test in gravimetric water
  numbers_additional.py       + further numbers quoted in the text
  numbers_bias.py             data/tables/numbers_bias.json and Table2_bias.csv
  numbers_field_test.py       data/tables/numbers_field_test.json
  table1_soils.py             data/tables/Table1_soils.csv
  si_tables_part1.py          Tables S1-S7, Data S1 and Text S1 of A1_SI.md
  si_tables_part2.py          Tables S16-S17 and Text S3 of A1_SI.md
  figure_data.py              data/figdata/fig1.json ... fig7.json and fig10.json
"""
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


# ---- common functions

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

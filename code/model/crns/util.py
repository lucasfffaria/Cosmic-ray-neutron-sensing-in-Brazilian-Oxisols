# -*- coding: utf-8 -*-
"""
Utility functions (Python standard library only).

  * load the settings (settings.py) as a dictionary;
  * JSON, text and CSV files;
  * interpolation, linear least squares and non-linear fitting
    (Levenberg-Marquardt) used in the analysis.
"""
import importlib.util
import json
import math
import os
import time


# ---------------------------------------------------------------------------
# settings
# ---------------------------------------------------------------------------
def load_settings(path):
    """Upper-case names of a Python settings file as a dictionary."""
    spec = importlib.util.spec_from_file_location('user_settings', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cfg = {k: getattr(mod, k) for k in dir(mod) if k.isupper()}
    cfg['_FILE'] = os.path.abspath(path)
    return cfg


# ---------------------------------------------------------------------------
# files
# ---------------------------------------------------------------------------
class _Encoder(json.JSONEncoder):
    def default(self, o):
        if isinstance(o, (set, tuple)):
            return list(o)
        try:
            return float(o)
        except Exception:
            return str(o)


def save_json(path, obj):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=1, ensure_ascii=False, cls=_Encoder)
    # on Windows the file may be locked for a moment (antivirus, open
    # editor): try again before giving up
    for attempt in range(20):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.25 * (attempt + 1))
    os.replace(tmp, path)


def read_json(path, default=None):
    try:
        with open(path, 'r', encoding='utf-8') as f:
            return json.load(f)
    except (IOError, OSError, ValueError):
        return default


def save_text(path, text):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)


def save_csv(path, header, rows):
    import csv
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f, delimiter=';')
        w.writerow(header)
        for l in rows:
            w.writerow([_fmt_csv(v) for v in l])


def _fmt_csv(v):
    if isinstance(v, float):
        if math.isnan(v):
            return ''
        return ('%.6g' % v).replace('.', ',')
    return v


# ---------------------------------------------------------------------------
# numerics
# ---------------------------------------------------------------------------
def interp(x, xs, ys, log_x=False, log_y=False, extrapolate=True):
    """Linear interpolation (optionally log-log) in a sorted table."""
    if not xs:
        return float('nan')
    pairs = sorted(zip(xs, ys))
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    if len(xs) == 1:
        return ys[0]
    fx = (lambda v: math.log(v)) if log_x else (lambda v: v)
    fy = (lambda v: math.log(v)) if log_y else (lambda v: v)
    gy = (lambda v: math.exp(v)) if log_y else (lambda v: v)
    if x <= xs[0]:
        i = 0
        if not extrapolate:
            return ys[0]
    elif x >= xs[-1]:
        i = len(xs) - 2
        if not extrapolate:
            return ys[-1]
    else:
        i = 0
        while xs[i + 1] < x:
            i += 1
    x0, x1 = fx(xs[i]), fx(xs[i + 1])
    y0, y1 = fy(ys[i]), fy(ys[i + 1])
    if x1 == x0:
        return gy(y0)
    return gy(y0 + (fx(x) - x0) * (y1 - y0) / (x1 - x0))


def bisection_root(f, a, b, tol=1e-10, itmax=200):
    fa, fb = f(a), f(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb > 0:
        return None
    for _ in range(itmax):
        m = 0.5 * (a + b)
        fm = f(m)
        if fm == 0 or (b - a) < tol:
            return m
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def solve_linear(A, b):
    """Gaussian elimination with partial pivoting (small matrices)."""
    n = len(A)
    M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        if abs(M[p][k]) < 1e-300:
            raise ValueError('singular system')
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def inverse(A):
    n = len(A)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(solve_linear(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def least_squares(X, y, weights=None):
    """Linear regression y = X b. Returns (b, standard_errors, r2)."""
    n, p = len(X), len(X[0])
    w = weights or [1.0] * n
    XtX = [[sum(w[k] * X[k][i] * X[k][j] for k in range(n)) for j in range(p)] for i in range(p)]
    Xty = [sum(w[k] * X[k][i] * y[k] for k in range(n)) for i in range(p)]
    b = solve_linear(XtX, Xty)
    yhat = [sum(X[k][j] * b[j] for j in range(p)) for k in range(n)]
    res = [y[k] - yhat[k] for k in range(n)]
    ss_res = sum(w[k] * res[k] ** 2 for k in range(n))
    ym = sum(w[k] * y[k] for k in range(n)) / sum(w)
    ss_tot = sum(w[k] * (y[k] - ym) ** 2 for k in range(n))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float('nan')
    try:
        s2 = ss_res / max(1, n - p)
        cov = inverse(XtX)
        ep = [math.sqrt(max(0.0, s2 * cov[i][i])) for i in range(p)]
    except ValueError:
        ep = [float('nan')] * p
    return b, ep, r2


def lm_fit(f, p0, xs, ys, sigmas=None, bounds=None, itmax=200, tol=1e-10):
    """Simple Levenberg-Marquardt. f(x, p) -> y.
    Returns dict(p, ep, chi2, chi2_red, ok)."""
    n, m = len(xs), len(p0)
    s = sigmas or [1.0] * n
    s = [si if si and si > 0 else 1.0 for si in s]
    p = list(map(float, p0))

    def project(q):
        if not bounds:
            return q
        out = []
        for i, v in enumerate(q):
            lo, hi = bounds[i]
            if lo is not None:
                v = max(lo, v)
            if hi is not None:
                v = min(hi, v)
            out.append(v)
        return out

    def residuals(q):
        try:
            return [(ys[k] - f(xs[k], q)) / s[k] for k in range(n)]
        except (OverflowError, ValueError, ZeroDivisionError):
            return None

    r = residuals(p)
    if r is None:
        return dict(p=p, ep=[float('nan')] * m, chi2=float('inf'), chi2_red=float('inf'), ok=False)
    chi2 = sum(v * v for v in r)
    lam = 1e-3
    for _ in range(itmax):
        J = []
        for k in range(n):
            line = []
            for j in range(m):
                h = 1e-6 * max(1e-6, abs(p[j]))
                q = list(p)
                q[j] += h
                try:
                    d = (f(xs[k], q) - f(xs[k], p)) / h
                except (OverflowError, ValueError, ZeroDivisionError):
                    d = 0.0
                line.append(d / s[k])
            J.append(line)
        JtJ = [[sum(J[k][i] * J[k][j] for k in range(n)) for j in range(m)] for i in range(m)]
        Jtr = [sum(J[k][i] * r[k] for k in range(n)) for i in range(m)]
        improved = False
        for _t in range(30):
            A = [[JtJ[i][j] * (1 + lam if i == j else 1) for j in range(m)] for i in range(m)]
            try:
                dp = solve_linear(A, Jtr)
            except ValueError:
                lam *= 10
                continue
            q = project([p[i] + dp[i] for i in range(m)])
            rq = residuals(q)
            if rq is None:
                lam *= 10
                continue
            c2 = sum(v * v for v in rq)
            if c2 < chi2:
                improved = True
                rel = (chi2 - c2) / max(chi2, 1e-300)
                p, r, chi2 = q, rq, c2
                lam = max(lam / 10, 1e-12)
                break
            lam *= 10
        if not improved or rel < tol:
            break
    try:
        cov = inverse(JtJ)
        factor = chi2 / max(1, n - m)
        ep = [math.sqrt(max(0.0, cov[i][i] * factor)) for i in range(m)]
    except (ValueError, ZeroDivisionError):
        ep = [float('nan')] * m
    return dict(p=p, ep=ep, chi2=chi2, chi2_red=chi2 / max(1, n - m), ok=True)


def weighted_mean(vals, errors):
    """Mean weighted by 1/sigma^2 (values with absolute error)."""
    w = [1.0 / e ** 2 for e in errors if e > 0]
    if not w:
        return float('nan'), float('nan')
    v = [vals[i] for i, e in enumerate(errors) if e > 0]
    sw = sum(w)
    return sum(wi * vi for wi, vi in zip(w, v)) / sw, 1.0 / math.sqrt(sw)

# -*- coding: utf-8 -*-
"""
Regional sources for MCNP (SI/SP cards), from the PARMA spectra of spectra/. Same interface as the SourceTable
of the model library (crns/source.py), so that the geometry generator of the article (crns/crns_model.py) is
used without change:

  .origin  .emin  .emax  .bounds  .probs  .total_flux  .fraction_above(E)  .cards(n)

Physical choices (see METHODS_NOTES.md):
  * the ENERGY distribution of the particles emitted by a plane source is that of the downward current
    J_down(E) through the plane (not the omnidirectional flux);
  * in the minimal campaign the angular distribution is p(mu) ~ mu (the same as R0) and the energy range is
    0.1 MeV - 10 GeV (the same as R0); R1-R3 therefore differ from R0 only in the energy spectrum;
  * the 'phi' variant (R0 convention: omnidirectional spectrum used as the source spectrum) exists only to
    separate model and convention.
"""
import math
import os

from . import common as C


def read_spectrum(spectrum_id, folder=None):
    """Reads spectra/<id>.csv -> dict of columns (lists)."""
    path = os.path.join(folder or C.FOLDERS['spectra'], spectrum_id + '.csv')
    lines = [l.strip() for l in open(path, encoding='utf-8') if l.strip() and not l.startswith('#')]
    header = lines[0].split(',')
    cols = {c: [] for c in header}
    for l in lines[1:]:
        for c, v in zip(header, l.split(',')):
            cols[c].append(float(v))
    cols['_file'] = path
    return cols


def read_angular(spectrum_id, folder=None):
    """Reads spectra/<id>_angular.csv -> (E[], mu[], F[iE][imu]) (per sr, normalised)."""
    path = os.path.join(folder or C.FOLDERS['spectra'], spectrum_id + '_angular.csv')
    lines = [l.strip() for l in open(path, encoding='utf-8') if l.strip() and not l.startswith('#')]
    mu = [float(x) for x in lines[0].split(',')[1:]]
    E, F = [], []
    for l in lines[1:]:
        v = [float(x) for x in l.split(',')]
        E.append(v[0])
        F.append(v[1:])
    return E, mu, F


def _interp_loglog(E, y):
    lE = [math.log(e) for e in E]

    def f(e):
        if e <= E[0]:
            return y[0]
        if e >= E[-1]:
            return y[-1]
        # binary search
        lo, hi = 0, len(E) - 1
        le = math.log(e)
        while hi - lo > 1:
            m = (lo + hi) // 2
            if lE[m] <= le:
                lo = m
            else:
                hi = m
        y0, y1 = y[lo], y[hi]
        t = (le - lE[lo]) / (lE[hi] - lE[lo])
        if y0 > 0 and y1 > 0:
            return math.exp(math.log(y0) + t * math.log(y1 / y0))
        return y0 + t * (y1 - y0)
    return f


def _integral_log(f, a, b, n=40):
    la, lb = math.log(a), math.log(b)
    h = (lb - la) / n
    s = 0.0
    for i in range(n):
        e = math.exp(la + (i + 0.5) * h)
        s += f(e) * e * h
    return s


class TabulatedSource(object):
    """Energy histogram (SI H / SP D) for a plane source."""

    def __init__(self, spectrum_id, column='J_down', emin=0.1, emax=1.0e4, bins_per_decade=20,
                 shape=None, origin=None, folder=None):
        spec = read_spectrum(shape or spectrum_id, folder)
        self.id = spectrum_id
        self.column = column
        self.f = _interp_loglog(spec['E_MeV'], spec[column])
        self.emin, self.emax = float(emin), float(emax)
        nd = math.log10(self.emax / self.emin)
        n = max(1, int(round(nd * bins_per_decade)))
        self.bounds = [self.emin * 10 ** (nd * i / n) for i in range(n + 1)]
        self.probs = [_integral_log(self.f, self.bounds[i], self.bounds[i + 1]) for i in range(n)]
        self.total_flux = sum(self.probs)
        self.origin = origin or ('PARMA %s (%s)' % (spectrum_id, column))
        self.filename = spec['_file']
        self.sha256 = C.sha256_file(spec['_file'])

    def fraction_above(self, E):
        s = 0.0
        for i, p in enumerate(self.probs):
            a, b = self.bounds[i], self.bounds[i + 1]
            if a >= E:
                s += p
            elif b > E:
                s += p * math.log(b / E) / math.log(b / a)
        return s / self.total_flux

    def cards(self, n_dist):
        si = ['H'] + ['%.6e' % e for e in self.bounds]
        sp = ['D', '0'] + ['%.6e' % (p / self.total_flux) for p in self.probs]
        return ('si%d' % n_dist, si), ('sp%d' % n_dist, sp)

    def summary(self):
        return {'id': self.id, 'column': self.column, 'emin_MeV': self.emin, 'emax_MeV': self.emax,
                'n_bins': len(self.probs), 'integral_n_cm2_s': self.total_flux,
                'filename': os.path.basename(self.filename), 'sha256': self.sha256, 'origin': self.origin}


# ----------------------------------------------------------------------------
# angular distribution (histogram in mu) from the F(mu, E) of PARMA
# ----------------------------------------------------------------------------
def angular_histogram(spectrum_id, emin, emax, n_bins=20, folder=None):
    """Probabilities of mu (cosine to the vertical, downward) of the particles that CROSS the plane:
    p(mu) ~ int_emin^emax phi(E) F(mu,E) mu dE. Returns (mu_bounds[0..1], probs)."""
    Ea, mu, F = read_angular(spectrum_id, folder)
    spec = read_spectrum(spectrum_id, folder)
    phi = _interp_loglog(spec['E_MeV'], spec['phi'])
    # energy weights (trapezoid in ln E, only the points inside the range, plus its two ends)
    points = [e for e in Ea if emin < e < emax]
    grid = [emin] + points + [emax]

    def F_at(e, j):
        # F interpolated in ln E (linear) for the mu index j
        if e <= Ea[0]:
            return F[0][j]
        if e >= Ea[-1]:
            return F[-1][j]
        for i in range(len(Ea) - 1):
            if Ea[i] <= e <= Ea[i + 1]:
                t = math.log(e / Ea[i]) / math.log(Ea[i + 1] / Ea[i])
                return F[i][j] + t * (F[i + 1][j] - F[i][j])
        return F[-1][j]
    j0 = [j for j, m in enumerate(mu) if m >= -1e-12]
    mus = [mu[j] for j in j0]
    # g(mu) = int phi(E) F(mu,E) dE  (for each mu of the 0.02 grid)
    g = [0.0] * len(j0)
    for k in range(len(grid) - 1):
        a, b = grid[k], grid[k + 1]
        for q in range(4):     # 4 sub-intervals in ln E
            e = math.exp(math.log(a) + (q + 0.5) * math.log(b / a) / 4.0)
            w = phi(e) * e * math.log(b / a) / 4.0
            for jj, j in enumerate(j0):
                g[jj] += w * F_at(e, j)
    # integrates mu*g(mu) in each bin (linear interpolation of g in mu, fine midpoint rule)
    bounds = [i / float(n_bins) for i in range(n_bins + 1)]

    def g_at(m):
        if m <= mus[0]:
            return g[0]
        if m >= mus[-1]:
            return g[-1]
        for i in range(len(mus) - 1):
            if mus[i] <= m <= mus[i + 1]:
                t = (m - mus[i]) / (mus[i + 1] - mus[i])
                return g[i] + t * (g[i + 1] - g[i])
        return g[-1]
    probs = []
    for i in range(n_bins):
        a, b = bounds[i], bounds[i + 1]
        n = 20
        h = (b - a) / n
        s = sum(g_at(a + (k + 0.5) * h) * (a + (k + 0.5) * h) * h for k in range(n))
        probs.append(s)
    tot = sum(probs)
    return bounds, [p / tot for p in probs]


def angular_cards(bounds, probs, n_dist=3):
    si = ['H'] + ['%.4f' % x for x in bounds]
    sp = ['D', '0'] + ['%.6e' % p for p in probs]
    return ('si%d' % n_dist, si), ('sp%d' % n_dist, sp)


def mu_power_probs(bounds, exponent=1.0):
    """p(mu) ~ mu^a normalised in [0,1]: probability per bin (for the tests)."""
    a = exponent + 1.0
    return [(bounds[i + 1] ** a - bounds[i] ** a) for i in range(len(bounds) - 1)]

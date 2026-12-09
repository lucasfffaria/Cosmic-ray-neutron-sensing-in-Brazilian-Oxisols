# -*- coding: utf-8 -*-
"""
Cosmic-ray neutron source.

Default spectrum: analytical fit of Gordon et al. (2004), adopted in the
JEDEC JESD89A standard (Annex A), for the neutron flux at sea level (NYC):

  phi(E) = 1.006e-6 exp[-0.35 ln^2 E + 2.1451 ln E]
         + 1.011e-3 exp[-0.4106 ln^2 E - 0.667 ln E]   [n cm-2 s-1 MeV-1]

(E in MeV). Check: integral above 10 MeV = 12.7 n cm-2 h-1 (the standard
quotes ~13 n cm-2 h-1). The spectrum has the two classical peaks
(evaporation ~1-2 MeV and cascade ~100 MeV). Below ~0.1 MeV the real
spectrum depends on the soil itself (it is what MCNP calculates), so the
source starts at E_min (default 0.1 MeV) and the slow neutrons are produced
by the transport in air and soil.

Alternative: user CSV file (e.g. EXPACS/PARMA output for the location and
date of the site) with columns E_MeV and phi (per MeV), or E_MeV and Ephi
(lethargy).
"""
import csv
import math


def phi_jedec(E):
    L = math.log(E)
    return (1.006e-6 * math.exp(-0.35 * L * L + 2.1451 * L) +
            1.011e-3 * math.exp(-0.4106 * L * L - 0.667 * L))


def _integral_log(f, a, b, n=200):
    """Integral of f(E) dE between a and b (uniform step in ln E, midpoint rule)."""
    la, lb = math.log(a), math.log(b)
    h = (lb - la) / n
    s = 0.0
    for i in range(n):
        E = math.exp(la + (i + 0.5) * h)
        s += f(E) * E * h
    return s


def read_user_spectrum(path):
    Es, ys, lethargy = [], [], False
    with open(path, newline='', encoding='utf-8') as fh:
        r = csv.reader(fh)
        header = next(r)
        header_l = [c.strip().lower() for c in header]
        if any('ephi' in c or 'letarg' in c for c in header_l):
            lethargy = True
        for line in r:
            if not line or not line[0].strip():
                continue
            Es.append(float(line[0]))
            ys.append(float(line[1]))
    pairs = sorted(zip(Es, ys))
    Es = [p[0] for p in pairs]
    ys = [p[1] / p[0] if lethargy else p[1] for p in pairs]

    def f(E):
        if E <= Es[0]:
            return ys[0]
        if E >= Es[-1]:
            return ys[-1]
        for i in range(len(Es) - 1):
            if Es[i] <= E <= Es[i + 1]:
                # log-log interpolation
                if ys[i] > 0 and ys[i + 1] > 0:
                    t = math.log(E / Es[i]) / math.log(Es[i + 1] / Es[i])
                    return math.exp(math.log(ys[i]) + t * math.log(ys[i + 1] / ys[i]))
                return ys[i]
        return 0.0
    return f


class SourceTable(object):
    """Energy histogram for the SI/SP cards of MCNP."""

    def __init__(self, emin=0.1, emax=1.0e4, bins_per_decade=20,
                 user_file=None):
        self.emin = float(emin)
        self.emax = float(emax)
        f = read_user_spectrum(user_file) if user_file else phi_jedec
        self.origin = user_file or 'Gordon et al. (2004) / JEDEC JESD89A'
        nd = math.log10(self.emax / self.emin)
        n = max(1, int(round(nd * bins_per_decade)))
        self.bounds = [self.emin * 10 ** (nd * i / n) for i in range(n + 1)]
        self.probs = [_integral_log(f, self.bounds[i], self.bounds[i + 1], 40)
                      for i in range(n)]
        self.total_flux = sum(self.probs)     # n cm-2 s-1 (sea level, NYC)
        self.f = f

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
        """Returns the token lists (SI, SP) of distribution n_dist."""
        si = ['H'] + ['%.6e' % e for e in self.bounds]
        sp = ['D', '0'] + ['%.6e' % (p / self.total_flux) for p in self.probs]
        return ('si%d' % n_dist, si), ('sp%d' % n_dist, sp)

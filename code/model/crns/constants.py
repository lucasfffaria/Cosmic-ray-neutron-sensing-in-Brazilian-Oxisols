# -*- coding: utf-8 -*-
"""
Physical and nuclear constants used to build the materials.

Sources:
  - Standard atomic masses: IUPAC (2013/2021), rounded.
  - Natural isotopic abundances (atom fraction): IUPAC "Isotopic
    compositions of the elements 2013" (representative values).
Nothing here depends on MCNP; the mapping to the ZAIDs available in the
xsdir is done in xsdir.py.
"""

AVOGADRO = 6.02214076e23          # 1/mol
BARN_CM2 = 1.0e-24                # cm^2
R_GAS = 8.314462618               # J/(mol K)
DRY_AIR_MOLAR_MASS = 28.9647      # g/mol
G0 = 9.80665                      # m/s2

# atomic number
Z = {
    'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9,
    'Ne': 10, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16,
    'Cl': 17, 'Ar': 18, 'K': 19, 'Ca': 20, 'Ti': 22, 'V': 23, 'Cr': 24,
    'Mn': 25, 'Fe': 26, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Sr': 38, 'Cd': 48,
    'Ba': 56, 'Sm': 62, 'Gd': 64,
}

# standard atomic mass (g/mol)
MASS = {
    'H': 1.008, 'He': 4.0026, 'Li': 6.94, 'Be': 9.0122, 'B': 10.81,
    'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'Ne': 20.180,
    'Na': 22.990, 'Mg': 24.305, 'Al': 26.982, 'Si': 28.085, 'P': 30.974,
    'S': 32.06, 'Cl': 35.45, 'Ar': 39.948, 'K': 39.098, 'Ca': 40.078,
    'Ti': 47.867, 'V': 50.942, 'Cr': 51.996, 'Mn': 54.938, 'Fe': 55.845,
    'Ni': 58.693, 'Cu': 63.546, 'Zn': 65.38, 'Sr': 87.62, 'Cd': 112.414,
    'Ba': 137.327, 'Sm': 150.36, 'Gd': 157.25,
}

# natural isotopic abundances (atom fraction). Key: mass number.
ABUNDANCE = {
    'H': {1: 0.999885, 2: 0.000115},
    'Li': {6: 0.0759, 7: 0.9241},
    'Be': {9: 1.0},
    'B': {10: 0.199, 11: 0.801},
    'C': {12: 0.9893, 13: 0.0107},
    'N': {14: 0.99636, 15: 0.00364},
    'O': {16: 0.99757, 17: 0.00038, 18: 0.00205},
    'F': {19: 1.0},
    'Na': {23: 1.0},
    'Mg': {24: 0.7899, 25: 0.1000, 26: 0.1101},
    'Al': {27: 1.0},
    'Si': {28: 0.92223, 29: 0.04685, 30: 0.03092},
    'P': {31: 1.0},
    'S': {32: 0.9499, 33: 0.0075, 34: 0.0425, 36: 0.0001},
    'Cl': {35: 0.7576, 37: 0.2424},
    'Ar': {36: 0.003336, 38: 0.000629, 40: 0.996035},
    'K': {39: 0.932581, 40: 0.000117, 41: 0.067302},
    'Ca': {40: 0.96941, 42: 0.00647, 43: 0.00135, 44: 0.02086, 46: 0.00004,
           48: 0.00187},
    'Ti': {46: 0.0825, 47: 0.0744, 48: 0.7372, 49: 0.0541, 50: 0.0518},
    'V': {50: 0.0025, 51: 0.9975},
    'Cr': {50: 0.04345, 52: 0.83789, 53: 0.09501, 54: 0.02365},
    'Mn': {55: 1.0},
    'Fe': {54: 0.05845, 56: 0.91754, 57: 0.02119, 58: 0.00282},
    'Ni': {58: 0.680769, 60: 0.262231, 61: 0.011399, 62: 0.036345,
           64: 0.009256},
    'Cu': {63: 0.6915, 65: 0.3085},
    'Zn': {64: 0.4917, 66: 0.2773, 67: 0.0404, 68: 0.1845, 70: 0.0061},
    'Sr': {84: 0.0056, 86: 0.0986, 87: 0.0700, 88: 0.8258},
    'Cd': {106: 0.0125, 108: 0.0089, 110: 0.1249, 111: 0.1280, 112: 0.2413,
           113: 0.1222, 114: 0.2873, 116: 0.0749},
    'Ba': {130: 0.00106, 132: 0.00101, 134: 0.02417, 135: 0.06592,
           136: 0.07854, 137: 0.11232, 138: 0.71698},
    'Sm': {144: 0.0307, 147: 0.1499, 148: 0.1124, 149: 0.1382, 150: 0.0738,
           152: 0.2675, 154: 0.2275},
    'Gd': {152: 0.0020, 154: 0.0218, 155: 0.1480, 156: 0.2047, 157: 0.1565,
           158: 0.2484, 160: 0.2186},
}

# Preferred order of the neutron libraries (suffixes) at room temperature
# (~293.6 K):  ENDF/B-VIII.0 (Lib80x .00c) > ENDF/B-VII.1 (.80c) >
# ENDF/B-VII.0 (.70c) > others.
PREFERRED_NEUTRON_SUFFIXES = ['00c', '80c', '70c', '71c', '66c', '65c',
                              '62c', '60c', '55c', '51c', '50c', '42c',
                              '24c']
PREFERRED_PHOTON_SUFFIXES = ['14p', '84p', '12p', '04p', '03p', '02p', '01p']

# Candidate S(alpha,beta) tables (the actual name is read from the xsdir)
SAB_WATER_PREFIXES = ['h-h2o', 'hh2o', 'lwtr']
SAB_POLY_PREFIXES = ['h-poly', 'hpoly', 'poly']
SAB_DEFAULT = {'water': 'lwtr.20t', 'poly': 'poly.20t'}  # used when there is no xsdir

KT_293K_MEV = 2.5301e-8    # kT at 293.6 K (MeV)


def mean_mass(el):
    """Atomic mass of the element (g/mol)."""
    return MASS[el]

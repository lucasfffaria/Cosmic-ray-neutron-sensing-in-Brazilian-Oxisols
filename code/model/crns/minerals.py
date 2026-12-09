# -*- coding: utf-8 -*-
"""
Minerals and components used to build the elemental composition of the soil.

Each component has a formula (atoms per formula unit) and a particle density
(g/cm3). The structural water (lattice water, LW) of a mineral is the H of
the formula expressed as the equivalent mass of H2O (CRNS convention:
Franz et al., 2013; Zreda et al., 2012):

    LW = (n_H/2 * M_H2O) / M_formula      [g H2O / g mineral]

Resulting values (checked against Ottoni et al., 2024):
    kaolinite 13.96 %, gibbsite 34.64 %, goethite 10.14 %, hematite 0 %.
"""
from .constants import MASS

M_H2O = 2 * MASS['H'] + MASS['O']

# formula: {element: number of atoms}; rho: particle density (g/cm3)
COMPONENTS = {
    # --- primary / residual minerals ---
    'quartz':    {'formula': {'Si': 1, 'O': 2}, 'rho': 2.65,
                   'desc': 'SiO2 (residual sand + silt fraction)'},
    'ilmenite':   {'formula': {'Fe': 1, 'Ti': 1, 'O': 3}, 'rho': 4.72,
                   'desc': 'FeTiO3'},
    'anatase':   {'formula': {'Ti': 1, 'O': 2}, 'rho': 3.89,
                   'desc': 'TiO2'},
    'magnetite':  {'formula': {'Fe': 3, 'O': 4}, 'rho': 5.18,
                   'desc': 'Fe3O4'},
    'muscovite':  {'formula': {'K': 1, 'Al': 3, 'Si': 3, 'O': 12, 'H': 2},
                   'rho': 2.82, 'desc': 'KAl2(AlSi3O10)(OH)2 (mica/illite)'},
    # --- secondary minerals of the clay fraction (Oxisols) ---
    'kaolinite':  {'formula': {'Al': 2, 'Si': 2, 'O': 9, 'H': 4}, 'rho': 2.60,
                   'desc': 'Al2Si2O5(OH)4'},
    'gibbsite':   {'formula': {'Al': 1, 'O': 3, 'H': 3}, 'rho': 2.40,
                   'desc': 'Al(OH)3'},
    'goethite':   {'formula': {'Fe': 1, 'O': 2, 'H': 1}, 'rho': 4.26,
                   'desc': 'FeOOH'},
    'hematite':   {'formula': {'Fe': 2, 'O': 3}, 'rho': 5.26,
                   'desc': 'Fe2O3'},
    # hydroxy-Al interlayered vermiculite (HIV): pseudo-mineral
    # 70 % pyrophyllite Al2Si4O10(OH)2 + 30 % gibbsite (by mass) -> see below
    'pyrophyllite': {'formula': {'Al': 2, 'Si': 4, 'O': 12, 'H': 2}, 'rho': 2.84,
                   'desc': 'Al2Si4O10(OH)2 (aluminous 2:1 layer)'},
    # --- minor oxides (when only the analysed oxide is available) ---
    'P2O5':       {'formula': {'P': 2, 'O': 5}, 'rho': 2.39, 'desc': 'P2O5'},
    'MnO':        {'formula': {'Mn': 1, 'O': 1}, 'rho': 5.37, 'desc': 'MnO'},
    'SiO2':       {'formula': {'Si': 1, 'O': 2}, 'rho': 2.65, 'desc': 'SiO2'},
    'Al2O3':      {'formula': {'Al': 2, 'O': 3}, 'rho': 3.95, 'desc': 'Al2O3'},
    'Fe2O3':      {'formula': {'Fe': 2, 'O': 3}, 'rho': 5.26, 'desc': 'Fe2O3'},
    'TiO2':       {'formula': {'Ti': 1, 'O': 2}, 'rho': 4.23, 'desc': 'TiO2'},
    'MgO':        {'formula': {'Mg': 1, 'O': 1}, 'rho': 3.58, 'desc': 'MgO'},
    'CaO':        {'formula': {'Ca': 1, 'O': 1}, 'rho': 3.34, 'desc': 'CaO'},
    'Na2O':       {'formula': {'Na': 2, 'O': 1}, 'rho': 2.27, 'desc': 'Na2O'},
    'K2O':        {'formula': {'K': 2, 'O': 1}, 'rho': 2.35, 'desc': 'K2O'},
    'Cr2O3':      {'formula': {'Cr': 2, 'O': 3}, 'rho': 5.22, 'desc': 'Cr2O3'},
    'V2O5':       {'formula': {'V': 2, 'O': 5}, 'rho': 3.36, 'desc': 'V2O5'},
    'CO2':        {'formula': {'C': 1, 'O': 2}, 'rho': 2.71,
                   'desc': 'CO2 of carbonates (inorganic C)'},
    'H2O':        {'formula': {'H': 2, 'O': 1}, 'rho': 1.00, 'desc': 'water'},
    # --- organic matter (two options) ---
    'cellulose':   {'formula': {'C': 6, 'H': 10, 'O': 5}, 'rho': 1.50,
                   'desc': 'C6H10O5 (CRNS convention: maximum H per C)'},
}

# mass composition of the pseudo-components (sum = 1)
PSEUDO = {
    'HIV':   {'pyrophyllite': 0.70, 'gibbsite': 0.30},   # rho ~2.70
    # "average" humus (van Krevelen): C 58 %, H 5 %, O 33 %, N 4 % (mass)
}
HUMUS_FRACTIONS = {'C': 0.58, 'H': 0.05, 'O': 0.33, 'N': 0.04}
HUMUS_RHO = 1.40


def formula_mass(name):
    f = COMPONENTS[name]['formula']
    return sum(n * MASS[el] for el, n in f.items())


def mass_fractions(name):
    """Elemental mass fractions of a component (or pseudo-component)."""
    if name in PSEUDO:
        out = {}
        for comp, w in PSEUDO[name].items():
            for el, f in mass_fractions(comp).items():
                out[el] = out.get(el, 0.0) + w * f
        return out
    if name == 'humus':
        return dict(HUMUS_FRACTIONS)
    f = COMPONENTS[name]['formula']
    M = formula_mass(name)
    return {el: n * MASS[el] / M for el, n in f.items()}


def density(name):
    if name in PSEUDO:
        inv = sum(w / density(c) for c, w in PSEUDO[name].items())
        return 1.0 / inv
    if name == 'humus':
        return HUMUS_RHO
    return COMPONENTS[name]['rho']


def structural_water(name):
    """g of H2O equivalent (from the H of the formula) per g of the component."""
    fH = mass_fractions(name).get('H', 0.0)
    return fH * M_H2O / (2 * MASS['H'])


# useful conversion factors
F_GT_FE2O3_TO_FEOOH = 2 * formula_mass('goethite') / formula_mass('hematite')  # 1.1128
F_CT_SIO2 = formula_mass('kaolinite') / (2 * formula_mass('quartz'))            # 2.148 (Resende: 2.15)
F_CT_AL2O3 = formula_mass('Al2O3') / formula_mass('kaolinite')                     # 0.395 (Resende: 0.396)
F_GB_AL2O3 = formula_mass('Al2O3') / (2 * formula_mass('gibbsite'))               # 0.654


if __name__ == '__main__':
    for m in ['kaolinite', 'gibbsite', 'goethite', 'hematite', 'HIV', 'cellulose',
              'muscovite', 'quartz']:
        print(f"{m:12s} LW = {structural_water(m)*100:6.2f} %   rho = {density(m):.2f}")
    print('Gt Fe2O3->FeOOH', F_GT_FE2O3_TO_FEOOH, 'Ct/SiO2', F_CT_SIO2,
          'Al2O3/Ct', F_CT_AL2O3, 'Al2O3/Gb', F_GB_AL2O3)

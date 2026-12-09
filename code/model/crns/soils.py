# -*- coding: utf-8 -*-
"""
Soil composition engine: turns pedological data (mineralogy, sulfuric
attack, total oxides/XRF or texture alone) into the elemental composition
of the dry soil (105 C) + pore water, ready for the M card of MCNP.

Conventions:
  * basis: 1 kg of soil dried at 105 C (includes structural water and
    organic matter, which are not removed at 105 C);
  * structural water (LW, "lattice water") = H of the minerals expressed as
    H2O (g/g); from the stoichiometry of the minerals (or measured, for the
    US soils);
  * organic matter (OM) = cellulose C6H10O5 by default (CRNS convention,
    Franz et al. 2013; LBNL), OM = OC / 0.4445; water equivalent of the OM
    (SOCeq) = H of the OM as H2O = 1.25 g H2O per g of C;
  * pore water: theta (m3/m3) -> total density = rho_bd + theta.
"""
import csv
import importlib.util
import math
import os

from . import minerals as MIN
from .constants import MASS

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(os.path.dirname(HERE), 'soil_data')


def _import_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Soil(object):
    """Record of one soil (dictionary with attributes)."""

    def __init__(self, d):
        self.d = dict(d)

    def __getattr__(self, k):
        try:
            return self.__dict__['d'][k]
        except KeyError:
            raise AttributeError(k)

    def get(self, k, default=None):
        v = self.d.get(k, default)
        return default if v is None else v

    def __repr__(self):
        return 'Soil(%s)' % self.d.get('id')


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------
def load_soil_db(data_dir=None):
    """Returns (dict id -> Soil, module with the Brazilian soil data)."""
    data_dir = data_dir or DEFAULT_DATA_DIR
    mod = _import_module(os.path.join(data_dir, 'brazilian_soils.py'),
                         'brazilian_soils')
    soil_db = {}
    for d in mod.SOILS:
        s = Soil(d)
        soil_db[s.id] = s
    us_path = os.path.join(data_dir, 'franz2013_us_soils.csv')
    if os.path.exists(us_path):
        for s in _load_us_soils(us_path):
            soil_db[s.id] = s
    return soil_db, mod


def _num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def _load_us_soils(path):
    out = []
    with open(path, newline='', encoding='utf-8') as f:
        for r in csv.DictReader(f):
            site = int(float(r['site']))
            if site == 0:
                continue  # pure sand -> use REF_SILICA
            lw = _num(r.get('lw'))
            oxides = {}
            for ox in ['SiO2', 'Al2O3', 'Fe2O3', 'MnO', 'MgO', 'CaO', 'Na2O',
                       'K2O', 'TiO2', 'P2O5', 'Cr2O3', 'V2O5', 'CO2']:
                v = _num(r.get(ox))
                if v is not None and v > 0:
                    oxides[ox] = v * 10.0  # % -> g/kg
            tr = {}
            for el in ['B', 'Li', 'Sm', 'Gd']:
                v = _num(r.get(el))
                if v is not None:
                    tr[el] = v
            d = dict(
                id='EUA_%02d' % site, group='us',
                name='%s (COSMOS site %d)' % (r['name'], site),
                sibcs='-', source='Franz et al. (2013), Tables S1/S2',
                location='USA', kind='total_oxides', oxides=oxides,
                OC=(_num(r.get('C_org')) or 0.0) * 10.0, measured_lw=lw,
                rho_bd=_num(r.get('rho_bd')), rho_s=2.65,
                field_theta=_num(r.get('vwc_0_30')),
                id_lbnl=r.get('id_lbnl') or None, site=site,
                traces=tr, assumptions=['Cl and Li (when missing) assumed',
                                        'rho_s = 2.65'])
            out.append(Soil(d))
    return out


# ---------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------
class Composition(object):
    """Result of the mass balance of a dry soil."""

    def __init__(self):
        self.components = {}     # name -> g/kg
        self.elements = {}       # el -> mass fraction (dry soil)
        self.traces_ppm = {}
        self.LW = 0.0             # g H2O / g dry soil (structural water)
        self.OM = 0.0             # g OM / g
        self.C_org = 0.0          # g C / g
        self.SOCeq = 0.0          # g H2O-eq / g (of the OM)
        self.rho_s_calc = None
        self.warnings = []
        self.om_kind = 'cellulose'
        self.is_water = False

    def summary(self):
        e = self.elements
        return {
            'LW_g_g': self.LW, 'OM_g_g': self.OM, 'Corg_g_g': self.C_org,
            'SOCeq_g_g': self.SOCeq, 'rho_s_calc': self.rho_s_calc,
            'Fe_g_g': e.get('Fe', 0.0), 'Al_g_g': e.get('Al', 0.0),
            'Si_g_g': e.get('Si', 0.0), 'H_g_g': e.get('H', 0.0),
        }


def _add(d, k, v):
    if v:
        d[k] = d.get(k, 0.0) + v


def _mass(name):
    return MIN.formula_mass(name)


def _allocate_resende(ox, hm_ratio, comps, warnings):
    """Allocation method (Resende, Bahia Filho & Braga, 1987).

    Ct = 2.15*SiO2 ; Gb = (Al2O3 - 0.396*Ct)/0.654 ; Il = TiO2 (with the
    equivalent Fe) ; Hm+Gt = Fe2O3 - TiO2 (split by the ratio Hm/(Hm+Gt)).
    The exact stoichiometry is used (2.148 ; 0.395 ; 0.654)."""
    sio2 = ox.get('SiO2', 0.0)
    al2o3 = ox.get('Al2O3', 0.0)
    fe2o3 = ox.get('Fe2O3', 0.0)
    tio2 = ox.get('TiO2', 0.0)
    ct = MIN.F_CT_SIO2 * sio2
    al_ct = MIN.F_CT_AL2O3 * ct
    if al_ct > al2o3:  # Si in excess of Al -> limits kaolinite
        ct = al2o3 / MIN.F_CT_AL2O3
        sio2_res = sio2 - ct / MIN.F_CT_SIO2
        _add(comps, 'quartz', sio2_res)  # residual silica (opal/fine quartz)
        warnings.append('not enough Al to put all the SiO2 into kaolinite: %.1f g/kg '
                        'of SiO2 treated as silica' % sio2_res)
        gb = 0.0
    else:
        gb = (al2o3 - al_ct) / MIN.F_GB_AL2O3
    _add(comps, 'kaolinite', ct)
    _add(comps, 'gibbsite', gb)
    # ilmenite: 1 mol Ti + 1 mol Fe
    n_ti = tio2 / _mass('TiO2')
    fe2o3_il = n_ti * _mass('Fe2O3') / 2.0
    if fe2o3_il > fe2o3:
        n_il = fe2o3 / (_mass('Fe2O3') / 2.0)
        _add(comps, 'ilmenite', n_il * _mass('ilmenite'))
        _add(comps, 'anatase', (n_ti - n_il) * _mass('anatase'))
        fe_rest = 0.0
    else:
        _add(comps, 'ilmenite', n_ti * _mass('ilmenite'))
        fe_rest = fe2o3 - fe2o3_il
    r = min(max(hm_ratio if hm_ratio is not None else 0.5, 0.0), 1.0)
    _add(comps, 'hematite', r * fe_rest)
    _add(comps, 'goethite', (1.0 - r) * fe_rest * MIN.F_GT_FE2O3_TO_FEOOH)
    for minor_ox in ['P2O5', 'MnO', 'MgO', 'CaO', 'Na2O', 'K2O']:
        _add(comps, minor_ox, ox.get(minor_ox, 0.0))


def dry_composition(soil, opts=None, default_traces=None, default_mno=0.5):
    """Mass balance of the dry soil. `opts` (study variants):
        organic_matter: 'cellulose' (default) | 'humus'
        OC_g_kg: replaces the organic carbon
        traces: dict ppm (replaces/complements)
        no_traces: True -> removes B, Gd, Sm, Li, Cl
        no_structural_water: True -> removes the H of the minerals (keeps rho_bd)
        fe_substitute: 'Al' or 'Si' -> replaces Fe by the same mass of the element
        trace_factor: multiplies every trace
    """
    opts = dict(opts or {})
    c = Composition()
    kind = soil.get('kind')
    if kind == 'water':
        c.is_water = True
        c.components = {'H2O': 1000.0}
        c.elements = dict(MIN.mass_fractions('H2O'))
        c.rho_s_calc = 1.0
        return c
    comps = {}
    warns = c.warnings
    om_kind = opts.get('organic_matter', 'cellulose')
    c.om_kind = om_kind
    fC_mo = MIN.mass_fractions('cellulose' if om_kind == 'cellulose' else 'humus')['C']

    # ---- mineral components ----
    if kind == 'mineralogy':
        mins = dict(soil.get('minerals', {}))
        gt_eq = mins.pop('goethite_fe2o3eq', 0.0)
        for k, v in mins.items():
            _add(comps, k, v)
        _add(comps, 'goethite', gt_eq * MIN.F_GT_FE2O3_TO_FEOOH)
        if soil.get('hiv_by_difference'):
            subtotal = (mins.get('kaolinite', 0) + mins.get('gibbsite', 0) +
                    gt_eq + mins.get('hematite', 0))
            hiv = soil.get('clay', 0.0) - subtotal
            if hiv > 0:
                _add(comps, 'HIV', hiv)
        tio2 = soil.get('TiO2', 10.0)
        _add(comps, 'ilmenite', tio2 / _mass('TiO2') * _mass('ilmenite'))
        _add(comps, 'MnO', soil.get('MnO', default_mno))
    elif kind == 'sulfuric_attack':
        ox = dict(soil.get('oxides', {}))
        if 'MnO' not in ox:
            ox['MnO'] = soil.get('MnO', default_mno)
        _allocate_resende(ox, soil.get('hm_ratio', 0.5), comps, warns)
    elif kind == 'texture':
        profiles = opts.get('_clay_profiles', {})
        profile_name = soil.get('clay_profile', 'average_oxisol')
        profile = profiles.get(profile_name)
        if profile is None:
            raise ValueError('unknown clay profile: %s' % profile_name)
        clay = soil.get('clay', 0.0)
        for k, f in profile.items():
            _add(comps, k, clay * f)
        tio2 = soil.get('TiO2', 10.0)
        _add(comps, 'ilmenite', tio2 / _mass('TiO2') * _mass('ilmenite'))
        _add(comps, 'MnO', soil.get('MnO', default_mno))
    elif kind == 'reference':
        for k, f in soil.get('components', {}).items():
            _add(comps, k, 1000.0 * f)
    elif kind == 'total_oxides':
        for k, v in soil.get('oxides', {}).items():
            _add(comps, k, v)
        lw = soil.get('measured_lw', 0.0) or 0.0
        _add(comps, 'H2O', 1000.0 * lw)    # MEASURED structural water (US soils)
    else:
        raise ValueError('unknown kind of soil record: %s' % kind)

    # ---- organic matter ----
    oc = opts.get('OC_g_kg', soil.get('OC', 0.0)) or 0.0
    om = oc / fC_mo
    if om > 0:
        comps['OM_' + om_kind] = om

    # ---- traces (mg/kg) ----
    if soil.get('no_traces') or opts.get('no_traces'):
        tr = {}
    else:
        tr = dict(default_traces or {})
        tr.update(soil.get('traces', {}) or {})
        tr.update(opts.get('traces', {}) or {})
        fac = opts.get('trace_factor', 1.0)
        tr = {k: v * fac for k, v in tr.items() if v and v > 0}
    trace_mass = sum(tr.values()) / 1000.0  # ppm -> g/kg

    # ---- closure: quartz by difference (or normalization for XRF) ----
    if kind == 'total_oxides':
        tot = sum(comps.values())
        target = 1000.0 - trace_mass
        comps = {k: v * target / tot for k, v in comps.items()}
        if abs(tot - 1000.0) > 60:
            warns.append('sum XRF + LW + OM = %.0f g/kg (normalized)' % tot)
    elif kind != 'reference':
        subtotal = sum(comps.values()) + trace_mass
        q = 1000.0 - subtotal
        if q < 0:
            warns.append('minerals + OM exceed 1000 g/kg (%.1f); rescaled' % subtotal)
            fac = (1000.0 - trace_mass) / sum(comps.values())
            comps = {k: v * fac for k, v in comps.items()}
            q = 0.0
        _add(comps, 'quartz', q)
    else:
        tot = sum(comps.values())
        comps = {k: v * 1000.0 / tot for k, v in comps.items()}

    # ---- elements ----
    el = {}
    LW = 0.0
    for k, g in comps.items():
        name = k.replace('OM_', '') if k.startswith('OM_') else k
        fr = MIN.mass_fractions(name)
        for e, f in fr.items():
            el[e] = el.get(e, 0.0) + g / 1000.0 * f
        if not k.startswith('OM_'):
            LW += g / 1000.0 * MIN.structural_water(name)
    for e, ppm in tr.items():
        el[e] = el.get(e, 0.0) + ppm * 1e-6
    c.LW = LW
    c.OM = om / 1000.0
    c.C_org = oc / 1000.0
    c.SOCeq = c.OM * MIN.structural_water('cellulose' if om_kind == 'cellulose' else 'humus')
    c.components = comps
    c.traces_ppm = tr

    # ---- variants ----
    if opts.get('no_structural_water'):
        h_min = LW * 2 * MASS['H'] / MIN.M_H2O
        el['H'] = max(el.get('H', 0.0) - h_min, 0.0)
        c.LW = 0.0
        warns.append('variant: structural H removed (%.4f g/g of H)' % h_min)
    sub = opts.get('fe_substitute')
    if sub:
        fe = el.pop('Fe', 0.0)
        el[sub] = el.get(sub, 0.0) + fe
        warns.append('variant: Fe (%.4f g/g) replaced by %s' % (fe, sub))
    tot = sum(el.values())
    c.elements = {k: v / tot for k, v in el.items() if v > 0}

    # particle density (without traces)
    inv = 0.0
    for k, g in comps.items():
        name = k.replace('OM_', '') if k.startswith('OM_') else k
        inv += g / 1000.0 / MIN.density(name)
    c.rho_s_calc = 1.0 / inv if inv > 0 else None
    return c


# ---------------------------------------------------------------------------
# Wet soil -> material
# ---------------------------------------------------------------------------
def wet_material(comp, rho_bd, theta):
    """Mass fractions and density (g/cm3) of the soil with pore water theta."""
    if comp.is_water:
        return dict(comp.elements), 1.0
    mH2O = MIN.M_H2O
    m = {e: rho_bd * f for e, f in comp.elements.items()}
    m['H'] = m.get('H', 0.0) + theta * 2 * MASS['H'] / mH2O
    m['O'] = m.get('O', 0.0) + theta * MASS['O'] / mH2O
    rho = rho_bd + theta
    return {e: v / rho for e, v in m.items()}, rho


def porosity(soil, comp):
    rs = soil.get('rho_s') or comp.rho_s_calc or 2.65
    if comp.is_water:
        return 1.0
    return max(0.0, 1.0 - soil.get('rho_bd') / rs)


def max_water_content(soil, comp):
    """Largest water content that can be simulated (saturation)."""
    ts = soil.get('theta_s')
    phi = porosity(soil, comp)
    return min(ts, phi) if ts else phi


def h_total_g_cm3(comp, rho_bd, theta):
    """Mass of H per cm3 of soil (structural + OM + pore)."""
    fr, rho = wet_material(comp, rho_bd, theta)
    return fr.get('H', 0.0) * rho


def total_gravimetric_water(comp, rho_bd, theta):
    """theta_T of Desilets/Zreda: (theta/rho_bd + LW + SOCeq) [g/g]."""
    return theta / rho_bd + comp.LW + comp.SOCeq

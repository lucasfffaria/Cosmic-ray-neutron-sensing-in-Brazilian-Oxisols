# -*- coding: utf-8 -*-
"""
MODEL A - CRNS in a laterally infinite geometry (horizontal layers).

Geometry (z upwards, cm; z = 0 is the soil surface):
  * box of side L with its 4 lateral faces REFLECTING (*PX/*PY): equivalent
    to an infinite, horizontally homogeneous medium (the whole footprint is
    included by construction, without a 3D simulation);
  * soil from 0 to -300 cm in thin layers (water-content profiles and cell
    flagging of the sensing depth);
  * optional litter on the soil; optional canopy (vegetation) as a
    homogeneous layer of air + water + cellulose;
  * air in layers up to the top, with exponential density (scale ~8.5 km)
    and absolute humidity with an exponential profile (scale 2.3 km);
  * planar source of cosmic-ray neutrons (downwards), p(mu) ~ mu^a (a = 1 ->
    isotropic incident flux), spectrum of Gordon et al. (2004)/JEDEC from
    0.1 MeV (or a user file).

Tallies (per source particle; details in meta['tallies']):
  F4    main detector: thermal/epithermal/fast/high-energy bands
        (the error of the epithermal band sets the precision of a run)
  F14   fine spectrum at the main detector (folded with the response)
  F24   fine spectrum at the 2nd detector (another height)
  F34   THL window 1 eV - 10 keV (Koehli et al., 2021)
  F44   window 10 - 100 eV (Franz et al., 2013)
  F94   only neutrons that touched the soil (CF = every soil layer)
  F104+ CF by depth: neutrons that reached below d_k
  F604  flux per soil layer (bands)
  F701  current at the soil surface (downwards / upwards)
  F804  flux in the air layers (vertical profile)
"""
import math

from . import soils as S
from . import minerals as MIN
from .constants import MASS, DRY_AIR_MOLAR_MASS, R_GAS
from .mcnp_writer import InputMCNP, fnum
from .xsdir import expand_isotopes

# composition of dry air (mass fraction)
DRY_AIR = {'N': 0.75527, 'O': 0.23143, 'Ar': 0.01282}

# bands (bounds in MeV)
BANDS = ['thermal', 'epithermal', 'fast', 'high_energy']
THERMAL_LIMIT = 5.0e-7      # 0.5 eV (Cd cut-off)
EPI_LIMIT = 0.1              # 100 keV
FAST_LIMIT = 20.0            # 20 MeV
ENERGY_WINDOWS = {
    'THL': (1.0e-6, 1.0e-2),      # Koehli et al. (2021): 1 eV - 10 keV
    'Franz': (1.0e-5, 1.0e-4),    # Franz et al. (2013): 10 - 100 eV
}

# Text of the tally comment cards (FCn). MCNP echoes it in the outp and mctal files; it has no effect on the
# transport or on the analysis. The stored runs were generated with these comments in Portuguese, so a regenerated
# deck differs from the stored input.i only in comments: title line, 'c' lines, '$' notes and FC cards.
FC_TEXT = {
    'bands': 'bands at the main detector (%.2f m)',
    'spectrum': 'spectrum at %.2f m',
    'window': 'window %s %.3g-%.3g MeV',
    'touched_soil': 'neutrons that touched the soil (CF)',
    'reached_depth': 'reached a depth > %g cm',
    'soil_layers': 'flux per soil layer',
    'surface_current': 'current at the soil surface (mu<0 down, mu>0 up)',
    'air_layers': 'flux in the air layers (vertical profile)',
}


def atomic_fractions(mass_fr):
    n = {e: f / MASS[e] for e, f in mass_fr.items() if f > 0}
    t = sum(n.values())
    return {e: v / t for e, v in n.items()}


def band_bins(emax):
    b = [THERMAL_LIMIT, EPI_LIMIT, FAST_LIMIT]
    b = [x for x in b if x < emax]
    return b + [float(emax)]


def fine_energy_bins(emax, per_decade=10, extras=()):
    e = []
    k0, k1 = -10, int(math.ceil(math.log10(emax)))
    for k in range(k0 * per_decade, k1 * per_decade + 1):
        v = 10 ** (k / float(per_decade))
        if v <= emax * 1.0000001:
            e.append(float('%.6g' % v))
    e = sorted(set(e) | set(float('%.6g' % x) for x in extras if x <= emax))
    if e[-1] < emax:
        e.append(float(emax))
    return e


def _air_density(z_cm, P0_hpa, T_C, H_m):
    rho0 = P0_hpa * 100.0 * DRY_AIR_MOLAR_MASS * 1e-3 / (R_GAS * (T_C + 273.15))  # kg/m3
    return rho0 * 1e-3 * math.exp(-z_cm / (H_m * 100.0))                         # g/cm3


def _mean_exp(z0, z1, scale_cm):
    """mean of exp(-z/scale) over [z0, z1]."""
    if z1 <= z0:
        return math.exp(-z0 / scale_cm)
    return scale_cm * (math.exp(-z0 / scale_cm) - math.exp(-z1 / scale_cm)) / (z1 - z0)


def _material_order(key):
    """soil first, then litter, canopy and air by height."""
    if key.startswith('soil'):
        return (0, key)
    if key == 'litter':
        return (1, 0)
    kind, _, idx = key.partition('_')
    return (2, int(idx) if idx.isdigit() else 0)


def build(case, cfg, xs, source, soil_db, soil_data):
    G = cfg['CRNS_GEOMETRY']
    A = cfg['ATMOSPHERE']
    F = cfg['SOURCE']
    T = cfg['CRNS_TALLIES']
    warnings = []

    soil = soil_db[case['soil']]
    opts = dict(case.get('soil_options', {}))
    opts['_clay_profiles'] = soil_data.CLAY_PROFILES
    comp = S.dry_composition(soil, opts, default_traces=soil_data.DEFAULT_TRACES,
                             default_mno=soil_data.DEFAULT_MNO_G_KG)
    warnings += comp.warnings
    rho_bd = case.get('rho_bd') or soil.get('rho_bd')
    P_hpa = float(case.get('pressure_hpa', A['pressure_hpa']))
    T_C = float(case.get('temperature_C', A['temperature_C']))

    L = float(G['box_side_cm'])
    area = L * L
    depths = sorted(set([0.0] + [float(p) for p in G['depths_cm']]))
    theta_uniform = case.get('theta')
    profile = case.get('theta_profile')      # list (top_cm, base_cm, theta)
    theta_bottom = case.get('theta_bottom', theta_uniform)

    def theta_at(d_mid):
        if profile:
            for (a, b, th) in profile:
                if a <= d_mid < b:
                    return th
            return theta_bottom
        return theta_uniform

    inp = InputMCNP('CRNS %s | %s' % (case['id'], case.get('title', '')))
    meta = {'id': case['id'], 'model': 'crns', 'soil': soil.id,
            'soil_group': soil.get('group'), 'rho_bd': rho_bd,
            'theta': theta_uniform, 'theta_profile': profile,
            'soil_options': case.get('soil_options', {}),
            'composition': comp.summary(), 'elements': comp.elements,
            'components_g_kg': comp.components, 'traces_ppm': comp.traces_ppm,
            'porosity': S.porosity(soil, comp) if not comp.is_water else 1.0,
            'area_cm2': area, 'warnings': warnings}

    # ------------------------------------------------------------- surfaces
    inp.comment_surfaces('Reflecting lateral box (horizontally infinite medium)')
    inp.surface(1, 'px', [-L / 2], reflecting=True)
    inp.surface(2, 'px', [L / 2], reflecting=True)
    inp.surface(3, 'py', [-L / 2], reflecting=True)
    inp.surface(4, 'py', [L / 2], reflecting=True)
    lat = '1 -2 3 -4'

    # ------------------------------------------------------------- layers
    layers = []   # dict(zb, zt, kind, key, rho, name)
    mats = {}      # key -> (mass fractions, note, use_sab)
    th_max = 1.0 if comp.is_water else S.max_water_content(soil, comp)
    for i in range(len(depths) - 1):
        a, b = depths[i], depths[i + 1]
        th = theta_at(0.5 * (a + b))
        if comp.is_water:
            fr, rho = S.wet_material(comp, 0, 0)
            key, th = 'soil_water', 1.0
        else:
            if th > th_max + 1e-6 and not case.get('ignore_porosity'):
                warnings.append('theta %.3f > maximum %.3f in the layer %g-%g cm'
                              % (th, th_max, a, b))
            fr, rho = S.wet_material(comp, rho_bd, th)
            key = 'soil_%.5f' % th
        mats.setdefault(key, (fr, 'soil %s theta=%.4f rho=%.4f g/cm3' % (soil.id, th, rho), True))
        layers.append(dict(zb=-b, zt=-a, kind='soil', key=key, rho=rho,
                            name='soil %g-%g cm th=%.3f' % (a, b, th),
                            depth_top=a, depth_base=b, theta=th))
    z0 = 0.0
    # litter
    litter = case.get('litter')
    if litter and litter.get('dry_mass_kg_m2', 0) > 0:
        thickness = float(litter.get('thickness_cm', 3.0))
        Ms = litter['dry_mass_kg_m2'] * 0.1          # g/cm2
        Mw = Ms * litter.get('water_g_g', 0.2)
        m = {}
        for e, f in MIN.mass_fractions('cellulose').items():
            m[e] = m.get(e, 0) + Ms * f
        for e, f in MIN.mass_fractions('H2O').items():
            m[e] = m.get(e, 0) + Mw * f
        rho_air0 = _air_density(thickness / 2, P_hpa, T_C, A['scale_height_m'])
        for e, f in DRY_AIR.items():
            m[e] = m.get(e, 0) + rho_air0 * thickness * f
        tot = sum(m.values())
        mats['litter'] = ({e: v / tot for e, v in m.items()}, 'litter', False)
        layers.append(dict(zb=0.0, zt=thickness, kind='litter', key='litter', rho=tot / thickness,
                            name='litter %.2f kg/m2' % litter['dry_mass_kg_m2']))
        z0 = thickness
        meta['litter'] = litter
    # vegetation
    veg = case.get('vegetation')
    h_c = 0.0
    if veg and veg.get('bwe_mm', 0) > 0:
        h_c = float(veg['height_m']) * 100.0
        fw = veg.get('water_fraction', 0.80)
        swb = veg['bwe_mm'] / (fw + MIN.structural_water('cellulose') * (1 - fw))  # kg/m2
        W = swb * fw * 0.1        # g/cm2 of water
        D = swb * (1 - fw) * 0.1  # g/cm2 of dry matter
        veg = dict(veg, wet_biomass_kg_m2=swb,
                   water_g_cm3=W / (h_c - z0), cellulose_g_cm3=D / (h_c - z0))
        meta['vegetation'] = veg
    z_source = float(case.get('source_height_m', F['height_m'])) * 100.0
    expo = float(case.get('angular_exponent', F['angular_exponent']))
    z_top = max(float(A['top_m']) * 100.0, z_source + 10000.0)
    det_h = [float(h) * 100.0 for h in T['detector_heights_m']]
    dz = float(T['detector_thickness_cm'])
    boundaries = set([z0, z_top])
    for zb in A['boundaries_m']:
        zc = float(zb) * 100.0
        if z0 < zc < z_top and abs(zc - z_source) > 50.0:
            boundaries.add(zc)
    for h in det_h:
        boundaries.add(h - dz / 2)
        boundaries.add(h + dz / 2)
    if h_c > z0:
        boundaries.add(h_c)
    fixed = set([z0, z_top, h_c] + [h - dz / 2 for h in det_h] + [h + dz / 2 for h in det_h])
    clean = []
    for f in sorted(f for f in boundaries if f >= z0 - 1e-9):
        if clean and f - clean[-1] < 1.0 and f not in fixed:
            continue
        clean.append(f)
    sorted_bounds = clean
    H_m = float(A['scale_height_m'])
    h0 = float(case.get('air_humidity_g_m3', A['humidity_g_m3']))
    h_scale = (float(A['humidity_scale_m']) * 100.0
             if A.get('humidity_profile', 'exponential') == 'exponential' else 1e30)
    detector_cells = {}
    fw_h2o = MIN.mass_fractions('H2O')
    for i in range(len(sorted_bounds) - 1):
        zb, zt = sorted_bounds[i], sorted_bounds[i + 1]
        rho_a = _air_density(0, P_hpa, T_C, H_m) * _mean_exp(zb, zt, H_m * 100.0)
        hv = h0 * 1e-6 * _mean_exp(zb, zt, h_scale)       # g/cm3 of vapour
        m = {e: rho_a * f for e, f in DRY_AIR.items()}
        for e, f in fw_h2o.items():
            m[e] = m.get(e, 0) + hv * f
        name = 'air %.0f-%.0f cm' % (zb, zt)
        kind = 'air'
        if veg and veg.get('bwe_mm', 0) > 0 and zt <= h_c + 1e-6:
            for e, f in fw_h2o.items():
                m[e] = m.get(e, 0) + veg['water_g_cm3'] * f
            for e, f in MIN.mass_fractions('cellulose').items():
                m[e] = m.get(e, 0) + veg['cellulose_g_cm3'] * f
            name = 'canopy ' + name
            kind = 'canopy'
        tot = sum(m.values())
        key = '%s_%d' % (kind, i)
        mats[key] = ({e: v / tot for e, v in m.items()}, name, kind == 'canopy')
        c = dict(zb=zb, zt=zt, kind=kind, key=key, rho=tot, name=name)
        for j, h in enumerate(det_h):
            if abs(zb - (h - dz / 2)) < 1e-6 and abs(zt - (h + dz / 2)) < 1e-6:
                c['detector'] = j
        layers.append(c)

    # z planes
    zs = sorted(set([c['zb'] for c in layers] + [c['zt'] for c in layers]))
    plane_number = {}
    inp.comment_surfaces('Horizontal planes (z in cm; z=0 soil surface)')
    for k, z in enumerate(zs):
        n = 1001 + k
        plane_number[z] = n
        inp.surface(n, 'pz', [round(z, 6)])

    # materials -> numbers
    mat_number = {}
    use_sab = case.get('soil_sab', cfg['PHYSICS'].get('sab_water_in_soil', True))
    sab_name = xs.sab('water') if use_sab else None
    if use_sab and not sab_name:
        warnings.append('S(a,b) of water not found in the xsdir: free-gas thermal treatment')
    for k, key in enumerate(sorted(mats, key=_material_order)):
        fr, note, sab = mats[key]
        n = 11 + k
        mat_number[key] = n
        fa = atomic_fractions(fr)
        zf = expand_isotopes(fa, xs, warnings)
        entries = sorted(zf.items(), key=lambda t: (int(t[0].split('.')[0]), t[0]))
        mt = sab_name if (sab and sab_name and fa.get('H', 0) > 1e-4) else None
        inp.material(n, entries, mt=mt, note=note)

    # cells
    inp.comment_cells('Soil (thin layers for profiles and cell flagging), litter, air/canopy')
    soil_cells, air_cells, vol = [], [], {}
    ns, na = 101, 301
    for c in layers:
        geom = '%d -%d %s' % (plane_number[c['zb']], plane_number[c['zt']], lat)
        if c['kind'] == 'soil':
            num = ns
            ns += 1
            soil_cells.append(num)
        elif c['kind'] == 'litter':
            num = 201
        else:
            num = na
            na += 1
            air_cells.append(num)
        c['cell'] = num
        vol[num] = area * (c['zt'] - c['zb'])
        inp.cell(num, mat_number[c['key']], c['rho'], geom, 'IMP:N=1', note=c['name'])
        if 'detector' in c:
            detector_cells[c['detector']] = num
    zmin, zmax = zs[0], zs[-1]
    inp.cell(999, 0, 0, '-1:2:-3:4:-%d:%d' % (plane_number[zmin], plane_number[zmax]),
               'IMP:N=0', note='outside the model')

    # ------------------------------------------------------------- data
    inp.comment_data('Physics and run control')
    inp.card('mode', ['n'])
    emax = float(F['emax_mev'])
    inp.card('phys:n', [fnum(max(emax, 20.0))])
    models = cfg['PHYSICS'].get('physics_models', True) and emax > 20.0
    if models:
        # Without this card MCNP6 (MODE N) runs with the models DISABLED and
        # transports neutrons of up to 10 GeV with the cross sections of the
        # top of the tables (20-150 MeV). MPHYS ON enables CEM/LAQGSM above
        # the tables, isotope by isotope (James, LA-UR-13-22964).
        inp.comment_data('Physics models above the tables (neutrons of up to %g MeV)' % emax)
        inp.card('mphys', ['on'])
    inp.card('nps', [int(case.get('nps', 100000))])
    inp.card('ctme', [int(case.get('ctme_min', 100000))])
    inp.card('rand', ['gen=2', 'seed=%d' % int(case.get('seed', 19073486328125)),
                      'stride=%d' % (1000003 if models else 152917)])
    inp.card('prdmp', ['2j', '1', '2'])
    inp.comment_data('Source: plane at z=%.0f cm, %s, p(mu)~mu^%g, %.3g-%.3g MeV'
                         % (z_source, source.origin, expo, source.emin, source.emax))
    inp.card('sdef', ['x=d1', 'y=d2', 'z=%s' % fnum(z_source), 'vec=0 0 -1', 'dir=d3',
                      'erg=d4', 'par=n'])
    inp.card('si1', [fnum(-L / 2), fnum(L / 2)])
    inp.card('sp1', ['0', '1'])
    inp.card('si2', [fnum(-L / 2), fnum(L / 2)])
    inp.card('sp2', ['0', '1'])
    inp.card('si3', ['0', '1'])
    inp.card('sp3', ['-21', fnum(expo)])
    (nsi, tsi), (nsp, tsp) = source.cards(4)
    inp.card(nsi, tsi)
    inp.card(nsp, tsp)

    # ------------------------------------------------------------- tallies
    emax_t = max(emax, 20.0)
    eb = band_bins(emax_t)
    extras = eb + [x for pair in ENERGY_WINDOWS.values() for x in pair] + [1e-4]
    ef = fine_energy_bins(emax_t, T.get('bins_per_decade', 10), extras=extras)
    tal = {}
    det0 = detector_cells[0]
    inp.comment_data('Tallies (flux per source particle; see meta.json)')
    inp.tally(4, 4, 'n', [det0], e=eb, sd=[vol[det0]],
              fc=FC_TEXT['bands'] % (det_h[0] / 100))
    tal['control'] = {'num': 4, 'cell': det0, 'height_m': det_h[0] / 100,
                       'e': eb, 'bands': BANDS[:len(eb)]}
    tal['spectra'] = []
    for j, h in enumerate(det_h[:9]):
        n = 10 * (j + 1) + 4 if j < 2 else 10 * (j + 5) + 4
        cj = detector_cells[j]
        inp.tally(n, 4, 'n', [cj], e=ef, sd=[vol[cj]], fc=FC_TEXT['spectrum'] % (h / 100))
        tal['spectra'].append({'num': n, 'cell': cj, 'height_m': h / 100, 'e': ef})
    for k, (name, (e1, e2)) in enumerate(sorted(ENERGY_WINDOWS.items(), reverse=True)):
        n = 34 + 10 * k
        inp.tally(n, 4, 'n', [det0], e=[e1, e2, emax_t], sd=[vol[det0]],
                  fc=FC_TEXT['window'] % (name, e1, e2))
        tal['window_' + name] = {'num': n, 'cell': det0, 'e': [e1, e2, emax_t], 'bin': 1}
    inp.tally(94, 4, 'n', [det0], e=eb, sd=[vol[det0]], cf=list(soil_cells),
              fc=FC_TEXT['touched_soil'])
    tal['albedo'] = {'num': 94, 'cell': det0, 'e': eb}
    depth_cells = [(c['depth_top'], c['cell']) for c in layers if c['kind'] == 'soil']
    tal['depth'] = []
    k = 0
    for d in [float(x) for x in T['cf_thresholds_cm']]:
        cell_list = [cnum for (pt, cnum) in depth_cells if pt >= d - 1e-9]
        if not cell_list:
            continue
        n = 104 + 10 * k
        if n >= 600:
            warnings.append('too many CF thresholds; ignored from %g cm on' % d)
            break
        inp.tally(n, 4, 'n', [det0], e=eb, sd=[vol[det0]], cf=cell_list,
                  fc=FC_TEXT['reached_depth'] % d)
        tal['depth'].append({'num': n, 'depth_cm': d})
        k += 1
    inp.tally(604, 4, 'n', soil_cells, e=eb, sd=[vol[c] for c in soil_cells],
              fc=FC_TEXT['soil_layers'])
    tal['soil_profile'] = {'num': 604, 'cells': soil_cells, 'e': eb,
                          'depths': [(c['depth_top'], c['depth_base']) for c in layers
                                   if c['kind'] == 'soil']}
    inp.tally(701, 1, 'n', [plane_number[0.0]], e=eb, c=[0, 1],
              fc=FC_TEXT['surface_current'])
    tal['surface_current'] = {'num': 701, 'e': eb, 'cos': [0, 1]}
    inp.tally(804, 4, 'n', air_cells, e=eb, sd=[vol[c] for c in air_cells],
              fc=FC_TEXT['air_layers'])
    tal['air_profile'] = {'num': 804, 'cells': air_cells, 'e': eb,
                        'z': [(c['zb'], c['zt']) for c in layers if c.get('cell') in air_cells]}
    inp.comment_data('Generated by the crns library (crns_model.py)')

    meta.update({
        'tallies': tal, 'band_bins': eb, 'fine_bins': ef,
        'volumes': vol, 'soil_cells': soil_cells, 'detector_cells': detector_cells,
        'detector_heights_m': [h / 100 for h in det_h],
        'source': {'height_cm': z_source, 'origin': source.origin, 'emin': source.emin,
                  'emax': source.emax, 'total_flux_nyc': source.total_flux,
                  'angular_exponent': expo,
                  'fraction_above_20MeV': source.fraction_above(20.0)},
        'atmosphere': {'pressure_hpa': P_hpa, 'temperature_C': T_C,
                      'humidity_g_m3': h0, 'top_cm': z_top},
        'materials': {str(k): v for k, v in mat_number.items()},
        'sab': sab_name if use_sab else None, 'physics_models': models,
        'layers': [{k: v for k, v in c.items() if k in ('zb', 'zt', 'kind', 'rho', 'cell', 'theta')}
                    for c in layers],
        'control': {'tally': 4, 'energy_bin': 1, 'description': 'epithermal flux at %.2f m' % (det_h[0] / 100)},
    })
    return inp, meta

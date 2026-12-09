# -*- coding: utf-8 -*-
"""
SIMULATION MATRIX (cases of every study of the article).

Priority (1 = essential ... 4 = complementary; 0 = test) is the order in
which the campaign was run and sets the statistical precision asked of each
case (see Table S1 of the supplementary material).

  T0  photon test (Beer-Lambert)                                  P0
  S0  validation: water (Ns of Franz 2013) [P1]; US soils [P3]
  S1  N(theta) curves: Oxisols, Ultisol, Quartzipsamment and references
      (silica of Desilets; soil of Koehli/UTS) [P1]; other Oxisols
      (Ferreira 1999, Pessoa P4, HYBRAS) at 3 water contents [P4]
  S2  structural water: same soils WITHOUT the H of the minerals
      (counterfactual)                                            P2
  S3  Fe (replaced by Si) [P2] and trace elements [P3]
  S4  water-content profiles (wetting front, drying)              P2
  S5  biomass (BWE 1-8 mm) and litter (5-10 t/ha)                 P3
  S6  air humidity and pressure                                   P3
  S7  COSMIC-SWAMP sites (BA and GO, local pressure)              P3
  S8  model sensitivity (source height and angle, S(a,b))         P2
  C1  detector response (monoenergetic energies)                  P2

Run identifiers and soil identifiers are codes that also appear in the
title card of the stored MCNP decks; they are kept as generated for the
campaign (e.g. 'semAE' = without structural water, 'palha' = litter,
'fonte' = source, 'umed'/'seca' = wet/dry top layer).
"""
import math

from . import soils as S
from . import detector_model

S1_SOILS = ['LAT_MEDIO_BR', 'P2_LVdf_SP', 'P3_LVwf_SP', 'P1_LAdx_BA', 'F4_LVd_MG',
            'ARGISSOLO_HYBRAS', 'NEOSSOLO_QUARTZ', 'REF_SILICA', 'REF_KOHLI']
S1_EXTRA_SOILS = ['FERRALSOL_HYBRAS', 'P4_LBd_PR', 'F1_LEd_MG', 'F2_LRd_MG',
                  'F3_LEd_MG', 'F5_LAa_ES', 'F6_LEd_MG', 'F7_LUd_MG']
S2_SOILS = ['LAT_MEDIO_BR', 'P2_LVdf_SP', 'P3_LVwf_SP', 'F4_LVd_MG']


def tag_theta(t):
    return 't%03d' % int(round(t * 100))


def pressure_at_altitude(alt_m):
    """Standard atmosphere (hPa)."""
    return 1013.25 * (1 - 2.25577e-5 * alt_m) ** 5.25588


def theta_grid(theta_max, fine_step=0.05, fine_limit=0.40, coarse_step=0.10):
    out = []
    t = 0.0
    while t <= theta_max + 1e-9:
        out.append(round(t, 4))
        t += fine_step if t < fine_limit - 1e-9 else coarse_step
    return out


def _retention(soil, soil_data, cfg):
    """(pwp, fc) of the soil; estimated from the clay content when not measured."""
    fc_key = cfg['AGRONOMY'].get('field_capacity', 'fc10')
    pwp, fc = soil.get('pwp'), soil.get(fc_key) or soil.get('fc33')
    if pwp is None or fc is None:
        est = soil_data.estimated_retention(soil.get('clay', 300), soil.get('group', 'oxisol'))
        pwp = pwp if pwp is not None else est['pwp']
        fc = fc if fc is not None else est.get(fc_key, est['fc33'])
    return pwp, fc


def composition_of(sid, soil_db, soil_data, opts=None):
    o = dict(opts or {})
    o['_clay_profiles'] = soil_data.CLAY_PROFILES
    return S.dry_composition(soil_db[sid], o, default_traces=soil_data.DEFAULT_TRACES,
                             default_mno=soil_data.DEFAULT_MNO_G_KG)


def max_theta(sid, soil_db, soil_data):
    """Largest water content simulated for the soil (saturation)."""
    s = soil_db[sid]
    return S.max_water_content(s, composition_of(sid, soil_db, soil_data))


def select_cases(cases, cfg):
    """Cases of the active studies up to the maximum priority; identifiers must be unique."""
    active = set(cfg.get('ACTIVE_STUDIES', []))
    pmax = int(cfg.get('MAX_PRIORITY', 4))
    out = [c for c in cases if c['study'] in active and c['priority'] <= pmax]
    ids = [c['id'] for c in out]
    if len(ids) != len(set(ids)):
        raise ValueError('repeated case ids')
    return out


def generate_cases(cfg, soil_db, soil_data):
    cases = []
    default_seed = cfg.get('SEED', 19073486328125)

    def add(**k):
        k.setdefault('seed', default_seed)
        cases.append(k)

    def tmax(sid):
        return max_theta(sid, soil_db, soil_data)

    # ---------------------------------------------------------------- T0
    for sid, th in [('LAT_MEDIO_BR', 0.0), ('LAT_MEDIO_BR', 0.30), ('REF_SILICA', 0.0)]:
        add(id='T0_%s_%s' % (sid, tag_theta(th)), model='gamma', study='T0', priority=0,
            title='photon test %s theta=%.2f' % (sid, th), soil=sid, theta=th,
            pilot_class=None, fixed_nps=200000)

    # ---------------------------------------------------------------- S0
    add(id='S0_AGUA', model='crns', study='S0', priority=1, title='water half-space (Ns)',
        soil='AGUA', theta=None, pilot_class='crns', pilot_coord=1.0)
    us = [s for s in soil_db.values() if s.get('group') == 'us' and s.get('measured_lw')]
    us.sort(key=lambda s: s.get('measured_lw'))
    if us:
        idx = sorted(set(int(round(i * (len(us) - 1) / 5.0)) for i in range(6)))
        for i in idx:
            s = us[i]
            for th in (0.05, 0.20, 0.40):
                add(id='S0_%s_%s' % (s.id, tag_theta(th)), model='crns', study='S0', priority=3,
                    title='%s (LW=%.3f) theta=%.2f' % (s.id, s.get('measured_lw'), th),
                    soil=s.id, theta=th, pilot_class='crns', pilot_coord=th,
                    ignore_porosity=True)

    # ---------------------------------------------------------------- S1
    for sid in S1_SOILS:
        for th in theta_grid(tmax(sid)):
            add(id='S1_%s_%s' % (sid, tag_theta(th)), model='crns', study='S1', priority=1,
                title='%s theta=%.2f' % (sid, th), soil=sid, theta=th,
                pilot_class='crns', pilot_coord=th)
    for sid in S1_EXTRA_SOILS:
        if sid not in soil_db:
            continue
        for th in (0.10, 0.25, 0.40):
            if th <= tmax(sid) + 1e-9:
                add(id='S1_%s_%s' % (sid, tag_theta(th)), model='crns', study='S1', priority=4,
                    title='%s theta=%.2f' % (sid, th), soil=sid, theta=th,
                    pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S2
    for sid in S2_SOILS:
        for th in (0.0, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60):
            add(id='S2_%s_semAE_%s' % (sid, tag_theta(th)), model='crns', study='S2', priority=2,
                title='%s WITHOUT structural water theta=%.2f' % (sid, th), soil=sid, theta=th,
                soil_options={'no_structural_water': True}, ignore_porosity=True,
                pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S3
    for sid, ths in [('P2_LVdf_SP', (0.0, 0.10, 0.25, 0.40)), ('LAT_MEDIO_BR', (0.10, 0.25, 0.40))]:
        for th in ths:
            add(id='S3_%s_FeSi_%s' % (sid, tag_theta(th)), model='crns', study='S3', priority=2,
                title='%s with Fe replaced by Si theta=%.2f' % (sid, th), soil=sid, theta=th,
                soil_options={'fe_substitute': 'Si'}, pilot_class='crns', pilot_coord=th)
    for name, opts in [('semTracos', {'no_traces': True}), ('tracos3x', {'trace_factor': 3.0})]:
        for th in (0.10, 0.30):
            add(id='S3_LAT_MEDIO_BR_%s_%s' % (name, tag_theta(th)), model='crns', study='S3',
                priority=3, title='LAT_MEDIO_BR %s theta=%.2f' % (name, th),
                soil='LAT_MEDIO_BR', theta=th, soil_options=opts, pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S4
    for sid in ('LAT_MEDIO_BR', 'NEOSSOLO_QUARTZ'):
        pwp, fc = _retention(soil_db[sid], soil_data, cfg)
        profiles = [('umed05', [(0, 5, fc)], pwp), ('umed10', [(0, 10, fc)], pwp),
                    ('umed20', [(0, 20, fc)], pwp), ('seca10', [(0, 10, pwp)], fc)]
        for name, per, bottom in profiles:
            add(id='S4_%s_%s' % (sid, name), model='crns', study='S4', priority=2,
                title='%s profile %s (%.3f / %.3f)' % (sid, name, per[0][2], bottom),
                soil=sid, theta=bottom, theta_profile=per, theta_bottom=bottom,
                pilot_class='crns', pilot_coord=0.5 * (pwp + fc))

    # ---------------------------------------------------------------- S5
    for th in (0.25, 0.35):
        for bwe, h in [(1.0, 0.6), (2.0, 1.0), (4.0, 2.0), (8.0, 2.5)]:
            add(id='S5_LAT_MEDIO_BR_bwe%02d_%s' % (int(bwe), tag_theta(th)), model='crns',
                study='S5', priority=3, title='LAT_MEDIO_BR BWE=%g mm (h=%g m) theta=%.2f'
                % (bwe, h, th), soil='LAT_MEDIO_BR', theta=th,
                vegetation={'bwe_mm': bwe, 'height_m': h, 'water_fraction': 0.8},
                pilot_class='crns', pilot_coord=th)
        for ms in (0.5, 1.0):
            add(id='S5_LAT_MEDIO_BR_palha%02d_%s' % (int(ms * 10), tag_theta(th)), model='crns',
                study='S5', priority=3, title='LAT_MEDIO_BR litter %g t/ha theta=%.2f'
                % (ms * 10, th), soil='LAT_MEDIO_BR', theta=th,
                litter={'dry_mass_kg_m2': ms, 'thickness_cm': 3.0, 'water_g_g': 0.2},
                pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S6
    for th, hs in [(0.30, (5.0, 10.0, 20.0, 25.0)), (0.10, (5.0, 25.0))]:
        for h in hs:
            add(id='S6_LAT_MEDIO_BR_h%02d_%s' % (int(h), tag_theta(th)), model='crns', study='S6',
                priority=3, title='LAT_MEDIO_BR air humidity %g g/m3 theta=%.2f' % (h, th),
                soil='LAT_MEDIO_BR', theta=th, air_humidity_g_m3=h,
                pilot_class='crns', pilot_coord=th)
    for th in (0.10, 0.30):
        add(id='S6_LAT_MEDIO_BR_p925_%s' % tag_theta(th), model='crns', study='S6', priority=3,
            title='LAT_MEDIO_BR 925 hPa theta=%.2f' % th, soil='LAT_MEDIO_BR', theta=th,
            pressure_hpa=925.0, pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S7
    sites = [('SITIO_BA_PIVO', 16.0, (0.0, 0.05, 0.08, 0.11, 0.14, 0.17, 0.20, 0.25, 0.30, 0.40)),
             ('SITIO_GO_ARROZ', 15.0, (0.0, 0.10, 0.15, 0.20, 0.22, 0.25, 0.29, 0.33, 0.40, 0.50))]
    for sid, humidity, ths in sites:
        s = soil_db[sid]
        P = pressure_at_altitude(s.get('altitude_m', 0.0))
        for th in ths:
            if th > tmax(sid) + 1e-9:
                continue
            add(id='S7_%s_%s' % (sid, tag_theta(th)), model='crns', study='S7', priority=3,
                title='%s (%.0f hPa, %g g/m3) theta=%.2f' % (sid, P, humidity, th), soil=sid,
                theta=th, pressure_hpa=round(P, 1), air_humidity_g_m3=humidity,
                pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- S8
    # sensitivity to the choices of the MODEL ITSELF: height of the source
    # plane, angular distribution of the source and S(alpha,beta) in the
    # soil. Base cases = S1 of the average Oxisol (500 m, p(mu)~mu, with S(a,b)).
    for th in (0.10, 0.25, 0.40):
        for h in (200.0, 1000.0):
            add(id='S8_LAT_MEDIO_BR_fonte%04dm_%s' % (int(h), tag_theta(th)), model='crns',
                study='S8', priority=2, title='LAT_MEDIO_BR source at %g m theta=%.2f' % (h, th),
                soil='LAT_MEDIO_BR', theta=th, source_height_m=h,
                sensitivity='source at %g m' % h, pilot_class='crns', pilot_coord=th)
    for th in (0.10, 0.40):
        add(id='S8_LAT_MEDIO_BR_mu3_%s' % tag_theta(th), model='crns', study='S8', priority=2,
            title='LAT_MEDIO_BR source p(mu)~mu^3 theta=%.2f' % th, soil='LAT_MEDIO_BR', theta=th,
            angular_exponent=3.0, sensitivity='more vertical source (mu^3)',
            pilot_class='crns', pilot_coord=th)
        add(id='S8_LAT_MEDIO_BR_semSab_%s' % tag_theta(th), model='crns', study='S8', priority=2,
            title='LAT_MEDIO_BR no S(a,b) in soil theta=%.2f' % th, soil='LAT_MEDIO_BR', theta=th,
            soil_sab=False, sensitivity='no S(a,b) in soil', pilot_class='crns', pilot_coord=th)

    # ---------------------------------------------------------------- C1
    for E in detector_model.energies(cfg):
        add(id='C1_E%.3e' % E, model='detector', study='C1', priority=2,
            title='detector response at %.4g MeV' % E, energy_mev=E,
            pilot_class='detector', pilot_coord=math.log10(E))

    return select_cases(cases, cfg)

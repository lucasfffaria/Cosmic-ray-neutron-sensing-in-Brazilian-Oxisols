# -*- coding: utf-8 -*-
"""
Case matrix of the regional extension (unique and stable identifiers).

VALIDATION stage (priority 0; run before everything else)
  VF_*   sampling/normalisation tests of the source (void geometry, F1 in E x mu)
  VR_*   independent replica (another seed) of an S1 base case (R0)
  VS8_*  independent replicas of the S8 variants and of their S1 bases (trends of Table S5)

CAMPAIGN
  M_*    (P1) minimal: R1, R2, R3 x 5 soils x theta (0.10/0.25/0.40; Quartzipsamment 0.05/0.10/0.25/0.35)
  EG_*   (P2) decomposition by energy group of the source (G1-G7), p(mu) ~ mu
  EA_*   (P3) the same with the angular distribution of PARMA (R2) in each group >= 0.1 MeV
  EH_*   (P3) consistency of the height of the source plane (R2 spectrum computed at 200 and 1000 m)
  ES_*   (P2 Bahia, P3 Goias) COSMIC-SWAMP sites: profile of S7 + spectrum and pressure of the site
  ESP_*  (P2) Goias site with the soil assembled from public data, with R0 and with R3, at the site pressure
  EP_*   (P3) R1 with the R0 convention (omnidirectional spectrum used as the source spectrum)

R0 is not simulated again: the original S1/S7/S8 cases are reused (read-only) after the identity test shows
that the regenerated decks are equal to the original ones.

Run identifiers are codes that also appear in the stored decks and folders; they are kept as generated for
the campaign (e.g. 'fonte' = source, 'semSab' = without S(a,b)).
"""
import copy
import os

from . import common as C
from . import public_soils as PS
from crns import studies as ST
from crns import soils as S
from crns import util


def load_original_model(with_public=True):
    """(original settings, soil database, soil-data module) - frozen physics. With with_public=True the
    database also receives the site soils assembled from public data (public_soils.py), without changing any
    original record."""
    cfg = util.load_settings(C.SETTINGS)
    soil_db, soil_data = S.load_soil_db(C.SOIL_DATA)
    if with_public:
        PS.add(soil_db)
    return cfg, soil_db, soil_data


def original_cases(cfg, soil_db, soil_data):
    """Cases of the original campaign (same function that generated the 266 cases)."""
    cfg2 = dict(cfg)
    cfg2['ACTIVE_STUDIES'] = ['S1', 'S6', 'S7', 'S8']
    cfg2['MAX_PRIORITY'] = 4
    db0 = {k: v for k, v in soil_db.items() if k not in PS.IDS}
    return {c['id']: c for c in ST.generate_cases(cfg2, db0, soil_data)}


def theta_max(soil_db, soil_data, sid):
    return ST.max_theta(sid, soil_db, soil_data)


def theta_grid(sid):
    return list(C.SPECIAL_THETAS.get(sid, C.DEFAULT_THETAS))


def generate(conf):
    """(list of cases (dicts), warnings, admissibility table, original cases)."""
    cfg, soil_db, soil_data = load_original_model()
    orig = original_cases(cfg, soil_db, soil_data)
    camp = conf['campaign']
    prec = conf['target_precision']
    seed0, seedR = int(camp['main_seed']), int(camp['replica_seed'])
    cases, warnings = [], []
    admissible = []

    def add(**k):
        k.setdefault('model', 'crns')
        k.setdefault('seed', seed0)
        k.setdefault('source_height_m', 500.0)
        cases.append(k)

    # ---------------------------------------------------------------- validation
    for spec in C.MINIMAL_SPECTRA:
        add(id='VF_%s' % spec, model='source', study='VF', priority=0, stage='validation',
            title='sampling test of source %s (J_down, 0.1 MeV-10 GeV, p(mu)~mu)' % spec,
            spectrum=spec, column='J_down', emin=0.1, emax=1.0e4, angular='mu1', fixed_nps=1000000,
            pilot_class=None)
    add(id='VF_ANG_R2_BA_G5', model='source', study='VF', priority=0, stage='validation',
        title='test of the PARMA angular distribution (R2, 10-100 MeV)', spectrum='R2_BA', shape='R1_NYC',
        column='J_down', emin=10.0, emax=100.0, angular='parma', angular_spectrum='R2_BA', fixed_nps=1000000,
        pilot_class=None)
    add(id='VF_G1_R1_NYC', model='source', study='VF', priority=0, stage='validation',
        title='source test of group G1 (1e-8 to 1e-4 MeV)', spectrum='R1_NYC', column='J_down',
        emin=1e-8, emax=1e-4, angular='mu1', fixed_nps=1000000, pilot_class=None)
    base = orig['S1_LAT_MEDIO_BR_t025']
    c = copy.deepcopy(base)
    c.update(id='VR_S1_LAT_MEDIO_BR_t025', study='VR', priority=0, stage='validation', seed=seedR,
             spectrum='R0', base_R0='S1_LAT_MEDIO_BR_t025', target=float(prec['validation_replica_S1']),
             title='independent replica (seed %d) of S1_LAT_MEDIO_BR_t025' % seedR,
             pilot_class='crns', pilot_coord=0.25)
    cases.append(c)
    for oid in ['S1_LAT_MEDIO_BR_t010', 'S1_LAT_MEDIO_BR_t040',
                'S8_LAT_MEDIO_BR_fonte0200m_t010', 'S8_LAT_MEDIO_BR_fonte0200m_t040',
                'S8_LAT_MEDIO_BR_fonte1000m_t010', 'S8_LAT_MEDIO_BR_fonte1000m_t040',
                'S8_LAT_MEDIO_BR_mu3_t010', 'S8_LAT_MEDIO_BR_mu3_t040',
                'S8_LAT_MEDIO_BR_semSab_t010', 'S8_LAT_MEDIO_BR_semSab_t040']:
        c = copy.deepcopy(orig[oid])
        nid = 'VS8_' + oid.replace('S8_LAT_MEDIO_BR_', '').replace('S1_LAT_MEDIO_BR_', 'base_')
        c.update(id=nid, study='VS8', priority=0, stage='validation', seed=seedR, spectrum='R0',
                 base_R0=oid, target=float(prec['validation_trends_S8']),
                 title='independent replica of %s' % oid, pilot_class='crns',
                 pilot_coord=c.get('theta', 0.25))
        cases.append(c)

    # ---------------------------------------------------------------- minimal campaign
    for sid in C.SOILS:
        tmax = theta_max(soil_db, soil_data, sid)
        for th in theta_grid(sid):
            ok = th <= tmax + 1e-9
            admissible.append(dict(soil=sid, theta=th, theta_max=round(tmax, 4), admissible=ok))
            if not ok:
                warnings.append('%s: theta %.2f > theta_max %.3f (porosity) - case omitted' % (sid, th, tmax))
                continue
            oid = 'S1_%s_%s' % (sid, C.tag_theta(th))
            if oid not in orig:
                warnings.append('%s does not exist in the original campaign (R0 without a pair)' % oid)
            for spec in C.MINIMAL_SPECTRA:
                c = copy.deepcopy(orig.get(oid) or dict(model='crns', soil=sid, theta=th))
                c.update(id='M_%s_%s_%s' % (spec, sid, C.tag_theta(th)), study='M', priority=1,
                         stage='campaign', spectrum=spec, column='J_down', emin=0.1, emax=1.0e4,
                         angular='mu1', base_R0=oid, target=float(prec['minimal']), seed=seed0,
                         title='%s %s theta=%.2f' % (spec, sid, th), pilot_class='crns', pilot_coord=th)
                cases.append(c)
            # ------------------------------------------------ decomposition by group
            for g, a, b in C.ENERGY_GROUPS:
                c = copy.deepcopy(orig.get(oid) or dict(model='crns', soil=sid, theta=th))
                c.update(id='EG_%s_%s_%s' % (g, sid, C.tag_theta(th)), study='EG', priority=2,
                         stage='campaign', spectrum='R1_NYC', shape='R1_NYC', column='J_down',
                         emin=a, emax=b, energy_group=g, angular='mu1', base_R0=oid,
                         target=float(prec['energy_groups'][g]), seed=seed0,
                         title='group %s (%.0e-%.0e MeV) %s theta=%.2f' % (g, a, b, sid, th),
                         pilot_class='crns_%s' % g, pilot_coord=th)
                cases.append(c)
            # ------------------------------------------------ PARMA angular distribution (2 soils)
            if sid in ('REF_SILICA', 'LAT_MEDIO_BR'):
                for g, a, b in C.ENERGY_GROUPS:
                    if a < 0.1:
                        continue
                    c = copy.deepcopy(orig.get(oid))
                    c.update(id='EA_%s_%s_%s' % (g, sid, C.tag_theta(th)), study='EA', priority=3,
                             stage='campaign', spectrum='R1_NYC', shape='R1_NYC', column='J_down',
                             emin=a, emax=b, energy_group=g, angular='parma', angular_spectrum='R2_BA',
                             base_R0=oid, target=float(prec['energy_groups'][g]), seed=seed0,
                             title='group %s with the PARMA angular distribution (R2) %s theta=%.2f' % (g, sid, th),
                             pilot_class='crns_%s' % g, pilot_coord=th)
                    cases.append(c)
                # R0 convention applied to R1 (omnidirectional spectrum)
                c = copy.deepcopy(orig.get(oid))
                c.update(id='EP_R1PHI_%s_%s' % (sid, C.tag_theta(th)), study='EP', priority=3,
                         stage='campaign', spectrum='R1_NYC', column='phi', emin=0.1, emax=1.0e4,
                         angular='mu1', base_R0=oid, target=float(prec['extended']), seed=seed0,
                         title='R1 with the omnidirectional spectrum (R0 convention) %s theta=%.2f' % (sid, th),
                         pilot_class='crns', pilot_coord=th)
                cases.append(c)
    # ---------------------------------------------------------------- height of the source plane
    for h, spec in ((200.0, 'X_BA_plane200m'), (1000.0, 'X_BA_plane1000m')):
        for th in (0.10, 0.40):
            oid = 'S1_LAT_MEDIO_BR_%s' % C.tag_theta(th)
            c = copy.deepcopy(orig[oid])
            c.update(id='EH_H%04d_LAT_MEDIO_BR_%s' % (int(h), C.tag_theta(th)), study='EH', priority=3,
                     stage='campaign', spectrum=spec, column='J_down', emin=0.1, emax=1.0e4,
                     angular='mu1', source_height_m=h, base_R0=oid, target=float(prec['extended']),
                     seed=seed0, title='R2 computed and emitted at %g m, LAT_MEDIO_BR theta=%.2f' % (h, th),
                     pilot_class='crns', pilot_coord=th)
            cases.append(c)
    # ---------------------------------------------------------------- COSMIC-SWAMP sites
    # ES: profile of the original S7 + spectrum and pressure of the site (SRTM altitude). Bahia (profile
    # consistent with the public data of the region) is in the standard campaign; Goias with the assumed
    # profile of S7 stays in the extended one, because better public data exist (ESP below).
    sites = C.read_json(os.path.join(C.FOLDERS['data'], 'sites_epochs.json'), {})['sites']
    site_target = float(prec.get('sites', prec['minimal']))
    for sid, spec, sk, hum, ths, prio in (
            ('SITIO_BA_PIVO', 'R2_BA', 'BA', 16.0, (0.08, 0.11, 0.14, 0.17, 0.20), 2),
            ('SITIO_GO_ARROZ', 'R3_GO', 'GO', 15.0, (0.20, 0.22, 0.25, 0.29, 0.33), 3)):
        P = ST.pressure_at_altitude(sites[sk]['altitude_m'])
        for th in ths:
            oid = 'S7_%s_%s' % (sid, C.tag_theta(th))
            c = copy.deepcopy(orig[oid])
            c.update(id='ES_%s_%s_%s' % (spec, sid, C.tag_theta(th)), study='ES', priority=prio,
                     stage='campaign', spectrum=spec, column='J_down', emin=0.1, emax=1.0e4, angular='mu1',
                     pressure_hpa=round(P, 1), air_humidity_g_m3=hum, base_R0=oid,
                     target=site_target if prio <= 2 else float(prec['extended']), seed=seed0,
                     title='%s with %s at %.1f hPa (SRTM altitude), theta=%.2f' % (sid, spec, P, th),
                     pilot_class='crns', pilot_coord=th)
            cases.append(c)
    # ESP: soil of the Goias site assembled from public data (public_soils.py), with the original source (R0,
    # like S7) and with the spectrum of the site (R3), both at the site pressure. There is no paired original
    # case; the R0/R3 pair isolates the effect of the spectrum on this soil.
    P = ST.pressure_at_altitude(sites['GO']['altitude_m'])
    tmax_pub = theta_max(soil_db, soil_data, 'SITIO_GO_PUB')
    for th in (0.15, 0.22, 0.28, 0.34, 0.40):
        ok = th <= tmax_pub + 1e-9
        admissible.append(dict(soil='SITIO_GO_PUB', theta=th, theta_max=round(tmax_pub, 4), admissible=ok))
        if not ok:
            warnings.append('SITIO_GO_PUB: theta %.2f > theta_max %.3f (porosity) - case omitted' % (th, tmax_pub))
            continue
        for spec in ('R0', 'R3_GO'):
            c = dict(model='crns', soil='SITIO_GO_PUB', theta=th, pressure_hpa=round(P, 1), air_humidity_g_m3=15.0,
                     id='ESP_%s_SITIO_GO_PUB_%s' % (spec, C.tag_theta(th)), study='ESP', priority=2,
                     stage='campaign', spectrum=spec, angular='mu1', base_R0=None,
                     pair_R0='ESP_R0_SITIO_GO_PUB_%s' % C.tag_theta(th), target=site_target, seed=seed0,
                     title='SITIO_GO_PUB (public data) with %s at %.1f hPa, theta=%.2f' % (spec, P, th),
                     pilot_class='crns', pilot_coord=th)
            if spec != 'R0':
                c.update(column='J_down', emin=0.1, emax=1.0e4)
            cases.append(c)
    pmax = int(camp.get('max_priority', 2))
    cases = [c for c in cases if c['priority'] <= pmax or c['stage'] == 'validation']
    ids = [c['id'] for c in cases]
    if len(ids) != len(set(ids)):
        raise ValueError('repeated case identifiers')
    for c in cases:
        if c['id'] in orig:
            raise ValueError('name conflict with the original campaign: %s' % c['id'])
    return cases, warnings, admissible, orig

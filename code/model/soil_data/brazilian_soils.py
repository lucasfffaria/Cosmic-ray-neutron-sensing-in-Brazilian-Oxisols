# -*- coding: utf-8 -*-
"""
SOIL DATABASE used in the simulations.

Units: texture, minerals, oxides and organic carbon (OC) in g/kg of dry soil
(105 C); densities in g/cm3; water contents in m3/m3; traces in mg/kg (ppm).

Kinds of record ("kind"):
  'mineralogy'       -> minerals given (kaolinite, gibbsite, goethite,
                        hematite...). Quartz = remainder (by difference).
  'sulfuric_attack'  -> SiO2, Al2O3, Fe2O3, TiO2, P2O5 of the sulfuric attack;
                        mineralogy estimated with the allocation method of
                        Resende, Bahia Filho & Braga (1987) (eqs. 1-3 of
                        Ottoni et al., 2024). Quartz = remainder.
  'texture'          -> texture only: the clay receives a "mineralogical
                        profile" (mass fractions of the clay, see CLAY_PROFILES).
  'reference'        -> reference soils of the literature (Koehli, Desilets).
  'water'            -> water half-space (normalization of Franz et al. 2013).

Water-content fields (m3/m3): theta_s (saturation/porosity), fc10 (field
capacity at -10 kPa), fc33 (-33 kPa), pwp (wilting point, -1500 kPa).

'assumptions' lists everything that did NOT come from a measurement and must
be replaced by real data when available (mainly the COSMIC-SWAMP sites).

The identifiers (id) are codes that also appear in the run identifiers and
in the title card of the stored MCNP decks, so they are kept as generated
(LAT_MEDIO_BR = average Brazilian Oxisol, ARGISSOLO = Ultisol, NEOSSOLO_QUARTZ
= Quartzipsamment, SITIO = site, AGUA = water, EUA = US). Soil class names of
the Brazilian classification (SiBCS) are given in Portuguese, as published.
"""

# Mineralogical profiles of the clay fraction (mass fraction of the clay).
# 'goethite' here is the mass of FeOOH; 'hematite' the mass of Fe2O3.
CLAY_PROFILES = {
    # means of 96 Bw horizons (Ottoni et al., 2024): Ct 40 %, Gb 16 %,
    # Hm+Gt 12 % of the soil (Hm:Gt = 1:1 assumed) -> normalized to the clay
    'average_oxisol': {'kaolinite': 0.582, 'gibbsite': 0.233,
                       'hematite': 0.087, 'goethite': 0.098},
    # Ultisols: kaolinitic clay with goethite and little mica (assumption)
    'ultisol': {'kaolinite': 0.80, 'goethite': 0.10, 'hematite': 0.03,
                'muscovite': 0.05, 'gibbsite': 0.02},
    # sandy soils (Quartzipsamment): kaolinite + goethite
    'sand': {'kaolinite': 0.85, 'goethite': 0.15},
    # medium-texture Oxisols on Urucuia sandstones (western Bahia):
    # kaolinite + gibbsite (cf. soil 4 of Ferreira et al., 1999) - assumption
    'urucuia_oxisol': {'kaolinite': 0.55, 'gibbsite': 0.30,
                       'goethite': 0.12, 'hematite': 0.03},
}

# Values assumed when there is no measurement (mg/kg). B, Gd and Sm are strong
# absorbers of thermal neutrons; so is Cl. Typical values of non-saline
# tropical soils (order of magnitude; REPLACE when an analysis is available).
DEFAULT_TRACES = {'B': 15.0, 'Gd': 3.0, 'Sm': 3.0, 'Li': 10.0, 'Cl': 30.0}
DEFAULT_MNO_G_KG = 0.5

SOILS = [
    # ------------------------------------------------------------------
    # Pessoa (2020) - ESALQ/USP thesis: 4 Bw horizons under native forest.
    # Minerals in g/kg of soil. In the thesis goethite is given as "Fe2O3
    # equivalent" (Gt + Hm = DCB Fe2O3) -> converted to FeOOH (x1.1128).
    # TiO2 was not analysed -> assumed value (ilmenite).
    # ------------------------------------------------------------------
    dict(id='P1_LAdx_BA', group='oxisol',
         name='Latossolo Amarelo Distrocoeso típico (Bw1, 38-72 cm)',
         sibcs='LAdx', source='Pessoa (2020), profile P1',
         location='Cruz das Almas, BA (Coastal Tablelands)',
         lat=-12.6569, lon=-39.0859, kind='mineralogy',
         clay=295.03, silt=15.76, sand=689.21,
         minerals={'kaolinite': 231.89, 'gibbsite': 0.0,
                   'goethite_fe2o3eq': 46.68, 'hematite': 1.67},
         TiO2=10.0, OC=2.30, rho_bd=1.68, rho_s=2.73,
         theta_s=0.386, fc10=0.205, fc33=0.178, pwp=0.155,
         assumptions=['TiO2 = 10 g/kg (not analysed)',
                      'traces (B, Gd, Sm, Li, Cl) and MnO assumed',
                      'fc33 computed from the van Genuchten curve of the thesis']),
    dict(id='P2_LVdf_SP', group='oxisol',
         name='Latossolo Vermelho Distroférrico típico (Bw, 110 cm)',
         sibcs='LVdf', source='Pessoa (2020), profile P2',
         location='Miguelópolis, SP', lat=-20.2218, lon=-48.0279,
         kind='mineralogy', clay=674.74, silt=159.01, sand=166.24,
         minerals={'kaolinite': 227.20, 'gibbsite': 285.56,
                   'goethite_fe2o3eq': 70.20, 'hematite': 120.58},
         TiO2=40.0, MnO=2.0, OC=9.71, rho_bd=1.03, rho_s=3.05,
         theta_s=0.665, fc10=0.362, fc33=0.298, pwp=0.265,
         assumptions=['TiO2 = 40 g/kg (typical of ferric LV on basalt)',
                      'MnO = 2 g/kg assumed', 'traces assumed',
                      'sum of the minerals > clay in the thesis (inconsistency '
                      'of the source; published values kept)']),
    dict(id='P3_LVwf_SP', group='oxisol',
         name='Latossolo Vermelho Acriférrico típico (Bw, 80+ cm)',
         sibcs='LVwf', source='Pessoa (2020), profile P3',
         location='Luís Antônio, SP', lat=-21.4731, lon=-47.8972,
         kind='mineralogy', clay=727.49, silt=167.69, sand=104.82,
         minerals={'kaolinite': 370.37, 'gibbsite': 209.02,
                   'goethite_fe2o3eq': 51.48, 'hematite': 132.52},
         TiO2=40.0, MnO=2.0, OC=7.10, rho_bd=0.98, rho_s=3.04,
         theta_s=0.681, fc10=0.364, fc33=0.335, pwp=0.274,
         assumptions=['TiO2 = 40 g/kg', 'MnO = 2 g/kg', 'traces assumed']),
    dict(id='P4_LBd_PR', group='oxisol',
         name='Latossolo Bruno Distrófico típico (Bw1, 135-170 cm)',
         sibcs='LBd', source='Pessoa (2020), profile P4',
         location='Ponta Grossa, PR', lat=-25.1483, lon=-50.1517,
         kind='mineralogy', clay=768.65, silt=183.10, sand=48.25,
         minerals={'kaolinite': 218.43, 'gibbsite': 169.99,
                   'goethite_fe2o3eq': 72.68, 'hematite': 50.16},
         hiv_by_difference=True,  # HIV (hydroxy-Al interlayered vermiculite) = clay - minerals
         TiO2=15.0, OC=16.96, rho_bd=0.89, rho_s=2.59,
         theta_s=0.657, fc10=0.397, fc33=0.371, pwp=0.377,
         assumptions=['HIV by difference clay - minerals '
                      '(pseudo-mineral 70 % pyrophyllite + 30 % gibbsite)',
                      'TiO2 = 15 g/kg', 'traces assumed']),
    # ------------------------------------------------------------------
    # Ferreira, Fernandes & Curi (1999), RBCS 23:507: 7 Bw horizons of MG/ES
    # with sulfuric attack (their Table 2) and Hm/(Hm+Gt) ratio of the clay
    # (their Table 3). No bulk density or retention -> density assumed from
    # the structure and retention estimated from the clay content.
    # ------------------------------------------------------------------
    dict(id='F1_LEd_MG', group='oxisol', name='Latossolo Vermelho-Escuro distrófico, very clayey (Bw)',
         sibcs='LVd (formerly LEd)', source='Ferreira et al. (1999), soil 1',
         location='Sacramento, MG (Canastra Group)', kind='sulfuric_attack',
         clay=640, silt=280, sand=80,
         oxides={'SiO2': 139, 'Al2O3': 388, 'Fe2O3': 148, 'TiO2': 16, 'P2O5': 1},
         hm_ratio=12 / (12 + 135), OC=8.0, rho_bd=1.10,
         structure='very fine subangular blocky',
         assumptions=['rho_bd = 1.10 (assumed: blocky structure)',
                      'OC = 8 g/kg (assumed)', 'retention estimated from the clay content',
                      'traces and MnO assumed']),
    dict(id='F2_LRd_MG', group='oxisol', name='Latossolo Roxo distrófico, clayey (Bw)',
         sibcs='LVdf (formerly LR)', source='Ferreira et al. (1999), soil 2',
         location='Patos de Minas, MG (Mata da Corda Formation)', kind='sulfuric_attack',
         clay=540, silt=360, sand=100,
         oxides={'SiO2': 69, 'Al2O3': 278, 'Fe2O3': 303, 'TiO2': 35, 'P2O5': 4},
         hm_ratio=158 / (158 + 34), OC=8.0, rho_bd=1.00, MnO=2.0,
         structure='very fine granular',
         assumptions=['rho_bd = 1.00 (assumed: granular structure)',
                      'OC = 8 g/kg', 'retention estimated from the clay content', 'traces assumed']),
    dict(id='F3_LEd_MG', group='oxisol', name='Latossolo Vermelho-Escuro distrófico, clayey (Bw)',
         sibcs='LVd (formerly LEd)', source='Ferreira et al. (1999), soil 3',
         location='Rio Paranaíba, MG (Bambuí Group)', kind='sulfuric_attack',
         clay=590, silt=380, sand=30,
         oxides={'SiO2': 81, 'Al2O3': 387, 'Fe2O3': 173, 'TiO2': 10, 'P2O5': 1},
         hm_ratio=50 / (50 + 92), OC=8.0, rho_bd=1.00,
         structure='very fine granular',
         assumptions=['rho_bd = 1.00 (assumed)', 'OC = 8 g/kg',
                      'retention estimated from the clay content', 'traces assumed']),
    dict(id='F4_LVd_MG', group='oxisol', name='Latossolo Vermelho-Amarelo distrófico, clayey (Bw) - Urucuia',
         sibcs='LVAd', source='Ferreira et al. (1999), soil 4',
         location='São Gotardo, MG (Urucuia Formation)', kind='sulfuric_attack',
         clay=510, silt=160, sand=330,
         oxides={'SiO2': 51, 'Al2O3': 323, 'Fe2O3': 46, 'TiO2': 32, 'P2O5': 1},
         hm_ratio=0.0, OC=8.0, rho_bd=1.10, structure='fine subangular blocky',
         assumptions=['rho_bd = 1.10 (assumed)', 'OC = 8 g/kg',
                      'retention estimated from the clay content', 'traces assumed']),
    dict(id='F5_LAa_ES', group='oxisol', name='Latossolo Amarelo álico, clayey (Bw) - Barreiras',
         sibcs='LAd', source='Ferreira et al. (1999), soil 5',
         location='Marataízes, ES (Barreiras Group)', kind='sulfuric_attack',
         clay=500, silt=30, sand=470,
         oxides={'SiO2': 204, 'Al2O3': 161, 'Fe2O3': 43, 'TiO2': 11, 'P2O5': 0},
         hm_ratio=0.0, OC=6.0, rho_bd=1.40, structure='blocky (cohesive)',
         assumptions=['rho_bd = 1.40 (assumed: cohesive horizon)', 'OC = 6 g/kg',
                      'retention estimated from the clay content', 'traces assumed']),
    dict(id='F6_LEd_MG', group='oxisol', name='Latossolo Vermelho-Escuro distrófico, very clayey (Bw)',
         sibcs='LVd (formerly LEd)', source='Ferreira et al. (1999), soil 6',
         location='Lavras, MG (granite-gneiss)', kind='sulfuric_attack',
         clay=780, silt=100, sand=120,
         oxides={'SiO2': 210, 'Al2O3': 326, 'Fe2O3': 132, 'TiO2': 16, 'P2O5': 1},
         hm_ratio=46 / (46 + 77), OC=8.0, rho_bd=1.00, structure='very fine granular',
         assumptions=['rho_bd = 1.00 (assumed)', 'OC = 8 g/kg',
                      'retention estimated from the clay content', 'traces assumed']),
    dict(id='F7_LUd_MG', group='oxisol', name='Latossolo Una distrófico, very clayey (Bw)',
         sibcs='LVAd (formerly LU)', source='Ferreira et al. (1999), soil 7',
         location='Viçosa, MG (granite-gneiss)', kind='sulfuric_attack',
         clay=630, silt=80, sand=290,
         oxides={'SiO2': 218, 'Al2O3': 216, 'Fe2O3': 134, 'TiO2': 18, 'P2O5': 1},
         hm_ratio=13 / (13 + 93), OC=8.0, rho_bd=1.20, structure='fine subangular blocky',
         assumptions=['rho_bd = 1.20 (assumed)', 'OC = 8 g/kg',
                      'retention estimated from the clay content', 'traces assumed']),
    # ------------------------------------------------------------------
    # National means
    # ------------------------------------------------------------------
    dict(id='LAT_MEDIO_BR', group='oxisol',
         name='Average Brazilian Oxisol (mean of 96 Bw horizons)',
         sibcs='Latossolos (mean)', source='Ottoni et al. (2024), SGB, Table 1',
         location='Brazil (13 states)', kind='mineralogy',
         clay=600, silt=120, sand=280,
         minerals={'kaolinite': 400.0, 'gibbsite': 160.0,
                   'goethite_fe2o3eq': 60.0, 'hematite': 60.0},
         TiO2=15.0, OC=4.9, rho_bd=1.19,
         theta_s=0.56, fc10=0.30, fc33=0.27, pwp=0.24,
         assumptions=['Hm:Gt = 1:1 (the source gives Hm+Gt = 12 %)', 'TiO2 = 15 g/kg',
                      'sand adjusted to close 1000 g/kg', 'traces assumed']),
    dict(id='FERRALSOL_HYBRAS', group='oxisol',
         name='Mean Ferralsol of HYBRAS (n = 355 samples)',
         sibcs='Latossolos (HYBRAS mean)', source='Ottoni et al. (2018), Table 3',
         location='Brazil', kind='texture', clay_profile='average_oxisol',
         clay=502, silt=135, sand=363, OC=11.8,  # OM 20.4 g/kg / 1.724
         rho_bd=1.29, theta_s=0.537, fc10=0.340, fc33=0.314, pwp=0.243,
         assumptions=['clay mineralogy = mean profile of Ottoni et al. (2024)',
                      'OC = OM/1.724 (OM = 2.04 %)', 'fc10 interpolated (6 and 33 kPa)',
                      'TiO2 and traces assumed']),
    dict(id='ARGISSOLO_HYBRAS', group='ultisol',
         name='Mean Argissolo (Acrisol) of HYBRAS (n = 209)',
         sibcs='Argissolos (mean)', source='Ottoni et al. (2018), Table 3',
         location='Brazil', kind='texture', clay_profile='ultisol',
         clay=300, silt=146, sand=554, OC=11.3, rho_bd=1.50,
         theta_s=0.422, fc10=0.272, fc33=0.212, pwp=0.175,
         assumptions=['clay mineralogy assumed (kaolinitic)',
                      'OC = OM/1.724', 'fc10 interpolated', 'traces assumed']),
    dict(id='NEOSSOLO_QUARTZ', group='sand',
         name='Neossolo Quartzarênico / sand (Sand class of HYBRAS, n = 27)',
         sibcs='RQ (proxy)', source='Ottoni et al. (2018), Table 3 (Sand)',
         location='Brazil', kind='texture', clay_profile='sand',
         clay=44, silt=28, sand=928, OC=10.2, rho_bd=1.59,
         theta_s=0.40, fc10=0.10, fc33=0.08, pwp=0.05,
         assumptions=['clay mineralogy assumed', 'OC = OM/1.724',
                      'fc10 interpolated', 'traces assumed']),
    # ------------------------------------------------------------------
    # COSMIC-SWAMP sites (2023). There is NO published characterization of
    # the soil -> TYPICAL profiles of the region, flagged as assumptions.
    # Replace with real data (sulfuric attack, bulk density, OC, retention,
    # structural water).
    # ------------------------------------------------------------------
    dict(id='SITIO_BA_PIVO', group='site',
         name='COSMIC-SWAMP site, Bahia (centre pivot) - Latossolo Vermelho-Amarelo, medium texture (ASSUMPTION)',
         sibcs='LVAd (assumed)', source='typical profile of western Bahia (assumption)',
         location='Western Bahia (lat -12.19 to -12.25; lon -45.40 to -45.60)',
         lat=-12.22, lon=-45.50, altitude_m=760.0, kind='texture',
         clay_profile='urucuia_oxisol', clay=180, silt=40, sand=780,
         TiO2=8.0, OC=6.0, rho_bd=1.45, theta_s=0.43, fc10=0.17, fc33=0.13, pwp=0.08,
         assumptions=['the WHOLE profile is an assumption (no published data of the site)']),
    dict(id='SITIO_GO_ARROZ', group='site',
         name='COSMIC-SWAMP site, Goiás (rain-fed rice) - Latossolo Vermelho distroférrico, clayey (ASSUMPTION)',
         sibcs='LVdf (assumed)', source='typical profile of Santo Antônio de Goiás (assumption)',
         location='Santo Antônio de Goiás, GO (lat -16.50; lon -49.29)',
         lat=-16.497, lon=-49.295, altitude_m=820.0, kind='mineralogy',
         clay=550, silt=150, sand=300,
         minerals={'kaolinite': 300.0, 'gibbsite': 180.0,
                   'goethite_fe2o3eq': 50.0, 'hematite': 110.0},
         TiO2=30.0, MnO=1.5, OC=15.0, rho_bd=1.15,
         theta_s=0.58, fc10=0.33, fc33=0.29, pwp=0.22,
         assumptions=['the WHOLE profile is an assumption (no published data of the site)']),
    # ------------------------------------------------------------------
    # References for the VALIDATION of the model
    # ------------------------------------------------------------------
    dict(id='REF_KOHLI', group='reference',
         name='Reference soil of Koehli et al. (2021): 75 % vol SiO2 + 25 % vol Al2O3',
         sibcs='-', source='Koehli et al. (2021), Front. Water',
         kind='reference', components={'SiO2': 0.695, 'Al2O3': 0.305},
         OC=0.0, rho_bd=1.43, rho_s=2.86, theta_s=0.50, no_traces=True,
         assumptions=['mass fractions from the volume fractions and rho = 2.86']),
    dict(id='REF_SILICA', group='reference',
         name='Pure silica matrix (Desilets et al., 2010; pure sand of Franz et al., 2013)',
         sibcs='-', source='Desilets et al. (2010); Franz et al. (2013)',
         kind='reference', components={'SiO2': 1.0}, OC=0.0, rho_bd=1.40,
         rho_s=2.65, theta_s=0.47, no_traces=True, assumptions=[]),
    dict(id='AGUA', group='reference',
         name='Water half-space (Ns normalization of Franz et al., 2013)',
         sibcs='-', source='Franz et al. (2013)', kind='water', OC=0.0,
         rho_bd=0.0, rho_s=1.0, theta_s=1.0, assumptions=[]),
]


# Simple pedotransfer used ONLY when the soil has no measured retention
# (Ferreira et al. 1999). Calibrated on the means of Ottoni et al. (2024) and
# HYBRAS: PWP ~ 0.035 + 0.35*clay; AW10 ~ 0.08 (Oxisols).
def estimated_retention(clay_g_kg, group='oxisol'):
    a = clay_g_kg / 1000.0
    pwp = 0.035 + 0.35 * a
    ad = 0.08 if group == 'oxisol' else 0.10
    return {'pwp': round(pwp, 3), 'fc33': round(pwp + 0.03, 3),
            'fc10': round(pwp + ad, 3)}

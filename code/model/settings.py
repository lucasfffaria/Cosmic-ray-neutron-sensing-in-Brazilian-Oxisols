# -*- coding: utf-8 -*-
"""
PHYSICS SETTINGS of the MCNP models of the article (values used in the campaign).

Loaded as a dictionary by crns.util.load_settings(). Only what defines the
simulated physics is set here: geometry, atmosphere, source, tallies,
detector, photon test and the retention convention of the profile cases.
Nothing here depends on the computer on which the simulations are run.
"""

# =============================================================================
# 1. Campaign
# =============================================================================
# Studies of the article (see crns/studies.py and Table S1):
#  T0 photon test | S0 validation (US soils, water) | S1 N(theta) curves
#  S2 structural water | S3 Fe and traces | S4 water-content profiles
#  S5 vegetation and litter | S6 atmosphere | S7 COSMIC-SWAMP sites
#  S8 model sensitivity (source, S(a,b)) | C1 detector response
ACTIVE_STUDIES = ['T0', 'S0', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'C1']
MAX_PRIORITY = 4                # cases with priority <= this value

# Common seed (correlated sampling: differences between cases are less
# noisy). Change it to generate an independent replica.
SEED = 19073486328125

# =============================================================================
# 2. Model A - CRNS (laterally infinite geometry)
# =============================================================================
CRNS_GEOMETRY = dict(
    box_side_cm=10000.0,        # box with reflecting lateral faces
    # boundaries of the soil layers (cm, from the surface)
    depths_cm=[1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 23, 26,
               30, 35, 40, 45, 50, 60, 70, 80, 100, 125, 150, 200,
               300],
)
ATMOSPHERE = dict(
    pressure_hpa=1013.25,       # sea level (the site cases use the local pressure)
    temperature_C=25.0,
    scale_height_m=8500.0,      # air density ~ exp(-z/8.5 km)
    humidity_g_m3=15.0,         # absolute humidity near the ground (tropical)
    humidity_profile='exponential',
    humidity_scale_m=2300.0,
    top_m=1000.0,               # top of the simulated air
    boundaries_m=[0.5, 1, 2, 5, 10, 20, 50, 100, 200, 300, 400, 500, 600,
                  800, 1000],
)
SOURCE = dict(
    height_m=500.0,             # source plane (neutrons going down)
    angular_exponent=1.0,       # p(mu) ~ mu^1 -> isotropic incident flux
    emin_mev=0.1,               # below this the spectrum is produced by the transport
    emax_mev=1.0e4,             # 10 GeV
    bins_per_decade=20,
    spectrum_file='',           # optional CSV (EXPACS/PARMA): E_MeV, phi
)
CRNS_TALLIES = dict(
    detector_heights_m=[1.5, 3.0],
    detector_thickness_cm=50.0,
    bins_per_decade=10,         # fine spectrum (folded with the response)
    cf_thresholds_cm=[1, 2, 3, 5, 8, 10, 12, 14, 16, 18, 20, 23, 26, 30, 35,
                      40, 45, 50, 60, 70, 80, 100, 150],
)
PHYSICS = dict(
    sab_water_in_soil=True,     # S(alpha,beta) of water for the H of the soil
    physics_models=True,        # MPHYS ON: models (CEM/LAQGSM) above the tables
)

# =============================================================================
# 3. Model C - detector response (moderated proportional counter)
# =============================================================================
DETECTOR = dict(
    # 'BF3' (CRS1000/B, reference sensor of COSMIC-SWAMP) or 'He3'.
    gas='BF3',
    b10_enrichment=0.96,        # atom fraction of B-10 in the boron (BF3)
    pressure_atm=0.66,          # ~500 Torr (ASSUMPTION)
    tube_radius_cm=2.54,        # 2" tube (ASSUMPTION)
    active_length_cm=30.0,      # (ASSUMPTION)
    al_wall_cm=0.08,
    moderator_cm=2.5,           # HDPE around the tube
    hdpe_density=0.95,
    cadmium_cm=0.0,             # 0 = no Cd; 0.05 = external Cd sheet
    energies_per_decade=3,
    emin_mev=1.0e-9,
    emax_mev=20.0,
)

# =============================================================================
# 4. Model D - photon test (transmission; checks materials + libraries)
# =============================================================================
GAMMA = dict(
    energy_mev=0.662,           # Cs-137
    thickness_cm=10.0,
    source_distance_cm=30.0,    # source -> face of the sample
    detector_distance_cm=30.0,  # opposite face -> point detector
    tolerance=0.02,             # accepted |MCNP / Beer-Lambert - 1|
)

# =============================================================================
# 5. Agronomic conventions (irrigation management)
# =============================================================================
AGRONOMY = dict(
    # sensor count rates over dry soil (N0, counts per hour) for the counting
    # times. CRS1000/B ~ 1000-3000 cph at sea level at mid latitudes; lower
    # in Brazil (high cutoff rigidity).
    N0_cph=[500.0, 1000.0, 2000.0],
    bn_sensor_fraction=0.52,    # BN prototypes of COSMIC-SWAMP: 48-56 %
    depletion_fraction=0.5,     # irrigate when 50 % of the available water is used
    field_capacity='fc10',      # 'fc10' (-10 kPa, Oxisols) or 'fc33' (-33 kPa)
    k_sigma=2.0,                # separate FC from the threshold at 2 sigma
    energy_window='epithermal', # 'epithermal', 'THL', 'Franz' or 'drf'
)

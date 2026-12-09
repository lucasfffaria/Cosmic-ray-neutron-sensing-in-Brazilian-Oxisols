"""crns - scientific library of the article (Python standard library only).

  constants, minerals, soils   soil composition engine (mineralogy -> elemental composition, structural water)
  xsdir                        choice of the cross-section tables
  source                       cosmic-ray neutron source (Gordon et al., 2004 / JEDEC JESD89A)
  mcnp_writer                  writer and checker of MCNP inputs
  crns_model                   Model A: CRNS in a laterally infinite geometry
  detector_model               Model C: response function of the moderated detector
  gamma_model                  Model D: photon transmission test
  studies                      simulation matrix of the campaign (T0, S0-S8, C1)
  mctal                        reader of the MCTAL and OUTP files
  analysis                     tally extraction, calibration functions and campaign tables
  util                         settings, JSON/CSV files and numerical helpers

The library builds the decks and reads the results; it does not run MCNP.
"""

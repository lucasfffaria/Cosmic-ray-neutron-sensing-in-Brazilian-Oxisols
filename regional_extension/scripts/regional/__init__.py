# -*- coding: utf-8 -*-
"""A1_CRNS_REGIONAL: regional extension (incident neutron field) of the A1 study.

The physics of the MCNP model (geometry, materials, tallies) comes from the model
library of the article (../../code/model). This package only replaces the SOURCE
(energy spectrum and, in the extended cases, the angular distribution) and holds
the case matrix, the validation tests and the analysis of the regional runs.
"""
# 1.2.0: ratio N_k/N_R0 interpolated by a polynomial of degree up to 2 (the straight line is kept only as a
#        summary); D86 of the neutrons that touched the soil (definition of the manuscript)
# 1.1.1: portable analysis; 1.1.0: no time limit (version that made the 191 runs)
VERSION = '1.2.0'

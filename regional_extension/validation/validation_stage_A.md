# Automatic validation - validation_stage_A

| code | test | status | critical | detail |
|---|---|---|---|---|
| A1 | frozen code (crns/) | passed | yes | 26 files identical to the original pipeline (SHA-256) |
| A2 | identity of the R0 decks | passed | yes | 29/29 decks regenerated with the same physics hash as the original (mcnp_simulations/run_state.json), tables "default (.00c, lwtr.20t)"; identical text (except NPS/CTME) in 29/29 decks compared line by line |
| A3 | only the source changes | passed | yes | 160 regional decks differ from the corresponding R0 deck only in SI4/SP4 (energy spectrum of the source) and in the comments |
| A4 | materials | passed | yes | 26 soil-theta combinations; fractions sum to 1; wet density = rho_b + theta; material cards identical to the originals in 53 decks compared (materials/materials_summary.csv) |
| A5 | tables in the xsdir | not verifiable | no | xsdir not read; 47 ZAIDs and lwtr.20t will be checked by MCNP (ix) |
| A6 | admissible theta | passed | no | all 21 soil-theta combinations within the porosity (theta_max: F4_LVd_MG 0.573, LAT_MEDIO_BR 0.560, NEOSSOLO_QUARTZ 0.396, P2_LVdf_SP 0.662, REF_SILICA 0.470, SITIO_GO_PUB 0.538) |
| A7 | PARMA spectra | passed | yes | 42 spectra with the same hash as recorded; phi_down + phi_up = phi and J_down <= phi_down at all energies (PARMA 4.10 (Sato, 2015, PLoS ONE 10: e0144679; Sato, 2016, P) |
| A8 | deck syntax (lint) | passed | yes | 191 decks: <= 80 columns, ASCII, cross-references and bins checked |
| A9 | reanalysis of the original MCTAL files | passed | yes | 29 cases: N_epi, N_THL and N_drf (DRF: MCTAL C1 of the original campaign) equal to the published values (tol. 0.2%) and D86 within rounding |

**No critical failure.**

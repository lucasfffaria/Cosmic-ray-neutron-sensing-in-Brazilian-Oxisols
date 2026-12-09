# Automatic validation - validation_stage_B

| code | test | status | critical | detail |
|---|---|---|---|---|
| B1 | mcnp6 ix | passed | yes | 11 structural variants accepted by MCNP (VF_ANG_R2_BA_G5, VF_G1_R1_NYC, VR_S1_LAT_MEDIO_BR_t025, VS8_base_t010, VS8_fonte0200m_t010, VS8_mu3_t010, VS8_semSab_t010, M_R1_NYC_F4_LVd_MG_t010, EG_G1_F4_LVd_MG_t010, ESP_R0_SITIO_GO_PUB_t015, ES_R2_BA_SITIO_BA_PIVO_t008) |
| B2 | source sampling and normalisation | passed | yes | VF_ANG_R2_BA_G5: total=1.000000, chi2_E=21.1/19 (p=0.33), chi2_mu=36.3/19 (p=0.0097); VF_G1_R1_NYC: total=1.000000, chi2_E=72.1/79 (p=0.695), chi2_mu=31.9/19 (p=0.0322); VF_R1_NYC: total=1.000000, chi2_E=106.2/99 (p=0.293), chi2_mu=31.9/19 (p=0.0322); VF_R2_BA: total=1.000000, chi2_E=95.9/99 (p=0.569), chi2_mu=31.9/19 (p=0.0322); VF_R3_GO: total=1.000000, chi2_E=92.3/99 (p=0.671), chi2_mu=31.9/19 (p=0.0322) |
| B3 | independent replica of S1_LAT_MEDIO_BR_t025 | passed | yes | N_epi -0.31% (z=-1.44); N_thl -0.58% (z=-2.44); N_drf -0.27% (z=-2.91); N_thermal -0.04% (z=-0.17); N_fast -0.37% (z=-2.20); k=error^2*NPS: replica/original = 0.99 |
| B4 | S8 trends (Table S5) | passed | yes | change of N(0.10)/N(0.40) relative to the base: fonte0200m/N_epi: -0.11% (orig. -0.68%, z=+0.94); fonte1000m/N_epi: +2.53% (orig. +1.87%, z=+1.04); mu3/N_epi: +0.35% (orig. +0.52%, z=-0.29); semSab/N_epi: -0.78% (orig. -0.15%, z=-1.01); fonte0200m/N_drf: -0.24% (orig. -0.76%, z=+1.95); fonte1000m/N_drf: +1.77% (orig. +1.34%, z=+1.61); mu3/N_drf: +0.62% (orig. +0.48%, z=+0.55); semSab/N_drf: -0.78% (orig. -0.41%, z=-1.37) |

**No critical failure.**

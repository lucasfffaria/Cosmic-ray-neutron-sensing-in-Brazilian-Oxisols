# Field calibration data of Heistermann et al. (2024)

`caldata.csv` is an unmodified copy of `data/caldata.csv` from the repository `cosmic-sense/local-or-global`, the code and data of

> Heistermann, M., Francke, T., Schrön, M., Oswald, S.E., 2024. Technical Note: Revisiting the general calibration of cosmic-ray neutron sensors to estimate soil water content. Hydrol. Earth Syst. Sci. 28, 989–1000. https://doi.org/10.5194/hess-28-989-2024

| Item | Value |
|---|---|
| Source | https://github.com/cosmic-sense/local-or-global (archived at https://doi.org/10.5281/zenodo.10696179) |
| Commit | `bcdc997431ad4e0c7dfab92a03386542f9dc9c9a` (23 February 2024) |
| Retrieved | 8 December 2026 |
| SHA-256 of `caldata.csv` | `29BDA699F46144BB69C36DD1CAD66EBE8B8D87A36A621842F42CB5CBA3264338` |
| Licence | MIT (`LICENSE`, copyright 2023 cosmic-sense) |

The file condenses the calibration data of four European datasets (Fersch et al., 2020; Bogena et al., 2022; Heistermann et al., 2022, 2023): 130 calibration dates at 75 locations, of which 104 were used by the authors for their general calibration (column `tocal`) and 19 locations have two or more dates. The header of the file describes each column. The columns used here are `id`, `date`, `Nvegc` and `Nscaled` (count rates corrected for pressure, humidity, incoming flux and biomass, the second one also scaled to one location with PARMA), `bd` (dry bulk density), `theta` (sampled water content), `weq` (water equivalent of lattice water and organic matter) and `tocal`.

It is read by `code/analysis/numbers_field_test.py` (Sections 2.8 and 3.10 and Fig. 10 of the article; Table S17 and Text S3 of the supplementary material), which writes `data/tables/numbers_field_test.json`. The file is used as distributed: the script skips the header lines that start with `#` and does not modify it.

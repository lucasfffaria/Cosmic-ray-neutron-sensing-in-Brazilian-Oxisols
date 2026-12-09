# Cosmic-ray neutron sensing in Brazilian Oxisols: supplementary material

> Silva, L.F. *Cosmic-ray neutron sensing in Brazilian Oxisols: structural water, hydrogen mass fraction and feasibility for irrigation management.* Manuscript.

This repository is the audit package of the article. It holds what an independent reader needs to understand the method, check the main calculations, follow the validations and trace every number, table and figure of the article to its origin:

- the supplementary document (`A1_SI.docx`) and its Markdown source, with every supplementary table in machine-readable form;
- the 266 MCNP 6.3 runs of the main campaign and the 191 runs of the regional extension: input deck, MCNP output, tallies and a full description of each case;
- the model library (soil-composition engine, MCNP input model, tally analysis) and the analysis scripts, in Python;
- the PARMA source spectra of the regional extension, with their provenance and validation;
- the processed data: every number quoted in the text, Tables 1 and 2 and the data plotted in each figure;
- the published field calibration data used for the external test (Heistermann et al., 2024).

The package contains no run manager, launcher or other automation. Every script here either defines the model or computes results from the stored runs; none of them runs MCNP.

## 1. Folder structure

```
README.md
A1_SI.docx               supplementary document (Tables S1–S17, Figs. S1–S5, Data S1, Texts S1–S3)
A1_SI.md                 Markdown source of A1_SI.docx (all supplementary tables, machine-readable)
SI_figures/              Figs. S1–S5 (PNG), linked from A1_SI.md
code/
├── model/               model library: settings.py, crns/ (Python package), soil_data/
└── analysis/            scripts that compute the numbers, Tables 1–3, the SI tables and the figure data
data/
├── tables/              numbers_main.json, numbers_bias.json, numbers_field_test.json, numbers_regional.json,
│                        Table1_soils.csv, Table2_bias.csv
├── figdata/             fig1.json … fig10.json (data plotted in Figs. 1–10)
└── external/            heistermann2024/caldata.csv: published field calibration data
mcnp_simulations/        main campaign: runs/ (266 runs), analysis/ (six tables extracted from the runs),
                         run_state.json, environment.json
regional_extension/      regional extension (Section 2.7): runs/ (191 runs), spectra/, data/, tables/, validation/,
                         materials/, scripts/, config.json, run_manifest.*, run_state.json, environment.json,
                         METHODS_NOTES.md
```

## 2. Files and their purpose

### 2.1 Supplementary document

| Path | Content |
|---|---|
| `A1_SI.docx` | Tables S1–S17, Figs. S1–S5, Data S1 (detector response) and Texts S1 (composition engine), S2 (regional extension) and S3 (bias of the additive correction and test with field calibrations) |
| `A1_SI.md`, `SI_figures/` | Markdown source of the document and its five figures. `code/analysis/si_tables_part1.py` rewrites Tables S1–S7, Data S1 and Text S1 inside the file, and `si_tables_part2.py` Tables S16–S17 and Text S3; Tables S11–S15 come from `regional_extension/scripts/regional/si_tables.py` |

### 2.2 Main campaign (Sections 2.1–2.6 and 3.1–3.8)

| Path | Content |
|---|---|
| `mcnp_simulations/runs/<run>/` | The 266 runs, one folder per run: `input.i` (MCNP input deck), `outp` (MCNP output, with the statistical checks of each tally), `mctal` (tallies) and `meta.json` (full description of the case: soil composition, materials, geometry, source, tallies). Studies (folder prefix): T0 photon transmission test (3), S0 US COSMOS soils and water half-space (19), S1 water-content series (110), S2 same soils without structural hydrogen (28), S3 Fe and trace absorbers (11), S4 two-layer profiles (8), S5 biomass and litter (12), S6 air humidity and pressure (8), S7 COSMIC-SWAMP sites (20), S8 model sensitivity (10), C1 detector response (37) |
| `mcnp_simulations/analysis/crns_cases.csv` | Flux in each energy window, count of the modelled detector, D<sub>86</sub> and z\* of every field run (226 rows); read by `code/analysis` |
| `mcnp_simulations/analysis/detector_drf.csv` | Response R(E) of the moderated BF<sub>3</sub> detector at 37 energies (Data S1, Fig. 1b) |
| `mcnp_simulations/analysis/franz_hmf.csv` | Hydrogen molar fraction and the universal function of Franz et al. (2013) for S0–S2 and S7 (Section 3.1) |
| `mcnp_simulations/analysis/profiles.csv` | Equivalent uniform water content of the two-layer profiles (S4; Section 3.6, Fig. 6b) |
| `mcnp_simulations/analysis/atmosphere.csv` | Air-humidity and pressure runs (S6; Table S7) |
| `mcnp_simulations/analysis/gamma_test.csv` | Photon transmission test (T0; Table S6) |
| `mcnp_simulations/run_state.json` | Record of every run: histories, target and achieved relative error, run time, MCNP warnings, number of the 10 statistical checks passed by each tally, lost particles. It also lists 64 runs of a companion article on inelastic neutron scattering (prefixes B1 and B2), whose folders are not part of this package |
| `mcnp_simulations/environment.json` | MCNP installation and computer used for the campaign |

All six tables of `mcnp_simulations/analysis` are rebuilt from the stored `mctal` and `meta.json` files by `code/analysis/campaign_tables.py` (Section 4.2).

### 2.3 Code and processed data

| Path | Content |
|---|---|
| `code/model/settings.py` | Physics settings of the models: geometry, atmosphere, source, tallies, physics options, detector, photon test |
| `code/model/crns/` | Model library (Python standard library only). `soils.py`, `minerals.py`, `constants.py`: composition engine (Text S1); `crns_model.py`: field model in a laterally infinite layered geometry (Sections 2.2–2.3); `detector_model.py`: detector response (Section 2.3); `gamma_model.py`: 662-keV photon test; `source.py`: cosmic-ray source spectrum (Gordon et al., 2004); `studies.py`: simulation matrix (Table S1); `mcnp_writer.py`, `xsdir.py`: input writer and choice of cross-section tables; `mctal.py`, `analysis.py`: tally reader, tally extraction, D<sub>86</sub>, folding with the detector response, published calibration functions; `util.py`: helpers |
| `code/model/soil_data/` | `brazilian_soils.py`: soil records of Table 1 with sources and assumptions (Table S2); `franz2013_us_soils.csv`: US COSMOS soils (Table S3); `lbnl/XCOMdata.csv`: photon mass attenuation coefficients (NIST XCOM) used by the photon test |
| `code/analysis/` | `common.py`, `load_cases.py` (shared loading, fits and calibration functions); `campaign_tables.py` (tables of `mcnp_simulations/analysis` from the stored runs); `numbers_validation.py`, `numbers_agronomy.py`, `numbers_conversion_grav.py`, `numbers_additional.py` (numbers of Sections 3.1–3.8); `numbers_bias.py` (bias of the additive structural-water correction: Section 3.4, Table 2, Fig. 4c–d); `numbers_field_test.py` (test with published field calibrations: Section 3.10, Fig. 10); `table1_soils.py` (Table 1); `si_tables_part1.py`, `si_tables_part2.py` (SI tables); `figure_data.py` (data of Figs. 1–7 and 10) |
| `data/tables/numbers_main.json` | Every number of Sections 3.1–3.8 quoted in the text, including Table 3 and Table S4 |
| `data/tables/numbers_bias.json`, `Table2_bias.csv` | Bias of the additive correction for every soil, for the moderated detector and the epithermal flux: transferred calibration, one local sample, paired counterfactuals and closed form (Section 3.4, Table 2, Table S16). The key `definitions` of the JSON explains the field names; `Table2_bias.csv` is Table 2 unrounded |
| `data/tables/numbers_field_test.json` | External test: transfer between sampling campaigns at 19 locations, general calibration over 104 dates and the data plotted in Fig. 10 (Section 3.10, Table S17) |
| `data/tables/numbers_regional.json` | Every number of the regional extension quoted in the text (Sections 2.7 and 3.9) and in the supplementary document |
| `data/tables/Table1_soils.csv` | Table 1, unrounded, with the soil identifiers used in the runs |
| `data/figdata/figN.json` | Data plotted in Fig. N (N = 1–10). Fig. 11 is a schematic whose numbers come from Table 1, Table S4 and Section 3.3 |
| `data/external/heistermann2024/` | `caldata.csv`, the calibration data compiled by Heistermann et al. (2024), unmodified, with its licence (MIT) and provenance (`README.md`) |

### 2.4 Regional extension (Sections 2.7 and 3.9, Figs. 8–9, Tables S8–S15, Figs. S1–S5, Text S2)

The extension repeats part of the campaign with incident neutron fields computed with PARMA 4.10 for New York and for two Brazilian sites. Two effects are kept apart: the intensity of the field (Effect A, the factor F<sub>A</sub>, from PARMA and two published scalings) and its energy distribution (Effect B, from the MCNP runs).

| Path | Content |
|---|---|
| `regional_extension/METHODS_NOTES.md` | Methodological notes: physical and numerical decisions and the origin of each input |
| `regional_extension/runs/<study>/…/<run>/` | The 191 runs (`input.i`, `outp`, `mctal`, `meta.json`, `provenance.json`): VF source tests (5), VR and VS8 replicates with another seed (11), M regional sources R1–R3 over five soils (48), EG seven source energy groups (112), ES and ESP sites (15) |
| `regional_extension/run_manifest.csv`, `.json` | The 191 cases: identifier, study, spectrum, soil, water content, seed, target precision, paired case of the main campaign, folder |
| `regional_extension/run_state.json`, `environment.json` | Result record of each run, and the MCNP installation, tables, seeds and settings recorded when the campaign was run |
| `regional_extension/config.json` | Seeds, target precisions, validation thresholds and analysis settings. The blocks `mcnp`, `computer` and `pilots` describe how the campaign was run and are not read by the code of this package |
| `regional_extension/spectra/` | Incident spectra R0–R3 (energy and angle), the scenario, ground-level and validation spectra, provenance with hashes (`spectra_provenance.json`), `spectra_summary.csv` and the validation of PARMA against measurements (`parma_validation*`) |
| `regional_extension/data/` | Site coordinates, altitudes, cutoff rigidities and periods (`sites_epochs.json`), cutoff-rigidity grid from OTSO and map outlines (`map/`), tables transcribed from the literature (`literature/`), and the rows of Table S4 used to check that the regional analysis reproduces it |
| `regional_extension/tables/` | Analysis tables behind Tables S11–S15, Figs. 8–9 and Figs. S1–S5, including the PARMA grid of the intensity factor (Fig. 8b) |
| `regional_extension/validation/` | Results of the validation tests recorded when the campaign was run (stage A without MCNP, stage B with MCNP), as Markdown and JSON |
| `regional_extension/materials/materials_summary.csv` | Bulk and wet density, hydrogen, structural water and w<sub>H</sub> of each regional material |
| `regional_extension/scripts/regional/` | Python package: `campaign.py` (case matrix), `sources.py` (SI/SP cards from the PARMA spectra), `decks.py` (deck of each case, through the model library), `public_soils.py` (Goiás soil composed from public data), `effect_a.py` (intensity factor), `regional_analysis.py` (tables of `tables/`), `validation.py` (validation tests), `article_numbers.py`, `si_tables.py`, `article_figure_data.py` (numbers of the text, Tables S11–S15, data of Figs. 8–9), `common.py`, `config.py` |
| `regional_extension/scripts/run_regional_analysis.py`, `run_validation.py` | Entry points: rebuild `tables/` from the stored runs, and repeat the validation tests that need no MCNP; by default both only compare with the stored files |
| `regional_extension/scripts/parma/` | Generation of the spectra and of the F<sub>A</sub> grid and validation of PARMA (`generate_parma_spectra.py`, `generate_fa_grid.py`, `validate_parma.py`, `parma_driver.cpp`, `parma_grid.cpp`); they need PARMA 4.10 |

## 3. Where each result comes from

| Article item | Data in this package | Produced by |
|---|---|---|
| Table 1 | `data/tables/Table1_soils.csv` | `code/analysis/table1_soils.py` with the composition engine and `soil_data/brazilian_soils.py` |
| Numbers of Sections 3.1–3.8, Table 3 | `data/tables/numbers_main.json` | `numbers_validation.py`, `numbers_agronomy.py`, `numbers_conversion_grav.py`, `numbers_additional.py` |
| Bias of the additive correction (Sections 2.5, 3.4 and 4.2), Table 2, Table S16 | `data/tables/numbers_bias.json`, `Table2_bias.csv` | `numbers_bias.py` |
| Test with field calibrations (Sections 2.8 and 3.10), Table S17 | `data/tables/numbers_field_test.json`, from `data/external/heistermann2024/caldata.csv` | `numbers_field_test.py` |
| Figs. 1–7 and 10 | `data/figdata/fig1.json` … `fig7.json`, `fig10.json` | `figure_data.py` |
| Tables S1–S7, Data S1, Text S1 | `A1_SI.md` | `si_tables_part1.py` (the three rows of Table S6 are typed into the script and equal `gamma_test.csv`, rounded) |
| Tables S16–S17, Text S3 | `A1_SI.md` | `si_tables_part2.py` |
| Numbers of Sections 2.7 and 3.9 | `data/tables/numbers_regional.json` | `regional_extension/scripts/regional/article_numbers.py` |
| Figs. 8–9 | `data/figdata/fig8.json`, `fig9.json` | `regional_extension/scripts/regional/article_figure_data.py` |
| Tables S8–S10, Text S2 | `regional_extension/data/`, `spectra/spectra_provenance.json`, `run_manifest.csv`, `METHODS_NOTES.md` | Written from these inputs |
| Tables S11–S15 | `regional_extension/tables/*.csv` | `regional_extension/scripts/regional/si_tables.py` |
| Figs. S1–S5 | `regional_extension/tables/*.csv`, `regional_extension/spectra/`; detector response (Fig. S5a): `mcnp_simulations/analysis/detector_drf.csv` | `regional_extension/scripts/run_regional_analysis.py` |
| Statistical quality of each run | `run_state.json` of each campaign, `outp` of each run | MCNP |

## 4. Reproducing the analysis

### 4.1 Requirements

- Python 3 with numpy and scipy; matplotlib for `article_numbers.py` and `article_figure_data.py` (they use `matplotlib.path`). The model library uses the standard library only.
- Tested with Python 3.11.9, numpy 2.4.6, scipy 1.17.1 and matplotlib 3.11.2 on Windows.
- Neither MCNP nor PARMA is needed for anything in Sections 4.2 and 4.3.

### 4.2 Main campaign

From `code/analysis/`, in this order:

```
python campaign_tables.py          # optional: rebuilds the six tables of mcnp_simulations/analysis from the
                                   # stored mctal files and compares them with the stored ones (read-only)
python numbers_validation.py       # creates data/tables/numbers_main.json
python numbers_agronomy.py         # adds to numbers_main.json
python numbers_conversion_grav.py  # adds to numbers_main.json
python numbers_additional.py       # adds to numbers_main.json
python numbers_bias.py             # numbers_bias.json, Table2_bias.csv
python numbers_field_test.py       # numbers_field_test.json (about 90 s)
python table1_soils.py             # Table1_soils.csv
python si_tables_part1.py          # Tables S1–S7, Data S1, Text S1 inside A1_SI.md
python si_tables_part2.py          # Tables S16–S17, Text S3 inside A1_SI.md
python figure_data.py              # data/figdata/fig1.json … fig7.json, fig10.json
```

The order matters: `numbers_validation.py` recreates `numbers_main.json`, the next three scripts add to it and the others read it. Except for `campaign_tables.py`, the scripts overwrite their outputs in place. The whole chain takes about two minutes.

### 4.3 Regional extension

From `regional_extension/`:

```
python scripts/run_regional_analysis.py               # rebuilds the tables in a temporary folder and compares with tables/
python scripts/run_regional_analysis.py --out DIR     # the same, keeping the tables in DIR/tables
python scripts/run_validation.py --stage-b            # validation tests A1–A9 and B2–B4, compared with validation/
python scripts/regional/si_tables.py                  # Tables S11–S15 as Markdown, to the standard output
python scripts/regional/article_numbers.py            # -> ../data/tables/numbers_regional.json
python scripts/regional/article_figure_data.py        # -> ../data/figdata/fig8.json, fig9.json
```

`run_regional_analysis.py --write` rewrites `tables/`; `article_numbers.py` and `article_figure_data.py` accept `--output` to write elsewhere. The spectra and the intensity-factor grid of Fig. 8b are rebuilt with `scripts/parma/generate_parma_spectra.py --parma <PARMA folder>` and `generate_fa_grid.py --parma <PARMA folder>`, which need PARMA 4.10 and a C++ compiler.

### 4.4 Running the simulations again

MCNP 6.3 and its nuclear data are distributed by RSICC and are not included. With a licensed installation, each run is repeated from its own folder with `mcnp6 i=input.i`. The runs used ENDF/B-VIII.0 neutron data (`.00c`), the ENDF/B-VII.1 thermal scattering law for hydrogen in water (`lwtr.20t`), the physics models above the tabulated energies (`MPHYS ON`) and seed 19073486328125 (19073486328127 in the replicates). The number of histories of each run is in its deck and in `run_state.json`.

The decks themselves are regenerated without MCNP by the model library (`crns.studies.generate_cases`, `crns.crns_model.build` and, for the regional cases, `regional.decks.DeckGenerator`); `run_validation.py` does this for the 191 regional decks and for 29 decks of the main campaign and compares them, card by card, with the stored ones.

### 4.5 Expected agreement

The package was translated to English and reorganized after the campaigns (Section 5). After that, on 8 December 2026, the chains of Sections 4.2 and 4.3 were run again and compared with the files of the package as they were before the translation:

- `numbers_bias.json`, `numbers_field_test.json`, `numbers_regional.json`, `Table1_soils.csv`, `Table2_bias.csv`, `A1_SI.md`, `fig1.json` … `fig8.json` and `fig10.json` reproduced every number exactly;
- in `numbers_main.json` the 2879 numbers agreed within 1.7 × 10⁻⁷ in relative terms, and in `fig9.json` three fitted parameters agreed within 10⁻⁸ (floating-point differences of the fitting routines, far below the precision quoted in the text);
- the six tables of `mcnp_simulations/analysis` rebuilt from the stored `mctal` files were identical to the stored ones, and 13 of the 14 regional tables that need no PARMA were identical byte for byte (the other, `effect_A_intensity.json`, differs only in line endings);
- the decks regenerated by the model library had the same cards as the stored `input.i` in 266 of 266 runs of the main campaign and 191 of 191 runs of the regional extension;
- the general calibration of the external test reproduces the published values of Heistermann et al. (2024) (N<sub>0</sub> = 2306 cph, mean absolute error 0.075 m³ m⁻³).

For the MCNP runs themselves, independent replicates with another seed reproduced the count ratios within 0.15 % and the S8 source tests within 2σ; their absolute counts were 0.3–0.5 % lower, an offset between installations that cancels in every ratio used in the article (Text S2; validation tests B3 and B4).

## 5. Records kept as they were run

The MCNP records are distributed exactly as they were produced: `input.i`, `outp` and `mctal` were never edited. Three consequences follow.

- **Comments of the stored decks are in Portuguese.** The title line, the `c` comment lines, the `$` notes and the text of the tally comment cards (`FCn`) of the stored decks, echoed in `outp` and `mctal`, are in Portuguese. The model library now writes them in English, so a regenerated deck differs from the stored one in these texts only; every card is the same. The analysis identifies tallies by number and never reads these texts. Main words: *solo* soil, *ar* air, *dossel* canopy, *palhada* litter, *camada* layer, *fonte* source, *plano* plane, *superfície do solo* soil surface, *caixa lateral refletora* reflecting lateral box, *fora do modelo* outside the model, *vácuo* vacuum, *parede* wall, *física e controle* physics and run control, *fluxo por partícula-fonte* flux per source particle, *janela* window, *espectro* spectrum, *bandas* bands, *profundidade* depth, *corrente* current, *umidade do ar* air humidity, *água estrutural* structural water, *sem* without.
- **Run and soil identifiers are codes.** They appear in the title cards of the decks and were kept. A run identifier is `<study>_<soil>[_<variant>]_tNNN`, where `tNNN` is the water content × 100 (`t025` = 0.25 m³ m⁻³).

  | Code | Meaning |
  |---|---|
  | `LAT_MEDIO_BR` | Average Oxisol (96 Bw horizons) |
  | `FERRALSOL_HYBRAS`, `ARGISSOLO_HYBRAS` | Oxisol and Ultisol, HYBRAS means |
  | `NEOSSOLO_QUARTZ` | Quartzipsamment (HYBRAS sand class) |
  | `P1_LAdx_BA`, `P2_LVdf_SP`, `P3_LVwf_SP`, `P4_LBd_PR` | Oxisols of Pessoa (2020) |
  | `F1_LEd_MG` … `F7_LUd_MG` | Oxisols of Ferreira et al. (1999); the class abbreviations in these codes are those of the source, and `Table1_soils.csv` (columns `id` and `soil`) gives the names used in Table 1 |
  | `SITIO_BA_PIVO`, `SITIO_GO_ARROZ` | COSMIC-SWAMP sites in Bahia (centre pivot) and Goiás (rain-fed field), assumed profiles |
  | `SITIO_GO_PUB` | Goiás soil composed from public data (regional extension, Table S10) |
  | `REF_SILICA`, `REF_KOHLI` | Quartz matrix and UTS reference soil |
  | `EUA_11` … `EUA_43` | US COSMOS sites of Table S3, by site number |
  | `AGUA` | Water half-space |
  | `semAE` | Without structural water (S2) |
  | `FeSi`, `semTracos`, `tracos3x` | Fe replaced by Si; trace absorbers removed; trace absorbers × 3 (S3) |
  | `umedNN`, `secaNN` | Wet or dry top layer of NN cm (S4) |
  | `bweNN`, `palhaNN` | Biomass water equivalent of NN mm; litter of NN t ha⁻¹ (S5) |
  | `hNN`, `p925` | Air humidity of NN g m⁻³; surface pressure of 925 hPa (S6) |
  | `fonteNNNNm`, `mu3`, `semSab` | Source plane at NNNN m; source p(μ) ∝ μ³; no S(α,β) in the soil (S8) |
  | `R0`, `R1_NYC`, `R2_BA`, `R3_GO` | Sources: Gordon et al. (2004) spectrum of the main campaign; PARMA fields for New York, the Bahia site and the Goiás site |
  | `G1` … `G7` (in `EG` runs) | Source energy groups: 10 meV–0.1 keV, 0.1 keV–0.1 MeV, 0.1–1 MeV, 1–10 MeV, 10–100 MeV, 0.1–1 GeV, 1–10 GeV |

- **Hashes recorded at run time refer to the files of that time.** The deck hashes in `run_state.json` cover the Portuguese comments; `sha256_original_code` in `environment.json` and `provenance.json` identifies the model code before its translation; the spectrum hash in the `meta.json` of 175 regional runs equals `sha256_csv_before_translation` in `spectra/spectra_provenance.json` (only comment lines and headers of the spectrum files changed; `sha256_csv` there is the hash of the file distributed). For the same reason, validation tests A1 and A2 are now repeated by comparing the cards of regenerated decks with the stored decks, whereas the stored validation records report the original hash comparisons.

Everything else was translated: code, file and folder names, table headers, JSON keys and the documentation. No number changed (Section 4.5).

## 6. Units and conventions

- CSV tables written by the analyses (`mcnp_simulations/analysis/`, `regional_extension/tables/`, `run_manifest.csv`) are `;`-separated with a decimal point and a UTF-8 byte-order mark. Input data (`code/model/soil_data/`, `data/tables/*.csv`, `regional_extension/spectra/`, `regional_extension/data/`) are comma-separated. Lines starting with `#` are comments. Column names carry their units.
- Water content θ in m³ m⁻³; bulk density ρ<sub>b</sub> in g cm⁻³; structural water (LW) in g g⁻¹; depths in cm; energies in MeV unless stated otherwise. FC = field capacity, PWP = wilting point, `lim` = irrigation threshold, AW = available water.
- Tallies (`N epi`, `N THL`, `N drf` and others) are per source particle. The article uses only ratios of counts and counting times scaled by a reference rate R<sub>ref</sub>, so absolute normalization does not enter any result.
- In `crns_cases.csv`: `N epi` is the epithermal flux at 1.5 m (0.5 eV–0.1 MeV), `N THL` the 1 eV–10 keV window, `N Franz` the 10–100 eV window, `N thermal` the flux below 0.5 eV, `N drf` the count of the moderated detector (fine spectrum folded with `detector_drf.csv`), `error %` the 1σ relative error of `N epi`, `soil fraction` the share of the epithermal flux carried by neutrons that touched the soil, `D86 soil (cm)` the sensing depth D<sub>86</sub> of soil-touching neutrons used in the article, and `z* Franz (cm)` the effective depth 5.8/[ρ<sub>b</sub>(LW + C) + θ + 0.0829] with the organic-carbon content as the organic term C.
- `meta.json` describes each run completely: `soil`, `soil_group`, `rho_bd`, `theta`, `composition` (LW, organic matter, organic carbon, SOC<sub>eq</sub>, H, Fe, Al, Si of the dry soil), `elements` (elemental mass fractions), `components_g_kg` (minerals), `traces_ppm`, `layers`, `source`, `atmosphere`, `materials`, `tallies`, `control` (the tally that set the precision) and, in the regional runs, `regional` (spectrum, source file, energy group, paired case).
- In `numbers_bias.json`, `T` is the transferred calibration and `L` one local sample at field capacity; `ad` the additive convention, `mf` the mass-fraction form, `des` the Desilets function with the IAEA (2017) coefficients, `noLW` structural water omitted, `closed` the closed form ρ<sub>b</sub>·LW·x′, `P` the paired counterfactual; values are estimate minus true water content in m³ m⁻³.

## 7. Data provenance and access restrictions

- **Soil compositions** come from published sources (Pessoa, 2020; Ferreira et al., 1999; Ottoni et al., 2018, 2024; Franz et al., 2013), as cited in Table 1, Table S2 and `soil_data/brazilian_soils.py`. The two COSMIC-SWAMP site profiles of the main campaign are assumed (Table S2), and the Goiás soil of the regional extension was composed from public data (Santos et al., 2009, 2010; Cunha et al., 2010; Table S10).
- **Incident fields** were computed with PARMA 4.10 (Sato, 2015, 2016; Table S8 and Text S2). PARMA is distributed by the Japan Atomic Energy Agency with EXPACS for non-commercial use and is not redistributed here; its outputs are included in `regional_extension/spectra/` with their provenance.
- **Cutoff rigidity:** OTSO (Larsen et al., 2023; Table S8). **Map outlines:** Natural Earth (public domain).
- **Literature tables** in `regional_extension/data/literature/` were transcribed from Gordon et al. (2004), Federico et al. (2010), Pazianotto et al. (2017) and Hertle et al. (2026), and are used to check PARMA (Text S2) and to estimate the intensity factor (Table S11).
- **Photon attenuation coefficients** (`soil_data/lbnl/XCOMdata.csv`) are NIST XCOM values (Berger et al., 2010).
- **Field calibration data** (`data/external/heistermann2024/caldata.csv`) were compiled by Heistermann et al. (2024, https://doi.org/10.5194/hess-28-989-2024) from four European datasets and are distributed by the authors under the MIT licence (https://doi.org/10.5281/zenodo.10696179); the file is included unmodified, with its commit and SHA-256 in the `README.md` of that folder.
- **COSMIC-SWAMP datasets** (Stowell et al., 2025a, 2025b; EIDC, Open Government Licence) are cited by DOI and not needed to reproduce the results. Only the site coordinates and data periods are used (Tables S8 and S10).
- **MCNP 6.3 and its nuclear data** are distributed by RSICC and are not included.

## 8. Limitations

- **Licensed software:** MCNP and PARMA are not included, so the simulations and the PARMA spectra can be repeated only with licensed copies. Without them, the whole analysis is still reproduced from the distributed outputs (`mctal`, spectra), and the decks are regenerated and compared with the stored ones.
- **Not in this package:** the run manager that planned, queued and monitored the runs, its launchers, logs, pilot runs and automatic reports, and the scripts that draw the figures are kept in the author's internal files. They are not needed to verify any result and are available on request.
- **Run records:** paths in `environment.json`, `provenance.json` and the validation records are those of the computer and folders where the runs were made. The stored validation records keep the detail text of the time for tests A1 and A2 (Section 5).
- **Precision of the runs:** ten runs of the main campaign stopped before their planned number of histories (`accepted_lower_precision` in `run_state.json`), with relative errors of 0.24–0.31 % for a target of 0.25 %; the achieved error of every run is in `run_state.json`.
- **Assumed inputs:** the assumed inputs (site profiles, retention of seven horizons, bulk density of seven horizons, structural water estimated from sulfuric-attack oxides) are listed in Tables S2 and S10. Their effect on the results is discussed in Section 4.4 of the article.
- **Field test:** the published calibration data come from European soils with little mineral structural water, so they test the transfer of the functions between sampling campaigns and the shape of the response, not the bias predicted for Oxisols (Section 3.10).

## 9. Citation and licence

If you use these data or code, please cite the article above. The licence is stated in the repository record; `data/external/heistermann2024/` keeps its own licence (MIT).

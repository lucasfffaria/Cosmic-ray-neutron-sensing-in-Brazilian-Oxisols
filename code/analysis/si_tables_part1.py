"""Tables S1-S7, Data S1 and Text S1 of the supplementary material (pandoc markdown, A1_SI.md),
generated from the campaign outputs and written into the existing file without touching its other sections."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os, json, csv, math
sys.path.insert(0, os.path.dirname(__file__))
from common import *  # noqa
D = _os.path.join(_ROOT, 'mcnp_simulations')
NUM = json.load(open(OUT + '/tables/numbers_main.json', encoding='utf-8'))
OUTMD = _os.path.join(_ROOT, 'A1_SI.md')
L = []
P = L.append
P('::: {custom-style="Title"}\nSupplementary material\n:::\n')
P('::: {custom-style="Author"}\nCosmic-ray neutron sensing in Brazilian Oxisols: structural water, hydrogen mass fraction and feasibility for irrigation management\n:::\n')
P('All values derive from the 266 MCNP 6.3 runs described in Section 2 of the article. Machine-readable versions of every table (CSV), the MCNP input decks and the analysis scripts are available in the repository cited in the Data and code availability statement of the article.\n')

# ---------------------------------------------------------------- Table S1
P('# Table S1. Simulation matrix\n')
P('| Group | Purpose | Soils | Water contents (m³ m⁻³) | Runs |')
P('|:------|:-----------------------|:----------------------------|:--------------------|----:|')
rows = [
    ('T0', 'Photon transmission check at 662 keV against Beer–Lambert (XCOM)', 'Average Oxisol (θ = 0 and 0.30), quartz matrix', '–', 3),
    ('S0', 'Validation; N~s~ of Franz et al. (2013)', 'Six US COSMOS soils; water half-space', '0.05, 0.20, 0.40', 19),
    ('S1', 'N(θ) curves', 'Quartz matrix, UTS soil, Ultisol, Quartzipsamment, average Oxisol, LVAd-4, LVdf, LVwf, LAdx (8–11 values); HYBRAS Oxisol, LBd, LVd-1, LVdf-2, LVd-3, LAd-5, LVd-6, LVAd-7 (3 values)',
     '0–0.40 in steps of 0.05, then 0.50 and 0.60 where porosity allows; or 0.10, 0.25, 0.40', 110),
    ('S2', 'Counterfactual without structural hydrogen (13–19 g kg⁻¹ of H removed)', 'Average Oxisol, LVAd-4, LVdf, LVwf', '0–0.60 in steps of 0.10', 28),
    ('S3', 'Fe replaced by Si; trace absorbers removed or tripled', 'Average Oxisol, LVdf', '0–0.40', 11),
    ('S4', 'Two-layer profiles, top layer 5, 10 or 20 cm', 'Average Oxisol (0.30/0.24 and reverse), Quartzipsamment (0.10/0.05 and reverse)', '–', 8),
    ('S5', 'Canopy with 1, 2, 4, 8 mm BWE (0.6, 1.0, 2.0, 2.5 m tall); litter 5 and 10 t ha⁻¹', 'Average Oxisol', '0.25, 0.35', 12),
    ('S6', 'Air humidity 5–25 g m⁻³; 925 hPa (not interpreted physically)', 'Average Oxisol', '0.10, 0.30', 8),
    ('S7', 'COSMIC-SWAMP sites at local pressure and humidity (925.2 hPa, 16 g m⁻³; 918.5 hPa, 15 g m⁻³); counts rescaled to the reference atmosphere for the feasibility metrics',
     'Bahia centre pivot, Goiás rain-fed field (assumed profiles)', '10 values each', 20),
    ('S8', 'Source plane at 200 and 1000 m; p(μ) ∝ μ³; no S(α,β) in soil', 'Average Oxisol', '0.10, 0.25, 0.40', 10),
    ('C1', 'Detector response function', 'BF~3~ tube in 2.5 cm HDPE', '37 energies, 1 meV–20 MeV', 37),
]
for r in rows:
    P('| %s | %s | %s | %s | %d |' % r)
P('| **Total** | | | | **%d** |\n' % sum(r[4] for r in rows))

# ---------------------------------------------------------------- Table S2
P('# Table S2. Composition assumptions\n')
P('| Soil | Input data | Assumptions |')
P('|:-------------|:--------------------------|:------------------------------------------------|')
S2 = [
    ('Average Oxisol', 'Mineralogy, 96 Bw horizons (Ottoni et al., 2024)', 'Hematite:goethite = 1:1 (source gives Hm + Gt = 12%); TiO~2~ 15 g kg⁻¹ as ilmenite; sand adjusted to close 1000 g kg⁻¹; default traces'),
    ('Oxisol, HYBRAS mean', 'Texture, OM, ρ~b~, retention (Ottoni et al., 2018)', 'Clay mineralogy of the average Oxisol; OC = OM/1.724; FC at 10 kPa interpolated between 6 and 33 kPa; default TiO~2~ (ilmenite) and traces'),
    ('Ultisol, HYBRAS mean', 'Texture, OM, ρ~b~, retention', 'Assumed kaolinitic clay (80% kaolinite, 10% goethite, 3% hematite, 5% muscovite, 2% gibbsite); OC = OM/1.724; FC interpolated; default traces'),
    ('Quartzipsamment', 'Texture, OM, ρ~b~, retention (sand class)', 'Assumed clay of 85% kaolinite and 15% goethite; OC = OM/1.724; FC interpolated; default traces'),
    ('LAdx, LVdf, LVwf, LBd', 'XRD and DCB mineralogy, ρ~b~, retention (Pessoa, 2020)', 'TiO~2~ 10 (LAdx), 40 (LVdf, LVwf) or 15 g kg⁻¹ (LBd), not analysed, entered as ilmenite (Fe added to that of the Fe oxides); MnO 2 g kg⁻¹ in LVdf and LVwf; LBd interlayered vermiculite by difference (70% pyrophyllite + 30% gibbsite); in LVdf the published minerals exceed the clay content and were kept; default traces'),
    ('LVd-1 to LVAd-7', 'Sulfuric-attack oxides, Hm/(Hm + Gt), texture (Ferreira et al., 1999)', 'Allocation of Resende et al. (1987); Fe of ilmenite subtracted from Fe~2~O~3~ before allocation; LW is a first, unvalidated estimate; ρ~b~ from structure (1.00–1.40 g cm⁻³); OC 8 g kg⁻¹ (6 in LAd-5); retention from clay content; MnO 2 g kg⁻¹ in LVdf-2; default traces'),
    ('Bahia pivot site', 'None published', 'Whole profile assumed: medium-texture LVAd (180 g kg⁻¹ clay; clay of 55% kaolinite, 30% gibbsite, 12% goethite, 3% hematite), TiO~2~ 8 g kg⁻¹, ρ~b~ 1.45 g cm⁻³, OC 6 g kg⁻¹'),
    ('Goiás rain-fed field site', 'None published', 'Whole profile assumed: LVdf (550 g kg⁻¹ clay; kaolinite 300, gibbsite 180, goethite 50 (Fe~2~O~3~ eq.), hematite 110 g kg⁻¹), TiO~2~ 30 g kg⁻¹, MnO 1.5 g kg⁻¹, ρ~b~ 1.15 g cm⁻³, OC 15 g kg⁻¹'),
    ('US COSMOS soils', 'Total oxides, measured LW, OC, ρ~b~ (Franz et al., 2013)', 'Default traces'),
]
for r in S2:
    P('| %s | %s | %s |' % r)
P('\n::: {custom-style="SITable"}\nDefault trace absorbers: 15 mg kg⁻¹ B, 3 Gd, 3 Sm, 10 Li and 30 Cl; MnO 0.5 g kg⁻¹ where not reported.\n:::\n')

# ---------------------------------------------------------------- Table S3
P('# Table S3. US COSMOS soils used for validation (S0)\n')
P('| COSMOS site (Franz et al., 2013) | ρ~b~ (g cm⁻³) | LW, measured (g g⁻¹) | H, dry soil (g kg⁻¹) | Fe (g kg⁻¹) | OC (g kg⁻¹) |')
P('|:------------------------------|-----:|-----:|-----:|-----:|-----:|')
for s in sorted(set(x['soil'] for x in cs if x['study'] == 'S0' and x['soil'] != 'AGUA')):
    b = soil_db[s]; c = [x for x in cs if x['soil'] == s][0]
    P('| %s | %.2f | %.3f | %.1f | %.0f | %.1f |' % (b.get('name'), c['rho_bd'], c['LW'], 1000 * c['H_gg'], c['Fe'] * 1000, b.get('OC')))
P('')

# ---------------------------------------------------------------- Table S4
NAMES = {'LAT_MEDIO_BR': 'Average Oxisol', 'FERRALSOL_HYBRAS': 'Oxisol, HYBRAS mean', 'P1_LAdx_BA': 'LAdx, BA', 'P2_LVdf_SP': 'LVdf, SP', 'P3_LVwf_SP': 'LVwf, SP',
         'P4_LBd_PR': 'LBd, PR', 'F1_LEd_MG': 'LVd-1, MG', 'F2_LRd_MG': 'LVdf-2, MG', 'F3_LEd_MG': 'LVd-3, MG', 'F4_LVd_MG': 'LVAd-4, MG', 'F5_LAa_ES': 'LAd-5, ES',
         'F6_LEd_MG': 'LVd-6, MG', 'F7_LUd_MG': 'LVAd-7, MG', 'ARGISSOLO_HYBRAS': 'Ultisol, HYBRAS mean', 'NEOSSOLO_QUARTZ': 'Quartzipsamment',
         'SITIO_BA_PIVO': 'Site: Bahia pivot*', 'SITIO_GO_ARROZ': 'Site: Goiás rain-fed field*'}
P('# Table S4. Irrigation feasibility metrics\n')
P('Metrics at the irrigation threshold (50% depletion of available water) for the moderated detector (drf) and the epithermal flux (epi). Counting times are for detection at 2σ (50% detection probability) at the reference rates R~ref~ = 500, 1000 and 2000 cph defined over the reference quartz soil at θ = 0.20; resolutions are 1σ for 24-h counts at 1000 cph. Bias = water content at the threshold estimated with the IAEA (2017) form of the Desilets function calibrated at field capacity, minus the true value. † retention estimated from clay content; * counts rescaled to the reference atmosphere (factors 1.066 and 1.079 for the moderated detector).\n')
P('| Soil | AW (m³ m⁻³) | θ~lim~ (m³ m⁻³) | D~86~ at θ~lim~ (cm) | ΔN/N drf (%) | S drf (% per 0.01) | t at 500 / 1000 / 2000 cph (h) | σ~θ~ 24 h (m³ m⁻³) | σ~W~ 24 h (mm) | ΔN/N epi (%) | t epi, 1000 cph (h) | Bias at θ~lim~, with / without LW (m³ m⁻³) |')
P('|:---------------|----:|----:|----:|----:|----:|:-----------|----:|----:|----:|----:|:-------------|')
for l in sorted(NUM['agro'], key=lambda l: l['N_drf']['hours']['1000']):
    d, e = l['N_drf'], l['N_epi']
    P('| %s%s | %.3f | %.3f | %.1f | %.2f | %.2f | %.1f / %.1f / %.1f | %.4f | %.2f | %.2f | %.1f | %+.4f / %+.4f |' % (
        NAMES[l['soil']], ' †' if l['estimated_retention'] else '', l['aw'], l['theta_lim'], l['D86_lim'], d['dN_pct'], d['S_pct_per_001'],
        d['hours']['500'], d['hours']['1000'], d['hours']['2000'], d['sig_theta_24h']['1000'], d['sig_mm_24h']['1000'], e['dN_pct'], e['hours']['1000'],
        d['bias_lim_with_LW'], d['bias_lim_no_LW']))
P('')

# ---------------------------------------------------------------- Table S5
P('# Table S5. Model sensitivity (S8), average Oxisol\n')
P('Count ratio N(0.10)/N(0.40) in the base runs and in each variant; 1σ from the relative tally errors of the four runs involved.\n')
P('| Variant | Signal | N(0.10)/N(0.40), base | Variant | Change (%) | 1σ (%) | D~86~ at θ = 0.10, base / variant (cm) |')
P('|:---------------------|:------------------|----:|----:|----:|----:|:--------|')
base = {c['theta']: c for c in cs if c['soil'] == 'LAT_MEDIO_BR' and c['study'] == 'S1'}
VAR = (('fonte1000m', 'Source plane at 1000 m'), ('fonte0200m', 'Source plane at 200 m'), ('mu3', 'More vertical source, p(μ) ∝ μ³'), ('semSab', 'No S(α,β) in soil'))
JN = (('N_drf', 'moderated detector'), ('N_epi', 'epithermal'), ('N_thl', '1 eV–10 keV window'), ('N_therm', 'thermal'))
for key, lab in VAR:
    v10 = by['S8_LAT_MEDIO_BR_%s_t010' % key]; v40 = by['S8_LAT_MEDIO_BR_%s_t040' % key]
    for win, jl in JN:
        rb_ = base[0.1][win] / base[0.4][win]; rv = v10[win] / v40[win]
        unc = 100 * math.sqrt(base[0.1]['err'] ** 2 + base[0.4]['err'] ** 2 + v10['err'] ** 2 + v40['err'] ** 2)
        P('| %s | %s | %.4f | %.4f | %+.2f | %.2f | %.1f / %.1f |' % (lab, jl, rb_, rv, 100 * (rv / rb_ - 1), unc, base[0.1]['D86s'], v10['D86s']))
P('')

# ---------------------------------------------------------------- Table S6
P('# Table S6. Photon transmission test (T0)\n')
P('| Material | ρ total (g cm⁻³) | μ/ρ at 662 keV, XCOM (cm² g⁻¹) | T, Beer–Lambert | T, MCNP uncollided | MCNP/BL | Build-up (total/uncollided) |')
P('|:------------------------|----:|----:|----:|----:|----:|----:|')
for r in (('Average Oxisol, θ = 0', '1.19', '0.07749', '0.3976', '0.3987', '1.0026', '2.30'),
          ('Average Oxisol, θ = 0.30', '1.49', '0.07915', '0.3075', '0.3087', '1.0039', '2.80'),
          ('Quartz matrix, θ = 0', '1.40', '0.07722', '0.3392', '0.3402', '1.0028', '2.68')):
    P('| %s | %s | %s | %s | %s | %s | %s |' % r)
P('\n::: {custom-style="SITable"}\nThe test verifies material definitions and photon cross sections; it does not test the neutron data.\n:::\n')

# ---------------------------------------------------------------- Table S7
P('# Table S7. Atmospheric runs (S6), not interpreted physically\n')
P('With the source fixed at 500 m these runs change only the air transport between source and soil; they are reported for completeness and were used only to rescale the two site runs (S7) to the reference atmosphere.\n')
P('| Case | θ (m³ m⁻³) | Humidity (g m⁻³) | Pressure (hPa) | ΔN detector (%) | ΔN epithermal (%) | ΔN 1 eV–10 keV (%) | ΔN thermal (%) | Rosolem et al. (2013), N/N(base) |')
P('|:------------------|----:|----:|----:|----:|----:|----:|----:|----:|')
atm = {r['case']: r for r in csv.DictReader(open(D + '/analysis/atmosphere.csv', encoding='utf-8-sig'), delimiter=';')}
for cid in sorted(c['id'] for c in cs if c['study'] == 'S6'):
    c = by[cid]; b = base[c['theta']]; a = atm.get(cid, {})
    dn = {j: 100 * (c[j] / b[j] - 1) for j in ('N_drf', 'N_epi', 'N_thl', 'N_therm')}
    P('| %s | %.2f | %s | %s | %+.2f | %+.2f | %+.2f | %+.2f | %s |' % (cid.replace('S6_LAT_MEDIO_BR_', ''), c['theta'], a.get('air humidity (g/m3)', ''), a.get('pressure (hPa)', ''),
                                                               dn['N_drf'], dn['N_epi'], dn['N_thl'], dn['N_therm'], a.get('predicted Rosolem 2013', '')))
P('')

# ---------------------------------------------------------------- Data S1
P('# Data S1. Detector response function\n')
P('Response R(E) of the modelled moderated BF~3~ detector (absorptions in the gas per unit fluence of an isotropic field), from the 37 C1 runs; above 20 MeV the response was held at its 20-MeV value.\n')
P('| E (MeV) | R(E) (cm²) | Relative error (%) |')
P('|----:|----:|----:|')
for x in csv.DictReader(open(D + '/analysis/detector_drf.csv', encoding='utf-8-sig'), delimiter=';'):
    P('| %s | %s | %s |' % (x['E (MeV)'], x['R(E) (cm2)'], x['error (%)']))
P('')

# ---------------------------------------------------------------- Text S1
P('# Text S1. Composition engine\n')
for t in ('Structural water of a mineral: LW = (n~H~/2) × M(H~2~O)/M(formula), giving 0.1396 (kaolinite), 0.3464 (gibbsite), 0.1014 (goethite) and 0 (hematite) g g⁻¹.',
          'Goethite from Fe~2~O~3~-equivalent DCB data: × 1.1128. Sulfuric attack (allocation of Resende et al., 1987, with exact stoichiometry): kaolinite = 2.148 × SiO~2~; Al~2~O~3~ bound in kaolinite = 0.395 × kaolinite; gibbsite = remaining Al~2~O~3~/0.654; ilmenite from TiO~2~, its Fe subtracted from Fe~2~O~3~; the remaining Fe~2~O~3~ split between hematite and goethite by Hm/(Hm + Gt).',
          'Organic matter as cellulose C~6~H~10~O~5~: C mass fraction 0.4445; water equivalent 1.25 g H~2~O per g C (IAEA, 2017).',
          'Wet soil: density ρ~b~ + θ; element mass fractions (ρ~b~ f~dry~ + θ f~water~)/(ρ~b~ + θ).',
          'Counterfactual soils (S2): mineral hydrogen removed and the other elements renormalized at the same ρ~b~, so the dry mass per unit volume is unchanged.',
          'Elements are expanded into natural isotopes using the tables available in the local xsdir; C-12 alone carries the carbon photon-production multiplier in the companion INS model.'):
    P('- ' + t + '\n')

P('# References\n')
P('::: {custom-style="Reference"}')
for r in ('Ferreira, M.M., Fernandes, B., Curi, N., 1999. Mineralogia da fração argila e estrutura de Latossolos da região Sudeste do Brasil. Rev. Bras. Ciênc. Solo 23, 507–514. https://doi.org/10.1590/S0100-06831999000300003',
          'Franz, T.E., Zreda, M., Rosolem, R., Ferré, T.P.A., 2013. A universal calibration function for determination of soil moisture with cosmic-ray neutrons. Hydrol. Earth Syst. Sci. 17, 453–460. https://doi.org/10.5194/hess-17-453-2013',
          'IAEA, 2017. Cosmic Ray Neutron Sensing: Use, Calibration and Validation for Soil Moisture Estimation. IAEA-TECDOC-1809. International Atomic Energy Agency, Vienna.',
          'Ottoni, M.V., Ottoni Filho, T.B., Schaap, M.G., Lopes-Assad, M.L.R.C., Rotunno Filho, O.C., 2018. Hydrophysical database for Brazilian soils (HYBRAS) and pedotransfer functions for water retention. Vadose Zone J. 17, 170095. https://doi.org/10.2136/vzj2017.05.0095',
          'Ottoni, M.V., Souza, L.R., Barbosa, S.M., Andrade, R., Teixeira, W.G., Inda, A.V., Curi, N., 2024. Mineralogia, estrutura e comportamento físico-hídrico de Latossolos brasileiros e comparação com solos de regiões temperadas. Informe Técnico-Científico de Estudos Hidrológicos e Hidrogeológicos 1 (1). Serviço Geológico do Brasil, Rio de Janeiro.',
          'Pessoa, T.N., 2020. Microestrutura do solo relacionada a propriedades físico-hídricas de Latossolos brasileiros. PhD thesis, Escola Superior de Agricultura "Luiz de Queiroz", Universidade de São Paulo, Piracicaba.',
          'Resende, M., Bahia Filho, A.F.C., Braga, J.M., 1987. Mineralogia da argila de Latossolos estimada por alocação a partir do teor total de óxidos do ataque sulfúrico. Rev. Bras. Ciênc. Solo 11, 17–23.',
          'Rosolem, R., Shuttleworth, W.J., Zreda, M., Franz, T.E., Zeng, X., Kurc, S.A., 2013. The effect of atmospheric water vapor on neutron count in the cosmic-ray soil moisture observing system. J. Hydrometeorol. 14, 1659–1671. https://doi.org/10.1175/JHM-D-12-0120.1'):
    P(r + '\n')
P(':::')
text = '\n'.join(L)
# A1_SI.md also holds the introduction, the regional extension (Tables S8-S15, Figs. S1-S5 and Text S2,
# from regional_extension) and the full reference list. This script rewrites only its own sections (Tables S1-S7,
# Data S1 and Text S1) inside the existing file; without the file, it writes these sections alone.
OWN_SECTIONS = ('# Table S1.', '# Table S2.', '# Table S3.', '# Table S4.', '# Table S5.', '# Table S6.', '# Table S7.',
            '# Data S1.', '# Text S1.')


def _sections(t):
    out, header, buf = [], None, []
    for line in t.split('\n'):
        if line.startswith('# '):
            out.append((header, buf))
            header, buf = line, [line]
        else:
            buf.append(line)
    out.append((header, buf))
    return [(c, '\n'.join(b)) for c, b in out]


if _os.path.exists(OUTMD):
    new_sections = {c: t for c, t in _sections(text) if c and c.startswith(OWN_SECTIONS)}
    parts = []
    for c, t in _sections(open(OUTMD, encoding='utf-8').read()):
        if c in new_sections:
            body = t.rstrip('\n')
            t = new_sections.pop(c).rstrip('\n') + t[len(body):]   # keeps the blank lines that follow the section
        parts.append(t)
    if new_sections:
        raise SystemExit('sections not found in %s: %s' % (OUTMD, ', '.join(new_sections)))
    text = '\n'.join(parts)
open(OUTMD, 'w', encoding='utf-8', newline='\n').write(text)
print('written', OUTMD)

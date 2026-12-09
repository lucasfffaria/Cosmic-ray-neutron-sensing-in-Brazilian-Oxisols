"""Tables S16-S17 and Text S3 of the supplementary material (bias of the additive correction and external test),
generated from numbers_bias.json and numbers_field_test.json and written into A1_SI.md without touching its
other sections: Tables S16 and S17 go before Data S1 and Text S3 before the references."""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import json
OUT = _os.path.join(_ROOT, 'data')
V = json.load(open(OUT + '/tables/numbers_bias.json', encoding='utf-8'))
X = json.load(open(OUT + '/tables/numbers_field_test.json', encoding='utf-8'))
OUTMD = _os.path.join(_ROOT, 'A1_SI.md')
NAMES = {'LAT_MEDIO_BR': 'Average Oxisol', 'FERRALSOL_HYBRAS': 'Oxisol, HYBRAS mean', 'P1_LAdx_BA': 'LAdx, BA', 'P2_LVdf_SP': 'LVdf, SP', 'P3_LVwf_SP': 'LVwf, SP',
         'P4_LBd_PR': 'LBd, PR', 'F1_LEd_MG': 'LVd-1, MG', 'F2_LRd_MG': 'LVdf-2, MG', 'F3_LEd_MG': 'LVd-3, MG', 'F4_LVd_MG': 'LVAd-4, MG', 'F5_LAa_ES': 'LAd-5, ES',
         'F6_LEd_MG': 'LVd-6, MG', 'F7_LUd_MG': 'LVAd-7, MG', 'ARGISSOLO_HYBRAS': 'Ultisol, HYBRAS mean', 'NEOSSOLO_QUARTZ': 'Quartzipsamment',
         'SITIO_BA_PIVO': 'Site: Bahia pivot', 'SITIO_GO_ARROZ': 'Site: Goiás rain-fed field'}
US_NAMES = {'EUA_11': 'Santa Rita Creosote', 'EUA_14': 'SMAP-OK', 'EUA_17': 'Sterling', 'EUA_20': 'San Pedro 2', 'EUA_27': 'Morgan Monroe', 'EUA_43': 'UMBS'}
S = {}


def f4(v):
    return '–' if v is None else ('%+.4f' % v).replace('-', '−')


def f3(v):
    return '–' if v is None else ('%+.3f' % v).replace('-', '−')


# ---------------------------------------------------------------- Table S16
L = []; P = L.append
D = V['N_drf']; T = D['training']
P('# Table S16. Bias of the additive structural-water correction, soil by soil\n')
P('Estimate minus true water content (m³ m⁻³) for the moderated detector, with the simulated count of each soil as the truth (Sections 2.5 and 3.4). '
  'Transferred calibration: the curve N = N\\*(a + q v)/(a + v) fitted to the %d simulated cases without structural water (%d of Oxisols with the structural hydrogen removed, '
  '%d of the reference matrices and %d of the Quartzipsamment) is applied without a local sample, with v the additive gravimetric water equivalent '
  'x = θ/ρ~b~ + LW + SOC~eq~ (a = %.4f, q = %.3f, rms residual %.2f%%) or the hydrogen mass fraction of the wet soil, w~H~ (a = %.5f, q = %.3f, rms %.2f%%). '
  "Closed form: ρ~b~ LW x′, with x′ = x/(1 − LW − SOC~eq~). Paired: additive convention with the curve of the soil's own counterfactual (S2). "
  'Local sample: the scale of each function is set at field capacity. The site runs used local pressure and humidity and were left out of the transferred calibration. '
  '† retention estimated from clay content.\n' % (T['n'], T['groups']['no_LW'], T['groups']['reference'], T['groups']['sand'],
                                               T['grav']['a'], T['grav']['q'], T['grav']['rms_pct'], T['wH']['a'], T['wH']['q'], T['wH']['rms_pct']))
P('**Transferred calibration**, at the irrigation threshold θ~lim~ (AW = available water).\n')
P('| Soil | ρ~b~·LW (m³ m⁻³) | x′ at θ~lim~ (g g⁻¹) | AW (m³ m⁻³) | Additive | Mass fraction | Closed form | Paired |')
P('|:---------------|----:|----:|----:|----:|----:|----:|----:|')
ORD = sorted(D['soils'], key=lambda r: r['LW_vol'])
for r in ORD:
    P('| %s%s | %.3f | %.3f | %.3f | %s | %s | %s | %s |' % (
        NAMES[r['soil']], ' †' if r['estimated_retention'] else '', r['LW_vol'], r['xprime_lim'], r['aw'],
        f4(r.get('T_ad_lim')), f4(r.get('T_mf_lim')), f4(r['closed_lim']), f4(r.get('P_T_lim'))))
P('')
P('**One local sample at field capacity**, at the irrigation threshold and at the wilting point (depletion = θ~FC~ − θ~lim~).\n')
P('| Soil | Depletion (m³ m⁻³) | At θ~lim~: Desilets, LW omitted | Desilets, additive LW | Matched curve, additive LW | Matched curve, mass fraction | Paired | '
  'At θ~PWP~: Desilets, additive LW | Matched curve, additive LW | Matched curve, mass fraction |')
P('|:---------------|----:|----:|----:|----:|----:|----:|----:|----:|----:|')
for r in ORD:
    P('| %s%s | %.3f | %s | %s | %s | %s | %s | %s | %s | %s |' % (
        NAMES[r['soil']], ' †' if r['estimated_retention'] else '', r['depletion'],
        f4(r['L_des_noLW_lim']), f4(r['L_des_lim']), f4(r['L_ad_lim']), f4(r['L_mf_lim']), f4(r.get('P_L_lim')),
        f4(r['L_des_pwp']), f4(r['L_ad_pwp']), f4(r['L_mf_pwp'])))
P('')
P('::: {custom-style="SITable"}\nUS COSMOS soils (Table S3), transferred calibration at θ = 0.20 m³ m⁻³, additive / mass fraction / closed form (m³ m⁻³): %s.\n:::\n' % '; '.join(
    '%s (LW %.3f g g⁻¹) %s / %s / %s' % (US_NAMES[e['soil']], e['LW'], f3(e['T_ad']), f3(e['T_mf']), f3(e['closed'])) for e in D['us'] if abs(e['theta'] - 0.20) < 1e-9))
E = V['N_epi']; Te = E['training']
P('::: {custom-style="SITable"}\nEpithermal flux (curves refitted to the same %d cases: x, a = %.4f, q = %.3f, rms %.2f%%; w~H~, a = %.5f, q = %.3f, rms %.2f%%), '
  'range over the 13 Oxisols (median), m³ m⁻³. Transferred, at θ~lim~: additive %s to %s (%s), mass fraction %s to %s (%s). '
  'Local sample, at θ~lim~: Desilets with additive LW %s to %s (%s), matched curve with additive LW %s to %s (%s), matched curve in mass fraction %s to %s (%s).\n:::\n' % (
      Te['n'], Te['grav']['a'], Te['grav']['q'], Te['grav']['rms_pct'], Te['wH']['a'], Te['wH']['q'], Te['wH']['rms_pct'],
      *[f3(E['summary'][k][m]) for k in ('T_ad_lim', 'T_mf_lim', 'L_des_lim', 'L_ad_lim', 'L_mf_lim') for m in ('min', 'max', 'median')]))
S['# Table S16.'] = '\n'.join(L)

# ---------------------------------------------------------------- Table S17
L = []; P = L.append
TR = X['transfer']['calibration']; TT = X['transfer']['test']
P('# Table S17. Test with published field calibrations\n')
P('Calibration data compiled by Heistermann et al. (2024): %d calibration dates at %d locations. Upper part: transfer between campaigns at the %d locations with two or more dates. '
  'The scale of each function is set on one date and the water content of every other date of the location is predicted, with the bulk density and the bound-water equivalent of the calibration date; '
  'RMSE over all ordered pairs of dates (m³ m⁻³). w = water equivalent of lattice water and organic matter. Functions: Desilets et al. (2010) coefficients (D10) and those of IAEA (2017), '
  'in the additive (ad) and mass-fraction (mf) forms; UTS, \'MCNP drf\' set with the humidity of each date; curves refitted to the simulated detector in x (SIM-ad; a = %.4f, q = %.3f) and in w~H~ (SIM-wH; Section 3.2).\n' % (
      X['data']['n_dates'], X['data']['n_locations'], X['data']['n_locations_repeated'], X['simulated_curves']['x']['a'], X['simulated_curves']['x']['q']))
COLS = ('D10-ad', 'D10-mf', 'IAEA-ad', 'IAEA-mf', 'UTS', 'SIM-ad', 'SIM-wH')
P('| Location | Dataset | Land use | Dates | θ sampled (m³ m⁻³) | ρ~b~ (g cm⁻³) | w (g g⁻¹) | ' + ' | '.join(COLS) + ' |')
P('|:-----------|:-----------|:-----------|---:|:---------|----:|----:|' + '----:|' * len(COLS))
for sid, r in TR['locations'].items():
    P('| %s | %s | %s | %d | %.3f–%.3f | %.2f | %.3f | ' % (sid, r['network'].replace('Wuestebach', 'Wüstebach'), r['landuse'], r['n_dates'], r['theta_min'], r['theta_max'], r['rb'], r['w'])
      + ' | '.join('%.4f' % r[c]['rmse'] for c in COLS) + ' |')
P('| **Median** | | | | | | | ' + ' | '.join('**%.4f**' % TR['summary'][c]['rmse_median'] for c in COLS) + ' |')
P('| Interquartile range | | | | | | | ' + ' | '.join('%.3f–%.3f' % (TR['summary'][c]['rmse_q25'], TR['summary'][c]['rmse_q75']) for c in COLS) + ' |')
P('| Median, soil properties of the predicted date | | | | | | | ' + ' | '.join('%.4f' % TT['summary'][c]['rmse_median'] for c in COLS) + ' |')
P('')
G = X['general_calibration']
P('::: {custom-style="SITable"}\nLower part: general calibration, one scale for the %d dates at %d locations used by Heistermann et al. (2024), chosen to minimize the mean absolute error (MAE). '
  'Slope: regression of the residual (estimate minus sampled water content) on the excess predicted for the additive convention, ρ~b~ w x′, with the 95%% interval from 2000 bootstrap samples of locations; '
  'in parentheses, the dates within the range of the simulations (x ≤ %.2f g g⁻¹, n = %d).\n:::\n' % (
      X['data']['n_dates_general_calibration'], X['data']['n_locations_general_calibration'], X['simulated_curves']['x']['x_max'], G['functions']['D10-ad']['simulated_domain']['n']))
P('| Function | Scale (cph) | MAE (m³ m⁻³) | RMSE (m³ m⁻³) | Mean error (m³ m⁻³) | Slope against the predicted excess (95% interval) | Within the simulated range |')
P('|:-----------|----:|----:|----:|----:|:-----------------|:-----------------|')
for c in ('D10-ad', 'D10-mf', 'IAEA-ad', 'IAEA-mf', 'SIM-ad', 'SIM-wH'):
    g = G['functions'][c]; s = g['slope_vs_excess']; d = g['simulated_domain']['slope_vs_excess']
    P('| %s | %.0f | %.4f | %.4f | %s | %s (%s to %s) | %s (%s to %s) |' % (c, g['scale'], g['mae'], g['rmse'], f3(g['bias']),
      ('%+.2f' % s['value']).replace('-', '−'), ('%.2f' % s['ic95'][0]).replace('-', '−'), ('%.2f' % s['ic95'][1]).replace('-', '−'),
      ('%+.2f' % d['value']).replace('-', '−'), ('%.2f' % d['ic95'][0]).replace('-', '−'), ('%.2f' % d['ic95'][1]).replace('-', '−')))
P('')
S['# Table S17.'] = '\n'.join(L)

# ---------------------------------------------------------------- Text S3
L = []; P = L.append
R = D['summary']; dd = X['data']; rs = G['response']
P('# Text S3. Bias of the additive correction and test with field calibrations\n')
P('**Mass-fraction form.** In a homogeneous half-space every macroscopic cross section scales with density, so the count depends on the composition of the wet soil by mass (Section 4.1). '
  'Hydrogen held in minerals and organic matter is part of the dry mass, whereas pore water adds to it. With LW and SOC~eq~ expressed as water per unit dry mass, the water-equivalent mass fraction of the wet soil is '
  'W = (θ + ρ~b~(LW + SOC~eq~))/(ρ~b~ + θ) = w~H~/0.1119, and the mass of water per unit mass of soil free of it is x′ = W/(1 − W) = (θ/ρ~b~ + LW + SOC~eq~)/(1 − LW − SOC~eq~). '
  'In a soil without bound hydrogen x′ = θ/ρ~b~, the variable of the published functions, so any function g(θ/ρ~b~) established in such soils extends to other soils as g(x′). '
  'The additive convention uses x = θ/ρ~b~ + LW + SOC~eq~ instead, that is, it refers the bound water to a dry mass that contains it. '
  'Equating x′ of a soil and of its counterfactual without structural water gives the equivalence factor F = 1/(1 − W) = 1 + x′, and the additive convention, applied with a function that holds for the soil without structural water, '
  'overestimates pore water by (F − 1) ρ~b~ LW = ρ~b~ LW x′. The same expression with LW + SOC~eq~ in place of LW gives the excess relative to a soil without any bound hydrogen.\n')
P('**Transferred calibration.** The curves of Table S16 were fitted to the %d simulated cases with w~H~ > 0.4%% and LW ≤ %.3f g g⁻¹; x ranged from %.2f to %.2f g g⁻¹. '
  'For the four Oxisols with counterfactual runs, refitting the curve in x without the counterfactual of the tested soil changed the error at the threshold from %.3f–%.3f to %.3f–%.3f m³ m⁻³. '
  'The difference between the additive and the mass-fraction errors of the 13 Oxisols was %.2f–%.2f times the closed form (rms difference %.4f m³ m⁻³), '
  'and the paired counterfactuals gave %.2f–%.2f times the closed form at field capacity, the same shortfall of the w~H~ prediction of F at high water content noted in Section 3.3. '
  'The closed form reaches 0.02 m³ m⁻³ at LW = %.2f–%.2f g g⁻¹ for ρ~b~ = 1.0–1.4 g cm⁻³ and θ = 0.20–0.40 m³ m⁻³ (SOC~eq~ = 0.01 g g⁻¹).\n' % (
      T['n'], T['LW_max'], T['x_min'], T['x_max'], R['pairs']['T_ad_lim']['min'], R['pairs']['T_ad_lim']['max'],
      R['pairs']['T_ad_lim_without_pair']['min'], R['pairs']['T_ad_lim_without_pair']['max'],
      R['excess_vs_closed_lim']['ratio']['min'], R['excess_vs_closed_lim']['ratio']['max'], R['excess_vs_closed_lim']['rms_diff'],
      R['pairs']['P_T_fc_over_closed']['min'], R['pairs']['P_T_fc_over_closed']['max'],
      min(V['LW_threshold_excess_002'].values()), max(V['LW_threshold_excess_002'].values())))
P('**Field data.** The file `caldata.csv` of Heistermann et al. (2024; https://doi.org/10.5281/zenodo.10696179) condenses four European datasets (COSMOS-Europe and the dense clusters of Fendt, Wüstebach and Marquardt). '
  'It gives, for each calibration date, the count rate corrected for pressure, humidity, incoming flux and above-ground biomass (`Nvegc`), the same rate scaled for detector sensitivity and location (`Nscaled`), '
  'the footprint-weighted water content from soil sampling, the dry bulk density and the water equivalent of lattice water and organic matter. Across the %d dates, ρ~b~ was %.2f–%.2f g cm⁻³, θ %.2f–%.2f m³ m⁻³, '
  'the bound-water equivalent w %.3f–%.3f g g⁻¹ (median %.3f) and x %.2f–%.2f g g⁻¹; the excess predicted for the additive convention was %.3f–%.3f m³ m⁻³ (median %.3f) and exceeded 0.02 m³ m⁻³ at %d dates, '
  'mostly in the organic soils of the Fendt and Wüstebach clusters, where organic matter holds most of the bound hydrogen. At the %d locations with repeated dates w was %.3f–%.3f g g⁻¹ (median %.3f) and the predicted excess %.3f–%.3f m³ m⁻³ (median %.3f). '
  'The transfer test used `Nvegc`, and the general calibration `Nscaled`; for the UTS, which carries the air humidity itself, the humidity correction of the dataset was undone. '
  'With the Desilets et al. (2010) coefficients and the additive convention, the general calibration reproduced the scale of Heistermann et al. (2024), N~0~ = %.0f cph, and their mean absolute error, %.3f m³ m⁻³.\n' % (
      dd['n_dates'], dd['rho_b']['min'], dd['rho_b']['max'], dd['theta']['min'], dd['theta']['max'], dd['w']['min'], dd['w']['max'], dd['w']['median'], dd['x']['min'], dd['x']['max'],
      dd['predicted_excess']['min'], dd['predicted_excess']['max'], dd['predicted_excess']['median'], dd['n_excess_above_002'],
      dd['n_locations_repeated'], dd['repeated']['w']['min'], dd['repeated']['w']['max'], dd['repeated']['w']['median'],
      dd['repeated']['predicted_excess']['min'], dd['repeated']['predicted_excess']['max'], dd['repeated']['predicted_excess']['median'],
      G['functions']['D10-ad']['scale'], G['functions']['D10-ad']['mae']))
P('**Response of the field data.** A hyperbola N~0~(a + q x)/(a + x) fitted freely to the %d dates of the general calibration (a = %.3f, q = %.3f, rms residual %.1f%%) changes by a factor of %.2f between x = 0.15 and 0.60 g g⁻¹, '
  'against %.2f for the Desilets function and %.2f for the curve refitted to the simulated detector. The simulated detector therefore responds less to water than the field sensors over the range in which Oxisols operate, '
  'which makes the signals and counting times of Section 3.5 conservative.\n' % (
      dd['n_dates_general_calibration'], rs['field_free_hyperbola']['a'], rs['field_free_hyperbola']['q'], rs['field_free_hyperbola']['rms_pct'],
      rs['field_free_hyperbola']['ratio'], rs['desilets_2010']['ratio'], rs['simulated_x']['ratio']))
S['# Text S3.'] = '\n'.join(L)


# ---------------------------------------------------------------- write into A1_SI.md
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


parts = _sections(open(OUTMD, encoding='utf-8').read())
key = lambda c: next((k for k in S if c and c.startswith(k)), None)
existing = {key(c) for c, _ in parts if key(c)}
new_parts = []
for c, t in parts:
    k = key(c)
    if k:                                             # section already in the file: replace it
        body = t.rstrip('\n')
        t = S[k].rstrip('\n') + t[len(body):]
    elif c and c.startswith('# Data S1.'):            # first run: Tables S16 and S17 before Data S1
        for k2 in ('# Table S16.', '# Table S17.'):
            if k2 not in existing:
                new_parts.append(S[k2].rstrip('\n') + '\n')
    elif c and c.startswith('# References'):          # first run: Text S3 before the references
        if '# Text S3.' not in existing:
            new_parts.append(S['# Text S3.'].rstrip('\n') + '\n')
    new_parts.append(t)
open(OUTMD, 'w', encoding='utf-8', newline='\n').write('\n'.join(new_parts))
print('A1_SI.md: Tables S16-S17 and Text S3 written')

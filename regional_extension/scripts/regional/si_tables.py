# -*- coding: utf-8 -*-
"""
Tables S11-S15 of the supplementary document (regional extension), in Markdown (pandoc pipe tables), read from the
tables of the regional analysis (regional_extension/tables). Nothing is typed by hand: the supplementary document
(A1_SI.md) holds this output.

Usage (from any folder; the default table folder is relative to the package):
    python scripts/regional/si_tables.py                       # prints the Markdown (UTF-8) to the standard output
    python scripts/regional/si_tables.py --output FILE.md      # writes it to a file
    python scripts/regional/si_tables.py --tables FOLDER       # reads the tables from another folder
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))            # regional_extension

_ap = argparse.ArgumentParser(description='Tables S11-S15 of the supplementary document, in Markdown')
_ap.add_argument('--tables', default=os.path.join(ROOT, 'tables'))
_ap.add_argument('--output', default='-', help="output file; '-' (default) = standard output")
ARGS = _ap.parse_args()
TAB, OUTPUT = ARGS.tables, ARGS.output

SOILS = ['REF_SILICA', 'LAT_MEDIO_BR', 'P2_LVdf_SP', 'F4_LVd_MG', 'NEOSSOLO_QUARTZ']
NAME = {'REF_SILICA': 'Quartz matrix', 'LAT_MEDIO_BR': 'Average Oxisol', 'P2_LVdf_SP': 'LVdf, SP',
        'F4_LVd_MG': 'LVAd-4, MG †', 'NEOSSOLO_QUARTZ': 'Quartzipsamment'}
SPECTRA = ['R0', 'R1_NYC', 'R2_BA', 'R3_GO']
SHORT = {'R0': 'R0', 'R1_NYC': 'R1', 'R2_BA': 'R2', 'R3_GO': 'R3'}
MINUS = '−'


def read(name):
    with open(os.path.join(TAB, name), encoding='utf-8-sig') as f:
        return list(csv.DictReader([l for l in f if l.strip()], delimiter=';'))


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float('nan')


def f(x, nd=2, sign=False):
    if x != x:
        return '–'
    s = ('%+.' + str(nd) + 'f') % x if sign else ('%.' + str(nd) + 'f') % x
    return s.replace('-', MINUS)


def h(x):
    return f(x, 1 if x >= 1 else 2)


def h2(x):
    return f(x, 1 if x >= 10 else 2)


def table(head, align, rows):
    out = ['| ' + ' | '.join(head) + ' |', '|' + '|'.join(align) + '|']
    out += ['| ' + ' | '.join(l) + ' |' for l in rows]
    return '\n'.join(out)


md = []

# ------------------------------------------------------------------ Table S11: Effect A (incident intensity)
FACTOR = 'factor (site / sea-level reference)'
efA = read('effect_A_intensity.csv')
v = {(r['site'], r['method']): fl(r[FACTOR]) for r in efA}
METHODS = [
    ('PARMA J_down >0.1 MeV (ground, g=10)', 'PARMA, downward current above 0.1 MeV (central estimate)'),
    ('PARMA flux >10 MeV (ground, g=10)', 'PARMA, flux above 10 MeV'),
    ('PARMA flux 1 eV-10 keV (ground, g=10)', 'PARMA, flux at 1 eV–10 keV'),
    ('Gordon/JEDEC: F_alt x BSYD (mean modulation)', 'Gordon et al. (2004) / JEDEC (2006), mean solar modulation'),
    ('Hertle et al. (2026) Dorman CRNS (southbound) x F_alt L=131.3', 'Hertle et al. (2026), southbound survey; L = 131.3 g cm⁻²'),
    ('Hertle et al. (2026) Dorman CRNS (southbound) x F_alt L=137.4', 'Hertle et al. (2026), southbound survey; L = 137.4 g cm⁻²'),
    ('Hertle et al. (2026) Dorman CRNS (northbound) x F_alt L=131.3', 'Hertle et al. (2026), northbound survey; L = 131.3 g cm⁻²'),
    ('Hertle et al. (2026) Dorman CRNS (northbound) x F_alt L=137.4', 'Hertle et al. (2026), northbound survey; L = 137.4 g cm⁻²'),
]
rows = [[name, f(v[('BA', m)], 3), f(v[('GO', m)], 3)] for m, name in METHODS]
every = {s: [v[(s, m)] for m, _ in METHODS if not m.startswith('PARMA flux')] for s in ('BA', 'GO')}
rows.append(['Range used for the counting times', '%s–%s' % (f(min(every['BA']), 2), f(max(every['BA']), 2)),
             '%s–%s' % (f(min(every['GO']), 2), f(max(every['GO']), 2))])
md.append('# Table S11. Incident intensity at the sites (Effect A)\n')
md.append('Ratio of the incident intensity at each site to that at sea level at R~c~ = 2.15 GV with the same solar '
          'activity, the conditions under which R~ref~ is defined. PARMA ratios are for the free-atmosphere field at the '
          'atmospheric depth of the ground; the Gordon et al. (2004) and Hertle et al. (2026) rigidity functions are combined '
          'with the altitude factor exp[(1033.7 − d)/L] of Gordon et al. (2004), with L = 131.3 g cm⁻² or, for Hertle et al. '
          '(2026), also 137.4 g cm⁻² (Becker et al., 2026). The two PARMA flux ratios are shown for comparison only.\n')
md.append(table(['Method', 'Bahia site (R2)', 'Goiás site (R3)'], [':' + '-' * 50, '-' * 8 + ':', '-' * 8 + ':'], rows))
dec = {r['method']: fl(r[FACTOR]) for r in efA if r['site'] == 'decomposition'}
cyc = {r['site']: fl(r[FACTOR]) for r in efA if 'solar cycle' in r['method']}
_grid = os.path.join(TAB, 'effect_A_parma_grid.json')     # scripts/parma/generate_fa_grid.py (Fig. 8b)
grid_note = ''
if os.path.isfile(_grid):
    _g = json.load(open(_grid, encoding='utf-8'))
    gd, gc = _g['decomposition'], _g['check']
    err = max(abs(gc[s]['difference_pct']) for s in ('BA', 'GO'))
    grid_note = ('Decomposition with PARMA. At the ground, along the path of Fig. 8b (W = %s, the mean of the two site '
                 'periods), the cutoff rigidity of the site at sea level multiplies the intensity by %s at the Bahia site '
                 'and %s at the Goiás site, and the altitude of the site, at that rigidity, by %s and %s; their product is '
                 'the PARMA factor above, which the grid reproduces within %s%% with the W of each site. ' % (
                     f(gd['W'], 1), f(gd['BA']['rigidity_only_sea_level'], 2), f(gd['GO']['rigidity_only_sea_level'], 2),
                     f(gd['BA']['altitude_only_at_site_rigidity'], 2), f(gd['GO']['altitude_only_at_site_rigidity'], 2),
                     f(max(err, 0.01), 2)))
md.append('\n::: {custom-style="SITable"}\n%sAt the source plane of the Bahia site, altitude alone (at the rigidity and '
          'modulation of the site) gives ×%s and cutoff rigidity alone (at the altitude and modulation of the site) ×%s; '
          'the factors depend on the order in which the two changes are applied, because the effect of rigidity grows '
          'with altitude. The change of solar modulation in New York between November 2002 and 2023 is ×%s. At the '
          'source plane, the downward currents above 0.1 MeV were %s (R2) and %s (R3) times that of R1. Solar minimum '
          'over maximum (W = 3.5 and 116.4): %s at the Bahia site and %s at sea level at 2.15 GV.\n:::\n'
          % (grid_note, f(dec['altitude_only (Rc and W of Bahia)'], 2), f(dec['Rc_only (altitude and W of Bahia)'], 2),
             f(dec['W_only (NYC, 2023 vs Nov 2002)'], 2), f(dec['R2/R1 at the source plane'], 3), f(dec['R3/R1 at the source plane'], 3),
             f(cyc['BA'], 2), f(cyc['NYC'], 2)))

# ------------------------------------------------------------------ Table S12: shape, irrigation, D86
shape = {(r['soil'], r['spectrum'], r['window']): r for r in read('effect_B_shape.csv')}
irr = {(r['soil'], r['spectrum'], r['window']): r for r in read('irrigation.csv')}
d86 = {(r['soil'], r['spectrum'], r['theta']): r for r in read('D86.csv')}
md.append('# Table S12. Effect of the source on the response, the irrigation metrics and D~86~\n')
md.append('Moderated detector (drf). D = N(0.10)/N(0.40) (Quartzipsamment: N(0.05)/N(0.35)), with its change relative to '
          'R0 and the 1σ of that change; irrigation metrics as in Table S4, at R~ref~ = 1000 cph unless stated, with the '
          'PARMA intensity factor F~A~ (1 for R0 and R1); the range of t spans the intensity models of Table S11, and '
          't without F~A~ isolates the effect of shape. D~86~ of soil-touching neutrons at θ = 0.10, 0.25 and 0.40 '
          '(Quartzipsamment 0.05, 0.25 and 0.35). The R0 rows were recomputed from the published counts with the same '
          'procedure and reproduce Table S4 within 0.01 percentage points in ΔN/N and 0.5% in t. † retention estimated '
          'from clay content.\n')
head = ['Soil', 'Source', 'D', 'ΔD vs R0 (%)', '1σ (%)', 'ΔN/N (%)', 'S (% per 0.01)', 'F~A~',
        't at 500 / 1000 / 2000 cph (h)', 't, range of F~A~ (h)', 't without F~A~ (h)', 'D~86~ (cm)']
align = [':' + '-' * 14, ':' + '-' * 5] + ['-' * 4 + ':'] * 6 + [':' + '-' * 14, ':' + '-' * 9, '-' * 5 + ':', ':' + '-' * 12]
rows = []
for s in SOILS:
    ths = ('0.05', '0.25', '0.35') if s == 'NEOSSOLO_QUARTZ' else ('0.1', '0.25', '0.4')
    for k in SPECTRA:
        if k == 'R0':
            r = shape[(s, 'R1_NYC', 'N_drf')]
            D, dD, sg = fl(r['D R0 = N(low)/N(high)']), None, None
        else:
            r = shape[(s, k, 'N_drf')]
            D, dD, sg = fl(r['D spectrum']), fl(r['change of D (%)']), fl(r['sigma (%)'])
        if k == 'R0':
            dd = [fl(d86[(s, 'R1_NYC', t)]['D86 R0 (cm)']) for t in ths]
        else:
            dd = [fl(d86[(s, k, t)]['D86 (cm)']) for t in ths]
        if (s, k, 'N_drf') in irr:
            q = irr[(s, k, 'N_drf')]
            a, b = q['hours 1000 cph (range of F_A)'].split('-')
            tt = '%s / %s / %s' % (h(fl(q['hours R_ref=500 cph'])), h(fl(q['hours R_ref=1000 cph'])),
                                   h(fl(q['hours R_ref=2000 cph'])))
            rng = '–' if abs(fl(a) - fl(b)) < 1e-9 else '%s–%s' % (h(fl(a)), h(fl(b)))
            no_A = fl(q['hours 1000 cph without F_A'])
            irr_c = [f(fl(q['dN/N FC->threshold (%)']), 2), f(fl(q['S (% per 0.01)']), 3), f(fl(q['F_A (PARMA)']), 3),
                     tt, rng, h(no_A)]
        else:
            irr_c = ['–'] * 6
        rows.append([NAME[s] if k == 'R0' else '', SHORT[k], f(D, 4), '–' if dD is None else f(dD, 2, True),
                     '–' if sg is None else f(sg, 2)] + irr_c + [' / '.join(f(x, 1) for x in dd)])
md.append(table(head, align, rows))
md.append('')

# ------------------------------------------------------------------ Table S13: w_H curve and published functions
uw = {(r['spectrum'], r['window']): r for r in read('universal_wH.csv')}
du = {(r['soil'], r['spectrum'], r['window']): r for r in read('desilets_uts.csv')}
md.append('# Table S13. Calibration functions under each source\n')
md.append('Upper part: the hyperbola N/N\\* = (a + q w~H~)/(a + w~H~) for the 16 cases of the regional runs of each '
          'source (moderated detector), with a and q fixed at the values of Section 3.2 (a = 0.00772, q = 0.305; only N\\* '
          'fitted) and with a and q refitted. Lower part: RMSE of water content (m³ m⁻³) of the Desilets function (IAEA, '
          '2017 form, with and without LW) and of the UTS (\'MCNP drf\' set; Köhli et al., 2021), with N~0~ fitted to the simulated water '
          'contents of each soil (three; four in the Quartzipsamment).\n')
rows = []
for k in SPECTRA:
    r = uw[(k, 'N_drf')]
    rows.append([SHORT[k], r['n'], f(fl(r['rms residual (%)']), 2), f(fl(r['max |residual| (%)']), 1),
                 f(fl(r['a free']), 5), f(fl(r['q free']), 3), f(fl(r['rms residual a,q free (%)']), 2)])
md.append(table(['Source', 'n', 'rms, a and q fixed (%)', 'max, a and q fixed (%)', 'a, refitted', 'q, refitted',
                 'rms, refitted (%)'], [':' + '-' * 6] + ['-' * 6 + ':'] * 6, rows))
md.append('')
rows = []
for s in SOILS:
    for k in SPECTRA:
        r = du[(s, k, 'N_drf')]
        rows.append([NAME[s] if k == 'R0' else '', SHORT[k], f(fl(r['RMSE Desilets/TECDOC with LW']), 3),
                     f(fl(r['RMSE Desilets without LW']), 3), f(fl(r['RMSE UTS']), 3)])
md.append(table(['Soil', 'Source', 'Desilets, with LW', 'Desilets, without LW', 'UTS, \'MCNP drf\''],
                [':' + '-' * 14, ':' + '-' * 6] + ['-' * 8 + ':'] * 3, rows))
md.append('')

# ------------------------------------------------------------------ Table S14: sites
sit = read('sites_irrigation.csv')
CFG = [('BA', 'R0', 'SITIO_BA_PIVO', False, 'Bahia pivot: profile of Table 1, R0 (S7, as in the article)'),
       ('BA', 'R2_BA', 'SITIO_BA_PIVO', False, 'Bahia pivot: profile of Table 1, R2'),
       ('GO', 'R0', 'SITIO_GO_ARROZ', False, 'Goiás field: profile of Table 1, R0 (S7, as in the article)'),
       ('GO', 'R0', 'SITIO_GO_PUB', False, 'Goiás field: soil from public data, R0'),
       ('GO', 'R3_GO', 'SITIO_GO_PUB', False, 'Goiás field: soil from public data, R3'),
       ('GO', 'R3_GO', 'SITIO_GO_PUB', True, 'Goiás field: soil from public data, alternative retention, R3')]
md.append('# Table S14. COSMIC-SWAMP sites\n')
md.append('Metrics at the irrigation threshold for the site runs, computed as in S7 (counts rescaled to the reference '
          'atmosphere with the S6 runs before R~ref~ is applied) and, for R2 and R3, multiplied by the PARMA intensity '
          'factor of Table S11; the range of t spans the intensity models. The S7 rows were recomputed from the published '
          'counts and reproduce Table S4 within 0.01 percentage points in ΔN/N and 0.5% in t. Inputs in Table S10.\n')
rows = []
for s, k, soil, cunha, name in CFG:
    pr = {}
    for r in sit:
        if r['site'] == s and r['spectrum'] == k and r['soil'] == soil and (('Cunha' in r['retention']) == cunha):
            pr[r['window']] = r
    d, e = pr['N_drf'], pr['N_epi']
    a, b = d['hours 1000 cph (range of F_A)'].split('-')
    rng = '–' if abs(fl(a) - fl(b)) < 1e-9 else '%s–%s' % (h2(fl(a)), h2(fl(b)))
    t3 = ' / '.join(h2(fl(d[c])) for c in ('hours R_ref=500 cph', 'hours R_ref=1000 cph', 'hours R_ref=2000 cph'))
    rows.append([name, f(fl(d['pressure (hPa)']), 1), '%s / %s / %s' % (f(fl(d['PWP']), 3), f(fl(d['FC']), 3),
                                                                        f(fl(d['theta threshold']), 3)),
                 f(fl(d['dN/N FC->threshold (%)']), 2), f(fl(d['S (% per 0.01)']), 3), f(fl(d['atm. factor (S6)']), 3),
                 f(fl(d['F_A (PARMA)']), 3), t3, rng, h2(fl(d['hours 1000 cph without F_A'])),
                 f(fl(d['D86 at threshold (cm)']), 1), f(fl(e['dN/N FC->threshold (%)']), 2),
                 h2(fl(e['hours R_ref=1000 cph']))])
md.append(table(['Configuration', 'P (hPa)', 'θ~PWP~ / θ~FC~ / θ~lim~ (m³ m⁻³)', 'ΔN/N drf (%)', 'S drf (% per 0.01)',
                 'Atmosphere factor', 'F~A~', 't at 500 / 1000 / 2000 cph (h)', 't, range of F~A~ (h)',
                 't without F~A~ (h)', 'D~86~ at θ~lim~ (cm)', 'ΔN/N epi (%)', 't epi, 1000 cph (h)'],
                [':' + '-' * 30, '-' * 5 + ':', ':' + '-' * 14] + ['-' * 5 + ':'] * 4 + [':' + '-' * 12, ':' + '-' * 8]
                + ['-' * 5 + ':'] * 4, rows))
md.append('')

# ------------------------------------------------------------------ Table S15: energy groups
ge = [r for r in read('energy_groups.csv') if r['window'] == 'N_drf']
fold = {(r['soil'], r['theta'], r['spectrum']): r for r in read('groups_folded_vs_direct.csv') if r['window'] == 'N_drf'}
md.append('# Table S15. Energy-group decomposition of the detector count\n')
md.append('Share of the moderated-detector count supplied by each group of incident energies (G3 0.1–1 MeV, G4 1–10 MeV, '
          'G5 10–100 MeV, G6 0.1–1 GeV, G7 1–10 GeV), obtained by folding the EG runs with the weights of each source, at '
          'θ = 0.25 m³ m⁻³; increase of the count if the groups below 0.1 MeV (G1 10 meV–0.1 keV, G2 0.1 keV–0.1 MeV), '
          'absent from the source, were included with the PARMA weights; and difference between the folded and the '
          'directly simulated count, a measure of the error of using the R1 shape within each group.\n')
rows = []
for s in SOILS:
    for k in SPECTRA:
        r = [x for x in ge if x['soil'] == s and x['theta'] == '0.25' and x['spectrum'] == k][0]
        inc = fl(r['N including G1-G2 (full range)'])
        add = '–' if inc != inc else f(100 * (inc / fl(r['N folded (>=0.1 MeV)']) - 1), 2, True)
        dd = fold.get((s, '0.25', k))
        rows.append([NAME[s] if k == 'R0' else '', SHORT[k]] +
                    [f(100 * fl(r['contribution ' + g]), 1) for g in ('G3', 'G4', 'G5', 'G6', 'G7')] +
                    [add, '–' if dd is None else f(fl(dd['difference (%)']), 2, True)])
md.append(table(['Soil', 'Source', 'G3 (%)', 'G4 (%)', 'G5 (%)', 'G6 (%)', 'G7 (%)', 'G1 + G2 added (%)',
                 'Folded − direct (%)'], [':' + '-' * 14, ':' + '-' * 6] + ['-' * 5 + ':'] * 7, rows))
# folded scenarios (change of D relative to R1, average Oxisol)
xs = {}
for r in ge:
    if r['soil'] == 'LAT_MEDIO_BR':
        xs.setdefault(r['spectrum'], {})[r['theta']] = fl(r['N folded (>=0.1 MeV)'])
D1 = xs['R1_NYC']['0.1'] / xs['R1_NYC']['0.4']
scen = {k: 100 * ((v_['0.1'] / v_['0.4']) / D1 - 1) for k, v_ in xs.items()}
Dd = {k: fl(shape[('LAT_MEDIO_BR', k, 'N_drf')]['D spectrum']) for k in ('R1_NYC', 'R2_BA', 'R3_GO')}
Dd['R0'] = fl(shape[('LAT_MEDIO_BR', 'R1_NYC', 'N_drf')]['D R0 = N(low)/N(high)'])
direct = {k: 100 * (Dd[k] / Dd['R1_NYC'] - 1) for k in ('R0', 'R2_BA', 'R3_GO')}
vals = [scen['R0'], scen['R2_BA'], scen['R3_GO'], scen['X_BA_RcBA_sealevel'], scen['X_NYC_RcNYC_altBA'],
        scen['X_NYC_W2023'], scen['X_BA_Wmin'], scen['X_BA_Wmax'], direct['R0'], direct['R2_BA'], direct['R3_GO']]
md.append('\n::: {custom-style="SITable"}\nFolded change of D = N(0.10)/N(0.40) relative to R1, average Oxisol: R0 %s%%, '
          'R2 %s%%, R3 %s%%; Bahia rigidity at sea level %s%%; New York rigidity at the Bahia elevation %s%%; New York '
          'with the 2023 modulation %s%%; Bahia at solar minimum %s%% and maximum %s%%. The direct runs give R0 %s%%, '
          'R2 %s%% and R3 %s%%: the fold reproduces the difference between spectrum models but only about two fifths of '
          'the regional difference, which arises mostly within the groups.\n:::\n' % tuple(f(x, 2, True) for x in vals))

text = '\n'.join(md) + '\n'
if OUTPUT == '-':
    sys.stdout.buffer.write(text.encode('utf-8'))
else:
    open(OUTPUT, 'w', encoding='utf-8').write(text)
    print('written:', OUTPUT)

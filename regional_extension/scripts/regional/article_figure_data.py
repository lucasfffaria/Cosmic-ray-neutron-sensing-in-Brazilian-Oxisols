# -*- coding: utf-8 -*-
"""
Data of Figs. 8 and 9 of the article (regional extension).

Fig. 8: map of the OTSO cutoff rigidity over Brazil (simplified Natural Earth outlines), profiles of Table 1 with a
location, sites, grid of the PARMA intensity factor F_A (scripts/parma/generate_fa_grid.py) with the decomposition of
the F_A of the sites, and the F_A by method (Table S11).
Fig. 9: shape of the sources above 0.1 MeV (R0 of Gordon et al., 2004; R1-R3 of PARMA), counting times by soil and
site (Tables S12 and S14), decomposition of the counting time in the average Oxisol and counts of the Goias soil
(ESP, R3) with the two retention curves of the farm.

Reads only files of the package (regional_extension/data, spectra, tables) and the numbers of
data/tables/numbers_regional.json, and writes the data plotted in Figs. 8 and 9. Usage (from any folder; the default
paths are relative to the package):

    python scripts/regional/article_figure_data.py [--output FOLDER]

Outputs: fig8.json and fig9.json in Supplementary_Material/data/figdata. Only the coordinates of the profiles of
Table 1 are written here, with the source of each one.
"""
import argparse
import csv
import json
import os

import numpy as np
from matplotlib.path import Path
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))            # regional_extension
PACKAGE = os.path.abspath(os.path.join(ROOT, '..'))               # Supplementary_Material

ap = argparse.ArgumentParser(description='Data of Figs. 8 and 9 of the article')
ap.add_argument('--tables', default=os.path.join(ROOT, 'tables'))
ap.add_argument('--numbers', default=os.path.join(PACKAGE, 'data', 'tables', 'numbers_regional.json'))
ap.add_argument('--output', default=os.path.join(PACKAGE, 'data', 'figdata'))
A = ap.parse_args()
TAB = A.tables
NUM = json.load(open(A.numbers, encoding='utf-8'))
os.makedirs(A.output, exist_ok=True)
_integrate = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')


def in_root(*parts):
    return os.path.join(ROOT, *parts)


def read(name):
    with open(os.path.join(TAB, name), encoding='utf-8-sig') as f:
        return list(csv.DictReader([l for l in f if l.strip()], delimiter=';'))


# ---------------------------------------------------------------- simplified outlines (Ramer-Douglas-Peucker)
def rdp(pts, eps):
    pts = np.asarray(pts, float)
    if len(pts) < 3:
        return pts
    a, b = pts[0], pts[-1]
    ab = b - a
    n = np.hypot(*ab)
    d = np.hypot(*(pts - a).T) if n == 0 else np.abs(ab[0] * (pts[:, 1] - a[1]) - ab[1] * (pts[:, 0] - a[0])) / n
    i = int(np.argmax(d))
    if d[i] > eps:
        return np.vstack([rdp(pts[:i + 1], eps)[:-1], rdp(pts[i:], eps)])
    return np.vstack([a, b])


def rings(geo):
    t, c = geo['type'], geo['coordinates']
    return [c[0]] if t == 'Polygon' else ([p[0] for p in c] if t == 'MultiPolygon' else [])


def area(r):
    x, y = np.asarray(r).T
    return 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))


def simplify(path, eps, min_area, key):
    out = []
    for f in json.load(open(path, encoding='utf-8'))['features']:
        for r in rings(f['geometry']):
            if area(r) < min_area:
                continue
            s = rdp(r, eps)
            if len(s) >= 4:
                out.append([f['properties'].get(key), [[round(float(x), 2), round(float(y), 2)] for x, y in s]])
    return out


countries = simplify(in_root('data', 'map', 'south_america.geojson'), 0.04, 0.05, 'ADM0_A3')
states = simplify(in_root('data', 'map', 'brazil_states.geojson'), 0.04, 0.02, 'postal')

# ---------------------------------------------------------------- OTSO grid (15 Sep 2023)
M = np.genfromtxt(in_root('data', 'map', 'rc_otso_2023-09-15.csv'), delimiter=',', names=True)
lats, lons = np.unique(M['lat']), np.unique(M['lon'])
Z = np.full((len(lats), len(lons)), np.nan)
for la, lo, r in zip(M['lat'], M['lon'], M['Rc_GV']):
    Z[np.searchsorted(lats, la), np.searchsorted(lons, lo)] = r
bra = [Path(np.array(p[1])) for p in countries if p[0] == 'BRA']
inside = [r for la, lo, r in zip(M['lat'], M['lon'], M['Rc_GV']) if any(pp.contains_point((lo, la)) for pp in bra)]

# ---------------------------------------------------------------- profiles of Table 1 with a location
# Pessoa (2020): coordinates of the soil database of the original pipeline; Ferreira et al. (1999): seat of the
# municipality (Wikipedia and Cidade Brasil, consulted on 18 Oct 2026)
profiles = [
    ['LAdx, Cruz das Almas (BA)', -12.6569, -39.0859, 'Pessoa (2020), profile'],
    ['LVdf, Miguelópolis (SP)', -20.2218, -48.0279, 'Pessoa (2020), profile'],
    ['LVwf, Luís Antônio (SP)', -21.4731, -47.8972, 'Pessoa (2020), profile'],
    ['LBd, Ponta Grossa (PR)', -25.1483, -50.1517, 'Pessoa (2020), profile'],
    ['LVd-1, Sacramento (MG)', -19.865, -47.44, 'municipal seat'],
    ['LVdf-2, Patos de Minas (MG)', -18.58167, -46.51472, 'municipal seat'],
    ['LVd-3, Rio Paranaíba (MG)', -19.1939, -46.2469, 'municipal seat'],
    ['LVAd-4, São Gotardo (MG)', -19.3108, -46.0489, 'municipal seat'],
    ['LAd-5, Marataízes (ES)', -21.0428, -40.8239, 'municipal seat'],
    ['LVd-6, Lavras (MG)', -21.245, -45.0, 'municipal seat'],
    ['LVAd-7, Viçosa (MG)', -20.75389, -42.88194, 'municipal seat'],
]
sit = json.load(open(in_root('data', 'sites_epochs.json'), encoding='utf-8'))['sites']
points = {k: dict(lat=sit[k]['lat'], lon=sit[k]['lon'], Rc=sit[k].get('Rc_GV'), alt=sit[k].get('altitude_m'))
          for k in ('NYC', 'BA', 'GO', 'PDO')}

# ---------------------------------------------------------------- grid of F_A (PARMA) and decomposition
G = {r['label']: r for r in read('effect_A_parma_grid.csv')}
JD = 'J_down_above_0.1MeV (cm-2 s-1)'
ref = float(G['NYC_ref'][JD])
rcs = sorted({float(r['Rc_GV']) for k, r in G.items() if k.startswith('g_')})
alts = sorted({float(r['altitude_m']) / 1000 for k, r in G.items() if k.startswith('g_')})
FA = np.zeros((len(alts), len(rcs)))
for k, r in G.items():
    if k.startswith('g_'):
        FA[alts.index(float(r['altitude_m']) / 1000), rcs.index(float(r['Rc_GV']))] = float(r[JD]) / ref
J = lambda k: float(G[k][JD]) / ref
decomp = dict(BA_sea_level=round(J('BA_sealevel'), 3), BA_site=round(J('BA_site'), 3),
              GO_sea_level=round(J('GO_sealevel'), 3), GO_site=round(J('GO_site'), 3),
              BA_rigidity_only=round(J('BA_sealevel'), 2), BA_altitude_only=round(J('BA_site') / J('BA_sealevel'), 2),
              GO_rigidity_only=round(J('GO_sealevel'), 2), GO_altitude_only=round(J('GO_site') / J('GO_sealevel'), 2),
              W=float(G['NYC_ref']['W']))

efA = {(r['site'], r['method']): float(r['factor (site / sea-level reference)'])
       for r in read('effect_A_intensity.csv')}
methods = {}
for s, name in (('BA', 'Bahia pivot site (R2)'), ('GO', 'Goiás field site (R3)')):
    methods[s] = dict(name=name, PARMA=round(efA[(s, 'PARMA J_down >0.1 MeV (ground, g=10)')], 4),
                      Gordon=round(efA[(s, 'Gordon/JEDEC: F_alt x BSYD (mean modulation)')], 4),
                      Hertle=[round(v, 4) for (ss, m), v in efA.items() if ss == s and m.startswith('Hertle')])

fig8 = dict(
    countries=countries, states=states,
    rc_grid=dict(lat=[float(x) for x in lats], lon=[float(x) for x in lons],
                 Rc_GV=[[None if not np.isfinite(v) else round(float(v), 2) for v in row] for row in Z],
                 source='OTSO 1.3.8, vertical effective cutoff rigidity, IGRF + Tsyganenko 89c, Kp = 1, 15 Sep 2023'),
    rc_brazil_range=[round(min(inside), 1), round(max(inside), 1)],
    soil_profiles=profiles, points=points,
    fa_grid=dict(Rc_GV=rcs, alt_m=[round(a * 1000) for a in alts], FA=[[round(float(v), 4) for v in row] for row in FA],
                 W=decomp['W'], note='PARMA 4.10, J_down above 0.1 MeV, free atmosphere (g = 10), relative to sea level '
                                     'at Rc = 2.15 GV with the same W'),
    decomposition=decomp, methods=methods,
)

# ---------------------------------------------------------------- Fig. 9a: shape of the sources above 0.1 MeV
Eg = np.logspace(-1, 4, 121)                       # 24 points per decade


def shape(E, y):
    """Lethargy spectrum E y(E) interpolated (log-log) on the grid and normalised to unit area in ln E (0.1 MeV-10 GeV)."""
    v = np.exp(np.interp(np.log(Eg), np.log(E), np.log(np.maximum(y, 1e-300)))) * Eg
    return v / _integrate(v, np.log(Eg))


def spectrum(k):
    L = [l for l in open(in_root('spectra', '%s.csv' % k), encoding='utf-8') if l.strip() and not l.startswith('#')]
    head = L[0].strip().split(',')
    D = np.array([[float(x) for x in l.split(',')] for l in L[1:]])
    return D[:, head.index('E_MeV')], D[:, head.index('J_down')]


L0 = np.log(Eg)                                     # R0: spectrum of Gordon et al. (2004) in the JEDEC (2006) form
g0 = 1.006e-6 * np.exp(-0.35 * L0 ** 2 + 2.1451 * L0) + 1.011e-3 * np.exp(-0.4106 * L0 ** 2 - 0.667 * L0)
source_shape = dict(E_MeV=[float('%.5g' % e) for e in Eg], R0=[float('%.5g' % v) for v in shape(Eg, g0)])
for k in ('R1_NYC', 'R2_BA', 'R3_GO'):
    source_shape[k] = [float('%.5g' % v) for v in shape(*spectrum(k))]

# ---------------------------------------------------------------- Fig. 9c: counting times by soil and site
NAME = {'LAT_MEDIO_BR': 'Average Oxisol (Bw, n = 96)', 'F4_LVd_MG': 'LVAd-4, Minas Gerais',
        'P2_LVdf_SP': 'LVdf, São Paulo', 'NEOSSOLO_QUARTZ': 'Quartzipsamment'}


def times(r, group, source):
    lo, hi = (float(x) for x in r['hours 1000 cph (range of F_A)'].split('-'))
    g4 = lambda x: float('%.4g' % float(x))       # 4 significant figures
    return dict(group=group, source=source, t500=g4(r['hours R_ref=500 cph']), t1000=g4(r['hours R_ref=1000 cph']),
                t2000=g4(r['hours R_ref=2000 cph']), t1000_Amax=g4(lo), t1000_Amin=g4(hi))


ct = []
irr = {(r['soil'], r['spectrum']): r for r in read('irrigation.csv') if r['window'] == 'N_drf'}
for soil in ('LAT_MEDIO_BR', 'F4_LVd_MG', 'P2_LVdf_SP', 'NEOSSOLO_QUARTZ'):
    for k in ('R0', 'R1_NYC', 'R2_BA', 'R3_GO'):
        ct.append(times(irr[(soil, k)], NAME[soil], k))
site_rows = [r for r in read('sites_irrigation.csv') if r['window'] == 'N_drf']


def site(s, soil, k, cunha=False):
    return [r for r in site_rows if r['site'] == s and r['soil'] == soil and r['spectrum'] == k and
            (('Cunha' in r['configuration']) == cunha)][0]


ct += [times(site('BA', 'SITIO_BA_PIVO', 'R0'), 'Site: Bahia centre pivot', 'R0'),
       times(site('BA', 'SITIO_BA_PIVO', 'R2_BA'), 'Site: Bahia centre pivot', 'R2_BA'),
       times(site('GO', 'SITIO_GO_ARROZ', 'R0'), 'Site: Goiás rain-fed field', 'R0'),
       times(site('GO', 'SITIO_GO_PUB', 'R0'), 'Goiás field, soil from public data', 'R0'),
       times(site('GO', 'SITIO_GO_PUB', 'R3_GO'), 'Goiás field, soil from public data', 'R3_GO'),
       times(site('GO', 'SITIO_GO_PUB', 'R3_GO', True), 'Goiás field, public data, alternative retention', 'R3_GO')]

# ---------------------------------------------------------------- Fig. 9b: decomposition of the counting time, average Oxisol
dec = NUM['extra']['time_decomposition']
wf = {}
for s, k in (('BA', 'R2_BA'), ('GO', 'R3_GO')):
    d = dec['Average Oxisol|' + k]
    wf[s] = dict(R0=d['R0'], R1=d['R1'], shape=d['no_A'], PARMA=d['PARMA'], A_max=d['A_max'],
                 pct_model=d['model_pct'], pct_shape=d['regional_shape_pct'], pct_intensity=d['intensity_PARMA_pct'],
                 pct_intensity_max=d['intensity_max_pct'])

# ---------------------------------------------------------------- Fig. 9d: Goias, soil from public data with R3
cr = [r for r in read('regional_cases.csv') if r['study'] == 'ESP' and r['spectrum'] == 'R3_GO']
th = np.array([float(r['theta']) for r in cr])
N = np.array([float(r['N_drf']) for r in cr])
er = np.array([float(r['N_drf error']) for r in cr])
o = np.argsort(th)
th, N, er = th[o], N[o], er[o]
hyp = lambda x, N0, a, q: N0 * (a + q * x) / (a + x)
scale = N.max()
p, _ = curve_fit(hyp, th, N / scale, p0=[1.05, 0.12, 0.3], bounds=([0, 1e-4, 0], [np.inf, 5, 0.99]), maxfev=50000)
p[0] *= scale
ret = []
for name, r in (('Santos et al. (2009)', site('GO', 'SITIO_GO_PUB', 'R3_GO')),
                ('Cunha et al. (2010)', site('GO', 'SITIO_GO_PUB', 'R3_GO', True))):
    fc, lim = float(r['FC']), float(r['theta threshold'])
    ret.append(dict(name=name, theta_FC=fc, theta_PWP=float(r['PWP']), theta_lim=lim,
                    dN_table=float(r['dN/N FC->threshold (%)']), dN_fit=round(100 * (hyp(lim, *p) / hyp(fc, *p) - 1), 3),
                    t1000=float(r['hours R_ref=1000 cph'])))

fig9 = dict(source_shape=source_shape, counting_time=ct, waterfall=wf,
            goias=dict(theta=[float(x) for x in th], N=[float(x) for x in N], rel_err=[float(x) for x in er],
                       fit=dict(N0=float(p[0]), a=float(p[1]), q=float(p[2])), retention=ret))

for n, d in ((8, fig8), (9, fig9)):
    path = os.path.join(A.output, 'fig%d.json' % n)
    json.dump(d, open(path, 'w', encoding='utf-8'), ensure_ascii=False)
    print('written: %s (%d KB)' % (path, os.path.getsize(path) // 1024))
print('Rc in Brazil: %.2f-%.2f GV (%d points); decomposition: %s' % (min(inside), max(inside), len(inside), decomp))

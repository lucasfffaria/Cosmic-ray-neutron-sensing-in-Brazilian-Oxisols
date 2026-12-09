# -*- coding: utf-8 -*-
"""
Generates the incident neutron spectra (R1-R3 and sensitivity scenarios) with PARMA 4.10 (Sato 2015, 2016) and
writes, in spectra/, the files used by the MCNP decks, by the figures and by Effect A (incident intensity).

PARMA is not redistributed here. The program compiles the driver parma_driver.cpp together with the ORIGINAL
(unmodified) subroutines.cpp of the PARMA folder:

    python generate_parma_spectra.py --parma <parma_cpp folder> [--output <spectra folder>]

PARMA can be obtained from JAEA, in EXPACS. A C++ compiler (g++) is needed. The spectra already computed come with
the package; run this only to reproduce them or to add scenarios.

Conventions (checked in the PARMA code, main-generator.cpp):
  mu = cos(zenith); mu = +1: neutrons arriving from the zenith (moving downward).
  getSpecAngFinalCpp is normalised: 2*pi*int_{-1}^{1} F(mu) dmu = 1 (checked).
  J_down(E) = 2*pi*phi(E)*int_0^1 F(mu,E) mu dmu  -> number of neutrons that cross a horizontal plane downward
  (per cm2, s and MeV): it is the correct energy distribution of the particles emitted by a PLANE source in MCNP
  (SDEF on the plane, downward).
  g = 10: ideal atmosphere without ground (free field); 0 <= g <= 1: near the ground.
"""
import argparse
import datetime
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


class Parma(object):
    """Compiles and calls the driver (PARMA reads input/... relative to the current folder)."""

    def __init__(self, parma_folder, build_folder):
        self.folder = os.path.abspath(parma_folder)
        sub = os.path.join(self.folder, 'subroutines.cpp')
        if not os.path.isfile(sub) or not os.path.isdir(os.path.join(self.folder, 'input')):
            raise SystemExit('PARMA (C++) not found in %s (expected subroutines.cpp and input/)' % self.folder)
        os.makedirs(build_folder, exist_ok=True)
        exe = os.path.join(build_folder, 'parma_driver' + ('.exe' if os.name == 'nt' else ''))
        cxx = shutil.which('g++') or shutil.which('c++') or shutil.which('clang++')
        if not cxx:
            raise SystemExit('C++ compiler (g++) not found. The spectra distributed in spectra/ remain valid.')
        cmd = [cxx, '-O2', '-o', exe, os.path.join(HERE, 'parma_driver.cpp'), sub]
        subprocess.check_call(cmd)
        self.exe = exe
        self.sha_sub = sha256(sub)
        self.sha_driver = sha256(os.path.join(HERE, 'parma_driver.cpp'))
        self.sha_input = {}
        for d, _, fs in os.walk(os.path.join(self.folder, 'input', 'neutro')):
            for f in sorted(fs):
                self.sha_input['input/neutro/' + f] = sha256(os.path.join(d, f))
        for f in ('FFPtable.day', 'FFPtable.uso', 'AtomDepth.inp', 'CORdata.inp'):
            self.sha_input['input/' + f] = sha256(os.path.join(self.folder, 'input', f))

    def _num(self, *args):
        out = subprocess.check_output([self.exe] + [str(a) for a in args], cwd=self.folder)
        return float(out.decode().split()[-1])

    def W(self, date):
        y, m, d = (int(x) for x in date.split('-'))
        return self._num('w', y, m, d)

    def W_mean(self, start, end):
        d0 = datetime.date.fromisoformat(start)
        d1 = datetime.date.fromisoformat(end)
        vals = []
        d = d0
        while d <= d1:
            vals.append(self._num('w', d.year, d.month, d.day))
            d += datetime.timedelta(days=1)
        return sum(vals) / len(vals), min(vals), max(vals), len(vals)

    def Rc_db(self, lat, lon):
        return self._num('rc', lat, lon)

    def depth(self, alt_m):
        return self._num('d', alt_m / 1000.0)

    def spectra(self, conditions, output_folder):
        os.makedirs(output_folder, exist_ok=True)
        path = os.path.join(output_folder, '_conditions.txt')
        with open(path, 'w') as f:
            for c in conditions:
                f.write('%s %.6f %.6f %.6f %.6f\n' % (c['id'], c['W'], c['Rc_GV'], c['depth_g_cm2'], c['g']))
        subprocess.check_call([self.exe, 'spec', path, os.path.abspath(output_folder)], cwd=self.folder,
                              stdout=subprocess.DEVNULL)


def read_csv_num(path):
    lines = [l for l in open(path) if l.strip() and not l.startswith('#')]
    head = lines[0].strip().split(',')
    data = [[float(x) for x in l.strip().split(',')] for l in lines[1:]]
    return head, data


def integral(E, y, a, b):
    """int y dE between a and b (trapezoid in ln E)."""
    s = 0.0
    for i in range(len(E) - 1):
        e0, e1 = E[i], E[i + 1]
        if e1 <= a or e0 >= b:
            continue
        lo, hi = max(e0, a), min(e1, b)
        # log-log interpolation at the ends
        def val(e):
            t = math.log(e / e0) / math.log(e1 / e0)
            y0, y1 = max(y[i], 1e-300), max(y[i + 1], 1e-300)
            return math.exp(math.log(y0) + t * math.log(y1 / y0))
        f0, f1 = val(lo) * lo, val(hi) * hi
        s += 0.5 * (f0 + f1) * math.log(hi / lo)
    return s


def phi_jedec(E):
    L = math.log(E)
    return (1.006e-6 * math.exp(-0.35 * L * L + 2.1451 * L) +
            1.011e-3 * math.exp(-0.4106 * L * L - 0.667 * L))


BANDS = [('thermal', 1e-9, 5e-7), ('epithermal', 5e-7, 0.1), ('evaporation_0.1_20MeV', 0.1, 20.0),
         ('cascade_20MeV_10GeV', 20.0, 1e4), ('above_0.1MeV', 0.1, 1e4), ('above_10MeV', 10.0, 1e4)]


def read_federico():
    """Locations of Federico et al. (2010) with a short code (ILB, SJC, ITJ, ITT)."""
    path = os.path.join(ROOT, 'data', 'literature', 'federico2010_tables1_2.csv')
    L = [l.strip() for l in open(path, encoding='utf-8') if l.strip() and not l.startswith('#')]
    head = L[0].split(';')
    codes = {'Ilhabela': 'ILB', 'Sao Jose': 'SJC', 'Itajuba': 'ITJ', 'Itatiaia': 'ITT'}
    out = []
    for l in L[1:]:
        r = dict(zip(head, l.split(';')))
        r['code'] = [v for k, v in codes.items() if r['location'].startswith(k)][0]
        out.append(r)
    return out


def define_conditions(P, sit):
    """List of spectra (id, W, Rc, depth, g) with provenance."""
    S = sit['sites']
    W = {}
    for k in ('NYC', 'BA', 'GO'):
        a, b = S[k]['W_period']
        if a == b:
            W[k] = {'W': P.W(a), 'min': None, 'max': None, 'n_days': 1, 'period': [a, b]}
        else:
            m, lo, hi, n = P.W_mean(a, b)
            W[k] = {'W': m, 'min': lo, 'max': hi, 'n_days': n, 'period': [a, b]}
    Wmin = sit['W_scenarios']['solar_minimum']['W']
    Wmax = sit['W_scenarios']['solar_maximum']['W']
    d = {k: P.depth(S[k]['altitude_m']) for k in ('NYC', 'BA', 'GO')}
    d500 = {k: P.depth(S[k]['altitude_m'] + 500.0) for k in ('NYC', 'BA', 'GO')}
    rc = {k: S[k]['Rc_GV'] for k in ('NYC', 'BA', 'GO')}
    C = []

    def add(i, role, site, w, r, depth, g, desc, plane_height_m=None):
        C.append(dict(id=i, role=role, site=site, W=w, Rc_GV=r, depth_g_cm2=depth, g=g,
                      description=desc, plane_height_above_ground_m=plane_height_m))
    # --- sources of the minimal campaign (source plane 500 m above the ground of each site)
    add('R1_NYC', 'minimal_source', 'NYC', W['NYC']['W'], rc['NYC'], d500['NYC'], 10.0,
        'R1: New York, sea level, epoch of the measurement of Gordon et al. (2004); free field (g=10) at the source plane (500 m)', 500)
    add('R2_BA', 'minimal_source', 'BA', W['BA']['W'], rc['BA'], d500['BA'], 10.0,
        'R2: Bahia site (723 m), Rc and W of the period of the dataset; free field at the source plane (1223 m)', 500)
    add('R3_GO', 'minimal_source', 'GO', W['GO']['W'], rc['GO'], d500['GO'], 10.0,
        'R3: Goias site (801 m), Rc and W of the period of the dataset; free field at the source plane (1301 m)', 500)
    # --- decomposition scenarios (sensitivity; they are NOT measurements)
    add('X_BA_RcBA_sealevel', 'scenario', 'BA', W['BA']['W'], rc['BA'], d500['NYC'], 10.0,
        'Scenario: Rc and W of Bahia with the source plane 500 m above SEA LEVEL (isolates the altitude)', 500)
    add('X_NYC_RcNYC_altBA', 'scenario', 'NYC', W['BA']['W'], rc['NYC'], d500['BA'], 10.0,
        'Scenario: Rc of New York at the altitude and W of Bahia (isolates Rc)', 500)
    add('X_NYC_W2023', 'scenario', 'NYC', W['BA']['W'], rc['NYC'], d500['NYC'], 10.0,
        'Scenario: New York with the W of 2023 (isolates the solar modulation between R1 and R2)', 500)
    add('X_BA_Wmin', 'scenario', 'BA', Wmin, rc['BA'], d500['BA'], 10.0,
        'Scenario: Bahia at solar minimum (W of Oct 2009)', 500)
    add('X_BA_Wmax', 'scenario', 'BA', Wmax, rc['BA'], d500['BA'], 10.0,
        'Scenario: Bahia at solar maximum (W of Oct 2024)', 500)
    add('X_BA_plane200m', 'scenario', 'BA', W['BA']['W'], rc['BA'], P.depth(S['BA']['altitude_m'] + 200.0), 10.0,
        'Consistency test: Bahia spectrum at the source plane at 200 m', 200)
    add('X_BA_plane1000m', 'scenario', 'BA', W['BA']['W'], rc['BA'], P.depth(S['BA']['altitude_m'] + 1000.0), 10.0,
        'Consistency test: Bahia spectrum at the source plane at 1000 m', 1000)
    # --- fields at ground level (Effect A and comparisons; they are not MCNP sources)
    for k, label in (('NYC', 'G1_NYC'), ('BA', 'G2_BA'), ('GO', 'G3_GO')):
        add(label + '_ground_g10', 'ground', k, W[k]['W'], rc[k], d[k], 10.0,
            'Free field (g=10) at the atmospheric depth of the ground at the site', 0)
        add(label + '_ground_g015', 'ground', k, W[k]['W'], rc[k], d[k], 0.15,
            'Field near the ground, g = 0.15 (default water fraction of PARMA)', 0)
    for k, label in (('BA', 'G1_NYC_ground_g10_WBA'), ('GO', 'G1_NYC_ground_g10_WGO')):
        add(label, 'ground', 'NYC', W[k]['W'], rc['NYC'], d['NYC'], 10.0,
            'Reference of Effect A: New York at sea level with the W of site %s' % k, 0)
    for name, w in (('Wmin', Wmin), ('Wmax', Wmax)):
        add('G2_BA_ground_g10_' + name, 'ground', 'BA', w, rc['BA'], d['BA'], 10.0, 'Bahia at ground level, %s' % name, 0)
        add('G1_NYC_ground_g10_' + name, 'ground', 'NYC', w, rc['NYC'], d['NYC'], 10.0, 'New York at sea level, %s' % name, 0)
    # --- validation (Pico dos Dias; Pazianotto et al., 2017)
    dPDO = P.depth(S['PDO']['altitude_m'])
    for year, w in (('2009', P.W_mean('2009-09-18', '2009-09-19')[0]), ('2015', P.W_mean('2015-08-03', '2015-08-04')[0])):
        for g in (0.10, 0.15, 0.20, 0.30):
            add('V_PDO%s_g%03d' % (year, int(round(g * 100))), 'validation', 'PDO', w, S['PDO']['Rc_GV'], dPDO, g,
                'Validation: Pico dos Dias %s, g = %.2f' % (year, g), 0)
    # --- validation (altitude profile in south-eastern Brazil, 20-2400 m; Federico et al., 2010). Exact dates not
    #     published: W = mean of 2009 (daily table of PARMA); Rc from Table 1 of the authors.
    W2009 = P.W_mean('2009-01-01', '2009-12-31')[0]
    for r in read_federico():
        depth = P.depth(float(r['altitude_m']))
        for g in (0.10, 0.15, 0.20):
            add('V_FED_%s_g%03d' % (r['code'], int(round(g * 100))), 'validation', r['location'], W2009,
                float(r['Rc_GV']), depth, g, 'Validation: %s (%s m), 2009, g = %.2f (Federico et al., 2010)'
                % (r['location'], r['altitude_m'], g), 0)
    W['FED_2009'] = {'W': W2009, 'period': ['2009-01-01', '2009-12-31'],
                     'note': 'annual mean; the dates of the measurements of Federico et al. (2010) were not published'}
    info = {'W': W, 'ground_depth': d, 'plane500_depth': d500}
    return C, info


def process(C, raw_folder, output_folder, P, sit, info):
    prov = {'generated_at': datetime.datetime.now().isoformat(timespec='seconds'),
            'program': 'PARMA 4.10 (Sato, 2015, PLoS ONE 10: e0144679; Sato, 2016, PLoS ONE 11: e0160390); '
                       'EXPACS: https://phits.jaea.go.jp/expacs/',
            'parma_licence': 'non-commercial use; cite Sato (2015, 2016) in any publication; contact nsed-expacs@jaea.go.jp',
            'sha256_subroutines_cpp': P.sha_sub, 'sha256_parma_driver_cpp': P.sha_driver,
            'sha256_input_databases': P.sha_input, 'W': info['W'],
            'depths_g_cm2': {'ground': info['ground_depth'], 'plane_500m': info['plane500_depth']},
            'spectra': {}}
    summary = []
    for c in C:
        raw = os.path.join(raw_folder, c['id'] + '_current.csv')
        head, data = read_csv_num(raw)
        E = [r[0] for r in data]
        col = {n: [r[i] for r in data] for i, n in enumerate(head)}
        dest = os.path.join(output_folder, c['id'] + '.csv')
        with open(dest, 'w', newline='\n') as f:
            f.write('# %s\n' % c['description'])
            f.write('# PARMA 4.10: W=%.4f Rc=%.3f GV depth=%.3f g/cm2 g=%.3f (mu=+1: downward)\n'
                    % (c['W'], c['Rc_GV'], c['depth_g_cm2'], c['g']))
            f.write('# units: n cm-2 s-1 MeV-1; J_down/J_up = currents through a horizontal plane\n')
            f.write('E_MeV,phi,phi_down,phi_up,J_down,J_up\n')
            for i in range(len(E)):
                f.write('%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n' % (E[i], col['phi'][i], col['phi_down'][i],
                                                            col['phi_up'][i], col['J_down'][i], col['J_up'][i]))
        ang = os.path.join(raw_folder, c['id'] + '_ang.csv')
        if c['role'] in ('minimal_source', 'scenario'):
            shutil.copy2(ang, os.path.join(output_folder, c['id'] + '_angular.csv'))
        integ = {}
        for name, a, b in BANDS:
            integ['phi_' + name] = integral(E, col['phi'], a, b)
            integ['Jdown_' + name] = integral(E, col['J_down'], a, b)
        c2 = dict(c)
        c2['integrals_n_cm2_s'] = integ
        c2['sha256_csv'] = sha256(dest)
        prov['spectra'][c['id']] = c2
        summary.append([c['id'], c['role'], c['site'], '%.3f' % c['W'], '%.3f' % c['Rc_GV'],
                        '%.2f' % c['depth_g_cm2'], '%.2f' % c['g']] +
                       ['%.5e' % integ['phi_' + n] for n, _, _ in BANDS] +
                       ['%.5e' % integ['Jdown_' + n] for n, _, _ in BANDS])
    # R0: spectrum of Gordon et al. (2004)/JEDEC used in the original campaign
    E0 = [1e-9 * 10 ** (i / 40.0) for i in range(0, 561)]
    with open(os.path.join(output_folder, 'R0_GORDON_JEDEC.csv'), 'w', newline='\n') as f:
        f.write('# R0: analytical fit of Gordon et al. (2004) / JEDEC JESD89A to the OMNIDIRECTIONAL flux\n')
        f.write('# measured at Yorktown Heights and scaled to NYC, sea level, mean solar modulation.\n')
        f.write('# In the original campaign it was sampled as the ENERGY spectrum of the plane source (>= 0.1 MeV, p(mu) ~ mu).\n')
        f.write('E_MeV,phi\n')
        for e in E0:
            f.write('%.6e,%.6e\n' % (e, phi_jedec(e)))
    integ0 = {('phi_' + n): integral(E0, [phi_jedec(e) for e in E0], max(a, 1e-3), b) for n, a, b in BANDS}
    prov['spectra']['R0_GORDON_JEDEC'] = {'id': 'R0_GORDON_JEDEC', 'role': 'original_source',
                                          'description': 'Gordon et al. (2004) / JEDEC JESD89A (eq. A-1 of the original pipeline)',
                                          'integrals_n_cm2_s': integ0}
    head = ['id', 'role', 'site', 'W', 'Rc_GV', 'depth_g_cm2', 'g'] + \
           ['phi_' + n for n, _, _ in BANDS] + ['Jdown_' + n for n, _, _ in BANDS]
    with open(os.path.join(output_folder, 'spectra_summary.csv'), 'w', newline='\n') as f:
        f.write(';'.join(head) + '\n')
        for r in summary:
            f.write(';'.join(r) + '\n')
    with open(os.path.join(output_folder, 'spectra_provenance.json'), 'w') as f:
        json.dump(prov, f, indent=1, ensure_ascii=False)
    return prov


def main():
    ap = argparse.ArgumentParser(description='Incident neutron spectra of the regional extension, computed with PARMA 4.10')
    ap.add_argument('--parma', required=True, help='folder of the C++ version of PARMA 4.10 (subroutines.cpp and input/)')
    ap.add_argument('--output', default=os.path.join(ROOT, 'spectra'))
    ap.add_argument('--build', default=os.path.join(tempfile.gettempdir(), 'parma_build'))
    a = ap.parse_args()
    sit = json.load(open(os.path.join(ROOT, 'data', 'sites_epochs.json'), encoding='utf-8'))
    P = Parma(a.parma, a.build)
    C, info = define_conditions(P, sit)
    raw = os.path.join(a.build, 'raw_output')
    P.spectra(C, raw)
    prov = process(C, raw, a.output, P, sit, info)
    print('%d spectra written to %s' % (len(prov['spectra']), a.output))
    for k in ('R1_NYC', 'R2_BA', 'R3_GO'):
        e = prov['spectra'][k]
        print('  %-8s W=%6.2f Rc=%5.2f GV d=%7.2f g/cm2  J_down(>0.1 MeV)=%.4e n/cm2/s'
              % (k, e['W'], e['Rc_GV'], e['depth_g_cm2'], e['integrals_n_cm2_s']['Jdown_above_0.1MeV']))


if __name__ == '__main__':
    main()

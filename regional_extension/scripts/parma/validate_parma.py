# -*- coding: utf-8 -*-
"""
Validation of the spectrum model (PARMA 4.10) used in the sources R1-R3.

  1. Reproduction of the sample outputs distributed with PARMA (if the PARMA folder and a C++ compiler are
     available): neutron flux of the Tokyo-Smin sample (39 conditions x 140 energies) and angular spectrum of the
     Ang-EnergyDep sample (Fortran version).
  2. Comparison with Brazilian measurements: Bonner spheres at Pico dos Dias (Pazianotto et al., 2017, Tables 8
     and 9) by energy band, and the altitude profile from 20 to 2400 m in south-eastern Brazil (Federico et al., 2010).
  3. Flux above 10 MeV in New York at sea level against the reference of Gordon et al. (2004) / JEDEC JESD89A
     (12.7 n cm-2 h-1 from the integral of the fit).
  4. Rc of the internal database of PARMA against OTSO (epoch of each site).

    python validate_parma.py [--parma <parma_cpp folder>] [--parma-f90 <parma folder>]
Writes spectra/parma_validation.json, spectra/parma_validation_PDO.csv and
spectra/parma_validation_Federico2010.csv.
"""
import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))


def read(id_):
    path = os.path.join(ROOT, 'spectra', id_ + '.csv')
    L = [l.strip() for l in open(path) if l.strip() and not l.startswith('#')]
    head = L[0].split(',')
    cols = {c: [] for c in head}
    for l in L[1:]:
        for c, v in zip(head, l.split(',')):
            cols[c].append(float(v))
    return cols


def band(cols, col, a, b):
    E, y = cols['E_MeV'], cols[col]
    s = 0.0
    for i in range(len(E) - 1):
        e0, e1 = E[i], E[i + 1]
        if e1 <= a or e0 >= b:
            continue
        lo, hi = max(e0, a), min(e1, b)
        f = lambda e: math.exp(math.log(max(y[i], 1e-300)) + math.log(e / e0) / math.log(e1 / e0) *
                               math.log(max(y[i + 1], 1e-300) / max(y[i], 1e-300)))
        s += 0.5 * (f(lo) * lo + f(hi) * hi) * math.log(hi / lo)
    return s


def parma_samples(cpp_folder, f90_folder):
    """Compiles main.cpp and the driver and compares with the sample outputs."""
    cxx = shutil.which('g++') or shutil.which('c++')
    if not cxx or not cpp_folder or not os.path.isfile(os.path.join(cpp_folder, 'subroutines.cpp')):
        return {'status': 'not run (no PARMA C++ or no compiler)'}
    tmp = tempfile.mkdtemp(prefix='parma_val_')
    try:
        for d in ('Condition', 'dcc'):
            shutil.copytree(os.path.join(cpp_folder, d), os.path.join(tmp, d))
        for d in ('SpecOut', 'DoseOut', 'AngOut'):
            os.makedirs(os.path.join(tmp, d), exist_ok=True)
        src = open(os.path.join(cpp_folder, 'main.cpp')).read().replace(
            'string condition = "Ang-EnergyDep";', 'string condition = "Tokyo-Smin";')
        open(os.path.join(tmp, 'main_tokyo.cpp'), 'w').write(src)
        subprocess.check_call([cxx, '-O2', '-o', os.path.join(tmp, 'pm'), os.path.join(tmp, 'main_tokyo.cpp'),
                               os.path.join(cpp_folder, 'subroutines.cpp')])
        subprocess.check_call([cxx, '-O2', '-o', os.path.join(tmp, 'drv'), os.path.join(HERE, 'parma_driver.cpp'),
                               os.path.join(cpp_folder, 'subroutines.cpp')])
        # PARMA reads input/ relative to the current folder
        os.symlink(os.path.join(cpp_folder, 'input'), os.path.join(tmp, 'input')) if hasattr(os, 'symlink') else \
            shutil.copytree(os.path.join(cpp_folder, 'input'), os.path.join(tmp, 'input'))
        subprocess.check_call([os.path.join(tmp, 'pm')], cwd=tmp, stdout=subprocess.DEVNULL)

        def blocks(fn):
            bl, cur = [], None
            for line in open(fn, encoding='latin-1'):
                if 'New condition' in line:
                    cur = []
                    bl.append(cur)
                    continue
                if cur is None:
                    continue
                t = line.split()
                try:
                    v = [float(x) for x in t]
                except ValueError:
                    continue
                if len(v) == 35:
                    cur.append(v)
            return bl
        A = blocks(os.path.join(tmp, 'SpecOut', 'Tokyo-Smin.out'))
        B = blocks(os.path.join(cpp_folder, 'SpecOut', 'Tokyo-Smin.out'))
        maxrel, n = 0.0, 0
        for a, b in zip(A, B):
            for ra, rb in zip(a, b):
                x, y = ra[1], rb[1]
                if x or y:
                    maxrel = max(maxrel, abs(x - y) / max(abs(x), abs(y)))
                    n += 1
        out = {'tokyo_smin_neutrons': {'conditions': len(A), 'values': n, 'max_rel_diff': maxrel}}
        f90 = os.path.join(f90_folder or '', 'AngOut', 'Ang-EnergyDep-neutro.out')
        if os.path.exists(f90):
            path = os.path.join(tmp, 'ang.txt')
            subprocess.check_call([os.path.join(tmp, 'drv'), 'angsample', '34.0', '11.4', '1030.0', '0.15', path], cwd=tmp)
            mine = [[float(x) for x in l.split()] for l in open(path)]
            ref, cur = [], None
            for line in open(f90):
                if line.strip().startswith('W='):
                    cur = []
                    ref.append(cur)
                    continue
                try:
                    v = [float(x) for x in line.split()]
                except ValueError:
                    continue
                if cur is not None and len(v) == 102 and not (v[0] == 1 and v[1] == 2):
                    cur.append(v)
            ref = ref[0]
            mu = [-1 + 0.02 * j for j in range(101)]
            mx_low, mx_down, jdn = 0.0, 0.0, 0.0
            for rm, rr in zip(mine, ref):
                for j in range(101):
                    a, b = rm[j + 1], rr[j + 1]
                    d = abs(a - b) / max(abs(b), 1e-30)
                    if rm[0] < 70.0:
                        mx_low = max(mx_low, d)
                    if mu[j] >= 0:
                        mx_down = max(mx_down, d)
                w = [0.01 if j in (0, 100) else 0.02 for j in range(101)]
                ja = sum(rm[j + 1] * mu[j] * w[j] for j in range(50, 101))
                jb = sum(rr[j + 1] * mu[j] * w[j] for j in range(50, 101))
                jdn = max(jdn, abs(ja - jb) / jb)
            out['ang_energydep_neutrons'] = {'max_diff_below_70MeV': mx_low, 'max_diff_downward_hemisphere': mx_down,
                                             'max_diff_J_down': jdn,
                                             'note': 'sample output of the Fortran version; differences only above 70 MeV, '
                                                     'mostly in upward directions (very low flux)'}
        out['status'] = 'run'
        return out
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def federico():
    """Altitude profile in south-eastern Brazil (20-2400 m, Rc ~ 10 GV, 2009): Federico et al. (2010).
    Compares the total flux (Bonner spheres) and, as a ratio to the 2400 m site, the long counter
    (pointing to the zenith; it measures mostly fast neutrons) with PARMA 4.10."""
    sys.path.insert(0, HERE)
    from generate_parma_spectra import read_federico
    locations = read_federico()
    lines, tot = [], {}
    for r in locations:
        for g in ('010', '015', '020'):
            c = read('V_FED_%s_g%s' % (r['code'], g))
            t = band(c, 'phi', 1e-9, 1e5) / 1e-2           # in 1e-2 n cm-2 s-1, as in Table 2
            a01 = band(c, 'phi', 0.1, 1e5) / 1e-2
            tot[(r['code'], g)] = (t, a01)
            meas, unc, exp_ = float(r['measured_flux']), float(r['error']), float(r['EXPACS_g' + g])
            lines.append([r['location'], r['altitude_m'], 'g=0.%s' % g[1:], '%.3f' % t, '%.2f' % exp_, '%.2f' % meas,
                          '%.2f' % unc, '%.1f' % ((t - meas) / unc), '%.3f' % (t / meas), '%.3f' % (t / exp_)])
    # altitude ratios relative to Itatiaia (2400 m), g = 0.15
    ref = [r for r in locations if r['code'] == 'ITT'][0]
    lc_ref, slc_ref = float(ref['long_counter_cps']), float(ref['long_counter_error'])
    ratios = []
    for r in locations:
        lc, slc = float(r['long_counter_cps']), float(r['long_counter_error'])
        rl = lc / lc_ref
        srl = rl * math.sqrt((slc / lc) ** 2 + (slc_ref / lc_ref) ** 2) if r is not ref else 0.0
        rb = float(r['measured_flux']) / float(ref['measured_flux'])
        re_ = float(r['EXPACS_g015']) / float(ref['EXPACS_g015'])
        rp = tot[(r['code'], '015')][0] / tot[('ITT', '015')][0]
        rp01 = tot[(r['code'], '015')][1] / tot[('ITT', '015')][1]
        ratios.append({'location': r['location'], 'altitude_m': float(r['altitude_m']), 'Bonner_total': rb,
                       'long_counter': rl, 'sigma_long_counter': srl, 'EXPACS_total_g015': re_,
                       'PARMA_total_g015': rp, 'PARMA_above_0.1MeV_g015': rp01,
                       'z_long_counter_vs_PARMA_above_0.1MeV': ((rl - rp01) / srl) if srl else None})
    with open(os.path.join(ROOT, 'spectra', 'parma_validation_Federico2010.csv'), 'w', encoding='utf-8-sig') as f:
        f.write('location;altitude (m);g (ground water fraction);PARMA 4.10 total (1e-2 n/cm2/s);EXPACS 2.15 (Federico 2010);'
                'measured (Bonner);uncertainty;(PARMA - measured)/uncertainty;PARMA/measured;PARMA/EXPACS 2.15\n')
        for l in lines:
            f.write(';'.join(l) + '\n')
        f.write('\nratio to the 2400 m site (g = 0.15);altitude (m);Bonner total;long counter;sigma;'
                'EXPACS 2.15 total;PARMA total;PARMA > 0.1 MeV;z long counter vs PARMA > 0.1 MeV\n')
        for x in ratios:
            f.write('%s;%.0f;%.3f;%.3f;%.3f;%.3f;%.3f;%.3f;%s\n' % (
                x['location'], x['altitude_m'], x['Bonner_total'], x['long_counter'], x['sigma_long_counter'],
                x['EXPACS_total_g015'], x['PARMA_total_g015'], x['PARMA_above_0.1MeV_g015'],
                '%.2f' % x['z_long_counter_vs_PARMA_above_0.1MeV'] if x['z_long_counter_vs_PARMA_above_0.1MeV'] is not None else '-'))
    pm = {r['location']: [float(l[8]) for l in lines if l[0] == r['location']] for r in locations}
    # gain from 20 m to 680 m (the altitude range of the Bahia and Goias sites)
    ilb = [r for r in locations if r['code'] == 'ILB'][0]
    sjc = [r for r in locations if r['code'] == 'SJC'][0]
    a, sa = float(sjc['long_counter_cps']), float(sjc['long_counter_error'])
    b, sb = float(ilb['long_counter_cps']), float(ilb['long_counter_error'])
    lc = a / b
    slc = lc * math.sqrt((sa / a) ** 2 + (sb / b) ** 2)
    pr = tot[('SJC', '015')][1] / tot[('ILB', '015')][1]
    gain = {'long_counter': lc, 'sigma': slc, 'PARMA_above_0.1MeV_g015': pr, 'z': (lc - pr) / slc,
            'Bonner_total': float(sjc['measured_flux']) / float(ilb['measured_flux']),
            'EXPACS_total_g015': float(sjc['EXPACS_g015']) / float(ilb['EXPACS_g015'])}
    with open(os.path.join(ROOT, 'spectra', 'parma_validation_Federico2010.csv'), 'a', encoding='utf-8') as f:
        f.write('\ngain 20 m -> 680 m (Sao Jose dos Campos / Ilhabela);long counter;sigma;PARMA > 0.1 MeV;z;'
                'Bonner total;EXPACS 2.15 total\n')
        f.write('SJC/ILB;%.3f;%.3f;%.3f;%.2f;%.3f;%.3f\n' % (lc, slc, pr, gain['z'], gain['Bonner_total'],
                                                           gain['EXPACS_total_g015']))
    return {'source': 'Federico et al. (2010), Radiat. Meas. 45: 1526-1528, Tables 1 and 2',
            'W_used': 'mean of 2009 (dates of the measurements not published)',
            'PARMA_over_measured_total': {k: [min(v), max(v)] for k, v in pm.items()},
            'altitude_ratios_ref_2400m': ratios,
            'gain_20m_to_680m': gain,
            'note': 'The authors attribute the excess measured at low altitude (Bonner spheres) to thermal neutrons '
                    'of the local environment and note that the long counter largely agrees with EXPACS.',
            'table': 'spectra/parma_validation_Federico2010.csv'}


def main():
    ap = argparse.ArgumentParser(description='Validation of the PARMA 4.10 spectra used in the regional extension')
    ap.add_argument('--parma', default=None, help='folder of the C++ version of PARMA 4.10 (optional: sample outputs)')
    ap.add_argument('--parma-f90', default=None, help='folder of the Fortran version of PARMA (optional: angular sample)')
    a = ap.parse_args()
    res = {'parma_samples': parma_samples(a.parma, a.parma_f90)}
    # Pico dos Dias
    tab = [l.strip().split(';') for l in open(os.path.join(ROOT, 'data', 'literature', 'pazianotto2017_PDO_tables8_9.csv'))
           if l.strip() and not l.startswith('#')]
    head = tab[0]
    ref = {(r[0], r[1]): dict(zip(head, r)) for r in tab[1:]}
    bands = [('thermal', 2e-9, 5.5e-7), ('epithermal', 5.5e-7, 0.1), ('evaporation', 0.1, 20.0),
             ('cascade', 20.0, 1e5), ('total', 2e-9, 1e5)]
    lines = []
    for year in ('2009', '2015'):
        for g in ('010', '015', '020', '030'):
            c = read('V_PDO%s_g%s' % (year, g))
            for name, x0, x1 in bands:
                v = band(c, 'phi', x0, x1)
                r = ref[(year, name)]
                meas, unc, exp_ = float(r['measured']), float(r['measured_uncertainty']), float(r['EXPACS'])
                lines.append([year, 'g=0.%s' % g[1:], name, '%.3e' % v, '%.3e' % exp_, '%.3e' % meas, '%.3e' % unc,
                              '%.2f' % ((v - meas) / unc), '%.3f' % (v / exp_)])
    with open(os.path.join(ROOT, 'spectra', 'parma_validation_PDO.csv'), 'w', encoding='utf-8-sig') as f:
        f.write('year;g (ground water fraction);band;this work (n/cm2/s);EXPACS in Pazianotto 2017;measured;uncertainty;'
                '(this work - measured)/uncertainty;this work/EXPACS\n')
        for l in lines:
            f.write(';'.join(l) + '\n')
    # summary: bands > 0.1 MeV (those that enter the MCNP source)
    summary = {}
    for year in ('2009', '2015'):
        for name in ('evaporation', 'cascade'):
            zs = [float(l[7]) for l in lines if l[0] == year and l[2] == name]
            rs = [float(l[8]) for l in lines if l[0] == year and l[2] == name]
            summary['%s_%s' % (year, name)] = {'z_min': min(zs), 'z_max': max(zs),
                                               'ratio_EXPACS_min': min(rs), 'ratio_EXPACS_max': max(rs)}
    res['pico_dos_dias'] = {'source': 'Pazianotto et al. (2017), Tables 8 and 9', 'summary_above_0.1MeV': summary,
                            'table': 'spectra/parma_validation_PDO.csv'}
    res['federico_2010'] = federico()
    # Gordon / JEDEC: > 10 MeV in NYC
    import math as _m
    def jedec(E):
        L = _m.log(E)
        return 1.006e-6 * _m.exp(-0.35 * L * L + 2.1451 * L) + 1.011e-3 * _m.exp(-0.4106 * L * L - 0.667 * L)
    n = 4000
    la, lb = _m.log(10.0), _m.log(1e4)
    gj = sum(jedec(_m.exp(la + (i + 0.5) * (lb - la) / n)) * _m.exp(la + (i + 0.5) * (lb - la) / n) * (lb - la) / n
             for i in range(n)) * 3600
    c = read('G1_NYC_ground_g015')
    gp = band(c, 'phi', 10.0, 1e4) * 3600
    res['gordon_jedec_above_10MeV'] = {'JEDEC_n_cm2_h': gj, 'PARMA_NYC_nov2002_g015_n_cm2_h': gp, 'ratio': gp / gj,
                                       'note': 'Gordon et al. (2004): reference at mean solar modulation; '
                                               'PARMA computed for November 2002 (W = 104)'}
    sit = json.load(open(os.path.join(ROOT, 'data', 'sites_epochs.json'), encoding='utf-8'))['sites']
    res['Rc_PARMA_vs_OTSO'] = {k: {'OTSO': v['Rc_GV'], 'PARMA_database': v.get('Rc_parma_db_GV')}
                               for k, v in sit.items() if v.get('Rc_parma_db_GV')}
    json.dump(res, open(os.path.join(ROOT, 'spectra', 'parma_validation.json'), 'w'), indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False)[:3000])


if __name__ == '__main__':
    main()

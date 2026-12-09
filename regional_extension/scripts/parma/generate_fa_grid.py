# -*- coding: utf-8 -*-
"""
Grid of the incident intensity factor F_A of PARMA 4.10 as a function of cutoff rigidity and altitude (diagram of
Fig. 8b of the article) and decomposition of the F_A of the sites into "rigidity only" and "altitude only".

F_A(Rc, z) = J_down(Rc, z) / J_down(2.15 GV, sea level), with J_down the downward current above 0.1 MeV in the free
atmosphere (g = 10), the same definitions as parma_driver.cpp and Effect A (effect_A_intensity.csv). The solar
modulation is a single one for the whole grid: the mean of those of the two sites (W of Bahia and of Goias in
spectra/spectra_provenance.json), so that the grid serves both.

Decomposition (path of Fig. 8b): New York (2.15 GV, 0 m) -> rigidity of the site at sea level ("rigidity only")
-> altitude of the site at the rigidity of the site ("altitude only"); the product is the F_A of the site.
Check: with the W of each site and the atmospheric depth of the ground at the site, the program reproduces the PARMA
F_A of effect_A_intensity.csv (Table S11).

PARMA is not redistributed. Like generate_parma_spectra.py, the program compiles parma_grid.cpp together with the
ORIGINAL subroutines.cpp of the PARMA folder (g++ is needed) and runs in a few seconds:

    python scripts/parma/generate_fa_grid.py --parma <parma_cpp folder>

Outputs: tables/effect_A_parma_grid.csv (grid and points of the sites) and tables/effect_A_parma_grid.json
(W, decomposition, check and sha256 of the codes).
"""
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))

RC_GRID = [0.5 * i for i in range(33)]            # 0 to 16 GV
ALT_GRID = [0.05 * i for i in range(31)]          # 0 to 1.5 km
SITES = {'BA': (11.39, 0.723), 'GO': (10.83, 0.801)}   # Rc (GV, OTSO) and altitude (km), as in sites_epochs.json
RC_REF = 2.15


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def compile_grid(parma_folder, build_folder):
    sub = os.path.join(parma_folder, 'subroutines.cpp')
    if not os.path.isfile(sub) or not os.path.isdir(os.path.join(parma_folder, 'input')):
        raise SystemExit('PARMA (C++) not found in %s (expected subroutines.cpp and input/)' % parma_folder)
    cxx = shutil.which('g++') or shutil.which('c++') or shutil.which('clang++')
    if not cxx:
        raise SystemExit('C++ compiler (g++) not found. The grid distributed in tables/ remains valid.')
    os.makedirs(build_folder, exist_ok=True)
    exe = os.path.join(build_folder, 'parma_grid' + ('.exe' if os.name == 'nt' else ''))
    subprocess.check_call([cxx, '-O2', '-o', exe, os.path.join(HERE, 'parma_grid.cpp'), sub])
    return exe, sha256(sub)


def run(exe, parma_folder, build_folder, W, lines, name):
    """Runs the program (PARMA reads input/ relative to the current folder) and returns {label: row of the CSV}."""
    cond = os.path.join(build_folder, name + '_conditions.txt')
    out = os.path.join(build_folder, name + '.csv')
    with open(cond, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    with open(cond) as f:
        subprocess.check_call([exe, '%.4f' % W, '10', out], stdin=f, cwd=parma_folder)
    return {r['label']: r for r in csv.DictReader(open(out))}


def main():
    ap = argparse.ArgumentParser(description='Grid of the PARMA intensity factor F_A (Fig. 8b)')
    ap.add_argument('--parma', required=True, help='folder of the C++ version of PARMA 4.10 (subroutines.cpp and input/)')
    ap.add_argument('--provenance', default=os.path.join(ROOT, 'spectra', 'spectra_provenance.json'))
    ap.add_argument('--tables', default=os.path.join(ROOT, 'tables'))
    ap.add_argument('--build', default=os.path.join(tempfile.gettempdir(), 'parma_build'))
    a = ap.parse_args()
    parma_folder = os.path.abspath(a.parma)

    prov = json.load(open(a.provenance, encoding='utf-8'))
    W_site = {s: prov['W'][s]['W'] for s in SITES}
    d_ground = prov['depths_g_cm2']['ground']
    W = 0.5 * (W_site['BA'] + W_site['GO'])

    exe, sha_sub = compile_grid(parma_folder, a.build)

    # grid with a single W; atmospheric depth of the PARMA standard atmosphere at the altitude (getdcpp)
    lines = ['NYC_ref %.2f 0.0' % RC_REF]
    for rc in RC_GRID:
        for z in ALT_GRID:
            lines.append('g_%.2f_%.3f %.4f %.5f' % (rc, z, rc, z))
    for s, (rc, z) in SITES.items():
        lines += ['NYC_alt%s %.2f %.5f' % (s, RC_REF, z), '%s_sealevel %.2f 0.0' % (s, rc), '%s_site %.2f %.5f' % (s, rc, z)]
    G = run(exe, parma_folder, a.build, W, lines, 'fa_grid')
    ref = float(G['NYC_ref']['J_down_gt_0.1MeV'])

    os.makedirs(a.tables, exist_ok=True)
    csv_path = os.path.join(a.tables, 'effect_A_parma_grid.csv')
    with open(csv_path, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter=';')
        w.writerow(['label', 'W', 'Rc_GV', 'altitude_m', 'depth_g_cm2', 'J_down_above_0.1MeV (cm-2 s-1)',
                    'F_A (relative to 2.15 GV at sea level, same W)'])
        for k, r in G.items():
            w.writerow([k, r['W'], r['Rc_GV'], '%.0f' % (1000 * float(r['alt_km'])), r['depth_g_cm2'],
                        r['J_down_gt_0.1MeV'], '%.5f' % (float(r['J_down_gt_0.1MeV']) / ref)])

    J = lambda k: float(G[k]['J_down_gt_0.1MeV']) / ref
    decomp = {'W': round(W, 2)}
    for s in SITES:
        decomp[s] = dict(rigidity_only_sea_level=round(J(s + '_sealevel'), 3),
                         altitude_only_at_site_rigidity=round(J(s + '_site') / J(s + '_sealevel'), 3),
                         altitude_only_at_2_15GV=round(J('NYC_alt' + s), 3),
                         site=round(J(s + '_site'), 3))

    # check: W and ground depth of each site -> must reproduce the PARMA factor of Table S11
    efA = {}
    efa_path = os.path.join(a.tables, 'effect_A_intensity.csv')
    if os.path.isfile(efa_path):
        with open(efa_path, encoding='utf-8-sig') as f:
            for r in csv.DictReader([l for l in f if l.strip()], delimiter=';'):
                if r['method'].startswith('PARMA J_down'):
                    efA[r['site']] = float(r['factor (site / sea-level reference)'])
    check = {}
    for s, (rc, z) in SITES.items():
        C = run(exe, parma_folder, a.build, W_site[s],
                ['NYC_ref %.2f -999 %.6f' % (RC_REF, d_ground['NYC']), '%s_site %.2f -999 %.6f' % (s, rc, d_ground[s])],
                'check_' + s)
        F = float(C[s + '_site']['J_down_gt_0.1MeV']) / float(C['NYC_ref']['J_down_gt_0.1MeV'])
        check[s] = dict(W=round(W_site[s], 2), F_A_program=round(F, 4),
                        F_A_table_S11=round(efA[s], 4) if s in efA else None,
                        difference_pct=round(100 * (F / efA[s] - 1), 3) if s in efA else None)

    out = dict(description='F_A of PARMA 4.10 (J_down > 0.1 MeV, g = 10) relative to 2.15 GV at sea level, with the '
                           'same W; grid of Rc 0-16 GV (step 0.5) and altitude 0-1500 m (step 50 m) with the '
                           'atmospheric depth of the PARMA standard atmosphere; W = mean of the W of the two sites',
               W_sites={s: round(v, 2) for s, v in W_site.items()}, decomposition=decomp, check=check,
               sha256_subroutines_cpp=sha_sub, sha256_parma_grid_cpp=sha256(os.path.join(HERE, 'parma_grid.cpp')))
    json.dump(out, open(os.path.join(a.tables, 'effect_A_parma_grid.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('grid:', csv_path, '(%d rows)' % len(G))
    print('decomposition:', json.dumps(decomp, ensure_ascii=False))
    print('check        :', json.dumps(check, ensure_ascii=False))


if __name__ == '__main__':
    main()

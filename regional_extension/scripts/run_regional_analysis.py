# -*- coding: utf-8 -*-
"""
Regional analysis recomputed from the stored runs (mctal + meta.json of regional_extension/runs and of
mcnp_simulations/runs), without MCNP and without PARMA.

Rebuilds the tables of regional_extension/tables that come from this analysis:

  effect_A_intensity.csv/.json   intensity factor F_A by three methods (from the PARMA spectra of spectra/)
  regional_cases.csv, effect_B_ratios.csv, effect_B_shape.csv, irrigation.csv, sites_irrigation.csv,
  reproduction_TableS4.csv, universal_wH.csv, desilets_uts.csv, D86.csv, energy_groups.csv,
  groups_folded_vs_direct.csv, extended_campaign.csv

(effect_A_parma_grid.csv/.json are written by scripts/parma/generate_fa_grid.py and need PARMA.)

Usage (from any folder):
    python run_regional_analysis.py             recomputes into a temporary folder and compares with tables/
                                                (nothing is written in the package)
    python run_regional_analysis.py --out DIR   writes the recomputed tables to DIR/tables and compares
    python run_regional_analysis.py --write     rewrites regional_extension/tables
Needs numpy and scipy. The exit code is 0 when every recomputed table equals the stored one.

After --write, the numbers of the article are rebuilt with scripts/regional/article_numbers.py,
si_tables.py and article_figure_data.py.
"""
import argparse
import csv
import json
import os
import shutil
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from regional import common as C                      # noqa: E402
from regional import effect_a, regional_analysis      # noqa: E402
from regional.config import Config                    # noqa: E402

FROM_PARMA = ('effect_A_parma_grid.csv', 'effect_A_parma_grid.json')


def _cells(path):
    with open(path, encoding='utf-8-sig', newline='') as f:
        return list(csv.reader(f, delimiter=';'))


def _numbers(x, out):
    if isinstance(x, bool) or x is None or isinstance(x, str):
        return
    if isinstance(x, (int, float)):
        out.append(float(x))
    elif isinstance(x, dict):
        for v in x.values():
            _numbers(v, out)
    elif isinstance(x, list):
        for v in x:
            _numbers(v, out)


def compare(new, stored):
    """(verdict, detail) of a recomputed file against the stored one."""
    if not os.path.exists(stored):
        return 'NOT STORED', ''
    if open(new, 'rb').read() == open(stored, 'rb').read():
        return 'identical', ''
    worst, n_diff = 0.0, 0
    if new.endswith('.json'):
        a, b = json.load(open(new, encoding='utf-8')), json.load(open(stored, encoding='utf-8'))
        if a == b:
            return 'identical', 'same content, different line endings'
        x, y = [], []
        _numbers(a, x)
        _numbers(b, y)
        pairs = list(zip(x, y)) if len(x) == len(y) else None
    else:
        a, b = _cells(new), _cells(stored)
        if len(a) != len(b) or any(len(r) != len(s) for r, s in zip(a, b)):
            return 'DIFFERENT', 'different numbers of rows or columns'
        pairs = []
        for r, s in zip(a, b):
            for u, v in zip(r, s):
                if u == v:
                    continue
                try:
                    pairs.append((float(u), float(v)))
                except ValueError:
                    return 'DIFFERENT', 'cell %r instead of %r' % (u, v)
    if pairs is None:
        return 'DIFFERENT', 'different structure'
    for u, v in pairs:
        if u != v and not (u != u and v != v):
            n_diff += 1
            worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1e-300))
    return 'DIFFERENT', '%d numbers differ, largest relative difference %.2e' % (n_diff, worst)


def main():
    ap = argparse.ArgumentParser(description='Regional analysis recomputed from the stored runs')
    ap.add_argument('--out', default=None, help='folder that receives the recomputed tables (in a subfolder tables/)')
    ap.add_argument('--write', action='store_true', help='rewrite regional_extension/tables')
    args = ap.parse_args()
    temporary = None
    if args.write:
        out = C.ROOT
    elif args.out:
        out = os.path.abspath(args.out)
    else:
        out = temporary = tempfile.mkdtemp(prefix='regional_tables_')
    stored = tempfile.mkdtemp(prefix='regional_tables_stored_') if args.write else None
    if stored:                                   # the stored tables, for the comparison after rewriting
        for name in os.listdir(C.FOLDERS['tables']):
            shutil.copy2(os.path.join(C.FOLDERS['tables'], name), stored)
    C.set_output(out)
    bad = 0
    try:
        conf = Config()
        warnings = []
        efA = effect_a.compute()
        res = regional_analysis.analyse(conf, efA, warnings.append)
        for w in warnings:
            print('warning:', w)
        if res is None:
            return 1
        print('%d regional runs read from %s' % (len(res['D'].reg), C.CAMPAIGN['runs']))
        s4 = res.get('S4') or {}
        if s4:
            print('Table S4 reproduced with R0: %d of %d rows equal within the published rounding'
                  % (s4['equal'], s4['n']))
        new_dir = C.OUTPUT['tables']
        ref_dir = stored or C.FOLDERS['tables']
        names = sorted(set(os.listdir(new_dir)) | set(os.listdir(ref_dir)))
        for name in names:
            if name in FROM_PARMA:
                print('%-32s not recomputed here (written by scripts/parma/generate_fa_grid.py; needs PARMA)' % name)
                continue
            if not os.path.exists(os.path.join(new_dir, name)):
                print('%-32s NOT RECOMPUTED' % name)
                bad += 1
                continue
            verdict, detail = compare(os.path.join(new_dir, name), os.path.join(ref_dir, name))
            bad += verdict != 'identical'
            print('%-32s %s%s' % (name, {'identical': 'identical to the stored table',
                                         'DIFFERENT': 'DIFFERENT from the stored table',
                                         'NOT STORED': 'no stored table'}[verdict],
                                  (' (%s)' % detail) if detail else ''))
        if not temporary:
            print('tables written to', new_dir)
    finally:
        for d in (temporary, stored):
            if d:
                shutil.rmtree(d, ignore_errors=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())

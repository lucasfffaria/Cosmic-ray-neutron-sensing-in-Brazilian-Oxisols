# -*- coding: utf-8 -*-
"""
Validation tests of the regional extension recomputed from the package, without MCNP.

Stage A (tests A1-A9; see regional/validation.py) regenerates the 191 regional decks and the R0 decks they are
paired with, compares them with the stored input.i files, checks materials, spectra and deck syntax, and
recomputes the published numbers of the original cases from their MCTAL files. With --stage-b the tests B2-B4
(source sampling, S1 replica, S8 trends) are recomputed from the mctal files of the stored validation runs;
B1 (mcnp6 ix) needs MCNP and is reported as 'not verifiable'.

Usage (from any folder):
    python run_validation.py                    writes to a temporary folder and compares with validation/ and
                                                materials/ (nothing is written in the package)
    python run_validation.py --out DIR          writes validation_stage_A.md/.json and materials_summary.csv
                                                under DIR and compares
    python run_validation.py --stage-b          also recomputes B2-B4 from the stored runs
    python run_validation.py --xsdir FILE       also checks the tables of the decks in an xsdir file (test A5)
The exit code is 0 when every test has the status of the stored record.

The stored records were written when the campaign was run. A1 and A2 were then SHA-256 and hash comparisons of
the code and of the regenerated decks; here they compare the cards of the regenerated decks with the stored
input.i (see regional/validation.py), so their detail text differs from the stored one.
"""
import argparse
import os
import shutil
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from regional import common as C                      # noqa: E402
from regional import validation as V                  # noqa: E402
from regional.config import Config                    # noqa: E402

REDEFINED = {'A1': 'redefined after the translation of the code: card-by-card comparison with the stored decks',
             'A2': 'redefined after the translation of the code: card-by-card comparison with the stored decks',
             'B1': 'needs MCNP: not recomputed here'}


def _numbers(x, out):
    if isinstance(x, bool) or x is None or isinstance(x, str):
        return out
    if isinstance(x, (int, float)):
        out.append(float(x))
    elif isinstance(x, dict):
        for v in x.values():
            _numbers(v, out)
    elif isinstance(x, list):
        for v in x:
            _numbers(v, out)
    return out


def compare(result, stored_json):
    """Prints one line per test; returns the number of tests whose status differs from the stored record."""
    stored = {t['code']: t for t in (C.read_json(stored_json, {}) or {}).get('tests', [])}
    bad = 0
    for t in result.tests:
        s = stored.get(t['code'])
        if s is None:
            print('  %s  %-14s no stored record' % (t['code'], t['status']))
            continue
        if t['code'] in REDEFINED:
            same = t['status'] == s['status'] or t['code'] == 'B1'
            note = REDEFINED[t['code']]
        else:
            same = t['status'] == s['status']
            if not same:
                note = 'STATUS DIFFERS from the stored record (%s)' % s['status']
            elif str(t['detail']) == str(s['detail']):
                note = 'same status and detail as the stored record'
            else:
                a, b = _numbers(t['data'], []), _numbers(s['data'], [])
                worst = max([abs(u - v) / max(abs(u), abs(v), 1e-300) for u, v in zip(a, b) if u != v] or [0.0])
                note = 'same status; detail text differs (largest relative difference of the data: %.1e)' % worst
        bad += not same
        print('  %s  %-14s %s' % (t['code'], t['status'], note))
        if t['code'] in REDEFINED or not same:
            print('      now:    %s' % str(t['detail'])[:400])
            print('      stored: %s' % str(s['detail'])[:400])
    return bad


def main():
    ap = argparse.ArgumentParser(description='Validation tests of the regional extension, without MCNP')
    ap.add_argument('--out', default=None, help='folder that receives validation/ and materials/')
    ap.add_argument('--xsdir', default=None, help='xsdir file for test A5')
    ap.add_argument('--stage-b', action='store_true', help='recompute B2-B4 from the stored validation runs')
    args = ap.parse_args()
    temporary = None if args.out else tempfile.mkdtemp(prefix='regional_validation_')
    out = os.path.abspath(args.out) if args.out else temporary
    if os.path.normcase(out) == os.path.normcase(C.ROOT):
        raise SystemExit('the stored validation records are not overwritten: choose another --out folder')
    C.set_output(out)
    bad = 0
    try:
        conf = Config()
        a = V.stage_a(conf, args.xsdir)
        for w in a['warnings']:
            print('warning:', w)
        a['result'].save('validation_stage_A')
        print('Stage A: %d decks generated, tables "%s"' % (len(a['items']), a['tables']))
        bad += compare(a['result'], os.path.join(C.FOLDERS['validation'], 'validation_stage_A.json'))
        new = C.output_path('materials', 'materials_summary.csv')
        ref = os.path.join(C.FOLDERS['materials'], 'materials_summary.csv')
        same = open(new, 'rb').read() == open(ref, 'rb').read()
        bad += not same
        print('  materials_summary.csv %s' % ('identical to the stored table' if same else 'DIFFERENT from the stored table'))
        if args.stage_b:
            b = V.stage_b(conf)
            b.save('validation_stage_B')
            print('Stage B (from the stored runs):')
            bad += compare(b, os.path.join(C.FOLDERS['validation'], 'validation_stage_B.json'))
        if not temporary:
            print('written to', out)
    finally:
        if temporary:
            shutil.rmtree(temporary, ignore_errors=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())

"""Campaign tables rebuilt from the stored runs (mctal + meta.json of mcnp_simulations/runs), without MCNP:

  crns_cases.csv    counts per case at 1.5 m (bands, THL and Franz windows, modelled detector), D86 and z*
  franz_hmf.csv     N/Ns against the hydrogen molar fraction of Franz et al. (2013)
  atmosphere.csv    atmospheric runs (S6) relative to the base cases
  profiles.csv      two-layer profiles (S4)
  detector_drf.csv  response function of the modelled detector (C1)
  gamma_test.csv    photon transmission against Beer-Lambert (T0)

Usage:  python campaign_tables.py            compares the rebuilt tables with the stored ones (nothing is written)
        python campaign_tables.py --write    rewrites mcnp_simulations/analysis/*.csv
        python campaign_tables.py --out DIR  writes the tables to DIR
"""
import os as _os  # paths relative to the root of the supplementary material
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
import sys, os
P = _os.path.join(_ROOT, 'code', 'model')
sys.path.insert(0, P)
from crns import analysis as A
from crns import soils as S
from crns import util

D = _os.path.join(_ROOT, 'mcnp_simulations')


def build():
    cfg = util.load_settings(os.path.join(P, 'settings.py'))
    soil_db, _ = S.load_soil_db(os.path.join(P, 'soil_data'))
    state = util.read_json(os.path.join(D, 'run_state.json'), {}) or {}
    runs = os.path.join(D, 'runs')
    cases, warnings = A.load_cases([runs], state, runs)
    tables = A.campaign_tables(cases, os.path.join(P, 'soil_data', 'lbnl', 'XCOMdata.csv'),
                               float(cfg['GAMMA'].get('tolerance', 0.02)), soil_db, warnings)
    return cases, tables, warnings


if __name__ == '__main__':
    cases, tables, warnings = build()
    print('%d runs read; tables: %s' % (len(cases), ', '.join('%s (%d rows)' % (k, len(v[1])) for k, v in tables.items())))
    for w in warnings:
        print('warning:', w)
    out = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else (os.path.join(D, 'analysis') if '--write' in sys.argv else None)
    if out:
        for name, (header, rows) in tables.items():
            util.save_csv(os.path.join(out, name + '.csv'), header, rows)
        print('written to', out)
    else:
        import csv
        bad = 0
        for name, (header, rows) in tables.items():
            stored = list(csv.reader(open(os.path.join(D, 'analysis', name + '.csv'), encoding='utf-8-sig', newline=''), delimiter=';'))
            new = [list(header)] + [[str(util._fmt_csv(v)) for v in r] for r in rows]
            same = stored == new
            bad += not same
            print('%-16s %s (%d rows)' % (name, 'identical to the stored table' if same else 'DIFFERENT from the stored table', len(rows)))
        sys.exit(1 if bad else 0)

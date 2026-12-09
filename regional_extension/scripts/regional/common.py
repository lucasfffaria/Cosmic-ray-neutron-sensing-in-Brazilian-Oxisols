# -*- coding: utf-8 -*-
"""Paths, constants and helpers shared by the modules of the regional extension (standard library only)."""
import csv
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
ROOT = os.path.dirname(SCRIPTS)                       # regional_extension
PACKAGE = os.path.dirname(ROOT)                       # Supplementary_Material
# Model library of the article (crns package, soil database and physics settings) and the original campaign of
# 266 runs, both inside this package and opened read-only.
MODEL = os.path.join(PACKAGE, 'code', 'model')
ORIGINAL_SIM = os.path.join(PACKAGE, 'mcnp_simulations')
for _p in (MODEL, SCRIPTS):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from crns import util  # noqa: E402  (model library of the article)

# stored files of the regional extension (read)
FOLDERS = {k: os.path.join(ROOT, k) for k in ('data', 'spectra', 'tables', 'validation', 'materials')}
SETTINGS = os.path.join(MODEL, 'settings.py')
SOIL_DATA = os.path.join(MODEL, 'soil_data')

# campaign that is read: folder with runs/, run_state.json and run_manifest.json (default: the stored one)
CAMPAIGN = {}
# where the recomputed tables, validation records and material summary are written (no default: the stored
# files are never overwritten unless the output folder is set to ROOT on purpose)
OUTPUT = {}


def set_campaign(folder):
    CAMPAIGN.update(root=folder, runs=os.path.join(folder, 'runs'),
                    state=os.path.join(folder, 'run_state.json'),
                    manifest=os.path.join(folder, 'run_manifest.json'))


def set_output(folder):
    OUTPUT.clear()
    OUTPUT.update({k: os.path.join(folder, k) for k in ('tables', 'validation', 'materials')})


def output_path(kind, name):
    if kind not in OUTPUT:
        raise RuntimeError('no output folder: call common.set_output(folder) first')
    return os.path.join(OUTPUT[kind], name)


set_campaign(ROOT)

# ----------------------------------------------------------------------------
# study
# ----------------------------------------------------------------------------
SOILS = ['REF_SILICA', 'LAT_MEDIO_BR', 'P2_LVdf_SP', 'F4_LVd_MG', 'NEOSSOLO_QUARTZ']
SOIL_NAMES = {
    'REF_SILICA': 'Quartz matrix',
    'LAT_MEDIO_BR': 'Average Oxisol',
    'P2_LVdf_SP': 'LVdf (SP)',
    'F4_LVd_MG': 'LVAd-4 (MG)',
    'NEOSSOLO_QUARTZ': 'Quartzipsamment',
    'SITIO_BA_PIVO': 'Bahia pivot site',
    'SITIO_GO_ARROZ': 'Goiás site',
    'SITIO_GO_PUB': 'Goiás site (public data)',
}
# water-content grid: 0.10 / 0.25 / 0.40 when admissible (porosity); the Quartzipsamment has theta_max < 0.40
# -> 0.35, and receives 0.05 because its field capacity (0.10) and irrigation threshold (0.075) lie at the dry
# end of the grid.
DEFAULT_THETAS = [0.10, 0.25, 0.40]
SPECIAL_THETAS = {'NEOSSOLO_QUARTZ': [0.05, 0.10, 0.25, 0.35]}

MINIMAL_SPECTRA = ['R1_NYC', 'R2_BA', 'R3_GO']
SPECTRUM_LABELS = {
    'R0': 'R0 Gordon et al. (2004), original',
    'R1_NYC': 'R1 New York, sea level (PARMA)',
    'R2_BA': 'R2 Bahia site (PARMA)',
    'R3_GO': 'R3 Goiás site (PARMA)',
}
SITE_OF_SPECTRUM = {'R1_NYC': 'NYC', 'R2_BA': 'BA', 'R3_GO': 'GO'}

# energy groups of the source (MeV) for the decomposition (extended campaign)
ENERGY_GROUPS = [
    ('G1', 1.0e-8, 1.0e-4), ('G2', 1.0e-4, 0.1), ('G3', 0.1, 1.0), ('G4', 1.0, 10.0),
    ('G5', 10.0, 100.0), ('G6', 100.0, 1000.0), ('G7', 1000.0, 1.0e4)]


def tag_theta(t):
    return 't%03d' % int(round(t * 100))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def campaign_path(rel):
    """Absolute path of a path recorded in the manifest or in the state, relative to the campaign folder.
    Both separators are accepted ('/' and the '\\' of Windows)."""
    parts = [p for p in (rel or '').replace('\\', '/').split('/') if p]
    return os.path.join(CAMPAIGN['root'], *parts)


def read_json(path, default=None):
    return util.read_json(path, default)


def save_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    util.save_json(path, obj)


def save_csv(path, header, rows, sep=';'):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f, delimiter=sep)
        w.writerow(header)
        for row in rows:
            w.writerow(row)


def read_csv(path, sep=';'):
    with open(path, encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=sep))

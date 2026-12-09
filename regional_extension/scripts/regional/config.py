# -*- coding: utf-8 -*-
"""Reading of config.json (regional_extension/config.json) and paths of the original campaign.

Only the blocks that define the cases, the validation thresholds and the analysis have defaults here. The
blocks of config.json that describe how the campaign was run (mcnp, computer, pilots, figures and the
run-planning keys) are kept in the file as a record and are passed through unchanged."""
import copy
import json
import os

from . import common as C

DEFAULT = {
    'original_campaign': {'simulations_folder': '../mcnp_simulations', 'pipeline_folder': '../code/model'},
    'campaign': {'max_priority': 2, 'main_seed': 19073486328125, 'replica_seed': 19073486328127},
    'target_precision': {'validation_replica_S1': 0.002, 'validation_trends_S8': 0.003, 'source_test': 0.002,
                         'minimal': 0.001, 'energy_groups': {'G1': 0.010, 'G2': 0.006, 'G3': 0.003, 'G4': 0.0025,
                                                             'G5': 0.0025, 'G6': 0.0025, 'G7': 0.004},
                         'sites': 0.0015, 'extended': 0.0025},
    'validation': {'z_max_replica': 3.0, 'z_max_trends_S8': 3.0, 'chi2_p_min_source': 0.001,
                   'source_normalisation_tolerance': 1e-6, 'reanalysis_relative_tolerance': 0.002},
    'agronomy': {'R_ref_cph': [500.0, 1000.0, 2000.0], 'depletion_fraction': 0.5, 'k_sigma': 2.0,
                 'field_capacity': 'fc10'},
}


def merge(base, new):
    out = copy.deepcopy(base)
    for k, v in (new or {}).items():
        if k.startswith('_'):
            continue
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = v
    return out


class Config(object):
    def __init__(self, path=None, defaults=None):
        self.path = path or os.path.join(C.ROOT, 'config.json')
        with open(self.path, encoding='utf-8') as f:
            user = json.load(f)
        self.d = merge(defaults or DEFAULT, user)
        oc = self.d['original_campaign']
        self.orig_sim = os.path.normpath(os.path.join(C.ROOT, oc['simulations_folder']))
        self.orig_model = os.path.normpath(os.path.join(C.ROOT, oc['pipeline_folder']))
        self.orig_runs = os.path.join(self.orig_sim, 'runs')
        self.orig_analysis = os.path.join(self.orig_sim, 'analysis')

    def __getitem__(self, k):
        return self.d[k]

    def get(self, k, default=None):
        return self.d.get(k, default)

    def original_available(self):
        return os.path.isdir(self.orig_runs)

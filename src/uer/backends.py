"""Explicit lazy adapters, without changing scientific implementations."""
from importlib import import_module

BACKENDS = {
    'identity': 'electrolyte_ml.standardize',
    'provenance': 'electrolyte_ranking.provenance',
    'quantum.orca': 'electrolyte_ranking.orca',
    'quantum.xtb': 'electrolyte_ranking.xtb',
    'quantum.qc': 'electrolyte_ranking.qc',
    'features.xtb': 'electrolyte_ml.xtb_features',
    'features.kpi': 'electrolyte_ml.kpi_descriptors',
    'ml.applicability': 'electrolyte_ml.applicability',
    'ml.numerics': 'electrolyte_ml.numerics',
    'uncertainty': 'electrolyte_ranking.uncertainty',
}

def load(name):
    return import_module(BACKENDS[name])


#!/usr/bin/env python
"""DESIGN-06 cache-key utility: cache key binds code, config, training data and environment."""
from __future__ import annotations

import hashlib
import json


def cache_key(code_version, config, train_data_hash, environment, extra=None):
    payload = {"code": str(code_version), "config": config, "train": str(train_data_hash),
               "env": str(environment), "extra": extra or {}}
    s = json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(s.encode()).hexdigest()


class FoldCache:
    """In-memory cache whose keys bind fold/train-data/code/config/environment."""
    def __init__(self, code_version, environment):
        self.code = code_version; self.env = environment; self._d = {}

    def key(self, config, train_data_hash, extra=None):
        return cache_key(self.code, config, train_data_hash, self.env, extra)

    def get(self, config, train_data_hash, extra=None):
        return self._d.get(self.key(config, train_data_hash, extra))

    def put(self, config, train_data_hash, value, extra=None):
        self._d[self.key(config, train_data_hash, extra)] = value

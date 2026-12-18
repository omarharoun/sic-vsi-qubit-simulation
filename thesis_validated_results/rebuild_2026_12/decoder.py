"""Minimum-weight decoder solved as a mixed-integer linear program.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Notebook 11 describes the
original decoder as minimizing weighted fault cost (not a maximum-likelihood
coset decoder) and treats non-optimal solves as unknown outcomes. This decoder
does the same with SciPy's HiGHS MILP solver: choose a set of error mechanisms
of minimum total weight sum log((1-p)/p) whose detector parities equal the
observed detection events, then predict the logical observables from it.
"""
import math
from collections import defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, hstack, identity


class MilpDecoder:
    def __init__(self, dem, time_limit=120.0):
        merged = defaultdict(float)
        for inst in dem.flattened():
            if inst.type != "error":
                continue
            p = inst.args_copy()[0]
            dets, obs = set(), 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dets ^= {t.val}
                elif t.is_logical_observable_id():
                    obs ^= 1 << t.val
            key = (frozenset(dets), obs)
            q = merged[key]
            merged[key] = q * (1 - p) + p * (1 - q)
        self.num_detectors = dem.num_detectors
        self.keys = [k for k, p in merged.items() if 0 < p < 0.5 and k[0]]
        silent = [k for k, p in merged.items() if not k[0] and k[1] and p > 0]
        self.silent_logical = silent  # undetectable logical mechanisms (should be none)
        probs = np.array([merged[k] for k in self.keys])
        self.weights = np.log((1 - probs) / probs)
        rows, cols = [], []
        for j, (dets, _) in enumerate(self.keys):
            for dd in dets:
                rows.append(dd)
                cols.append(j)
        m, n = self.num_detectors, len(self.keys)
        self.H = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(m, n))
        deg = np.asarray(self.H.sum(axis=1)).ravel()
        self.kmax = np.floor(deg / 2)
        self.A = hstack([self.H, -2 * identity(m, format="csr")], format="csr")
        self.obs = np.array([k[1] for k in self.keys], dtype=np.int64)
        self.c = np.concatenate([self.weights, np.zeros(m)])
        self.integrality = np.ones(n + m)
        self.bounds = Bounds(np.zeros(n + m), np.concatenate([np.ones(n), self.kmax]))
        self.time_limit = time_limit

    def decode(self, syndrome):
        """Return (predicted observable bitmask, optimal flag, solve seconds)."""
        s = np.asarray(syndrome, dtype=float)
        if not s.any():
            return 0, True, 0.0
        res = milp(self.c, constraints=LinearConstraint(self.A, s, s), integrality=self.integrality,
                   bounds=self.bounds, options=dict(time_limit=self.time_limit, disp=False))
        if res.status != 0 or res.x is None:
            return None, False, getattr(res, "runtime", 0.0) or 0.0
        chosen = np.nonzero(res.x[: len(self.keys)] > 0.5)[0]
        pred = 0
        for j in chosen:
            pred ^= int(self.obs[j])
        return pred, True, 0.0

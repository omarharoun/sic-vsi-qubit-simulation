"""Notebook 16 (resource preparation): the product-Y projection audit, rebuilt.

RECONSTRUCTION, December 2026, using layout.py; the original
scalable_y_projection_audit.py is not in this repository.

Claim checked: preparing |Y>^{d*d} on one patch and measuring the stabilizer
checks gives every check outcome uniformly at random, and a single initial Z
fault on any data qubit leaves that distribution unchanged while flipping global
Y = Y^{d*d}, which equals +Y_L times a product of checks. So the same reports
lead to opposite logical-Y signs, and perfect repeated checks cannot detect it.

Reproduces: uniform check bits (d^2 - 1), the +1 relation sign, and the number
of undetectable initial Z locations (d^2). The list of check indices in the
relation depends on how checks are numbered and which logical representatives
are used, so only its validity is checked, not the frozen index list.
"""
import json
from pathlib import Path

import numpy as np
import stim

from layout import Patch
from pauli import check_word, verify_code, word

DATA = Path(__file__).resolve().parent.parent / "data"


def gf2_solve(columns, target):
    """Find x with sum_i x_i columns[i] = target over GF(2) (columns as int bitmasks)."""
    basis = {}  # pivot -> (vector, combination)
    for i, col in enumerate(columns):
        v, comb = col, 1 << i
        while v:
            top = v.bit_length() - 1
            if top not in basis:
                basis[top] = (v, comb)
                break
            bv, bc = basis[top]
            v, comb = v ^ bv, comb ^ bc
    v, comb = target, 0
    while v:
        top = v.bit_length() - 1
        if top not in basis:
            return None
        bv, bc = basis[top]
        v, comb = v ^ bv, comb ^ bc
    return [i for i in range(len(columns)) if comb >> i & 1]


def bits(p):
    xs, zs = p.to_numpy()
    return int("".join(str(int(b)) for b in np.concatenate([xs, zs])[::-1]), 2)


def outcome_rank(sim_factory, checks):
    """Number of check outcomes that are uniformly random when measured in sequence."""
    sim = sim_factory()
    random = 0
    for c in checks:
        if sim.peek_observable_expectation(c) == 0:
            random += 1
        sim.measure_observable(c)
    return random


def audit(d):
    n = d * d
    p = Patch(d, 0, 0)
    checks, lx, lz = verify_code(p, n)
    ly = 1j * lx * lz
    global_y = word(n, "Y", p.data)

    def product_y(z_fault=None):
        def make():
            sim = stim.TableauSimulator()
            for q in range(n):
                sim.h_yz(q)  # |0> -> |+i>, the +1 eigenstate of Y
            if z_fault is not None:
                sim.z(z_fault)
            return sim
        return make

    clean_uniform = outcome_rank(product_y(), checks)
    # global Y = sign * Y_L * product(checks in subset)
    subset = gf2_solve([bits(c) for c in checks], bits(global_y * ly))
    assert subset is not None
    prod = ly
    for i in subset:
        prod = prod * checks[i]
    sign = global_y.sign / prod.sign
    assert all(global_y.commutes(c) for c in checks)
    undetectable = 0
    for q in range(n):
        faulted = product_y(q)
        same_distribution = outcome_rank(faulted, checks) == clean_uniform == len(checks)
        flips = faulted().peek_observable_expectation(global_y) == -product_y()().peek_observable_expectation(global_y)
        undetectable += same_distribution and flips
    return dict(distance=d, uniform_check_bits=clean_uniform, relation_sign=int(sign.real),
                checks_in_relation=len(subset), undetectable_initial_Z_locations=undetectable)


def compare():
    frozen = {r["distance"]: r for r in json.loads((DATA / "scalable_y_projection_audit.json").read_text())["rows"]}
    out = []
    for d in (3, 5, 7):
        got, f = audit(d), frozen[d]
        match = all(got[k] == f[k] for k in ("uniform_check_bits", "relation_sign", "undetectable_initial_Z_locations"))
        out.append(dict(rebuilt=got, frozen_checks_in_relation=len(f["global_Y_equals_signed_logical_Y_times_checks"]),
                        match=match))
    return out


if __name__ == "__main__":
    res = compare()
    for r in res:
        print(r)
    raise SystemExit(0 if all(r["match"] for r in res) else 1)

"""Notebooks 13, 14 and 17: distillation and injection numbers rebuilt independently.

Notebooks 13 and 14 already contain their own code. Here the accepted-pattern
weight counts come from the MacWilliams identity (the accepted patterns form a
Hamming code whose dual is a simplex code), not from enumerating bit masks, and
every saved number is compared with the frozen JSON.

Notebook 17: the seven-to-one Y factory's accepted raw-error patterns are the
[7,4] Hamming codewords. That gives the weight counts 1, 7, 7, 1 and the exact
acceptance and output error when supporting operations are perfect
(support_error = 0 rows of y_factory_error_budget.json). The supporting-fault
coefficient (~8q) and the break-even values depend on the original circuit and
noise placement (y_distillation_circuit.py), which is not in the repository,
so they are not reproduced.
"""
import json
from math import comb
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def binom_poly(sign, n):
    return [comb(n, k) * sign ** k for k in range(n + 1)]


def hamming_weight_enumerator(r):
    """Weights of the [2^r - 1, 2^r - 1 - r] Hamming code via MacWilliams from the
    simplex code (all 2^r - 1 nonzero words have weight 2^(r-1))."""
    n, w = 2 ** r - 1, 2 ** (r - 1)
    full = binom_poly(1, n)
    other = poly_mul(binom_poly(1, n - w), binom_poly(-1, w))
    coeffs = [(f + (2 ** r - 1) * o) for f, o in zip(full, other)]
    assert all(c % 2 ** r == 0 for c in coeffs)
    return {k: c // 2 ** r for k, c in enumerate(coeffs) if c}


def distill(enum, n, p):
    mass = {w: c * p ** w * (1 - p) ** (n - w) for w, c in enum.items()}
    acc = sum(mass.values())
    return acc, sum(v for w, v in mass.items() if w % 2) / acc


def close(a, b, rel=1e-9):
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def check_magic_baseline():
    frozen = json.loads((DATA / "magic_state_resource_baseline.json").read_text())
    enum = hamming_weight_enumerator(4)
    ok = {str(k): v for k, v in enum.items()} == frozen["accepted_weight_counts"]
    for row in frozen["rows"]:
        p, cost = row["raw_input_error"], 1.0
        for _ in range(row["level"]):
            acc, p = distill(enum, 15, p)
            cost *= 15 / acc
        ok &= close(acc, row["acceptance"]) and close(p, row["output_error"], 1e-6) and close(cost, row["expected_raw_states"])
    return dict(notebook=13, check="15-to-1 weight counts, acceptance, output error and raw-state cost (12 rows)", reproduced=ok)


def check_injection_and_bursts():
    frozen = json.loads((DATA / "injection_and_correlated_inputs.json").read_text())
    enum = hamming_weight_enumerator(4)
    ok = True
    for row in frozen["rows"]:
        p, c = row["iid_component_error"], row["burst_probability"]
        a, e = distill(enum, 15, p)
        accept = c + (1 - c) * a  # the all-15 burst is accepted and is a logical error
        error = (c + (1 - c) * a * e) / accept
        marginal = c + (1 - c) * p
        ok &= close(marginal, row["single_state_marginal"]) and close(accept, row["acceptance"])
        ok &= close(error, row["output_error"], 1e-6)
        ok &= close(distill(enum, 15, marginal)[1], row["iid_output_at_same_marginal"], 1e-6)
    # Injection formula: an input Z error p and a Z error q that acts only in the outcome-1 branch (prob 1/2).
    for p, q in ((0, 0), (0.01, 0.02), (0.5, 0.2), (0, 1)):
        branch1 = p * (1 - q) + (1 - p) * q
        ok &= close(0.5 * p + 0.5 * branch1 + 1e-300, p + q / 2 - p * q + 1e-300)
    ok &= enum[15] == 1  # the all-15 burst has zero syndrome
    return dict(notebook=14, check="burst-mixture rows (5), iid at equal marginal, injection formula p + q/2 - pq",
                reproduced=ok)


def check_y_factory():
    circuit = json.loads((DATA / "y_distillation_circuit.json").read_text())
    budget = json.loads((DATA / "y_factory_error_budget.json").read_text())
    enum = hamming_weight_enumerator(3)
    ok = {str(k): v for k, v in enum.items()} == circuit["accepted_weight_counts"]
    ok &= sum(enum.values()) == 16 and circuit["input_error_patterns"] == 2 ** 7
    rows = [r for r in budget["rows"] if r["support_error"] == 0]
    for r in rows:
        acc, err = distill(enum, 7, r["raw_error"])
        ok &= close(acc, r["acceptance"]) and (close(err, r["conditional_output_error"], 1e-6) if err else
                                              r["conditional_output_error"] == 0)
        ok &= (err < r["raw_error"]) == r["improves_raw"]
    return dict(notebook=17, check=f"7-to-1 weight counts 1,7,7,1 and the {len(rows)} perfect-support rows "
                "(acceptance, output error)", reproduced=ok)


def run():
    return [check_magic_baseline(), check_injection_and_bursts(), check_y_factory()]


if __name__ == "__main__":
    res = run()
    for r in res:
        print(f"nb {r['notebook']}  {'OK  ' if r['reproduced'] else 'FAIL'}  {r['check']}")
    raise SystemExit(0 if all(r["reproduced"] for r in res) else 1)

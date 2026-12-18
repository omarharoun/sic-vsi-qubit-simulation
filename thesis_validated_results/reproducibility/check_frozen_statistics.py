"""Recompute the statistical results of notebooks 11, 18, 19, 20 and 21 from the
frozen counts in ../data and compare them with the saved values.

What this does reproduce: every interval, difference bound, p-value and duration
relation that the notebooks derive from saved counts and coefficients.
What it does NOT reproduce: the counts themselves (for example 41/500 or 95/500).
Those came from the physical compiler, timing scheduler and MILP decoder in the
original research workspace, which is not in this repository. See
../REPRODUCIBILITY.md.

Run:  python check_frozen_statistics.py      (exit code 1 on any mismatch)
"""
import json
import sys
from pathlib import Path

from stats import (bonferroni_family, clopper_pearson, difference_bounds,
                   fisher_exact_two_sided, paired_sign_test_two_sided)

DATA = Path(__file__).resolve().parent.parent / "data"
TOL = 1e-9


def load(name):
    return json.loads((DATA / name).read_text())


def close(a, b, tol=TOL):
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def check_binomial_study(name, notebook):
    frozen = load(name)
    rows = frozen["rows"]
    family = bonferroni_family(rows)
    results = []
    worst = 0.0
    ok = True
    for r, f in zip(rows, family):
        for key in ("known_failure_interval", "unknown_interval", "failure_probability_bounds"):
            good = close(f[key], r[key])
            ok &= good
            worst = max(worst, max(abs(x - y) for x, y in zip(f[key], r[key])))
    risk = {(r["distance"], r["basis"]): f["failure_probability_bounds"] for r, f in zip(rows, family)}
    for c in frozen["comparisons"]:
        d = difference_bounds(risk[(c["from_distance"], c["basis"])], risk[(c["to_distance"], c["basis"])])
        ok &= close(d, c["difference_bounds"])
        worst = max(worst, max(abs(x - y) for x, y in zip(d, c["difference_bounds"])))
    for u in frozen.get("unencoded_comparisons", []):
        lo, hi = risk[(u["distance"], u["basis"])]
        d = (lo - u["bare_error"], hi - u["bare_error"])
        ok &= close(d, u["coded_minus_bare_bounds"])
        worst = max(worst, max(abs(x - y) for x, y in zip(d, u["coded_minus_bare_bounds"])))
    # Predeclared criterion: improvement only if every d_larger - d_smaller upper bound < 0.
    if "both_basis_distance_improvement_established" in frozen:
        established = all(c["difference_bounds"][1] < 0 for c in frozen["comparisons"])
        ok &= established == frozen["both_basis_distance_improvement_established"]
    results.append(dict(notebook=notebook, check=f"{name}: {2*len(rows)} Bonferroni exact intervals, "
                        f"{len(frozen['comparisons'])} difference bounds"
                        + (f", {len(frozen['unencoded_comparisons'])} coded-minus-bare bounds"
                           if "unencoded_comparisons" in frozen else ""),
                        reproduced=ok, max_abs_difference=worst))
    return results


def check_joint2000():
    f = load("joint2000_evaluation.json")
    alpha = 0.05 / 4
    ok, worst = True, 0.0
    for row in f["summary"].values():
        k = clopper_pearson(row["known_failures"], f["shots"], alpha)
        u = clopper_pearson(row["unknown"], f["shots"], alpha)
        for got, want in ((k, row["known_failure_interval"]), (u, row["unknown_mass_interval"])):
            ok &= close(got, want)
            worst = max(worst, max(abs(x - y) for x, y in zip(got, want)))
    p = paired_sign_test_two_sided(f["improved"], f["worsened"])
    ok &= close(p, f["paired_two_sided_exact_p"])
    diff = (f["summary"]["conditioned"]["known_failures"] - f["summary"]["mean_model"]["known_failures"]) / f["shots"]
    ok &= close([diff, diff], f["empirical_conditioned_minus_mean_failure_bounds"])
    ok &= (f["summary"]["mean_model"]["known_failures"] - f["summary"]["conditioned"]["known_failures"]
           == f["improved"] - f["worsened"])
    return [dict(notebook=18, check="joint2000_evaluation.json: 4 Bonferroni intervals, exact paired p = 0.625, "
                 "discordant counts consistent with totals", reproduced=ok, max_abs_difference=worst)]


def check_latency_floor():
    f = load("scalable_drounds_latency_floor.json")
    sched = {(r["distance"], r["basis"]): r for r in load("scalable_distance_schedule.json")["rows"]}
    ok, worst = True, 0.0
    for r in f["rows"]:
        for rate, key in ((300, "duration_300Hz_s"), (3000, "duration_3000Hz_s")):
            got = r["link_coefficient"] / rate + r["local_service_floor_s"]
            ok &= close(got, r[key], 1e-12)
            worst = max(worst, abs(got - r[key]))
        s = sched[(r["distance"], r["basis"])]["assigned_duration_16links_s"]
        ok &= close(s, r["duration_300Hz_s"], 1e-12)
        worst = max(worst, abs(s - r["duration_300Hz_s"]))
    for c in f["comparisons"]:
        # No finite rate: the d5 local floor alone already exceeds the d3 total at 300 Hz.
        ok &= c["d5_local_floor_s"] > c["target_d3_300Hz_duration_s"] and c["d5_rate_to_match_duration_Hz"] is None
    return [dict(notebook=19, check="scalable_drounds_latency_floor.json: duration = A/rate + B at 300 and 3000 Hz; "
                 "matches the distance schedule; no finite link rate brings d=5 to the d=3 time",
                 reproduced=ok, max_abs_difference=worst)]


def check_record_order():
    f = load("scalable_record_order_audit.json")
    ok, worst = True, 0.0
    for r in f["rows"]:
        got = 1 - r["revised_duration_s"] / r["legacy_duration_s"]
        ok &= close(got, r["fractional_reduction"], 1e-12)
        worst = max(worst, abs(got - r["fractional_reduction"]))
    return [dict(notebook=21, check="scalable_record_order_audit.json: fractional schedule reductions",
                 reproduced=ok, max_abs_difference=worst)]


def check_readme_fisher():
    """Post-hoc Fisher tests quoted in the top-level README (X basis, smallest vs largest d)."""
    out = []
    for name, nb, d_lo, d_hi, quoted in (("reordered500_audited_results.json", 21, 3, 5, 6e-4),
                                         ("timed_scaling500_audited_results.json", 11, 3, 7, 2.5e-3)):
        rows = {(r["distance"], r["basis"]): r for r in load(name)["rows"]}
        a, b = rows[(d_lo, "X")], rows[(d_hi, "X")]
        p = fisher_exact_two_sided(a["known_failures"], a["shots"], b["known_failures"], b["shots"])
        ok = abs(p - quoted) / quoted < 0.15
        out.append(dict(notebook=nb, check=f"README post-hoc Fisher p for X, d={d_lo} vs d={d_hi} in {name} "
                        f"(README quotes ~{quoted:g})", reproduced=ok, value=p))
    return out


def run():
    results = []
    results += check_binomial_study("timed_scaling500_audited_results.json", 11)
    results += check_joint2000()
    results += check_latency_floor()
    results += check_binomial_study("drounds500_audited_results.json", 20)
    results += check_binomial_study("reordered500_audited_results.json", 21)
    results += check_record_order()
    results += check_readme_fisher()
    return results


if __name__ == "__main__":
    res = run()
    for r in res:
        extra = f"max |diff| {r['max_abs_difference']:.1e}" if "max_abs_difference" in r else f"value {r['value']:.3g}"
        print(f"nb {r['notebook']:>2}  {'OK  ' if r['reproduced'] else 'FAIL'}  {r['check']}  ({extra})")
    sys.exit(0 if all(r["reproduced"] for r in res) else 1)

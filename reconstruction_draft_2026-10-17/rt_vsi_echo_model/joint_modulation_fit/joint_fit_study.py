"""joint_fit_study.py -- synthetic joint (T2, A, f) identifiability study.

DRAFT / SYNTHETIC ONLY. No experimental data, no hardware parameter claims.
See README.md for the pre-declared design, bounds, grids and runtime cap.

Dependencies: NumPy + standard library only (no SciPy, no installs).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np

# --------------------------------------------------------------------------
# Pre-declared configuration
# --------------------------------------------------------------------------
SEED = 20261018
TRUE_T2_US = 80.0
TRUE_A = 0.30
TRUE_F_MHZ = 0.5
STRETCH = 1.0

SIGMAS = (0.02, 0.10)
TRIALS_REQUESTED = 40
RUNTIME_CAP_S = 60.0

T2_BOUNDS = (40.0, 120.0)
A_BOUNDS = (0.0, 0.60)
F_BOUNDS = (0.30, 0.70)

# Coarse grid steps.
T2_COARSE_STEP = 2.0
A_COARSE_STEP = 0.10
F_COARSE_STEP = 0.01
# Local refinement steps and half-widths.
T2_LOCAL_STEP, T2_LOCAL_HALF = 0.2, 6.0
A_LOCAL_STEP, A_LOCAL_HALF = 0.02, 0.10
F_LOCAL_STEP, F_LOCAL_HALF = 0.001, 0.03
# Spatial distinctness thresholds.
DIST_T2, DIST_A, DIST_F = 4.0, 0.15, 0.03

# T2-only fine grid.
T2_FINE_STEP = 0.2

CASE_DEFS = [
    {"name": "alias_safe_sigma0.02", "cadence": 0.2, "sigma": 0.02, "alias_control": False},
    {"name": "alias_safe_sigma0.10", "cadence": 0.2, "sigma": 0.10, "alias_control": False},
    {"name": "alias_control_sigma0.02", "cadence": 2.0, "sigma": 0.02, "alias_control": True},
    {"name": "alias_control_sigma0.10", "cadence": 2.0, "sigma": 0.10, "alias_control": True},
]

MODELS = ("joint", "envelope_only", "oracle")

DISCLAIMER = [
    "DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS; NO HARDWARE CLAIMS.",
    "Toy additive i.i.d. Gaussian noise; no experimental data.",
    "oracle holds A,f at truth (optimistic ceiling, not achievable inference).",
    "alias_control: A and f are NOT identifiable; fitted values are meaningless.",
]

# Reproducible transparency caveat (mirrors the README note). Emitted into the
# generated summary only when the alias_safe_sigma0.02 joint A/f spreads are
# exactly zero.
GRID_QUANTIZATION_CAVEAT = (
    "Transparency note -- zero empirical A/f spreads (grid quantization). "
    "The zero empirical standard deviations for A and f in the alias_safe_sigma0.02 "
    "joint row (A std = 0, f std = 0) mean all 40 fitted estimates landed at the same "
    "discrete local-refinement grid values at the reported precision (A step "
    f"{A_LOCAL_STEP:.2f}, f step {F_LOCAL_STEP:.3f} MHz), so the spread is quantized to "
    "zero. This is grid quantization and must not be interpreted as zero "
    "physical/parameter uncertainty. It is one reason to treat the reported empirical "
    "Monte Carlo spreads as grid-limited (bounded below by the refinement steps)."
)
GRID_QUANTIZATION_NOTE = (
    "The zero empirical A/f spreads in alias_safe_sigma0.02 joint rows are grid "
    "quantization (all fitted estimates share discrete local-refinement grid values), "
    "not zero physical/parameter uncertainty; the reported Monte Carlo spreads are "
    "therefore grid-limited."
)


def _zero_alias_safe_spread(results) -> bool:
    """True iff the alias_safe_sigma0.02 joint A and f spreads are exactly zero."""
    for r in results:
        if r["name"] == "alias_safe_sigma0.02":
            e = r["estimates"]["joint"]
            return bool(float(np.std(e["A"], ddof=1)) == 0.0
                        and float(np.std(e["f"], ddof=1)) == 0.0)
    return False


def inclusive_grid(lo: float, hi: float, step: float) -> np.ndarray:
    n = int(round((hi - lo) / step))
    return np.round(lo + step * np.arange(n + 1), 10)


T2_COARSE = inclusive_grid(*T2_BOUNDS, T2_COARSE_STEP)
A_COARSE = inclusive_grid(*A_BOUNDS, A_COARSE_STEP)
F_COARSE = inclusive_grid(*F_BOUNDS, F_COARSE_STEP)
T2_FINE = inclusive_grid(*T2_BOUNDS, T2_FINE_STEP)


def tau_for(cadence: float) -> np.ndarray:
    return np.round(np.arange(0.0, 200.0 + cadence / 2.0, cadence), 10)


# --------------------------------------------------------------------------
# Generator
# --------------------------------------------------------------------------
def modulation_factor(tau, amplitude: float, frequency_mhz: float):
    """Bounded modulation ``1 - A * sin(pi * f * tau)**2``."""
    tau = np.asarray(tau, dtype=float)
    return 1.0 - amplitude * np.sin(np.pi * frequency_mhz * tau) ** 2


def envelope(tau, t2_us):
    tau = np.asarray(tau, dtype=float)
    return np.exp(-(tau / np.asarray(t2_us, dtype=float)) ** STRETCH)


def truth_trace(tau, t2_us: float = TRUE_T2_US, amplitude: float = TRUE_A,
                frequency_mhz: float = TRUE_F_MHZ):
    return envelope(tau, t2_us) * modulation_factor(tau, amplitude, frequency_mhz)


def generate_trace(tau, sigma: float, case_index: int) -> np.ndarray:
    rng = np.random.default_rng([SEED, int(case_index)])
    clean = truth_trace(tau)
    return clean + rng.normal(0.0, sigma, size=clean.size)


def generate_trials(tau, sigma: float, case_index: int, trials: int) -> np.ndarray:
    """Independent trials: one RNG per case, drawn as a (trials, n_tau) matrix."""
    rng = np.random.default_rng([SEED, int(case_index)])
    clean = truth_trace(tau)
    return clean[None, :] + rng.normal(0.0, sigma, size=(int(trials), clean.size))


# --------------------------------------------------------------------------
# Vectorized closed-form joint SSE
# --------------------------------------------------------------------------
def joint_cost(y, tau, t2_grid, a_grid, f_grid) -> np.ndarray:
    """SSE(T2,A,f) as an array of shape (n_T2, n_A, n_f)."""
    y = np.asarray(y, dtype=float)
    E = np.exp(-(np.asarray(tau, float)[:, None] / np.asarray(t2_grid, float)[None, :]))
    S = np.sin(np.pi * np.asarray(f_grid, float)[None, :] * np.asarray(tau, float)[:, None]) ** 2
    E2 = E * E
    S2 = S * S
    y2 = float(y @ y)
    A0 = E.T @ y                      # (n_T2,)
    C = E2.sum(axis=0)                # (n_T2,)
    B = (E * y[:, None]).T @ S        # (n_T2, n_f)
    D = E2.T @ S                      # (n_T2, n_f)
    G = E2.T @ S2                     # (n_T2, n_f)
    A = np.asarray(a_grid, float)[None, :, None]
    cost = (y2 - 2.0 * A0[:, None, None] + C[:, None, None]
            + 2.0 * A * B[:, None, :] - 2.0 * A * D[:, None, :]
            + (A * A) * G[:, None, :])
    return cost


def _distinct(cand, accepted) -> bool:
    for (t2, a, f) in accepted:
        if abs(cand[0] - t2) >= DIST_T2 or abs(cand[1] - a) >= DIST_A or abs(cand[2] - f) >= DIST_F:
            continue
        return False
    return True


def _top_distinct(cost, t2_grid, a_grid, f_grid, k=3):
    order = np.argsort(cost.ravel(), kind="stable")
    accepted = []
    for idx in order:
        i2, ia, iff = np.unravel_index(int(idx), cost.shape)
        cand = (float(t2_grid[i2]), float(a_grid[ia]), float(f_grid[iff]))
        if _distinct(cand, accepted):
            accepted.append(cand)
        if len(accepted) >= k:
            break
    return accepted


def fit_joint(y, tau, return_diagnostics: bool = False):
    """Joint (T2, A, f) grid fit with deterministic multistart refinement."""
    coarse = joint_cost(y, tau, T2_COARSE, A_COARSE, F_COARSE)
    cmin = float(coarse.min())
    cands = _top_distinct(coarse, T2_COARSE, A_COARSE, F_COARSE, k=3)

    best_key = None
    best = None
    for (t2c, ac, fc) in cands:
        t2g = inclusive_grid(max(T2_BOUNDS[0], t2c - T2_LOCAL_HALF),
                             min(T2_BOUNDS[1], t2c + T2_LOCAL_HALF), T2_LOCAL_STEP)
        ag = inclusive_grid(max(A_BOUNDS[0], ac - A_LOCAL_HALF),
                            min(A_BOUNDS[1], ac + A_LOCAL_HALF), A_LOCAL_STEP)
        fg = inclusive_grid(max(F_BOUNDS[0], fc - F_LOCAL_HALF),
                            min(F_BOUNDS[1], fc + F_LOCAL_HALF), F_LOCAL_STEP)
        local = joint_cost(y, tau, t2g, ag, fg)
        idx = int(np.argmin(local))
        i2, ia, iff = np.unravel_index(idx, local.shape)
        key = (float(local[i2, ia, iff]), float(t2g[i2]), float(ag[ia]), float(fg[iff]))
        if best_key is None or key < best_key:
            best_key = key
            best = (float(t2g[i2]), float(ag[ia]), float(fg[iff]))

    ties = int(np.sum(coarse <= cmin + 1e-9))
    result = {"T2": best[0], "A": best[1], "f": best[2]}
    if return_diagnostics:
        result["coarse_min"] = cmin
        result["coarse_ties_at_min"] = ties
        result["n_candidates"] = len(cands)
    return result


def fit_t2_only(y, tau, amplitude: Optional[float] = None, frequency_mhz: Optional[float] = None):
    """T2-only fit. If A,f given -> oracle model; else bare exponential."""
    tau = np.asarray(tau, dtype=float)
    E = envelope(tau[:, None], T2_FINE[None, :])          # (n_tau, n_T2)
    if amplitude is not None or frequency_mhz is not None:
        E = E * modulation_factor(tau, amplitude, frequency_mhz)[:, None]
    y = np.asarray(y, dtype=float)
    cost = float(y @ y) - 2.0 * (E.T @ y) + np.sum(E * E, axis=0)
    return float(T2_FINE[int(np.argmin(cost))])


# --------------------------------------------------------------------------
# Per-case driver
# --------------------------------------------------------------------------
def run_case(case: Dict, trials: int, case_index: int) -> Dict:
    tau = tau_for(case["cadence"])
    y_all = generate_trials(tau, case["sigma"], case_index, trials)
    est = {m: {"T2": np.empty(trials), **({"A": np.empty(trials), "f": np.empty(trials)}
                                          if m == "joint" else {})} for m in MODELS}
    diag = {"coarse_ties_at_min": [], "n_candidates": []}
    for t in range(trials):
        y = y_all[t]
        jr = fit_joint(y, tau, return_diagnostics=True)
        est["joint"]["T2"][t] = jr["T2"]
        est["joint"]["A"][t] = jr["A"]
        est["joint"]["f"][t] = jr["f"]
        diag["coarse_ties_at_min"].append(jr["coarse_ties_at_min"])
        diag["n_candidates"].append(jr["n_candidates"])
        est["envelope_only"]["T2"][t] = fit_t2_only(y, tau)
        est["oracle"]["T2"][t] = fit_t2_only(y, tau, TRUE_A, TRUE_F_MHZ)
    modfac_true_f = modulation_factor(tau, TRUE_A, TRUE_F_MHZ)
    return {
        "name": case["name"],
        "cadence": case["cadence"],
        "sigma": case["sigma"],
        "alias_control": case["alias_control"],
        "n_points": int(tau.size),
        "tau": tau,
        "clean_truth": truth_trace(tau),
        "modfactor_at_true_f": modfac_true_f,
        "estimates": est,
        "diag": diag,
    }


# --------------------------------------------------------------------------
# Metrics
# --------------------------------------------------------------------------
TRUTH = {"T2": TRUE_T2_US, "A": TRUE_A, "f": TRUE_F_MHZ}
BOUNDS = {"T2": T2_BOUNDS, "A": A_BOUNDS, "f": F_BOUNDS}


def parameter_metrics(values, param: str) -> Dict:
    v = np.asarray(values, float)
    truth = TRUTH[param]
    lo, hi = BOUNDS[param]
    bias = float(np.mean(v) - truth)
    std = float(np.std(v, ddof=1))
    rel_std = std / truth
    p_lo, p_hi = (float(x) for x in np.percentile(v, [2.5, 97.5]))
    boundary = float(np.mean(np.isclose(v, lo, atol=1e-9) | np.isclose(v, hi, atol=1e-9)))
    tol = max(0.02 * truth, 2.0 * std / np.sqrt(v.size))
    consistent = bool(abs(bias) <= tol and boundary <= 0.05)
    return {
        "n": int(v.size), "mean": float(np.mean(v)), "bias": bias, "std": std,
        "relative_std": rel_std, "pct2_5": p_lo, "pct97_5": p_hi,
        "boundary_hit_fraction": boundary,
        "diagnostic": "diagnostic_consistent" if consistent else "diagnostic_check",
    }


# --------------------------------------------------------------------------
# Deterministic export
# --------------------------------------------------------------------------
def _fmt(x) -> str:
    if x is None:
        return ""
    return f"{float(x):.10g}"


def _write_trials(path: str, results: List[Dict]) -> None:
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        w = csv.writer(fh)
        w.writerow(["case", "cadence_us", "sigma", "trial", "model", "T2_hat_us", "A_hat", "f_hat_mhz"])
        for r in results:
            for m in MODELS:
                e = r["estimates"][m]
                n = e["T2"].size
                for t in range(n):
                    w.writerow([r["name"], _fmt(r["cadence"]), _fmt(r["sigma"]), t, m,
                                _fmt(e["T2"][t]),
                                _fmt(e["A"][t]) if "A" in e else "",
                                _fmt(e["f"][t]) if "f" in e else ""])


def _write_metrics(path: str, results: List[Dict]) -> None:
    cols = ["case", "cadence_us", "sigma", "alias_control", "model", "parameter", "n",
            "mean", "bias", "std", "relative_std", "pct2_5", "pct97_5",
            "boundary_hit_fraction", "diagnostic"]
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        w = csv.writer(fh)
        w.writerow(cols)
        for r in results:
            for m in MODELS:
                e = r["estimates"][m]
                params = ["T2", "A", "f"] if m == "joint" else ["T2"]
                for p in params:
                    mm = parameter_metrics(e[p], p)
                    w.writerow([r["name"], _fmt(r["cadence"]), _fmt(r["sigma"]),
                                r["alias_control"], m, p, mm["n"], _fmt(mm["mean"]),
                                _fmt(mm["bias"]), _fmt(mm["std"]), _fmt(mm["relative_std"]),
                                _fmt(mm["pct2_5"]), _fmt(mm["pct97_5"]),
                                _fmt(mm["boundary_hit_fraction"]), mm["diagnostic"]])


def _write_truth(path: str, results: List[Dict]) -> None:
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        w = csv.writer(fh)
        w.writerow(["case", "tau_us", "clean_echo", "modfactor_at_true_f"])
        for r in results:
            for i in range(r["tau"].size):
                w.writerow([r["name"], _fmt(r["tau"][i]), _fmt(r["clean_truth"][i]),
                            _fmt(r["modfactor_at_true_f"][i])])


def _config(trials_requested: int, trials_used: int, design_reduced: bool,
            projected_s: float, runtime_s: float) -> Dict:
    return {
        "artifact": "joint_modulation_fit",
        "status": "DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS; NO HARDWARE CLAIMS",
        "seed": SEED,
        "truth": {"T2_us": TRUE_T2_US, "A": TRUE_A, "f_mhz": TRUE_F_MHZ,
                  "damping": None, "stretch": STRETCH},
        "noise": {"type": "additive i.i.d. zero-mean Gaussian", "sigmas": list(SIGMAS)},
        "trials": {"requested": trials_requested, "used": trials_used,
                   "design_reduced": design_reduced, "projected_seconds": projected_s},
        "runtime_seconds": runtime_s,
        "runtime_cap_seconds": RUNTIME_CAP_S,
        "bounds": {"T2_us": list(T2_BOUNDS), "A": list(A_BOUNDS), "f_mhz": list(F_BOUNDS)},
        "coarse_grid": {"T2_step_us": T2_COARSE_STEP, "A_step": A_COARSE_STEP,
                        "f_step_mhz": F_COARSE_STEP, "n_nodes": int(T2_COARSE.size * A_COARSE.size * F_COARSE.size)},
        "refinement": {"multistart": 3, "distinct": {"T2_us": DIST_T2, "A": DIST_A, "f_mhz": DIST_F},
                       "T2_step_us": T2_LOCAL_STEP, "A_step": A_LOCAL_STEP, "f_step_mhz": F_LOCAL_STEP,
                       "half_width": {"T2_us": T2_LOCAL_HALF, "A": A_LOCAL_HALF, "f_mhz": F_LOCAL_HALF},
                       "tie_break": "deterministic lexicographic (cost, T2, A, f)"},
        "t2_only_grid": {"step_us": T2_FINE_STEP, "n": int(T2_FINE.size)},
        "models": {"joint": "fit T2,A,f",
                   "envelope_only": "fit T2 with exp(-tau/T2)",
                   "oracle": "fit T2 with A,f held at truth (optimistic ceiling)"},
        "uncertainty": "empirical Monte Carlo spread over seeded trials (not bootstrap, not HW CI)",
        "criterion": {"kind": "diagnostic only",
                      "rule": "|bias| <= max(2% of truth, 2*std/sqrt(N)) and boundary<=0.05"},
        "cases": [{"name": c["name"], "cadence_us": c["cadence"], "sigma": c["sigma"],
                   "n_points": int(tau_for(c["cadence"]).size), "alias_control": c["alias_control"]}
                  for c in CASE_DEFS],
        "aliasing_note": ("alias_control samples modulation == 1 exactly at every "
                          "sample; A and f are unidentifiable there"),
        "disclaimers": DISCLAIMER,
        "numpy_version": np.__version__,
    }


def _write_summary(path: str, results: List[Dict], cfg: Dict) -> None:
    lines = ["# Joint modulation fit summary", "", "**" + cfg["status"] + "**", ""]
    lines.append("## Design")
    lines.append(f"- seed {cfg['seed']}; truth T2={cfg['truth']['T2_us']} us, A={cfg['truth']['A']}, "
                 f"f={cfg['truth']['f_mhz']} MHz")
    lines.append(f"- trials requested {cfg['trials']['requested']}, used {cfg['trials']['used']}, "
                 f"reduced={cfg['trials']['design_reduced']}")
    lines.append(f"- runtime {cfg['runtime_seconds']:.2f}s (cap {cfg['runtime_cap_seconds']}s)")
    lines.append(f"- criterion: {cfg['criterion']['rule']} ({cfg['criterion']['kind']})")
    lines.append("")
    lines.append("## Diagnostics of identifiability")
    for r in results:
        mf = r["modfactor_at_true_f"]
        lines.append(f"- `{r['name']}` (pts={r['n_points']}, alias_control={r['alias_control']}): "
                     f"sample mod factor at true f min={mf.min():.4g} max={mf.max():.4g} "
                     f"std={mf.std():.4g}; coarse ties at min (median)="
                     f"{float(np.median(r['diag']['coarse_ties_at_min'])):.0f}")
    lines.append("")
    lines.append("## Results")
    lines.append("")
    lines.append("| case | model | param | mean | bias | std | rel std | 2.5% | 97.5% | bnd | diagnostic |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in results:
        for m in MODELS:
            e = r["estimates"][m]
            params = ["T2", "A", "f"] if m == "joint" else ["T2"]
            for p in params:
                mm = parameter_metrics(e[p], p)
                lines.append("| {c} | {m} | {p} | {mean} | {b} | {s} | {rs} | {lo} | {hi} | {bd} | {d} |".format(
                    c=r["name"], m=m, p=p, mean=_fmt(mm["mean"]), b=_fmt(mm["bias"]),
                    s=_fmt(mm["std"]), rs=_fmt(mm["relative_std"]), lo=_fmt(mm["pct2_5"]),
                    hi=_fmt(mm["pct97_5"]), bd=_fmt(mm["boundary_hit_fraction"]), d=mm["diagnostic"]))
    lines.append("")
    if _zero_alias_safe_spread(results):
        lines.append(f"> {GRID_QUANTIZATION_CAVEAT}")
        lines.append("")
    lines.append("## Notes")
    for line in DISCLAIMER:
        lines.append(f"- {line}")
    if _zero_alias_safe_spread(results):
        lines.append(f"- {GRID_QUANTIZATION_NOTE}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def _time_one_trial() -> float:
    """Time one joint trial of the heaviest (alias-safe, 1001-point) case."""
    tau = tau_for(0.2)
    y = generate_trace(tau, 0.10, 0)
    t0 = time.perf_counter()
    fit_joint(y, tau)
    return time.perf_counter() - t0


def plan_trials(cap: float = RUNTIME_CAP_S) -> Tuple[int, float]:
    t_one = _time_one_trial()
    n_cases = len(CASE_DEFS)
    projected = t_one * n_cases * TRIALS_REQUESTED
    if projected <= cap:
        return TRIALS_REQUESTED, projected
    used = max(1, int(cap / (t_one * n_cases)))
    return used, projected


def run_study(trials: int) -> List[Dict]:
    return [run_case(c, trials, i) for i, c in enumerate(CASE_DEFS)]


def export(out_dir: str) -> Dict[str, str]:
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.perf_counter()
    trials_used, projected = plan_trials(RUNTIME_CAP_S)
    design_reduced = trials_used != TRIALS_REQUESTED
    results = run_study(trials_used)
    runtime = time.perf_counter() - t0
    paths = {
        "trials_csv": os.path.join(out_dir, "joint_trials.csv"),
        "metrics_csv": os.path.join(out_dir, "joint_metrics.csv"),
        "truth_csv": os.path.join(out_dir, "truth_traces.csv"),
        "metadata_json": os.path.join(out_dir, "JOINT_METADATA.json"),
        "summary_md": os.path.join(out_dir, "JOINT_SUMMARY.md"),
    }
    _write_trials(paths["trials_csv"], results)
    _write_metrics(paths["metrics_csv"], results)
    _write_truth(paths["truth_csv"], results)
    cfg = _config(TRIALS_REQUESTED, trials_used, design_reduced, projected, runtime)
    with open(paths["metadata_json"], "w") as fh:
        json.dump(cfg, fh, indent=2, sort_keys=True)
        fh.write("\n")
    _write_summary(paths["summary_md"], results, cfg)
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
    args = parser.parse_args(argv)
    paths = export(args.out)
    print("joint modulation fit artifacts:")
    for k, p in paths.items():
        print(f"  {k:14s} {p}")
    print("NOTE: synthetic only; alias_control A/f are not identifiable.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

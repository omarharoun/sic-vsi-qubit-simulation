"""inference_study.py -- synthetic T2-inference misspecification study.

DRAFT / SYNTHETIC ONLY. No experimental data, no fitting of measurements.
See README.md for the pre-declared design and reliability criterion.

Dependencies: NumPy + standard library only (no SciPy, no installs).

Run::

    python3 inference_study.py            # writes ./out
    python3 inference_study.py --out DIR  # writes DIR
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from typing import Dict, List

import numpy as np

# --------------------------------------------------------------------------
# Pre-declared configuration (see README.md section 1)
# --------------------------------------------------------------------------
SEED = 20261017
TRUE_T2_US = 80.0
TRUE_A = 0.30
TRUE_F_MHZ = 0.5
STRETCH = 1.0                       # pure exponential envelope
N_TRIALS = 200

# T2 fitting grid: 5..200 us inclusive, 0.1 us steps -> 1951 points.
T2_GRID = np.linspace(5.0, 200.0, 1951)

REL_BIAS_MAX = 0.10
REL_STD_MAX = 0.10
BOUNDARY_FRAC_MAX = 0.05
OUTSIDE_BAND = 0.10                 # +/-10% of T2_true

CASES: List[Dict] = [
    {
        "name": "full_range_sigma0.02",
        "tau": np.linspace(0.0, 200.0, 101),   # 2 us spacing
        "sigma": 0.02,
        "predeclared": True,
    },
    {
        "name": "full_range_sigma0.10",
        "tau": np.linspace(0.0, 200.0, 101),
        "sigma": 0.10,
        "predeclared": True,
    },
    {
        "name": "weak_observability_sigma0.10",
        "tau": np.linspace(0.0, 40.0, 21),     # weak: trace ends at 40 us
        "sigma": 0.10,
        "predeclared": True,
    },
    # --- extra, clearly separate resolved-modulation diagnostics (README 1.5) ---
    {
        "name": "diag_resolved_full_sigma0.02",
        "tau": np.linspace(0.0, 200.0, 2001),  # 0.1 us spacing resolves modulation
        "sigma": 0.02,
        "predeclared": False,
    },
    {
        "name": "diag_resolved_full_sigma0.10",
        "tau": np.linspace(0.0, 200.0, 2001),
        "sigma": 0.10,
        "predeclared": False,
    },
]

ASSUMPTIONS = ("envelope_only", "known_modulation")


# --------------------------------------------------------------------------
# Generator and model predictors
# --------------------------------------------------------------------------
def modulation_factor(tau, amplitude: float, frequency_mhz: float):
    """Bounded nuclear-spin modulation ``1 - A * sin(pi * f * tau)**2``."""
    tau = np.asarray(tau, dtype=float)
    return 1.0 - amplitude * np.sin(np.pi * frequency_mhz * tau) ** 2


def truth_trace(tau, t2_us: float = TRUE_T2_US, amplitude: float = TRUE_A,
                frequency_mhz: float = TRUE_F_MHZ):
    """Clean (noiseless) synthetic truth trace."""
    tau = np.asarray(tau, dtype=float)
    envelope = np.exp(-(tau / t2_us) ** STRETCH)
    return envelope * modulation_factor(tau, amplitude, frequency_mhz)


def envelope_predictor(tau, grid=T2_GRID):
    """Envelope-only model matrix ``exp(-tau/T2)`` of shape (n_tau, n_grid)."""
    tau = np.asarray(tau, dtype=float)
    grid = np.asarray(grid, dtype=float)
    return np.exp(-(tau[:, None] / grid[None, :]) ** STRETCH)


def known_modulation_predictor(tau, grid=T2_GRID, amplitude: float = TRUE_A,
                               frequency_mhz: float = TRUE_F_MHZ):
    """Oracle-modulation model matrix of shape (n_tau, n_grid)."""
    env = envelope_predictor(tau, grid)
    mod = modulation_factor(tau, amplitude, frequency_mhz)
    return env * mod[:, None]


def predictor_for(assumption: str, tau, grid=T2_GRID):
    if assumption == "envelope_only":
        return envelope_predictor(tau, grid)
    if assumption == "known_modulation":
        return known_modulation_predictor(tau, grid)
    raise ValueError(f"unknown assumption: {assumption!r}")


def generate_trials(tau, sigma: float, case_index: int, trials: int = N_TRIALS):
    """Deterministic noisy trials: clean truth + additive i.i.d. Gaussian."""
    rng = np.random.default_rng([SEED, int(case_index)])
    clean = truth_trace(tau)
    noise = rng.normal(0.0, sigma, size=(int(trials), clean.size))
    return clean[None, :] + noise


# --------------------------------------------------------------------------
# Vectorized least-squares grid search
# --------------------------------------------------------------------------
def fit_t2_grid(y, model, grid=T2_GRID):
    """Least-squares T2 estimate on the grid for each row of ``y``.

    ``y`` has shape (n_trials, n_tau); ``model`` has shape (n_tau, n_grid).
    Returns ``(t2_hat, grid_index)`` each of shape (n_trials,).
    """
    y = np.atleast_2d(np.asarray(y, dtype=float))
    model = np.asarray(model, dtype=float)
    yy = np.sum(y * y, axis=1, keepdims=True)          # (n_trials, 1)
    mm = np.sum(model * model, axis=0, keepdims=True)  # (1, n_grid)
    ym = y @ model                                     # (n_trials, n_grid)
    cost = yy - 2.0 * ym + mm
    idx = np.argmin(cost, axis=1)
    return grid[idx], idx


# --------------------------------------------------------------------------
# Metrics and reliability criterion
# --------------------------------------------------------------------------
def compute_metrics(estimates, grid=T2_GRID, true_t2: float = TRUE_T2_US) -> Dict:
    est = np.asarray(estimates, dtype=float)
    bias = float(np.mean(est) - true_t2)
    rel_bias = bias / true_t2
    std = float(np.std(est, ddof=1))
    rel_std = std / true_t2
    rmse = float(np.sqrt(np.mean((est - true_t2) ** 2)))
    lo, hi = (float(x) for x in np.percentile(est, [2.5, 97.5]))
    frac_out = float(np.mean(np.abs(est - true_t2) > OUTSIDE_BAND * true_t2))
    boundary = np.isclose(est, grid[0], atol=1e-9) | np.isclose(est, grid[-1], atol=1e-9)
    frac_boundary = float(np.mean(boundary))
    reliable = bool(
        abs(rel_bias) <= REL_BIAS_MAX
        and rel_std <= REL_STD_MAX
        and frac_boundary <= BOUNDARY_FRAC_MAX
    )
    return {
        "n_trials": int(est.size),
        "mean_t2_us": float(np.mean(est)),
        "bias_us": bias,
        "relative_bias": rel_bias,
        "std_us": std,
        "relative_std": rel_std,
        "rmse_us": rmse,
        "pct2_5_us": lo,
        "pct97_5_us": hi,
        "frac_outside_10pct": frac_out,
        "boundary_hit_fraction": frac_boundary,
        "reliable": reliable,
        "decision": "reliable" if reliable else "unreliable",
    }


# --------------------------------------------------------------------------
# Study driver
# --------------------------------------------------------------------------
def run_case(case: Dict, trials: int = N_TRIALS, grid=T2_GRID) -> Dict:
    idx = CASES.index(case)
    tau = np.asarray(case["tau"], dtype=float)
    y = generate_trials(tau, case["sigma"], idx, trials=trials)
    per_assumption = {}
    for assumption in ASSUMPTIONS:
        model = predictor_for(assumption, tau, grid)
        est, _ = fit_t2_grid(y, model, grid)
        per_assumption[assumption] = {
            "estimates": est,
            "metrics": compute_metrics(est, grid),
        }
    return {
        "name": case["name"],
        "tau": tau,
        "sigma": case["sigma"],
        "n_points": int(tau.size),
        "predeclared": case["predeclared"],
        "clean_truth": truth_trace(tau),
        "assumptions": per_assumption,
    }


def run_study(trials: int = N_TRIALS) -> List[Dict]:
    return [run_case(case, trials=trials) for case in CASES]


# --------------------------------------------------------------------------
# Deterministic export
# --------------------------------------------------------------------------
DISCLAIMER = [
    "DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS.",
    "Toy additive independent Gaussian noise; no experimental data.",
    "known_modulation uses the ORACLE A=0.30, f=0.5 (not achievable inference).",
    "Main 2 us design aliases the 0.5 MHz modulation (factor == 1 at samples).",
]


def _fmt(value) -> str:
    return f"{float(value):.10g}"


def _write_trials_csv(path: str, results: List[Dict]) -> None:
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        writer = csv.writer(fh)
        writer.writerow(["case", "sigma", "assumption", "trial", "t2_hat_us"])
        for res in results:
            for assumption in ASSUMPTIONS:
                est = res["assumptions"][assumption]["estimates"]
                for t in range(est.size):
                    writer.writerow(
                        [res["name"], _fmt(res["sigma"]), assumption, t, _fmt(est[t])]
                    )


def _write_metrics_csv(path: str, results: List[Dict]) -> None:
    cols = [
        "case", "predeclared", "sigma", "n_points", "assumption", "n_trials",
        "mean_t2_us", "bias_us", "relative_bias", "std_us", "relative_std",
        "rmse_us", "pct2_5_us", "pct97_5_us", "frac_outside_10pct",
        "boundary_hit_fraction", "decision",
    ]
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        writer = csv.writer(fh)
        writer.writerow(cols)
        for res in results:
            for assumption in ASSUMPTIONS:
                m = res["assumptions"][assumption]["metrics"]
                writer.writerow([
                    res["name"], res["predeclared"], _fmt(res["sigma"]),
                    res["n_points"], assumption, m["n_trials"],
                    _fmt(m["mean_t2_us"]), _fmt(m["bias_us"]), _fmt(m["relative_bias"]),
                    _fmt(m["std_us"]), _fmt(m["relative_std"]), _fmt(m["rmse_us"]),
                    _fmt(m["pct2_5_us"]), _fmt(m["pct97_5_us"]),
                    _fmt(m["frac_outside_10pct"]), _fmt(m["boundary_hit_fraction"]),
                    m["decision"],
                ])


def _write_truth_csv(path: str, results: List[Dict]) -> None:
    with open(path, "w", newline="") as fh:
        for line in DISCLAIMER:
            fh.write("# " + line + "\n")
        writer = csv.writer(fh)
        writer.writerow(["case", "tau_us", "clean_echo"])
        for res in results:
            for i in range(res["tau"].size):
                writer.writerow([res["name"], _fmt(res["tau"][i]), _fmt(res["clean_truth"][i])])


def _config_dict(trials: int) -> Dict:
    return {
        "artifact": "inference_identifiability",
        "status": "DRAFT / SYNTHETIC ONLY -- NOT A LABORATORY ANALYSIS",
        "seed": SEED,
        "n_trials": int(trials),
        "truth": {"t2_us": TRUE_T2_US, "A": TRUE_A, "f_mhz": TRUE_F_MHZ,
                  "damping": None, "stretch": STRETCH},
        "noise": "additive independent zero-mean Gaussian (coherence units)",
        "t2_grid_us": {"start": 5.0, "stop": 200.0, "step": 0.1,
                       "points": int(T2_GRID.size)},
        "assumptions": {
            "envelope_only": "model exp(-tau/T2); misspecified when modulation is resolved",
            "known_modulation": ("ORACLE: modulation fixed at A=0.30, f=0.5 MHz; "
                                 "optimistic, not achievable inference"),
        },
        "criterion": {
            "max_abs_relative_bias": REL_BIAS_MAX,
            "max_relative_std": REL_STD_MAX,
            "max_boundary_hit_fraction": BOUNDARY_FRAC_MAX,
            "outside_band": OUTSIDE_BAND,
        },
        "cases": [
            {"name": c["name"], "sigma": c["sigma"], "n_points": int(np.asarray(c["tau"]).size),
             "tau_range_us": [float(np.asarray(c["tau"]).min()), float(np.asarray(c["tau"]).max())],
             "predeclared": c["predeclared"]}
            for c in CASES
        ],
        "aliasing_note": (
            "At the predeclared 2 us sampling the 0.5 MHz modulation factor is "
            "identically 1 (sin(pi*k)=0), so envelope_only and known_modulation "
            "coincide on the main cases; the resolved 0.1 us diagnostic is where "
            "misspecification is observable."
        ),
        "disclaimers": DISCLAIMER,
        "numpy_version": np.__version__,
    }


def _write_metadata_json(path: str, trials: int) -> None:
    with open(path, "w") as fh:
        json.dump(_config_dict(trials), fh, indent=2, sort_keys=True)
        fh.write("\n")


def _write_summary_md(path: str, results: List[Dict], trials: int) -> None:
    cfg = _config_dict(trials)
    lines = ["# Inference-identifiability summary", "", "**" + cfg["status"] + "**", ""]
    lines.append("## Pre-declared criterion")
    cr = cfg["criterion"]
    lines.append(
        f"- reliable iff |relative bias| <= {cr['max_abs_relative_bias']}, "
        f"relative std <= {cr['max_relative_std']}, "
        f"boundary fraction <= {cr['max_boundary_hit_fraction']}"
    )
    lines.append(
        f"- seed {cfg['seed']}, {cfg['n_trials']} trials, truth "
        f"T2={cfg['truth']['t2_us']} us, A={cfg['truth']['A']}, f={cfg['truth']['f_mhz']} MHz"
    )
    lines.append("")
    lines.append("## Results")
    lines.append("")
    lines.append("| case | pre | sigma | pts | assumption | bias (us) | rel bias | rel std | RMSE | 2.5% | 97.5% | out>10% | bnd | decision |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for res in results:
        for assumption in ASSUMPTIONS:
            m = res["assumptions"][assumption]["metrics"]
            lines.append(
                "| {name} | {pre} | {sig} | {pts} | {asm} | {b} | {rb} | {rs} | {rmse} | "
                "{lo} | {hi} | {fo} | {bd} | {dec} |".format(
                    name=res["name"], pre="Y" if res["predeclared"] else "n",
                    sig=_fmt(res["sigma"]), pts=res["n_points"], asm=assumption,
                    b=_fmt(m["bias_us"]), rb=_fmt(m["relative_bias"]),
                    rs=_fmt(m["relative_std"]), rmse=_fmt(m["rmse_us"]),
                    lo=_fmt(m["pct2_5_us"]), hi=_fmt(m["pct97_5_us"]),
                    fo=_fmt(m["frac_outside_10pct"]), bd=_fmt(m["boundary_hit_fraction"]),
                    dec=m["decision"],
                )
            )
    lines.append("")
    lines.append("## Notes")
    for line in DISCLAIMER:
        lines.append(f"- {line}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def export(out_dir: str, trials: int = N_TRIALS) -> Dict[str, str]:
    os.makedirs(out_dir, exist_ok=True)
    results = run_study(trials=trials)
    paths = {
        "trials_csv": os.path.join(out_dir, "inference_trials.csv"),
        "metrics_csv": os.path.join(out_dir, "inference_metrics.csv"),
        "truth_csv": os.path.join(out_dir, "truth_traces.csv"),
        "metadata_json": os.path.join(out_dir, "INFERENCE_METADATA.json"),
        "summary_md": os.path.join(out_dir, "INFERENCE_SUMMARY.md"),
    }
    _write_trials_csv(paths["trials_csv"], results)
    _write_metrics_csv(paths["metrics_csv"], results)
    _write_truth_csv(paths["truth_csv"], results)
    _write_metadata_json(paths["metadata_json"], trials)
    _write_summary_md(paths["summary_md"], results, trials)
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
    args = parser.parse_args(argv)
    paths = export(args.out)
    print("synthetic inference study artifacts:")
    for key, path in paths.items():
        print(f"  {key:14s} {path}")
    print("NOTE: synthetic only; known_modulation is an oracle control.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""export_scenarios.py -- deterministic CSV export of ILLUSTRATIVE V_Si echo curves.

DRAFT / ILLUSTRATIVE / UNFITTED SCENARIOS. The exported numbers are **not**
hardware calibration, **not** a fit, and carry **no** uncertainty estimates.
Nothing here is digitized from Carter or Widmann.

Run::

    python3 export_scenarios.py            # writes into ./out
    python3 export_scenarios.py --out DIR  # writes into DIR

Only NumPy is used (SciPy is not required).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from typing import Dict, List

import numpy as np

import rt_vsi_echo as model

# --------------------------------------------------------------------------
# Scenario definitions (all illustrative; see README.md)
# --------------------------------------------------------------------------
TAU_START_US = 0.0
TAU_STOP_US = 200.0
TAU_POINTS = 2001
FIELDS_MT = [0.0, 17.0, 34.0, 51.0, 68.0]
STRETCH = 1.0  # pure exponential limit

# Each scenario maps a field (mT) to its modulation. The modulated scenarios
# track the 29Si Larmor frequency (0 at zero field, 0.576 MHz at 68 mT).
# Earlier versions used a fixed 0.5 MHz at every field, which is unphysical.
SCENARIOS: List[Dict] = [
    {
        "name": "modulation_off",
        "description": "pure exponential envelope; modulation disabled (A = 0)",
        "modulation_at": lambda field: model.NuclearSpinModulation(amplitude=0.0, frequency_mhz=0.0),
        "amplitude": 0.0,
        "damping_us": None,
    },
    {
        "name": "modulation_on",
        "description": (
            "illustrative undamped modulation at the 29Si Larmor frequency "
            "(A = 0.3, f = |gamma_29Si| B)"
        ),
        "modulation_at": lambda field: model.NuclearSpinModulation.larmor_tracking(
            field, "29Si", amplitude=0.3
        ),
        "amplitude": 0.3,
        "damping_us": None,
    },
    {
        "name": "modulation_on_damped",
        "description": (
            "illustrative damped modulation at the 29Si Larmor frequency "
            "(A = 0.3, f = |gamma_29Si| B, tau_mod = 100 us; relaxes to 1 - A/2)"
        ),
        "modulation_at": lambda field: model.NuclearSpinModulation.larmor_tracking(
            field, "29Si", amplitude=0.3, damping_us=100.0
        ),
        "amplitude": 0.3,
        "damping_us": 100.0,
    },
]

DISCLAIMER = [
    "DRAFT / ILLUSTRATIVE / UNFITTED SCENARIO -- NOT HARDWARE CALIBRATION.",
    "No fit, no digitized data, no confidence intervals, no calibrated modulation.",
    "tau is the inter-pulse delay (echo at 2 tau); T2 is defined against tau.",
    "Ensemble V2 anchor (Carter 2015): RT echo T2 < 10 us at low field, ~80 us at 68 mT.",
    "Single V2 (Widmann 2015): T1 = 500 us; T2 inconclusive; ~160 us lower bound;",
    "~1 ms is an upper-limit estimate from T1 and is NOT a measured T2.",
    "Widmann (single centres) is NOT used as an ensemble curve point. Do not extrapolate beyond measured fields.",
]


def _fmt(value: float) -> str:
    """Deterministic fixed-format float rendering for CSV cells."""
    return f"{float(value):.10g}"


def _scenario_metadata() -> List[Dict]:
    out = []
    for sc in SCENARIOS:
        out.append(
            {
                "name": sc["name"],
                "description": sc["description"],
                "modulation_amplitude": sc["amplitude"],
                "modulation_frequency_mhz_by_field": {
                    _fmt(f): round(sc["modulation_at"](f).frequency_mhz, 9) for f in FIELDS_MT
                },
                "modulation_damping_us": sc["damping_us"],
            }
        )
    return out


def build_curves():
    """Return the deterministic list of curve records (no I/O)."""
    tau = np.linspace(TAU_START_US, TAU_STOP_US, TAU_POINTS)
    scenario = model.FieldT2Scenario()
    records = []
    for sc in SCENARIOS:
        for field in FIELDS_MT:
            res = model.simulate(
                tau, field, scenario=scenario, modulation=sc["modulation_at"](field),
                stretch=STRETCH,
            )
            records.append(
                {
                    "scenario": sc["name"],
                    "field_mT": field,
                    "tau_us": tau,
                    "t2_us": float(np.asarray(res["t2_us"])),
                    "envelope": res["envelope"],
                    "modulation": res["modulation"],
                    "echo": res["echo"],
                }
            )
    return records


def _comment_header(fh) -> None:
    for line in DISCLAIMER:
        fh.write("# " + line + "\n")


def _write_long_csv(path: str, records) -> None:
    with open(path, "w", newline="") as fh:
        _comment_header(fh)
        writer = csv.writer(fh)
        writer.writerow(
            ["scenario", "field_mT", "tau_us", "t2_us", "envelope", "modulation", "echo_amplitude"]
        )
        for rec in records:
            n = len(rec["tau_us"])
            for i in range(n):
                writer.writerow(
                    [
                        rec["scenario"],
                        _fmt(rec["field_mT"]),
                        _fmt(rec["tau_us"][i]),
                        _fmt(rec["t2_us"]),
                        _fmt(rec["envelope"][i]),
                        _fmt(rec["modulation"][i]),
                        _fmt(rec["echo"][i]),
                    ]
                )


def _write_summary_csv(path: str, records) -> None:
    probe_times = [1.0, 10.0, 100.0, 200.0]

    def echo_at(tau, echo, t):
        idx = int(np.argmin(np.abs(tau - t)))
        return echo[idx]

    with open(path, "w", newline="") as fh:
        _comment_header(fh)
        writer = csv.writer(fh)
        writer.writerow(
            [
                "scenario",
                "field_mT",
                "t2_us",
                "modulation_amplitude",
                "modulation_frequency_mhz",
                *[f"echo_at_{_fmt(t)}us" for t in probe_times],
            ]
        )
        mod_by_name = {s["name"]: s["modulation_at"] for s in SCENARIOS}
        for rec in records:
            m = mod_by_name[rec["scenario"]](rec["field_mT"])
            writer.writerow(
                [
                    rec["scenario"],
                    _fmt(rec["field_mT"]),
                    _fmt(rec["t2_us"]),
                    _fmt(m.amplitude),
                    _fmt(m.frequency_mhz),
                    *[_fmt(echo_at(rec["tau_us"], rec["echo"], t)) for t in probe_times],
                ]
            )


def _metadata_dict() -> Dict:
    default_scenario = model.FieldT2Scenario()
    return {
        "artifact": "rt_vsi_echo_model",
        "status": "DRAFT / ILLUSTRATIVE / UNFITTED SCENARIOS -- NOT HARDWARE CALIBRATION",
        "generator": "export_scenarios.py",
        "numpy_version": np.__version__,
        "tau_grid_us": {"start": TAU_START_US, "stop": TAU_STOP_US, "points": TAU_POINTS},
        "tau_convention": "inter-pulse delay; echo forms at 2 tau; T2 defined against tau",
        "fields_mT": FIELDS_MT,
        "stretch": STRETCH,
        "field_scenario": {
            "field_ref_mt": default_scenario.field_ref_mt,
            "t2_at_ref_us": default_scenario.t2_at_ref_us,
            "t2_at_low_field_us": default_scenario.t2_at_low_field_us,
            "t2_at_low_field_note": (
                "scenario choice BELOW the Carter '<10 us at low field' bound; "
                "not a measurement"
            ),
            "shape": "straight interpolation between endpoints; clamped; NOT a fit",
        },
        "scenarios": _scenario_metadata(),
        "provenance": {"carter_2015": model.CARTER_2015, "widmann_2015": model.WIDMANN_2015},
        "widmann_reference": model.widmann_reference(),
        "disclaimers": DISCLAIMER,
    }


def _write_metadata_json(path: str) -> None:
    with open(path, "w") as fh:
        json.dump(_metadata_dict(), fh, indent=2, sort_keys=True)
        fh.write("\n")


def _write_metadata_md(path: str) -> None:
    meta = _metadata_dict()
    lines = ["# Scenario metadata", "", "**" + meta["status"] + "**", ""]
    lines.append("## Disclaimers")
    for d in DISCLAIMER:
        lines.append(f"- {d}")
    lines.append("")
    lines.append("## Grid")
    lines.append(
        f"- tau: {meta['tau_grid_us']['start']} to {meta['tau_grid_us']['stop']} us "
        f"({meta['tau_grid_us']['points']} points)"
    )
    lines.append(f"- fields (mT): {meta['fields_mT']}")
    lines.append(f"- stretch: {meta['stretch']} (pure exponential limit)")
    lines.append("")
    lines.append("## Field scenario (illustrative, unfitted)")
    fs = meta["field_scenario"]
    lines.append(f"- field_ref_mt: {fs['field_ref_mt']}")
    lines.append(f"- t2_at_ref_us: {fs['t2_at_ref_us']}")
    lines.append(f"- t2_at_low_field_us: {fs['t2_at_low_field_us']} ({fs['t2_at_low_field_note']})")
    lines.append(f"- shape: {fs['shape']}")
    lines.append("")
    lines.append("## Scenarios")
    for sc in meta["scenarios"]:
        lines.append(
            f"- `{sc['name']}`: A={sc['modulation_amplitude']}, "
            f"f by field (MHz)={sc['modulation_frequency_mhz_by_field']}, "
            f"tau_mod={sc['modulation_damping_us']} -- {sc['description']}"
        )
    lines.append("")
    lines.append("## Provenance")
    for key in ("carter_2015", "widmann_2015"):
        p = meta["provenance"][key]
        lines.append(f"- {p['citation']} -- DOI {p['doi']} -- {p['arxiv']}")
        lines.append(f"  - system: {p['system']}")
        lines.append(f"  - measured: {p['measured']}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def export(out_dir: str) -> Dict[str, str]:
    """Write all deterministic artifacts into ``out_dir``. Returns paths."""
    os.makedirs(out_dir, exist_ok=True)
    records = build_curves()
    paths = {
        "long_csv": os.path.join(out_dir, "rt_vsi_scenarios.csv"),
        "summary_csv": os.path.join(out_dir, "rt_vsi_scenario_summary.csv"),
        "metadata_json": os.path.join(out_dir, "SCENARIO_METADATA.json"),
        "metadata_md": os.path.join(out_dir, "SCENARIO_METADATA.md"),
    }
    _write_long_csv(paths["long_csv"], records)
    _write_summary_csv(paths["summary_csv"], records)
    _write_metadata_json(paths["metadata_json"])
    _write_metadata_md(paths["metadata_md"])
    return paths


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"),
        help="output directory (default: ./out)",
    )
    args = parser.parse_args(argv)
    paths = export(args.out)
    rows = len(SCENARIOS) * len(FIELDS_MT) * TAU_POINTS
    print("wrote illustrative V_Si scenario artifacts:")
    for key, path in paths.items():
        print(f"  {key:14s} {path}")
    print(f"  long-format rows: {rows}")
    print("NOTE: illustrative/unfitted scenarios, not hardware calibration.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

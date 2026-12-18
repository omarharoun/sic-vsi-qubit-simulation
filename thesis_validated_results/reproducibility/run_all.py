"""Run every reproducibility check for notebooks 11 to 21 and write a report.

    python run_all.py          # everything except the distance-5 pair search (~5 s)
    python run_all.py --full   # also the distance-5 search (~75 s)

Writes reproducibility_report.json next to this file. Exit code 1 if any check fails.
"""
import json
import sys
from pathlib import Path

import check_frozen_statistics
import rebuild_distance_bounds
import rebuild_distillation
import rebuild_orientation
import rebuild_s_injection
import rebuild_y_projection


def main(full):
    report = []
    for r in check_frozen_statistics.run():
        report.append(dict(notebook=r["notebook"], kind="recomputed from frozen counts", check=r["check"],
                           reproduced=r["reproduced"]))
    for r in rebuild_distillation.run():
        report.append(dict(notebook=r["notebook"], kind="independent exact calculation", check=r["check"],
                           reproduced=r["reproduced"]))
    o = rebuild_orientation.compare()
    report.append(dict(notebook=12, kind="logical-level reconstruction",
                       check="ideal H/CNOT algebra d=3,5,7 (all orientations, mixed-pairing control) and "
                             f"{o['total_trajectories']} incoming-Pauli trajectories over 16 cases, all restored; "
                             "wrong-orientation decoding detected",
                       reproduced=o["match"]))
    s = rebuild_s_injection.compare()
    report.append(dict(notebook=15, kind="logical-level reconstruction",
                       check="encoded S injection d=3,5,7: trials, corrected and uncorrected failures, readout "
                             "syndromes, transversal CNOT count",
                       reproduced=all(r["match"] for r in s)))
    y = rebuild_y_projection.compare()
    report.append(dict(notebook=16, kind="logical-level reconstruction",
                       check="product-Y projection audit d=3,5,7: uniform check bits, relation sign, "
                             "undetectable Z locations, number of checks in the relation",
                       reproduced=all(r["match"] and r["rebuilt"]["checks_in_relation"] == r["frozen_checks_in_relation"]
                                      for r in y)))
    for d in ((3, 5) if full else (3,)):
        rows = rebuild_distance_bounds.audit(d)
        ok = all(r["undetected_weight_found"] == d and r["weight_le2_excluded"] and r.get("weight_le4_excluded", True)
                 for r in rows)
        report.append(dict(notebook=19, kind="independent standard circuit (not the original)",
                           check=f"minimum undetected logical weight = {d} at d={d}, both bases", reproduced=ok,
                           details=rows))
    out = Path(__file__).resolve().parent / "reproducibility_report.json"
    out.write_text(json.dumps(report, indent=1) + "\n")
    for r in report:
        print(f"nb {r['notebook']:>2}  {'OK  ' if r['reproduced'] else 'FAIL'}  [{r['kind']}] {r['check']}")
    return all(r["reproduced"] for r in report)


if __name__ == "__main__":
    sys.exit(0 if main("--full" in sys.argv) else 1)

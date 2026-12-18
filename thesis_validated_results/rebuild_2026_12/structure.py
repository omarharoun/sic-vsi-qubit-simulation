"""Notebook 19 and 21 structural quantities on the December 2026 rebuild.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. For the d-round schedule it
reports remote CNOTs, detectors, untimed single-event signature groups,
ambiguous groups (one detector signature with two logical labels), silent
logical mechanisms and assigned durations for the legacy and revised
measurement orders. The untimed model keeps primitive and optical noise and
switches off nuclear and buffer dephasing.
"""
import dataclasses
import json
import math
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compiler import build  # noqa: E402
from timing import DEFAULT  # noqa: E402

UNTIMED = dataclasses.replace(DEFAULT, nuclear_T2_s=math.inf, buffer_T2_s=math.inf)


def signature_groups(circ):
    labels = defaultdict(set)
    mechanisms = 0
    for inst in circ.detector_error_model(decompose_errors=False).flattened():
        if inst.type != "error":
            continue
        mechanisms += 1
        dets, obs = set(), 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= 1 << t.val
        labels[frozenset(dets)].add(obs)
    ambiguous = sum(1 for v in labels.values() if len(v) > 1)
    silent = sorted(o for o in labels.get(frozenset(), set()) if o)
    return dict(dem_mechanisms=mechanisms, signature_groups=len(labels), ambiguous_groups=ambiguous,
                silent_logical_effects=silent)


def main(distances=(3, 5, 7)):
    rows = []
    for d in distances:
        for basis in "ZX":
            circ, _ = build(d, basis, d, d, params=UNTIMED)
            g = signature_groups(circ)
            _, legacy = build(d, basis, d, d, measurement_order=True, noisy=False)
            _, revised = build(d, basis, d, d, measurement_order=False, noisy=False)
            rows.append(dict(distance=d, basis=basis, remote_CX=legacy["remote_CX"], detectors=legacy["detectors"],
                             **g, duration_legacy_s=legacy["duration_s"], duration_revised_s=revised["duration_s"],
                             link_coefficient=legacy["link_wait_s"] * DEFAULT.rate_Hz,
                             local_service_s=legacy["local_service_s"], layers=legacy["layers"]))
            print(rows[-1], flush=True)
    out = os.path.join(HERE, "results", "structure.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(dict(scope="December 2026 rebuild: notebook 19/21 structural quantities", rows=rows), open(out, "w"), indent=1)


if __name__ == "__main__":
    main()

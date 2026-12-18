"""Rerun the saved distance studies on the December 2026 rebuild.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Shot counts, seed bases and
cases follow the saved analysis plans (timed_scaling500, drounds500,
reordered500). A shot fails when either terminal logical bit is misdecoded;
a non-optimal solve is counted as unknown, never as a success.

The rebuilt scheduler gives shorter durations than the saved ones, so each
study is run twice: on the rebuilt schedule ("native") and with nuclear
dephasing stretched to the saved duration ("matched"). Neither variant was
adjusted after seeing results.

Usage: python studies.py run [--workers 4]   (resumable; writes results/)
       python studies.py summarize
"""
import argparse
import hashlib
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compiler import build  # noqa: E402
from decoder import MilpDecoder  # noqa: E402

RESULTS = os.path.join(HERE, "results")
SHOTS = 500
CHUNK = 25

# Saved durations (seconds) from the frozen JSON files.
SAVED_FIXED = {(3, "Z"): 0.4851409840159839, (3, "X"): 0.4840309840159839,
               (5, "Z"): 1.009973431753442, (5, "X"): 1.008863431753442,
               (7, "Z"): 1.9846557877307784, (7, "X"): 1.9835457877307785}  # scalable_complete_timed.json
SAVED_DROUNDS = {(3, "Z"): 1.121610867465867, (3, "X"): 1.120500867465867,
                 (5, "Z"): 3.661611746031761, (5, "X"): 3.660501746031761}  # scalable_drounds_latency_floor.json
SAVED_REORDERED = {(3, "Z"): 0.9495608674658691, (3, "X"): 0.9495608674658691,
                   (5, "Z"): 2.7092317460317554, (5, "X"): 2.7092317460317554}  # scalable_drounds_reordered_timed.json


def study_cases():
    cases = []
    # notebook 11: prep round + one round after the transversal CNOT
    for variant in ("native", "matched"):
        for i, (d, b) in enumerate([(3, "Z"), (3, "X"), (5, "Z"), (5, "X"), (7, "Z"), (7, "X")]):
            cases.append(dict(study="timed_scaling500", variant=variant, d=d, basis=b, rounds=(0, 1),
                              seed=959000 + i, match=SAVED_FIXED[(d, b)] if variant == "matched" else None))
    # notebook 20: d rounds before and after, legacy measurement order
    for variant in ("native", "matched"):
        for i, (d, b) in enumerate([(3, "Z"), (3, "X"), (5, "Z"), (5, "X")]):
            cases.append(dict(study="drounds500", variant=variant, d=d, basis=b, rounds=(d, d),
                              seed=991000 + i, match=SAVED_DROUNDS[(d, b)] if variant == "matched" else None))
    # notebook 21: revised (reordered) measurement order
    for variant in ("native", "matched"):
        for i, (d, b) in enumerate([(3, "Z"), (3, "X"), (5, "Z"), (5, "X")]):
            cases.append(dict(study="reordered500", variant=variant, d=d, basis=b, rounds=(d, d),
                              seed=993000 + i, match=SAVED_REORDERED[(d, b)] if variant == "matched" else None,
                              measurement_order=False))
    return cases


def case_key(c):
    return f"{c['study']}_{c['variant']}_d{c['d']}_{c['basis']}"


def build_case(c):
    return build(c["d"], c["basis"], *c["rounds"], measurement_order=c.get("measurement_order", True),
                 match_duration_s=c["match"])


def run_chunk(args):
    c, start = args
    path = os.path.join(RESULTS, "chunks", f"{case_key(c)}_{start:04d}.json")
    if os.path.exists(path):
        return path
    circ, stats = build_case(c)
    dem = circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    dec = MilpDecoder(dem)
    det, obs = circ.compile_detector_sampler(seed=c["seed"]).sample(SHOTS, separate_observables=True)
    out = []
    t0 = time.time()
    for i in range(start, min(start + CHUNK, SHOTS)):
        pred, ok, _ = dec.decode(det[i])
        actual = int(sum(int(b) << k for k, b in enumerate(obs[i])))
        out.append(dict(shot=i, outcome="unknown" if not ok else ("fail" if pred != actual else "ok")))
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(dict(case=case_key(c), start=start, seconds=time.time() - t0, shots=out), f)
    os.replace(tmp, path)
    return path


def run(workers):
    os.makedirs(os.path.join(RESULTS, "chunks"), exist_ok=True)
    cases = study_cases()
    meta = {}
    for c in cases:
        circ, stats = build_case(c)
        meta[case_key(c)] = dict(case={k: v for k, v in c.items()}, stats=stats,
                                 circuit_sha256=hashlib.sha256(str(circ).encode()).hexdigest())
    with open(os.path.join(RESULTS, "cases.json"), "w") as f:
        json.dump(meta, f, indent=1)
    # cheap cases first so partial results arrive early
    cost = lambda c: c["d"] ** 2 * (c["rounds"][0] + c["rounds"][1] + 1)
    tasks = [(c, s) for c in sorted(cases, key=cost) for s in range(0, SHOTS, CHUNK)]
    with Pool(workers) as pool:
        for n, p in enumerate(pool.imap_unordered(run_chunk, tasks), 1):
            if n % 20 == 0:
                print(f"{n}/{len(tasks)} chunks", flush=True)


def summarize():
    meta = json.load(open(os.path.join(RESULTS, "cases.json")))
    rows, outcomes = {}, {}
    for key in meta:
        outcomes[key] = ["?"] * SHOTS
        fails = unknown = done = 0
        secs = 0.0
        for s in range(0, SHOTS, CHUNK):
            p = os.path.join(RESULTS, "chunks", f"{key}_{s:04d}.json")
            if not os.path.exists(p):
                continue
            ch = json.load(open(p))
            secs += ch["seconds"]
            for r in ch["shots"]:
                outcomes[key][r["shot"]] = {"ok": ".", "fail": "F", "unknown": "U"}[r["outcome"]]
                done += 1
                fails += r["outcome"] == "fail"
                unknown += r["outcome"] == "unknown"
        rows[key] = dict(meta[key], shots_done=done, known_failures=fails, unknown=unknown, solver_seconds=secs)
    with open(os.path.join(RESULTS, "counts.json"), "w") as f:
        json.dump(rows, f, indent=1)
    # one string per case, one character per shot: "." correct, "F" failure, "U" unknown
    with open(os.path.join(RESULTS, "shot_outcomes.json"), "w") as f:
        json.dump({k: "".join(v) for k, v in outcomes.items()}, f, indent=1)
    for k, r in rows.items():
        print(f"{k:40s} {r['known_failures']:4d}/{r['shots_done']:3d} unknown {r['unknown']}  dur {r['stats']['duration_s']:.3f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "summarize"])
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    run(a.workers) if a.cmd == "run" else summarize()

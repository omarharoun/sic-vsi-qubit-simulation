"""Simplified notebook 18 study: mean-model versus timing-conditioned decoding.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE, AND A SIMPLER EXPERIMENT. The
original study used a 40-cell adaptive instrument with conditional follow-up
rounds, which is not documented well enough to rebuild. This version uses the
rebuilt distance-3 X-basis (++) circuit with one preparation round and one
round after the transversal CNOT, and no follow-up.

Each trajectory draws joint random link timing: every remote-CNOT layer with k
links waits for the slowest of k exponential link completions (300 Hz), and
each Bell pair's buffer age is that wait minus its own completion time. The
trajectory is simulated with exactly those dephasing probabilities and decoded
twice on the same detection events: with the mean-timing model (what the
distance studies use) and with the trajectory's own timing ("conditioned").
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compiler import emit, memory_cnot_program, schedule  # noqa: E402
from decoder import MilpDecoder  # noqa: E402
from timing import DEFAULT  # noqa: E402

SHOTS = 2000
SEED = 9302601  # seed of the saved joint200 plan; the 2000-shot seed is not saved
D, BASIS, ROUNDS = 3, "X", (0, 1)

_layout, _prog = memory_cnot_program(D, BASIS, *ROUNDS)
_layers = schedule(_prog, DEFAULT)
_mean_circ, _ = emit(_layout, _prog, _layers, DEFAULT)
_mean_dec = None


def trajectory(i):
    global _mean_dec
    if _mean_dec is None:
        _mean_dec = MilpDecoder(_mean_circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True))
    rng = np.random.default_rng([SEED, i])

    def draw(li, k):
        t = rng.exponential(1.0 / DEFAULT.rate_Hz, size=k)
        w = t.max()
        return w, list(w - t)

    circ, stats = emit(_layout, _prog, _layers, DEFAULT, wait_override=draw)
    det, obs = circ.compile_detector_sampler(seed=SEED + i).sample(1, separate_observables=True)
    actual = int(sum(int(b) << k for k, b in enumerate(obs[0])))
    cond = MilpDecoder(circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True))
    pm, okm, _ = _mean_dec.decode(det[0])
    pc, okc, _ = cond.decode(det[0])
    lab = lambda p, ok: "unknown" if not ok else ("fail" if p != actual else "ok")
    return dict(shot=i, mean=lab(pm, okm), conditioned=lab(pc, okc), duration_s=stats["duration_s"])


def main(workers=4):
    out = os.path.join(HERE, "results", "joint_timing.json")
    with Pool(workers) as pool:
        rows = pool.map(trajectory, range(SHOTS), chunksize=20)
    json.dump(dict(scope=__doc__, distance=D, basis=BASIS, rounds=ROUNDS, shots=SHOTS, seed=SEED, rows=rows),
              open(out, "w"))
    m = sum(r["mean"] == "fail" for r in rows); c = sum(r["conditioned"] == "fail" for r in rows)
    print("mean", m, "conditioned", c)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)

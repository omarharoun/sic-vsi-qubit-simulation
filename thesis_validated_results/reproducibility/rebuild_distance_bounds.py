"""Notebook 19: minimum undetected logical weight of a d-round transversal-CNOT
schedule, checked on an INDEPENDENT standard circuit.

This is not the original circuit. The original flagged SiC circuits (569 remote
CNOTs and 224 detectors at d=3) came from the physical compiler in the research
workspace, which is not in this repository. This script builds a textbook
version of the same schedule in Stim: two rotated surface-code patches (layout.py)
with one ancilla per check, one preparation round plus d rounds, a transversal
CNOT, d more rounds and destructive readout, with a depolarizing fault after
every operation. It then asks whether the schedule itself, with standard
syndrome extraction, keeps circuit distance d.

Method:
  * weight <= 2 excluded exactly by grouping error mechanisms by detector set
    (as notebook 19 describes for distance 3);
  * at d=5, weight <= 4 excluded by an exact pair-collision search: two pairs
    with the same combined detector set but different logical effect would give
    an undetected weight-4 (or lower) error. Detector sets are compared in full,
    and 64-bit hashes are only used as an index;
  * an undetected error of weight d is found with Stim's search, so the minimum
    equals d.
"""
import itertools
import random
import sys
from collections import defaultdict

import numpy as np
import stim

from layout import Patch

P = 1e-3


def build(d, basis):
    a, b = Patch(d, 0, 0), Patch(d, d * d, 0)
    n_data = 2 * d * d
    anc = {}
    nxt = n_data
    for pi, patch in enumerate((a, b)):
        for ci, c in enumerate(patch.checks):
            anc[(pi, ci)] = nxt
            nxt += 1

    def ordered(patch, check):
        # NW, NE, SW, SE for X checks; NW, SW, NE, SE for Z checks (hook errors
        # then run perpendicular to the matching logical operator).
        cells = sorted(patch.grid(q) for q in check["data"])
        r0, c0 = min(r for r, _ in cells), min(c for _, c in cells)
        if len(cells) == 2:
            rows = {r for r, _ in cells}
            if len(rows) == 1:  # horizontal pair on top or bottom boundary
                r = cells[0][0]
                r0 = r - 1 if r == 0 else r
            else:
                c = cells[0][1]
                c0 = c - 1 if c == 0 else c
        slots = [(r0, c0), (r0, c0 + 1), (r0 + 1, c0), (r0 + 1, c0 + 1)]
        if check["axis"] == "Z":
            slots = [slots[0], slots[2], slots[1], slots[3]]
        out = []
        for r, c in slots:
            if 0 <= r < d and 0 <= c < d:
                q = patch.offset + r * d + c
                out.append(q if q in check["data"] else None)
            else:
                out.append(None)
        return out

    circ = stim.Circuit()
    data = list(range(n_data))
    ancillas = list(range(n_data, nxt))
    circ.append("R" if basis == "Z" else "RX", data)
    circ.append("DEPOLARIZE1", data, P)
    history = []  # list of dicts (patch, check) -> measurement index

    def round_():
        circ.append("R", ancillas)
        circ.append("DEPOLARIZE1", ancillas, P)
        xs = [anc[k] for k in anc if (a, b)[k[0]].checks[k[1]]["axis"] == "X"]
        circ.append("H", xs)
        circ.append("DEPOLARIZE1", xs, P)
        for step in range(4):
            pairs = []
            for (pi, ci), aq in anc.items():
                patch = (a, b)[pi]
                c = patch.checks[ci]
                q = ordered(patch, c)[step]
                if q is None:
                    continue
                pairs += [aq, q] if c["axis"] == "X" else [q, aq]
            circ.append("CX", pairs)
            circ.append("DEPOLARIZE2", pairs, P)
            idle = sorted(set(range(nxt)) - set(pairs))
            circ.append("DEPOLARIZE1", idle, P)
        circ.append("H", xs)
        circ.append("DEPOLARIZE1", xs, P)
        circ.append("X_ERROR", ancillas, P)
        start = circ.num_measurements
        circ.append("M", ancillas)
        history.append({k: start + i for i, k in enumerate(anc)})

    def rec(idx):
        return stim.target_rec(idx - circ.num_measurements)

    def axis(k):
        return (a, b)[k[0]].checks[k[1]]["axis"]

    def deterministic_first(k):
        return axis(k) == basis

    rounds_before = 1 + d
    for r in range(rounds_before):
        round_()
        for k in anc:
            if r == 0:
                if deterministic_first(k):
                    circ.append("DETECTOR", [rec(history[-1][k])])
            else:
                circ.append("DETECTOR", [rec(history[-1][k]), rec(history[-2][k])])
    pairs = []
    for qa, qb in zip(a.data, b.data):
        pairs += [qa, qb]
    circ.append("CX", pairs)
    circ.append("DEPOLARIZE2", pairs, P)
    nb = len(a.checks)
    for r in range(d):
        round_()
        for k in anc:
            prev = [history[-2][k]]
            if r == 0:
                pi, ci = k
                if pi == 0 and axis(k) == "X":   # X_a -> X_a X_b
                    prev.append(history[-2][(1, ci)])
                if pi == 1 and axis(k) == "Z":   # Z_b -> Z_a Z_b
                    prev.append(history[-2][(0, ci)])
            circ.append("DETECTOR", [rec(history[-1][k])] + [rec(m) for m in prev])
    circ.append("X_ERROR" if basis == "Z" else "Z_ERROR", data, P)
    start = circ.num_measurements
    circ.append("M" if basis == "Z" else "MX", data)
    final = {q: start + i for i, q in enumerate(data)}
    for k in anc:
        if axis(k) == basis:
            patch = (a, b)[k[0]]
            c = patch.checks[k[1]]
            circ.append("DETECTOR", [rec(final[q]) for q in c["data"]] + [rec(history[-1][k])])
    if basis == "Z":
        obs = [a.logical_z, [q for q in a.logical_z] + list(b.logical_z)]  # Z_a, Z_a Z_b (= Z_b before CNOT)
    else:
        obs = [list(a.logical_x) + list(b.logical_x), b.logical_x]          # X_a X_b (= X_a before), X_b
    for i, qs in enumerate(obs):
        circ.append("OBSERVABLE_INCLUDE", [rec(final[q]) for q in qs], i)
    return circ


def mechanisms(circ):
    dem = circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    out = []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets, obs = set(), 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= 1 << t.val
        out.append((frozenset(dets), obs))
    return out


def no_undetected_upto2(mechs):
    groups = defaultdict(set)
    for dets, obs in mechs:
        groups[dets].add(obs)
    if any(o for o in groups.get(frozenset(), ())):
        return False
    return all(len(v) == 1 for k, v in groups.items())


def no_undetected_upto4(mechs, num_detectors, seed=12345):
    """Exact exclusion of undetected logical errors of weight <= 4.

    Such an error is a set of at most four mechanisms whose detector sets cancel
    and whose logical effects do not. Split it into two halves of at most two
    mechanisms: the halves have equal detector sets and different logical
    effects. So it is enough to find all pairs (and singles) with equal detector
    sets. Detector sets are hashed with random 64-bit keys (XOR is linear, so equal
    sets always share a hash); every hash match with different logical effect is
    checked on the full detector sets, so hash collisions cannot cause a miss or a
    false alarm. Returns (excluded, pairs_checked).
    """
    if not no_undetected_upto2(mechs):
        return False, 0
    items = list(dict.fromkeys(mechs))
    rng = random.Random(seed)
    keys = np.array([rng.getrandbits(63) for _ in range(num_detectors)], dtype=np.uint64)
    fp = np.array([np.bitwise_xor.reduce(keys[sorted(d)]) if d else 0 for d, _ in items], dtype=np.uint64)
    ob = np.array([o for _, o in items], dtype=np.uint8)
    m = len(items)
    ii, jj = np.triu_indices(m, k=1)
    ii, jj = ii.astype(np.int32), jj.astype(np.int32)
    pf = fp[ii] ^ fp[jj]
    po = ob[ii] ^ ob[jj]
    order = np.argsort(pf, kind="stable")
    pf, po, ii, jj = pf[order], po[order], ii[order], jj[order]
    same = pf[1:] == pf[:-1]

    def full(i, j):
        return items[i][0] ^ items[j][0]

    # pair versus pair (weight 4, or weight 2/3 if they overlap)
    idx = np.nonzero(same & (po[1:] != po[:-1]))[0]
    starts = set()
    for k in idx:
        s = k
        while s > 0 and pf[s - 1] == pf[k]:
            s -= 1
        starts.add(s)
    for s in starts:
        e = s
        while e + 1 < len(pf) and pf[e + 1] == pf[s]:
            e += 1
        group = list(range(s, e + 1))
        for x, y in itertools.combinations(group, 2):
            if po[x] != po[y] and full(ii[x], jj[x]) == full(ii[y], jj[y]):
                return False, len(pf)
    # pair versus single (weight 3); pair versus nothing is weight 2, excluded above
    sorder = np.argsort(fp)
    sf = fp[sorder]
    pos = np.searchsorted(sf, pf)
    hit = np.nonzero((pos < m) & (sf[np.minimum(pos, m - 1)] == pf))[0]
    for k in hit:
        p = pos[k]
        while p < m and sf[p] == pf[k]:
            single = sorder[p]
            if ob[single] != po[k] and items[single][0] == full(ii[k], jj[k]):
                return False, len(pf)
            p += 1
    return True, len(pf)


def search_weight(circ):
    err = circ.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=6,
        dont_explore_edges_with_degree_above=6,
        dont_explore_edges_increasing_symptom_degree=False,
        canonicalize_circuit_errors=True)
    return len(err)


def audit(d):
    rows = []
    for basis in ("Z", "X"):
        circ = build(d, basis)
        noiseless = circ.without_noise()
        s = noiseless.compile_detector_sampler().sample(64, append_observables=True)
        assert not s.any(), "noiseless circuit must give no detection events and fixed observables"
        mechs = mechanisms(circ)
        lower = 3 if no_undetected_upto2(mechs) else None
        found = search_weight(circ)
        row = dict(distance=d, basis=basis, detectors=circ.num_detectors, two_qubit_gates=sum(
            len(i.targets_copy()) // 2 for i in circ.flattened() if i.name == "CX"), mechanisms=len(mechs),
            weight_le2_excluded=lower is not None, undetected_weight_found=found)
        if d == 5:
            excluded, pairs = no_undetected_upto4(mechs, circ.num_detectors)
            row["weight_le4_excluded"] = excluded
            row["pairs_checked"] = pairs
        rows.append(row)
    return rows


if __name__ == "__main__":
    ds = [int(x) for x in sys.argv[1:]] or [3]
    for d in ds:
        for r in audit(d):
            print(r)

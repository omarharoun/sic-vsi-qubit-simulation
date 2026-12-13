"""Ready-link consumption within a fixed CX layer: exact statevector and Pauli-propagation checks.

Ideal circuits and toy exposures only. There are no hardware parameters.

Remote CNOT: The baseline code's physical gate from bell_buffer_storage.py.
- Bell pair: R a b; H a; CX a b.
- Gate: CX c a; M a -> m; CX b t; MX b -> n; X_t^m; Z_c^n.
- Measured qubits are returned to |0> after projection, so that branch states
  can be compared directly.

Checks:
A. Instrument equivalence. Two cell-disjoint remote CNOTs plus one local CX
   act on a Choi input (6 reference + 6 data qubits). Five schedules are run:
   barrier, gate 1 on herald, gate 2 on herald, local first, and both local
   CXs before either measurement. Every one of the 16 records, keyed by gate
   identity, has probability 1/16 and the same unnormalised state, equal to
   the ideal CX(c1,t1) CX(c2,t2) CX(l1,l2).
B. Fault map. For single X, Y or Z faults at each time location, identify the
   unique effective output Pauli on (c, t) from all four records, and compare
   it with the predicted table.
C. Pre-gate versus post-gate dephasing. Pure-Z channels are composed from the
   verified map for three schedules: barrier, ready-link, and the invalid
   shortcut that deletes buffer noise while keeping barrier placement. One
   schedule is confirmed end-to-end by an exact mixture over all fault
   combinations.
"""
import itertools, json
import numpy as np

I2 = np.eye(2, dtype=complex); X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1, -1]).astype(complex)
Y = 1j * X @ Z; H = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
PAULI = {"I": I2, "X": X, "Y": Y, "Z": Z}


def op1(psi, U, q):
    return np.moveaxis(np.tensordot(U, psi, axes=([1], [q])), 0, q)


def cx(psi, c, t):
    psi = psi.copy(); idx = [slice(None)] * psi.ndim; idx[c] = 1
    psi[tuple(idx)] = np.flip(psi[tuple(idx)], axis=t if t < c else t - 1)
    return psi


def project(psi, q, m, basis):
    if basis == "X":
        psi = op1(psi, H, q)
    out = np.zeros_like(psi); src = [slice(None)] * psi.ndim; dst = list(src)
    src[q] = m; dst[q] = 0
    out[tuple(dst)] = psi[tuple(src)]           # measured qubit returned to |0>
    return out


def run(psi, steps, faults=()):
    """steps: tuples ('H',q) ('CX',c,t) ('P',label,q) ('M',q,key,'Z'|'X') ('FX',q,key) ('FZ',q,key) ('LOC',name).
    faults: (location_name, pauli_label, qubit), inserted at the matching ('LOC', name) step."""
    branches = {(): psi}
    for st in steps:
        new = {}
        for rec, s in branches.items():
            if st[0] == "H":
                new[rec] = op1(s, H, st[1])
            elif st[0] == "CX":
                new[rec] = cx(s, st[1], st[2])
            elif st[0] == "LOC":
                for loc, lab, q in faults:
                    if loc == st[1]:
                        s = op1(s, PAULI[lab], q)
                new[rec] = s
            elif st[0] == "M":
                for v in (0, 1):
                    new[rec + ((st[2], v),)] = project(s, st[1], v, st[3])
            elif st[0] in ("FX", "FZ"):
                v = dict(rec)[st[2]]
                new[rec] = op1(s, X if st[0] == "FX" else Z, st[1]) if v else s
        branches = new
    return {tuple(sorted(r)): s for r, s in branches.items()}


def choi(n_pairs, n_extra):
    n = 2 * n_pairs + n_extra
    psi = np.zeros((2,) * n, complex); psi[(0,) * n] = 1
    for i in range(n_pairs):
        psi = cx(op1(psi, H, i), i, n_pairs + i)
    return psi


def bell(a, b):
    return [("H", a), ("CX", a, b)]


def gate(k, c, t, a, b, deferred=False):
    if deferred:
        return [("CX", c, a), ("CX", b, t), ("M", a, f"m{k}", "Z"), ("M", b, f"n{k}", "X"), ("FX", t, f"m{k}"), ("FZ", c, f"n{k}")]
    return [("CX", c, a), ("M", a, f"m{k}", "Z"), ("CX", b, t), ("M", b, f"n{k}", "X"), ("FX", t, f"m{k}"), ("FZ", c, f"n{k}")]


report = {}
# ---------------- A. instrument equivalence (16 qubits) ----------------
c1, t1, c2, t2, l1, l2, a1, b1, a2, b2 = 6, 7, 8, 9, 10, 11, 12, 13, 14, 15
psi0 = choi(6, 4)
loc = [("CX", l1, l2)]
g1, g2 = gate(1, c1, t1, a1, b1), gate(2, c2, t2, a2, b2)
orders = {
    "barrier: both links, then gates": bell(a1, b1) + bell(a2, b2) + g1 + g2 + loc,
    "gate1 on herald, then link2": bell(a1, b1) + g1 + loc + bell(a2, b2) + g2,
    "gate2 on herald, then link1": bell(a2, b2) + g2 + bell(a1, b1) + loc + g1,
    "local first": loc + bell(a1, b1) + g1 + bell(a2, b2) + g2,
    "both local CX before measurements": bell(a1, b1) + bell(a2, b2) + gate(1, c1, t1, a1, b1, True) + gate(2, c2, t2, a2, b2, True) + loc,
}
ideal = cx(cx(cx(psi0, c1, t1), c2, t2), l1, l2) / 4
res = {name: run(psi0, steps) for name, steps in orders.items()}
ref = res["barrier: both links, then gates"]
dev_orders = max(float(np.max(np.abs(res[n][r] - ref[r]))) for n in res for r in ref)
def up_to_phase(s, target):
    k = np.vdot(target.ravel(), s.ravel()) / np.vdot(target.ravel(), target.ravel())
    return float(max(abs(abs(k) - 1), np.max(np.abs(s - k * target))))   # one global phase per record


dev_ideal = max(up_to_phase(ref[r], ideal) for r in ref)
probs = sorted({round(float(np.sum(np.abs(s) ** 2)), 12) for r in res for s in res[r].values()})
report["A_records_per_schedule"] = len(ref)
report["A_max_state_difference_between_schedules"] = dev_orders
report["A_max_difference_from_ideal_CX_x3"] = dev_ideal
report["A_record_probabilities"] = probs
assert len(ref) == 16 and dev_orders < 1e-12 and dev_ideal < 1e-12 and probs == [0.0625]

# ---------------- B. fault map for one remote CNOT (6 qubits) ----------------
rc, rt, c, t, a, b = 0, 1, 2, 3, 4, 5
psi1 = choi(2, 2)                    # references 0,1 entangled with c=2, t=3; a=4, b=5 in |0>
steps = ([("LOC", "pre")] + bell(a, b) + [("LOC", "buffer"), ("CX", c, a), ("LOC", "after CX(c,a)"),
         ("M", a, "m", "Z"), ("LOC", "after M a, before CX(b,t)"), ("CX", b, t),
         ("LOC", "after CX(b,t), before MX b"), ("M", b, "n", "X"), ("FX", t, "m"), ("FZ", c, "n"), ("LOC", "post")])
ideal1 = run(psi1, steps)
where = {"pre": {"c": c, "t": t}, "buffer": {"a": a, "b": b}, "after CX(c,a)": {"a": a, "c": c},
         "after M a, before CX(b,t)": {"b": b, "t": t}, "after CX(b,t), before MX b": {"b": b, "t": t},
         "post": {"c": c, "t": t}}
predicted = {  # effective (c, t) Pauli for X and Z faults; Y is the product
    ("pre", "c"): {"X": "XX", "Z": "ZI"}, ("pre", "t"): {"X": "IX", "Z": "ZZ"},
    ("buffer", "a"): {"X": "IX", "Z": "ZI"}, ("buffer", "b"): {"X": "IX", "Z": "ZI"},
    ("after CX(c,a)", "a"): {"X": "IX", "Z": "II"}, ("after CX(c,a)", "c"): {"X": "XI", "Z": "ZI"},
    ("after M a, before CX(b,t)", "b"): {"X": "IX", "Z": "ZI"}, ("after M a, before CX(b,t)", "t"): {"X": "IX", "Z": "ZZ"},
    ("after CX(b,t), before MX b", "b"): {"X": "II", "Z": "ZI"}, ("after CX(b,t), before MX b", "t"): {"X": "IX", "Z": "IZ"},
    ("post", "c"): {"X": "XI", "Z": "ZI"}, ("post", "t"): {"X": "IX", "Z": "IZ"}}
mult = {("I", p): p for p in "IXYZ"} | {(p, "I"): p for p in "IXYZ"} | {("X", "Z"): "Y", ("Z", "X"): "Y", ("X", "X"): "I", ("Z", "Z"): "I"}


def identify(noisy):
    found = set()
    for rec, s in noisy.items():
        ideal_s = ideal1[rec]
        for lab in ("".join(p) for p in itertools.product("IXYZ", repeat=2)):
            cand = op1(op1(ideal_s, PAULI[lab[0]], c), PAULI[lab[1]], t)
            if abs(abs(np.vdot(cand.ravel(), s.ravel())) - 0.25) < 1e-10:
                found.add(lab); break
        else:
            found.add("?")
    return found


fault_table, mismatches = {}, 0
for (lname, qname), pred in predicted.items():
    q = where[lname][qname]
    for lab in "XYZ":
        exp = pred[lab] if lab in pred else "".join(mult[(x, z)] for x, z in zip(pred["X"], pred["Z"]))
        got = identify(run(psi1, steps, faults=((lname, lab, q),)))
        fault_table[f"{qname} {lname} {lab}"] = sorted(got)
        mismatches += (got != {exp})
report["B_fault_map"] = fault_table
report["B_mismatches_vs_prediction"] = mismatches
assert mismatches == 0

# ---------------- B2. resolved basis: MX b = (X->Z rotation H) then Z readout ----------------
# Phase-sensitive b exposure ends at the rotation. Physical Z after it is harmless for ideal Z readout;
# X after it (a population / report flip) remains an error. Driven-gate and readout instruments must be
# calibrated; they are not idle T2.
i_mx = steps.index(("M", b, "n", "X"))
steps_res = steps[:i_mx] + [("H", b), ("LOC", "after X->Z rotation, before M b"), ("M", b, "n", "Z")] + steps[i_mx + 1:]
ideal_res = run(psi1, steps_res)
dev_res = max(float(np.max(np.abs(ideal_res[r] - ideal1[r]))) for r in ideal1)
res_pred = {"X": "ZI", "Y": "ZI", "Z": "II"}
res_got = {lab: sorted(identify(run(psi1, steps_res, faults=(("after X->Z rotation, before M b", lab, b),)))) for lab in "XYZ"}
report["B2_resolved_basis_ideal_max_dev"] = dev_res
report["B2_b_after_rotation_fault_map"] = res_got
assert dev_res < 1e-12 and all(res_got[k] == [v] for k, v in res_pred.items())

# ---------------- C. pre/post dephasing: barrier vs ready-link vs invalid shortcut ----------------
# Toy dimensionless exposures: last herald W = 1, this gate's herald h = 0.3,
# dispatch latency eps = 0.02, gate duration D = 0.1, wait before MX b delta = 0.01;
# data T2n = 5 and buffer T2e = 1 (in units of W). NOT hardware values.
W, h, eps, D, delta, T2n, T2e = 1.0, 0.3, 0.02, 0.1, 0.01, 5.0, 1.0
pz = lambda tau, T2: (1 - np.exp(-tau / T2)) / 2
Zmap = {("pre", "c"): "ZI", ("pre", "t"): "ZZ", ("buffer", "a"): "ZI", ("buffer", "b"): "ZI",
        ("after CX(b,t), before MX b", "b"): "ZI", ("post", "c"): "ZI", ("post", "t"): "IZ"}
schedules = {
    "barrier (all gates after last herald)": {("pre", "c"): pz(W + eps, T2n), ("pre", "t"): pz(W + eps, T2n),
        ("buffer", "a"): pz(W + eps - h, T2e), ("buffer", "b"): pz(W + eps - h, T2e),
        ("after CX(b,t), before MX b", "b"): pz(delta, T2e), ("post", "c"): pz(D, T2n), ("post", "t"): pz(D, T2n)},
    "ready-link (consume on herald; same next-layer barrier)": {("pre", "c"): pz(h + eps, T2n), ("pre", "t"): pz(h + eps, T2n),
        ("buffer", "a"): pz(eps, T2e), ("buffer", "b"): pz(eps, T2e),
        ("after CX(b,t), before MX b", "b"): pz(delta, T2e), ("post", "c"): pz(W - h + D, T2n), ("post", "t"): pz(W - h + D, T2n)},
    "INVALID shortcut (delete buffer, keep barrier data placement)": {("pre", "c"): pz(W + eps, T2n), ("pre", "t"): pz(W + eps, T2n),
        ("buffer", "a"): 0.0, ("buffer", "b"): 0.0,
        ("after CX(b,t), before MX b", "b"): pz(delta, T2e), ("post", "c"): pz(D, T2n), ("post", "t"): pz(D, T2n)},
}


def compose(pmap):
    dist = {k: 0.0 for k in ("II", "ZI", "IZ", "ZZ")}
    keys = list(pmap)
    for bits in itertools.product((0, 1), repeat=len(keys)):
        w, fc, ft = 1.0, 0, 0
        for bit, k in zip(bits, keys):
            w *= pmap[k] if bit else 1 - pmap[k]
            if bit:
                e = Zmap[k]; fc ^= e[0] == "Z"; ft ^= e[1] == "Z"
        dist[("Z" if fc else "I") + ("Z" if ft else "I")] += w
    return dist


report["C_toy_exposures"] = dict(W=W, h=h, eps=eps, D=D, delta=delta, T2n=T2n, T2e=T2e, note="dimensionless toy values, not hardware")
report["C_output_Z_channel"] = {name: {k: round(v, 6) for k, v in compose(pm).items()} for name, pm in schedules.items()}

# end-to-end exact mixture for the ready-link schedule: every fault combination through the circuit
pm = schedules["ready-link (consume on herald; same next-layer barrier)"]
keys = list(pm); rho_w = {k: 0.0 for k in ("II", "ZI", "IZ", "ZZ")}
for bits in itertools.product((0, 1), repeat=len(keys)):
    w = np.prod([pm[k] if bit else 1 - pm[k] for bit, k in zip(bits, keys)])
    fl = tuple((k[0], "Z", where[k[0]][k[1]]) for bit, k in zip(bits, keys) if bit)
    out = run(psi1, steps, faults=fl)
    for lab in rho_w:
        ov = sum(abs(np.vdot(op1(op1(ideal1[r], PAULI[lab[0]], c), PAULI[lab[1]], t).ravel(), out[r].ravel())) ** 2 for r in out)
        rho_w[lab] += w * ov * 4          # four records, each with norm^2 = 1/4
dev_c = max(abs(rho_w[k] - compose(pm)[k]) for k in rho_w)
report["C_exact_mixture_vs_composed_max_dev"] = float(dev_c)
assert dev_c < 1e-12
d_ready = compose(schedules["ready-link (consume on herald; same next-layer barrier)"])
d_short = compose(schedules["INVALID shortcut (delete buffer, keep barrier data placement)"])
report["C_ready_vs_shortcut_total_variation"] = round(0.5 * sum(abs(d_ready[k] - d_short[k]) for k in d_ready), 6)
report["ALL_CHECKS_PASS"] = True
with open("outputs/ready_link_consumption_check.json", "w") as fh:
    json.dump(report, fh, indent=1)
print(json.dumps(report, indent=1))

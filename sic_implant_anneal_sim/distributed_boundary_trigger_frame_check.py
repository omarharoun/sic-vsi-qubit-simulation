"""Exact checks of the baseline code's distributed two-operation boundary record maps and of
the conditional-trigger / Pauli-frame / physical-correction-offset rules in
DISTRIBUTED_BOUNDARY_TRIGGER_FRAME_AUDIT.md.

Scope: The baseline code's four FIXED follow-up branch circuits (ideal Stim circuits), with
injected Pauli faults, measurement flips and known Pauli corrections. Nothing
here samples noise or stochastic branch selection, so no noisy, adaptive or
hardware validity is claimed. baseline code files are read as text only: no the baseline code
module is imported and nothing is written to the baseline code folder.
Needs numpy and stim. Run: python distributed_boundary_trigger_frame_check.py
"""
import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np
import stim

T_START = time.time()
HERE = Path(__file__).resolve().parent
BASELINE = Path("sic_takeover")
OUT = HERE / "outputs"
NQ = 52                                   # 18 data, 32 ancilla/flag, refs 50, 51
TRANSVERSAL = [q for i in range(9) for q in (i, 9 + i)]
ANNOT = {"DETECTOR", "TICK", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS"}
BRANCHES = {"f00": (0, 0), "f01": (0, 1), "f10": (1, 0), "f11": (1, 1)}
CHECKS = {}                               # name -> bool
RES = {}


def check(name, ok):
    CHECKS[name] = bool(ok)
    return bool(ok)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


INPUTS = ["outputs/transversal_distributed_extraction.stim",
          "outputs/transversal_conditional_followup_distributed_local_followup.stim",
          *[f"outputs/two_operation_distributed_{b}.stim" for b in BRANCHES],
          "outputs/distributed_boundary_records.json",
          "outputs/cross_operation_detectors.json",
          "outputs/residual_frame_transfer.json",
          *[f"outputs/two_operation_physical_{b}.stim" for b in BRANCHES]]
RES["inputs_sha256"] = {r: sha(BASELINE / r) for r in INPUTS}


def circuit(rel):
    return stim.Circuit((BASELINE / rel).read_text()).flattened()


# ---------------------------------------------------------------- Pauli algebra
def ps(items):
    p = stim.PauliString(NQ)
    for P, q in items:
        s = stim.PauliString(NQ)
        s[q] = P
        p = p * s
    return p


def items_of(p):
    return [("_XYZ"[p[q]], q) for q in range(len(p)) if p[q]]


def anti(a, b):
    return not a.commutes(b)


TAB_T = stim.Tableau.from_circuit(
    stim.Circuit("CX " + " ".join(map(str, TRANSVERSAL)) + f"\nI {NQ - 1}"))


def conj_t(p):                              # T p T for the transversal CNOT
    return TAB_T(p)


def vec(p):
    xs, zs = p.to_numpy()
    return np.concatenate([xs[:18], zs[:18]]).astype(np.uint8)


def gf2_rank(m):
    m = m.copy() % 2
    r = 0
    for c in range(m.shape[1]):
        piv = next((i for i in range(r, m.shape[0]) if m[i, c]), None)
        if piv is None:
            continue
        m[[r, piv]] = m[[piv, r]]
        for i in range(m.shape[0]):
            if i != r and m[i, c]:
                m[i] ^= m[r]
        r += 1
        if r == m.shape[0]:
            break
    return r


def gf2_solve(m, v):
    """a with a @ m = v (mod 2); rows of m independent."""
    a_ = np.concatenate([m.T, v[:, None]], axis=1).astype(np.uint8)
    n, width = a_.shape
    k = width - 1
    r, piv = 0, []
    for c in range(k):
        p = next((i for i in range(r, n) if a_[i, c]), None)
        if p is None:
            continue
        a_[[r, p]] = a_[[p, r]]
        for i in range(n):
            if i != r and a_[i, c]:
                a_[i] ^= a_[r]
        piv.append(c)
        r += 1
    assert not a_[r:, k].any(), "vector not in the row span"
    sol = np.zeros(k, np.uint8)
    for i, c in enumerate(piv):
        sol[c] = a_[i, k]
    return sol


# ------------------------------------- 1. check operators by back-propagation
def checks_from(fc):
    """Heisenberg back-propagate every syndrome M / flag MX to its ancilla reset."""
    insts = list(fc)
    syn, flag_ok = {}, {}
    for i, inst in enumerate(insts):
        if inst.name not in ("M", "MX"):
            continue
        q = inst.targets_copy()[0].value
        a = q if inst.name == "M" else q - 1
        j = max(k for k in range(i) if insts[k].name == "R"
                and a in [t.value for t in insts[k].targets_copy()])
        sub = stim.Circuit()
        for k in range(j + 1, i):
            if insts[k].name in ("H", "CX"):
                sub.append(insts[k])
        sub.append("I", [NQ - 1])
        back = stim.Tableau.from_circuit(sub).inverse()(ps([("Z" if inst.name == "M" else "X", q)]))
        rest = [(x, back[x]) for x in range(18, NQ) if back[x]]
        data = stim.PauliString(NQ)
        for x in range(18):
            data[x] = back[x]
        c = (a - 18) // 2
        if inst.name == "M":
            assert rest == [(a, 3)], (c, rest)          # Z on the freshly reset ancilla
            syn.setdefault(c, set()).add(str(data))
        else:
            flag_ok[c] = flag_ok.get(c, True) and rest == [(q, 3)] and not any(back[x] for x in range(18))
    return syn, flag_ok


base_fc = circuit("outputs/transversal_distributed_extraction.stim")
follow_fc = circuit("outputs/transversal_conditional_followup_distributed_local_followup.stim")
syn_base, flags_base = checks_from(base_fc)
syn_follow, flags_follow = checks_from(follow_fc)
check("1a_16_checks_each_measured_identically_in_all_base_rounds",
      sorted(syn_base) == list(range(16)) and all(len(v) == 1 for v in syn_base.values()))
check("1b_followup_checks_equal_base_checks", syn_follow == syn_base)
check("1c_flags_deterministic_and_data_free_absent_faults",
      all(flags_base.values()) and all(flags_follow.values()) and len(flags_base) == 16 == len(flags_follow))
S = [stim.PauliString(next(iter(syn_base[c]))) for c in range(16)]
S = [ps(items_of(s)) for s in S]                         # widen to NQ qubits
types = ["X" if all(s[q] in (0, 1) for q in range(18)) and any(s[q] == 1 for q in range(18)) else
         ("Z" if all(s[q] in (0, 3) for q in range(18)) else "mixed") for s in S]
patch_local = all(all(q // 9 == c // 8 for q in range(18) if S[c][q]) for c in range(16))
smat = np.array([vec(s) for s in S])
check("1d_checks_commute_independent_patch_local_4X4Z_per_patch",
      all(S[i].commutes(S[j]) for i in range(16) for j in range(16)) and gf2_rank(smat) == 16
      and patch_local and all(types[8 * k:8 * k + 8].count("X") == 4 == types[8 * k:8 * k + 8].count("Z")
                              for k in (0, 1)))
RES["checks"] = [dict(check=c, type=types[c], support=[q for q in range(18) if S[c][q]]) for c in range(16)]

# --------------------------------------------------------------- 2. B from T S T
B = np.array([gf2_solve(smat, vec(conj_t(S[c]))) for c in range(16)], np.uint8)
cols = json.loads((BASELINE / "outputs/residual_frame_transfer.json").read_text())["transfer_columns"][1]
B_baseline = np.array([[(cols[c] >> r) & 1 for c in range(16)] for r in range(16)], np.uint8)
check("2a_B_independent_equals_baseline_transfer_columns", np.array_equal(B, B_baseline))
RES["B_rows"] = {c: [k for k in range(16) if B[c, k]] for c in range(16)}
serial = json.loads((BASELINE / "outputs/cross_operation_detectors.json").read_text())
serial_ok = len(serial["exact_report_fault_checks"]) == 32
for item in serial["exact_report_fault_checks"]:
    j, flag = item["check"], item["flag"]
    exp = [64 + 2 * j + int(flag)] + ([] if flag else [96 + 2 * k for k in range(16) if B[k, j]])
    serial_ok &= item["detector_support"] == sorted(exp)
check("2b_baseline_serial_16_syndrome_16_flag_supports_match_independent_B", serial_ok)


# ------------------------------------------------------ 3. branch record maps
def mpp_word(ts):
    p = stim.PauliString(NQ)
    for t in ts:
        if not t.is_combiner:
            p[t.value] = "X" if t.is_x_target else ("Y" if t.is_y_target else "Z")
    return p


class Branch:
    def __init__(self, name):
        self.name = name
        self.f1, self.f2 = BRANCHES[name]
        self.fc = circuit(f"outputs/two_operation_distributed_{name}.stim")
        plan = [("base1", 96)] + ([("follow1", 32)] if self.f1 else []) + [("base2", 96)] \
            + ([("follow2", 32)] if self.f2 else []) + [("end", 20)]
        self.bounds, s = {}, 0
        for seg, n in plan:
            self.bounds[seg] = (s, s + n)
            s += n
        self.n_records = s
        self.recs, self.dets, self.cx_pos, self.nrec_before = [], [], [], []
        for i, inst in enumerate(self.fc):
            self.nrec_before.append(len(self.recs))
            ts = inst.targets_copy()
            # Stim fuses the preparation's last CX with operation 1's transversal CX,
            # so operation 1 is matched as a target suffix; operation 2 is exact.
            if inst.name == "CX" and [t.value for t in ts][-18:] == TRANSVERSAL:
                self.cx_pos.append(i)
                self.cx_exact = getattr(self, "cx_exact", []) + [len(ts) == 18]
            if inst.name in ("M", "MX"):
                assert len(ts) == 1
                q = ts[0].value
                seg, off = self.seg_of(len(self.recs))
                role = "syn" if (inst.name == "M" and q % 2 == 0) else \
                    ("flag" if (inst.name == "MX" and q % 2 == 1) else "??")
                self.recs.append(dict(seg=seg, rnd=off // 32 + 1 if seg.startswith("base") else 0,
                                      check=(q - 18) // 2, role=role, pos=i))
            elif inst.name == "MPP":
                seg, off = self.seg_of(len(self.recs))
                self.recs.append(dict(seg=seg, rnd=0, check=off, role="end", pos=i, word=mpp_word(ts)))
            elif inst.name == "DETECTOR":
                self.dets.append(frozenset(len(self.recs) + t.value for t in ts))
        self.key = {}
        for r, rec in enumerate(self.recs):
            k = (rec["seg"], rec["rnd"], rec["check"], rec["role"])
            assert k not in self.key, k
            self.key[k] = r
        self.newest = {}
        for d, rs in enumerate(self.dets):
            assert max(rs) not in self.newest
            self.newest[max(rs)] = d
        self.le = ("follow1", 0) if self.f1 else ("base1", 3)
        self.W = [self.recs[self.key[("end", 0, e, "end")]]["word"] for e in range(20)]
        self.first_mpp = next(i for i, inst in enumerate(self.fc) if inst.name == "MPP")
        self.pos_mid = next(i for i, inst in enumerate(self.fc)
                            if inst.name == "R" and self.nrec_before[i] == 80)

    def seg_of(self, r):
        for seg, (a, b) in self.bounds.items():
            if a <= r < b:
                return seg, r - a
        raise AssertionError(r)

    def det(self, seg, rnd, c, role="syn"):
        return self.newest[self.key[(seg, rnd, c, role)]]

    def boundary_dets(self):
        return [self.det("base2", 1, c) for c in range(16)]

    def expected_set(self, r):
        rec = self.recs[r]
        seg, rnd, c, role = rec["seg"], rec["rnd"], rec["check"], rec["role"]
        if role in ("flag", "end") or seg.startswith("follow"):
            return {r}
        if rnd > 1:
            return {r, self.key[(seg, rnd - 1, c, "syn")]}
        if seg == "base1":
            return {r}
        return {r} | {self.key[(*self.le, k, "syn")] for k in range(16) if B[c, k]}

    def pos_round(self, seg, rnd):
        target = self.bounds[seg][0] + 32 * (rnd - 1)
        return next(i for i, inst in enumerate(self.fc)
                    if inst.name == "R" and self.nrec_before[i] == target)

    def seg_dets(self, seg):
        a, b = self.bounds[seg]
        return [d for d, rs in enumerate(self.dets) if a <= max(rs) < b]


BR = {name: Branch(name) for name in BRANCHES}
baseline_json = json.loads((BASELINE / "outputs/distributed_boundary_records.json").read_text())
layout = {}
for name, b in BR.items():
    ok = b.n_records == len(b.recs) == 212 + 32 * (b.f1 + b.f2)
    ok &= len(b.dets) == 212 + 32 * (b.f1 + b.f2) and len(b.newest) == len(b.dets)
    ok &= all(rec["role"] != "??" for rec in b.recs)
    ok &= len(b.cx_pos) == 2 and b.nrec_before[b.cx_pos[0]] == 0 \
        and b.nrec_before[b.cx_pos[1]] == 96 + 32 * b.f1 and b.cx_exact == [False, True]
    ok &= all(b.dets[d] == b.expected_set(max(b.dets[d])) for d in range(len(b.dets)))
    check(f"3a_{name}_every_detector_matches_independent_map", ok)
    # endpoint = code checks + L(0) Choi rows (two-CNOT reference), evaluator only
    choi = b.W[16:]
    l0 = all(b.W[c] == S[c] for c in range(16)) and [w[50] for w in choi] == [1, 3, 0, 0] \
        and [w[51] for w in choi] == [0, 0, 1, 3] \
        and all(all(q < 9 for q in range(18) if w[q]) for w in choi[:2]) \
        and all(all(q >= 9 for q in range(18) if w[q]) for w in choi[2:])
    check(f"3b_{name}_endpoint_is_checks_plus_patch_local_L0_rows", l0)
    entry = next(e for e in baseline_json["branches"]
                 if (e["followup1"], e["followup2"]) == (bool(b.f1), bool(b.f2)))
    jok = len(entry["first_second_operation_records"]) == 16
    for item in entry["first_second_operation_records"]:
        c = item["check"]
        jok &= item["new_record"] == b.key[("base2", 1, c, "syn")]
        jok &= sorted(item["previous_records"]) == sorted(b.key[(*b.le, k, "syn")] for k in range(16) if B[c, k])
    check(f"3c_{name}_baseline_json_boundary_records_match", jok)
    # adaptive-sampler slices (two_operation_adaptive_sampling.matches) = base segments
    base1, base2 = b.seg_dets("base1"), b.seg_dets("base2")
    check(f"3d_{name}_sampler_slices_equal_base_segments",
          base1 == list(range(96)) and base2 == list(range(96 + 32 * b.f1, 192 + 32 * b.f1)))
    layout[name] = dict(records=b.n_records, detectors=len(b.dets),
                        segments={s: list(v) for s, v in b.bounds.items()},
                        last_executed_extraction_op1=list(b.le),
                        boundary_detectors=b.boundary_dets(),
                        follow2_detectors_absolute=bool(b.f2))
RES["layout"] = layout


# ------------------------------------------- 4. determinism of all records
def determinism(fc):
    """Count records whose outcome is fixed in the noiseless circuit (peek first).
    Handles M, MX and single-product MPP, the only measurement types present."""
    nq = fc.num_qubits
    sim = stim.TableauSimulator()
    sim.set_num_qubits(nq)
    det = rnd = 0
    for inst in fc:
        if inst.name in ANNOT:
            continue
        ts = inst.targets_copy()
        if inst.name in ("M", "MX"):
            for t in ts:
                e = (sim.peek_z if inst.name == "M" else sim.peek_x)(t.value)
                det, rnd = det + (e != 0), rnd + (e == 0)
                sim.do(stim.CircuitInstruction(inst.name, [t]))
            continue
        if inst.name == "MPP":
            assert sum(not t.is_combiner for t in ts) == sum(t.is_combiner for t in ts) + 1
            word = stim.PauliString(nq)
            for t in ts:
                if not t.is_combiner:
                    word[t.value] = "X" if t.is_x_target else ("Y" if t.is_y_target else "Z")
            e = sim.peek_observable_expectation(word)
            det, rnd = det + (e != 0), rnd + (e == 0)
        assert inst.name not in ("MY", "MR", "MRX", "MRY", "MXX", "MYY", "MZZ"), inst.name
        sim.do(inst)
    return int(det), int(rnd)


RES["determinism_abstract"] = {n: determinism(b.fc) for n, b in BR.items()}
check("4a_all_records_deterministic_in_abstract_branches",
      all(r == 0 for _, r in RES["determinism_abstract"].values()))
phys = {}
for n in BRANCHES:
    fc = circuit(f"outputs/two_operation_physical_{n}.stim")
    ff = sum(1 for inst in fc if inst.name in ("CX", "CY", "CZ")
             and any(t.is_measurement_record_target for t in inst.targets_copy()))
    det, rnd = determinism(fc)
    phys[n] = dict(records=fc.num_measurements, detectors=fc.num_detectors, deterministic=det,
                   random=rnd, classically_controlled_ops=ff)
RES["physical_expansion_side_check"] = phys
check("4b_physical_counts_consistent", all(v["deterministic"] + v["random"] == v["records"]
                                           and v["detectors"] == 212 + 32 * (BRANCHES[n][0] + BRANCHES[n][1])
                                           for n, v in phys.items()))


# --------------------------------------------------- DEM and tableau helpers
def support(c):
    errs = [e for e in c.detector_error_model().flattened() if e.type == "error"]
    assert len(errs) <= 1, len(errs)
    return frozenset(t.val for t in errs[0].targets_copy() if t.is_relative_detector_id()) if errs else frozenset()


def sup_pauli(fc, pos, items, p=0.125):
    noise = stim.Circuit()
    noise.append("E", [{"X": stim.target_x, "Y": stim.target_y, "Z": stim.target_z}[P](q) for P, q in items], p)
    return support(fc[:pos] + noise + fc[pos:])


def sup_report(fc, pos, p=0.125):
    inst = fc[pos]
    mid = stim.Circuit()
    mid.append(inst.name, inst.targets_copy(), p)
    return support(fc[:pos] + mid + fc[pos + 1:])


def run(fc, inserts=None):
    sim = stim.TableauSimulator()
    sim.set_num_qubits(NQ)
    for i, inst in enumerate(fc):
        for P, q in (inserts or {}).get(i, []):
            sim.do(stim.CircuitInstruction(P, [q]))
        if inst.name not in ANNOT:
            sim.do(inst)
    return np.array(sim.current_measurement_record(), bool)


def det_vals(b, rec):
    return np.array([np.logical_xor.reduce(rec[sorted(d)]) for d in b.dets], bool)


REF = {n: det_vals(b, run(b.fc)) for n, b in BR.items()}


def events(b, inserts):
    return det_vals(b, run(b.fc, inserts)) ^ REF[b.name]


def as_vec(b, s):
    v = np.zeros(len(b.dets), bool)
    v[sorted(s)] = True
    return v


SINGLE = [(P, q) for q in range(18) for P in ("X", "Z")]


def exp_boundary_pauli(b, p):
    tp = conj_t(p)
    s = {b.det("base2", 1, c) for c in range(16) if anti(tp, S[c])}
    if b.f2:
        s |= {b.det("follow2", 0, c) for c in range(16) if anti(tp, S[c])}
    return s | {b.det("end", 0, e, "end") for e in range(20) if anti(tp, b.W[e])}


def exp_prefollow_pauli(b, p):
    tp = conj_t(p)
    s = {b.det("follow1", 0, c) for c in range(16) if anti(p, S[c])}
    if b.f2:
        s |= {b.det("follow2", 0, c) for c in range(16) if anti(tp, S[c])}
    return s | {b.det("end", 0, e, "end") for e in range(20) if anti(tp, b.W[e])}


def exp_post_cnot_pauli(b, p):              # inserted after op-2 CNOT, before round 1
    s = {b.det("base2", 1, c) for c in range(16) if anti(p, S[c])}
    if b.f2:
        s |= {b.det("follow2", 0, c) for c in range(16) if anti(p, S[c])}
    return s | {b.det("end", 0, e, "end") for e in range(20) if anti(p, b.W[e])}


def exp_before_end_pauli(b, p):             # after op 2's last executed extraction
    return {b.det("end", 0, e, "end") for e in range(20) if anti(p, b.W[e])}


def exp_mid_round3_pauli(b, p):             # op 1, round 3, after its first two groups
    pre = {c for c in range(16) if b.key[("base1", 3, c, "syn")] < 80}
    s = {b.det("base1", 3, c) for c in range(16) if c not in pre and anti(p, S[c])}
    if b.f1:
        s |= {b.det("follow1", 0, c) for c in range(16) if anti(p, S[c])}
    else:
        part = np.array([anti(p, S[k]) and k in pre for k in range(16)], np.uint8)
        s |= {b.det("base2", 1, c) for c in range(16) if (B[c] @ part) % 2}
    tp = conj_t(p)
    if b.f2:
        s |= {b.det("follow2", 0, c) for c in range(16) if anti(tp, S[c])}
    return s | {b.det("end", 0, e, "end") for e in range(20) if anti(tp, b.W[e])}


def fault_suite(b, fc):
    """(label, support in fc, expected support from the correct map)."""
    rows = []
    for c in range(16):
        for role in ("syn", "flag"):
            r = b.key[(*b.le, c, role)]
            exp = {b.newest[r]} | ({b.det("base2", 1, i) for i in range(16) if B[i, c]} if role == "syn" else set())
            rows.append((f"report_last_executed_{role}_{c}", sup_report(fc, b.recs[r]["pos"]), exp))
        if b.f1:
            r = b.key[("base1", 3, c, "syn")]
            rows.append((f"report_base1_round3_syn_{c}", sup_report(fc, b.recs[r]["pos"]), {b.newest[r]}))
    for P, q in SINGLE:
        rows.append((f"data_{P}{q}_at_boundary", sup_pauli(fc, b.cx_pos[1], [(P, q)]),
                     exp_boundary_pauli(b, ps([(P, q)]))))
        if b.f1:
            rows.append((f"data_{P}{q}_before_follow1", sup_pauli(fc, b.pos_round("follow1", 1), [(P, q)]),
                         exp_prefollow_pauli(b, ps([(P, q)]))))
        rows.append((f"data_{P}{q}_after_op2_cnot", sup_pauli(fc, b.pos_round("base2", 1), [(P, q)]),
                     exp_post_cnot_pauli(b, ps([(P, q)]))))
        rows.append((f"data_{P}{q}_before_endpoint", sup_pauli(fc, b.first_mpp, [(P, q)]),
                     exp_before_end_pauli(b, ps([(P, q)]))))
        rows.append((f"data_{P}{q}_mid_op1_round3", sup_pauli(fc, b.pos_mid, [(P, q)]),
                     exp_mid_round3_pauli(b, ps([(P, q)]))))
    return rows


# ------------------------------------------- 5. exact single-fault supports
fault_counts = {}
for n, b in BR.items():
    rows = fault_suite(b, b.fc)
    bad = [lab for lab, got, exp in rows if set(got) != set(exp)]
    fault_counts[n] = dict(faults=len(rows), mismatches=len(bad), first_mismatches=bad[:5])
    check(f"5a_{n}_exact_fault_supports", not bad)
    # flags never cross; syndrome report faults cross by column of B
    flag_local = all(len(got) == 1 for lab, got, _ in rows if "_flag_" in lab)
    check(f"5b_{n}_flag_report_faults_local", flag_local)
RES["fault_supports"] = fault_counts


# ------------------------------------------------ 6. negative-control maps
def rewire(b, new_sets):
    out = stim.Circuit()
    n = d = 0
    for inst in b.fc:
        if inst.name == "DETECTOR":
            if d in new_sets:
                out.append("DETECTOR", [stim.target_rec(r - n) for r in sorted(new_sets[d])])
            else:
                out.append(inst)
            d += 1
            continue
        out.append(inst)
        if inst.name in ("M", "MX", "MPP"):
            n += 1
    return out


negatives = {}
for n, b in BR.items():
    variants = {"no_previous_records": lambda c: set(),
                "identity_instead_of_B": lambda c: {b.key[(*b.le, c, "syn")]},
                "flag_records_instead_of_syndrome": lambda c: {b.key[(*b.le, k, "flag")] for k in range(16) if B[c, k]}}
    if b.f1:
        variants["stale_base1_round3_after_followup"] = \
            lambda c: {b.key[("base1", 3, k, "syn")] for k in range(16) if B[c, k]}
    for v, fn in variants.items():
        sets = {b.det("base2", 1, c): {b.key[("base2", 1, c, "syn")]} | fn(c) for c in range(16)}
        fc = rewire(b, sets)
        try:
            fc.detector_error_model()
            dem_ok = True
        except ValueError:
            dem_ok = False
        ideal_clean = dem_ok and not fc.compile_detector_sampler(seed=7100).sample(4096).any()
        rows = fault_suite(b, fc)
        bad = sum(set(got) != set(exp) for _, got, exp in rows)
        negatives[f"{n}:{v}"] = dict(dem_builds=dem_ok, ideal_4096_zero_events=bool(ideal_clean),
                                     fault_mismatches=int(bad), faults=len(rows))
RES["negative_controls"] = negatives
check("6a_every_wrong_map_passes_ideal_tests", all(v["dem_builds"] and v["ideal_4096_zero_events"]
                                                   for v in negatives.values()))
check("6b_every_wrong_map_fails_fault_supports", all(v["fault_mismatches"] > 0 for v in negatives.values()))

# ------------------------------- 7. physical correction offsets and triggers
t_rows = {}
for n in ("f10", "f11"):
    b = BR[n]
    pos_e, pos_b, pos_f = b.pos_round("base1", 2), b.cx_pos[1], b.pos_round("follow1", 1)
    base1, base2 = b.seg_dets("base1"), b.seg_dets("base2")
    operational = np.array([b.recs[max(d)]["seg"] != "end" for d in b.dets])
    end = ~operational
    stats = dict(cases=0, offset_rule_exact=0, t1_consistent=0, raw_t2_fires=0, runtime_t2_quiet=0,
                 physical_residual_cleared=0, frame_rule_residual_zero=0, double_count_residual_nonzero=0,
                 software_frame_residual_zero=0, prefollow_offset_rule_exact=0, prefollow_offset_hits_follow1_only=0)
    for P, q in SINGLE:
        e = ps([(P, q)])
        stats["cases"] += 1
        ev_e = events(b, {pos_e: [(P, q)]})
        ev_ec = events(b, {pos_e: [(P, q)], pos_b: [(P, q)]})          # C = E applied physically
        off = as_vec(b, sup_pauli(b.fc, pos_b, [(P, q)]))               # offset by the DEM method
        stats["offset_rule_exact"] += np.array_equal(ev_ec ^ ev_e, off)
        stats["t1_consistent"] += bool(ev_e[base1].any())
        stats["raw_t2_fires"] += bool(ev_ec[base2].any())
        runtime = ev_ec ^ (off & operational)
        stats["runtime_t2_quiet"] += not runtime[base2].any()
        stats["physical_residual_cleared"] += not ev_ec[end].any()
        sig_f = lambda f: np.array([anti(conj_t(f), w) for w in b.W])   # frame at boundary -> endpoint
        f_after = e * e                                                  # F <- F xor C with F = E, C = E
        stats["frame_rule_residual_zero"] += not (ev_ec[end] ^ sig_f(f_after)).any()
        stats["double_count_residual_nonzero"] += bool((ev_ec[end] ^ sig_f(e)).any())
        stats["software_frame_residual_zero"] += not (ev_e[end] ^ sig_f(e)).any()
        ev_ec2 = events(b, {pos_e: [(P, q)], pos_f: [(P, q)]})         # C applied before the follow-up
        off2 = as_vec(b, sup_pauli(b.fc, pos_f, [(P, q)]))
        stats["prefollow_offset_rule_exact"] += np.array_equal(ev_ec2 ^ ev_e, off2)
        hit_follow1 = off2[b.seg_dets("follow1")].any()
        stats["prefollow_offset_hits_follow1_only"] += bool(hit_follow1 and not off2[b.boundary_dets()].any())
    mid_exact = sum(np.array_equal(events(b, {b.pos_mid: [(P, q)]}), as_vec(b, sup_pauli(b.fc, b.pos_mid, [(P, q)])))
                    for P, q in SINGLE)
    stats["mid_round_tableau_equals_dem"] = int(mid_exact)
    t_rows[n] = stats
    check(f"7a_{n}_offset_rule_and_triggers",
          all(v == stats["cases"] for k, v in stats.items() if k != "cases"))
RES["physical_correction_offsets"] = t_rows

# stabilizer and logical corrections at the boundary (all branches)
sl_ok = True
sl_rows = {}
for n, b in BR.items():
    operational = np.array([b.recs[max(d)]["seg"] != "end" for d in b.dets])
    stab_empty = all(not sup_pauli(b.fc, b.cx_pos[1], items_of(S[c])) for c in range(16))
    logical = []
    for e_ in range(16, 20):
        lg = ps([(P, q) for P, q in items_of(b.W[e_]) if q < 18])
        s = as_vec(b, sup_pauli(b.fc, b.cx_pos[1], items_of(lg)))
        exp = as_vec(b, {b.det("end", 0, k, "end") for k in range(20) if anti(conj_t(lg), b.W[k])})
        logical.append(bool(not s[operational].any() and s[~operational].any() and np.array_equal(s, exp)))
    sl_rows[n] = dict(stabilizer_corrections_zero_offset=stab_empty, logical_corrections_evaluation_only=logical)
    sl_ok &= stab_empty and all(logical)
check("7b_stabilizer_zero_offset_logical_offset_evaluation_only", sl_ok)
RES["stabilizer_logical_corrections"] = sl_rows

# absolute follow-up detectors in operation 2 see the carried residual (f11)
b = BR["f11"]
pos_e, pos_n = b.pos_round("base1", 2), b.pos_round("base2", 2)
f2d, bd = b.seg_dets("follow2"), b.boundary_dets()
r2 = [b.det("base2", 2, c) for c in range(16)]
n_pauli = ps([("X", 12)])
abs_ok = 0
for P, q in SINGLE:
    e = ps([(P, q)])
    ev = events(b, {pos_e: [(P, q)], pos_n: [("X", 12)]})
    te = conj_t(e)
    good = not ev[bd].any() and np.array_equal(ev[r2], [anti(n_pauli, S[c]) for c in range(16)])
    follow_abs = ev[[b.det("follow2", 0, c) for c in range(16)]]
    good &= np.array_equal(follow_abs, [anti(te, S[c]) ^ anti(n_pauli, S[c]) for c in range(16)])
    frame_sub = follow_abs ^ np.array([anti(conj_t(e), S[c]) for c in range(16)])  # F = E
    good &= np.array_equal(frame_sub, [anti(n_pauli, S[c]) for c in range(16)])
    abs_ok += bool(good)
check("7c_f11_absolute_follow2_needs_frame_subtraction_for_local_use", abs_ok == len(SINGLE))
RES["absolute_follow2"] = dict(cases=len(SINGLE), exact=abs_ok, new_op2_fault="X12 at base2 round 2")

# --------------------------------------- 8. recurrence is not identification
b = BR["f00"]
j = 1
cand = [ps([("X", q) for q in sup]) for w in (1, 2)
        for sup in itertools.combinations(range(9), w)]
e1 = next(p for p in cand if [anti(p, S[c]) for c in range(16)] == [c == j for c in range(16)])
z0 = ps([(P, q) for P, q in items_of(b.W[17]) if q < 18])
lbar = next(ps([("X", q) for q in sup]) for sup in itertools.combinations(range(9), 3)
            if all(ps([("X", q) for q in sup]).commutes(S[c]) for c in range(16))
            and anti(ps([("X", q) for q in sup]), z0))
r_j = b.key[("base1", 3, j, "syn")]
a_j = 18 + 2 * j
p3, pb = b.pos_round("base1", 3), b.cx_pos[1]
h1 = events(b, {b.recs[r_j]["pos"]: [("X", a_j)]})                       # report flip
h2 = events(b, {p3: items_of(e1), pb: items_of(e1)})                      # two data errors
h3 = events(b, {p3: items_of(e1), pb: items_of(e1 * lbar)})               # same, times a logical
operational = np.array([b.recs[max(d)]["seg"] != "end" for d in b.dets])
pattern = sorted(int(x) for x in np.flatnonzero(h1))
exp_pattern = sorted([b.det("base1", 3, j)] + [b.det("base2", 1, i) for i in range(16) if B[i, j]])
check("8a_recurring_pattern_three_hypotheses_runtime_identical",
      pattern == exp_pattern and np.array_equal(h1[operational], h2[operational])
      and np.array_equal(h1[operational], h3[operational]))
check("8b_hypotheses_differ_only_in_evaluation",
      not h1[~operational].any() and not h2[~operational].any() and h3[~operational].any())
RES["recurrence_ambiguity"] = dict(check=j, e1=[f"{P}{q}" for P, q in items_of(e1)],
                                   logical=[f"{P}{q}" for P, q in items_of(lbar)],
                                   runtime_pattern_detectors=pattern,
                                   evaluation_rows_flipped_by_h3=[int(x) - (len(b.dets) - 20)
                                                                  for x in np.flatnonzero(h3 & ~operational)])

# ---------------------------------------------- 9. frame propagation (SF)
b = BR["f00"]
unprop = 0
for P, q in SINGLE:
    p = ps([(P, q)])
    end_ev = np.array([anti(conj_t(p), w) for w in b.W])
    unprop += bool((end_ev ^ np.array([anti(p, w) for w in b.W])).any())
check("9a_unpropagated_frame_wrong_for_18_spreading_paulis", unprop == 18)
RES["unpropagated_frame_wrong_cases"] = unprop

RES["CHECKS"] = CHECKS
RES["ALL_CHECKS_PASS"] = all(CHECKS.values())
RES["runtime_s"] = round(time.time() - T_START, 1)
RES["scope"] = __doc__
OUT.mkdir(exist_ok=True)
(OUT / "distributed_boundary_trigger_frame_check.json").write_text(json.dumps(RES, indent=1, default=str) + "\n")
for k, v in CHECKS.items():
    print(("PASS " if v else "FAIL ") + k)
print("ALL_CHECKS_PASS", RES["ALL_CHECKS_PASS"], RES["runtime_s"], "s")

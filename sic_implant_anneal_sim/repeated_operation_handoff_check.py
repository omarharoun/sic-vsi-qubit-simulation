"""Residual-state handoff across two transversal logical CNOTs: exact GF(2) / stim-tableau checks.

The code conventions are re-implemented from the baseline code's missing_checks.layout and
transversal_repeated_ec.py. baseline module are NOT imported, so the baseline code folder
stays read-only:
- two rotated d=3 surface-code patches, data qubits 0-8 and 9-17;
- references 20 and 21 (simulation-only Choi partners);
- transversal logical CNOT = CX q -> 9+q;
- endpoint bits 0-15 are the code checks (patch 0, then patch 1); bits 16-19
  are the Choi observables.

Checks:
1. The 20-bit endpoint signature has rank 20 on the 18 data qubits, and its
   kernel is exactly the code stabilizer space. The coset therefore
   determines the Pauli modulo stabilizers.
2. A minimal GF(2) map R (36 x 20): minimum-weight unit-signature
   representatives found by exhaustive search. sig(R v) = v, and
   E + R sig(E) lies in the stabilizer space.
3. Reference propagation. L(k) = T^k L(0):
   - L(1) equals the baseline code's endpoint Choi rows;
   - L(2) = L(0);
   - the one-CNOT endpoint is NOT deterministic after two CNOTs;
   - with the correct reference, sig_{k+1}(T E) = diag(B, I4) sig_k(E).
4. Two-operation injected-Pauli validation with a toy runtime decoder that
   sees only measured syndromes:
   - S1: a late residual combines with a new error, so carried and fresh-state
     sampling differ;
   - S2: a measurement flip in the last round needs carried pending events
     and s_last;
   - S3: the software frame must propagate through T.

   Evaluation (endpoint signature, ideal final correction) is evaluator-only.
"""
import itertools, json
import numpy as np
import stim


def layout(basis, d):  # same logic as the baseline code missing_checks.layout (re-implemented, not imported)
    base = stim.Circuit.generated(f'surface_code:rotated_memory_{basis}', distance=d, rounds=1)
    insts = list(base.flattened())
    data = next([t.value for t in i.targets_copy()] for i in insts if i.name in ('M', 'MX'))
    anc = next([t.value for t in i.targets_copy()] for i in insts if i.name == 'MR')
    xs = {t.value for i in insts if i.name == 'H' for t in i.targets_copy()}
    supports = {a: [] for a in anc}
    for i in insts:
        if i.name == 'CX':
            ts = [t.value for t in i.targets_copy()]
            for c, t in zip(ts[::2], ts[1::2]):
                a, q = (c, t) if c in supports else (t, c)
                supports[a].append(q)
    checks = [('X' if a in xs else 'Z', supports[a]) for a in anc]
    obs = next(i for i in insts if i.name == 'OBSERVABLE_INCLUDE')
    logical = [data[len(data) + t.value] for t in obs.targets_copy()]
    return data, checks, logical


data, checks, lz = layout('z', 3); _, _, lx = layout('x', 3)
idx = {q: i for i, q in enumerate(data)}
xl = [idx[q] for q in lx]; zl = [idx[q] for q in lz]
NQ = 22


def p(axis, support):
    w = stim.PauliString(NQ)
    for q in support:
        w[q] = axis
    return w


code = [p(a, [9 * k + idx[q] for q in s]) for k in (0, 1) for a, s in checks]
L0 = [p('X', xl + [20]), p('Z', zl + [20]), p('X', [9 + q for q in xl] + [21]), p('Z', [9 + q for q in zl] + [21])]
end_baseline = code + [p('X', xl + [9 + q for q in xl] + [20]), p('Z', zl + [20]),
                    p('X', [9 + q for q in xl] + [21]), p('Z', zl + [9 + q for q in zl] + [21])]
cnot = stim.Circuit(); [cnot.append('CX', [q, 9 + q]) for q in range(9)]; cnot.append('I', [NQ - 1])   # 22-qubit tableau
Ttab = stim.Tableau.from_circuit(cnot)
DATA = list(range(18))


def vec(ps, qubits=DATA):
    x, z = ps.to_numpy()
    return np.concatenate([x[qubits], z[qubits]]).astype(np.uint8)


def sigmat(rows, qubits=DATA):
    """Row j gives the signature bit j of a data Pauli E = [x|z]: <row, E> = row_x.E_z + row_z.E_x."""
    n = len(qubits)
    out = []
    for r in rows:
        v = vec(r, qubits); out.append(np.concatenate([v[n:], v[:n]]))
    return np.array(out, dtype=np.uint8)


def rref(M):
    M = M.copy() % 2; r = 0; piv = []
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if not len(nz):
            continue
        k = r + nz[0]; M[[r, k]] = M[[k, r]]
        for i in range(M.shape[0]):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        piv.append(c); r += 1
        if r == M.shape[0]:
            break
    return M[:r], piv


rank = lambda M: len(rref(M)[1])
in_span = lambda v, M: rank(np.vstack([M, v])) == rank(M)


def nullspace(A):
    R, piv = rref(A); n = A.shape[1]; free = [c for c in range(n) if c not in piv]; basis = []
    for f in free:
        v = np.zeros(n, np.uint8); v[f] = 1
        for i, c in enumerate(piv):
            v[c] = R[i, f]
        basis.append(v)
    return np.array(basis, np.uint8)


report = {}
S = np.array([vec(s) for s in code])                     # stabilizers as data Paulis (16 x 36)
SIG1 = sigmat(end_baseline)                                 # the baseline code endpoint (after one CNOT)
sig = lambda M, E: (M @ E) % 2

# ---- 1. rank and kernel ----
comm = (sigmat(code) @ S.T) % 2
ker = nullspace(SIG1)
report["1_stabilizers_commute"] = bool(not comm.any())
report["1_rank_stabilizers"] = rank(S)
report["1_rank_endpoint_signature"] = rank(SIG1)
report["1_kernel_dim"] = int(len(ker))
report["1_kernel_equals_stabilizer_space"] = bool(len(ker) == 16 and all(in_span(v, S) for v in ker) and rank(np.vstack([S, ker])) == 16)
assert report["1_stabilizers_commute"] and report["1_rank_stabilizers"] == 16 and report["1_rank_endpoint_signature"] == 20
assert report["1_kernel_equals_stabilizer_space"]

# ---- 2. minimal GF(2) map: exhaustive min-weight unit-signature representatives ----
pats = ((np.arange(2 ** 18)[:, None] >> np.arange(18)) & 1).astype(np.uint8)   # all 18-bit supports
wts = pats.sum(1)
R = np.zeros((36, 20), np.uint8); col_info = []
for j in range(20):
    best = None
    for part in ('X', 'Z'):
        E = np.zeros((len(pats), 36), np.uint8)
        E[:, :18] = pats if part == 'X' else 0; E[:, 18:] = pats if part == 'Z' else 0
        s = (E @ SIG1.T) % 2
        target = np.zeros(20, np.uint8); target[j] = 1
        hit = np.nonzero((s == target).all(1))[0]
        if len(hit):
            k = hit[np.argmin(wts[hit])]
            if best is None or wts[k] < best[0]:
                best = (int(wts[k]), part, E[k])
    R[:, j] = best[2]
    col_info.append(dict(bit=j, weight=best[0], type=best[1], support=[int(q) for q in np.nonzero(best[2][:18] | best[2][18:])[0]]))
rng = np.random.default_rng(90210)
ok_right_inverse = all((sig(SIG1, R @ v % 2) == v).all() for v in rng.integers(0, 2, (2000, 20), dtype=np.uint8))
ok_rep = all(in_span((E + R @ sig(SIG1, E)) % 2, S) for E in rng.integers(0, 2, (300, 36), dtype=np.uint8))
report["2_min_weight_columns"] = col_info
report["2_right_inverse_ok"] = bool(ok_right_inverse); report["2_representative_mod_S_ok"] = bool(ok_rep)
assert ok_right_inverse and ok_rep

# ---- 3. reference propagation through two transversal CNOTs ----
L1 = [Ttab(l) for l in L0]; L2 = [Ttab(l) for l in L1]
same = lambda a, b: vec(a, list(range(NQ))).tolist() == vec(b, list(range(NQ))).tolist()
report["3_L1_equals_baseline_endpoint_choi_rows"] = all(same(a, b) for a, b in zip(L1, end_baseline[16:]))
report["3_L2_equals_L0"] = all(same(a, b) for a, b in zip(L2, L0))
# determinism: which endpoint rows lie in the Choi stabilizer group after k CNOTs (data + refs; ancillas idle)
Q20 = list(range(18)) + [20, 21]
G = [np.array([vec(g, Q20) for g in code + L]) for L in (L0, L1, L2)]
det = {f"after_{k}_CNOT": {"baseline_one_CNOT_endpoint_rows_deterministic": int(sum(in_span(vec(r, Q20), G[k]) for r in end_baseline)),
                           "correct_reference_rows_deterministic": int(sum(in_span(vec(r, Q20), G[k]) for r in code + [L0, L1, L2][k]))}
       for k in (0, 1, 2)}
report["3_determinism_out_of_20"] = det
assert report["3_L1_equals_baseline_endpoint_choi_rows"] and report["3_L2_equals_L0"]
assert det["after_1_CNOT"]["baseline_one_CNOT_endpoint_rows_deterministic"] == 20 and det["after_2_CNOT"]["baseline_one_CNOT_endpoint_rows_deterministic"] < 20
assert all(det[k]["correct_reference_rows_deterministic"] == 20 for k in det)
# symplectic T on data, cross-checked with the stim tableau
T = np.eye(36, dtype=np.uint8); T[9:18, 0:9] = np.eye(9, dtype=np.uint8); T[18:27, 27:36] = np.eye(9, dtype=np.uint8)


def ps_from(E):
    w = stim.PauliString(NQ)
    for q in range(18):
        w[q] = {(0, 0): 'I', (1, 0): 'X', (0, 1): 'Z', (1, 1): 'Y'}[(int(E[q]), int(E[18 + q]))]
    return w


assert all((vec(Ttab(ps_from(E))) == (T @ E) % 2).all() for E in rng.integers(0, 2, (200, 36), dtype=np.uint8))
SIG = {k: sigmat(code + L) for k, L in enumerate((L0, L1, L2))}
TinvS = (np.linalg.matrix_power(T.astype(int), 1) @ S.T % 2).T.astype(np.uint8)   # T = T^-1 for CNOT
B = np.array([[0] * 16] * 16, np.uint8)
for i in range(16):   # express T^-1 S_i in the stabilizer rows: solve coeffs c with c @ S = TinvS[i]
    aug = np.vstack([S, TinvS[i]]).T; Rr, piv = rref(np.hstack([S.T, TinvS[i][:, None]]))
    coeffs = np.zeros(16, np.uint8)
    for r_, c_ in enumerate(piv):
        if c_ < 16:
            coeffs[c_] = Rr[r_, 16]
    assert ((coeffs @ S) % 2 == TinvS[i]).all()
    B[i] = coeffs
M_ind = np.zeros((20, 20), np.uint8); M_ind[:16, :16] = B; M_ind[16:, 16:] = np.eye(4, dtype=np.uint8)
errs = [e for e in np.eye(36, dtype=np.uint8)] + list(rng.integers(0, 2, (500, 36), dtype=np.uint8))
ok_prop = all(((M_ind @ sig(SIG[k], E)) % 2 == sig(SIG[k + 1], (T @ E) % 2)).all() for k in (0, 1) for E in errs)
stale = sum(int((sig(SIG[1], (T @ E) % 2)[16:] != sig(SIG[1], E)[16:]).any()) for E in errs)
report["3_induced_20bit_map_block_diag_B_I4_ok"] = bool(ok_prop)
report["3_B_is_permutation_like_rows"] = [int(r.sum()) for r in B]
report["3_stale_reference_mislabels_of_536_errors"] = int(stale)
assert ok_prop and stale > 0

# ---- 4. two-operation injected-Pauli validation with a toy runtime decoder ----
Hs = sigmat(code)   # 16 x 36 syndrome map


def lookup_tables(SIGref):
    """baseline-style per-patch minimum-weight lookup: 8-bit patch syndrome -> (signature, Pauli)."""
    tables = []
    for patch in (0, 1):
        table = {0: (np.zeros(20, np.uint8), np.zeros(36, np.uint8))}
        for w in range(1, 10):
            for sup in itertools.combinations(range(9 * patch, 9 * patch + 9), w):
                for axes in itertools.product('XYZ', repeat=w):
                    E = np.zeros(36, np.uint8)
                    for q, a in zip(sup, axes):
                        E[q] ^= a in 'XY'; E[18 + q] ^= a in 'ZY'
                    s = sig(SIGref, E); key = int(sum(int(b) << i for i, b in enumerate(s[8 * patch:8 * patch + 8])))
                    table.setdefault(key, (s, E))
            if len(table) == 256:
                break
        tables.append(table)
    return tables


TAB = {k: lookup_tables(SIG[k]) for k in (1, 2)}
patch_key = lambda s16, pch: int(sum(int(b) << i for i, b in enumerate(s16[8 * pch:8 * pch + 8])))


def correction(s16, k=2):
    return (TAB[k][0][patch_key(s16, 0)][1] + TAB[k][1][patch_key(s16, 1)][1]) % 2


def evaluate(residual, k):
    """Evaluator only: endpoint signature w.r.t. the reference after k CNOTs, then baseline-style ideal correction."""
    s = sig(SIG[k], residual)
    corrected = (s + TAB[k][0][patch_key(s, 0)][0] + TAB[k][1][patch_key(s, 1)][0]) % 2
    assert not corrected[:16].any()
    return dict(nonzero_code_syndrome=bool(s[:16].any()), logical_failure_after_ideal_correction=bool(corrected[16:].any()))


A_S = B.T.copy()   # syndrome transform for syndromes of T E: s' = B s  (see check 3)


def run_two_ops(inject, flips, variant="correct", ops=2, rounds=2):
    """inject[(op, slot)] -> list of 36-bit Paulis; slot 'pre' before CNOT, r (1..rounds) before round r, 'late' after last round.
    flips[(op, r)] -> 16-bit measurement flip vector. The runtime sees only measured syndromes."""
    E = np.zeros(36, np.uint8); F = np.zeros(36, np.uint8); s_prev = np.zeros(16, np.uint8); P = np.zeros(16, np.uint8)
    for op in range(1, ops + 1):
        for e in inject.get((op, 'pre'), []):
            E ^= e
        E = (T @ E) % 2                                         # physical transversal CNOT
        if variant != "no_frame_propagation":
            F = (T @ F) % 2                                     # software frame through the CNOT
        s_prev = (B @ s_prev) % 2; P = (B @ P) % 2              # records/pending into post-gate coordinates
        fresh = variant == "commit_and_fresh_restart" and op > 1
        for r in range(1, rounds + 1):
            for e in inject.get((op, r), []):
                E ^= e
            s = (sig(Hs, E) + flips.get((op, r), np.zeros(16, np.uint8))) % 2
            if fresh and r == 1:
                D = np.zeros(16, np.uint8)                      # WRONG: first round of op 2 taken as a new reference
            else:
                D = (s + s_prev) % 2
            meas = P & D; data_prev = P & (1 - D)
            F ^= correction(data_prev, 2)
            P = D & (1 - meas); s_prev = s
        for e in inject.get((op, 'late'), []):
            E ^= e
        if variant == "commit_and_fresh_restart" and op < ops:
            F ^= correction(P, 2); P = np.zeros(16, np.uint8)  # WRONG: commit pending events at the boundary
    F ^= correction(P, 2)                                       # declared final runtime policy: commit last pending events
    return evaluate((E + F) % 2, ops), (E + F) % 2


def pauli(q, a):
    E = np.zeros(36, np.uint8); E[q] = a in 'XY'; E[18 + q] = a in 'ZY'
    return E


S_results = {}
r0, _ = run_two_ops({}, {}); S_results["S0_no_faults"] = r0
assert r0 == dict(nonzero_code_syndrome=False, logical_failure_after_ideal_correction=False)
# S1: late X on patch 0 after op 1's last round, and a new X on patch 1 during op 2
found = None
for a_, b_ in itertools.permutations(range(9), 2):
    carried, _ = run_two_ops({(1, 'late'): [pauli(a_, 'X')], (2, 1): [pauli(9 + b_, 'X')]}, {})
    fresh, _ = run_two_ops({(2, 1): [pauli(9 + b_, 'X')]}, {})
    if carried["logical_failure_after_ideal_correction"] and not fresh["logical_failure_after_ideal_correction"]:
        found = (a_, b_, carried, fresh); break
assert found is not None
_, res1 = run_two_ops({(1, 'late'): [pauli(found[0], 'X')]}, {}, ops=1)
after_op1 = evaluate(res1, 1)
S_results["S1_late_residual_plus_new_error"] = dict(late_X_patch0_qubit=found[0], new_X_patch1_qubit=9 + found[1],
    op1_alone_evaluated=after_op1, carried_two_ops=found[2], fresh_state_op2_only=found[3])
assert after_op1 == dict(nonzero_code_syndrome=True, logical_failure_after_ideal_correction=False)
# S2: measurement flip on check 0 in op 1's last round
flip = np.zeros(16, np.uint8); flip[0] = 1
c2, res_c = run_two_ops({}, {(1, 2): flip}); w2, res_w = run_two_ops({}, {(1, 2): flip}, variant="commit_and_fresh_restart")
S_results["S2_last_round_measurement_flip"] = dict(correct_carry=c2, residual_weight_correct=int((res_c[:18] | res_c[18:]).sum()),
    commit_and_fresh_restart=w2, residual_weight_wrong=int((res_w[:18] | res_w[18:]).sum()))
assert c2 == dict(nonzero_code_syndrome=False, logical_failure_after_ideal_correction=False) and w2["nonzero_code_syndrome"]
# S3: Z on patch-1 qubit 4 before op 1 round 1, corrected in the software frame
c3, _ = run_two_ops({(1, 1): [pauli(13, 'Z')]}, {}); w3, _ = run_two_ops({(1, 1): [pauli(13, 'Z')]}, {}, variant="no_frame_propagation")
S_results["S3_frame_propagation"] = dict(correct=c3, frame_not_propagated=w3)
assert c3 == dict(nonzero_code_syndrome=False, logical_failure_after_ideal_correction=False) and w3["nonzero_code_syndrome"]
report["4_two_operation_scenarios"] = S_results
report["ALL_CHECKS_PASS"] = True
with open("outputs/repeated_operation_handoff_check.json", "w") as fh:
    json.dump(report, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
print(json.dumps({k: v for k, v in report.items() if k != "2_min_weight_columns"}, indent=1, default=str))
print("min-weight column weights:", [c["weight"] for c in col_info])

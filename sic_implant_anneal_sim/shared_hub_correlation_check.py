"""Shared-hub temporal optical correlation: toy analytic model plus an exact-circuit Monte Carlo check.

TOY MODEL. No number here is a measured SiC value. tau_c is a free parameter, and all
quantities are dimensionless: sigma_h = 1 sets the detuning unit, tau_c = 1 sets the time
unit for the t_j, and Dt_j is in units of 1/sigma_h.

Model:
- Link j (j = 1, 2, 3) is heralded at the recorded time t_j in the state
  (|00> + e^{i phi_j}|11>)/sqrt2 on (hub half, leaf j), with
  phi_j = (d_h(t_j) - d_lj) * Dt_j and Dt_j the recorded, signed detection-time difference.
- Hub: zero-mean Gaussian process with Cov[d_h(t_i), d_h(t_j)] = sh^2 exp(-|t_i - t_j|/tau_c).
- Leaves: independent zero-mean Gaussians with variances sl_j^2.

Fusion (the baseline code verify_ghz_fusion.py):
- hub halves are qubits 0, 2, 4; leaves are qubits 1, 3, 5;
- CNOT(0,2), CNOT(0,4), then Z readout of qubits 2 and 4 (m2, m3);
- X on qubit 3 if m2 = 1, X on qubit 5 if m3 = 1;
- qubits 0, 1, 3, 5 are kept.

Claims checked:
- C1: branch (m2, m3) has probability 1/4 and state (|0000> + e^{i Phi_m}|1111>)/sqrt2,
  with Phi_m = phi1 + s2 phi2 + s3 phi3 and s = (-1)^m.
- C2: conditional on the record R = (t, Dt), the branch coherence is
  <e^{-i Phi_m}> = exp(-V_m/2), where
  V_m = sum_j Dt_j^2 (sh^2 + sl_j^2) + 2 sh^2 sum_{i<j} s_i s_j Dt_i Dt_j exp(-|t_i - t_j|/tau_c).
- C3 (independent limit, tau_c -> 0): V_m -> sum_j Var(phi_j) in every branch,
  i.e. the product of marginal coherences.
- C4 (quasi-static limit, tau_c -> inf): V_m -> sh^2 (sum_j s_j Dt_j)^2 + sum_j sl_j^2 Dt_j^2.
- C5: a counterexample to the independent product.
- C6: conditioning on the record versus averaging over records (toy record distribution).
"""
import json
import numpy as np

rng = np.random.default_rng(20260930)
BRANCHES = [(0, 0), (0, 1), (1, 0), (1, 1)]


def fuse(phi):
    """Explicit circuit on N samples. phi has shape (N, 3). Returns {branch: (prob[N], state[N,16])}."""
    N = phi.shape[0]
    pair = np.zeros((N, 3, 4), complex)
    pair[:, :, 0] = 1 / np.sqrt(2)
    pair[:, :, 3] = np.exp(1j * phi) / np.sqrt(2)
    psi = np.einsum('na,nb,nc->nabc', pair[:, 0], pair[:, 1], pair[:, 2]).reshape(N, 2, 2, 2, 2, 2, 2)  # axes n,q0..q5
    sub = psi[:, 1].copy()                      # CNOT(0,2): flip q2 when q0 = 1
    psi[:, 1] = sub[:, :, ::-1]
    sub = psi[:, 1].copy()                      # CNOT(0,4): flip q4 when q0 = 1
    psi[:, 1] = sub[:, :, :, :, ::-1]
    out = {}
    for m2, m3 in BRANCHES:
        br = psi[:, :, :, m2, :, m3, :]         # project q2 = m2, q4 = m3 -> axes n,q0,q1,q3,q5
        if m2:
            br = br[:, :, :, ::-1, :]           # X feedforward on leaf q3
        if m3:
            br = br[:, :, :, :, ::-1]           # X feedforward on leaf q5
        br = br.reshape(N, 16)
        p = np.sum(np.abs(br) ** 2, axis=1)
        out[(m2, m3)] = (p, br / np.sqrt(p)[:, None])
    return out


def signs(m):
    return np.array([1, (-1) ** m[0], (-1) ** m[1]])


def V_branch(m, t, Dt, sh, sl, tau_c):
    s = signs(m)
    rho = np.exp(-np.abs(np.subtract.outer(t, t)) / tau_c) if np.isfinite(tau_c) else np.ones((3, 3))
    a = s * Dt
    return float(a @ (sh ** 2 * rho) @ a + np.sum(Dt ** 2 * sl ** 2))


def mc_coherence(t, Dt, sh, sl, tau_c, N=200000, chunk=50000, quasi_static=False):
    """Branch coherences <e^{-i Phi_m}> through the explicit circuit, from sampled detunings."""
    acc = {m: 0j for m in BRANCHES}
    probs = {m: [] for m in BRANCHES}
    cov = sh ** 2 * np.exp(-np.abs(np.subtract.outer(t, t)) / tau_c)
    for _ in range(N // chunk):
        if quasi_static:
            dh = np.repeat(rng.normal(0, sh, (chunk, 1)), 3, axis=1)   # one shared hub value per trial
        else:
            dh = rng.multivariate_normal(np.zeros(3), cov, size=chunk)
        dl = rng.normal(0, 1, (chunk, 3)) * sl
        phi = (dh - dl) * Dt
        for m, (p, st) in fuse(phi).items():
            acc[m] += np.sum(2 * st[:, 0] * np.conj(st[:, 15]))      # 2 rho_{0000,1111} = e^{-i Phi}
            probs[m].append(p)
    return {m: acc[m] / N for m in BRANCHES}, {m: float(np.max(np.abs(np.concatenate(probs[m]) - 0.25))) for m in BRANCHES}


report, ok = {}, True

# C1: exact phase rule and branch probabilities for random phases
phi = rng.uniform(-np.pi, np.pi, (200, 3))
res = fuse(phi)
err_state, err_p = 0.0, 0.0
for m, (p, st) in res.items():
    Phi = phi @ signs(m)
    ideal = np.zeros((200, 16), complex)
    ideal[:, 0] = 1 / np.sqrt(2)
    ideal[:, 15] = np.exp(1j * Phi) / np.sqrt(2)
    err_state = max(err_state, float(np.max(1 - np.abs(np.sum(np.conj(ideal) * st, axis=1)))))
    err_p = max(err_p, float(np.max(np.abs(p - 0.25))))
report["C1_phase_rule_max_overlap_defect"] = err_state
report["C1_branch_prob_max_dev_from_1/4"] = err_p
ok &= err_state < 1e-12 and err_p < 1e-12

# C2: conditional (fixed-record) coherence, correlated hub, toy record
t = np.array([0.0, 0.3, 1.1]); Dt = np.array([0.8, -1.2, 1.0]); sh = 1.0; sl = np.array([0.4, 0.6, 0.5]); tau_c = 1.0
N = 200000; tol = 5 / np.sqrt(N)
mc, pdev = mc_coherence(t, Dt, sh, sl, tau_c, N=N)
c2 = {}
for m in BRANCHES:
    an = np.exp(-V_branch(m, t, Dt, sh, sl, tau_c) / 2)
    c2[str(m)] = {"analytic": an, "mc_circuit": float(mc[m].real), "mc_imag": float(mc[m].imag)}
    ok &= abs(mc[m] - an) < tol
c_ind = float(np.prod(np.exp(-Dt ** 2 * (sh ** 2 + sl ** 2) / 2)))
report["C2_record"] = {"t/tau_c": t.tolist(), "Dt*sigma_h": Dt.tolist(), "sigma_l/sigma_h": sl.tolist()}
report["C2_branch_coherence"] = c2
report["C2_independent_product"] = c_ind
report["C2_mc_tolerance"] = tol

# C3: independent limit (separations >> tau_c) equals the product of marginals, every branch
c3 = max(abs(np.exp(-V_branch(m, t, Dt, sh, sl, 1e-9) / 2) - c_ind) for m in BRANCHES)
report["C3_independent_limit_max_dev"] = float(c3)
ok &= c3 < 1e-12

# C4: quasi-static limit, analytic and explicit shared-sample Monte Carlo
mc_qs, _ = mc_coherence(t, Dt, sh, sl, 1.0, N=N, quasi_static=True)
c4 = {}
for m in BRANCHES:
    closed = np.exp(-(sh ** 2 * (signs(m) @ Dt) ** 2 + np.sum(sl ** 2 * Dt ** 2)) / 2)
    c4[str(m)] = {"closed_form": float(closed),
                  "tau_c=1e9_formula": float(np.exp(-V_branch(m, t, Dt, sh, sl, 1e9) / 2)),
                  "mc_shared_sample": float(mc_qs[m].real)}
    ok &= abs(closed - np.exp(-V_branch(m, t, Dt, sh, sl, 1e9) / 2)) < 1e-6 and abs(mc_qs[m] - closed) < tol
report["C4_quasi_static"] = c4

# C5: counterexample. Quasi-static hub, equal Dt = (1, 1, 1), no leaf noise
Dt5 = np.array([1.0, 1.0, 1.0]); sl5 = np.zeros(3)
mc5, _ = mc_coherence(t, Dt5, 1.0, sl5, 1.0, N=N, quasi_static=True)
ind5 = float(np.exp(-1.5))
c5 = {}
for m in BRANCHES:
    an = float(np.exp(-(signs(m) @ Dt5) ** 2 / 2))
    c5[str(m)] = {"analytic": an, "mc_circuit": float(mc5[m].real), "GHZ_fidelity": (1 + an) / 2}
    ok &= abs(mc5[m] - an) < tol
report["C5_counterexample"] = {"branches": c5, "independent_product_coherence": ind5,
                               "independent_GHZ_fidelity": (1 + ind5) / 2,
                               "branch_averaged_coherence": float(np.mean([c5[str(m)]["analytic"] for m in BRANCHES]))}
ok &= abs(c5[str((0, 0))]["analytic"] - ind5) > 0.1

# C6: conditioning versus averaging over a toy record distribution
#   waiting times ~ Exp(mean 0.5 tau_c); Dt_j iid Laplace(0, 0.7/sigma_h); sigma_l = 0.5 sigma_h
NR = 200000
w = rng.exponential(0.5, (NR, 2)); T = np.column_stack([np.zeros(NR), w[:, 0], w[:, 0] + w[:, 1]])
D = rng.laplace(0, 0.7, (NR, 3)); slv = 0.5
A = np.sum(D ** 2 * (1 + slv ** 2), axis=1)                       # sign-independent diagonal part
c6 = {}
for m in BRANCHES:
    a = D * signs(m)
    X = 2 * sum(a[:, i] * a[:, j] * np.exp(-np.abs(T[:, i] - T[:, j])) for i, j in ((0, 1), (0, 2), (1, 2)))
    Cm = np.exp(-(A + X) / 2)
    c6[str(m)] = {"record_averaged": float(Cm.mean()),
                  "p10_p50_p90_conditional": np.percentile(Cm, [10, 50, 90]).round(4).tolist(),
                  "exp(-E[V]/2)": float(np.exp(-np.mean(A + X) / 2)),
                  "frac_records_independent_is_optimistic": float(np.mean(np.exp(-A / 2) > Cm))}
ind_avg = float(np.mean(np.exp(-A / 2)))
report["C6_conditioning_vs_averaging"] = {"branches": c6, "independent_model_record_averaged": ind_avg,
                                          "record_distribution": "toy: waits ~Exp(0.5 tau_c); Dt ~Laplace(0, 0.7/sigma_h); sigma_l = 0.5 sigma_h"}
ok &= all(c6[str(m)]["record_averaged"] >= ind_avg for m in BRANCHES)   # Jensen, given sign symmetry

# C7: one branch equal to the product is not independence.
#   Dt = (1, 1, -1) and t = (0, t2, t2 + ln(1 + e^{t2})) tau_c make the (0,0) cross sum vanish exactly,
#   although every pairwise covariance is nonzero. The four branch cross sums are M @ (c12, c13, c23)
#   with rows (s2, s3, s2*s3). M has rank 3, so all four vanish only if c12 = c13 = c23 = 0.
t2_ = 0.1
t7 = np.array([0.0, t2_, t2_ + np.log1p(np.exp(t2_))]); Dt7 = np.array([1.0, 1.0, -1.0]); sl7 = np.zeros(3)
ind7 = float(np.exp(-np.sum(Dt7 ** 2) / 2))
c7 = {str(m): float(np.exp(-V_branch(m, t7, Dt7, 1.0, sl7, 1.0) / 2)) for m in BRANCHES}
mc7, _ = mc_coherence(t7, Dt7, 1.0, sl7, 1.0, N=N)
M = np.array([[(-1) ** m[0], (-1) ** m[1], (-1) ** (m[0] + m[1])] for m in BRANCHES])
cov_pairs = {f"c{i+1}{j+1}": float(Dt7[i] * Dt7[j] * np.exp(-abs(t7[i] - t7[j]))) for i, j in ((0, 1), (0, 2), (1, 2))}
report["C7_accidental_cancellation"] = {"t/tau_c": t7.tolist(), "Dt*sigma_h": Dt7.tolist(), "pairwise_terms": cov_pairs,
    "branch_coherence": c7, "mc_circuit": {str(m): float(mc7[m].real) for m in BRANCHES},
    "independent_product": ind7, "sign_matrix_rank": int(np.linalg.matrix_rank(M))}
ok &= abs(c7[str((0, 0))] - ind7) < 1e-12 and all(abs(c7[str(m)] - ind7) > 0.05 for m in BRANCHES[1:])
ok &= int(np.linalg.matrix_rank(M)) == 3 and abs(mc7[(0, 0)] - ind7) < tol and min(abs(v) for v in cov_pairs.values()) > 0.1

report["ALL_CHECKS_PASS"] = bool(ok)
with open("outputs/shared_hub_correlation_check.json", "w") as fh:
    json.dump(report, fh, indent=1)
print(json.dumps(report, indent=1))

# Shared-hub temporal optical noise: when are the three link phases independent? (30 Sep 2026)

**This is a toy analytic noise model.** It is not evidence that any SiC
sample has these parameters, and no correlation time tau_c is measured or
assumed. All numbers below are dimensionless toy values:
- sigma_h = 1 sets the detuning unit;
- tau_c = 1 sets the time unit;
- Dt is in units of 1/sigma_h.

The sic_takeover files were read only.

**Verification:** `shared_hub_correlation_check.py` produces
`outputs/shared_hub_correlation_check.json`. It needs only numpy, runs in
about 3 s, and reports `ALL_CHECKS_PASS: true`.

## 1. Result

**Setup:**
- One hub heralds link j = 1, 2, 3 at the recorded times t_j, each in
  (|00> + e^{i phi_j}|11>)/sqrt2 with phi_j = (delta_h(t_j) - delta_lj) Dt_j.
- The fusion is the baseline code's star fusion (section 2).

**Outcome-dependent signs.** The two fusion outcomes m2, m3 and the X
feedforward make the GHZ phase

    Phi_m = phi_1 + s2 phi_2 + s3 phi_3,   s_j = (-1)^{m_j}

and each branch has probability 1/4, independent of phi (check C1, exact to
3e-16).

**Record-conditioned coherence.** For the record R = (t_j, Dt_j), with the
hub a joint Gaussian of covariance sigma_h^2 exp(-|t_i - t_j| / tau_c) and
independent leaves, the branch coherence is C_m(R) = exp(-i mu_m - V_m/2),
where

    V_m = sum_j Dt_j^2 (sigma_h^2 + sigma_lj^2)
          + 2 sigma_h^2 sum_{i<j} s_i s_j Dt_i Dt_j exp(-|t_i - t_j| / tau_c)

This matches the explicit-circuit Monte Carlo within 5/sqrt(N) = 0.011
(C2).

**Validity of the independence assumption.** The independent (product of
marginals) model gives GHZ fidelity [1 + prod_j (2F_j - 1)]/2. Two
statements must be kept apart.

- **Generic independence.** The product is correct in *every* branch of a
  record if and only if every pairwise term
  c_ij = sigma_h^2 Dt_i Dt_j exp(-|t_i - t_j| / tau_c) vanishes. The four
  branch cross sums are

      X_m = 2 sum_{i<j} s_i s_j c_ij

  They are a rank-3 linear map of (c12, c13, c23) (check C7), so all four
  vanish only if every c_ij = 0. Across records this requires zero
  covariance (sigma_h = 0 or |t_i - t_j| >> tau_c).
- **Accidental equality of one branch.** A single branch can have
  X_m = 0 by cancellation, with nonzero covariances, and then its coherence
  equals the product. This does not mean the phases are independent.
  - Check C7: Dt = (1, 1, -1), t = (0, 0.1, 0.8444) tau_c, pairwise terms
    (0.905, -0.430, -0.475).
  - Branch (0,0) equals the product, 0.2231.
  - The other branches are 0.0365, 0.527 and 0.577.
- **Approximate validity** for a record needs |X_m(R)| << 1 in every
  branch. The relative coherence error is then |1 - exp(-X_m/2)|.

**Slow hub detuning invalidates it** (sections 4 and 5):
- branch coherences differ from the product in both directions;
- the product is optimistic for about 45% of records in a toy record
  distribution;
- the record-averaged coherence differs as well.

## 2. Circuit and branch instrument

**Circuit** (the baseline code `verify_ghz_fusion.py`, lines 1-4):
- Bell pairs (0,1), (2,3), (4,5), with hub halves 0, 2, 4;
- CNOT(0,2), CNOT(0,4), then Z readout of qubits 2 and 4;
- X on leaf 3 if m2 = 1, X on leaf 5 if m3 = 1;
- qubits (0, 1, 3, 5) are kept.

**One fusion step.** Start from (|00> + e^{i phi_1}|11>)_{0,1} and
(|00> + e^{i phi_2}|11>)_{2,3}, then apply CNOT(0,2).
- m2 = 0 keeps |0000> + e^{i(phi_1 + phi_2)}|1101>.
- m2 = 1 keeps e^{i phi_2}|0011> + e^{i phi_1}|1110>. After X on qubit 3 this
  is proportional to |000> + e^{i(phi_1 - phi_2)}|111> on (0, 1, 3).
- Either outcome has probability 1/2.

**Branch instrument, given the record R:**

    p(m|R) = 1/4
    rho_m(R) = (1/2) [ |0000><0000| + |1111><1111|
                       + C_m(R) |0000><1111| + h.c. ]

The GHZ phase-error (syndrome-flip) probability is
p_Z,m(R) = (1 - Re[e^{i mu_hat} C_m(R)])/2.

**Mean phase.** mu_m = sum_j s_j Dt_j (mu_h - mu_lj):
- if the mean detunings are known, it is removed by a frame update;
- unknown static offsets add a quasi-static (tau_c -> infinity) covariance
  component.

**Exactness.** For the joint-Gaussian model, the Gaussian characteristic
function makes this exact. It is not a small-noise expansion.

## 3. Limits (verified)

| limit | V_m | check |
|---|---|---|
| independent: tau_c -> 0, or all \|t_i - t_j\| >> tau_c | sum_j Var(phi_j), the same in every branch: the product of marginals | C3, 6e-17 |
| quasi-static: tau_c -> infinity | sigma_h^2 (sum_j s_j Dt_j)^2 + sum_j sigma_lj^2 Dt_j^2 | C4: closed form = formula at tau_c = 1e9 (< 1e-6); shared-sample circuit MC within 0.011 |
| no hub noise (sigma_h = 0) | leaf terms only; independent | algebraic |
| accidental X_m = 0 in one branch | that branch alone equals the product; the other branches do not | C7 (analytic exact; circuit MC within 0.011) |

**Quasi-static regime:**
- The worst branch is the one whose outcome signs align with the recorded
  Dt signs, because the hub terms then add coherently.
- A branch with a small signed sum sum_j s_j Dt_j echo-cancels the hub
  contribution.
- The worst branch is a heralded, per-record fact, not a fixed branch.

## 4. Counterexample (C5; quasi-static hub, Dt = (1,1,1), no leaf noise)

| branch (m2, m3) | coherence, analytic | circuit MC | GHZ fidelity |
|---|---|---|---|
| (0,0) | e^{-4.5} = 0.0111 | 0.0126 | 0.5056 |
| (0,1), (1,0), (1,1) | e^{-0.5} = 0.6065 | 0.6051 | 0.8033 |
| independent product (every branch) | e^{-1.5} = 0.2231 | - | 0.6116 |
| branch average (this record) | 0.4577 | - | 0.7289 |

The independent model is wrong in every branch:
- it is too optimistic for (0,0), by a factor of 20 in coherence;
- it is too pessimistic for the other three branches.

An intermediate-correlation toy record (C2: t = (0, 0.3, 1.1) tau_c,
Dt = (0.8, -1.2, 1.0), sigma_l = (0.4, 0.6, 0.5)) gives branch coherences of
0.371, 0.215, 0.030 and 0.152, against the product 0.139.

## 5. Conditioning on the record versus averaging over it (C6)

**Conditioning.** The recorded t_j, Dt_j and (m2, m3) define C_m(R) exactly.
This is heralded soft information that a decoder could use. It is **not** a
fixed per-link fidelity.

**Averaging.** Discarding the record gives rho_bar_m = E_R[rho_m(R)], with
coherence E_R[C_m(R)].

**Jensen bound.** Assume the Dt_j signs are independent, symmetric and
independent of |Dt| and t. Conditional on |Dt| and t, the cross term then
has zero mean. Hence E[e^{-X/2}] >= 1, and the record-averaged coherence is
at least that of the independent model: correlation helps on average while
hurting some records.

**Toy record distribution** (waits ~ Exp(0.5 tau_c), Dt ~ Laplace(0, 0.7),
sigma_l = 0.5):

| quantity | value |
|---|---|
| record-averaged coherence, each branch | 0.413 (equal across branches, by sign symmetry) |
| independent model, record-averaged | 0.388 |
| exp(-E[V]/2) (variance-averaging shortcut) | 0.159 |
| conditional C_m(R), 10th / 50th / 90th percentile | 0.012 / 0.385 / 0.868 |
| records where the independent model is optimistic | 44.9% |

Neither averaged model is a substitute for the conditional instrument, and
the variance-averaging shortcut is wrong by a factor of about 2.6 here.

**Across GHZ assemblies.** Successive assemblies from the same hub within
tau_c have correlated phases:

    Cov(Phi^a, Phi^b) = sigma_h^2 sum_{i in a, j in b} s_i s_j Dt_i Dt_j exp(-|t_i - t_j| / tau_c)

This gives syndrome errors that are correlated across rounds. It is not
simulated here.

## 6. Data a lab must supply

1. **Per heralded link:** the herald time t_j on a common clock (resolution
   << tau_c), and the signed detection-time difference Dt_j with its sign
   convention (detector pattern).
2. **Per assembly:** the fusion outcomes (m2, m3), and the feedforward
   actually applied (or the Pauli frame).
3. **Hub detuning:** the two-time covariance C_h(tau) over all lags spanned
   by one assembly (and by successive assemblies if cross-round correlations
   matter). This must include:
   - any static component C_h(infinity);
   - the mean mu_h and its drift;
   - a Gaussianity test. For non-Gaussian diffusion (spectral jumps), supply
     the characteristic function E[exp(i sum_j a_j delta_h(t_j))] at the
     relevant (a, t) instead.

   **The OU form sigma_h^2 exp(-|tau| / tau_c) is an assumption to be
   tested, not a measurement.**
4. **Leaves:** each sigma_lj^2 at the relevant times.
5. **Cross-covariances:** hub-leaf and leaf-leaf, assumed zero here (for
   example a common reference laser or shared thermal drift would correlate
   them). Measure or bound them.
6. **Frozen-detuning check:** the delta must be constant over each detection
   window (tau_c >> |Dt_j| and the wave-packet length). Otherwise supply the
   covariance of the integrated phase.
7. **For record-averaged reporting only:** the protocol's joint distribution
   of waits and Dt, and whether the Dt signs are symmetric and independent.

## 7. Limits of this toy analysis

- The model assumes:
  - ideal Bell states conditional on success;
  - ideal CNOTs, Z readout and feedforward;
  - phase-only link noise;
  - phi_j as specified, not derived for a particular protocol.
- Hub memory dephasing between t_j and fusion is excluded. If the same
  environment drives it, it is an additional correlated channel.
- No bit errors, leakage or loss.
- The toy values in sections 4 and 5 illustrate structure only.

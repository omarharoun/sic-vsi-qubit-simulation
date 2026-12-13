# Residual-state handoff for repeated logical operations (30 Sep 2026)

## Scope

- **Model:** ideal-circuit GF(2) / stim-tableau analysis with injected
  Paulis. No hardware fault-tolerance claim; no ideal correction or
  preparation between operations.
- **Baseline code inputs, read only** (no module imported):
  - `outputs/repeated_operation_task.json`;
  - `output_residual_audit.py`, `transversal_repeated_ec.py`,
    `transversal_selective_recovery.py`, `transversal_milp_decoder.py`;
  - AUTOMATION_HANDOFF.
- **Code conventions** are re-implemented from `missing_checks.layout` and
  `transversal_repeated_ec.py`:
  - two rotated d = 3 patches (data qubits 0-8 and 9-17);
  - references 20 and 21;
  - logical CNOT = CX q -> 9+q;
  - endpoint bits 0-15 are the code checks (patch 0, then patch 1), and bits
    16-19 are the Choi rows.
- **Verification:** `repeated_operation_handoff_check.py` produces
  `outputs/repeated_operation_handoff_check.json`. It needs numpy and stim
  (stim installed with pip), runs in about 6 s, and reports
  `ALL_CHECKS_PASS: true`.

**Revision 3 (external review, 30 Sep).** Four overgeneralizations are
corrected; the verification script and its results are unchanged.
1. A recurring detection event does not uniquely identify a measurement
   fault under general multi-fault noise (section 3).
2. Reset flags keep individual zero-reference checks; they get no automatic
   cross-operation parity (sections 2, 3, 5).
3. Fresh operation-2 noise draws are valid conditional on a sufficient
   Markov state; only correlations the noise model actually has across the
   boundary must persist (section 2).
4. P <- B P is a toy bit-vector rule, not a general decoder posterior or a
   sufficient boundary state (sections 2, 3).

**Baseline code counts** (2000 triggered records, marginal buffer). They decompose
exactly:
- 1528 have a zero output coset;
- 379 have a nonzero code syndrome;
- 93 have a zero syndrome but nonzero logical bits.

That gives 1528 + 379 + 93 = 2000. Failures after ideal final correction
number 154 = 93 + (379 - 318). These counts are conditional on triggered
records and are not an unconditional prevalence.

## 1. Answers

1. **Yes: the 20-bit endpoint coset determines the data Pauli modulo the
   stabilizers.** On the 18 data qubits:
   - the 16 checks commute and have rank 16;
   - the full 20-bit signature map has rank 20;
   - its kernel is **exactly** the 16-dimensional stabilizer space (check 1).

   So each 20-bit value is one Pauli coset E + S. The limits are that it
   covers data Paulis only, modulo phase, and it does not represent leakage,
   coherent errors or ancilla states.
2. **Minimal GF(2) map R (36 x 20).** Each column is a minimum-weight Pauli
   with a unit signature, found by exhaustive search over all 2^18 X-type and
   Z-type supports.
   - Weights: code bits 1-2; logical bits 16-19 have weights **3, 6, 6, 3**.
   - Bits 17 and 18 need both patches, because each must commute with the
     other patch's propagated logical.
   - sig(Rv) = v, and E + R sig(E) lies in the stabilizer space (check 2).
   - The runtime MILP output `predicted` (a 20-bit coset) becomes a frame
     R·predicted. This matches the baseline code's rank-20 pivot construction.
3. **The ideal logical reference changes.**
   - With L(k) = T^k L(0), the baseline code's endpoint Choi rows are exactly
     L(1) = (X0X1 XR0, Z0 ZR0, X1 XR1, Z0Z1 ZR1).
   - After the second CNOT, L(2) = L(0) = (X0 XR0, Z0 ZR0, X1 XR1, Z1 ZR1).
   - Reusing the baseline code's one-CNOT endpoint after two CNOTs leaves **2 of 20 rows
     non-deterministic** (18/20 in the output stabilizer group). The correct
     reference gives 20/20 after 0, 1 and 2 CNOTs (check 3).
4. **Propagation.** With the correct reference,
   sig_{k+1}(T E) = diag(B, I4) sig_k(E), where B (16 x 16) re-expresses the
   checks. The logical bits are invariant. A stale reference mislabels
   **380 of 536** test errors (check 3).
5. **The data coset alone is not a Markov state.** The next operation's
   outcome also depends on the persisted controller record and the noise
   memory (section 2). Check 4 shows this directly.

## 2. What must persist between two protected CNOTs

**Physical state.** Nothing is re-prepared.
- **Data (18 qubits):** the residual physical error. It is never reset or
  ideally corrected.
- **Ancillas 18 and 19:** reset in-circuit with a noisy R, as in the
  current circuit.
- **In the distributed expansion:**
  - communication electrons after readout (reset with physical noise);
  - readout nuclei (Q);
  - retained or buffered Bell resources, with their ages;
  - leakage and charge-loss flags.
- **References 20 and 21** are simulation-only. They stay untouched across
  both operations; the Choi state spans both.

**Controller state** (runtime-known only):

| item | meaning |
|---|---|
| F | 36-bit Pauli frame: committed corrections, propagated F <- T F at each logical CNOT |
| s_last | 16-bit syndrome of the last *executed* extraction (the follow-up round if one ran), measurement errors included. Flag outcomes are not part of it: reset flags keep individual zero-reference checks |
| P | decoder window state: unresolved detection events of the last round(s) with their error mechanisms. The 16-bit vector of section 3 is the toy decoder's version only |
| trigger state | selective-recovery triggers and follow-up branches not yet completed |
| schedule | the gate transforms T and B, and the record index map |
| timing | herald times and buffer ages, needed by the timing-aware decoder |

**Temporal-noise state:**
- nuclear-memory exposure accrued across the boundary;
- buffer ages;
- shared-hub detuning correlation (time-stamped; SHARED_HUB audit);
- slow drifts and any non-Markovian noise.

Fresh operation-2 noise draws are valid **conditional on a sufficient
Markov state**, i.e. one that carries every correlation the noise model
actually has across the boundary (for example a hub detuning with τ_c
longer than the gap, accrued nuclear exposure, buffer ages). Those
correlations must persist, as carried state or by joint sampling. Noise
terms that are independent given that state may be drawn afresh.

**Why the coset alone is not Markov.** The next operation's failure
probability depends on:
- (a) the coset;
- (b) whether the residual is already visible to the runtime (P, s_last)
  or hidden (checks S2, S3);
- (c) the frame F;
- (d) correlated noise across the boundary.

A coset-level surrogate is valid only if (coset, F, s_last, decoder window
state, trigger state, noise-memory state) are sampled jointly from
operation-1 outputs, and operation-2 noise is conditionally independent of
operation 1 given that state. Given such a state, fresh operation-2 noise
draws are valid.

## 3. Runtime record and frame updates (no ideal endpoint information)

**At each transversal CNOT:**
- F <- T F;
- s_last <- B s_last;
- P <- B P, **in the toy decoder only.** A 16-bit pending vector is not a
  general decoder posterior or a sufficient boundary state. A general
  decoder carries its unresolved window: the detection events together with
  the cross-boundary error mechanisms, or a posterior over fault
  hypotheses. When the cross-operation detectors already contain B (below),
  pending events need no transformation; the decoding window simply spans
  the boundary.

These map records into post-gate coordinates. B comes from T^-1 S_i
expressed in the stabilizer rows: X checks of the control patch and Z checks
of the target patch become products over both patches.

**First round of operation 2:** the detector is D = s ⊕ s_last. In Stim,
each cross-operation DETECTOR includes the new record and the operation-1
last-round records of the checks in the corresponding row of B.
- Pending events are resolved against these rounds. A **single isolated**
  last-round report fault on check j flips its own detector and the op-2
  first-round detectors in column j of B; the baseline code's
  `outputs/cross_operation_detectors.json` verifies these supports exactly
  for all 16 syndrome report faults in the serial fixture. Under general
  multi-fault noise the recurring pattern does **not** uniquely identify a
  measurement fault: a data error before the last round plus a second data
  error after it, both with syndrome e_j, produce the same events. The
  decoder weighs such hypotheses; it cannot read them off.
- **Flags are not joined across the boundary.** Each flag is reset before
  use, so each flag outcome keeps its own single-record zero-reference
  detector in both operations. The baseline code's same file verifies that all 16 flag
  report faults stay local.
- If a correction C is applied **physically** at the boundary, add B·syn(C)
  to the expected syndrome.

**Frames.**
- A 20-bit runtime prediction becomes a frame through R, and it is the
  **frame** that propagates.
- A 20-bit label must not be carried with a fixed reference.

**Forbidden runtime inputs** (evaluator only):
- `actual` / the endpoint signature, and `residual_output_signature`;
- `logical_failure_after_ideal_correction`;
- the ideal per-patch final lookup;
- any measurement of references 20 and 21.

## 4. Exact validation (check 4; injected Paulis, toy runtime decoder)

**Toy decoder.** It sees only measured syndromes. It uses a one-round
confirmation rule, and a declared policy commits the last pending events at
the very end. It is not the baseline code's MILP decoder.

**Evaluation** uses the endpoint with the reference after the current
number of CNOTs and the baseline code's ideal per-patch correction, as a diagnostic only.

| scenario | result |
|---|---|
| S0: no faults | clean |
| S1: late X on patch-0 qubit 0 after op 1's last round, plus a new X on patch-1 qubit 12 in op 2 | op 1 alone: nonzero code syndrome, "success" after ideal correction (a 318-type case). **Carried through both ops: silent logical failure**, with zero final syndrome. Fresh-state op 2 with the same new error: success |
| S2: measurement flip on check 0 in op 1's last round (single injected fault) | carrying P and s_last (B-transformed) gives zero residual. Committing at the boundary with a fresh restart leaves a **hidden weight-1 residual**: nonzero endpoint syndrome, invisible to runtime detectors |
| S3: Z on qubit 13, corrected in the software frame | frame propagated: clean. Frame not propagated: hidden residual (nonzero endpoint syndrome) |

**Restarting operation 2 from a fresh state, or multiplying
single-operation success rates, is therefore insufficient.** (This concerns
discarding the carried state; fresh noise draws given a sufficient state
are a separate matter, section 2.) Residuals, including the 318
"ideal-correction successes", combine with later errors. The logical CNOT
also spreads patch-0 X residuals into patch 1.

## 5. Integration recipe: two noisy protected operations (the baseline code's Stim pipeline)

1. **Circuit.**
   - One ideal Choi preparation only, at the start.
   - op 1 = noisy transversal CNOT + 3 flagged rounds + its triggered
     follow-up branch.
   - op 2 = the same.
   - Then an **evaluation endpoint with L(2) = L(0)**. Never reuse the
     one-CNOT `end`.
   - No data reset and no reference re-preparation between the operations.
2. **Detectors.** Keep the within-op detectors. Add cross-op detectors
   joining op-2 first-round **syndrome** records to the syndrome records of
   op 1's last **executed** extraction through B. Flags get no
   cross-operation parity: each reset flag outcome keeps its own
   zero-reference detector.
3. **Adaptive branches.** If op-1 triggers change the circuit, simulate per
   shot:
   - either with `stim.TableauSimulator` / FlipSimulator continuation;
   - or with branch circuits sharing one noise sample.

   Carry timing, buffer ages and shared-hub records across the boundary,
   by joint sampling or as part of a sufficient conditioning state; noise
   that is independent given that state may be drawn afresh.
4. **Decoding (runtime).**
   - Decode op 1 on op-1 detectors only; do **not** commit last-round
     decisions.
   - Carry F, s_last, the decoder window and the trigger state; apply the
     section 3 updates (P <- B P only in the toy decoder).
   - Decode op 2 in a window spanning the boundary.
   - The final frame is F = T F1 ⊕ F2.
5. **Evaluation (offline).** Take residual = physical ⊕ frame, and its
   20-bit signature against L(2). Report both:
   - the raw nonzero-syndrome rate;
   - the logical failure after ideal final correction.

   Neither is fed back.
6. **Controls:**
   - fresh-state op 2 on its own (it must differ, as in S1);
   - a stale reference (it must fail determinism);
   - frame not propagated (it must leave residuals).

## 6. Limits

- The toy decoder illustrates the handoff rules only. Its recurrence
  reading and its 16-bit P are statements about single injected faults, not
  general decoder rules.
- Flag-qubit semantics, leakage, coherent and non-Pauli noise, and
  hardware timing are not modelled here.
- The R columns are basis representatives, not decoder-optimal corrections.

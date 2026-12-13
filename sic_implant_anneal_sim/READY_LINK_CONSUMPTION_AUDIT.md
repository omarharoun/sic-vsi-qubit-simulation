# Ready-link consumption within a fixed CX layer (30 Sep 2026)

## Scope

**What this covers:** ideal-circuit proofs plus toy exposures. The
candidate's figures are the baseline code's assigned assumptions, **not
hardware fault tolerance**:
- 38 cells, 88 working qubits;
- 177 base links in 61 layers, plus 56 serial follow-ups;
- r = 300 Hz, T2e = 1 s;
- 5.63% / 5.49% toy logical error.

**Inputs:** baseline code files, read only:
- `transversal_selective_timed.py`;
- `bell_buffer_storage.py`;
- `outputs/transversal_distributed_extraction.stim`;
- AUTOMATION_HANDOFF lines 1596-1703.

**Verification:** `ready_link_consumption_check.py` produces
`outputs/ready_link_consumption_check.json`. It is numpy only, runs in under
1 s, and reports `ALL_CHECKS_PASS: true`.

## 1. Result

1. **Ideal instrument: consumption on herald is allowed.** The condition is
   that each cell hosts at most one gate per layer. The baseline code's
   `ready_link_layer_audit.py` reports this for all 73 CX layers, including
   mixed local/remote layers; I did not recompute it, because the cell map
   lives in the baseline code's module.
   - Executing a remote CNOT as soon as its Bell pair heralds, in any
     interleaving with other gates' Bell preparation, consumption,
     measurement and feedforward, gives the same instrument.
   - Every record, keyed by **gate identity**, has the same probability and
     the same unnormalised output state (check A).
2. **The noise model is not "delete the buffer noise".** Moving gate j to
   its herald:
   - shortens its Bell-half storage to the dispatch latency plus the waits
     inside consumption;
   - **moves data exposure from pre-gate to post-gate**, which changes
     propagation (a target Z before its local CX becomes Z_c Z_t; after, it
     is Z_t);
   - **creates attempt-versus-gate and attempt-versus-readout overlaps.**
     This cell's CX, readout and feedforward run while other cells are still
     attempting. Those specific overlaps are absent under barrier
     scheduling, where operations start after the last herald.
     - Gate-gate, readout-readout and MW/RF overlaps between cells, and
       spectral drift, can already occur under barrier scheduling
       (section 5).
3. **Toy illustration** (check C; dimensionless exposures). The correct
   ready-link channel and the invalid shortcut (buffer deleted, barrier data
   placement kept) differ by total variation **0.064**:
   - the shortcut overstates correlated ZZ (0.083 vs 0.034);
   - it understates target-only IZ (0.018 vs 0.066).
4. **Pilot status** (the baseline code's noisy ready-link pilot, as relayed):
   - 100 triggered / 500 base samples, timing-aware;
   - 5 failures;
   - full estimate 2.73%, with a very wide 0.56-8.97% interval.

   This is **not evidence of improvement** over the barrier schedule.

## 2. Instrument equivalence

**Physical remote CNOT** (baseline code, `bell_buffer_storage.py`):
- Bell pair: R a b; H a; CX a b.
- Gate: CX c a; M a -> m; CX b t; MX b -> n; X_t^m; Z_c^n.

**Proof.** Let gate j act on S_j = {c_j, t_j, a_j, b_j}. A local gate acts on
its own two qubits. The sets are pairwise disjoint within a layer.
1. Each gate's operations form an instrument on its own subsystem:
   unitaries, projective measurements, and Paulis conditioned only on its
   own record (m_j, n_j).
2. Instruments on disjoint tensor factors commute, including their outcome
   labels.
3. Bell preparation of pair k acts on fresh qubits, so it commutes with
   gate j.
4. Feedforward may be applied at once or kept in the Pauli frame. Paulis
   propagate through the later Clifford layers.

So the joint instrument {K_(m_j, n_j)} does not depend on the temporal
order within the layer. The barrier fixes the order between layers only.

**Check A.** Choi input: 6 references entangled with 6 data qubits. Gates:
two remote CNOTs plus one local CX. Five schedules:
1. barrier;
2. gate 1 on herald;
3. gate 2 on herald;
4. local gate first;
5. both local CXs before either measurement.

Results:
- **16 records** per schedule;
- state difference between schedules **0.0**;
- each record has probability **1/16**;
- each record equals the ideal CX(c1,t1) CX(c2,t2) CX(l1,l2) to 1.1e-16,
  up to one global phase per record.

**Record handling.** Stim `rec[-k]` offsets refer to the canonical order.
Simulating in canonical order, with per-shot noise parameters, is therefore
exact. Hardware records arrive in herald order and must be **remapped to
gate identity** before decoding.

## 3. Fault map (check B, exact; Y is the product of X and Z)

The table gives the effective output Pauli on (c, t) for a fault at each
location.

| location | qubit | X fault | Z fault |
|---|---|---|---|
| before the gate | c | X_c X_t | Z_c |
| before the gate | t | X_t | Z_c Z_t |
| Bell storage (before CX c a) | a | X_t | Z_c |
| Bell storage | b | X_t | Z_c |
| after CX(c,a), before M a | a | X_t | **I** |
| after CX(c,a), any later time | c | X_c | Z_c |
| after M a, before CX(b,t) | b (waiting) | X_t | Z_c |
| after M a, before CX(b,t) | t (waiting) | X_t | **Z_c Z_t** |
| after CX(b,t), before b's X->Z basis rotation | b | **I** | Z_c |
| after b's X->Z rotation (MX = rotation, then Z readout) | b | Z_c (report flip) | **I** |
| after CX(b,t) | t | X_t | Z_t |
| after feedforward | c / t | itself | itself |

36 cases, 0 mismatches. The row "after b's X->Z rotation" is check B2 (3
cases, 0 mismatches; the resolved circuit's ideal instrument is identical,
difference 0.0). It agrees with the baseline code's read-only
`remote_consumption_phase_audit.py`. What this means for placing noise:
- **The target's pre/post split is at its own local CX(b,t), not at the
  abstract gate start.** With the serial order, t's wait during a's readout
  is pre-type.
- **Pure dephasing of the control is placement-independent** (always Z_c).
- **Bell halves:** Z before consumption on either half gives Z_c (the baseline code's
  result).
  - a-half Z after its CX is harmless.
  - b-half Z after its CX gives Z_c **only until b's X->Z basis rotation**.
    After the rotation, physical Z is harmless for ideal Z readout. The
    phase-sensitive b interval therefore ends at the rotation, not at the end
    of optical integration. Population flips and report errors during
    integration remain.

## 4. Timing and noise insertion recipe (layer l, start S = previous barrier)

**Times for remote gate j:**
- h_j: herald time;
- epsilon_j: herald-to-dispatch latency;
- u_j: start of CX(c,a) in cell A;
- v_j: start of CX(b,t) in cell B;
- e_j: end of both readouts and the feedforward;
- **B_l = max over all gates of e_j** (local gates included). The next layer
  starts at B_l, so the barrier is retained.

**Insertion rules.** p(tau) = (1 - exp(-tau/T2))/2 for pure dephasing:

| # | qubit | noise and position |
|---|---|---|
| 1 | c_j | Z for (u_j - S) before CX(c,a); Z for (B_l - u_j - d_CX) after it (placement-free for pure Z) |
| 2 | t_j | Z for (v_j - S) **before** CX(b,t); Z for (B_l - v_j - d_CX) after it |
| 3 | a_j | storage from h_j to u_j, with T2e, before CX(c,a) (gives Z_c). Pure Z after its CX: omit. X-type (T1, leakage) until M a: gives X_t |
| 4 | b_j | storage from h_j to v_j. With the serial order this includes CX(c,a) and a's readout unless the two cells run in parallel. Also Z from the end of CX(b,t) **to b's X->Z basis rotation** (gives Z_c). After the rotation, physical Z is harmless; population and report errors belong to the calibrated readout instrument |
| 5 | gate-intrinsic | the driven enCX and the readout are **calibrated instruments** (process estimate; outcome-resolved readout). Do **not** assign idle T2 dephasing over the whole driven gate or the whole readout. Their timing relative to their own gate is unchanged, but they now run concurrently with other cells' attempts (see 8) |
| 6 | spectators | Z for (B_l - S), at any position |
| 7 | local gates, link-free cells | start anywhere in [S, B_l]; split pre/post around the actual start. Cell-disjointness means the cell has no attempts in this layer, so there is no electron conflict |
| 8 | crosstalk | for every interval in which another cell k attempts ([S, h_k]), reads out or pulses, add the **to-be-measured** crosstalk channel to affected qubits at the correct position relative to their own gate: pre, intra-gate or post |
| 9 | records | canonical order in simulation; gate-ID remapping in hardware |

**Buffer accounting, in consistent units.**
- The barrier storage sum_n n(H_n - 1)/r = **0.5215357 pair-seconds**
  (reproduced) is a sum of **pair** ages. With both halves stored for the
  same age, it corresponds to **1.0430714 endpoint-electron-seconds**.
  The baseline code's Bell phase p = (1 - exp(-2 age/T2e))/2 uses exactly this two-half
  exposure.
- Under ready-link consumption, count each half separately:
  - tau_a,j = u_j - h_j;
  - tau_b,j = (v_j - h_j) + (end of CX(b,t) to b's X->Z rotation).

  Then p_j = (1 - exp(-(tau_a,j + tau_b,j)/T2e))/2 for equal endpoint T2e,
  or with exponent tau_a,j/T2e,A + tau_b,j/T2e,B otherwise.
- Compare sum_j (tau_a,j + tau_b,j) with the barrier's **1.0430714
  endpoint-electron-seconds**. Never compare it with the 0.5215357
  pair-seconds figure. The replacement is **not zero**.
- The serial follow-up links keep their local-operation storage (rows 3-4).

**Barrier time.**
- With equal gate durations and latencies, B_l equals the barrier schedule's
  last herald + epsilon + gate duration, and spectator exposure is
  unchanged.
- Heterogeneous durations can shorten B_l.

**Comparison with the baseline code's current `ready_links` branch.**
- It matches rules 1-2 **if** u_j = v_j = h_j and all gate-duration noise is
  lumped after the ideal CX.
- It omits:
  - epsilon_j and the Bell-half storage during consumption (rules 3-4);
  - t's pre-type wait when CX(b,t) follows a's readout (rule 2);
  - crosstalk (rule 8).

  This is consistent with the baseline code's own caveat in that branch.

## 5. Hardware conditions

1. **Cell-disjoint layers.** If a cell ever hosted a remote and a local gate
   in one layer, they would share its electron bus and optical interface.
   - The local gate would then have to precede that cell's attempts or
     follow its consumption.
   - Any Bell half waiting during the local gate accrues buffer exposure.
2. **Independent per-cell control.**
   - MW, RF, laser and readout channels must be separated in frequency,
     space or wiring, so that one cell can run CX, readout and feedforward
     while others attempt.
   - Dispatch must be event-driven from the herald, with measured latency
     epsilon_j.
3. **Qualified crosstalk.** Each item must be measured or bounded.
   - **New with early consumption.** These are attempt-versus-gate and
     attempt-versus-readout overlaps. They are absent under barrier
     scheduling, where operations start after the last herald.
     - Attempt pulses must not excite, ionise or dephase a consuming cell.
     - A consuming cell's readout light must not create false heralds or
       detector dead time in ongoing links, and ongoing attempts must not
       corrupt its readout.
     - Its MW/RF pulses must not disturb cells that are still attempting.
   - **Present under both schedules:**
     - gate-gate, readout-readout and MW/RF overlaps between cells (all
       cells operate together after the barrier);
     - spectral drift, and thermal or charge back-action on optical lines.

     These are not new costs of early consumption, but their timing
     relative to each gate changes.
4. **Electron readiness.** The communication electron holds the Bell half at
   herald. If a transfer into a buffer nucleus is required, it is an extra
   gate with its own noise and time.
5. **Classical handling.**
   - Records are tagged by gate ID and time.
   - Feedforward is either applied physically (then it is also subject to
     crosstalk) or kept in the Pauli frame.
   - Cells that finish early do not start next-layer attempts before B_l.

## 6. Shared-hub wording (applied to SHARED_HUB_CORRELATION_AUDIT.md)

- Generic independence, meaning the product is right in every branch, holds
  iff all pairwise covariance terms vanish (rank-3 sign map).
- A single branch can equal the product by accidental cancellation with
  nonzero covariance. The new check C7 shows this:
  - branch (0,0) is 0.2231 and equals the product;
  - the other branches are 0.0365, 0.527 and 0.577.

## 7. Files

- `ready_link_consumption_check.py` -> `outputs/ready_link_consumption_check.json`
  (checks A, B, B2 resolved basis, C).
- `shared_hub_correlation_check.py` (with C7) ->
  `outputs/shared_hub_correlation_check.json`.

# Distributed boundary records, conditional triggers and Pauli-frame updates (30 Sep 2026)

## Scope and status

- **Audit:** The baseline code's `distributed_boundary_records.py` / `.json`, i.e. four
  **fixed** follow-up branches (f00, f01, f10, f11) of the abstract
  distributed two-operation circuit.
- **Design:** trigger, reference and Pauli-frame updates for the noisy
  two-operation model, including physical correction offsets.
- **Method:** exact checks on the baseline code's ideal branch circuits, with injected
  Paulis, measurement flips and known corrections.
- **Not claimed:** no noise is sampled and no branch is selected
  stochastically. Nothing here establishes noisy, adaptive or hardware
  validity, or a logical error rate.
- **Baseline code files** were read as text or Stim only. None was modified and no
  baseline module was imported.
- **Verification:** `distributed_boundary_trigger_frame_check.py` produces
  `outputs/distributed_boundary_trigger_frame_check.json`. It needs numpy
  and stim, runs in about 3 s, and passes all 41 checks
  (`ALL_CHECKS_PASS: true`). Input SHA-256 hashes are recorded in the JSON.

## 1. Result of the audit

1. **The record maps are correct in all four branches.**
   - Every detector (212/244/244/276) equals an independently built map.
     The inputs to that map are:
     - check operators Heisenberg-propagated back from each ancilla
       measurement to its reset;
     - B solved from T S_c T;
     - the last executed extraction LE1: the follow-up if f1 = 1, otherwise
       base-1 round 3.
   - The baseline code's JSON boundary records match that map.
   - The independent B equals the baseline code's `residual_frame_transfer` columns.
   - The baseline code's serial supports (16 syndrome and 16 flag report faults) match
     the independent B.
   - The endpoint is the code checks plus patch-local L(0) Choi rows.
2. **The exact single-fault supports all match (0 mismatches).**
   - Counts: 176 faults per branch without an op-1 follow-up, 228 with one.
   - Report faults on the LE1 syndrome and flag records.
   - Report faults in base-1 round 3 when a follow-up ran (these stay
     local).
   - X and Z data faults on all 18 qubits at five locations:
     - mid op-1 round 3;
     - before follow-up 1;
     - at the boundary;
     - after the op-2 CNOT;
     - before the endpoint.
3. **The baseline code's ideal tests cannot check these maps.**
   - Every record in the abstract branches is deterministic in the
     noiseless circuit (0 random records).
   - A DEM that builds, and 4096 ideal shots with no events, therefore
     accept any choice of deterministic records.
   - All 14 wrong-map controls pass both ideal tests but fail the fault
     supports:

   | wrong boundary map | fault mismatches f00/f01 | f10/f11 |
   |---|---|---|
   | no previous records | 34 | 88 |
   | identity instead of B | 17 | 44 |
   | flag records instead of syndrome records | 50 | 104 |
   | stale base-1 round 3 after a follow-up | – | 86 |

   The map-specific evidence in `distributed_boundary_records.py` is its
   construction together with the record-range assertion.
   - Its `compose()` reads only `M` records, and flags are `MX`, so flags
     never overwrite `last`.
   - This is correct, but the tests do not exercise it.
4. **The physical expansion is only partly covered by ideal tests.** In
   `two_operation_physical_*.stim`:

   | branch | records | random | deterministic | classically controlled ops |
   |---|---|---|---|---|
   | f00 | 1112 | 788 | 324 | 900 |
   | f01, f10 | 1288 | 916 | 372 | 1044 |
   | f11 | 1464 | 1044 | 420 | 1188 |

   Ideal sampling can expose a missing random record, but not a wrong
   deterministic one. I did not audit those boundary maps.
5. **Tooling note.** In the composed circuits, Stim fuses the preparation's
   last `CX` with operation 1's transversal `CX` into one 218-target
   instruction. Semantics are unchanged, but a tool that inserts noise at
   "the transversal CX" by exact instruction match will find only
   operation 2's.

**Structure:**
- Base rounds measure four support-disjoint groups: X checks
  (0, 5, 8, 13) and (2, 7, 10, 15), then Z checks (1, 3, 9, 11) and
  (4, 6, 12, 14). Each group gives 4 syndrome `M` records then 4 flag `MX`
  records.
- The follow-up measures (syndrome, flag) for check c at record offsets
  2c and 2c + 1.
- B is the identity except for the rows 0: {0, 8}, 2: {2, 10}, 5: {5, 13},
  7: {7, 15} and 9: {1, 9}, 11: {3, 11}, 12: {4, 12}, 14: {6, 14}.

## 2. Detector semantics per segment (verified)

| segment | syndrome detector | flag detector |
|---|---|---|
| base 1, round 1 | single record (ideal preparation) | single record |
| base, rounds 2-3 | difference with the previous round of the same operation | single record |
| follow-up (either operation) | **absolute**: single record | single record |
| base 2, round 1 | m(2,1,c) ⊕ Σ_k B[c,k] m(LE1,k) | single record |
| endpoint (evaluator only) | 16 checks + 4 L(0) Choi rows | – |

**Two consequences:**
- The op-2 follow-up detectors are absolute: relative to the ideal
  preparation, they include every uncorrected op-1 residual. This is
  consistent for full-window DEM decoding. For any **local** op-2 use,
  subtract the frame's syndrome ⟨F, S_c⟩ first, with F propagated to that
  time. Verified in 36/36 cases (check 7c): op-1 error E carried with
  F = E, plus a new op-2 fault X12.
- Every single report fault on an LE1 syndrome record fires at least one
  op-2 base detector, because no column of B is zero. Under the any-fire
  policy it therefore forces the op-2 follow-up. This is a cost to the
  trigger rate, not an error. Flag report faults never cross.

## 3. Physical correction offsets

**Rule (exact for Pauli propagation).** A known Pauli C applied physically
at location t flips exactly the detectors that an unknown data fault C at t
would flip. So off(C, t) is the support of a single-mechanism DEM of C at t
(equivalently, Stim's detecting regions at t). This was verified at the
boundary, before follow-up 1 and at mid op-1 round 3: tableau runs equal
the DEM supports in 36/36 cases each. Closed forms at the verified
locations:

| C applied | operational offsets | evaluation offsets |
|---|---|---|
| mid op-1 round 3 (after the X-check groups), f1 = 0 | round-3 detectors of the unmeasured checks ⟨C,S_c⟩; boundary detectors **B·syn_pre(C)** (already-measured part only) | ⟨TCT, W_e⟩ |
| mid op-1 round 3, f1 = 1 | same round-3 part; follow-up 1 ⟨C,S_c⟩; no boundary offset | ⟨TCT, W_e⟩ |
| before follow-up 1 | follow-up 1 ⟨C,S_c⟩; no boundary offset | ⟨TCT, W_e⟩ |
| boundary (after LE1, before the op-2 CNOT) | boundary ⟨TCT,S_c⟩ = (B syn C)_c | ⟨TCT, W_e⟩ |
| after the op-2 CNOT, before round 1 | boundary ⟨C,S_c⟩ | ⟨C, W_e⟩ |
| after op 2's last executed extraction | none | ⟨C, W_e⟩ |

- **Extra rows:** whenever follow-up 2 runs, add follow-up-2 offsets
  ⟨C′,S_c⟩, where C′ is C propagated to op 2 (C′ = TCT unless C is applied
  after the op-2 CNOT).
- **Flags:** never offset.
- **Stabilizer C:** no offset at all (16/16).
- **Logical C:** evaluation rows only (4/4), so runtime detectors can never
  see a logical frame change; it exists only in F.
- **Location matters:** the simple B·syn(C) form is wrong mid-extraction.
  The runtime must compute the offset at the actual application point.

**Controller rules for a physical correction (checked in f10 and f11,
36/36 each):**
- Runtime events: D_rt = D_raw ⊕ off_op(C, t). With these, D_rt equals the
  no-correction events exactly.
- Frame: F <- F ⊕ C. The residual after F is then zero; omitting the update
  double-corrects (nonzero in 36/36).
- Triggers and the decoder read D_rt. The raw op-2 trigger fired in 36/36
  cases where D_rt was quiet, so a raw-event trigger would put these
  trajectories in the wrong branch, e.g. f10 counted as f11.

**Consequence for simulation.** Under Pauli channels, a noiseless and
instantaneous physical correction applied by a controller that uses D_rt is
equivalent to software-frame tracking. The fixed no-correction branch
circuits and their DEM therefore remain valid; no branches are needed for C.

A physical correction adds new model content only through:
- its own gate noise and duration, which depend per shot on supp(C) and
  need per-shot injection (for example FlipSimulator masks) rather than
  fixed circuits;
- decode latency before the op-2 CNOT;
- non-Pauli noise (relaxation, leakage), where the physical state matters;
- a policy that reads raw events.

This is a structural identity checked with injected Paulis, not a noisy
validation.

## 4. Trigger, reference and frame updates for the noisy two-operation model

**Runtime state**, carried only by the controller:
- records;
- branch bits f1, f2;
- LE1 record set;
- applied corrections (C, t);
- frame F, needed only if decisions are committed at runtime;
- decoder window;
- noise-memory state (section 5).

**Per-shot controller**, using runtime inputs only:
1. **Operation 1.** Run base 1. Set t1 = OR of D_rt over the 96 base-1
   detectors (48 syndrome, 48 flag). If t1 = 1, run follow-up 1. Set LE1 to
   follow-up 1 if it ran, else base-1 round 3.
2. **Optional runtime commit** Ê: F <- F ⊕ Ê (no detector change).
   **Optional physical C:** apply it, set F <- F ⊕ C, and log (C, t).
3. **Transversal CNOT:** F <- T F T. Of the 36 single-qubit frames, 18 (X
   on patch 0, Z on patch 1) are wrong if not propagated.
4. **Operation 2.** Build the boundary detectors from LE1 through B; flags
   stay single-record. Set t2 = OR of D_rt over the 96 base-2 detectors. If
   t2 = 1, run follow-up 2 (absolute detectors; subtract ⟨F, S_c⟩ for any
   local use).
5. **Decoding.** The baseline code's deferred policy uses one full window over D_rt
   (192/224/256 operational rows) with the no-correction DEM of branch
   (f1, f2). Its output is a 20-bit prediction in endpoint coordinates,
   which becomes a frame via R, so no runtime propagation is needed. With
   runtime commits, the window must still span the boundary. The pending
   state is the unresolved detection events plus their cross-boundary
   mechanisms, not a 16-bit vector.
6. **Evaluation (offline only).** Residual = endpoint ⊕ sig_end(F_total),
   against the L(0) rows. It is never fed back.

**Recurrence is not identification (check 8).** A report flip on check 1
in op-1 round 3 gives runtime events {80, 112, 114}: its own detector plus
the op-2 round-1 detectors of checks 1 and 9. Two data-error hypotheses
give the **identical** runtime pattern:
- X0 before round 3 plus X0 at the boundary;
- X0 before round 3 plus X0·X̄0 at the boundary (X̄0 = X0 X3 X6).

Only the evaluator distinguishes them: the second leaves a logical residual
that flips Choi rows 17 and 19. A trigger or decoder may weigh these
hypotheses, but it cannot read the fault type off the pattern.

## 5. Integration notes for the baseline code

1. **Add exact fault-support assertions.**
   - Add them to `distributed_boundary_records.py`, using the 176/228-fault
     suites in `fault_suite()`, because the current ideal assertions accept
     all 14 wrong maps.
   - Repeat them after the physical expansion at the level of **parity
     sets**: every record of each LE1 syndrome parity must enter the
     referencing boundary detector.
2. **Keep the fixed no-correction circuits in the adaptive sampler.**
   - If boundary corrections are introduced, compute them from runtime
     records only, and evaluate `matches()` on D_rt.
   - D_rt equals the no-correction events whenever offsets are applied, so
     the existing rejection sampler needs no change for noiseless
     corrections.
   - Model correction noise, time and latency separately.
3. **Frames:**
   - one frame convention per record type;
   - Stim feed-forward (the physical expansion's classically controlled
     ops) needs no software frame or offsets;
   - any byproduct tracked in software must instead enter both the detectors
     and F;
   - F <- T F T at each transversal CNOT, and F <- F ⊕ C for physical C.
4. **Absolute follow-up-2 detectors:** keep them for full-window decoding.
   Subtract ⟨F, S_c⟩ in any local op-2 recovery or lookup.
5. **Evaluator only:** the endpoint, residual signatures and sampled
   faults. Logical frame errors are invisible to runtime detectors (4/4),
   so only the evaluator can score them.
6. **Noise memory.** Fresh op-2 noise draws are valid given a sufficient
   Markov state. The timed variant's independent marginal buffer phases are
   valid only where the model has no cross-boundary correlation; a shared
   quasi-static hub detuning over the gap would violate this (see
   SHARED_HUB_CORRELATION_AUDIT).
7. **Controls to keep:**
   - the four wrong maps (they must fail the fault supports);
   - a raw-event trigger with a physical correction (it must misassign
     branches);
   - an unpropagated frame (18/36 wrong);
   - the missing F <- F ⊕ C update (double correction).

## 6. Limits

- **Fixed branches only:** no stochastic trigger outcomes and no noise
  sampled. The baseline code's rejection-sampling argument (common causal prefixes) is
  not re-derived here; I checked only that its detector slices equal the
  base segments of the abstract circuits.
- **Pauli-frame equivalence** holds for Pauli channels with noiseless,
  instantaneous corrections. It does not cover correction-gate noise,
  latency, relaxation, leakage or coherent errors.
- **Physical-expansion maps** were not audited beyond counts of random and
  deterministic records. No decoder, logical rate or fault-tolerance claim
  is made.

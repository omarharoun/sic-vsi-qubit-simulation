# V2 nuclear readout and memory evidence audit (final, 30 Sep 2026)

> **Corrections, 30 Sep 2026** (from the baseline code's review; accepted and re-verified):
> 1. The model acceptances use a **macro (balanced)** conditional-error
>    criterion. The **pooled** accepted-error criterion admits 0.119 / 0.487
>    with strongly state-dependent acceptance (e.g. bright 0.064 vs dark
>    0.911). `readout_audit_model.py` now reports both. Neither is
>    experimental.
> 2. A further readout is not ground truth without calibration (section 3,
>    block A, step 4).
> 3. The 2026 reflector paper's 98.44% / 69.1% are a bright posterior given
>    a click and a bright-conditioned rejection (the baseline code's reconstruction), not
>    a symmetric measurement channel. See FABRICATION_ROUTE_AUDIT.md.

This is a bounded evidence audit for Omar's fault-tolerant logical-qubit
architecture using current fabrication techniques. The request was relayed
by the baseline code, whose folder was read only.

**No threshold or fault-tolerance claim is made from any scalar fidelity.**
Every cross-device or cross-defect combination is flagged.

Evidence classes:
- **M-src**: stated in the source;
- **M-fig**: read from a source figure;
- **INF**: my inference or model, model-dependent, not the authors' claim;
- **S**: the authors' projection or future work;
- **MISSING**: not measured in any source read.

Sources read in full (arXiv PDFs with appended supplements):

| key | paper | defect / device |
|---|---|---|
| K25 | Kuna, Hesselmeier-Hüttmann et al., arXiv:2512.20281v1 (preprint) | V2, bulk |
| H24 | Hesselmeier et al., arXiv:2401.04465v2; published as PRL 132, 180804 per K25 ref. [44] | V2, bulk |
| L24 | Lai et al., arXiv:2401.04470v1; PRL 132, 180803 per K25 ref. [45] | V2, bulk + SIL |
| S24 | Steidl et al., arXiv:2410.09021; Nat. Commun. 16, 4669 per K25 ref. [52] | V2, Schottky diode + SIL |
| F23 | Fang et al., arXiv:2311.17455v1 | **V1**, epilayer + SIL |
| B20 | Bourassa et al., arXiv:2005.07602v1 | **divacancy** |
| N19 | Nagy et al., Nat. Commun. 10, 1954 | **V1** |

Published versions were not compared with the arXiv versions.

## 1. Findings

### 1.1 What "99.99% readout in ~7 ms" (K25) means

**Established by the source:**
- p. 2 (M-src): "yields a readout fidelity of 99.99% under N = 1500 repetitive
  readout cycles. The complete readout sequence requires approximately 7 ms."
- The spin is the on-axis ²⁹Si "Si1" (Azz = -4.8 MHz, "unique for the
  k-site") in bulk, at 6 K and B = 0.196 T along c.
- Fig. 1b (M-fig): count histograms, dark ~3 and bright ~55 photons per
  readout. A log-scale inset over fitted curves is labelled F = 99.99%. A 30 s
  telegraph trace with a digitized overlay is shown alongside.

**Not specified by the source** (so it stays unspecified in our models):
- the estimator;
- acceptance or postselection, including any charge or resonance check;
- initial-state vs final-state (QND) fidelity;
- a confusion matrix;
- an uncertainty;
- how the two histograms were populated: independent preparation, or
  classification of a telegraph trace.

**Author context** (M-src):
- The abstract and conclusion claim "exceeding 99%".
- The discussion (p. 7) says "pure resonant optical readout has a low success
  rate due to fluorescence intensity". It then says N = 10-100 is "sufficient
  to bring the efficiency of the readout close to 50%, without degrading the
  heralding fidelity, which should be explored in the future work".
- The source does not connect "success rate" or "heralding fidelity" to the
  99.99% figure.

**Model-dependent tension** (INF, `readout_audit_model.py`):
- Model: Poisson counts at the Fig. 1b levels, plus one possible flip during
  the 7 ms window at the paper's own rates.
- A no-rejection initial-state assignment is limited to **0.9989** with the
  main-text rates, or 0.9982 with the supplement-equation assignment.
- Reaching 1e-4 error in this model needs two-threshold rejection at
  **acceptance 0.065 / 0.035 under the macro (balanced) criterion**, or
  0.119 / 0.487 under the pooled criterion, where per-state acceptance is
  strongly unequal. Both are model-dependent.
- Without in-readout flips the fitted peaks separate to ~1 - 1e-9, so a
  count-distribution separation metric is also compatible with 99.99%.
- This shows only that reading 99.99% as a no-rejection
  preparation-plus-measurement fidelity would conflict with the reported flip
  rates under simple assumptions. **It does not establish the authors'
  estimator, that they used heralded selection, or any measured acceptance.**

**Architecture use:** record it as "99.99% reported, estimator and acceptance
unspecified, 7 ms, bulk, on-axis site". Do not enter it as a syndrome-readout
error. Replace it with a measured outcome-resolved instrument (section 3,
block A).

### 1.2 Switching-rate reversal (K25): preserved

The statements:
- Main text p. 2: "flip rates for the bright and dark states are 0.9(2) Hz and
  0.18(2) Hz, respectively".
- Supplement p. 2 (PDF p. 11), equations: "bright -> dark: gamma_bd = 0.18 +/-
  0.02 Hz; dark -> bright: gamma_db = 0.85 +/- 0.21 Hz".
- The next supplement sentence, "~1 s in the bright state and ~5 s in the dark
  state", agrees with the main text.
- Fig. S2 labels both fits "gamma_bd": 0.18 on "State 0 -> 1 dwell times",
  0.85 on "State 1 -> 0". The error is +/-0.20 in the legend vs +/-0.21 in
  the text.

Evidence (INF, figure-based):
- The digitized Fig. S2 trace has bright occupancy 0.164 (bounds 0.03-0.30).
  The main-text assignment predicts 0.167; the supplement-equation assignment
  predicts 0.825.
- The colour mapping (orange = below threshold = state 0) points the same way.
- H24 also reports a faster-decaying bright state, but for a different spin
  and different conditions.

**Status:** unresolved by the authors; the figure evidence favours the main
text. Carry both assignments; the readout model above shows that both give
similar conclusions.

### 1.3 Other V2 readout numbers: what each one is

| number | what it is | source |
|---|---|---|
| **92%** | ML estimate from a fitted switching model, eta = 100%, but data conditioned on a charge-resonance check (CRC) and first readout R1 | H24 p. 3 |
| **99.5%** | "achievable" at eta = 10% by raising the bright threshold; a model projection | H24 p. 3 |
| **99% preparation** | dark state heralded on n = 0 plus CRC; ML on the distribution "conditioned on the state at the end of the readout" (final state) | H24 p. 3 |
| **88.05 +/- 0.14%** | raw preparation plus readout, cutoff N = 1: p(dark given bright) 0.191, p(bright given dark) 0.048; 6.24 / 0.4 photons; 1.13 ms readout, 1.24 ms including initialisation | L24 Fig. 3d |
| **98.15 +/- 0.07%** | records kept only if the **first 120 of the same 250 cycles** match the prepared state; **acceptance not reported**; the abstract calls 98.2% "deterministic" | L24 Fig. 3e |
| **99.52 / 99.50 +/- 0.09%** | dual-step, keeping only up-down / down-up joint outcomes; **success 89.77 / 89.82%**; rejected up-up outcomes attributed to nuclear flips (state-dependent) | L24 Fig. 4 |
| **99.7% in 0.2 ms** | assumes >=5x collection from nanostructures | L24 p. 4, **S** |
| **">99% (mu+3sigma)" without losing more than half the SSR events** | threshold confidence at -30 V depletion, not a confusion matrix; CRC pass rate 60.4% at -30 V vs 35% at 0 V | S24 Fig. 4, p. 6 |

For L24's dual-step result, the paper does not state whether the 120-cycle
preselection also applied. The ~2.25 ms duration is INF, from 250 cycles of
9 us (Fig. 4a).

The S24 diode result is the only V2 nuclear-readout evidence in an
electrically integrated device. It reports no numerical nuclear readout
fidelity.

### 1.4 Memory: what is and is not measured

| quantity | value | light during measurement | what it is not | source |
|---|---|---|---|---|
| nuclear Hahn T2, Si1 | 348(19) ms | not stated | coherence under link attempts | K25 p. 2 |
| nuclear Hahn T2 (diode) | 70 ms; preserved under bias | not stated | same | S24 p. 5 |
| nuclear Ramsey T2* | 7.4(4) ms (H24); 9.9 +/- 1.2 ms (L24) | dark | same | H24 p. 3; L24 p. 2 |
| nuclear T1 without readout | no decay to 1 s (H24); ">> 1 s" (L24) | dark | same | H24 supp. III; L24 p. 2 |
| Z flips **under readout** | 0.9 / 0.18 Hz (K25; see 1.2); 100 / 8 Hz (H24); 7.7e-4 per cycle (L24) | electron optically cycled | **phase** coherence | K25, H24, L24 |
| electron T1 / Hahn / DD | 22(3) s / 192(2) us (text) vs 197(2) us (fig) / 2.5(1) ms | - | - | K25 p. 2 |
| electron Hahn (diode) | 0.4 ms | - | - | S24 p. 5 |
| **nuclear X/Y coherence during repeated electron optical cycling** | **none** | - | the operating-memory channel for link attempts | **MISSING** |

Population lifetime under readout is not phase coherence, and Hahn-echo T2 in
the dark is not the operating-memory channel.

For scale only (INF, from our `run_link_protocol.py`): holding one link while
the next is generated at 1% memory error would allow 7.1e-7 dephasing per
attempt (base) to 1.2e-5 (all optics and initialisation levers). This is a
yardstick from our own link model, not a threshold.

### 1.5 Local entangling gates, by defect (not transferable between defects)

**V2:**
- CnNOTe gates from selective MW pi pulses; the pi pulse is 96.7 +/- 0.4%,
  limited by electron T2* ~0.8 us (L24).
- Nuclear initialisation by swap ~93 +/- 0.5% (L24).
- DDRF CNOT construction with 2 tau ~ 40 us. The number of pulses, the gate
  fidelity and the duration are **not reported**, and addressing only works
  for A|| > 20 kHz (K25).
- **No V2 electron-nuclear two-qubit gate, Bell-state or process fidelity was
  found in the sources read.**

**V1:**
- Spin-photon entanglement 75.7 +/- 1.5%, estimated maximum 90%, limited by
  spin flips in non-radiative decay (F23). This is not a local gate.
- Coherent coupling to single nuclear spins at ~1 kHz resolution; no gate
  fidelity found (N19).

**Divacancy:**
- Electron-²⁹Si register entangled state ~81%, from tomography and a PPT test
  (B20).
- C(+-1)NOT_n gate in 12.7 us (B20).
- Weakly coupled electron-nuclear gate fidelity up to 97(1)% at k = 6 in
  isotopically purified SiC; the method is in the SI, which I did not read.
- Electron single-qubit randomized benchmarking 99.984(1)% (B20).
- Spin-to-charge readout "over 80%" without pre- or post-selection
  (arXiv:2110.01590 abstract only).

### 1.6 Applicability to network and logical operations: flags

1. **Latency.** Readout takes 7 ms (K25), or 1.13 ms at lower fidelity
   (L24), against link attempts of ~80 us. The data memory must survive every
   readout window.
2. **Spectator disturbance.** Each readout drives 250-1500 electron optical
   cycles, the same mechanism as link attempts. Its effect on other nuclear
   memories is **unmeasured**.
3. **Rejection is state-dependent.** L24 attributes rejected up-up outcomes to
   flips, and rejection occurs after physical interaction with the data. It
   must be modelled as a trace-decreasing instrument, not as a skipped check.
   This agrees with the baseline code's `verify_missing_readout.py` limit.
4. **Ancilla vs data.** Si1 serves as the readout ancilla. Reading a data
   memory requires a mapping gate (DDRF or CnNOTe) whose fidelity is
   unreported.
5. **Site screening.** The on-axis Si1 site is specific. With natural 4.7%
   ²⁹Si abundance, about 5% of V2 per qualifying site would have it (INF).
   The number of qualifying sites is not established here, so this must be
   measured.
6. **Devices differ.** K25, H24 and L24 are bulk; S24 is a diode; no V2
   nuclear readout or memory data exist in a cavity. The fields also differ:
   0.14-0.2 T (K25, H24) and 942 G (L24).
7. **Not demonstrated in one device:** K25's 99.99% / 348 ms, S24's bias
   benefits, Lukin 2023's Purcell enhancement, L24's signed 50 us
   initialisation, and divacancy gate fidelities. Any combination of these is
   a borrowed best case.

## 2. Evidence ledger

The full ledger (32 rows) is in `outputs/nuclear_evidence_ledger.csv`, with
columns id, defect_site, quantity, value, conditions, estimator_acceptance,
source, location, class, caution. The key rows:

| id | defect | quantity | value | estimator / acceptance | source | class |
|---|---|---|---|---|---|---|
| R1 | V2 Si1 | readout fidelity | 99.99%, N = 1500, ~7 ms | unspecified | K25 p. 2, Fig. 1b | M-src |
| R3 | V2 Si1 | flip rates under readout | 0.9 / 0.18 Hz vs supp. 0.18 / 0.85 | dwell-time fits | K25 p. 2; Supp. Fig. S2 | M-src (inconsistent) |
| R4-5 | V2 Si1 | model bounds | no-rejection 0.9989 / 0.9982; 1e-4 needs 0.065 / 0.035 (macro) or 0.119 / 0.487 (pooled) acceptance | my model | readout_audit_model.py | INF |
| R7-9 | V2 | readout / preparation | 92% (eta 100%); 99.5% (eta 10%); 99% dark prep | ML switching model; CRC + R1 conditioned | H24 p. 3 | M-src (model) |
| R11 | V2 NNN Si | preparation + readout | 88.05 +/- 0.14% | counted, N = 1 cutoff | L24 Fig. 3d | M-src |
| R12 | V2 NNN Si | selected readout | 98.15 +/- 0.07% | first 120 of same 250 cycles; acceptance not reported | L24 Fig. 3e | M-src (selected) |
| R13 | V2 NNN Si | dual-step | 99.52 / 99.50% | 89.77 / 89.82% success | L24 Fig. 4 | M-src (selected) |
| R16 | V2 diode | SSR / CRC | ">99% (mu+3sigma)" at >=50% events; CRC 60.4% vs 35% | threshold confidence | S24 Fig. 4 | M-src |
| M1 | V2 Si1 | nuclear Hahn T2 | 348(19) ms | light not stated | K25 Fig. 1c | M-src |
| M5 | V2 diode | e / n Hahn T2 | 0.4 / 70 ms | - | S24 p. 5 | M-src |
| M6 | V2 | coherence under optical cycling | - | - | - | **MISSING** |
| G1 | V2 | signed electron initialisation | 99% in 50 us | method not stated | L24 p. 2 | M-src |
| G3 | V2 | DDRF CNOT | construction only | no fidelity or duration | K25 p. 3 | M-src |
| G5 | **V1** | spin-photon entanglement | 75.7 +/- 1.5% | - | F23 p. 4 | M-src |
| G7-8 | **divacancy** | e-n entanglement / gates | ~81%; 12.7 us; 97(1)% at k = 6 | QST; SI not read | B20 | M-src |
| G10 | V2 | spin-subspace initialisation | 95(1)% / 93(1)% | verified in the baseline code, not re-read by me | npj QI 2024 | M-src (via the baseline code) |

## 3. Experiment: operating-memory and readout-instrument qualification on one node

**Device.** A V2 inside the depletion zone of a Schottky diode biased at
-30 V (the S24 configuration), and later the target cavity. Everything is
measured on the **same** site.

**Screening (block 0).** Survey >= 100 V2 by ODMR and ENDOR for an on-axis
²⁹Si (Azz ~ -4.8 MHz) and at least one DDRF-addressable memory spin M
(A|| > 20 kHz). At p ~ 0.05 this gives the screening yield to about +/-2
percentage points (1 sigma).

**Block A: outcome-resolved readout instrument.**
1. Prepare R (the readout ancilla) in up or down with a preparation readout
   whose records are **disjoint** from the records being scored. L24's
   first-120-cycle selection overlaps the scored record; avoid that.
2. Read with N in {10, 30, 100, 300, 1500}.
3. For each prepared state, tabulate P(bright), P(dark), P(reject: CRC),
   P(reject: ambiguous) and the duration distribution.
4. Probe the **post-measurement state** with a further readout. That readout
   is **not ground truth** until its own calibration and correlated errors
   are characterised. Use at least three readouts (preparation, scored,
   final-state probe) plus controls, CRC and retries.
5. About 1e5 shots per state resolves 1e-4 errors to ~+/-30% (10 expected
   events). At N = 1500 that is ~25 min per state, using ~14 ms per shot for
   the preparation readout plus the scored readout; less at smaller N.

**Block B: operating-memory channel.**
1. Store M in six cardinal states.
2. Run k emulated link attempts. Each attempt uses the real Barrett-Kok timing:
   electron reset, superposition, resonant pi excitation, electron pi pulse,
   second excitation, reset. Include CRC every m attempts as planned.
3. Use k in {0, 10, 30, 100, 300, 1000, 3000}. For each k, pad with idle time
   so that **total time is fixed**. Separately, vary the time at fixed k.
4. Map M -> R (DDRF) and read R with the block-A instrument, which fixes the
   calibration.
5. Fit the Pauli transfer matrix versus (k, t). Test the falsifiable model
   C = C0 exp[-(t/T)^alpha - k kappa].
6. Separate the deterministic phase phi(k), which is correctable, from random
   dephasing.
7. Measure the spectator error on M per readout of R, i.e. per full N = 1500
   window.
8. Controls: laser detuned far off resonance; MW off; repump only.
9. Log every ionisation and CRC failure as its own branch.

**Outputs.**
- kappa_X, kappa_Y, kappa_Z per attempt, with confidence intervals;
- the envelope T(t) and alpha;
- the spectator error per readout;
- the block-A table (accepted, rejected and incorrect outcomes, with times);
- the screening yield.

These inputs replace every borrowed or speculative readout and memory entry in
the architecture models.

## 4. Handoff

- **Files:**
  - `NUCLEAR_READOUT_AUDIT.md` (this file);
  - `outputs/nuclear_evidence_ledger.csv`;
  - `readout_audit_model.py`, which produces `outputs/readout_audit_model.txt`.
- **Commands:** `cd sic_implant_anneal_sim && python readout_audit_model.py`
  (needs numpy and scipy).
- **For the baseline code:**
  - Treat R1 as unspecified. Use L24's dual-step and raw numbers as the only
    V2 outcome tables with stated acceptance: 99.5% at 89.8%, and 88.05% raw.
    They come from a different spin, device and duration than K25.
  - Carry both K25 switching-rate assignments.
  - Treat M6 as missing and rejection as state-dependent.
  - Include no gate fidelity for V2.
- **Unverified here:**
  - the B20 supplement;
  - the published PRL versions of H24 and L24;
  - the npj QI 2024 initialisation paper (verified in the baseline code, not re-read by me);
  - whether there is more than one qualifying on-axis site per V2.

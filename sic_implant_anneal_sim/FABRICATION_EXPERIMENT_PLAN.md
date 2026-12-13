# Staged fabrication and qualification plan for a V2 GHZ hub node (revision 3, 30 Sep 2026)

This plan supersedes section 4 of FABRICATION_ROUTE_AUDIT.md and plan
revision 2. The baseline code's files were read only.

The hub is a **candidate** sequential GHZ hub: electron E plus nuclei D (code
data), R0 (retained resource), R1 (reusable incoming resource) and Q
(dedicated readout). It is not a proven minimum.

**No measured V2 gate or joint-channel fidelity is claimed.** No
fault-tolerance threshold is invented. Every go/no-go rule is one of:
- (i) a quantity measured with stated precision;
- (ii) a limit **pre-registered by the architecture model** before data;
- (iii) a count with exact binomial bounds.

## 0. Changes in revision 3

| # | revision 2 | revision 3 |
|---|---|---|
| 1 | Stage 3 characterised "CNOT(n,E)" only | **both** CNOT(n,E) and CNOT(E,n), every rotation used to synthesise a reverse-direction gate, and bus reinitialisation; the bus decomposition uses both directions |
| 2 | Stage 4 used six-state tomography of D | joint-input / joint-observable design for {D, R0, R1}: a full informationally complete option and a constrained-model option; **unnormalised branch probabilities**; SPAM and temporal-correlation limits stated |
| 3 | Stage 5 repeated optics and Q only | Stage 5 repeats the **Stage 3-4 gate, spectator and joint-channel qualification** on transferred devices |
| 4 | "Steidl's 5 kGy recipe"; Fig. 4 tagged "one SIL" | Steidl reports sample A (5 kGy) and sample B (20 kGy), both 5 MeV and 600 C in Ar, with 0.21 T specified for B. **There is no single Steidl route recipe.** The baseline code found the Fig. 4 sample/emitter mapping unresolved in the published main text and dataset headers. The arXiv SM Fig. S4 caption places the DD coherence data on sample B, SIL A, and uses other sample-B SILs for other measurements (arXiv text read by me; not re-checked in the published SM). The tag is therefore downgraded: **single-SIL provenance of Fig. 4 is not established** |
| 5 | circuits and hardware mixed | mathematically verified ideal circuits (section 1a) separated from outstanding hardware measurements (section 1b) |
| 6 | Design B "gives the Pauli eigenvalues ... SPAM-robust" | only cycle-space combinations are learnable, and cut-space directions are gauge (arXiv:2206.06362, Theorem 2). Adds a compatible-channel set, stated calibration assumptions, and no claim of instrument certification |
| 7 | gate inventory without source audit | Stage 3 points to V2_GATE_IMPLEMENTATION_AUDIT.md: no native CNOT(n,E) for weak nuclei; unresolved inputs U1-U12 |

## 1. Verified mathematics versus outstanding hardware

### 1a. Mathematically verified, ideal models only (no hardware content)

These are the baseline code's local verifications unless marked.

| item | statement | status |
|---|---|---|
| bus-mediated nuclear CNOT | CNOT(A,E) CNOT(E,B) CNOT(A,E), with E initialised to 0, realises CNOT(A,B) and restores E on the full coherent input subspace; all 45 post-primitive Pauli alternatives propagated exactly | `verify_bus_gate.py` (baseline code) |
| remote CNOT, deferred frame | concurrent endpoint measurement plus software Pauli frame equals the ideal remote CNOT; all 64 combinations of Bell Pauli, outcomes and reported-outcome flips; an exact Kraus identity for the ideal circuit | `verify_remote_cnot.py` (baseline code) |
| unread check | for ZZZZ, XXXX and XZZX, discarding every check record gives D_P(rho) = (rho + P rho P)/2, not identity. Omission is harmless only for syndrome-block-diagonal states under an ideal projective check plus stochastic Pauli noise, with the check time still counted. It does not cover gate faults, coherent cross-syndrome effects, state-dependent rejection or spectator disturbance | `verify_missing_readout.py` (baseline code) |
| GHZ fusion maps | 64 receiver-side Bell-Pauli cases x 4 branches reproduce the GHZ state, each branch with probability 1/4; 32 fusion-fault cases x 4 outcomes map to unique GHZ Pauli classes | `verify_ghz_fusion.py`, `fusion_channel.py` (baseline code) |
| informationally complete count | 3 nuclei: 4³ = 64 product inputs {0, 1, +, +i} x 3³ = 27 local Pauli settings = **1728 settings per sequence**; informational completeness, not a shot budget | count re-verified by me |
| local channels are insufficient | independent Z (p = 0.01 each) vs correlated ZZ (p = 0.01): identical single-nucleus channels, but XX parity error on the ++ input of **0.0198 vs 0** | re-verified by me |
| Pauli-twirl caveat | toy finite-pulse model at g/T2e = 0.01: full and Pauli-twirled channels give the same GHZ overlap (0.9894808615) and branch probabilities (0.5 / 0.5), yet an outcome-plus-output trace distance of 0.0012468818; ideal parity coarse-graining does not remove it | `bus_pulse_model` (baseline code); a toy model, not V2 data |

These fix *what* must be measured and *why* joint observables are needed. None
is a V2 measurement.

### 1b. Outstanding hardware measurements

None of these has been measured for V2 in any photonic device.

| id | measurement | stage |
|---|---|---|
| H1 | register census and the four denominators, per cell | 0-2 |
| H2 | outcome-resolved Q readout instrument: branch probabilities, per-state acceptance and error, durations | 2 |
| H3 | CNOT(n,E) and CNOT(E,n) for each used nucleus, plus synthesis rotations and bus reinitialisation, with durations, full and twirled process estimates, and leakage | 3 |
| H4 | operating electron coherence over the actual idle gaps; D phase error versus inserted gap | 3 |
| H5 | spectator crosstalk on the other register nuclei during every primitive | 3-4 |
| H6 | joint {D, R0, R1} instrument through reset, k link attempts, fusion, Q readout and the full cycle | 4 |
| H7 | leakage and erasure branches (charge loss, electron outside the qubit subspace, rejected readouts), with the register state conditional on each | 2-4 |
| H8 | SPAM-separated estimates and temporal correlations (drift, non-Markovian composition) | 3-4 |
| H9 | bias effect on waveguide-integrated V2; a nanobeam-depleting contact | 1 |
| H10 | all of the above repeated after optical-lithography transfer | 5 |

## 2. Evidence granularity

| route | claim | granularity |
|---|---|---|
| microdisk (Lukin 2023) | Purcell 30 / 39, linewidths 54.3 / 63.4 MHz | SAME-DEVICE, **two different emitters** (A, B) in one disk |
| microdisk (Lukin 2023) | Q_L ~1.3e5, <=24% waveguide-to-fibre | device and setup level |
| diode + SIL (Steidl) | Fig. 4: e / n Hahn T2 0.4 / 70 ms, preserved under bias (DD extension in SM Fig. S4) | **SAME-SAMPLE at least.** The Fig. 4 sample mapping is unresolved in the published main text and dataset headers (baseline code). The arXiv SM Fig. S4 caption puts the DD measurements on **sample B, SIL A** ("the V2 center which is coupled to the 5 MHz nuclear spin"). For sample B, 0.21 T is specified |
| diode + SIL (Steidl) | Fig. 4: CRC and nuclear SSR at 0 / -30 V; CRC pass 60.4% vs 35% | SIL/emitter **not stated**. Other sample-B SILs (E, H) served other measurements, so single-SIL provenance of Fig. 4 is not established. SIL A hosting the read nucleus makes a shared emitter plausible, but it is not stated |
| diode + SIL (Steidl) | the read nucleus | main text: nuclear Hahn T2 70 ms; arXiv SM: "5 MHz coupled ¹³C nuclear spin", T2 63±4 ms. **Species and value discrepancy unresolved** |
| diode + SIL (Steidl) | line narrowing 170 -> 40 MHz; defect-2 at the ~14 MHz Fourier limit; Stark 0.047 GHz/(MV/m)^2 | **SAME-SAMPLE, different emitters** (Fig. 2 defect-1 at ~11.2 um, defect-2 elsewhere); not the SIL emitter |
| diode + SIL samples (Steidl SM) | 1 um angled-RIE waveguides; contact >30 um away: Stark shifts, no narrowing or stabilisation; waveguide linewidth 27.2±0.5 MHz | SAME-SAMPLE, waveguide emitters (not the SIL emitter) |
| diode + SIL (Steidl) | nuclear bath spectroscopy (H24 (PRL 132, 180804) and the separate qudit-spectroscopy paper (Hesselmeier et al., PRL 132, 090601)) | SAME-SAMPLE; emitter relation to the SIL emitter unknown |
| reflector (Krumrein 2026) | RT ODMR, PLE stability, 103.8 kcps saturation, ~125 kcps CRC | SAME-DEVICE-TYPE; **emitter identity across these measurements not stated**; Fig. 3c averages three lines |
| waveguide family (Babin 2022) | Hahn T2 0.84 ms in waveguides; two-nucleus conditional rotations | FAMILY (different sample from the reflector); T2 and nuclear control are probably SAME-EMITTER, following the text from Fig. 3e to Fig. 4 |
| register references | K25 (25 nuclei, Si1 readout, T2 values); L24 (NNN readout) | each SAME-EMITTER, bulk |

## 3. Cohorts, fixed recipes and cells (revision 2 text; Steidl notes corrected)

Nomenclature:
- Cohort **P** (a-plane) has 6 cells: {N = natural abundance, E = 0.5% ¹³C /
  0.5% ²⁹Si} x {A, B, C}.
- Cohort **Q** (c-plane) has 3 cells: {D, D0, D1}.

### Cohort P (a-plane)

- **Recipe R_P (fixed):** 5 MeV electrons, 2 kGy, then 600 C for 30 min in
  Ar. This is the only recipe demonstrated in the reflector geometry
  (Krumrein 2026 Methods).
- **Steidl is context only, not a control.**
  - It reports two recipes: sample A at 5 MeV / 5 kGy and sample B at
    5 MeV / 20 kGy, both 600 C in Ar.
  - The arXiv SM places the DD coherence data on sample B. The other Fig. 4
    panels are not assigned to a sample or SIL.
  - Neither recipe is R_P.
- **Material:** same orientation, epi process, thickness and doping target
  for both compositions.
  - If there is only one wafer per composition, the N vs E comparison is
    confounded with wafer and growth run.
  - Prefer at least 2 wafers per composition, with a bulk reference on every
    wafer (Stage 0).

**Arms**, co-fabricated on every P chip in one lithography and etch run:

| arm | device | notes |
|---|---|---|
| A | SIL + Schottky contact | route-A reference |
| B | angled-etch waveguide + Dinosaur reflector + tapered fibre, with a Schottky contact laid out to deplete the waveguide region | in the Steidl SM, a contact >30 um away gave Stark shifts but no narrowing or stabilisation; the design distance must be simulated first |
| C | arm B without a contact | electrode-processing control |

In-chip controls (not separate cells):
- **P-sham:** a resist-protected bulk region carried through the full B
  process chemistry (mask, lift-off, etch, mask strip) but not etched.
- **P-adj:** unpatterned bulk emitters next to the B devices, read with top
  confocal collection.

### Cohort Q (c-plane)

- **Recipe R_Q (fixed):** 2 MeV electrons at 1e13 cm⁻², then HSQ bonding with
  a 550 C / 2 h anneal (the Lukin 2023 flow).
- **Composition:** one only (choose after Stage 0-2 of cohort P). The
  microdisk arm is therefore not crossed with isotopes; this is a stated
  limitation.

| cell | device | separates |
|---|---|---|
| D | suspended SiCOI microdisk (Lukin flow) | - |
| D0 | matched c-plane bulk: same wafer, same irradiation, same 550 C / 2 h furnace run, no bonding, thinning or patterning | thermal history |
| D1 | bonded and thinned 450-620 nm film, unpatterned | bonding and thinning, from disk patterning |

Cohort Q cannot be compared cell by cell with cohort P, because orientation,
recipe and material all differ. Only route-level outcomes carry across.

## 4. What each comparison can establish (unchanged from revision 2)

| comparison | differs in | can establish | cannot establish | controls / design |
|---|---|---|---|---|
| **B(0 V) vs C** | electrode metal, processing and proximity | effect of electrode fabrication at zero bias | bias effect | same chip and run; matched emitter positions |
| **B(-V) vs B(0 V), same emitter** | bias only | bias effect on the same emitter (linewidth, drift, CRC, spin, register metrics) | device-to-device spread | interleaved 0 -> -V -> 0 series, repeated, to separate bias from drift and hysteresis; record the local field per emitter from its Stark shift, and compare at **matched local field**, not matched voltage |
| **A(-V) vs A(0 V)** | bias only | the same, in route A | - | the same series |
| **B vs A** | geometry, etch, collection, electrode layout | only whether route B reaches each gate relative to route A in the same cohort and run | the cause of any difference | decomposed by the next three rows |
| **P-sham vs P-adj** | process chemistry and thermal budget only | effect of the B process without geometry | geometry | same chip |
| **B vs P-adj** | geometry plus collection | combined geometry and collection effect | which one | dual collection below |
| **B tapered fibre vs B top confocal, same emitter** | collection path only | which metrics are collection-limited (count rate, readout outcome table vs time) and which are intrinsic (T2, register census, flips per excitation cycle, kappa per attempt) | geometry | report intrinsic and collection-dependent metrics separately |
| **N vs E** (same arm, recipe and run) | isotope composition, confounded with wafer | composition effect only if wafer-to-wafer spread is measured | anything, with one wafer per composition | at least 2 wafers per composition, or normalization to Stage 0 bulk references |
| **D vs D1 vs D0** | patterning / thinning and bonding / thermal history | thin-film and patterning effects at c-plane | anything about a-plane routes | one furnace run for all three |

Per-site covariates to log:
- position (distance to sidewalls, top surface and contact);
- depth;
- local field;
- charge-state history (CRC failures, repumps).

## 5. Denominators and sizing (revision 2 text; N_full now requires Stage 3 and Stage 4)

Per cell, report four separate counts with exact (Clopper-Pearson) intervals:

| count | definition |
|---|---|
| **N_cand** | V2 located in devices (PL/ODMR screening) |
| **N_opt** | optical survivors, under pre-registered optical criteria (resolved A1/A2, drift bound, CRC pass rate, count rate); values fixed before data |
| **N_Q** | Q-qualified: readout nucleus identified and outcome-resolved readout measured within architecture-supplied limits (Stage 2) |
| **N_full** | D/R0/R1/Q-qualified: passes Stage 3 gate qualification and Stage 4 joint functional qualification |

Report the conditional fractions N_opt/N_cand, N_Q/N_opt and N_full/N_Q.
**Do not** substitute isotope occupancy q = 1 - (1 - f)^m for N_Q/N_opt.
Optical selection may correlate with depth, position or charge environment,
and m (acceptable sites) is unresolved: at least 1, and at most 2 at the c/2
axial shell.

Sizing (assumes independence; to be replaced by Stage 0 estimates):

| true per-site Q rate p | P(0 hits in 100) | sites for >=95% chance of >=1 hit |
|---|---|---|
| 0.005 | 0.6057704 | 598 |
| 0.01 | 0.3660323 | 299 |
| 0.05 | 0.0059205 | 59 |

Zero-hit upper bounds (one-sided 95%): 0.029513 at 0/100; 0.00994 at 0/300;
0.00498 at 0/600.

So 100 sites cannot distinguish an E-cell Q rate of 0.5-1% from zero. Stage 2
effort per cell must be sized from the Stage 0 estimate, or the cell reports
only an upper bound.

## 6. Staged experiment

### Stage 0: material and recipe baseline (unchanged from revision 2)

Unpatterned pieces of every wafer, with R_P or R_Q applied.

**Measure:**
- V2 density;
- bulk optical-line stability;
- electron T2*, Hahn and DD at the working field (~0.14-0.2 T along c);
- register census on bulk emitters:
  - the fraction with a Si1-type axial nucleus (A_par ~ -4.8 MHz);
  - evidence for the second c/2 axial site;
  - the count of nuclei with abs(A_par) > 20 kHz.

**Go:**
- every wafer's bulk metrics fall within pre-registered tolerances of its
  cohort;
- a bulk Q-rate estimate or bound exists, enough to size Stage 2.

**No-go:** an outlier wafer is replaced, not attributed to isotope
composition.

### Stage 1: devices and optical survival (unchanged from revision 2)

All 6 P cells and 3 Q cells.

**Measure:**
- N_cand and N_opt;
- the interleaved bias series (A, B);
- B(0 V) vs C;
- P-sham and P-adj;
- dual collection in B;
- local-field calibration.

**Go (per cell):** N_opt reaches the Stage 2 sample size, and the electrode
and bias effects on optics are quantified with stated uncertainty.

**No-go:** the cell reports N_opt/N_cand with bounds and stops.

### Stage 2: Q qualification, every optically surviving site (revision 2 text; branch bookkeeping added)

**Measure:**
- register census (ENDOR/DDRF) and axial candidate identification;
- flip rates under readout;
- the outcome-resolved readout instrument:
  - preparation, scored and final-state readouts, each calibrated; none is
    treated as ground truth;
  - per-state acceptance and error;
  - CRC, rejection and ionisation branches, recorded as **unnormalised
    probabilities**;
  - duration distributions;
- electron coherence at the operating field.

**Go:** N_Q >= 1, reported as N_Q/N_opt with an interval.

**No-go:** report the upper bound, e.g. 0.029513 at 0/100.

### Stage 3: gates in both directions, operating coherence, crosstalk

On Q-qualified sites, first identify candidates for D, R0 and R1 with
single-nucleus control (as in revision 2).

**Gate inventory.** Taken from the schedule actually used:
- the bus decomposition needs CNOT(A,E) and CNOT(E,B);
- the coupling channel needs data-basis rotations.

For every used nucleus n in {D, R0, R1, Q}, characterise:
1. **CNOT(n,E):** electron flip conditioned on the nucleus.
   - In H24 the CnNOTe is two nuclear-state-selective MW pi pulses,
     ±1/2 -> ±3/2.
   - In L24, each readout cycle maps the nuclear state onto the electron
     with two CNOTs.
   - These drive more than one electron transition, so leakage out of the
     chosen electron qubit pair must be tracked.
   - Both are shown only for strongly coupled nuclei (~8-9 MHz) and only at
     population level. For weakly coupled D/R0/R1 candidates no native
     CNOT(n,E) is documented.
2. **CNOT(E,n):** nuclear rotation conditioned on the electron.
   - In K25 this is DDRF: an electron-conditional pi/2 rotation that the
     authors call an "effective CNOT". It becomes a CNOT only with added
     single-qubit corrections.
   - In BA22 these are CPMG-based conditional rotations.
   - The corrections are primitives. If the gate is synthesised instead,
     e.g. as (H_E x H_n) CNOT(n,E) (H_E x H_n), then **H_E, H_n and any
     phase corrections are primitives**. All must be characterised, along
     with the composite.
3. **Single-qubit basis rotations** used by the checks (e.g. nuclear H for Z
   checks) and electron pi/2 in the working subspace.
4. **Bus reinitialisation** between composite gates. The ideal bus model
   assumes a perfect reset; its error and duration must be measured.

**Method:**
- Gate-set tomography on (E, n), or an equivalent SPAM-separating protocol,
  reporting **full (non-twirled) process estimates**. Gate-set estimates are
  defined only up to gauge: report gauge-invariant quantities, or the gauge
  optimisation used together with the compatible-set uncertainty.
- Native constructions, required corrections and the unresolved inputs
  (U1-U12) are listed in V2_GATE_IMPLEMENTATION_AUDIT.md. In particular,
  **no native CNOT(n,E) is documented for weakly coupled nuclei**; it must
  be synthesised from DDRF plus nuclear rotations.
- If the architecture model uses Pauli channels, also run a **physically
  twirled** (randomised-compiling) variant and report both. Full and twirled
  channels can give different parity-check instruments.

**Also measure:**
- **Leakage:** population outside the electron's working two-level subspace
  (S = 3/2 has four levels), by level-resolved readout after each primitive.
  Charge loss is an erasure branch.
- **Operating electron coherence:** Ramsey or echo with the schedule's real
  idle gaps and decoupling.
- **Idle-gap sweep:** D's phase error versus the gap inserted between bus
  primitives. Electron Z dephasing between primitives reaches retained
  nuclear phase.
- **Crosstalk:** phase and population of each spectator nucleus during each
  primitive. At minimum, Ramsey on the spectators; Stage 4 gives joint data.
- **Durations** and their distributions, including every term of the serial
  bus expression T_bus (V2_GATE_IMPLEMENTATION_AUDIT.md section 4):
  T_DDRF,A, T_DDRF,B, t_H,E, the three nuclear pi/2 rotations and the gaps.
  Native DDRF blocks are timed without the electron pi/2 brackets, which are
  counted as the compiled electron Hadamards.

**Go:** every primitive channel is delivered as full and twirled estimates,
with uncertainties at the precision the architecture model pre-registers.
There is no fidelity threshold here.

### Stage 4: joint functional qualification of {D, R0, R1} (with Q as the readout path)

**Sequence elements:**
1. reset;
2. k emulated link attempts, including CRC and repump;
3. bus-mediated fusion on R0/R1;
4. Q readout, including rejected outcomes;
5. the full hub cycle.

Each is applied in the real order and timing.

**Design A, full informationally complete (ideal count):**
- 64 product inputs x 27 local Pauli settings = 1728 settings per element.
- Each local Pauli setting maps nuclei through E and Q, so it includes the
  Stage 2 readout instrument and the Stage 3 mapping gates as SPAM.
- Informational completeness assumes ideal or independently calibrated
  preparations and measurements. With SPAM errors, the reconstruction
  inherits the same gauge freedom.
- Shots per setting are sized from the target uncertainties. Informational
  completeness does not fix them.

**Design B, constrained-model validation (practical default):**
1. **Pauli-noise learning** of the twirled three-nucleus channel, by cycle
   benchmarking with randomised compiling. Its scope follows Chen et al.,
   "The learnability of Pauli noise" (arXiv:2206.06362; Nat. Commun. 14, 52):
   - Only functions in the **cycle space** of the pattern transfer graph
     can be learned independently of SPAM. **Cut-space** directions are
     gauge and unlearnable (Theorem 2, p. 6).
   - Cycles that are ideally identity on the nuclei (reset, attempts, idle)
     map every Pauli pattern to itself, so their Pauli fidelities are
     learnable (my application of Theorem 2).
   - For Clifford cycles such as the fusion CNOTs, individual Pauli
     fidelities are in general not learnable. Their IBM CNOT had 2
     unlearnable degrees of freedom (p. 1).
   - Report the learnable combinations with uncertainties, **not unique
     SPAM-independent Pauli parameters**.
2. **Targeted parity observables** that the architecture uses: XX, ZZ, XXX,
   ZZZ and the fusion/check parities, on inputs such as ++, +++ and GHZ-type
   states. These detect correlated components that local channels miss
   (Z vs ZZ: 0.0198 vs 0).
3. **Untwirled repeats** of the same sequences, to expose coherent,
   non-Pauli components and compare the full and twirled parity-check
   instruments.
4. **A pre-registered model:** correlated Pauli plus amplitude damping plus
   coherent phase terms, fitted to items 1-3 and **validated on a held-out
   random subset of the 1728 settings**.

**Compatible-channel uncertainty.**
- The deliverable is the **set** of Pauli channels consistent with the
  learned cycle-space values and with physical constraints (every Pauli
  error probability >= 0), together with its bounds. Chen et al. bound
  their two unlearnable CNOT directions this way.
- A point value for a cut-space direction requires a stated gauge-fixing
  assumption. They show that ignoring state-preparation noise to extract
  such values "yields unphysical estimates" (abstract).
- The architecture model is evaluated over the compatible set (or at its
  worst case), not at one gauge choice.

**Calibration assumptions** (stated, and tested where possible):
- Noise is Pauli after twirling, stationary and Markovian within the tested
  window (checked by the temporal-correlation tests below).
- Twirling single-qubit gates are noiseless or have gate-independent noise
  (the paper's assumption, p. 3). On nuclei, X/Y Paulis are slow RF
  rotations: ~54 us pi time for H24's SiII. That value is digitised with a
  fit-only uncertainty; it is a strong-nucleus figure and not a CNOT
  duration (see V2_GATE_IMPLEMENTATION_AUDIT.md). None is reported for weak
  nuclei.
  Compare Z-only (virtual) twirls with full twirls.
- SPAM does not depend on sequence depth.
- There is no leakage out of the modelled qubits (V2 is S = 3/2). Leakage
  and charge loss are measured separately as branches.

**Scope limit.**
- Pauli-noise learning characterises the twirled noise of unitary cycles.
- It does not certify:
  - the outcome-resolved instrument (readout, rejection, heralding
    branches);
  - the coherent components that twirling removes;
  - non-Markovian correlations.
- Design B is therefore a constrained-model validation, **not complete
  instrument certification**. Items 2-4 test specific aspects, and the
  directions they leave unconstrained are listed with the result.

**Branches.**
- Every sequence records accepted and rejected readout, CRC failure,
  ionisation, repump and electron leakage outside the qubit subspace, with
  **absolute, unnormalised probabilities**. It also records the register
  state conditional on each branch.
- The object reconstructed is a trace-decreasing instrument {E_b}, with the
  sum over b of Tr E_b(rho) equal to 1.
- Conditional channels are derived for reporting only and never replace the
  branches.

**SPAM limits.**
- Estimates are gauge-dependent. Report SPAM-separated (GST-style) estimates,
  or state explicitly that SPAM is included.
- Pauli-noise learnability follows Design B item 1: the cycle space is
  learnable, the cut space is not. Report cut-space directions as bounds over
  the compatible set, or with an explicit gauge-fixing assumption.
- Design A reads the nuclei sequentially through E and Q. Readout order and
  back-action on the unread nuclei are part of SPAM.
- The Stage 2 readout calibration carries its own uncertainty.

**Temporal-correlation limits.**
- Interleave the sequence orders.
- Compare k repeated cycles with the single-cycle channel (E_cycle^k) to test
  Markovian composition.
- Test cycle-to-cycle outcome autocorrelation.
- Log drift monitors (line position, CRC rate).
- Conclusions assume stationarity only within the tested window.

**Timings.** Record actual durations, idle gaps and the distribution of
cycle times for every element (as in revision 2).

**Go:** the joint instrument, with uncertainties, is delivered to the
architecture model. Adequacy is the model's pre-registered decision.

### Stage 5: production transfer (repeats functional qualification)

1. Re-make the retained route's photonic layer with optical lithography
   (i-line/DUV), using the same cohort material and recipe.
2. On matched sites, repeat:
   - Stage 1-2 (optics, Q);
   - **Stage 3** (both gate directions, synthesis rotations, bus reset, the
     idle-gap sweep, crosstalk);
   - **Stage 4**, at least design B with its held-out validation subset.
3. Compare with the EBL devices.

Only this counts as production evidence. The reflector's PhC feature sizes
were not extracted, so printability is unknown.

## 7. Remaining unknowns

1. Acceptable axial readout sites m: at least 1, and at most 2 at c/2. The
   second site is uncharacterised, and K25's z-sign convention is unknown.
2. **Steidl Fig. 4 mapping.**
   - The DD data are on sample B, SIL A, per the arXiv SM; confirm this in
     the published SM.
   - The SIL/emitter of the CRC and SSR panels is not stated.
   - The read nucleus's species and T2 are inconsistent: 70 ms Hahn in the
     main text vs "¹³C", 63±4 ms in the arXiv SM.
   - Steidl's surface orientation is not stated.
   - The K25 register sample composition is also unknown.
3. Emitter identity in Krumrein 2026.
4. Register, spin coherence and readout in waveguide or reflector devices at
   0.5% isotopes. Babin's family evidence used purified material.
5. A contact geometry that depletes a nanobeam.
6. Any spin or nuclear property in microdisks and c-plane films.
7. V2 bus primitives in both directions, and synthesis rotations: fidelities,
   leakage, durations. **None is measured.**
8. Operating electron coherence over the real gaps; nuclear coherence under
   optical cycling; the joint {D, R0, R1} channel and its correlations.
9. Whether V2 gate noise is close to Pauli stochastic. The twirled and full
   channels may differ.
10. Selection bias between optical survival and register configuration;
    wafer-to-wafer spread.
11. Optical-lithography transfer of any photonic layer, and of the gate and
    joint-channel quality.
12. The Krumrein supplement (not accessed by me).

# Held draft — V2 coupled electron–nuclear two-qubit simulation: Hamiltonian / pulse / noise parameter and provenance audit

Status: **DRAFT / held for review. Not a deliverable. Not a validated result.**
Author: reconstruction session, 17 Oct 2026.
Target under review: a **coupled electron–nuclear (two-qubit) gate simulation for the
V2 (k-V_Si) centre in 4H-SiC, aimed at 99.9 % average gate fidelity**.

This draft reads only the repository's own audits, source notes and frozen JSON
artifacts (listed in §8). No original project file was modified, moved or
deleted. No code was run; no fit was produced; no numeric value below is a new
result. Every value is labelled with where it came from, and the class of
evidence it is (measured / fitted / DFT-predicted / assumed / inferred /
unspecified / missing).

---

## 0. What this audit is, and the honesty rules

- **The 99.9 % average gate fidelity is a *target*, not a repository claim.**
  A targeted search of the whole workspace for `99.9%`, `average gate fidelity`
  and `two-qubit gate fidelity` returned **no match**. The closest numbers that
  exist in-repo are *other* defects or *single* pulses (§4). Nothing here
  therefore supports, refutes or validates a 99.9 % V2 electron–nuclear gate.
- **No V2 electron–nuclear two-qubit gate, Bell-state or process fidelity was
  found in any source read** (`NUCLEAR_READOUT_AUDIT.md` §1.5, G12; carried in
  the audit's own handoff "Include no gate fidelity for V2").
- **No parent-cloud reconstruction artifact is reproduced or fabricated here.**
  The earlier cloud reconstruction (`sic_takeover`, `scalable_*.py`, `.stim`)
  is absent from this checkout; nothing from it is restated as a value.
- Coherence figures are **not** coherence *during control*. Hahn/DD T2 in the
  dark is repeatedly flagged in the local audits as not the driven channel and
  is carried that way here.
- Units are as published. `µs` = microseconds; `ms`, `s` as written. Fields are
  `B` (magnetic field), `T` (tesla), `G` (gauss).

### Provenance tags used below

| tag | meaning |
|---|---|
| **MEASURED** | stated by the source as a measured result or operating value |
| **FITTED** | obtained from a fit/model in the source (estimator stated or not) |
| **DFT-PREDICTED** | from a density-functional / ab-initio calculation in a source |
| **ASSUMED** | chosen by the local architecture models; not sourced to a measurement |
| **INFERRED** | derived here from stated material, or figure digitisation |
| **UNSPECIFIED** | the source does not give the quantity |
| **MISSING** | not measured in any source read |

A machine-readable copy of every row is in `parameter_provenance.csv`.
Citations keys (K25, H24, L24, S24, F23, B20, N19, A22, …) are resolved in §7.

**Device/context caveat carried throughout:** the V2 register and gate sources
are **bulk** (K25, H24, L24) or **bulk + SIL** (L24). S24 is a **Schottky
diode**. None is a photonic cavity, and none demonstrates E + D + R0 + R1 + Q
on one device. Fields differ (≈0.2 T K25; ≈0.14 T H24; 942 G L24). H24 was
measured below 10 K. Values from different sources must not be merged into one
operating point.

---

## 1. Hamiltonian parameters (electron + nuclear)

### 1.1 Nuclear hyperfine (the dominant gate-relevant coupling)

| # | parameter | value | class | source / location |
|---|---|---|---|---|
| H1 | on-axis ²⁹Si "Si1" hyperfine, `A_zz` | **−4.8 MHz** (also written `A_par = −4811.8 kHz`), site at z ≈ +5.04 Å, "unique for the k-site" | **MEASURED** | K25 p. 2–3, Table I; `readout_architecture_branches.json` (`on_axis_29Si_hyperfine_MHz: -4.8`) |
| H2 | K25 register components with `abs(A_par) > 20 kHz` (9 nuclei) | Si1 −4811.8; Si2 545.4; Si3 −162.9; Si4 −123.0; Si12 −66.7; Si5 25.9; Si9 −25.3; C1 −21.7; Si6 20.2 **kHz** | **MEASURED** (as stated) | K25 Table I; `FABRICATION_ROUTE_AUDIT.md` §2 |
| H3 | K25 register size | 25 localized nuclei | **MEASURED** | K25 p. 2; `readout_architecture_branches.json` |
| H4 | strong-nucleus hyperfine (H24 "SiII") | `A_zz = 8.660(3) MHz` | **FITTED / spectroscopically extracted and reported** | H24v3 Table 1 (Appendix B); reported uncertainty; sample SiII ²⁹Si |
| H5 | strong-nucleus hyperfine (L24 in-plane NNN ²⁹Si) | ~8 MHz | **MEASURED** (approx., from text/Fig.) | L24 p. 3 |
| H6 | L24 readout nucleus | in-plane NNN ²⁹Si (not the on-axis Si1 class) | **MEASURED** | L24 p. 3 |
| H7 | DDRF addressing bound | works only for `abs(A_par) > 20 kHz` | **MEASURED** (operating condition) | K25 p. 3–4; `nuclear_evidence_ledger.csv` G3 |
| H8a | axial flip-flop hyperfine `A_perp (Sx Ix + Sy Iy)` | not given for the register nuclei | **UNSPECIFIED** | — |
| H8b | pseudo-secular hyperfine `A_zx Sz Ix` of off-axis register nuclei | **neglected** in the K25 DDRF construction; "further work" | **UNSPECIFIED** (U5) | K25 SM p. 13; `V2_GATE_IMPLEMENTATION_AUDIT.md` U5 |
| H9 | hyperfine conditional phase during a finite selective MW pulse | not modelled / not reported | **UNSPECIFIED** (U6) | `V2_GATE_IMPLEMENTATION_AUDIT.md` §3 check 3, U6 |
| H10 | DFT-predicted hyperfine values backing the register assignment | K25 has a DFT reference **[54]**, but it was **not read** locally | **DFT-PREDICTED (unread / unverified here)** | `FABRICATION_ROUTE_AUDIT.md` §3 ("The DFT reference [54] was not read") |
| H11 | nuclear electric quadrupole | **not applicable** to ²⁹Si and ¹³C (both `I = 1/2`); no first-order quadrupole term used | **MEASURED** (structural fact) | spin identity in K25/L24/S24 |

The nuclear Hamiltonian "depends on electron spin, including longitudinal and
transverse hyperfine terms" (`v2_physical_link_audit_20261008.json`, `K25_register`),
so a coupled electron–nuclear model needs both; only the longitudinal register
values are numerically available locally (H1–H5).

### 1.2 Electron spin Hamiltonian (g-factor, ZFS, level structure)

| # | parameter | value | class | source / location |
|---|---|---|---|---|
| E1 | electron level structure | `S = 3/2` quartet; K25 working pair `\|0⟩ = m_s −3/2`, `\|1⟩ = m_s −1/2` | **MEASURED / SPECIFIED** | K25 p. 3, SM p. 13 |
| E2 | V2 zero-field splitting `D`, `E` | `2D ≈ 70 MHz` (`D ≈ 35 MHz`) with `H = D(Sz² − 5/4)`; `E ≈ 0` (axial centre) | **MEASURED (published)** | Simin et al., PRX 6, 031014 (2016); Carter et al., PRB 92, 161202(R) (2015) also assign the 70 MHz splitting to 2D. Earlier versions of this table wrongly marked it MISSING. |
| E3 | electron g-tensor / g-factor | published (g close to 2), value and sign convention **not yet entered here** | **PUBLISHED, NOT YET RECORDED** | check Kuna et al. arXiv:2512.20281 and Simin et al. 2016 before use; `qubit_performance.py` uses +2.0023 only for the dipolar prefactor |
| E4 | operating B field | ≈0.196 T ∥ c (K25, 6 K); ≈0.14 T (H24, <10 K); 942 G near c-axis (L24, 4 K); 0.21 T (S24 sample B) | **MEASURED** | K25 p. 2; H24 p. 4; L24 p. 2 + Fig. 2b; S24 SM |
| E5 | field used by the local link model | 5 mT theoretical example is **not** the readout/register field | **ASSUMED** (explicitly not to be merged) | `v2_physical_link_audit_20261008.json` `operating_conditions` |

**Consequence for a two-qubit simulation:** `D` is published (E2), but the
g-tensor value and sign convention (E3) still have to be entered, and the
transverse hyperfine terms (H8a, H8b) are absent. Only the nuclear `A_zz`
scales (H1–H5), the level labels (E1) and `D` are available.

---

## 2. Pulse shapes, durations and calibrations

### 2.1 The documented native operations (from `V2_GATE_IMPLEMENTATION_AUDIT.md`)

| # | operation | shape / structure | duration | class | source |
|---|---|---|---|---|---|
| P1 | CNOT(E,n), weak nuclei — **DDRF** | KDD-XY train of `N` MW π pulses, `(τ-π-2τ-π-τ)^(N/2)`, RF during each `2τ`; phase step `Δφ = π + (ω0+ω1−2ω_rf)τ`; rotation `θ_N = ±N Ω_eff τ`; `θ_N = ±π/2` ⇒ CNOT up to a nuclear global phase | interpulse spacing **`2τ ≈ 40 µs`** | **MEASURED** (2τ); structure MEASURED/SM Eq. 7 | K25 p. 3, SM p. 13, Fig. 2a |
| P2 | DDRF `N`, RF strength `Ω_eff`, MW `π` time `t_π` | — | **UNSPECIFIED** (U1) | K25 gives only "RF amp. (arb.u)" axes Fig. 2e/f | K25 |
| P3 | DDRF sign `s` and nuclear phase `φ = N φ_acc` | formulae only | **UNSPECIFIED** (U2) | K25 SM p. 13 | K25 |
| P4 | native DDRF block duration | `2 N τ + N t_π` (excludes the Fig. 2a electron π/2 brackets) | **INFERRED** (N, t_π unspecified) | derived from SM sequence | `V2_GATE_IMPLEMENTATION_AUDIT.md` §4 |
| P5 | CNOT(n,E), strong nuclei — selective MW π pulses | H24 "CnNOTe": two selective MW π pulses ±1/2→±3/2; L24 MW1A/MW3A | L24 selective π **≤ 1.5 µs** (inferred bound); K25/H24 MW durations **UNSPECIFIED** | **INFERRED** (L24) / **UNSPECIFIED** | H24 p. 2; L24 p. 3, Fig. 3a |
| P6 | CNOT(E,n), strong nuclei — electron-selective RF | L24 RF4 in the "swap"; K25 Fig. 2d V2→Si1 | **UNSPECIFIED** | L24 Figs. 2c, 3a; K25 Fig. 2d |
| P7 | strong-nucleus RF π (H24 SiII, ±1/2 manifold) | Rabi period **108.4 ± 0.3 µs** ⇒ π time **≈54 µs** | **FITTED** (figure digitisation; ±0.3 µs is *fit uncertainty only*, not a systematic/calibrated bound) | H24 Fig. 3a; `outputs/h24_fig3a_rabi_fit.txt` |
| P8 | electron Hadamards in the compiled bus | `H = R_y(π/2)·Z` (virtual-Z + one MW π/2); 4 per bus | **UNSPECIFIED** | `V2_GATE_IMPLEMENTATION_AUDIT.md` §3 |
| P9 | **complete CNOT, either direction** | — | **UNSPECIFIED / not measured** (U12, G12) | all three sources |
| P10 | **complete serial bus** `T_bus` | `t_π/2,n(A,start) + 2 T_DDRF,A + T_DDRF,B + 4 t_H,E + t_π/2,n(A,end) + t_π/2,n(B,end) + Σ g_k` | **no value assigned; every term to be measured** | `V2_GATE_IMPLEMENTATION_AUDIT.md` §4 |
| P11 | pulse envelope / DRAG / shaping | none reported | **MISSING** | — |

### 2.2 Calibrations, resets, and the bus decomposition

| # | item | value / status | class | source |
|---|---|---|---|---|
| C1 | DDRF RF amplitude calibration | calibrated only in **arbitrary units** | MEASURED (relative only) | K25 Fig. 2e/f |
| C2 | bus circuit identity | `CNOT(A,E) CNOT(E,B) CNOT(A,E)` with `E=\|0⟩` = `CNOT(A,B)` and restores E (ideal) | **ASSUMED / ideal decomposition** | `V2_GATE_IMPLEMENTATION_AUDIT.md` §2 (`verify_bus_gate.py`) |
| C3 | electron reset (K25) | optical pumping + selective MW, after Si1 init | duration/fidelity **UNSPECIFIED** | K25 p. 3 |
| C4 | electron reset (L24) | +3/2 (+1/2) via A1(A2) laser + MW1A **and** MW1B, **50 µs, 99 %** (different pair; estimator unstated) | **MEASURED** | L24 p. 2 |
| C5 | electron pump (L24) | 10 µs A2 pump to ±1/2; ">98.5 %" within 1.5 µs | **MEASURED** | L24 p. 2, Fig. 3b |
| C6 | electron reset (H24) | A2 readout resets into the **±1/2 manifold** (population only; pair sign unresolved) | **MEASURED** (populations) | H24 p. 2 |
| C7 | realistic RF rotation axes + nuclear frame propagation (needed for the equatorial π/2 bus form and zero-duration virtual Z) | **not measured** (U13) | **UNSPECIFIED** | `V2_GATE_IMPLEMENTATION_AUDIT.md` U13 |
| C8 | DDRF `A_zx` neglected-term error | "further work" (U5) | **UNSPECIFIED** | K25 SM p. 13 |
| C9 | leakage out of the S=3/2 working pair | not measured (U11) | **MISSING** | `V2_GATE_IMPLEMENTATION_AUDIT.md` U11 |

**The "100 µs primitive" used in the local bus timing is an [ASSUMED] sensitivity
value** (baseline code), not supported or excluded by K25/H24/L24
(`V2_GATE_IMPLEMENTATION_AUDIT.md` §4, U14).

---

## 3. Noise and coherence data

### 3.1 Coherence / relaxation (dark, not during control)

| # | quantity | value | class | source |
|---|---|---|---|---|
| N1 | V2 electron `T1` (K25, bulk) | **22(3) s** | MEASURED | K25 p. 2 |
| N2 | V2 electron Hahn `T2` (K25) | **192(2) µs** (text) vs **197(2) µs** (figure) | MEASURED | K25 p. 2, Fig. 1c |
| N3 | V2 electron DD (`XY-16`) `T2` (K25) | **2.5(1) ms** | MEASURED | K25 p. 2 |
| N4 | V2 electron `T2*` (L24, bulk+SIL) | **~0.8 µs** | MEASURED | L24 p. 2 |
| N5 | V2 electron Hahn `T2` (S24 diode) | **0.4 ms**, preserved under −30 V bias | MEASURED (SAME-SAMPLE, SIL A, sample B) | S24 p. 5; SM Fig. S4 |
| N6 | on-axis `Si1` nuclear Hahn `T2` (K25) | **348(19) ms** | MEASURED | K25 p. 2, Fig. 1c |
| N7 | nuclear Hahn `T2` (S24 diode) | **70 ms** (main text) vs **¹³C, 63 ± 4 ms** (arXiv SM) — unresolved | MEASURED (inconsistent) | S24 p. 5; SM |
| N8 | nuclear Ramsey `T2*` | **7.4(4) ms** (H24); **9.9 ± 1.2 ms** (L24) | MEASURED | H24 p. 3; L24 p. 2 |
| N9 | nuclear `T1` without readout | no decay to 1 s (H24 SM III); "≫ 1 s" (L24) | MEASURED | H24; L24 p. 2 |
| N10 | **nuclear X/Y coherence under repeated electron optical cycling** (the operating-memory channel) | **none** | **MISSING (M6)** | `NUCLEAR_READOUT_AUDIT.md` §1.4, M6 |
| N11 | electron coherence during DDRF with RF on / over bus idle gaps | none (U7) | **MISSING** | `V2_GATE_IMPLEMENTATION_AUDIT.md` U7 |

### 3.2 Population-flip rates under readout (not phase coherence)

| # | quantity | value | class | source |
|---|---|---|---|---|
| F1 | K25 bright/dark flips under readout | **0.9(2) / 0.18(2) Hz** (main text) vs **0.18/0.85 Hz** (SM equations) — **unresolved** | MEASURED (inconsistent) | K25 p. 2; SM Fig. S2 |
| F2 | H24 flip rates | **γ0 = 8(2) Hz, γ1 = 100(10) Hz** at 15 µs, 20 nW | MEASURED | H24 p. 3 |
| F3 | L24 flip rate | **7.7 × 10⁻⁴ per cycle** | MEASURED | L24 |

### 3.3 Readout performance (the strongest "fidelity-looking" numbers)

| # | quantity | value | conditions | class | source |
|---|---|---|---|---|---|
| R1 | K25 nuclear SSR readout | **99.99 %**, N = 1500, ~7 ms | bulk, 6 K, 0.196 T∥c, on-axis Si1; **estimator & acceptance unspecified** | MEASURED (value only) | K25 p. 2, Fig. 1b |
| R2 | H24 readout | **92 %** (η = 100 %, maximum-likelihood estimate); **99.5 %** model-estimated/achievable readout fidelity at **η = 10 % success** (postselected; not deterministic 99.5 %); **99 %** dark-state preparation | bulk V2, **<10 K**, ≈0.14 T; CRC and repeated-readout protocol | FITTED / MODEL-ESTIMATED readout performance; **not gate fidelity** | H24v3 §II Results |
| R3 | L24 readout | **88.05 ± 0.14 %** raw (N = 1 cutoff) ; **98.15 ± 0.07 %** selected (first 120/250) ; **99.52 / 99.50 %** dual-step at **89.77 / 89.82 %** success | bulk + SIL, 4 K, 942 G; 1.13 ms readout, 1.24 ms incl. init | MEASURED (selected) | L24 Figs. 3d–4 |
| R4 | S24 diode SSR/CRC | "**>99 % (µ+3σ)**" at ≥50 % events; CRC pass **60.4 % (−30 V)** vs **35 % (0 V)** | Schottky diode, natural abundance | MEASURED (threshold confidence, not a confusion matrix) | S24 p. 6, Fig. 4 |

None of R1–R4 is a **gate** fidelity, and none is a symmetric measurement channel
(`readout_assumption_provenance.json`; `readout_instrument_compatibility.json`).

---

## 4. Closest proxy gate fidelities — and why none validates 99.9 %

| # | number | what it actually is | defect / scope | source |
|---|---|---|---|---|
| X1 | **97(1) % at k = 6** | weakly coupled **electron–nuclear gate** fidelity | **divacancy**, isotopically purified SiC; method in SI (not read) | B20 (via `NUCLEAR_READOUT_AUDIT.md` §1.5, G8) |
| X2 | **12.7 µs** | C(±1)NOT_n gate duration | **divacancy** | B20 |
| X3 | **99.984(1) %** | **single-qubit** electron randomized benchmarking | **divacancy** | B20 |
| X4 | **96.7 ± 0.4 %** | a **single** selective MW π pulse, not a CNOT | **V2** (inferred: limited by electron `T2*` ~0.8 µs) | L24 p. 2 |
| X5 | **~93 ± 0.5 %** | nuclear **initialisation** by swap (ODMR peak disappearance) | **V2** | L24 p. 2 |
| X6 | **75.7 ± 1.5 %** (est. max 90 %) | spin–photon **entanglement**, not a local gate | **V1** | F23 p. 4 |
| X7 | **99 % in 50 µs** | signed electron initialisation | **V2** | L24 p. 2 |

**Interpretation.** The nearest *electron–nuclear two-qubit gate* fidelity in the
read sources is **97(1) %** — and it is a **divacancy**, not V2 (X1). For V2 the
only gate-adjacent numbers are a **single pulse** (X4) and preparation/readout
(R1–R4). Therefore a **99.9 % V2 electron–nuclear average gate fidelity is
currently unassessable from local evidence**, and must not be reported as
met or modelled as validated.

---

## 5. Values that are *assigned* by the local architecture models (not measured)

These are the parameters a V2 two-qubit simulation would currently be driven by.
They are explicitly labelled **not jointly qualified** in the repository
(`DRAFT_reconstruction_survey_and_proposals.md` §7; `two_cell_requirements_20261008.json`).

| # | assigned value | where | class |
|---|---|---|---|
| A1 | `nuclear_T2_s = 10`, `buffer_T2_s = 1`, `link_rate = 300 Hz` | `explicit_cnot_timed_branch_validation.json`; `scalable_complete_timed.json` | **ASSUMED** |
| A2 | optical error `1e-4`, `100 µs` CZ gate, `1 ms` readout | `DRAFT_reconstruction_survey_and_proposals.md` §7 | **ASSUMED** |
| A3 | electron readout `1 ms`, report flip probability `1e-4` ("assigned pair, not validated together on a same-device instrument") | `readout_assumption_provenance.json` | **ASSUMED** |
| A4 | spectator phase budget `0.01` at 95 % attempt quantile ("illustrative design budget, not fault tolerance") | `two_cell_requirements_20261008.json` | **ASSUMED** |
| A5 | H24-readout switching rates used as an instrument: `{dark 8, 2}` / `{bright 100, 10}` Hz, acceptance pairs `[[0.92, 1.0], [0.995, 0.1]]` | `readout_instrument_compatibility.json` | **ASSUMED** (source-specific, not a V2 gate) |
| A6 | bus "100 µs primitive" duration | `V2_GATE_IMPLEMENTATION_AUDIT.md` §4 | **ASSUMED** |
| A7 | Pauli/Markovian layer-lumped gate noise, no leakage, no coherent error | several `scalable_*`/`*_timed*` JSON scopes | **ASSUMED** |

---

## 6. Missing inputs (what a source-backed 99.9 % model would still need)

Consolidated from `V2_GATE_IMPLEMENTATION_AUDIT.md` (U1–U14),
`FABRICATION_EXPERIMENT_PLAN.md` §1b (H1–H10) and the readout audit (M6).

**Hamiltonian**
1. Electron ZFS `D`, `E`, g-tensor, and the full (transverse) hyperfine tensor `A_zx`/`A_perp` for V2 — none local (E2, E3, U5).
2. The DFT reference [54] behind K25's register assignment — unread (H10).
3. Whether the second c/2 axial Si site (crystallographic upper bound m = 2) qualifies — unknown (`FABRICATION_ROUTE_AUDIT.md` §3).

**Pulses / calibrations**
4. DDRF `N`, `Ω_eff`, and duration per D/R0/R1 nucleus (U1).
5. DDRF sign `s` and nuclear phase `φ = N φ_acc` (U2).
6. Weak-nucleus rotation durations `H_n`, `R_x(−sπ/2)`, `R_x(−sπ)` (U3).
7. MW π/π/2 durations and KDD pulse shape in the working pair (U4).
8. Calibrated RF rotation axes + nuclear frame propagation / virtual-Z support (U13).
9. Pulse envelope/shaping (P11, MISSING).

**Gates**
10. Process fidelity of any complete CNOT, either direction (U12, MISSING).
11. Conditional phase during selective MW pulses (U6).
12. Leakage out of the S = 3/2 pair (U11).
13. All serial-bus terms `T_DDRF,A`, `T_DDRF,B`, `t_H,E`, the three `t_π/2,n`, and the gaps `g_k` (U14).

**Noise / memory / crosstalk**
14. Nuclear X/Y coherence under repeated electron optical cycling — the operating-memory channel (M6, MISSING).
15. Electron coherence during DDRF and over bus idle gaps (U7).
16. Spectator crosstalk under DDRF (U9); Q-state requirement during DDRF (U10).
17. Electron-reset duration, fidelity, and effect on D/R0/R1 (U8).
18. Whether V2 gate noise is close to Pauli stochastic (twirled vs full) — untested.

---

## 7. Sources (exact identifiers)

ArXiv records checked on 17 Oct 2026. The current/latest arXiv versions are
listed explicitly below. Numerical H24 claims in this draft were checked
against current v3, including Table 1 (Appendix B) and experiment conditions;
the earlier local-audit `v2` citation is corrected. H24's journal reference is
listed, but the published journal text was not separately compared against
arXiv v3. L24 has only v1 on arXiv.

| key | citation | note |
|---|---|---|
| K25 | Kuna, Hesselmeier-Hüttmann et al., [**arXiv:2512.20281v1**](https://arxiv.org/abs/2512.20281) (current/latest version) | V2 register/readout; main text + SM read |
| H24 | Hesselmeier et al., [**arXiv:2401.04465v3**](https://arxiv.org/abs/2401.04465) (current/latest version); **Phys. Rev. Lett. 132, 180804 (2024)** | V2 bulk; current arXiv v3 main text + appendices read; published journal text not independently compared |
| L24 | Lai et al., [**arXiv:2401.04470v1**](https://arxiv.org/abs/2401.04470) (current/latest version); **Phys. Rev. Lett. 132, 180803 (2024)**, DOI [10.1103/PhysRevLett.132.180803](https://doi.org/10.1103/PhysRevLett.132.180803) | V2 bulk + SIL |
| S24 | Steidl et al., **arXiv:2410.09021**; **Nature Communications 16, 4669** | V2 Schottky diode + SIL |
| F23 | Fang et al., **arXiv:2311.17455v1**; **Phys. Rev. Lett. 132, 160801** | **V1** — not V2 |
| B20 | Bourassa et al., **arXiv:2005.07602v1** | **divacancy** — not V2 |
| N19 | Nagy et al., **Nature Communications 10, 1954 (2019)**, DOI **10.1038/s41467-019-09873-9** | **V1** — not V2 |
| A22 | **arXiv:2110.01590**; **Sci. Adv. 8, eabm5912** | **divacancy** spin-to-charge readout (abstract only) |
| — | Hesselmeier et al., "Measuring nuclear spin qubits by qudit-enhanced spectroscopy in Silicon Carbide", [**arXiv:2310.15557v1**](https://arxiv.org/abs/2310.15557), **Phys. Rev. Lett. 132, 090601 (2024)**, DOI [10.1103/PhysRevLett.132.090601](https://doi.org/10.1103/PhysRevLett.132.090601) | V2 hyperfine spectroscopy; arXiv has only v1; extracted hyperfine components/DFT-assisted shell assignment, not a gate benchmark |
| — | Krumrein et al., **npj Nanophotonics (2026)**, DOI **10.1038/s44310-026-00118-4** | V2 a-plane reflector; supplement not accessed |
| — | Lukin et al., **Phys. Rev. X 13, 011005 (2023)**, DOI **10.1103/PhysRevX.13.011005** | V2 microdisk (optics) |
| — | Lukin et al., **npj Quantum Information 6, 80 (2020)**, DOI **10.1038/s41534-020-00310-0** | Stark; static value is **V1** |
| — | Babin et al., **arXiv:2109.04737**; **Nature Materials 21, 67 (2022)**, DOI **10.1038/s41563-021-01148-3** | a-plane waveguide family |
| — | Chen et al., **arXiv:2206.06362**; *Nat. Commun.* **14**, 52 | Pauli-noise learnability (method) |
| — | Barrett & Kok, **Phys. Rev. A 71, 060310(R) (2005)** | BK protocol (not read in full locally) |
| — | Metz & Barrett, **Phys. Rev. A 77, 042323 (2008)**; **arXiv:0709.3285** | phase/timing requirement |
| — | Ruehl et al., *Nano Lett.*, DOI **10.1021/acs.nanolett.9b04419** | V1 Stark (abstract only) |
| — | Heiler et al., **npj Quantum Materials 9, 34 (2024)**, DOI **10.1038/s41535-024-00644-4** | V2 membrane spectral stability |
| — | Nickerson, Fitzsimons, Benjamin, **Phys. Rev. X 4, 041041 (2014)**, DOI **10.1103/PhysRevX.4.041041** | distributed threshold (protocol-specific; not a node label) |

---

## 8. Local files read (originals untouched), and non-claims

Read (read-only) from this checkout:

- `sic_implant_anneal_sim/V2_GATE_IMPLEMENTATION_AUDIT.md` — gate directions, durations, U1–U14.
- `sic_implant_anneal_sim/NUCLEAR_READOUT_AUDIT.md` — readout/memory, M1–M6, G1–G12.
- `sic_implant_anneal_sim/FABRICATION_ROUTE_AUDIT.md` — register, DFT [54] unread, coexistence.
- `sic_implant_anneal_sim/FABRICATION_EXPERIMENT_PLAN.md` — H1–H10, evidence granularity.
- `sic_implant_anneal_sim/sources.md` — citations/provenance anchors.
- `sic_implant_anneal_sim/outputs/nuclear_evidence_ledger.csv` — evidence rows + classes.
- `thesis_validated_results/data/readout_architecture_branches.json` — `A_zz = −4.8 MHz`, readout values.
- `thesis_validated_results/data/v2_physical_link_audit_20261008.json` — V2 Hamiltonian/operating-field caveats.
- `thesis_validated_results/data/readout_assumption_provenance.json` — assigned readout pair.
- `thesis_validated_results/data/readout_instrument_compatibility.json` — switching rates, compat.
- `thesis_validated_results/data/two_cell_requirements_20261008.json` — design budgets.
- `thesis_validated_results/data/explicit_cnot_timed_branch_validation.json`, `scalable_complete_timed.json` — assigned `T2`/rate.
- `reconstruction_draft_2026-10-17/DRAFT_reconstruction_survey_and_proposals.md`, `DRAFT_simulation_additions_proposal.md` — prior draft, assigned baseline.

**Explicit non-claims.**
- This draft does **not** validate, disprove or simulate a 99.9 % average gate
  fidelity for V2. No average gate fidelity is computed anywhere.
- No electron–nuclear two-qubit gate fidelity for V2 exists in the sources read.
- No fit, no digitised curve (except where the source's own digitisation is
  cited as FITTED), no confidence interval, and no calibrated modulation
  parameter is created here.
- The absent parent-cloud reconstruction artifacts are neither reproduced nor
  invented.
- Nothing here establishes fault tolerance, a threshold, logical-qubit counts,
  distance suppression, a hardware operating point, or fabrication yield.
- Values from different devices/fields are **not** merged into one operating point.

*Held for owner review. Written to a new subdirectory only; no existing project
file was modified, and no configuration or credential was changed.*

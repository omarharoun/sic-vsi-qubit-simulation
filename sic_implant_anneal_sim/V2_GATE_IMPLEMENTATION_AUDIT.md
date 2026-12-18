# V2 gate implementation audit: CNOT(n,E) and CNOT(E,n) (30 Sep 2026)

## Scope

**Question:** do published V2 (k-V_Si, 4H-SiC) electron-nuclear controls
support both gate directions used by the electron-bus circuit, and what is
their operational timing?

**Sources:**
- K25 = arXiv:2512.20281v1, main text plus SM;
- H24 = arXiv:2401.04465v2, main text plus appendices;
- L24 = arXiv:2401.04470v1, main text.

Page numbers are PDF pages of these arXiv files. The sic_takeover files
were read only.

**Tags:**

| tag | meaning |
|---|---|
| MEASURED | stated by the source as a result or operating parameter |
| INFERRED | my derivation, bound or figure digitisation from stated material |
| UNSPECIFIED | not given |
| MISSING | not measured in any of the three sources |

No gate fidelity is invented, and Hahn T2 is not used as coherence during
control.

## 1. Answer

**Weakly coupled register nuclei.** This is the class needed for D, R0 and R1
(K25's DDRF-addressed Si3, Si4, Si12, C1 ...).
- **CNOT(E,n):** a native operation exists, the **DDRF electron-conditional
  ±pi/2 rotation**. The authors call it an "effective CNOT" (K25 p.3,
  Fig. 2e). Only its RF amplitude is calibrated, in arbitrary units. Its
  duration, sign convention, phase correction and fidelity are not reported.
- **CNOT(n,E):** **no native implementation is documented.** It must be
  synthesised with nuclear basis rotations (section 3). No source
  demonstrates it.

**Strongly coupled nuclei.** This is the Q class: K25 Si1, A_zz = -4.8 MHz;
L24 NNN 29Si, ~8 MHz; H24 SiII, A_zz = 8.660(3) MHz.
- Both directions appear, but only as **population-level operations inside
  initialisation and readout**:
  - CNOT(n,E) as nuclear-selective MW pi pulses (H24 CnNOTe; L24 MW1A/MW3A);
  - CNOT(E,n) as an electron-selective RF pulse (L24 RF4 in the "swap";
    K25 Fig. 2d V2 -> Si1).
- None is characterised as a phase-preserving gate with the electron in
  superposition.

**For the bus:**
- CNOT(A,E) is used twice per nuclear CNOT. For weak nuclei it therefore has
  no documented native form.
- A DDRF-only schedule is mathematically valid (section 3, verified).
- **No duration or fidelity is reported for a complete CNOT in either
  direction.**
- The baseline code's 100 us primitive duration remains a sensitivity assumption.

## 2. Circuit requirement (baseline code, `verify_bus_gate.py`; ideal identity)

CNOT(A,E) CNOT(E,B) CNOT(A,E), with E = |0>, equals CNOT(A,B) and restores E.
It uses CNOT(n,E) twice and CNOT(E,n) once. E must be one two-level pair of
the S = 3/2 quartet: K25 uses |0> = ms -3/2 and |1> = ms -1/2 (p.3; SM p.13).

## 3. Native operations, and corrections to our CNOT

### Documented native operations

| direction | nucleus class | native operation (location) | encoding / condition |
|---|---|---|---|
| CNOT(E,n) | weak | **DDRF** (K25 p.3; SM p.13; Fig. 2a): KDD-XY train of N MW pi pulses, (tau - pi - 2tau - pi - tau)^(N/2), RF during each 2tau, RF phase step delta-phi = pi + (omega0 + omega1 - 2 omega_rf) tau (SM Eq. 7). Rotation angle theta_N = ±N Omega_eff tau, sign "conditioned on the initial electron state". theta_N = ±pi/2 gives "a CNOT gate up to a global phase of the nuclear spin" (SM p.13) | pair ms -3/2/-1/2 (or +3/2/+1/2); electron prepared in -3/2 **after** Si1 initialisation (p.3); requires Omega << Delta_1; A_zx neglected, with an optimised gate called "further work" (SM p.13) |
| CNOT(E,n) | strong | L24 RF4 in the swap (Fig. 2c, p.3); K25 Fig. 2d V2 -> Si1 before SSR (implementation not described) | electron in a population eigenstate (initialisation, readout mapping) |
| CNOT(n,E) | strong | H24 CnNOTe: "two selective microwave pi-pulses ±1/2 -> ±3/2 conditional to the same nuclear spin state" (p.2). L24: "two CNOT operations (MW1A and MW3A pi-pulse)" per readout cycle (p.3) and MW3A in the swap (Fig. 2c). K25 Si1 SSR "analogous to" ref. [44] (p.2) | H24 manifold encoding \|0> = \|±1/2>, \|1> = \|±3/2> (p.2): two pulses because E is a ±1/2 mixture |
| CNOT(n,E) | weak | **none** | - |

### Corrections, verified on ideal models by `gate_synthesis_check.py`

All deviations are <= 8e-16 (`outputs/gate_synthesis_check.txt`).

Scope of these checks: they verify circuit identities between ideal gates.
U_DDRF is defined in the check as Rz(phi) times a conditional Rx, so undoing
it with Rz(-phi) is partly true by construction. The checks do not simulate
the physical DDRF propagator (different nuclear frequencies omega0 and omega1
in the two electron states, A_zz tau phases, the neglected A_zx term), so
they show the correction formulas are algebraically consistent, not that the
physical pulse sequence realises them.

1. **CX(E,n) from DDRF:**
   CX(E,n) = (S_E^(-s) x Rx(-s pi/2)_n) Rz(-phi)_n U_DDRF.
   - s = ±1 is the unreported sign convention.
   - phi = N phi_acc is the nuclear phase, which K25 says can be cancelled
     by choosing tau = n pi / omega_eff (SM p.13).
   - S_E^(-s) is a virtual Z (MW phase frame).
   - Rz(-phi) is a virtual Z (RF phase frame), applied before any
     non-commuting operation on that nucleus.
   - **Rx(-s pi/2)_n is a physical nuclear rotation.**
2. **CX(n,E) = (H_E x H_n) CX(E,n) (H_E x H_n).** This needs two physical
   nuclear Hadamards per use.
3. **Strong nuclei, selective MW pulse U_sel = |d><d| x I + |u><u| x (-iX):**
   CX(n,E) = (S_n x I) U_sel.
   - Not modelled: the hyperfine-induced conditional phase accumulated during
     a finite pulse. With A = 4.8-8.7 MHz it is large and must be calibrated
     or echoed. No source reports it, because readout needs only
     populations.
4. **DDRF-only bus schedule (verified).** The baseline code independently verified this
   schedule on the full electron-zero input isometry for both signs; my
   check 4b agrees (<= 6.3e-16). Time order:
   1. H_A;
   2. [H_E, DDRF_A, frame_A, S_E^-s, H_E];
   3. [DDRF_B, frame_B, S_E^-s];
   4. [H_E, DDRF_A, frame_A, S_E^-s, H_E], after which E is back in |0>
      (residual weight <= 2.3e-16);
   5. Rx(-s pi) then H_A on A, and Rx(-s pi/2) on B.

   Totals: 3 DDRF blocks, 4 electron Hadamards, **3 physical nuclear
   rotation events**, and 6 virtual Z updates (3 S_E^-s, 3 nuclear frames).
   - **Equatorial form** (checks 5-6, <= 4.5e-16). The baseline code's identities are
     H = Ry(pi/2) Z and H Rx(-s pi) = i s Ry(-pi/2). With them, the three
     events become three equatorial pi/2 rotations:
     - Ry(pi/2)_A, after a start Z_A frame update;
     - Ry(-pi/2)_A at the end;
     - Rx(-s pi/2)_B at the end.
   - **Condition:** the equatorial form holds **only if** calibrated RF
     rotation axes and nuclear frame propagation (zero-duration virtual Z)
     are supported. K25, H24 and L24 do not measure whether such pulses are
     available, or their duration.
   - Every physical nuclear rotation falls while E = |0>. An RF drive with
     the electron in a known eigenstate could therefore serve, as in K25's
     Fig. 2d "Rabi" block (INFERRED). Rotations that are unconditional while
     E is entangled are not needed.

## 4. Durations

| quantity | value | status and location |
|---|---|---|
| DDRF interpulse spacing 2tau | ~40 us ("matches the Larmor frequency of the silicon spin bath") | MEASURED, K25 p.3 |
| DDRF pulse count N, RF strength Omega | not given; the Fig. 2e/f axes are "RF amp. (arb.u)" | UNSPECIFIED, K25 |
| native DDRF block duration | 2N tau + N t_pi: the SM p.13 sequence (tau - pi - 2tau - pi - tau)^(N/2), with RF in every delay (Fig. 2a RF segments phi_0 ... phi_(n-1), including the end half-delays). **Excludes the Fig. 2a electron pi/2 pulses** (see "Electron pulses inside a native block") | INFERRED structure; N, t_pi UNSPECIFIED |
| loose sequence bound | N = 2 gives 4tau ~ 80 us of free evolution. This is a mathematical bound from the generic sequence formula only, **not an experimentally admissible KDD-XY implementation**: KDD-XY is built from composite multi-pulse phase units, and K25 does not report its N | INFERRED; not a timing assignment |
| KDD / MW pi and pi/2 durations | not given | UNSPECIFIED, K25, H24 |
| L24 selective MW pi (MW1A/MW3A) | <= 1.5 us each, **if** the 4.5 us cycle holds only 2 pi pulses + 1.5 us A2 | INFERRED bound, L24 Fig. 3a, p.3 |
| L24 MW3A pi-pulse "fidelity" | 96.7±0.4%, "limited by the short T2* ... (~0.8 us)"; estimator not stated; a single pulse, not a CNOT | MEASURED, L24 p.2 |
| L24 RF4 duration | not given | UNSPECIFIED, L24 Figs. 2c, 3a |
| strong-nucleus RF pi (H24 SiII, ms = ±1/2 manifold) | ~54 us (period 108.4±0.3 us). The ±0.3 us is the **least-squares fit uncertainty only**: it is not a calibrated systematic timing precision, and it excludes digitisation and time-axis systematics. The value is a strong-nucleus RF pi time, not a weak-nucleus rotation and **not a complete CNOT duration** | INFERRED by digitisation, H24 Fig. 3a (`outputs/h24_fig3a_rabi_fit.txt`) |
| weak-nucleus unconditional rotation (H_n, Rx corrections) | not given (K25 Fig. 2f: Si4 Rabi vs RF amplitude, arb. u.) | UNSPECIFIED |
| complete CNOT, either direction | not given | UNSPECIFIED, all three sources |
| complete bus, serial (section 3 schedule) | expression T_bus below; no value assigned | every term to be measured |

**The 100 us primitive** is still only a sensitivity assumption; the sources
neither support nor exclude it. Comparing it with the loose 80 us sequence
bound does not constrain MW-pulse or correction durations, because N = 2 is
not an admissible KDD-XY implementation and K25's N is not reported.

### Electron pulses inside a native block

- **The SM defines the conditional rotation with pi pulses and RF only.** The
  p.13 sequence contains only the N pi pulses with RF:
  (tau - pi - 2tau - pi - tau)^(N/2).
- **The Fig. 2a pi/2 pulses prepare and analyse electron coherence.** The
  "DDRF gate" drawn in Fig. 2a brackets the train with electron pi/2_x ...
  pi/2_y:
  - the spectra are read by "a phase sweep of the last microwave pi/2 pulse
    in DDRF sequence" (p.3);
  - Fig. 2d places the same brackets inside its Initialize and Read blocks.
- **In the compiled bus, the four electron Hadamards take this role.** There
  are two around each DDRF_A and none around DDRF_B. Each is one MW pi/2
  about y plus a virtual Z (H = Ry(pi/2) Z).
- Counting the Fig. 2a pi/2 pulses inside each native block **as well as**
  the four Hadamards would double-count them. The native block is therefore
  counted without them.

### Serial bus duration (every term measured-to-be; no values assigned)

    T_bus = t_pi/2,n(A,start) + 2 T_DDRF,A + T_DDRF,B + 4 t_H,E
            + t_pi/2,n(A,end) + t_pi/2,n(B,end) + sum_k g_k

**Terms:**

| term | meaning |
|---|---|
| T_DDRF,X | native block on nucleus X, structure 2 N_X tau_X + N_X t_pi,E |
| t_H,E | one electron Hadamard (one MW pi/2) |
| t_pi/2,n | the three equatorial nuclear pi/2 rotations, each with E = \|0> |
| g_k | inter-operation gaps |

**Accounting rules:**
- The gaps g_k must be recorded, not set to zero. Electron exposure between
  bus primitives reaches retained nuclear phase (baseline code).
- The virtual Z updates (start Z_A, 3 nuclear frames, 3 S_E^-s) add zero
  time only if frame propagation is supported. Otherwise their physical
  durations add.
- E reset, link attempts and readout are excluded; the ideal bus restores E.
- The two end rotations act on different nuclei and might run in parallel,
  but this expression does not assume it.

## 5. Electron reset requirements

- **When a reset is needed.** The ideal bus returns E to |0> (verified), so a
  reset is required only at initialisation, after operations that leave E
  unknown (link attempts, readout), or for error management.
- **Sufficient reset:** E in the pure |0> of one selected pair, e.g. ms -3/2
  of K25's -3/2/-1/2 pair.
- **Unresolved sign gauge (possible alternative).** A reset that leaves the
  pair sign unresolved (e.g. into the ±1/2 manifold) is acceptable only if
  the **complete logical instrument** of the bus is independent of that
  sign. "Complete" means populations and phases in every branch, including:
  - DDRF sign conventions;
  - hyperfine phases;
  - frame updates and pulse phases.

  It would also require every electron operation to act on both pairs with
  matched phases (INFERRED).
  - H24's population mapping (the two-tone CnNOTe) does **not** establish
    this. Sign-conditioned phases can preserve a truth table while dephasing
    superpositions.
  - Check 7: U_± = (diag(1, e^(±i phi))_n x I) CNOT(n,E) have identical
    truth tables, yet an equal mixture over the sign multiplies the n-E
    coherence by |cos phi|, which is 0 at phi = pi/2.
- **Documented resets:**
  - K25: -3/2 "via optical pumping and selective microwave driving [58]",
    after Si1 initialisation (p.3). Duration and fidelity UNSPECIFIED.
  - L24: +3/2 (+1/2) with A1 (A2) laser plus MW1A **and** MW1B, "for 50 us
    with 99 % fidelity" (p.2). This is MEASURED, for a different pair, with
    the estimator unstated. Using both hyperfine tones makes it independent
    of the nuclear state (INFERRED).
  - H24: the A2 readout pulse resets E only into the ±1/2 **manifold**
    (p.2). The pair sign is left unresolved, so it is usable only under the
    sign-gauge condition above, or after a further step that selects one
    pair (INFERRED).
  - L24: a 10 us A2 pump to ±1/2 (p.2); pumping ">98.5 %" within 1.5 us
    (Fig. 3b).
- **Q-state constraint (INFERRED).** K25 initialises Si1 before electron
  preparation and DDRF. Selective MW pulses split by A(Si1) = 4.8 MHz imply
  that Q must be in a known Z state during E preparation and DDRF, unless
  broadband or two-tone pulses are used; neither is tested.
- **Effect of a reset on D/R0/R1 coherence: MISSING.** Only readout-nucleus
  flip rates exist:
  - K25: 0.9(2) / 0.18(2) Hz, with the state assignment differing between
    main text and SM (see NUCLEAR_READOUT_AUDIT.md);
  - H24: gamma_0 = 8(2) Hz and gamma_1 = 100(10) Hz at t_l = 15 us, 20 nW
    (p.3).

## 6. Not to be substituted

**Coherence figures that are not coherence during control.** No source
measures coherence while RF, MW or optical reset is running:
- electron Hahn T2 192(2) us and XY-16 T2 2.5 ms (K25 p.2);
- electron T2* ~0.8 us (L24 p.2);
- nuclear T2* 7.4(4) ms (H24 p.3) and 9.9±1.2 ms (L24 p.2);
- Si1 Hahn T2 348(19) ms (K25 p.2).

**Figures that are not gate fidelities:**
- K25 Fig. 2e is an amplitude calibration.
- L24 96.7% is a single pulse.
- L24 nuclear initialisation ~93±0.5% comes from ODMR peak disappearance
  (p.2).

**Figures that are not timing assignments:**
- The digitised H24 pi time: its ±0.3 us is fit-only.
- The loose N = 2, 80 us sequence bound.

**Different operating context:**
- H24 and L24 are bulk or SIL measurements at 0.14 T (H24 p.4) and 942 G
  (L24 Fig. 2b); K25 is at ~0.2 T.
- None is in a photonic device.

## 7. Unresolved inputs

| id | input needed by the bus model | best documented information | status | Stage 3 measurement |
|---|---|---|---|---|
| U1 | DDRF N, Omega and duration for a pi/2 conditional rotation on each D/R0/R1 nucleus | 2tau ~40 us (K25 p.3) | UNSPECIFIED | calibrate N, Omega per nucleus; record duration |
| U2 | sign s and nuclear phase phi = N phi_acc | formulae only (K25 SM p.13) | UNSPECIFIED | Ramsey-type phase calibration |
| U3 | durations of weak-nucleus rotations (H_n, Rx(-s pi/2), Rx(-s pi)) | amplitude-swept Rabi only (K25 Fig. 2f) | UNSPECIFIED | nuclear Rabi vs time at fixed power |
| U4 | MW pi, pi/2 durations and the KDD pulse shape in the working pair | L24 selective pi <= 1.5 us (INFERRED) | UNSPECIFIED | electron Rabi per transition |
| U5 | error from the neglected A_zx term | "further work" (K25 SM p.13) | UNSPECIFIED | GST or process estimate of the full gate |
| U6 | conditional phase during selective MW pulses (Q class) | none | UNSPECIFIED | phase-sensitive CNOT(n,E) tomography |
| U7 | electron coherence during DDRF with RF on, and over bus idle gaps | none | MISSING | idle-gap sweep; DDRF with the RF detuned |
| U8 | E reset: a pure selected-pair \|0>, or a demonstrated sign-independent complete logical instrument; plus duration, fidelity and effect on D/R0/R1 | L24 50 us, 99%, other pair; H24 manifold reset (populations only) | partial / MISSING | reset-then-Ramsey on each spectator; process tomography of each sign branch |
| U9 | spectator crosstalk under DDRF (spectral crowding) | qualitative (K25 p.4) | UNSPECIFIED | spectator Ramsey during each primitive |
| U10 | Q-state requirement during DDRF | Si1 initialised first (K25 p.3) | INFERRED | DDRF with Q in each Z state and in superposition |
| U11 | leakage out of the working pair (S = 3/2) | none | UNSPECIFIED | level-resolved readout after each primitive |
| U12 | process fidelity of any complete CNOT, either direction | none | MISSING | Stage 3 GST, full and twirled |
| U13 | calibrated RF rotation axes and nuclear frame propagation (needed for the equatorial pi/2 form and zero-duration virtual Z) | none | UNSPECIFIED | RF phase-axis calibration; virtual vs physical Z comparison |
| U14 | the serial terms T_DDRF,A, T_DDRF,B, t_H,E, three t_pi/2,n and the gaps g_k | 2tau ~40 us only | UNSPECIFIED | record each term per primitive (Stage 3 durations) |

## 8. Files

- `V2_GATE_IMPLEMENTATION_AUDIT.md` (this file).
- `gate_synthesis_check.py` -> `outputs/gate_synthesis_check.txt`: ideal
  checks 1-7, numpy only. Run with `python gate_synthesis_check.py`.
  - 4b: electron-zero isometry;
  - 5-6: equatorial identities and schedule;
  - 7: sign gauge.
- `outputs/h24_fig3a_rabi_fit.txt`: the figure digitisation.

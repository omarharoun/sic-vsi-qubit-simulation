# Baseline fabrication and integration flow for scalable V2 spin-photon nodes

Written 28 Sep 2026. Numbers trace to `sources.md` (item numbers in
brackets). The yield consequences of each step are simulated in
`node_budget.py` / `run_node_budget.py`; results are in `NODE_BUDGET.md`.

**Evidence labels**
- **D-same:** demonstrated in the same device, the Lukin et al. 2023
  microdisk [24, 28].
- **D-sep:** demonstrated separately, in another device or geometry.
- **ND:** not demonstrated in any source read. The combined flow has
  never been run end to end.

## Why this baseline

Three facts from the primary literature fix the design.

1. **The V2 optical dipole lies along c** [19, 24]. In c-cut films it is
   vertical and couples to TM modes; Lukin's microdisk used exactly this.
2. **A whispering-gallery mode is an annulus.** Its measured geometry
   gives a coupled volume of ~7.6 µm³ per disk for u ≥ 0.5
   (`microdisk_mode.py`). A mode volume computed independently agrees with
   Lukin's simulation to 1%.
3. Because of (2), **no lateral placement is needed**. Uniform V_Si
   creation at a calibrated density gives a Poisson number of well-coupled
   emitters per disk. This is how the only SiC microdisk with coherent V_Si
   was made: electron irradiation, then emitters found afterwards [28].

So the baseline removes the placement problem the earlier analyses fought
with. It replaces it with density control, spectral selection and
spectral registration. Those are the steps the budget finds limiting.

## Baseline flow B: c-cut SiC-on-insulator suspended microdisks

| # | Step | Baseline choice and key parameters | Evidence | Main risk (budget gate) |
|---|---|---|---|---|
| 1 | Substrate | 4H-SiC, **c-cut (0001)**. 20 µm CVD epilayer, N ≈ 2e13 cm⁻³, on an n-type substrate; natural isotopes (²⁸Si¹²C optional). 150 → 200 mm wafers exist [22]. | D-same [28] | Epi uniformity; bow limits bonding yield (device yield) |
| 2 | Defect creation | **Uniform 2 MeV electron irradiation, before bonding.** Dose sets the mean number of V2 with u ≥ 0.5 per disk to λ ≈ 1–3; Lukin used 1e13 cm⁻² [28]. | D-same (one device, 2 coupled emitters) | Dose calibration; density-dependent charge noise untested above ~3× (charge stability, linewidth) |
| 3 | Activation anneal | 550 °C / 2 h, which also strengthens the bond [28]. Babin used 600 °C / 30 min after He [21]. | D-same | Must precede any CMOS back-end (≤ 400–450 °C) |
| 4 | SiC-on-insulator | Bond to Si with flowable oxide (FOx-16); grind, polish and RIE to **450–620 nm** [28]. CMP route to 3–4 Å roughness [30]. | D-same | **Thickness spread**: resonances scatter over ≫ FSR/2; films < 0.7 µm show spectral wandering [30] (registration, indistinguishability) |
| 5 | Lithography | Disk **R ≈ 12.4 µm** (SEM-derived [28]) + pulley bus waveguide + facets. Lukin used e-beam lithography. **Mature-node substitute:** i-line (220–350 nm, ≤ 20 nm overlay) or KrF (≤ 110 nm) [22]. | Disk: D-same (e-beam). Stepper: **ND** | Pulley gap not stated; may need KrF (device yield, outcoupling) |
| 6 | Etch | Ti/Al/Ti hard mask, Cl-based RIE, SF6 RIE of SiC at 45 nm/min [28]. | D-same | Sidewall roughness (Q); sidewall charge 300 nm from the mode peak (linewidth) |
| 7 | Release | HF + XeF2 undercut: suspended disk on a Si pedestal [28]. | D-same | Mechanical yield; limits electrode routing (device yield) |
| 8 | Passivation | **None** (as demonstrated). ALD oxide is an untested option. | ND for passivation | Unknown effect on V2 lines |
| 9 | Stark electrodes | Lateral electrodes. The field is **perpendicular to c**, so tuning is **quadratic and one-sided**: 0.047 ± 0.006 GHz/(MV/m)² [27]. Vertical field (∥ c, linear 0.9–3.65 GHz/(MV/m)) needs top/bottom electrodes on a suspended disk. | Tuning in bulk: D-sep [27] (Lukin 2020 V1: 200 GHz range; Steidl V2 diode). On a high-Q suspended disk: **ND** | Field reach and electrode loss (Stark reach, degradation, Q) |
| 10 | Cavity registration | Global gas tuning (Ar, D-same [28]) **plus per-device trimming** to within ~κ_L/2 (≈ 3–6 GHz) of the network frequency. | Global: D-same. **Per-device: ND** (no SiC demonstration found) | **Registration**: without trimming, P ≈ κ/FSR ≈ 0.2–0.9% |
| 11 | Optical I/O and routing | Bus waveguide → facet → single-mode fiber: 24% including setup [28]. Scalable fiber arrays or edge couplers; switch network for post-selection. | 24%: D-same; > 50% at 917 nm in SiC: **ND** | Rate (η chain); switch loss |
| 12 | Control integration | **Heterogeneous.** 4 K cryostat [28]. One DC Stark line and one RF spin-control line per node; one resonant laser at the common network frequency plus repump; SNSPDs; electronics at room temperature or cryo-CMOS (not modelled). | Components: D-sep. Integrated system: **ND** | Wiring and heat load at 1,000 nodes (not modelled) |
| 13 | Test and calibration | Cryogenic screening of every disk (PLE, lifetime, g2, ODMR, T2, Stark map); active frequency locking. Drift ~1 GHz/day seen in Lukin [24]. | Per device: D-same. At scale: **ND** | Test time, operating duty cycle |

**Demonstrated in combination:** steps 1–4, 6, 7, the 24% I/O (11) and
single-device characterisation (13). **Never demonstrated:** stepper
lithography for these disks (5), electrodes on a suspended high-Q disk (9),
per-device cavity trimming (10), and multi-node spectral registration and
system integration (12, 13).

## Fallback flow F: cavity-free waveguide nodes on a-plane SiC

Use this if registration (step 10) or thin-film linewidths (step 4) fail.

| Step | Choice | Evidence |
|---|---|---|
| Substrate | **a-plane** 4H-SiC; the c-axis, and so the V2 dipole, lies in the surface [19] | D-sep (Babin 2022 [19, 21]) |
| Guides | Bulk-carved triangular or ≥ 0.7 µm-thick waveguides; TE mode. Coupling ≈ 30% (15% per direction) simulated for the fabricated geometry [19] | D-sep |
| Creation | Uniform electron irradiation, or masked 6 keV He⁺ (Babin: 100 nm holes, 600 °C / 30 min) [21] | D-sep |
| Tuning | Lateral electrodes along c on the a-plane surface give a **linear, bipolar** Stark shift. This is the geometry of the 3.65 GHz/(MV/m) measurement [27] | D-sep (V1 in bulk) |
| Cavity | None. No registration step. | — |
| Linewidth | ≥ 0.7 µm films: near lifetime-limited [30]; waveguide V2 near-transform-limited [19] | D-sep |

The trade: F removes the two most fragile baseline steps (9 on a suspended
disk, and 10), but each node emits only 15% × 8.5% ≈ 1.3% of its photons
into the useful ZPL guided mode. In the node-budget proxy its link rate is
~1.6 Hz vs ~1.2 kHz median for the baseline, nearly three orders of
magnitude lower (`outputs/node_budget_run.txt`). Both proxy rates assume a
0.1-1 MHz attempt rate. The Barrett-Kok model (`link_protocol.py`) puts the
baseline at ~2.6 Hz with the measured 80 us (V1) initialisation. The
fallback has not yet been run through that model.

## Claims this flow does NOT support

- **Monolithic integration with CMOS logic.** Not required, not modelled,
  and not demonstrated. The earlier blanket statement "monolithic
  integration is ruled out" is too strong. The heavy-implant route is
  excluded, because its ~1500 °C repair anneal exceeds every CMOS budget.
  The low-damage route here (electron irradiation, 550 °C activation before
  any back-end) is **not** excluded by thermal budget alone. It remains
  unproven and faces other obstacles.
- **Deterministic single defects.** The flow is Poissonian by design. The
  1/e single-emitter ceiling is a property of Poisson creation under an
  "exactly one" criterion, not a physical limit. Heralded or feedback
  creation beats it (diamond: 96%), and this flow sidesteps it by accepting
  several emitters per disk and selecting one spectrally, as Lukin did.

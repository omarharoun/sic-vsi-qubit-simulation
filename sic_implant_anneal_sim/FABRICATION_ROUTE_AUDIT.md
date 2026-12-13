# Fabrication-route compatibility audit for a V2 GHZ hub node (final, 30 Sep 2026)

## Scope

- **Target:** a candidate sequential GHZ hub, not a proven minimum.
  - **E**: optically active V2 electron (communication qubit and gate bus);
  - **D**: code data nucleus;
  - **R0**: retained resource nucleus;
  - **R1**: reusable incoming-resource nucleus;
  - **Q**: dedicated readout nucleus.
- **Allocation:** The baseline code's early-fusion allocation (AUTOMATION_HANDOFF lines 473-477).
- **Gates:** nuclear-nuclear gates via the electron bus,
  CNOT(A,E) CNOT(E,B) CNOT(A,E) with E = 0 (lines 479-483). This is an ideal
  decomposition, not a measured V2 gate.
- **Files:** The baseline code's folder was read only; my work is in my project.

Rules:
- "Coexisted" means measured on the same device or sample.
- No best metrics are combined across devices.
- EBL or FIB fabrication is never equated with mature optical-lithography
  production.
- Axial-site multiplicity is determined, not assumed.

Evidence tags:

| tag | meaning |
|---|---|
| SAME | same device |
| SAME-SAMPLE | same chip, other site |
| FAMILY | different sample of the same device family |
| NONE | not shown |
| UNK | not stated |
| SIM | simulated |
| MISSING | not measured anywhere |
| INF | my inference |

**Corrections carried** (all three are also applied to NUCLEAR_READOUT_AUDIT.md):
1. My readout model optimized a **macro (balanced)** conditional error, not
   the **pooled** accepted error.
   - The updated `readout_audit_model.py` reproduces the baseline code's
     `readout_metric_audit.json`.
   - Macro criterion: 0.0653 / 0.0355.
   - Pooled criterion: 0.1188 / 0.4875, with strongly state-dependent
     acceptance (bright 0.064 vs dark 0.911 in the supplement case).
2. The reflector's 98.44% and 69.1% are a **bright posterior given a click**
   and a **bright-conditioned rejection** under the printed-kernel convention.
   The equal-prior total acceptance is 0.157. This is not a symmetric channel.
   I relay this from the baseline code's `reflector_readout_conventions.json`; I have not
   re-derived it. The supplement's host domain is blocked for me.
3. An independent second readout is not ground truth without calibration.
4. **Steidl provenance** (from the baseline code's reading of the published PDF and
   dataset, plus my reading of the arXiv text; also applied in plan
   revision 3):
   - there are two recipes: sample A 5 MeV / 5 kGy, sample B 5 MeV / 20 kGy,
     both at 600 C in Ar;
   - 0.21 T is specified for sample B;
   - the Fig. 4 mapping is unresolved in the published main text and
     dataset headers;
   - the arXiv SM Fig. S4 places the DD data on sample B, SIL A, and uses
     other SILs for other measurements;
   - the diode cells whose SIL is not stated are downgraded from SAME to
     SAME-SAMPLE.

**Sources read in full:**

| key | source | route or role |
|---|---|---|
| LU23 | Lukin et al., arXiv:2202.04845 (PRX 13, 011005) | microdisk |
| S24 | Steidl et al., arXiv:2410.09021 (Nat. Commun. 16, 4669) | diode + SIL |
| KR26 | Krumrein et al., npj Nanophotonics (2026), DOI 10.1038/s44310-026-00118-4, main text; supplement **not accessed** by me | reflector |
| BA22 | Babin et al., arXiv:2109.04737 (Nat. Mater. 21, 67) | waveguide-family reference |
| K25 | arXiv:2512.20281v1 | register / readout reference |
| L24 | arXiv:2401.04470v1 | register / readout reference |

## 1. Compatibility table

Full version: `outputs/fabrication_compatibility.csv`. Condensed. **SAME here means
same device**; emitter-level granularity (same emitter vs same device vs same
sample) is in FABRICATION_EXPERIMENT_PLAN.md section 2 (revision 3).

| attribute | (1) microdisk [LU23] | (2) diode + SIL [S24] | (3) reflector [KR26] | family / register reference |
|---|---|---|---|---|
| orientation | SAME c-plane (0001) | UNK (field modelled perpendicular to c) | SAME a-plane; c perpendicular to waveguide | BA22 a-plane |
| isotopes | UNK | SAME natural (4.7% ²⁹Si, 1.1% ¹³C) | SAME 0.5% ¹³C / 0.5% ²⁹Si | BA22 ²⁸Si¹²C purified; K25 not stated |
| V2 creation / anneal | SAME 2 MeV e-, 1e13 cm⁻²; 550 C / 2 h bond anneal | **TWO RECIPES:** A 5 MeV e-, 5 kGy; B 5 MeV e-, 20 kGy; both 600 C in Ar. The Fig. 4 sample is unresolved in the published text; the arXiv SM puts the DD data on B | SAME 5 MeV e-, 2 kGy; 600 C / 30 min | BA22 2 MeV e-, 2 kGy, 600 C |
| photonics / patterning | SAME SiCOI disk, 450-620 nm; **EBL** (JEOL) | SAME **Ga-FIB** SIL (serial) | SAME angled-etch waveguide + PhC reflector; **EBL** + Ni lift-off | none optical-lithography |
| collection | SAME Purcell 30 / 39; <=24% waveguide-to-fibre | UNK (not extracted) | SAME 103.8 kcps saturation; ~125 kcps with CRC | different chains: ZPL-Purcell vs broadband PSB |
| bias | NONE | SAME-SAMPLE: Schottky, -30 V depletion; CRC pass 60.4% vs 35% (SIL not stated); DD coherence kept at -30 V on SIL A (arXiv SM S4j) | NONE | S24 SM: contact >30 um from nanobeams gives Stark shifts but no narrowing; waveguide linewidth 27.2±0.5 MHz |
| electron spin | NONE (unpolarised) | SAME (sample B, SIL A per the arXiv SM): Hahn 0.4 ms, preserved under bias | PARTIAL: room-temperature ODMR only | BA22 Hahn 0.84 ms in waveguide |
| nuclear register | NONE | SAME (SIL A): 1 ancilla, "the 5 MHz nuclear spin"; Hahn 70 ms in the main text vs "¹³C", 63±4 ms in the arXiv SM (unresolved); SAME-SAMPLE bath spectroscopy (H24) | NONE | BA22 2 weak ²⁹Si; K25 bulk 25 nuclei, 9 with abs(A_par) > 20 kHz |
| readout | NONE | SAME-SAMPLE (SIL not stated): nuclear SSR, ">99% (mu+3sigma)" at >=50% events | SIM (bright posterior / conditioned rejection) | L24 SIL: 88.05% raw, 99.5% at 89.8% |
| e-n gates | NONE | SAME-SAMPLE: CnNOTe inside SSR, no fidelity | NONE | BA22 conditional rotations, no fidelity |
| operating coherence under optical cycling | MISSING | MISSING | MISSING | none |

## 2. What has coexisted, and what the hub still lacks

- **(1) Microdisk.** Demonstrated together: c-plane, electron irradiation,
  bonded thin film, EBL disk, Purcell enhancement and two emitters in one
  mode. **Nothing** spin-related was shown in the device.
  - Missing for the hub: E control, every nuclear role, bias, readout and
    gates.
- **(2) Diode + SIL.** Demonstrated together on one sample: natural-abundance
  epilayer, electron irradiation with 600 C anneal, FIB SIL, Schottky bias,
  electron coherence, one nuclear readout ancilla (a Q candidate) with nuclear
  coherence, and CRC gains. This is **the most complete coexistence found**.
  - Per the arXiv SM Fig. S4, the electron and nuclear coherence under bias
    are on one device: sample B (0.21 T), SIL A.
  - The SIL of the CRC and SSR panels is not stated, and other sample-B SILs
    (E, H) served other measurements. Single-SIL provenance of Fig. 4 is
    therefore not established (plausible, since SIL A hosts the read
    nucleus).
  - The published main text and dataset headers do not resolve the mapping
    (baseline code).
  - The bias line narrowing (170 -> 40 MHz) came from **different emitters**
    in the same sample (Fig. 2 defect-1 and defect-2), not the SIL emitter.
  - The SIL is FIB-milled and serial.
  - There is no photonic link enhancement.
  - No multi-nucleus D/R0/R1 register or gate fidelity was shown in the device.
- **(3) Reflector.** Demonstrated together: a-plane, 0.5%-engineered material,
  electron irradiation with 600 C anneal, EBL angled-etch reflector, tapered
  fibre and high PSB count rates. This is same device type; **emitter identity
  across ODMR, PLE, saturation and CRC is not stated**, and Fig. 3c averages
  three lines.
  - Room-temperature ODMR only; no cryogenic spin data, no nuclear register,
    no bias.
  - Readout is simulated.
  - BA22 shows that this device family can preserve electron T2 and host
    conditional nuclear rotations, **in a different sample** (purified
    ²⁸Si¹²C, not 0.5%).

Register evidence for the four nuclear roles exists only in bulk.
- K25: 9 nuclei with abs(A_par) > 20 kHz, the DDRF-addressable limit
  (Si1 -4811.8, Si2 545.4, Si3 -162.9, Si4 -123.0, Si12 -66.7, Si5 25.9,
  Si9 -25.3, C1 -21.7, Si6 20.2 kHz), around one V2 with an unstated sample
  composition.
- No gate or operating-memory fidelities.

**No route has shown E + D + R0 + R1 + Q in a photonic device.**

## 3. Axial readout-site multiplicity

- **Crystallography (INF, `axial_sites.py`).** The C3 axis of a k-site V_Si
  holds exactly **two** Si sites at |dz| = c/2 = 5.03 A, then two at 10.05 A.
  The axial C sites are at +1.885 (nearest-neighbour), -3.14, +6.91, -8.17
  and +11.94 A. The signs follow my polarity convention.
- **Symmetry.** V2 is C3v with no horizontal mirror, so the two c/2 Si sites
  are **not equivalent**. Symmetry does not transfer Si1's properties to the
  other site.
- **Sources.**
  - K25 Table I lists **one** on-axis spin: Si1 at +5.04 A, A_par =
    -4811.8 kHz. The K25 text calls this "unique for the k-site".
  - K25's reconstruction covers only a half-space.
  - The DFT reference [54] was not read.
  - K25's z-sign is not tied to crystal polarity.
- **Conclusion.** The number of acceptable axial readout sites is **known to
  be at least 1 and crystallographically at most 2 at that shell**. Whether
  the second shell site qualifies (hyperfine, flip rate under readout) is
  **unknown**.
- **Consequences:**
  - Keep m as a sensitivity parameter, as in the baseline code's `register_yield.py`.
  - m = 2 is a crystallographic upper bound for the c/2 shell, not a verified
    count.
  - m = 4 would need farther or off-axis sites.
  - Non-axial readout sites exist, but with faster flips (L24 NNN ²⁹Si:
    7.7e-4 per cycle).
  - Per-site occupancy scales with isotope fraction: 4.7% natural, 0.5% for
    the reflector material, <0.15% for BA22's purified material. Isotope
    choice therefore trades Q yield against bath decoherence. It must be
    chosen jointly with measured register yield.

## 4. Fabrication and measurement split: SUPERSEDED

The split formerly in this section is superseded by
**FABRICATION_EXPERIMENT_PLAN.md** (revision 2, 30 Sep 2026). Errors
corrected there:
- it miscounted "4 arms": the design is 6 a-plane cells plus a separate
  c-plane cohort;
- it mixed irradiation recipes as if interchangeable;
- it sized at ~100 sites;
- it read B vs A as a nanophotonics test, when it is route-level only;
- it used one denominator;
- it lacked joint functional qualification and operating electron coherence
  over the idle gaps.

## 5. Unknowns

1. Acceptability of the second c/2 axial Si site, and K25's z-sign
   convention.
2. The K25 register sample's composition and fabrication.
3. S24's surface orientation; the Fig. 4 sample/SIL mapping for the CRC and
   SSR panels (the DD data are on B, SIL A, per the arXiv SM, where 0.21 T
   applies); the read nucleus's species and T2 (70 ms vs "¹³C", 63±4 ms).
4. Any register census in reflector or waveguide devices at 0.5% isotopes.
5. Bias effects on waveguide-integrated V2.
6. Cryogenic electron coherence in the reflector device.
7. Any spin or nuclear property in microdisks.
8. Any V2 electron-nuclear gate fidelity.
9. Operating coherence under optical cycling (all routes).
10. Optical-lithography transfer of any photonic layer.
11. The reflector supplement, which I did not access; its readout parameters
    come from the baseline code.

## 6. Handoff

- **Files:**
  - `FABRICATION_ROUTE_AUDIT.md` (this file);
  - `outputs/fabrication_compatibility.csv`;
  - `axial_sites.py`, which produces `outputs/axial_sites.txt`;
  - the updated `readout_audit_model.py` (macro and pooled criteria);
  - the updated `NUCLEAR_READOUT_AUDIT.md` and
    `outputs/nuclear_evidence_ledger.csv`.
- **Commands:** `python axial_sites.py; python readout_audit_model.py`
  (numpy, scipy).
- **For the baseline code:**
  - Treat diode + SIL as the only route with spin, nuclear readout and bias
    shown on one sample. Coherence under bias is on one SIL; single-SIL
    coexistence with the SSR/CRC data is plausible but not stated.
  - Treat the reflector as a collection device whose register and spin
    compatibility are untested at its isotope composition.
  - Treat the microdisk as optics-only evidence.
  - Keep m unresolved: at least 1, and at most 2 at the c/2 shell.
  - Do not combine KR26 count rates, S24 bias gains, K25 register size and
    LU23 Purcell into one node.

# 4H-SiC Ion Implantation & Annealing Optimization (Python simulation toolkit)

## What this is

A self-contained Python simulation of a real fabrication trade-off in 4H silicon
carbide (4H-SiC) quantum-defect device processing:

> Ion implantation is often used to create or position point-defect qubits (or
> dopants) in 4H-SiC, but it damages the surrounding crystal lattice. That
> damage degrades the spin coherence of nearby defect qubits. Annealing at high
> temperature repairs the lattice — but real 4H-SiC defect recovery happens in
> (at least) two distinct stages with very different activation energies, so
> the anneal temperature/time you choose has a large, nonlinear effect on how
> much damage is actually removed.

This toolkit lets you simulate that whole pipeline — implant → damage profile →
anneal → residual damage → estimated coherence impact — and scan/optimize over
anneal conditions, entirely in NumPy/Matplotlib. **No TCAD/Sentaurus/SRIM
license required.**

It was built as an independent simulation and optimization study of 4H-SiC
defect-device fabrication.

## Why this matters for quantum devices (plain-language version)

Point defects in 4H-SiC (e.g. divacancies, silicon vacancies) are being
explored as solid-state qubits partly because SiC is a mature, wafer-scale,
industrially fabricable semiconductor. But you can't just grow the defect
where you want it — the main practical way to place a defect at a controlled
depth is to implant an ion (or use implantation to create the vacancy/damage
that hosts the defect), then anneal the crystal to let it "heal" around that
defect. Anneal too little, and residual lattice disorder shortens the qubit's
coherence time. Anneal too aggressively (or not aggressively enough at the
right temperature), and you either don't recover the crystal or you diffuse/
lose the defect. Finding the anneal "sweet spot" for a given implant condition
is a real, active fabrication optimization problem — this toolkit is a
simplified, transparent model of exactly that problem.

## What's actually modeled, and how

| Module | What it does | Fidelity |
|---|---|---|
| `implantation.py` | Depth profile of implanted ion concentration and lattice damage (dpa) | Profile *shape* is an analytic Gaussian power-law approximation with one real anchor point (100 keV Al → Rp ≈ 120 nm). Profile *amplitude* is no longer a free knob: it comes from a Lindhard/NRT displacement calculation, so total displacements are bounded by the implanted energy. Still not a substitute for a real SRIM/TRIM run, and the range law is untrustworthy for H/He. |
| `annealing.py` | Two-stage Arrhenius defect-recovery kinetics, plus a per-defect thermal-survival ceiling | Activation energies (1.4 eV, 3.2 eV) remain literature-informed order-of-magnitude values, back-solved against qualitative high-temperature recovery windows and NOT independently measured. The V_Si survival ceiling (500 °C) is a lower bound: Kasper et al. limited their anneals to 500 °C, and V2 is known to survive 600 °C for 30 min (Babin 2022). The divacancy one is a flagged placeholder. |
| `coherence_link.py` | Converts residual local damage (dpa) into estimated T2 and T1 | **Calibrated** against Kasper et al. 2020 (see `sources.md` #7 and `calibrate_coherence.py`). Uses that paper's measured functional form and its measured T2 pristine limit, T1 value, and T1 degradation onset; κ for ion irradiation is fitted here from their two proton points. The remaining uncalibrated step is the dpa→defect-density yield, good to about an order of magnitude. |
| `calibrate_coherence.py` | Shows the coherence fit explicitly, from the published data points to the constants | Runnable; prints every intermediate quantity and its caveats |
| `run_optimization.py` | Ties it all together: damage-vs-depth plots, a 2D (temperature, time) map of T2 at the target depth with the defect-survival ceiling overlaid, coherence-vs-depth, and the resulting maximum-dose budget | — |

Run it with:

```bash
pip install numpy matplotlib
python run_optimization.py
```

Output plots land in `outputs/`. Run `python calibrate_coherence.py` to
reproduce the coherence-model fit from the published data it is anchored to.

## Key result

For the default scenario — Al, 180 keV, 1e14 cm⁻², V_Si qubit at 200 nm — the
calibrated model returns a negative answer, and the negative answer is the
interesting part. All numbers below come from `run_optimization.py`,
`optimize_tradeoff.py`, `creation_routes.py` and `sensitivity.py`.

**What is calibrated and what is extrapolated.** The coherence link is fitted
to Kasper et al. 2020, whose data reach a V_Si density of 3e14 cm⁻³ (protons).
The dose ceiling below sits inside that range. The 1e14 cm⁻² default does
not: its local damage maps to roughly 3e17 cm⁻³, about 1000× beyond the
fitted data and past the density where Kasper et al. report T1 degrading and
the crystal heavily damaged. The emitter-yield power law is pushed equally
far. So the T2 values quoted at 1e14 cm⁻² are extrapolations that show the
trend, not predictions.

- **The dose ceiling (the defensible number).** Reaching half the pristine T2
  caps the Al dose near **2.3e11 cm⁻²**, some 430× below the starting
  scenario. At that dose the implied defect density is about 2e14 cm⁻³,
  inside the calibrated range. The ceiling's existence is robust; its value
  spans 64× across the parameter sweep, and it still inherits the transfer of
  a proton calibration to Al cascades (see limitations). Treat it as the
  target for a dose series rather than a recipe.
- **At 1e14 cm⁻² (extrapolated).** The damage at the qubit depth is 0.033 dpa
  (the damage peak sits at 189 nm, essentially on top of the target depth).
  The model maps this as-implanted damage to T2 ≈ 36 ns against a 48 µs
  pristine limit. After the best V_Si-safe anneal (500 °C, 4 h), which removes
  67% of the damage in the refitted low-temperature kinetics, the model gives
  T2 ≈ 0.11 µs, several hundred times below pristine. These numbers are about
  1000× outside the calibrated range; read them as "far below pristine", not
  as values.
- **The anneal and the defect do not share a window.** In the model,
  repairing the damage requires sustained annealing above ~1500 °C. V2
  survives at least 500 °C, and 600 °C for 30 min has been shown (Babin et al.
  2022), so 500 °C is a lower bound on its ceiling rather than a measured
  limit. The gap to ~1500 °C is large either way. A 4000-sample Monte Carlo
  over every weakly-constrained parameter finds **no** sample reaching half the
  pristine T2 anywhere in the V_Si-safe window at 1e14 cm⁻² (best case at the
  95th percentile 1.1 µs against the 24 µs needed); like the numbers above,
  this sits in the extrapolated regime.
- Once emitter yield is included the optimization becomes well posed, and the
  optimum obeys **T2\* = T2_pristine·(1 − aβ)** for a figure of merit
  N^β·T2 — depending only on the yield exponent a. Across the whole sweep this
  target moves by ±1.7 µs, all of it from a, while the dose that achieves it
  moves by 69x. This figure of merit is for ensemble sensing. For single-V2
  network nodes the relevant quantities are single-centre T2 and single-site
  yield.
- T1 is barely affected throughout, because the measured data show T1 is set by
  intrinsic Raman relaxation and stays flat until the crystal is heavily
  damaged. Any model that puts the implantation-damage penalty on T1 is
  measuring the wrong thing.

The practical reading: heavy-ion implantation at device-processing doses and
V_Si spin coherence are close to mutually exclusive at this depth. Two routes
out. Electron irradiation comes out about **11x less damaging per created
emitter** than ion implantation (11.3x at central values). That ratio divides
a measured electron coefficient by an ion coefficient fitted here, which
rests mainly on one proton point and is uncertain by roughly −35% to +55%, so the
ratio carries that uncertainty. Its yield is also near-linear in fluence
rather than saturating. And because device patterning caps out at
115 °C, the anneal must precede it anyway — so the hot anneal can be done
while the crystal is still empty, the defect created afterwards by the
low-damage route, and the emitters activated below 500 °C. See OPTIMIZATION.md
§8. The divacancy is the other option, but note its formation floor (750 °C)
lies above the V_Si lower-bound ceiling, so the two defects are unlikely to
share a process flow.

## Honest limitations (read this before citing results anywhere)

- **This is not SRIM, and it is not TCAD/Sentaurus.** It reproduces the right
  *shape* and *qualitative trends* of implant/damage/anneal behavior in SiC,
  calibrated against real numbers where available, but it is a coarse
  physics-informed model, not a full Monte Carlo transport or kinetic Monte
  Carlo defect simulation.
- **Channeling is not modeled.** Real ion implantation into crystalline 4H-SiC
  shows significant channeling along certain crystal axes (ions traveling much
  deeper than the "random" projected range) — this is explicitly noted in
  `implantation.py` and is a known simplification, not an oversight.
- **The damage→coherence link is now calibrated, but one step in it is not.**
  The functional form, the pristine T2, the T1 value and its degradation
  onset are all measured values from Kasper et al. 2020 (room temperature,
  15 mT; room-temperature T2 varies several-fold with field). κ for ion
  irradiation is fitted from two proton points that agree to 19% at their
  central values, but the 42 ± 20 µs point is consistent with almost any κ, so
  κ rests mainly on the 22 ± 5 µs point (roughly −35% to +55%). The 1e14 cm⁻² point
  comes from a different study cited by Kasper et al., and both points are
  protons: heavier Al cascades likely leave more non-emitting damage per
  emitter, so κ for Al may be larger. What remains uncalibrated is the conversion from the model's dpa to a
  defect density: it is pinned to the same paper's proton anchor, but that
  pinning assumes a proton range taken from range tables and uniform damage
  along a track that is actually Bragg-peaked. Near the surface, where the
  measurement samples, the model's own stopping gives several times less
  damage than the track average, so this yield is probably underestimated
  several-fold. Treat absolute T2 numbers as
  good to an order of magnitude; treat comparisons between process conditions
  as considerably better than that, since the uncertain factor is common to
  both sides of any such comparison.
- **The annealing kinetics have no independent meaning in temperature.**
  Stage 1 is now fitted to Kasper et al.'s 100-500 °C series (giving the 67%
  removal at 500 °C, 4 h), but each stage fits one rate at one temperature
  with an unphysical attempt frequency (about 1e5 Hz instead of 1e12-1e13 Hz),
  so any extrapolation to other temperatures rests on an arbitrary activation
  energy. The stage-1 fit also treats the isochronal series as a single
  500 °C anneal. A related issue: the anneal fit reads Kasper's T2 recovery
  as residual damage, while the coherence model reads the same excess rate as
  emitter density, and those two readings cannot both hold. Separating
  emitters from non-emitting defects would fix this.
- **He and H stopping are not reliable.** He outputs (ranges, depths) should
  be treated as invalid until SRIM tables replace the analytic stopping.
- **Two-stage recovery is a simplification.** Real SiC defect recovery
  literature describes multiple distinct defect populations/stages; two
  stages is a reasonable minimal model, not the full picture.

None of this makes the project fake or unusable — it makes it an honest,
transparent, well-documented simulation study, which is exactly what you want
to be able to defend in an interview. Every placeholder and calibration choice
is labeled as such directly in the code's docstrings, on purpose.

## Upgrading fidelity

1. **Swap in real SRIM/TRIM output.** If you can run SRIM (free download,
   Windows/Wine) for your specific ion/energy, export the depth-damage table
   and load it directly in place of `damage_profile_dpa()` — the rest of the
   pipeline (annealing, coherence link) doesn't care where the depth profile
   came from.
2. **Fit the annealing activation energies to a real paper.** If you can find
   a 4H-SiC (or diamond, as a proxy) isochronal/isothermal annealing study
   reporting damage or defect-signal recovery vs. temperature, fit
   `RecoveryStage` parameters to match it directly rather than using the
   qualitative-fit defaults here.
3. **Calibrate the coherence link to real T1 data.** As above — this is the
   single highest-value fidelity upgrade if you want to defend this model's
   *absolute* numbers, not just its trends.
4. **Extend to a specific defect's actual intrinsic phonon-limited T1.** The
   `intrinsic_T1_phonon_s` placeholder in `run_optimization.py` should
   ultimately come from an Orbach-relaxation model developed earlier in this
   project, rather than a generic placeholder value. That earlier code is not
   included in this repository.


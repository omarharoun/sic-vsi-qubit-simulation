# The fabrication ↔ qubit-performance optimization: problem statement

This file states the optimization problem the toolkit is trying to solve, the
parameters involved and where each one's value comes from, and the procedure for
running it. It exists because the version of the problem currently implemented
in `run_optimization.py` is **under-specified in one important way**, described
in §2, and that should be visible rather than buried.

## 1. The chain being optimized

Fabrication choices propagate to qubit performance through five stages. Each
arrow is one module:

```
 species, energy, dose
        │  implantation.py  (Lindhard/NRT + Gaussian profile)
        ▼
 as-implanted damage  dpa(z)
        │  annealing.py  (two-stage Arrhenius, depth-independent)
        ▼
 residual damage  dpa_res(z)
        │  coherence_link.py  (paramagnetic yield Y)
        ▼
 defect density  N(z)
        │  coherence_link.py  (Kasper Eq. 1)
        ▼
 T2(z), T1(z)
```

Two properties of this chain matter for the optimization. Damage is **linear in
dose**, so the whole depth profile scales and the dose can be solved for
analytically instead of swept. Annealing recovery is **depth-independent** in
this model, so it enters as a single scalar multiplier on the profile — which
is why the anneal search is only 2-D (temperature, time).

## 2. The problem as posed, and why it degenerates

As implemented, the objective is:

> maximize T2 at the target depth, over (temperature, time), subject to the
> defect surviving the anneal and a time budget.

With the calibrated model this has no interior solution — the two windows do
not overlap (see README, "Key result") — so the interesting variable becomes
dose, and `run_optimization.py` reports a dose ceiling.

**But dose alone is a degenerate objective.** Lower dose monotonically improves
T2, so an optimizer handed this objective drives the dose to zero. That is not
a fabrication answer, because dose is also what *creates the emitters*. The
real problem is two-objective and the model currently implements only one side
of it:

| Objective | Direction with dose | Implemented? |
|---|---|---|
| Spin coherence T2 at target depth | worsens, linearly in dose | yes, `coherence_link.py` |
| Emitter density / yield at target depth | improves, sublinearly (∝ dose^0.37) | yes, `emitter_yield.py` |

The honest formulation is therefore constrained rather than free:

> **maximize** emitter density N_V at the target depth
> **over** species, energy, dose, anneal temperature, anneal time
> **subject to** T2(target depth) ≥ T2_spec, the defect surviving the anneal,
> a time budget, and the damage staying sub-amorphizing.

Read that way, the dose ceiling in the README is the *constraint boundary* of
the real problem, not its solution.

**This has now been closed.** `emitter_yield.py` fits the missing half from the
same paper: Kasper et al.'s proton series gives 2e11 cm⁻² → N_V = 3e13 cm⁻³ and
1e14 cm⁻² → 3e14 cm⁻³, i.e. a 500× fluence increase buying only 10× the
emitters, so N_emitter ∝ (damage)^a with **a = 0.37**. Their Fig. 6d separately
shows annealing over 100-500 °C *increasing* emitter density by roughly 4×. The
sublinearity is what makes the problem well posed, and §7 gives the resulting
closed-form solution.

Note the sign conflict this creates, which is the actual engineering tension:
in the 100-500 °C window, raising the anneal temperature *increases* emitter
density and *improves* coherence simultaneously — but the same anneal axis is
bounded above by defect destruction. The optimum sits pressed against the
ceiling, which is an uncomfortable place for a process to live.

## 3. Decision variables

These are the things a process engineer actually chooses.

| Variable | Symbol | Units | Currently | Notes |
|---|---|---|---|---|
| Ion species | s | — | `Al` | `COMMON_SPECIES` has Al, N, He, H, C, Si |
| Implant energy | E | keV | 180 | Not free — fixed by the depth target, see §4 |
| Implant dose/fluence | Φ | cm⁻² | 1e14 | Damage is linear in this |
| Anneal temperature | T | °C | scanned 300-1700 | Hard upper bound, see §4 |
| Anneal time | t | s | scanned 60 s-8 h | Weak lever compared with T |
| Target defect | — | — | `VSi` | Selects the thermal ceiling; upstream of everything |

Not modeled but real, and each would change the answer: implant temperature
(hot implantation at ≥500 °C suppresses amorphization), crystal tilt and
channeling, multi-step or ramped anneal schedules, co-implantation, and surface
proximity effects.

## 4. Constraints

| Constraint | Form | Value | Provenance |
|---|---|---|---|
| Defect survives anneal | T ≤ T_ceiling(defect) | 500 °C for V_Si | measured (Kasper) |
| Defect formation floor | T ≥ T_form(defect) | n/a for V_Si; ~750-900 °C for divacancy | not implemented |
| Anneal time budget | t ≤ t_max | 4 h | process choice |
| Sub-amorphizing | max_z dpa(z) ≤ 0.3 | 6.8e14 cm⁻² for 180 keV Al | order-of-magnitude |
| Defect placement | 0.8·Rp(E,s) ≈ z_target | 200 nm → 180 keV Al | ties E to depth |
| Coherence spec | T2(z_target) ≥ T2_spec | user-set | — |
| Emitter-density floor | N_V(z_target) ≥ N_min | **not implemented** | see §2 |

The formation floor is worth dwelling on. For V_Si the anneal is purely
destructive, so only a ceiling applies. For the divacancy the anneal is *also
how you make the defect*, so the window is an interval bounded on both sides,
and whether that interval overlaps the damage-repair window is the open
question that decides whether implantation is viable for it at all.

## 5. Parameters, by how much you can trust them

Reassessed after the stopping-power and annealing refits. Three parameters moved
up a tier and one moved out of the model entirely.

**Tier 1 — measured, read from a publication.**

| Parameter | Value | Source |
|---|---|---|
| `T2_PRISTINE_S` | 48 µs | Kasper et al. 2020 |
| `T1_INTRINSIC_S` | 300 µs | Kasper et al. 2020 |
| `T1_DEGRADATION_ONSET_CM3` | 7e15 cm⁻³ | Kasper et al. 2020 |
| `KAPPA_ELECTRON_S1_CM3` | 0.8e-11 s⁻¹cm³ | Kasper et al. 2020 |
| `DEFECT_ANNEAL_CEILING_C["VSi"]` | 500 °C | Kasper et al. 2020 |
| `DEFECT_ANNEAL_FLOOR_C["divacancy"]` | 750 °C | Falk et al. 2013 |
| Range anchor | Rp = 120 nm at 100 keV Al | Linnarsson et al. 2023 |
| `SIC_ATOMIC_DENSITY_CM3` | 9.64e22 cm⁻³ | ρ = 3.21 g/cm³, M = 40.10 |

**Tier 2 — fitted here from published data points.**

| Parameter | Value | Basis |
|---|---|---|
| `KAPPA_ION_S1_CM3` | 9.06e-11 s⁻¹cm³ | two proton points, agree to 19% |
| Stage-1 `fraction`, `attempt_freq_hz` | 0.674, 5.56e5 Hz | Kasper 100-500 °C isochronal series |
| `YIELD_EXPONENT_A` | 0.3705 | two proton yield points |
| `ELECTRON_YIELD_EXPONENT` | 0.879 | two electron yield points |

**Tier 3 — inferred, with known uncertainty.** These set the absolute scale.

| Parameter | Value | Uncertainty |
|---|---|---|
| `PARAMAGNETIC_YIELD_PER_DISPLACEMENT` | 9.55e-5 | order of magnitude, now purely geometric: the proton range is computed, but track damage is Bragg-peaked while the anchor treats it as uniform |
| `KAPPA_T1_S1_CM3` | 2.56e-13 s⁻¹cm³ | read off a published figure |
| `DEFECT_ANNEAL_CEILING_C["divacancy"]` | ≥ 900 °C | sourced lower bound, not a value |

**Tier 4 — literature-informed but unfitted.**

| Parameter | Value | Role |
|---|---|---|
| Straggle | dRp = 0.35·Rp | profile width; still assumed, not a computed second moment |
| `damage_broadening` | 1.6 | damage σ = 1.6·dRp |
| Damage peak offset | 0.8·Rp | damage peaks shallower than ions |
| `SIC_DISPLACEMENT_ENERGY_EV` | 25 eV | all dpa scale as 1/E_d; sublattice values 20 (C) and 35 (Si) |
| `AMORPHIZATION_THRESHOLD_DPA` | 0.3 | constraint boundary only |
| Stage 2 | 0.326, 3.2 eV, 5.65e4 Hz | back-solved against high-T windows; not load-bearing (see §9) |

**Moved out of the model.** The range power law (`A` = 5.74, `p` = 0.66, mass
exponent 0.33) is gone, replaced by the stopping-power integration in
`stopping.py`. It underestimated 180 keV H by 7.6x and He by 6.8x.

## 6. Procedure

1. **Fix the target.** Defect species, depth z_target, coherence spec T2_spec,
   and the emitter density the measurement or device actually needs.
2. **Set energy from depth.** Invert 0.8·Rp(E, s) = z_target. Energy is not a
   free optimization variable once the depth is specified.
3. **Compute the damage profile per unit dose.** Linear in dose, so once.
4. **Build the feasible anneal box** from the defect's thermal floor and
   ceiling and the time budget. If the box is empty, stop — the defect and the
   process are incompatible and no amount of searching helps.
5. **Minimize residual damage inside the box.** Because recovery here is
   depth-independent, this is a 2-D scan for the smallest remaining fraction.
6. **Invert the coherence law** at T2_spec for the residual-damage budget
   (`damage_for_target_T2`).
7. **Convert to a dose ceiling** by dividing the budget by the best achievable
   recovery fraction and by dpa-per-unit-dose at the target depth.
8. **Check the ceiling against the emitter-density floor.** This is the step
   that is not yet implemented, and it is the step that decides feasibility.
   Ceiling above floor: there is a process window, and its width is the result.
   Ceiling below floor: implantation is not a viable creation route for this
   defect at this depth, which is a result too.
9. **Sweep the Tier 3-4 parameters** to see which conclusions survive. A
   conclusion that depends on a Tier 4 parameter is a hypothesis; one that
   survives the sweep is a finding. Implemented in `sensitivity.py`; results in
   §9 below.

Step 9 is the one that distinguishes the robust result from the fragile one in
this project. The window-non-overlap conclusion survives it, because it rests
on 500 °C against ~1500 °C and on real SiC process practice rather than on the
back-solved prefactors. The dose ceiling's absolute value does not survive it
intact — it moves with the yield.

## 7. How to solve it: don't scan, reduce

Implemented in `optimize_tradeoff.py`. A brute-force search over (species,
energy, dose, temperature, time) is the wrong instinct here, because three
structural properties each remove a dimension analytically:

1. **Energy is fixed by depth.** Invert 0.8·Rp(E, s) = z_target. One root find.
2. **The anneal optimum is always a corner.** The remaining-damage fraction is
   strictly monotonically decreasing in both temperature and time, so over any
   rectangular feasible box the best anneal is the hottest allowed temperature
   for the longest allowed time. Inside the V_Si-safe window the anneal *also*
   monotonically increases emitter yield, so both objectives agree and the
   optimum is pinned at (T_ceiling, t_max) with no search at all. The 2-D map
   in `run_optimization.py` is worth plotting to show the structure, but it is
   not doing optimization work.
3. **Damage is linear in dose.** With the anneal pinned, the whole problem
   collapses to one dimension.

That 1-D problem then has a closed-form solution. For a figure of merit
FOM = N_emitter^β · T2:

> **T2\* / T2_pristine = 1 − a·β**

where a is the yield exponent. This is the useful result, because of what is
*absent* from it: the paramagnetic yield, the displacement-energy threshold,
the annealing prefactors, and the yield prefactor — every order-of-magnitude
constant in the model — do not appear. They determine *which dose* reaches the
optimum, not *what coherence to target*. Since the dose is exactly what you
would calibrate with a dose series anyway, the model's weakest numbers have
been pushed out of the design decision and into a quantity you measure.

With a = 0.37, at the corner anneal (500 °C, 4 h), for Al at 180 keV / 200 nm:

| Figure of merit | β | T2\* | Optimal dose |
|---|---|---|---|
| Single qubit, coherence only | 0 | 48 µs (pristine) | → 0, degenerate |
| Shot-noise-limited sensing, √N·T2 | 1/2 | 39.1 µs (81%) | 1.7×10¹⁰ cm⁻² |
| Total signal, N·T2 | 1 | 30.2 µs (63%) | 4.3×10¹⁰ cm⁻² |

The β = 0 row is the degeneracy of §2, now explained rather than patched: a
single-qubit objective genuinely has its optimum at zero dose. Any β > 0 gives
an interior optimum. Requires a·β < 1.

## 8. Process-integration constraints from the published SI

From the Supporting Information of Xie et al. (`nl5c04169_si_001.pdf`). Note
what this document is: a lithography-and-cavity-design SI. It contains **no
implantation, annealing, or coherence parameters**, so nothing in it enters the
physics model. It does constrain the process flow, and it settles one question:

- **The target defect is confirmed as V_Si.** Their phononic resonator is
  designed for a bandgap around 380 MHz specifically "to couple to acoustic
  transitions within the V_Si⁻ ground state under low magnetic fields." The
  platform targets exactly the defect this model is calibrated for, which is a
  firmer motivation link than the unverifiable quotation discussed in
  `sources.md` #6.
- **The device flow has its own, much lower thermal ceiling.** ZEP520a resist
  buckled and delaminated at a 180 °C / 3 min bake; the working recipe lowered
  it to 115 °C. Patterned devices therefore cannot survive any anneal.
- **Measurements are at room temperature** (532 nm / 28 mW photoluminescence;
  white-light cavity reflection), consistent with the room-temperature
  Kasper constants used in `coherence_link.py`.
- Other parameters present, none of which bear on this model: O₂ plasma
  pre-treatment (100-500 W, 40 sccm, 15-300 s), HMDS and Surpass3000 priming,
  6×6 mm dice, carrier-wafer spinning to suppress edge beading, 10 nm 80/20
  Pt/Pd for SEM charge mitigation, Tidy3D and COMSOL for cavity design.

### The process-ordering escape from §2's dead end

The 115 °C device ceiling forces the anneal to precede patterning — and that
ordering constraint turns out to be the way *around* the window-non-overlap
result, not another obstacle. If the thermal steps are separated in time rather
than required to be a single anneal, both constraints can be met:

1. Implant and do any high-temperature damage repair **before** the qubit
   exists — a 1500-1700 °C anneal on bare membrane is unconstrained by defect
   survival, because there is no defect to destroy yet.
2. Create V_Si afterwards by a **low-damage** route (low-fluence electron or
   light-ion irradiation), which adds far less residual damage per emitter than
   a heavy-ion implant.
3. Activate the emitters with a **≤500 °C** anneal, where yield and coherence
   both improve.
4. Pattern devices at **≤115 °C**.

This is the flow the experimental literature already uses, and it is worth
stating explicitly that the model's negative result is what motivates it: the
two windows cannot be satisfied by one thermal step, so the process must use
two, ordered so that the hot one happens while the crystal is still empty. The
model cannot currently simulate this flow, because step 2's creation route is
not an ion implant and `implantation.py` does not describe electron
irradiation. That is the natural next extension.

## 9. Sensitivity results

From `sensitivity.py`: one-at-a-time sweeps over seven uncertain parameters plus
a 4000-sample joint Monte Carlo. This is what the project is and is not entitled
to claim.

| Claim | Verdict | Evidence |
|---|---|---|
| Design rule T2\* = T2_pristine·(1 − aβ) | **invariant** | spans 37.4-40.6 µs across the joint sweep, all of it from `a`; the other six parameters move it by exactly zero |
| Electron route 11.3x less damaging per emitter | **invariant to the sweep, not certain** | no swept parameter enters it, but it divides a measured electron κ by κ_ion fitted here from proton data (roughly −35% to +55%), so it carries that uncertainty |
| Divacancy formation floor above V_Si ceiling | **invariant, against a lower bound** | floor sourced; the 500 C V_Si ceiling is a lower bound (V2 survives 600 C / 30 min), so the margin is not measured |
| Repair and survival windows do not overlap | **robust in the model, extrapolated** | 0 of 4000 samples reach half-pristine T2 anywhere in the V_Si-safe box at 1e14 cm⁻²; 95th-percentile best case 1.1 µs against 24 µs needed. At 1e14 cm⁻² the defect density is about 1000x beyond the calibrated range, and the 500 C V_Si ceiling is a lower bound |
| A dose ceiling far below device doses exists | **robust** | 95th percentile 2.3e12 cm⁻², still 43x below 1e14 |
| The dose ceiling's value | **fragile** | spans 64x (3.6e10 to 2.3e12 cm⁻²) |
| The optimal dose | **fragile** | spans 69x (7.9e9 to 5.5e11 cm⁻²) |

The pattern is worth stating plainly: everything that depends on the *ratio* of
measured quantities is invariant, everything that depends on an *absolute*
conversion is fragile, and the qualitative conclusions sit far enough from their
thresholds to survive either way. The paramagnetic yield dominates the fragile
quantities almost single-handedly — it is the only parameter whose sweep moves
the dose ceiling by more than a factor of two.

Practical consequence: quote the design rule and the non-overlap result; quote
doses only as the starting point of a calibration series.

## 10. CMOS integration: does this flow fit a silicon thermal budget?

From `cmos_budget.py` and `run_cmos_analysis.py`. The question is whether these
qubits can be integrated monolithically with silicon control electronics, or
must be fabricated separately and bonded.

Scored in (T, t) rather than temperature alone, because a thermal budget is a
temperature-time pair — a 1050 °C spike for one second and a 425 °C bake for an
hour are both CMOS-routine and are not interchangeable. Each budget is
therefore evaluated through the project's own Arrhenius recovery model.

| Thermal budget | T, t | Damage removed | Max Al dose for T2 ≥ 24 µs |
|---|---|---|---|
| BEOL interconnect | 425 °C, 60 min | 9.8% | 8.4e10 cm⁻² |
| Sequential 3D top tier | 500 °C, 120 min | 64.0% | 2.1e11 cm⁻² |
| FEOL RTA | 1000 °C, 30 s | 67.4% | 2.3e11 cm⁻² |
| FEOL spike anneal | 1050 °C, 1 s | 62.3% | 2.0e11 cm⁻² |
| *(unlimited: SiC repair)* | *1600 °C, 4 h* | *95.6%* | *1.7e12 cm⁻²* |

Four findings, in increasing order of how much they surprised me:

1. **The damage-repair anneal fits no CMOS budget.** At 1600 °C it sits 550 °C
   above the most permissive ceiling here (the 1050 °C front-end spike) and
   1100 °C above the 500 °C sequential-3D budget that actually governs
   integration with finished electronics. Neither does SiC dopant activation.
   Monolithic co-processing of a damage-repaired SiC layer with finished
   silicon electronics is not available.
2. **The divacancy cannot be formed in a back-end flow.** Its 750 °C formation
   floor exceeds both back-end ceilings, so divacancies could only be created
   during front-end processing, before any interconnect exists.
3. **V_Si's survival ceiling (500 °C) and the sequential-3D budget (500 °C) are
   the same number.** V_Si sits exactly at the edge of monolithic-3D
   compatibility — its activation anneal is the hottest step a 3D-integrated
   flow would tolerate. Treat this as a coincidence of two approximate figures,
   not a precise result, but it is the reason V_Si is the more
   integration-friendly of the two defects despite being the more fragile one.
4. **The thermal budget is not what limits dose.** This is the one I did not
   expect. Every CMOS budget lands within a factor of 3 of the others, and all
   of them within a factor of 7.4 of unlimited annealing. The reason is
   structural: a CMOS-compatible anneal can complete stage-1 recovery but
   cannot touch stage 2, and the dose ceiling is set by the stage-2 residue
   either way. The binding constraint is the damage floor, not the furnace.

That last point reframes the integration argument. The cost of accepting a CMOS
thermal budget is a factor of ~7 in allowable dose — real, but modest next to
the ~430x reduction from the starting scenario that the coherence spec demands
in the first place. So monolithic integration is not what makes this hard. What
makes it hard is that no thermal budget, CMOS or otherwise, removes stage-2
damage below 1500 °C — which is the same non-overlap result as §2, arriving from
a different direction and with the same conclusion: create the defect by a
low-damage route instead of repairing a heavy implant.

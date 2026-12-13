# joint_modulation_fit — synthetic joint (T2, A, f) identifiability study

**STATUS: DRAFT / SYNTHETIC ONLY. NOT A LABORATORY ANALYSIS. NO HARDWARE CLAIMS.**

This subdirectory contains a self-contained **synthetic** study that compares,
on exactly the same generated traces, three fits:

1. **joint** — fit `(T2, A, f)` jointly (grid search + deterministic multistart);
2. **envelope_only** — fit `T2` only, using a bare exponential (misspecified when
   modulation is resolved);
3. **oracle** — fit `T2` only with `A` and `f` **held at the generator truth**
   (an optimistic ceiling, *not* achievable inference).

It fits **no experimental data**, digitizes nothing, and makes **no hardware
parameter claims**. Everything below (design, grids, bounds, refinement,
criterion) is **declared before any fitting or test run**.

Dependencies: **NumPy + standard library only** (SciPy is not installed; nothing
is installed). Prior baseline and inference-study files are left untouched.

---

## 1. Pre-declared design

### 1.1 Synthetic generator truth

```
E_truth(tau) = exp(-tau / T2_true) * (1 - A_true * sin(pi * f_true * tau)**2)
```

| symbol | value | units |
|---|---|---|
| `T2_true` | `80.0` | µs |
| `A_true` | `0.30` | – |
| `f_true` | `0.5` | MHz (cycles/µs) |
| damping | none | – |
| stretch | 1.0 | – |

### 1.2 Noise and trials

- Additive i.i.d. zero-mean Gaussian, coherence units, `sigma ∈ {0.02, 0.10}`.
- **40 trials per sampling×noise case.**
- Seed **`20261018`**; each case uses `numpy.random.default_rng([SEED, case_index])`
  (deterministic, order-independent).

### 1.3 Sampling cases

| case | range | cadence | points | note |
|---|---|---|---|---|
| **alias-safe** | 0…200 µs | **0.2 µs** | **1001** | 10 samples per true 2 µs period; **7.14** samples per period at the max allowed `f = 0.70 MHz` (> 7, alias-safe) |
| **alias-control** (negative) | 0…200 µs | **2.0 µs** | **101** | at `f = 0.5 MHz` the modulation is **exactly 1 at every sample** (deliberately aliased) |

### 1.4 Parameter bounds and grids

- **Bounds:** `f ∈ [0.30, 0.70] MHz`, `A ∈ [0.00, 0.60]`, `T2 ∈ [40, 120] µs`.
- **Coarse grid:** `T2` step **2 µs** (41 pts), `A` step **0.10** (7 pts),
  `f` step **0.01 MHz** (41 pts) → **11,767** coarse nodes.

### 1.5 Refinement (deterministic multistart)

- Start from the **top 3 spatially distinct coarse minima**.
- **Spatial distinctness:** two candidates are distinct iff they differ by
  **≥ 4 µs in T2**, **OR ≥ 0.15 in A**, **OR ≥ 0.03 MHz in f**.
- **Exact tie-breaking is deterministic lexicographic** by
  `(cost, T2, A, f)` (stable argsort on the C-ordered flat cost array).
- Around each coarse candidate, use local bounds **centered on the candidate**
  and **clipped to the global bounds**; local half-widths `T2 ± 6 µs`,
  `A ± 0.10`, `f ± 0.03 MHz`.
- **Local steps:** `T2 = 0.2 µs`, `A = 0.02`, `f = 0.001 MHz` (≤ 40,931 nodes
  per candidate; ≤ 122,793 per trace for 3 candidates).

### 1.6 T2-only fits (envelope_only and oracle)

Both use a **fine T2 grid** `40…120 µs` step **0.2 µs** (401 pts):
- **envelope_only:** model `= exp(-tau/T2)`.
- **oracle:** model `= exp(-tau/T2) * (1 - A_true * sin(pi*f_true*tau)**2)`,
  with `A_true = 0.30`, `f_true = 0.5` fixed.

### 1.7 Uncertainty method

**Empirical Monte Carlo spread** across the **40 independent seeded noise
trials** per case. Reported per parameter: mean bias, standard deviation,
relative std, 2.5 / 97.5 percentiles, and boundary-hit fraction (fraction of
trials at a bound). **This is not a bootstrap and not a confidence interval for
real hardware.**

### 1.8 Diagnostic criterion (diagnostic only)

For each fitted parameter we report a **diagnostic** label (no pass/fail gating,
no cherry-picking):

```
diagnostic_consistent  iff  |mean bias| <= max(0.02 * truth_scale, 2 * std / sqrt(N))
                        and boundary_hit_fraction <= 0.05
```

with `truth_scale` = 80 µs (T2), 0.30 (A), 0.5 MHz (f). Otherwise
`diagnostic_check`. This is a **descriptive flag only**.

### 1.9 Alias negative control — declared analysis

For the deliberately aliased case we **must not interpret fitted A/f**. We will
quantify non-identifiability via:

- the **sample-level modulation factor at the true `f`** (`1 - A_true·sin²(π f_true τ)`)
  — expect it identically 1 (spread 0);
- **parameter spreads and boundary-hit fractions** for `A` and `f`;
- the number of **equal-profile candidates** (coarse nodes tied at the min cost).

`T2` can still be estimable from the exponential trace even though `A/f` are not.

### 1.10 Runtime cap and trial-reduction rule

Total wall-clock **cap = 60 s**. Before fitting, the driver times **one trial**
of the heaviest case and projects the full-run time; if the projection exceeds
the cap it **reduces the trial count only** (never the grid), and records the
changed design (`trials_requested`, `trials_used`, `design_reduced`,
`projected_seconds`, `runtime_seconds`) in metadata. Preference is to **keep 40**.

### 1.11 Fit method (vectorized, no optimizer library)

For a trace `y` and grids, the joint SSE is computed in closed form using the
factorization `m = E(T2)·(1 - A·S(f))`:

```
SSE(T2,A,f) = Σ y² − 2·Σ yE + Σ E² + 2A·Σ yE·S − 2A·Σ E²·S + A²·Σ E²·S²
```

so no model matrix is materialized. Argmin over the grid; ties broken
lexicographically.

---

## 2. Deliverables

| file | role |
|---|---|
| `joint_fit_study.py` | generator, vectorized joint grid+multistart fit, T2-only fits, metrics, deterministic export, runtime guard. |
| `test_joint_modulation_fit.py` | focused `unittest` suite. |
| `out/joint_trials.csv` | per-trial estimates for every case × model. |
| `out/joint_metrics.csv` | summary metrics + diagnostic per case × model × parameter. |
| `out/truth_traces.csv` | clean (noiseless) synthetic truth per case. |
| `out/JOINT_METADATA.json` | machine-readable config, grids, bounds, runtime, design-reduction record. |
| `out/JOINT_SUMMARY.md` | readable design + results. |

## 3. Exact commands

```bash
cd reconstruction_draft_2026-10-17/rt_vsi_echo_model/joint_modulation_fit

python3 -m unittest -v test_joint_modulation_fit
python3 joint_fit_study.py            # writes ./out
```

## 4. Limits / scope

- **Synthetic only**; toy additive i.i.d. Gaussian noise — not a lab noise model.
- **oracle** is an optimistic ceiling, not a realizable procedure.
- On the **alias-control** case, `A` and `f` are **unidentifiable**; fitted
  values are meaningless and must not be interpreted.
- No hardware parameter claims; no experimental data; no external calibration.
- Single-exponential envelope; no bath/temperature/device effects.
- Diagnostic flags are descriptive only.

---

## 5. Results (filled after the run)

Run result: **18/18 tests pass**; full study **40 trials used (not reduced)**,
wall clock **≈ 5.7 s** (cap 60 s), resident set **≈ 50 MB**. All data artifacts
reproduce **byte-identically**; only timing fields (`runtime_seconds`,
`trials.projected_seconds`) vary between runs.

### 5.1 Alias-safe case (resolved modulation)

| model | σ | T2 bias (µs) | T2 std (µs) | T2 rel std | A std | f std | diagnostic |
|---|---|---|---|---|---|---|---|
| joint | 0.02 | −0.03 | 0.195 | 0.24 % | 0.000 | 0.000 | consistent |
| envelope_only | 0.02 | **−13.195** | 0.160 | 0.20 % | — | — | **check** |
| oracle | 0.02 | −0.03 | 0.195 | 0.24 % | — | — | consistent |
| joint | 0.10 | +0.08 | 1.262 | 1.58 % | 0.013 | 0.00023 | consistent |
| envelope_only | 0.10 | **−13.170** | 0.771 | 0.96 % | — | — | **check** |
| oracle | 0.10 | +0.01 | 0.998 | 1.25 % | — | — | consistent |

- With modulation **resolved**, the **joint** fit recovers `A≈0.30`, `f≈0.50`
  (σ=0.02: exactly on the grid; σ=0.10: `A` std 0.013, `f` std 0.00023).
- **envelope_only** is misspecified and **biased low by ≈ −13.2 µs**
  (−16.5 %), flagged `diagnostic_check` at both noise levels.
- **oracle** ≈ joint here, which is expected *because* the joint fit already
  recovers `A,f`; the oracle remains an optimistic ceiling, not a procedure.

> **Transparency note — zero empirical `A`/`f` spreads (grid quantization).**
> The zero empirical standard deviations for `A` and `f` in the
> `alias_safe_sigma0.02` joint row (`A std = 0.000`, `f std = 0.000`) are not a
> statement of zero uncertainty. They arise because **all 40 estimates land on
> the same discrete local-refinement grid points** at the reported precision
> (`A` step 0.02, `f` step 0.001 MHz; see §1.5), so the spread is quantized to
> zero. This is **grid quantization**, and it **must not be interpreted as zero
> physical/parameter uncertainty**. It is one reason to treat the reported
> empirical Monte Carlo spreads as **grid-limited** (lower bounds bounded by the
> refinement steps), alongside the deliberately coarse search grid.

### 5.2 Alias-control case (deliberately aliased) — honest negative result

At the true `f` the **sample-level modulation factor is identically 1**
(`min = max = 1`, `std = 0`), i.e. the modulation is **invisible** at the
2 µs cadence — `A` and `f` are **not identifiable**. Fitted values must not be
interpreted.

| model | σ | T2 bias (µs) | T2 std (µs) | A mean (bnd) | f mean (bnd) | A/f diagnostic |
|---|---|---|---|---|---|---|
| joint | 0.02 | +0.645 | 0.756 | 0.016 (22.5 %) | 0.334 (27.5 %) | **check / check** |
| envelope_only | 0.02 | −0.05 | 0.580 | — | — | consistent |
| oracle | 0.02 | −0.05 | 0.580 | — | — | consistent |
| joint | 0.10 | **+3.435** | 3.251 | 0.077 (5 %) | 0.444 (5 %) | **check / check** |
| envelope_only | 0.10 | −0.10 | 2.812 | — | — | consistent |
| oracle | 0.10 | −0.10 | 2.812 | — | — | consistent |

- **T2 remains estimable** from the exponential trace (`envelope_only` bias
  −0.05 / −0.10 µs; oracle identical, since the oracle modulation is also
  invisible here).
- `A` is **pinned near its lower bound** (mean 0.016 / 0.077; boundary-hit
  fraction 22.5 % / 5 %) and `f` is widely spread with boundary hits
  (up to 27.5 %) — the diagnostic flags both as `check`.
- **Equal-profile structure (noiseless):** the coarse minimum has **47** tied
  candidates = `{A = 0, any f}` (41) ∪ `{f = 0.5, any A}` (7) − 1, versus a
  **unique** minimum (1 tie) on the alias-safe case. With added noise the
  *exact* tie set shrinks (7 → 2 at the 1e-9 tolerance), so the primary
  non-identifiability evidence is the identically-1 modulation factor plus the
  `A/f` spreads and boundary hits, not the tie count alone.
- **Honest cost of over-parameterisation:** at σ=0.10, freeing the
  unidentifiable `A,f` **degrades** T2 (joint bias +3.4 µs, std 3.3 µs) versus
  the plain 1-parameter envelope fit (bias −0.1 µs, std 2.8 µs). Adding
  unidentifiable parameters does not help and can hurt.

### 5.3 Overall

- On **alias-safe** sampling the joint `(T2, A, f)` model is identifiable and
  near-unbiased; a bare envelope fit is grossly biased.
- On **alias-control** sampling `A,f` are unidentifiable; only the exponential
  `T2` survives, and the joint model is not preferred.
- No pass/fail is claimed: `diagnostic_consistent` / `diagnostic_check` are
  descriptive labels from the pre-declared rule (§1.8), reported for every
  case × model × parameter without selection.
- All values are **synthetic**; no hardware parameter claim, no experimental
  data, no external calibration.

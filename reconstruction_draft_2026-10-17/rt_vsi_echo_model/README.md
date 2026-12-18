# rt_vsi_echo_model — illustrative room-temperature V2 (V_Si) echo-envelope scenarios

**STATUS: DRAFT / ILLUSTRATIVE / UNFITTED. NOT HARDWARE CALIBRATION.**

This is a small, self-contained scenario generator living under
`reconstruction_draft_2026-10-17/`. It does **not** touch, read or modify any
other project file, and it is **not** wired into any adaptive QEC / link /
memory integration. It contains **no digitized experimental data, no fitted
parameters, no confidence intervals, and no calibrated modulation values**.

---

## 1. What this models (and what it deliberately does not)

It models a room-temperature spin-echo *coherence envelope* for an **ensemble
of V2 silicon vacancies** as the product of two factors:

```
E(tau; B) = exp( -(tau / T2_scen(B))**stretch )  *  M(tau)

M(tau)    = 1 - A * [1/2 - 1/2 * cos(2 pi f tau) * D(tau)]
D(tau)    = 1                     (no damping)
          = exp(-tau / tau_mod)   (damped)
```

- **Time convention:** `tau` is the **inter-pulse delay** of the Hahn echo
  (pi/2 – tau – pi – tau), so the echo forms at total time `2 tau`. This is
  the axis Carter et al. use for echo versus delay and in their modulation
  formula. T2 here is defined against `tau`. Carter et al. quote T2 from an
  exponential fit without saying whether the exponent uses `tau` or `2 tau`,
  so the anchor values carry an unresolved factor of 2. A unit test pins the
  convention: a Larmor-frequency modulation revives at `tau = k / nu_L`.
- `0 <= A <= 1`, `f >= 0`, `T2_scen(B) > 0`, `stretch > 0`, `tau_mod > 0`.
- Undamped, `M = 1 - A sin^2(pi f tau)`. Damped, the oscillation decays and
  `M` relaxes to its mean, `1 - A/2`. (Before December 2026 the damping
  multiplied the whole `sin^2` term, so `M -> 1` and coherence wrongly
  "recovered" at long times. The tests now check the limit.)
- Bounds: `exp(...) in (0, 1]` and `M in [1 - A, 1] subset [0, 1]`, so
  `E in [0, 1]` with `E(0) = 1`.
- `stretch = 1` is the pure **exponential limit**; other values give a
  stretched exponential.
- **Field dependence of the modulation.** `NuclearSpinModulation.larmor_tracking`
  sets `f` to the ²⁹Si (−8.465 MHz/T) or ¹³C (10.708 MHz/T) Larmor frequency
  at the applied field: 0.576 MHz for ²⁹Si at 68 mT, and no modulation at zero
  field. The exported scenarios now use it. (Before December 2026 they used a
  fixed 0.5 MHz at every field from 0 to 68 mT, which is unphysical.) The
  amplitude `A` is still a fixed illustrative number, although in reality it
  shrinks as the field grows.
- **Carter's physical modulation formula** is available as `carter_eseem`.
  It takes site-resolved secular `A` and pseudo-secular `A'` couplings, uses
  field-dependent precession frequencies for the ±1/2 and ±3/2 manifolds,
  and averages over natural-abundance occupation. A unit test checks it
  against an exact two-level propagator. No site list is shipped, because the
  repository has measured `A_par` values (K25) but no `A'` values; the
  caller must supply them. One strongly mixed site can invert the echo, so
  this factor lies in `[-1, 1]`.
- **Double-counting warning.** Carter attributes the fast low-field echo
  decay to interference among many nuclear modulation frequencies. The linear
  `T2_scen(B)` here absorbs that decay into the envelope. If you combine it
  with `carter_eseem`, use a field-independent envelope, or the low-field
  decay is counted twice.

It does **not** fit anything, does **not** digitize Carter or Widmann, and
must **not** be read as a device model or a "long-coherence advantage".

---

## 2. Provenance

### 2.1 Measured anchor — Carter et al. (ensemble V2, room temperature)

- **S. G. Carter et al., Phys. Rev. B 92, 161202(R) (2015)**
- DOI: `10.1103/PhysRevB.92.161202`
- Accepted arXiv: <https://arxiv.org/abs/1506.05641>
- **System:** room-temperature **ensemble** of V2 silicon vacancies (V_Si) in
  4H-SiC. The paper assigns its ODMR lines to V2.
- **Measured:** spin-echo **T2 below 10 µs at low field, rising to ~80 µs at
  68 mT** over a field sweep; the echo envelope is **modulated**, the modulation
  is attributed to **nuclear spins**, and it is described by a model.
- **Used here for:** a *shape anchor only* — the two field-dependent T2
  endpoints and the presence of modulation. The curve is **not** a fit.

### 2.2 Separate reference — Widmann et al. (single V2, room temperature)

- **M. Widmann et al., Nature Materials 14, 164–168 (2015)**
- DOI: `10.1038/nmat4145`
- Accepted arXiv: <https://arxiv.org/abs/1407.0180>
- **System:** room-temperature **single V2** silicon vacancies (V_Si) in 4H-SiC.
  (Earlier versions of this README and the code mislabelled this as a
  divacancy. Both anchors are V2; they differ in being an ensemble versus
  single centres, not in the defect.)
- **Measured:** **T1 = 500 µs**; the Hahn-echo trace is **too modulated for a
  conclusive T2**; a **revival near 160 µs is only a lower bound**; **~1 ms is
  only an upper-limit estimate derived from T1**.
- **Used here for:** a **separate, bounds-only reference**
  (`widmann_reference()`). It is **never** an ensemble curve point and
  **never** a measured T2, because single-centre and ensemble coherence are
  different quantities. The code has a unit test proving the ensemble curves
  are independent of the Widmann constants.

> These two references are **EXTERNAL-LITERATURE** with respect to the local
> repo ledger: they were **independently checked by the reviewer** and are **not
> in the local `sic_implant_anneal_sim/sources.md`**. They are recorded here as
> supplied; the authors of this scenario did not re-read the papers.

---

## 3. Every parameter (units, default, status)

**Envelope / field scenario — `FieldT2Scenario` (illustrative, unfitted):**

| parameter | units | default | meaning / status |
|---|---|---|---|
| `field_ref_mt` | mT | `68.0` | highest measured field (Carter endpoint). Measured field value. |
| `t2_at_ref_us` | µs | `80.0` | T2 at the reference field. Matches Carter "~80 µs at 68 mT". Scenario input. |
| `t2_at_low_field_us` | µs | `8.0` | T2 at zero field. **Chosen below** Carter's "<10 µs" bound. Scenario choice, **not** a measurement. |
| `stretch` | – | `1.0` | stretched-exponential exponent; `1.0` = pure exponential limit. Scenario input. |
| shape | – | straight line | clamped linear interpolation between the two endpoints; **not a fit**; **no extrapolation** beyond `field_ref_mt`. |

**Modulation — `NuclearSpinModulation` (illustrative, uncalibrated):**

| parameter | units | default | meaning / status |
|---|---|---|---|
| `amplitude` (`A`) | – | `0.0` | modulation depth in `[0, 1]`; `0` disables modulation. **Uncalibrated.** |
| `frequency_mhz` (`f`) | MHz | `0.5` (class default); ²⁹Si Larmor in the exports | modulation frequency against `tau`. The class default is an arbitrary value; `larmor_tracking(field)` sets `f = |γ|B`, which the exported scenarios use. |
| `damping_us` (`tau_mod`) | µs | `None` | optional exponential damping of the oscillatory part; `M` then relaxes to `1 - A/2`. `None` = undamped. **Uncalibrated.** |

**Fixed grid (export):** `tau` = 0 → 200 µs, 2001 points; fields =
`[0, 17, 34, 51, 68]` mT; `stretch = 1.0`.

---

## 4. Files

| file | role |
|---|---|
| `rt_vsi_echo.py` | model: `FieldT2Scenario`, `NuclearSpinModulation` (with `larmor_tracking`), `CarterSite`, `carter_eseem`, `coherence_envelope`, `modulation_values`, `simulate` (scalar, paired or `grid=True` fields), `widmann_reference`. |
| `test_rt_vsi_echo.py` | 29 `unittest` cases (zero modulation, exponential limit, physical bounds, damped long-time limit, Larmor tracking and the `tau` convention, `simulate` shapes, Carter ESEEM against an exact propagator, reproducibility, validation, Widmann separation). |
| `export_scenarios.py` | deterministic CSV/JSON/MD export into `./out`. |
| `out/rt_vsi_scenarios.csv` | long-format curves (30,015 rows) with a `#` disclaimer header. |
| `out/rt_vsi_scenario_summary.csv` | per-scenario/per-field summary + echo at 1/10/100/200 µs. |
| `out/SCENARIO_METADATA.json` | machine-readable parameters, provenance, disclaimers. |
| `out/SCENARIO_METADATA.md` | human-readable version of the above. |

---

## 5. How to run

Dependencies: **NumPy only** (SciPy is optional and not required; pytest is not
required). No installs needed.

```bash
cd reconstruction_draft_2026-10-17/rt_vsi_echo_model

# unit tests (stdlib unittest)
python3 -m unittest -v test_rt_vsi_echo

# deterministic scenario export (writes ./out)
python3 export_scenarios.py
python3 export_scenarios.py --out /some/other/dir   # optional
```

---

## 6. Validation performed here (and its limits)

Checks enforced by the unit tests and confirmed by independent inspection of
the exported CSV:

- **Zero modulation:** with `A = 0` (or `f = 0`), `M ≡ 1` and `echo ≡ envelope`.
- **Exponential limit:** with `stretch = 1`, `envelope = exp(-tau/T2)` exactly;
  `envelope(0) = 1`; envelope monotone non-increasing.
- **Coherence physical bounds:** for many parameter combinations,
  `envelope ∈ (0, 1]`, `M ∈ [1-A, 1]`, `echo ∈ [0, 1]`, `echo(0) = 1`
  (full-CSV check: 30,015 rows, 0 out-of-bounds).
- **Synthetic reproducibility:** repeated computation is bit-identical, and two
  exports are **byte-identical** (`sha256` match across runs) with the same
  NumPy version. The metadata JSON records the NumPy version, so it differs
  between NumPy versions.
- **No extrapolation:** T2 is clamped beyond `field_ref_mt`.
- **Widmann separation:** disjoint bounds-only reference; V_Si curves provably
  unchanged when the Widmann constants are perturbed.

**Limits — read before any use:**

1. These curves are **illustrative / unfitted scenarios**, not calibration, not
   a fit, not a device model. Do not cite them as data.
2. `t2_at_low_field_us = 8 µs` and all `NuclearSpinModulation` values are
   **arbitrary bounded choices**; no measured modulation parameter is used.
3. **Do not extrapolate** beyond the measured temperatures/fields (RT only; up
   to 68 mT here).
4. The single-V2 Widmann numbers are **bounds only** (`T1 = 500 µs`; revival
   ~160 µs lower bound; ~1 ms upper-limit from T1). Do **not** promote ~1 ms to
   a measured T2.
5. This is an **ensemble** of V2 centres, not a single device, and it is **not** an
   optical-attempt / nuclear-memory channel. It must **not** be fed into any
   adaptive decoding/retry without device-matched calibration and explicit
   checks.
6. It supplies **no** temperature dependence (single RT point) and **no**
   logical-operation performance.

---

## 7. Remaining gaps (require new device measurements)

- Device-matched RT parameters for the **optical-attempt / nuclear-memory**
  channel (this model does not provide one).
- A **broad temperature sweep** (only RT is anchored).
- **Logical-operation** performance at RT.
- Calibrated nuclear-spin modulation parameters and any RT single-defect T2.

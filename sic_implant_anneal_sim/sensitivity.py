
"""
sensitivity.py

Step 9 of the procedure in OPTIMIZATION.md, which had been specified but never
run: sweep every weakly-constrained parameter and record which conclusions
survive. Until this is done, "the window-non-overlap result is robust but the
dose ceiling is not" is a claim about the model rather than a result from it.

Method: one-at-a-time sweeps over each uncertain parameter's plausible range,
plus a joint Monte Carlo (log-uniform where the uncertainty is multiplicative)
to get the combined spread. Conclusions are then classified as INVARIANT,
ROBUST (holds across the whole sweep), or FRAGILE (changes sign or order of
magnitude).

Run with:  python sensitivity.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

import implantation as imp
import annealing as ann
import coherence_link as cl
import emitter_yield as ey
import creation_routes as cr

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
os.makedirs(OUT_DIR, exist_ok=True)
RNG = np.random.default_rng(20260921)

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_MAIN, C_ALT, C_FLAG, C_GREY = "#1b2a49", "#0b7d8c", "#b0530a", "#9aa0a6"

SPECIES, ENERGY_KEV, DEPTH_NM, DOSE_REF = imp.COMMON_SPECIES["Al"], 180.0, 200.0, 1e14
T_CEIL, T_MAX_S = ann.DEFECT_ANNEAL_CEILING_C["VSi"], 3600 * 4
K_B = 8.617333e-5
# Base projected range, computed once: the range_scale parameter below is a
# pure multiplier on it, so the stopping integral need not be re-run per sample.
RP_BASE, _ = imp.projected_range_nm(ENERGY_KEV, SPECIES)
ND_BASE = imp.displacements_per_ion(ENERGY_KEV, SPECIES, 1.0)   # per unit E_d

NOMINAL = dict(E_d=imp.SIC_DISPLACEMENT_ENERGY_EV, Y=cl.PARAMAGNETIC_YIELD_PER_DISPLACEMENT,
               a=ey.YIELD_EXPONENT_A, kappa=cl.KAPPA_ION_S1_CM3,
               broadening=1.6, range_scale=1.0, completion=0.95)

# (low, high, log-sampled?, human label)
RANGES = {
    "E_d":         (20.0, 35.0, False, "displacement energy $E_d$, 20-35 eV"),
    "Y":           (NOMINAL["Y"] / 10, NOMINAL["Y"] * 10, True, "paramagnetic yield, ×/÷10"),
    "a":           (0.30, 0.45, False, "yield exponent $a$, 0.30-0.45"),
    "kappa":       (8.21e-11, 9.92e-11, False, r"$\kappa_{ion}$, two-point spread"),
    "broadening":  (1.2, 2.0, False, "damage broadening, 1.2-2.0"),
    "range_scale": (0.80, 1.25, False, "range normalization, ±20%"),
    "completion":  (0.80, 0.99, False, "stage-1 completion convention"),
}


def refit_stage1(completion):
    """Refit stage 1 to the Kasper 500 C / 120 min point under a given convention."""
    T2_p, T2_before, T2_after = 48e-6, 7.6e-6 / 2.5, 7.6e-6
    ratio = (1 / T2_after - 1 / T2_p) / (1 / T2_before - 1 / T2_p)
    k1 = -np.log(1 - completion) / 7200.0
    f1 = (1 - ratio) / completion
    Ea1 = 1.4
    nu1 = k1 / np.exp(-Ea1 / (K_B * 773.15))
    return [ann.RecoveryStage(f1, Ea1, nu1),
            ann.RecoveryStage(1 - f1, 3.2, 5.65e4)]


def evaluate(p):
    """Run the whole chain for one parameter set; return the outcomes of interest."""
    Rp = RP_BASE * p["range_scale"]
    sigma_nm = p["broadening"] * 0.35 * Rp
    N_d = ND_BASE / p["E_d"]
    peak = N_d * DOSE_REF / (np.sqrt(2 * np.pi) * sigma_nm * 1e-7 * imp.SIC_ATOMIC_DENSITY_CM3)
    dpa_200 = peak * np.exp(-0.5 * ((DEPTH_NM - 0.8 * Rp) / sigma_nm) ** 2)

    stages = refit_stage1(p["completion"])
    f_res = ann.remaining_damage_fraction(T_CEIL, T_MAX_S, stages)

    kappa_dpa = p["kappa"] * p["Y"] * imp.SIC_ATOMIC_DENSITY_CM3
    T2_full = 1.0 / (1.0 / cl.T2_PRISTINE_S + kappa_dpa * dpa_200 * f_res)

    half = 0.5 * cl.T2_PRISTINE_S
    budget = (1.0 / half - 1.0 / cl.T2_PRISTINE_S) / kappa_dpa
    max_dose = budget / f_res / (dpa_200 / DOSE_REF)

    B = kappa_dpa * (dpa_200 / DOSE_REF) * f_res
    ab = p["a"] * 0.5
    dose_star = (ab / (1 - ab)) / (cl.T2_PRISTINE_S * B)
    T2_star = cl.T2_PRISTINE_S * (1 - ab)

    # Is there ANY anneal in the V_Si-safe box reaching half-pristine T2 at full dose?
    best_f = min(ann.remaining_damage_fraction(T, t, stages)
                 for T in (300.0, 400.0, T_CEIL) for t in (600.0, 3600.0, T_MAX_S))
    T2_best_in_box = 1.0 / (1.0 / cl.T2_PRISTINE_S + kappa_dpa * dpa_200 * best_f)
    return dict(dpa_200=dpa_200, f_res=f_res, T2_full_us=T2_full * 1e6,
                max_dose=max_dose, dose_star=dose_star, T2_star_us=T2_star * 1e6,
                window_ok=bool(T2_best_in_box >= half), T2_box_us=T2_best_in_box * 1e6)


base = evaluate(NOMINAL)
print("Nominal model:")
for k, v in base.items():
    print(f"  {k:12s} {v}")

# ---------------------------------------------------------------------------
# One-at-a-time sweeps
# ---------------------------------------------------------------------------
print("\nOne-at-a-time sweeps (each parameter over its plausible range):")
print(f"{'parameter':<14}{'max dose (cm^-2)':>26}{'T2* (us)':>14}{'T2 @1e14 (us)':>16}  window?")
oat = {}
for name, (lo, hi, _, _) in RANGES.items():
    outs = []
    for val in (lo, hi):
        p = dict(NOMINAL); p[name] = val
        outs.append(evaluate(p))
    oat[name] = outs
    print(f"{name:<14}{outs[0]['max_dose']:>11.2e} - {outs[1]['max_dose']:<11.2e}"
          f"{min(o['T2_star_us'] for o in outs):>6.1f} -{max(o['T2_star_us'] for o in outs):>6.1f}"
          f"{min(o['T2_full_us'] for o in outs):>8.3f} -{max(o['T2_full_us'] for o in outs):>6.3f}"
          f"   {'yes' if any(o['window_ok'] for o in outs) else 'NO'}")

# ---------------------------------------------------------------------------
# Joint Monte Carlo
# ---------------------------------------------------------------------------
N = 4000
samples = []
for _ in range(N):
    p = {}
    for name, (lo, hi, logsamp, _) in RANGES.items():
        p[name] = (np.exp(RNG.uniform(np.log(lo), np.log(hi))) if logsamp
                   else RNG.uniform(lo, hi))
    samples.append(evaluate(p))

def pct(key, qs=(5, 50, 95)):
    return np.percentile([s[key] for s in samples], qs)

print(f"\nJoint Monte Carlo, all parameters varied simultaneously (N = {N}):")
for key, unit, fmt in [("max_dose", "cm^-2", "{:.2e}"), ("dose_star", "cm^-2", "{:.2e}"),
                       ("T2_full_us", "us", "{:.4f}"), ("T2_star_us", "us", "{:.2f}"),
                       ("f_res", "-", "{:.3f}")]:
    p5, p50, p95 = pct(key)
    print(f"  {key:<12} 5th {fmt.format(p5):>12}   median {fmt.format(p50):>12}   "
          f"95th {fmt.format(p95):>12}  {unit}")
frac_window = np.mean([s["window_ok"] for s in samples])
print(f"  window_ok    fraction of samples where the V_Si-safe box reaches "
      f"half-pristine T2 at 1e14 cm^-2: {frac_window:.3%}")
print(f"  T2 in box at 1e14: median {np.median([s['T2_box_us'] for s in samples]):.4f} us "
      f"vs {cl.T2_PRISTINE_S*1e6/2:.0f} us needed")

# ---------------------------------------------------------------------------
# Verdicts
# ---------------------------------------------------------------------------
print("\nVERDICTS")
md = pct("max_dose"); ds = pct("dose_star"); ts = pct("T2_star_us")
print(f"  INVARIANT  design rule T2* = T2_pristine(1 - a*beta): depends only on a and beta.")
print(f"             Across the full joint sweep T2* spans {ts[0]:.1f}-{ts[2]:.1f} us, and that")
print(f"             spread comes ENTIRELY from a; the other six parameters move it not at all.")
print(f"  INVARIANT  electron route advantage = {cr.route_advantage():.1f}x: no swept parameter enters it,")
print(f"             but it divides a measured electron kappa by kappa_ion fitted here from proton")
print(f"             data, so it carries that fit's uncertainty (roughly -35% to +55%).")
print(f"  INVARIANT  divacancy formation floor ({ann.DEFECT_ANNEAL_FLOOR_C['divacancy']:.0f} C) lies above the")
print(f"             conservative V_Si ceiling ({ann.DEFECT_ANNEAL_CEILING_C['VSi']:.0f} C, a lower bound); neither is swept.")
print(f"  ROBUST*    window non-overlap: {1-frac_window:.1%} of samples cannot reach half-pristine")
print(f"             T2 anywhere in the V_Si-safe box at 1e14 cm^-2. Best-case T2 in the box")
print(f"             stays ~{np.percentile([s['T2_box_us'] for s in samples], 95):.2f} us at the 95th percentile against 24 us needed.")
print(f"             *In the model only: at 1e14 cm^-2 the defect density is ~1000x beyond the")
print(f"             calibrated range, so this is a trend, not a prediction.")
print(f"  ROBUST     a dose ceiling far below device-processing doses exists: 95th percentile")
print(f"             {md[2]:.1e} cm^-2, still {DOSE_REF/md[2]:.0f}x below 1e14.")
print(f"  FRAGILE    the ceiling's VALUE spans {md[0]:.1e} to {md[2]:.1e} cm^-2 "
      f"({md[2]/md[0]:.0f}x).")
print(f"  FRAGILE    the optimal dose spans {ds[0]:.1e} to {ds[2]:.1e} cm^-2 "
      f"({ds[2]/ds[0]:.0f}x). Calibrate it experimentally; do not quote it as a recipe.")

# ---------------------------------------------------------------------------
# Figure: what moves the dose ceiling, and what leaves the design rule alone
# ---------------------------------------------------------------------------
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.0))

order = sorted(RANGES, key=lambda n: -abs(np.log10(oat[n][1]["max_dose"] / oat[n][0]["max_dose"])))
ypos = np.arange(len(order))
for i, name in enumerate(order):
    lo_v, hi_v = oat[name][0]["max_dose"], oat[name][1]["max_dose"]
    if max(lo_v, hi_v) / min(lo_v, hi_v) < 1.02:
        # genuinely no effect: a visible dot, so it reads as zero rather than missing
        axA.plot([base["max_dose"]], [i], "o", color=C_MAIN, ms=4)
        axA.annotate("no effect", xy=(base["max_dose"] * 1.25, i), fontsize=6.5,
                     color=C_GREY, va="center")
    else:
        axA.plot([min(lo_v, hi_v), max(lo_v, hi_v)], [i, i], color=C_MAIN, lw=4,
                 solid_capstyle="butt")
axA.axvline(base["max_dose"], color=C_FLAG, lw=1.2, ls="--")
axA.annotate("nominal", xy=(base["max_dose"] * 1.12, len(order) - 0.55),
             fontsize=7, color=C_FLAG)
axA.set_yticks(ypos)
axA.set_yticklabels([RANGES[n][3] for n in order])
axA.set_xscale("log")
axA.set_xlabel("Max dose for $T_2 \\geq$ 24 µs (cm$^{-2}$)")
axA.set_title("What moves the dose ceiling")
axA.margins(y=0.08)

for name, colour, lab, dash in [("a", C_ALT, "yield exponent $a$", None),
                                ("Y", C_GREY, "paramagnetic yield", (6, 2)),
                                ("E_d", C_FLAG, "displacement energy", (2, 2))]:
    lo, hi, logs, _ = RANGES[name]
    vals = np.geomspace(lo, hi, 40) if logs else np.linspace(lo, hi, 40)
    ys = []
    for v in vals:
        p = dict(NOMINAL); p[name] = v
        ys.append(evaluate(p)["T2_star_us"])
    style = {"color": colour}
    if dash:
        # these two are exactly coincident and flat - distinct dashes keep both visible
        style["dashes"] = dash
    axB.plot(np.linspace(0, 1, 40), ys, label=lab, **style)
axB.set_xlabel("Parameter position within its plausible range")
axB.set_ylabel("Optimal $T_2$ target (µs)")
axB.set_title("Only $a$ moves the design rule")
axB.set_ylim(36, 43)
axB.legend(loc="center left")

for ax, letter in ((axA, "a"), (axB, "b")):
    ax.text(-0.16, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.subplots_adjust(wspace=0.45)
fig.savefig(os.path.join(OUT_DIR, "sensitivity.png"))
plt.close(fig)
print(f"\nFigure written to {os.path.join(OUT_DIR, 'sensitivity.png')}")


"""
run_optimization.py

Main runnable analysis script. Ties together implantation.py, annealing.py and
coherence_link.py to answer a concrete process question:

    "For a V_Si qubit intended to sit at ~200 nm depth in 4H-SiC, what implant
    and anneal conditions maximize its spin coherence?"

The answer this model gives is not the one the project originally expected. The
coherence link is now calibrated to measured data (Kasper et al. 2020; see
calibrate_coherence.py), and that calibration brings in a constraint the earlier
version ignored: V_Si is itself destroyed by annealing above ~500 C, while
meaningful lattice recovery in this damage model does not begin until far higher
temperatures. Those two windows do not overlap. The optimization therefore
resolves to a limit on implant DOSE rather than a choice of anneal recipe.

Produces:
  1. damage_profiles_annealing.png - depth-resolved damage, before/after anneal
  2. optimization_map.png          - T2 at the target depth over (temperature, time),
                                     with the defect-survival ceiling overlaid
  3. coherence_vs_depth.png        - T1 and T2 vs depth for the accessible process

Run with:  python run_optimization.py
Requires: numpy, matplotlib.
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from implantation import (COMMON_SPECIES, damage_profile_dpa, displacements_per_ion,
                          AMORPHIZATION_THRESHOLD_DPA)
from annealing import (remaining_damage_fraction, anneal_damage_profile,
                       DEFECT_ANNEAL_CEILING_C, anneal_window_C)
from coherence_link import (T2_seconds, T1_seconds, damage_for_target_T2,
                            T2_PRISTINE_S, T1_INTRINSIC_S)

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

# Plot styling: three font sizes mapped to role, no chart junk.
mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_IMPLANT, C_SAFE, C_UNSAFE, C_LIMIT = "#1b2a49", "#0b7d8c", "#b0530a", "#9aa0a6"

# ---------------------------------------------------------------------------
# 1. Implant scenario
# ---------------------------------------------------------------------------
species = COMMON_SPECIES["Al"]
energy_keV = 180.0
dose_cm2 = 1e14
DEFECT = "VSi"
CEILING_C = DEFECT_ANNEAL_CEILING_C[DEFECT]

depth_nm = np.linspace(0, 600, 601)
damage_as_implanted = damage_profile_dpa(depth_nm, dose_cm2, energy_keV, species)

target_depth_nm = 200.0
target_idx = int(np.argmin(np.abs(depth_nm - target_depth_nm)))
dpa_target = float(damage_as_implanted[target_idx])

print(f"Implant: {species.name}, {energy_keV:.0f} keV, dose {dose_cm2:.1e} cm^-2")
print(f"  NRT displacements     : {displacements_per_ion(energy_keV, species):.0f} per ion")
print(f"  peak damage           : {damage_as_implanted.max():.4f} dpa "
      f"at {depth_nm[int(damage_as_implanted.argmax())]:.0f} nm")
print(f"  damage at {target_depth_nm:.0f} nm     : {dpa_target:.4f} dpa")
print(f"  amorphization threshold: {AMORPHIZATION_THRESHOLD_DPA} dpa "
      f"-> reached at dose {dose_cm2 * AMORPHIZATION_THRESHOLD_DPA / damage_as_implanted.max():.2e} cm^-2")

# ---------------------------------------------------------------------------
# 2. Candidate anneals, flagged by whether the qubit survives them
# ---------------------------------------------------------------------------
candidates = [
    (500, 3600 * 4),   # ceiling of the V_Si-safe window
    (900, 1800),
    (1200, 1800),
    (1600, 1800),      # standard SiC dopant-activation anneal
    (1600, 3600 * 4),
]

print(f"\nAnneal conditions ({DEFECT} known to survive {CEILING_C:.0f} C; a lower bound, V2 also survives 600 C/30 min):")
fig, ax = plt.subplots(figsize=(3.6, 2.7))
ax.plot(depth_nm, damage_as_implanted, color=C_IMPLANT, label="as-implanted")
for T, t in candidates:
    frac = remaining_damage_fraction(T, t)
    safe = T <= CEILING_C
    print(f"  {T:5.0f} C, {t/60:5.0f} min -> {100*frac:5.1f}% damage remains"
          f"   [{'qubit survives' if safe else 'above conservative ceiling'}]")
    if T in (500, 1600):
        prof = anneal_damage_profile(damage_as_implanted, T, t)
        shade = C_SAFE if safe else ("#e08a3c" if t < 3600 else C_UNSAFE)
        style = {"color": shade}
        if not safe:
            style["dashes"] = (5, 2) if t < 3600 else (2, 1.5)
        ax.plot(depth_nm, prof, label=f"{T} °C, {t/60:.0f} min"
                + ("" if safe else " — destroys $V_{Si}$"), **style)
ax.axvline(target_depth_nm, color=C_LIMIT, lw=0.8, zorder=0)
ax.annotate("qubit depth", xy=(target_depth_nm - 6, 0.0065), rotation=90,
            fontsize=7, color=C_LIMIT, ha="right", va="bottom")
ax.set_xlabel("Depth (nm)")
ax.set_ylabel("Displacement damage (dpa)")
ax.set_title("Only the qubit-destroying anneal removes the damage")
ax.margins(0.04)
ax.legend(loc="upper right")
fig.savefig(os.path.join(OUT_DIR, "damage_profiles_annealing.png"))
plt.close(fig)

# ---------------------------------------------------------------------------
# 3. Optimization map: T2 at the target depth over (temperature, time)
# ---------------------------------------------------------------------------
temps = np.linspace(300, 1700, 141)
times = np.geomspace(60, 3600 * 8, 121)
frac_map = np.array([[remaining_damage_fraction(T, t) for t in times] for T in temps])
T2_map_us = T2_seconds(dpa_target * frac_map) * 1e6

fig, ax = plt.subplots(figsize=(4.0, 2.9))
mesh = ax.pcolormesh(times / 60, temps, T2_map_us, cmap="viridis",
                     norm=LogNorm(vmin=T2_map_us.min(), vmax=T2_PRISTINE_S * 1e6),
                     shading="auto", rasterized=True)
cb = fig.colorbar(mesh, ax=ax, pad=0.02)
cb.set_label("$T_2$ at 200 nm (µs)", fontsize=8)
cb.ax.tick_params(labelsize=6.5)
cs = ax.contour(times / 60, temps, T2_map_us, levels=[0.1, 1.0, 10.0],
                colors="white", linewidths=0.7, alpha=0.8)
ax.clabel(cs, fmt=lambda v: f"{v:g} µs", fontsize=6, inline=True)
ax.axhspan(CEILING_C, temps.max(), facecolor="none", edgecolor=C_UNSAFE,
           hatch="////", linewidth=0.0, alpha=0.55, zorder=3)
ax.axhline(CEILING_C, color=C_UNSAFE, lw=1.4, zorder=4)
ax.annotate(f"hatched: above {CEILING_C:.0f} °C ($V_{{Si}}$ ceiling, lower bound)",
            xy=(1.25, CEILING_C + 55), ha="left", fontsize=7, color=C_UNSAFE, zorder=5)
ax.annotate("accessible window", xy=(1.25, 340), fontsize=7, color="white", zorder=5)
ax.set_xscale("log")
ax.set_xlabel("Anneal time (minutes)")
ax.set_ylabel("Anneal temperature (°C)")
ax.set_title("No anneal both repairs the lattice and spares the qubit")
fig.savefig(os.path.join(OUT_DIR, "optimization_map.png"))
plt.close(fig)

# ---------------------------------------------------------------------------
# 4. Best accessible process, and what it actually buys
# ---------------------------------------------------------------------------
MAX_TIME_S = 3600 * 4
safe_mask = temps <= CEILING_C
safe_time_mask = times <= MAX_TIME_S
best_i, best_j = np.unravel_index(
    np.argmax(np.where(np.outer(safe_mask, safe_time_mask), T2_map_us, -np.inf)),
    T2_map_us.shape)
best_T, best_t, best_T2 = temps[best_i], times[best_j], T2_map_us[best_i, best_j]
print(f"\nBest anneal within the {DEFECT}-safe window and a {MAX_TIME_S/3600:.0f} h budget:")
print(f"  {best_T:.0f} C for {best_t/60:.0f} min -> residual {dpa_target*frac_map[best_i,best_j]:.3e} dpa,"
      f" T2 = {best_T2:.3f} µs  (pristine limit {T2_PRISTINE_S*1e6:.0f} µs)")
print(f"  unconstrained best on the map: {T2_map_us.max():.1f} µs at "
      f"{temps[np.unravel_index(T2_map_us.argmax(), T2_map_us.shape)[0]]:.0f} C "
      f"- outside the survival window, so not usable.")

# The optimization therefore shifts to dose.
print("\nRe-framed optimization - maximum implant dose compatible with a T2 target,")
print(f"assuming the best accessible anneal ({best_T:.0f} C, {best_t/60:.0f} min):")
frac_best = frac_map[best_i, best_j]
dpa_per_dose = dpa_target / dose_cm2
for frac_pristine in (0.9, 0.5, 0.1):
    target_T2 = frac_pristine * T2_PRISTINE_S
    allowed_residual = damage_for_target_T2(target_T2)
    max_dose = allowed_residual / frac_best / dpa_per_dose
    print(f"  T2 >= {target_T2*1e6:5.1f} µs ({frac_pristine:.0%} of pristine)"
          f" -> residual budget {allowed_residual:.2e} dpa -> max dose {max_dose:.2e} cm^-2")

# ---------------------------------------------------------------------------
# 5. Coherence vs depth for the accessible process
# ---------------------------------------------------------------------------
low_dose = 1e11
damage_low = damage_profile_dpa(depth_nm, low_dose, energy_keV, species)
residual_low = anneal_damage_profile(damage_low, best_T, best_t)
residual_ref = anneal_damage_profile(damage_as_implanted, best_T, best_t)

fig, ax = plt.subplots(figsize=(3.8, 2.8))
ax.axhline(T2_PRISTINE_S * 1e6, color=C_LIMIT, lw=1.0, ls=":")
ax.annotate("pristine $T_2$ limit, 48 µs", xy=(8, T2_PRISTINE_S * 1e6 * 1.25),
            fontsize=7, color=C_LIMIT)
ax.plot(depth_nm, T1_seconds(residual_low) * 1e6, color="#7d5ba6", lw=1.4,
        label="$T_1$ — unaffected by damage")
ax.plot(depth_nm, T2_seconds(residual_ref) * 1e6, color=C_IMPLANT,
        label=f"$T_2$, dose {dose_cm2:.0e} cm$^{{-2}}$")
ax.plot(depth_nm, T2_seconds(residual_low) * 1e6, color=C_SAFE,
        label=f"$T_2$, dose {low_dose:.0e} cm$^{{-2}}$")
ax.set_yscale("log")
ax.set_xlabel("Depth (nm)")
ax.set_ylabel("Coherence time (µs)")
ax.set_title("With annealing capped by $V_{Si}$ survival, only lower dose recovers $T_2$")
ax.margins(x=0.04)
ax.legend(loc="center left")
fig.savefig(os.path.join(OUT_DIR, "coherence_vs_depth.png"))
plt.close(fig)

dv_floor, dv_ceil = anneal_window_C("divacancy")
print(f"\nFor comparison, the divacancy: formation floor {dv_floor:.0f} C (Falk et al. 2013),")
print(f"ceiling at least {dv_ceil:.0f} C (it survives that anneal; true ceiling unsourced).")
frac_dv = remaining_damage_fraction(dv_ceil, MAX_TIME_S)
print(f"  {100*frac_dv:.1f}% damage remains after 4 h at {dv_ceil:.0f} C -> T2 = "
      f"{T2_seconds(dpa_target*frac_dv)*1e6:.3f} µs at full dose")
print(f"  Note the floor ({dv_floor:.0f} C) sits ABOVE the conservative V_Si ceiling ({CEILING_C:.0f} C,")
print(f"  a lower bound): the two defects are unlikely to share a process flow, but V_Si")
print(f"  survival at 750-900 C is not sourced either way.")
print(f"\nPlots written to: {OUT_DIR}")

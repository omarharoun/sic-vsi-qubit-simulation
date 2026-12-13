
"""
optimize_tradeoff.py

The recommended way to optimize this process. Three structural facts make the
problem far easier than a brute-force scan over (species, energy, dose,
temperature, time), and each removes a dimension:

 1. ENERGY IS NOT FREE. It is fixed by the depth requirement: invert
    0.8*Rp(E, species) = z_target. One root find, no search.

 2. THE ANNEAL OPTIMUM IS ALWAYS A CORNER. The remaining-damage fraction is
    strictly monotonically decreasing in both temperature and time, so over any
    rectangular feasible box the best anneal is the hottest allowed temperature
    for the longest allowed time. Within the V_Si-safe window the anneal also
    monotonically increases emitter yield, so both objectives agree and the
    optimum is pinned at (T_ceiling, t_max). The 2-D map in run_optimization.py
    is worth plotting to show the structure, but there is nothing to search.

 3. DAMAGE IS LINEAR IN DOSE. So with the anneal pinned, the entire problem
    collapses to ONE dimension - dose - and that 1-D problem has a closed-form
    solution (see emitter_yield.optimal_coherence_fraction).

What is left is a genuine two-objective trade-off in dose: more dose buys
emitters sublinearly and costs coherence linearly. This script computes the
Pareto front and the optimum.

Run with:  python optimize_tradeoff.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from implantation import COMMON_SPECIES, damage_profile_dpa
from annealing import remaining_damage_fraction, DEFECT_ANNEAL_CEILING_C
from coherence_link import (T2_seconds, T2_PRISTINE_S, KAPPA_ION_S1_CM3,
                             PARAMAGNETIC_YIELD_PER_DISPLACEMENT,
                             SIC_ATOMIC_DENSITY_CM3)
from emitter_yield import (emitter_density_cm3, optimal_coherence_fraction,
                            optimal_dose_cm2, YIELD_EXPONENT_A)

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_MAIN, C_B05, C_B10, C_B00, C_LIMIT = "#1b2a49", "#0b7d8c", "#b0530a", "#9aa0a6", "#9aa0a6"

# ---------------------------------------------------------------------------
# Scenario, with the anneal pinned at the corner of the feasible box
# ---------------------------------------------------------------------------
species, energy_keV, target_depth_nm, DEFECT = COMMON_SPECIES["Al"], 180.0, 200.0, "VSi"
T_anneal, t_anneal = DEFECT_ANNEAL_CEILING_C[DEFECT], 3600 * 4

f_res = remaining_damage_fraction(T_anneal, t_anneal)
dpa_per_dose = float(damage_profile_dpa(np.array([target_depth_nm]), 1e14,
                                        energy_keV, species)[0]) / 1e14
kappa_dpa = KAPPA_ION_S1_CM3 * PARAMAGNETIC_YIELD_PER_DISPLACEMENT * SIC_ATOMIC_DENSITY_CM3
B = kappa_dpa * dpa_per_dose * f_res       # added dephasing rate per unit dose

print(f"Scenario: {species.name} {energy_keV:.0f} keV into 4H-SiC, {DEFECT} at "
      f"{target_depth_nm:.0f} nm")
print(f"  anneal pinned at the corner of the feasible box: {T_anneal:.0f} C, "
      f"{t_anneal/3600:.0f} h  ({100*f_res:.1f}% of damage remains)")
print(f"  damage per unit dose at target depth : {dpa_per_dose:.3e} dpa/(cm^-2)")
print(f"  added dephasing rate per unit dose   : {B:.3e} s^-1/(cm^-2)")
print(f"  yield exponent a                     : {YIELD_EXPONENT_A:.4f}")

# ---------------------------------------------------------------------------
# The 1-D trade-off
# ---------------------------------------------------------------------------
dose = np.geomspace(1e8, 1e14, 2000)
dpa_ai = dpa_per_dose * dose                      # as-implanted, creates emitters
T2 = T2_seconds(dpa_ai * f_res)                   # residual damage, costs coherence
N_em = emitter_density_cm3(dpa_ai)

BETAS = [(0.0, "single qubit", C_B00), (0.5, r"sensing, $\sqrt{N}T_2$", C_B05),
         (1.0, r"total signal, $NT_2$", C_B10)]

print("\nOptimum by figure of merit  (design rule: T2*/T2_pristine = 1 - a*beta)")
results = []
for beta, name, colour in BETAS:
    if beta == 0:
        print(f"  beta = {beta:.1f}  {name:<22} -> degenerate: dose -> 0, "
              f"T2 -> {T2_PRISTINE_S*1e6:.0f} us, no emitters")
        results.append(None)
        continue
    frac = optimal_coherence_fraction(beta)
    d_star = optimal_dose_cm2(beta, T2_PRISTINE_S, B)
    T2_star = T2_PRISTINE_S * frac
    N_star = float(emitter_density_cm3(dpa_per_dose * d_star))
    results.append((d_star, T2_star, N_star))
    print(f"  beta = {beta:.1f}  {name:<22} -> T2* = {T2_star*1e6:5.1f} us "
          f"({100*frac:.0f}% of pristine), dose* = {d_star:.2e} cm^-2, "
          f"N_emitter = {N_star:.2e} cm^-3")

# ---------------------------------------------------------------------------
# Figure: the front, and the figure of merit that picks a point on it
# ---------------------------------------------------------------------------
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.0, 2.8))

axA.plot(N_em, T2 * 1e6, color=C_MAIN)
axA.axhline(T2_PRISTINE_S * 1e6, color=C_LIMIT, lw=1.0, ls=":")
axA.annotate("pristine $T_2$ limit", xy=(N_em[0] * 1.6, T2_PRISTINE_S * 1e6 * 1.06),
             fontsize=7, color=C_LIMIT)
LABEL_POS = {0.5: (1.15e14, 33.0), 1.0: (1.7e15, 15.0)}
for (beta, name, colour), res in zip(BETAS, results):
    if res is None:
        continue
    d_star, T2_star, N_star = res
    axA.plot([N_star], [T2_star * 1e6], "o", color=colour, ms=5, zorder=5)
    mant, exp = f"{d_star:.1e}".split("e")
    axA.annotate(f"dose {mant}$\\times10^{{{int(exp)}}}$ cm$^{{-2}}$",
                 xy=(N_star, T2_star * 1e6), xytext=LABEL_POS[beta],
                 fontsize=7, color=colour, va="center",
                 arrowprops=dict(arrowstyle="-", color=colour, lw=0.7,
                                 shrinkA=2, shrinkB=4))
axA.set_xscale("log")
axA.set_xlabel("Emitter density at 200 nm (cm$^{-3}$)")
axA.set_ylabel("$T_2$ at 200 nm (µs)")
axA.set_title("More emitters cost coherence")
axA.annotate("up and right is better", xy=(0.03, 0.06), xycoords="axes fraction",
             fontsize=6.5, color=C_LIMIT)
axA.margins(0.05)

for (beta, name, colour), res in zip(BETAS, results):
    fom = (N_em ** beta) * T2
    axB.plot(dose, fom / fom.max(), color=colour, label=f"$\\beta$ = {beta:g} — {name}")
    if res is not None:
        axB.plot([res[0]], [1.0], "o", color=colour, ms=5, zorder=5)
axB.set_xscale("log")
axB.set_xlabel("Implant dose (cm$^{-2}$)")
axB.set_ylabel("Figure of merit (normalized)")
axB.set_title("An interior optimum exists once emitters count")
axB.legend(loc="lower center")
axB.margins(0.05)

for ax, letter in ((axA, "a"), (axB, "b")):
    ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.subplots_adjust(wspace=0.34)
fig.savefig(os.path.join(OUT_DIR, "dose_tradeoff.png"))
plt.close(fig)

print("\nWhy this is the robust part of the model: the coherence fraction at the")
print("optimum depends only on a and beta. The uncertain constants (paramagnetic")
print("yield, displacement energy, annealing prefactors) move the DOSE that gets")
print("you there, not the coherence you should target. Calibrate the dose with a")
print(f"dose series bracketing {results[1][0]:.0e} cm^-2 and read the optimum off the data.")
print(f"\nPlot written to: {os.path.join(OUT_DIR, 'dose_tradeoff.png')}")

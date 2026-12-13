
"""
run_cmos_analysis.py

Scores the SiC defect-qubit process flow against CMOS thermal budgets: can
these qubits be integrated monolithically with silicon control electronics, or
must they be fabricated separately and bonded?

Run with:  python run_cmos_analysis.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from implantation import COMMON_SPECIES, damage_profile_dpa
from annealing import remaining_damage_fraction, DEFECT_ANNEAL_CEILING_C, DEFECT_ANNEAL_FLOOR_C
from coherence_link import damage_for_target_T2, T2_PRISTINE_S
from cmos_budget import (CMOS_BUDGETS, SIC_PROCESS_STEPS, recovery_within_budget,
                          max_dose_within_budget, integration_verdict,
                          defect_window_vs_budget)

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
C_OK, C_BAD, C_CMOS, C_GREY = "#0b7d8c", "#b0530a", "#1b2a49", "#9aa0a6"

SPECIES, ENERGY_KEV, DEPTH_NM = COMMON_SPECIES["Al"], 180.0, 200.0
dpa_per_dose = float(damage_profile_dpa(np.array([DEPTH_NM]), 1e14, ENERGY_KEV, SPECIES)[0]) / 1e14
budget_dpa = damage_for_target_T2(0.5 * T2_PRISTINE_S)

print("SiC defect-qubit flow versus CMOS thermal budgets")
print(f"Scenario: {SPECIES.name} {ENERGY_KEV:.0f} keV, V_Si at {DEPTH_NM:.0f} nm")
print(f"Residual-damage budget for T2 >= {0.5*T2_PRISTINE_S*1e6:.0f} µs: {budget_dpa:.2e} dpa\n")

print(f"{'thermal budget':<26}{'T (C)':>7}{'t':>9}{'damage removed':>17}{'max dose (cm^-2)':>19}")
rows = []
for name, (T, t, _) in CMOS_BUDGETS.items():
    rec = recovery_within_budget(T, t)
    dose = max_dose_within_budget(T, t, dpa_per_dose, budget_dpa)
    rows.append((name, T, t, rec, dose))
    tlab = f"{t:.0f} s" if t < 120 else f"{t/60:.0f} min"
    print(f"{name:<26}{T:>7.0f}{tlab:>9}{100*rec:>16.1f}%{dose:>19.2e}")

T_REP, t_REP = 1600.0, 14400.0
rec_rep = recovery_within_budget(T_REP, t_REP)
dose_rep = max_dose_within_budget(T_REP, t_REP, dpa_per_dose, budget_dpa)
print(f"{'(unlimited: SiC repair)':<26}{T_REP:>7.0f}{t_REP/60:>7.0f} m{100*rec_rep:>16.1f}%{dose_rep:>19.2e}")

print("\nWhich SiC steps fit which budget:")
table, repair_fits = integration_verdict()
hdr = "".join(f"{n.split()[0][:9]:>11}" for n in CMOS_BUDGETS)
print(f"{'step':<30}{hdr}")
for step, verdicts in table.items():
    marks = "".join(f"{('ok' if v else 'NO'):>11}" for v in verdicts.values())
    print(f"{step:<30}{marks}")

print("\nDefect thermal window versus CMOS ceilings:")
for defect in ("VSi", "divacancy"):
    fl, ce = DEFECT_ANNEAL_FLOOR_C[defect], DEFECT_ANNEAL_CEILING_C[defect]
    ok = [n for n, v in defect_window_vs_budget(defect).items() if v]
    print(f"  {defect:<10} window {fl:.0f}-{ce:.0f} C -> budgets landing inside it: "
          f"{', '.join(ok) if ok else 'none'}")

CEIL_MAX = max(v[0] for v in CMOS_BUDGETS.values())
CEIL_3D = CMOS_BUDGETS["Sequential 3D top tier"][0]
print("\nFINDINGS")
print(f"  1. The damage-repair anneal fits NO CMOS budget: it needs {T_REP:.0f} C, which is")
print(f"     {T_REP-CEIL_MAX:.0f} C above the most permissive ceiling considered ({CEIL_MAX:.0f} C)")
print(f"     and {T_REP-CEIL_3D:.0f} C above the sequential-3D budget ({CEIL_3D:.0f} C).")
print(f"  2. But the CMOS constraint costs surprisingly little in DOSE. Every CMOS")
print(f"     budget lands at {min(r[4] for r in rows):.1e}-{max(r[4] for r in rows):.1e} cm^-2, versus")
print(f"     {dose_rep:.1e} with unlimited annealing - a factor of only "
      f"{dose_rep/max(r[4] for r in rows):.1f}.")
print(f"     The reason: CMOS budgets can complete stage-1 recovery but cannot touch")
print(f"     stage 2, and the dose ceiling is set by the stage-2 residue either way.")
print(f"     The binding constraint is the damage floor, not the thermal budget.")
print(f"  3. V_Si's survival ceiling ({DEFECT_ANNEAL_CEILING_C['VSi']:.0f} C) and the sequential-3D")
print(f"     integration budget ({CMOS_BUDGETS['Sequential 3D top tier'][0]:.0f} C) are the same number. V_Si sits")
print(f"     exactly at the edge of monolithic-3D compatibility.")
print(f"  4. The divacancy does not: its formation floor ({DEFECT_ANNEAL_FLOOR_C['divacancy']:.0f} C) exceeds every")
print(f"     back-end budget, so divacancies could only be formed during front-end")
print(f"     processing, before any interconnect exists.")

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.4, 3.0))

steps = list(SIC_PROCESS_STEPS.items())
steps.sort(key=lambda kv: kv[1][0])
ceil_max = max(v[0] for v in CMOS_BUDGETS.values())
for i, (step, (T, t, _)) in enumerate(steps):
    ok = T <= ceil_max
    colour = C_OK if ok else C_BAD
    axA.plot([0, T], [i, i], color=C_GREY, lw=0.7, zorder=1)
    axA.plot([T], [i], "o", color=colour, ms=6, zorder=3)
    # white bbox so the label stays readable where it crosses a ceiling line
    axA.annotate(f"{T:.0f} °C", xy=(T + 70, i), fontsize=6.5, color=colour, va="center",
                 zorder=4, bbox=dict(facecolor="white", edgecolor="none", pad=0.9))
for name, (T, t, _) in CMOS_BUDGETS.items():
    axA.axvline(T, color=C_CMOS, lw=0.9, ls="--", zorder=2)
axA.annotate("CMOS ceilings\n(425, 500, 1000, 1050 °C)", xy=(1085, 0.35),
             fontsize=6.5, color=C_CMOS)
axA.set_yticks(range(len(steps)))
axA.set_yticklabels([s for s, _ in steps])
axA.set_xlabel("Process temperature (°C)")
axA.set_xlim(0, 2050)
axA.set_title("Two steps exceed every CMOS ceiling")
axA.margins(y=0.10)

labels = [r[0] for r in rows] + ["unlimited anneal"]
doses = [r[4] for r in rows] + [dose_rep]
cols = [C_CMOS] * len(rows) + [C_BAD]
for i, (lab, d, c) in enumerate(zip(labels, doses, cols)):
    axB.plot([min(doses) * 0.55, d], [i, i], color=C_GREY, lw=0.7, zorder=1)
    axB.plot([d], [i], "o", color=c, ms=6, zorder=3)
    axB.annotate(f"{d:.1e}", xy=(d * 1.18, i), fontsize=6.5, color=c, va="center")
axB.set_yticks(range(len(labels)))
axB.set_yticklabels(labels)
axB.set_xscale("log")
axB.set_xlim(min(doses) * 0.5, max(doses) * 6)
axB.set_xlabel("Max Al dose for $T_2 \\geq$ 24 µs (cm$^{-2}$)")
axB.set_title("The thermal budget is not what limits dose")
axB.margins(y=0.10)

for ax, letter in ((axA, "a"), (axB, "b")):
    ax.text(-0.30, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.subplots_adjust(wspace=0.85)
fig.savefig(os.path.join(OUT_DIR, "cmos_budget.png"))
plt.close(fig)
print(f"\nFigure written to {os.path.join(OUT_DIR, 'cmos_budget.png')}")

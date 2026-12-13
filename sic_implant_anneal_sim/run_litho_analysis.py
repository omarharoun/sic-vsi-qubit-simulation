
"""
run_litho_analysis.py

Scores lithographically aligned implantation against laser writing, on the
same cavity-coupling footing used in run_laser_analysis.py.

Run with:  python run_litho_analysis.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

import laser_writing as lw
import qubit_performance as qp
import lithographic_placement as lp
from annealing import remaining_damage_fraction

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
RNG = np.random.default_rng(20260928)
N_MC = 120_000
T_MEM = qp.MEMBRANE_THICKNESS_NM

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_INK, C_GREY, C_FS, C_UV, C_IMP, C_SA, C_FB = ("#1b2a49", "#9aa0a6", "#0b7d8c", "#b0530a",
                                                "#7d5ba6", "#2e7d32", "#c2185b")


def node_cost(p_single, sigma_xy, depth_nm=None, sigma_z=None):
    """Sites written per usable node (one defect AND coupling >= 0.5), plus median coupling."""
    x = RNG.normal(0, sigma_xy, N_MC)
    y = RNG.normal(0, sigma_xy, N_MC)
    if depth_nm is None:                      # laser routes: truncated Gaussian about mid-plane
        _, _, z = lw.sample_positions(N_MC, 1.0, sigma_z, T_MEM, RNG)
    else:                                     # implant: depth measured from the top surface
        z = (depth_nm - T_MEM / 2) + RNG.normal(0, lp.LATERAL_STRAGGLE_PER_DEPTH * depth_nm, N_MC)
        z = np.clip(z, -T_MEM / 2, T_MEM / 2)
    u = qp.mode_overlap(x, y, z)
    p_good = float(np.mean(u >= 0.5))
    return 1.0 / (p_single * p_good), float(np.median(u)), p_good


print("=" * 78)
print("1. LATERAL PLACEMENT BUDGET: aperture + straggle + overlay")
print("=" * 78)
print(f"   straggle = {lp.LATERAL_STRAGGLE_PER_DEPTH} x depth (assumed); overlay {lp.EUV_OVERLAY_NM} nm (EUV-class)")
print(f"   {'opening':>9}  {'sigma @35 nm deep':>18}  {'sigma @100 nm deep':>19}  {'deepest meeting 22 nm':>22}")
for d in (10, 20, 40, 100):
    dmax = lp.max_depth_for_target(22.0, d)
    print(f"   {d:>6} nm  {lp.placement_sigma_nm(d, 35):>15.1f} nm  {lp.placement_sigma_nm(d, 100):>16.1f} nm"
          f"  {('%.0f nm' % dmax) if dmax else 'never':>22}")
ideal_babin = float(lp.placement_sigma_nm(lp.BABIN_HOLE_DIAMETER_NM, lp.BABIN_DEPTH_NM, overlay_nm=0.0))
excess = np.sqrt(lp.BABIN_LATERAL_SIGMA_NM ** 2 - ideal_babin ** 2)
print(f"\n   Babin 2022 check: budget predicts {ideal_babin:.0f} nm for 100 nm holes at 35 nm depth;")
print(f"   measured {lp.BABIN_LATERAL_SIGMA_NM:.0f} nm. The extra {excess:.0f} nm (in quadrature) is either")
print(f"   localization error in the PL fit or real mask/scattering spread - not separable from the paper.")
for k in (0.25, 0.50):
    print(f"   straggle ratio {k:.2f}: 20 nm opening meets 22 nm down to "
          f"{lp.max_depth_for_target(22.0, 20, straggle_per_depth=k):.0f} nm depth")

print("\n" + "=" * 78)
print("2. NUMBER STATISTICS: lithography does not remove Poisson")
print("=" * 78)
p_babin = lw.single_yield(lp.BABIN_MEAN_PER_SPOT)
print(f"   Babin, as measured: mean {lp.BABIN_MEAN_PER_SPOT} per spot -> P(exactly one) = {p_babin:.3f}")
print(f"   Exactly ONE ion per site (single-ion detection): P(one V2) = conversion = {lp.BABIN_CONVERSION_PER_ION:.3f}")
lam_ion = lp.BABIN_CONVERSION_PER_ION
p_fb = float(lw.feedback_single_probability(lam_ion))
print(f"   Ion-by-ion delivery, stop at first V2 (in-situ PL check): P(exactly one) = {p_fb:.3f},"
      f" {lw.feedback_expected_pulses(lam_ion):.1f} ions per site on average")

print("\n" + "=" * 78)
print("3. SITES WRITTEN PER USABLE NODE (same cavity model as the laser analysis)")
print("=" * 78)
s20_35 = float(lp.placement_sigma_nm(20, 35))
s20_100 = float(lp.placement_sigma_nm(20, 100))
routes = [
    ("fs laser (Chen 2019)", lw.FS_STABLE_SINGLE_YIELD, lw.FS_SIGMA_XY_NM, None, lw.FS_SIGMA_Z_NM, C_FS),
    ("UV laser (Feije 2026)", lw.UV_SINGLE_YIELD[0.24], lw.UV_SIGMA_XY_NM, None, None, C_UV),
    ("masked He+, as measured (Babin 2022)", p_babin, lp.BABIN_LATERAL_SIGMA_NM, lp.BABIN_DEPTH_NM, None, C_IMP),
    ("aligned 20 nm opening, 100 nm deep", lw.POISSON_SINGLE_CEILING, s20_100, 100.0, None, C_SA),
    ("aligned 20 nm opening, 35 nm deep", lw.POISSON_SINGLE_CEILING, s20_35, 35.0, None, C_SA),
    ("  + ion-by-ion PL feedback", p_fb, s20_35, 35.0, None, C_FB),
]
rows = []
print(f"   {'route':<38}{'P(single)':>10}{'sigma_xy':>10}{'median u':>10}{'sites/node':>12}")
for name, p1, sxy, depth, sz, col in routes:
    cost, med, pg = node_cost(p1, sxy, depth, sz)
    rows.append((name, cost, col))
    print(f"   {name:<38}{p1:>10.2f}{sxy:>8.0f} nm{med:>10.2f}{cost:>12.1f}")
print(f"   {'(needed, from the laser analysis)':<38}{'':>10}{'22 nm':>10}{'':>10}{1.4:>12.1f}")

print("\n" + "=" * 78)
print("4. SIDE FINDING: the 500 C V_Si ceiling is conservative")
print("=" * 78)
T, t = lp.BABIN_ANNEAL
print(f"   Babin anneal {T:.0f} C / {t/60:.0f} min, V2 survives. Damage model: remaining fraction "
      f"{remaining_damage_fraction(T, t):.3f} vs {remaining_damage_fraction(500, 14400):.3f} at 500 C / 4 h.")
print(f"   Stage-2 repair still needs ~1500 C, so the window-non-overlap conclusion is unchanged.")

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.4, 3.1))
depth = np.linspace(0, 120, 241)
for d, dash in ((10, (1, 0)), (20, (1, 0)), (40, (4, 2)), (100, (1.5, 1.5))):
    lab = f"{d} nm opening"
    axA.plot(depth, lp.placement_sigma_nm(d, depth), color=C_INK if d != 20 else C_SA,
             dashes=dash, lw=1.6 if d == 20 else 1.1, label=lab)
lo = lp.placement_sigma_nm(20, depth, straggle_per_depth=0.25)
hi = lp.placement_sigma_nm(20, depth, straggle_per_depth=0.50)
axA.fill_between(depth, lo, hi, color=C_SA, alpha=0.15, lw=0, label="20 nm, straggle 0.25-0.5 × depth")
axA.axhline(22.0, color=C_INK, lw=0.9, ls=":")
axA.annotate("needed: 22 nm", xy=(64, 17.5), fontsize=6.5, color=C_INK)
axA.axhline(lw.FS_SIGMA_XY_NM, color=C_FS, lw=0.9, dashes=(2, 2))
axA.annotate("fs laser writing", xy=(2, lw.FS_SIGMA_XY_NM + 1.5), fontsize=6.5, color=C_FS)
axA.axvline(T_MEM / 2, color=C_GREY, lw=0.7)
axA.annotate("membrane\nmid-plane", xy=(T_MEM / 2 + 1.5, 4), fontsize=6.3, color=C_GREY)
axA.plot([lp.BABIN_DEPTH_NM], [lp.BABIN_LATERAL_SIGMA_NM], "o", color=C_IMP, ms=5, zorder=5)
axA.plot([lp.BABIN_DEPTH_NM], [ideal_babin], "o", mfc="white", mec=C_IMP, ms=5, zorder=5)
axA.plot([lp.BABIN_DEPTH_NM] * 2, [ideal_babin, lp.BABIN_LATERAL_SIGMA_NM], color=C_IMP, lw=0.7)
axA.annotate("Babin 2022: measured (filled)\nvs this budget (open)", xy=(lp.BABIN_DEPTH_NM + 3, 43),
             fontsize=6.3, color=C_IMP)
axA.set_xlabel("Implant depth below surface (nm)")
axA.set_ylabel("Lateral placement σ (nm, per axis)")
axA.set_title("Aligned openings meet 22 nm only when shallow")
axA.set_xlim(0, 120); axA.set_ylim(0, 108)
axA.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02))

names = [r[0] for r in rows] + ["needed"]
vals = [r[1] for r in rows] + [1.4]
cols = [r[2] for r in rows] + [C_INK]
for i, (v, c) in enumerate(zip(vals, cols)):
    axB.plot([1.0, v], [i, i], color=C_GREY, lw=0.7, zorder=1)
    axB.plot([v], [i], "o", color=c, ms=6, zorder=3)
    axB.annotate(f"{v:.1f}", xy=(v * 1.12, i), va="center", fontsize=6.5, color=c)
axB.set_yticks(range(len(names))); axB.set_yticklabels(names)
axB.set_xscale("log"); axB.set_xlim(0.9, 80)
axB.invert_yaxis()
axB.set_xlabel("Sites written per usable node\n(one defect AND coupling ≥ 0.5)")
best_litho = min(v for n_, v in zip(names, vals) if "feedback" in n_)
axB.set_title(f"Alignment plus feedback reaches {best_litho:.1f} writes per node")

for ax, letter in ((axA, "a"), (axB, "b")):
    ax.text(-0.14 if ax is axA else -0.95, 1.07, letter, transform=ax.transAxes,
            fontsize=10, fontweight="bold")
fig.subplots_adjust(wspace=1.05)
fig.savefig(os.path.join(OUT_DIR, "lithographic_placement.png"))
plt.close(fig)
print(f"\nFigure written to {os.path.join(OUT_DIR, 'lithographic_placement.png')}")

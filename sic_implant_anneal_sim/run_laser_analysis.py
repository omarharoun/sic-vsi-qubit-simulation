
"""
run_laser_analysis.py

Defect location -> quantum-computing performance, for laser-written V_Si in
4H-SiC. Uses the measured writing statistics in laser_writing.py and the
coupling models in qubit_performance.py.

Run with:  python run_laser_analysis.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

import laser_writing as lw
import qubit_performance as qp

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
os.makedirs(OUT_DIR, exist_ok=True)
RNG = np.random.default_rng(20260927)
N_MC = 200_000

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_FS, C_UV, C_DIA, C_TGT, C_GREY, C_INK = "#0b7d8c", "#b0530a", "#7d5ba6", "#1b2a49", "#9aa0a6", "#1b2a49"

# ---------------------------------------------------------------------------
# Scenarios: what each writing route delivers (number, placement)
# ---------------------------------------------------------------------------
SCENARIOS = [
    # name, single-defect yield, sigma_xy, sigma_z (None = uniform in membrane), colour, provenance
    ("fs laser, SiC bulk", lw.FS_STABLE_SINGLE_YIELD, lw.FS_SIGMA_XY_NM, lw.FS_SIGMA_Z_NM, C_FS,
     "Chen 2019: 30% stable singles, 80 nm mean lateral error"),
    ("UV laser, SiC pillars", lw.UV_SINGLE_YIELD[0.24], lw.UV_SIGMA_XY_NM, None, C_UV,
     "Feije 2026: 33% singles; lateral sigma from diffraction-limited spot"),
    ("diamond + feedback", lw.DIAMOND_FEEDBACK_SINGLE_YIELD,
     lw.DIAMOND_FEEDBACK_ACCURACY_NM / np.sqrt(np.pi / 2), lw.FS_SIGMA_Z_NM, C_DIA,
     "Chen 2019 Optica: 96% singles, ~50 nm lateral (benchmark, not SiC)"),
    ("requirement", lw.DIAMOND_FEEDBACK_SINGLE_YIELD, qp.sigma_for_standing_wave_factor(0.9),
     lw.FS_SIGMA_Z_NM, C_TGT, "derived: sigma for 90% mean standing-wave coupling"),
]

print("=" * 78)
print("1. NUMBER STATISTICS: is laser writing deterministic?")
print("=" * 78)
print(f"  Poisson ceiling for exactly one defect per write : {lw.POISSON_SINGLE_CEILING:.3f}")
print(f"  fs, Chen 2019     : lambda = {lw.FS_REF_LAMBDA} -> Poisson P1 = {lw.single_yield(lw.FS_REF_LAMBDA):.3f};"
      f" measured stable singles {lw.FS_STABLE_SINGLE_YIELD:.2f}")
print(f"  UV, Feije 2026    : single-bright-V2 fraction {lw.UV_SINGLE_YIELD[0.18]:.2f} (0.18 uJ),"
      f" {lw.UV_SINGLE_YIELD[0.24]:.2f} (0.24 uJ); {lw.UV_NATURAL_SINGLE_BACKGROUND:.2f} unexposed")
print(f"  diamond + feedback: {lw.DIAMOND_FEEDBACK_SINGLE_YIELD:.2f}  (the only result above the ceiling)")
jit = lw.FS_NONLINEARITY_K * 0.01
print(f"\n  Pulse-energy sensitivity: lambda ~ E^{lw.FS_NONLINEARITY_K}, so 1% energy jitter moves lambda"
      f" by {100*jit:.1f}%;")
print(f"  but P1 only moves {lw.single_yield(lw.FS_REF_LAMBDA*(1-jit)):.3f}-"
      f"{lw.single_yield(lw.FS_REF_LAMBDA*(1+jit)):.3f}, because P1 is flat near its peak."
      f" Jitter is not the yield limit; Poisson is.")
print("\n  Write-check-rewrite feedback (perfect detection):")
for target in (0.90, 0.96, 0.99):
    lam = lw.lambda_for_feedback_target(target)
    E_rel = (lam / lw.FS_REF_LAMBDA) ** (1 / lw.FS_NONLINEARITY_K)
    print(f"    P(single) = {target:.2f}: lambda/attempt = {lam:.3f}, "
          f"{lw.feedback_expected_pulses(lam):5.1f} pulses/site, pulse energy {100*E_rel:.1f}% of 10.7 nJ")
print("\n  What extra pulses cost (Day et al. Table I, radiative efficiency = lifetime / 9.72 ns):")
for flu, (ss, ms) in lw.DAY_LIFETIME_NS.items():
    print(f"    {flu:.3f} uJ: 1 pulse {lw.radiative_efficiency(ss):.2f}  ->  2-3 pulses "
          f"{lw.radiative_efficiency(ms):.2f}")
print("  Feedback would need ~5-13 pulses per site; 2-3 already cost 27-45% of the radiative")
print("  efficiency at every fluence measured. Whether lower-energy pulses avoid this is untested.")

print("\n  Register without post-selection (every site must hold exactly one):")
for name, p1, *_ in SCENARIOS[:3]:
    print(f"    {name:<22} p = {p1:.2f}:  10 qubits {p1**10:.1e},  100 qubits {p1**100:.1e}")

print("\n" + "=" * 78)
print("2. ARCHITECTURE A: direct dipolar two-qubit gates")
print("=" * 78)
for T2, lab in [(qp.T2_HAHN_LASER_WRITTEN_S, "Hahn echo 0.49 ms"),
                (qp.T2_DD_LASER_WRITTEN_S, "dyn. decoupling 3.6 ms")]:
    print(f"  T2 = {lab:<22}: CZ error 10% needs r <= {qp.max_spacing_for_error(0.10, T2):5.1f} nm,"
          f" 1% needs r <= {qp.max_spacing_for_error(0.01, T2):5.1f} nm,"
          f" 0.1% needs r <= {qp.max_spacing_for_error(0.001, T2):4.1f} nm")
rel_xy, rel_z = np.sqrt(2) * lw.FS_SIGMA_XY_NM, np.sqrt(2) * lw.FS_SIGMA_Z_NM
print(f"  fs placement error on the SEPARATION of two defects: {rel_xy:.0f} nm lateral, {rel_z:.0f} nm axial")
J300 = qp.dipolar_coupling_hz(300.0, 0.0)
print(f"  At an optically resolvable 300 nm: J = {J300:.2f} Hz, gate time {1/(2*J300):.2f} s vs T2 ~ ms.")
for tgt in (10.0, 20.0):
    f = qp.pair_success_fraction(tgt, lw.FS_SIGMA_XY_NM, lw.FS_SIGMA_Z_NM,
                                 qp.T2_DD_LASER_WRITTEN_S, 0.01, n=2_000_000)
    print(f"  Pairs aimed at {tgt:.0f} nm reaching 1% CZ error (T2 = 3.6 ms): {f:.1e}"
          f"  (1 in {1/f:,.0f})" if f > 0 else f"  Pairs aimed at {tgt:.0f} nm: none in sample")
print("  VERDICT: not viable. The gate needs ~10 nm; the writing process places to ~100 nm.")

print("\n" + "=" * 78)
print("3. ARCHITECTURE B: photonic links through nanophotonic cavities")
print("=" * 78)
a = qp.lattice_constant_nm()
print(f"  Standing-wave period a = lambda/(2 n_eff) = {a:.0f} nm; coupling halves {a/4:.0f} nm off an antinode")
print(f"  Placement sigma for a 90% mean along-beam factor: {qp.sigma_for_standing_wave_factor(0.9):.1f} nm")
print(f"  (fully random placement gives 0.50; see Figure panel c)")
F_MAX = (20.0, 200.0)
print(f"\n  {'scenario':<22}{'sigma_xy':>9}{'<along>':>9}{'median u':>10}{'P(u>=0.5)':>11}"
      f"{'sites/node':>12}{'ent. rate, F=20 / 200':>24}")
rows = []
for name, p1, sxy, sz, col, prov in SCENARIOS:
    x, y, z = lw.sample_positions(N_MC, sxy, sz, qp.MEMBRANE_THICKNESS_NM, RNG)
    u = qp.mode_overlap(x, y, z)
    p_good = float(np.mean(u >= 0.5))
    sites = 1.0 / (p1 * p_good)
    ratios = []
    for Fm in F_MAX:
        b = qp.zpl_beta(u, Fm)
        b_ideal = float(qp.zpl_beta(1.0, Fm))
        pair = qp.entanglement_rate_ratio(b[: N_MC // 2], b[N_MC // 2:], b_ideal)
        ratios.append(float(np.median(pair)))
    rows.append((name, p1, sxy, u, p_good, sites, ratios, col))
    print(f"  {name:<22}{sxy:>7.0f} nm{qp.mean_standing_wave_factor(sxy):>9.2f}{np.median(u):>10.2f}"
          f"{p_good:>11.2f}{sites:>12.1f}{ratios[0]:>12.2f} / {ratios[1]:.2f}")
x, y, z = lw.sample_positions(N_MC, lw.FS_SIGMA_XY_NM, lw.FS_SIGMA_Z_NM, qp.MEMBRANE_THICKNESS_NM, RNG)
near_surface = float(np.mean(np.abs(z) > qp.MEMBRANE_THICKNESS_NM / 2 - 25))
print(f"\n  Depth: the fs axial creation width ({lw.FS_CREATION_FWHM_AXIAL_NM:.0f} nm FWHM) exceeds the 200 nm")
print(f"  membrane, so depth is effectively uncontrolled: {100*near_surface:.0f}% of defects land within 25 nm")
print(f"  of a surface, where surface charge noise degrades spectral stability (not modelled here).")

print("\n  Lattice-constant sensitivity (sigma needed for a 90% mean along-beam factor):")
for n_eff in (2.0, 2.2, 2.5):
    a_n = qp.lattice_constant_nm(n_eff=n_eff)
    print(f"    n_eff = {n_eff:.1f}: a = {a_n:5.1f} nm -> sigma <= {qp.sigma_for_standing_wave_factor(0.9, a_n):4.1f} nm")

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
(axA, axB), (axC, axD) = axes

# (a) number statistics
lam = np.geomspace(0.02, 5.0, 400)
axA.plot(lam, lw.single_yield(lam), color=C_INK)
axA.plot(lam, lw.feedback_single_probability(lam), color=C_INK, dashes=(4, 2))
# direct labels instead of a legend
axA.annotate("one pulse", xy=(1.25, 0.04), fontsize=6.5, color=C_INK)
axA.annotate("write until success\n(feedback)", xy=(1.15, 0.64), fontsize=6.5, color=C_INK)
axA.axhline(lw.POISSON_SINGLE_CEILING, color=C_GREY, lw=0.8, ls=":")
axA.annotate("Poisson ceiling 1/e", xy=(0.022, lw.POISSON_SINGLE_CEILING + 0.02), fontsize=6.5, color=C_GREY)
axA.axhspan(lw.UV_SINGLE_YIELD[0.18], lw.UV_SINGLE_YIELD[0.24], color=C_UV, alpha=0.18, lw=0)
axA.annotate("UV, SiC pillars (Feije 2026)\nλ not reported", xy=(0.022, 0.243), fontsize=6.3, color=C_UV)
axA.plot([lw.FS_REF_LAMBDA], [lw.FS_STABLE_SINGLE_YIELD], "o", color=C_FS, ms=5, zorder=5)
axA.annotate("fs, SiC (Chen 2019)", xy=(lw.FS_REF_LAMBDA, lw.FS_STABLE_SINGLE_YIELD),
             xytext=(0.16, 0.10), fontsize=6.5, color=C_FS,
             arrowprops=dict(arrowstyle="-", color=C_FS, lw=0.7))
axA.axhline(lw.DIAMOND_FEEDBACK_SINGLE_YIELD, color=C_DIA, lw=0.9, dashes=(2, 2))
axA.annotate("diamond + feedback (96%)", xy=(5.4, 0.985), fontsize=6.5, color=C_DIA, ha="right")
for lam_mark, txt_xy in ((0.081, (0.024, 0.80)), (0.207, (0.075, 0.70))):
    axA.annotate(f"{lw.feedback_expected_pulses(lam_mark):.0f} pulses/site",
                 xy=(lam_mark, lw.feedback_single_probability(lam_mark)), xytext=txt_xy,
                 fontsize=6, color=C_INK, arrowprops=dict(arrowstyle="-", color=C_GREY, lw=0.6))
axA.set_xscale("log")
axA.set_xlim(0.018, 6.0)
axA.set_xlabel("Mean defects created per pulse, λ")
axA.set_ylabel("P(site holds exactly one defect)")
axA.set_title("Single-pulse yields sit under the Poisson ceiling")
axA.set_ylim(0, 1.05)

# (b) direct dipolar gates
r = np.geomspace(1.0, 1000.0, 400)
axB.plot(r, qp.dipolar_coupling_hz(r, 0.0), color=C_INK)
for T2, lab, dash in [(qp.T2_HAHN_LASER_WRITTEN_S, "1% CZ error, Hahn T2", (1, 0)),
                      (qp.T2_DD_LASER_WRITTEN_S, "1% CZ error, decoupled T2", (4, 2))]:
    Jn = 1.0 / (-T2 * np.log(0.99))
    axB.axhline(Jn, color=C_GREY, lw=0.9, dashes=dash)
    axB.annotate(lab, xy=(16, Jn * 1.4), fontsize=6.3, color=C_GREY)
axB.axvspan(rel_xy, rel_z, color=C_FS, alpha=0.15, lw=0)
axB.annotate("laser-writing\nplacement error", xy=(np.sqrt(rel_xy * rel_z), 6e6), fontsize=6.5,
             color=C_FS, ha="center")
r1 = qp.max_spacing_for_error(0.01, qp.T2_DD_LASER_WRITTEN_S)
axB.plot([r1], [qp.dipolar_coupling_hz(r1, 0.0)], "o", color=C_INK, ms=4, zorder=5)
axB.annotate(f"needs ≤ {r1:.0f} nm", xy=(r1, qp.dipolar_coupling_hz(r1, 0.0)),
             xytext=(1.3, 1e3), fontsize=6.5, color=C_INK,
             arrowprops=dict(arrowstyle="-", color=C_INK, lw=0.6))
axB.set_xscale("log"); axB.set_yscale("log")
axB.set_xlabel("Spin-spin separation (nm)")
axB.set_ylabel("Dipolar coupling J (Hz)")
axB.set_title("Direct gates need ~10 nm; writing places to ~100 nm")
axB.set_ylim(0.5, 1e8)

# (c) cavity coupling versus placement
sig = np.linspace(0.0, 150.0, 31)
med, p10, p90 = [], [], []
for s in sig:
    x, y, z = lw.sample_positions(60_000, s, lw.FS_SIGMA_Z_NM, qp.MEMBRANE_THICKNESS_NM, RNG)
    u = qp.mode_overlap(x, y, z)
    med.append(np.median(u)); p10.append(np.percentile(u, 10)); p90.append(np.percentile(u, 90))
axC.fill_between(sig, p10, p90, color=C_GREY, alpha=0.25, lw=0, label="10th-90th percentile")
axC.plot(sig, med, color=C_INK, label="median, full 3D overlap")
axC.plot(sig, qp.mean_standing_wave_factor(sig), color=C_INK, dashes=(4, 2),
         label="mean along-beam factor (closed form)")
axC.axhline(0.5, color=C_GREY, lw=0.8, ls=":")
axC.annotate("random, along beam", xy=(109, 0.53), fontsize=6.3, color=C_GREY)
med_arr = np.asarray(med)
for name, p1, sxy, sz, col, prov in SCENARIOS:
    lab = {"fs laser, SiC bulk": "fs SiC", "UV laser, SiC pillars": "UV SiC",
           "diamond + feedback": "diamond", "requirement": "needed"}[name]
    m_at = float(np.interp(sxy, sig, med_arr))
    axC.plot([sxy], [m_at], "o", color=col, ms=5, zorder=5)
    if name == "requirement":   # left of its dot, clear of the dashed curve
        axC.annotate(lab, xy=(3.0, 0.60), fontsize=6.5, color=col, zorder=6)
    else:
        axC.annotate(lab, xy=(sxy + 3.5, m_at + 0.035), fontsize=6.5, color=col, zorder=6)
# direct labels instead of a legend
axC.annotate("mean along beam (closed form)", xy=(62, 0.63), fontsize=6.3, color=C_INK)
axC.annotate("median, full 3D overlap", xy=(106, 0.04), fontsize=6.3, color=C_INK)
axC.annotate("10th-90th percentile", xy=(98, 0.36), fontsize=6.3, color=C_GREY)
axC.set_xlabel("Lateral placement error σ (nm, per axis)")
axC.set_ylabel("Cavity coupling / perfectly placed")
axC.set_title("Cavity coupling is near-random at SiC placement")
axC.set_xlim(0, 150); axC.set_ylim(0, 1.02)

# (d) system level: written sites per usable node
names = ["fs SiC", "UV SiC", "diamond +\nfeedback", "needed"]
vals = [r_[5] for r_ in rows]
cols = [r_[7] for r_ in rows]
ypos = np.arange(len(names))
for i, (v, c) in enumerate(zip(vals, cols)):
    axD.plot([1.0, v], [i, i], color=C_GREY, lw=0.7, zorder=1)
    axD.plot([v], [i], "o", color=c, ms=6, zorder=3)
    axD.annotate(f"{v:.1f}", xy=(v * 1.12, i), va="center", fontsize=6.5, color=c)
axD.set_yticks(ypos); axD.set_yticklabels(names)
axD.set_xscale("log"); axD.set_xlim(0.9, 60)
axD.invert_yaxis()
axD.set_xlabel("Sites written per usable node\n(one defect AND coupling ≥ 0.5)")
sic_lo, sic_hi = sorted(v for n_, v in zip(names, vals) if "SiC" in n_)
axD.set_title(f"Usable SiC nodes cost {sic_lo:.0f}-{sic_hi:.0f} writes each")

for ax, letter in zip((axA, axB, axC, axD), "abcd"):
    ax.text(-0.17, 1.07, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.subplots_adjust(wspace=0.48, hspace=0.62)
fig.savefig(os.path.join(OUT_DIR, "laser_writing_performance.png"))
plt.close(fig)
print(f"\nFigure written to {os.path.join(OUT_DIR, 'laser_writing_performance.png')}")

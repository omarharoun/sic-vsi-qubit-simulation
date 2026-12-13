
"""
run_microdisk_mode.py

Computes the TM-like fundamental mode of the Lukin et al. (2023) suspended
4H-SiC microdisk and replaces the assumed 250 nm Gaussian radial half-width.
Reports the two placement metrics SEPARATELY (they answer different questions):

  metric A: largest radial sigma keeping the MEAN radial coupling >= 0.9
  metric B: largest radial sigma putting 90% of single defects at coupling >= 0.5
            (ideal depth)

Run with:  python run_microdisk_mode.py      (needs numpy, scipy, matplotlib)
"""

import os
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import brentq

import microdisk_mode as md

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
RNG = np.random.default_rng(20260928)
Z = RNG.standard_normal(200_000)
W_OLD = 250.0
C_INK, C_GREY, C_OLD, C_ALT = "#1b2a49", "#9aa0a6", "#b0530a", "#0b7d8c"

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})


def metric_A(res):
    """sigma with mean radial factor = 0.9, target at the intensity peak (closed-form-free)."""
    def g(s):
        return np.mean(md.coupling(s * Z, 0.0 * Z, res)) - 0.9
    return brentq(g, 1.0, 400.0, xtol=0.05)


def metric_B(res, target_offsets=np.arange(-120.0, 41.0, 10.0)):
    """sigma with 90% of defects at u >= 0.5 (z = 0); target radius optimized (profile is asymmetric)."""
    best = (0.0, 0.0)
    for off in target_offsets:
        def g(s):
            return np.mean(md.coupling(off + s * Z, 0.0 * Z, res) >= 0.5) - 0.9
        try:
            s = brentq(g, 1.0, 500.0, xtol=0.05)
        except ValueError:
            continue
        if s > best[0]:
            best = (s, off)
    return best


def gaussian_metrics(w):
    sA = 0.5 * w * np.sqrt(1 / 0.9 ** 2 - 1)
    from statistics import NormalDist
    sB = w * np.sqrt(np.log(2) / 2) / (np.sqrt(2) * NormalDist().inv_cdf(0.95) / np.sqrt(2))
    return sA, sB


# ---------------------------------------------------------------------------
base = md.solve_microdisk()
fsr = md.free_spectral_range_ghz(base)
sA, sB = metric_A(base), metric_B(base)
gA, gB = gaussian_metrics(W_OLD)
print("=" * 78)
print("MICRODISK MODE (Lukin 2023 geometry: suspended, c-cut, R from SEM)")
print("=" * 78)
print(f"  R {md.RADIUS_UM} um, t {md.THICKNESS_NM:.0f} nm, n {md.N_SIC}: m = {base['m']}, "
      f"lambda = {base['lam_nm']:.2f} nm, slab TM0 n_eff = {base['slab']['n_eff']:.4f}")
print(f"  validation (a): root vs Lam asymptotic, rel. diff {abs(base['x'].real - base['x_asym']) / base['x'].real:.1e}")
F_sw = 3 / (4 * np.pi ** 2) * md.LUKIN_Q_LOADED / base["V_sw"]
print(f"  validation (b): V_sw = {base['V_sw']:.1f} (lambda/n)^3 vs Lukin 128 -> {100*(base['V_sw']/128-1):+.1f}%; "
      f"F_max(Q=1.3e5) = {F_sw:.1f} vs 77  [V_tw = {base['V_tw']:.1f}]")
print(f"  radial lobe: peak {base['inset_nm']:.0f} nm inside the edge, FWHM {base['fwhm_nm']:.0f} nm, "
      f"Gaussian-equivalent 1/e^2 half-width {base['w_equiv_nm']:.0f} nm (assumed before: {W_OLD:.0f})")
k = base["slab"]["kappa"]
print(f"  vertical: cos^2(kappa z), kappa t/2 = {k * base['t_nm'] / 2:.3f}; u_z >= 0.5 for |z| <= "
      f"{np.arccos(np.sqrt(0.5)) / k:.0f} nm; >= 0.8 for |z| <= {np.arccos(np.sqrt(0.8)) / k:.0f} nm")
print(f"  FSR {fsr:.0f} GHz; radiation-limited Q {base['Q_rad']:.1e} (not limiting)")
print(f"  metric A (mean radial >= 0.9): sigma <= {sA:.1f} nm   [old Gaussian w=250: {gA:.2f} nm]")
print(f"  metric B (90% of singles >= 0.5, ideal depth): sigma <= {sB[0]:.1f} nm, best target "
      f"{sB[1]:+.0f} nm from peak   [old Gaussian: {gB:.2f} nm]")

rows = []
print("\n  sensitivity (one factor at a time):")
print(f"  {'case':<22}{'lambda nm':>10}{'FWHM':>7}{'w_eq':>7}{'inset':>7}{'V_sw':>7}{'F_max':>7}{'sigA':>7}{'sigB':>7}")
cases = [("base", {}), ("t = 450 nm", dict(t_nm=450.0)), ("t = 620 nm", dict(t_nm=620.0)),
         ("R = 12.25 um", dict(R_um=12.25)), ("R = 12.55 um", dict(R_um=12.55)),
         ("n = 2.55", dict(n_core=2.55)), ("n = 2.65", dict(n_core=2.65))]
for name, kw in cases:
    r = base if not kw else md.solve_microdisk(**kw)
    a_, b_ = (sA, sB) if not kw else (metric_A(r), metric_B(r))
    Fm = 3 / (4 * np.pi ** 2) * md.LUKIN_Q_LOADED / r["V_sw"]
    rows.append(dict(case=name, lam=r["lam_nm"], fwhm=r["fwhm_nm"], w_eq=r["w_equiv_nm"],
                     inset=r["inset_nm"], V_sw=r["V_sw"], F_max=Fm, sigA=a_, sigB=b_[0],
                     t=r["t_nm"], kappa=r["slab"]["kappa"], n_eff=r["slab"]["n_eff"]))
    print(f"  {name:<22}{r['lam_nm']:>10.2f}{r['fwhm_nm']:>7.0f}{r['w_equiv_nm']:>7.0f}{r['inset_nm']:>7.0f}"
          f"{r['V_sw']:>7.1f}{Fm:>7.1f}{a_:>7.1f}{b_[0]:>7.1f}")
sigB_all = [q["sigB"] for q in rows]
sigA_all = [q["sigA"] for q in rows]

# volumes for uniform (placement-free) creation
vols = {u: md.volume_above(base, u) for u in (0.3, 0.5, 0.7)}
print("\n  film volume with coupling above threshold (uniform creation):")
for u, v in vols.items():
    print(f"    u >= {u}: {v:.2f} um^3")

os.makedirs(OUT_DIR, exist_ok=True)
json.dump(dict(base=dict(m=base["m"], lam_nm=base["lam_nm"], n_eff=base["slab"]["n_eff"],
                         kappa_per_nm=base["slab"]["kappa"], t_nm=base["t_nm"], R_nm=base["R_nm"],
                         inset_nm=base["inset_nm"], fwhm_nm=base["fwhm_nm"], w_equiv_nm=base["w_equiv_nm"],
                         V_sw=base["V_sw"], V_tw=base["V_tw"], F_max=F_sw, fsr_ghz=fsr,
                         sigma_A_nm=sA, sigma_B_nm=sB[0], sigma_B_target_offset_nm=sB[1],
                         vol_um3=vols),
               sensitivity=rows, gaussian_old=dict(w=W_OLD, sigma_A=gA, sigma_B=gB)),
          open(os.path.join(OUT_DIR, "microdisk_mode.json"), "w"), indent=1, default=float)

# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(7.2, 5.4))
gs = fig.add_gridspec(2, 2, hspace=0.6, wspace=0.42)
axA, axB, axC, axD = (fig.add_subplot(gs[i]) for i in range(4))

rr = base["r_nm"] - base["R_nm"]
axA.plot(rr, base["I_r"], color=C_INK)
x_g = np.linspace(-1500, 400, 400)
axA.plot(x_g, np.exp(-2 * (x_g + base["inset_nm"]) ** 2 / W_OLD ** 2), color=C_OLD, ls="--", lw=1.2)
axA.axvline(0.0, color=C_GREY, lw=0.8)
axA.text(15, 0.95, "disk edge", color="#5f6368", fontsize=6.5, va="top")
axA.text(-1470, 0.97, "computed\n(m = %d)" % base["m"], color=C_INK, fontsize=6.5, va="top")
axA.text(-1470, 0.74, "old assumption\n(Gaussian, w = 250 nm)", color=C_OLD, fontsize=6.5, va="top")
axA.set_xlim(-1500, 400)
axA.set_xticks([-1500, -1000, -500, 0])
axA.set_ylim(0, 1.05)
axA.set_xlabel("Radial position from disk edge (nm)")
axA.set_ylabel(r"$|E_z|^2$ (normalized)")
axA.set_title(f"Radial lobe is {base['w_equiv_nm'] / W_OLD:.2f}× wider than assumed\n"
              f"(FWHM {base['fwhm_nm']:.0f} nm, peak {base['inset_nm']:.0f} nm inside the edge)")

for t_, col in ((450.0, C_ALT), (535.0, C_INK), (620.0, C_GREY)):
    s_ = md.slab_tm0(t_)
    zz = np.linspace(-t_ / 2, t_ / 2, 300)
    axB.plot(zz, md.slab_vertical_factor(zz, s_), color=col)
    axB.text(205, {450.0: 0.97, 535.0: 0.89, 620.0: 0.81}[t_], f"{t_:.0f} nm film", color=col, fontsize=6.5, va="top")
axB.set_xlabel("Depth from film mid-plane (nm)")
axB.set_ylabel("Vertical coupling factor")
zc = np.arccos(np.sqrt(0.5)) / base["slab"]["kappa"]
axB.set_title(f"Coupling ≥ 0.5 only within ±{zc:.0f} nm of mid-plane\n(TM₀ slab, film 450–620 nm)")
axB.set_xlim(-330, 350)
axB.set_ylim(0, 1.05)

sig = np.linspace(0, 250, 51)
pB_exact = [np.mean(md.coupling(sB[1] + s * Z[:60000], 0 * Z[:60000], base) >= 0.5) for s in sig]
pB_old = [np.mean(np.exp(-2 * (s * Z[:60000]) ** 2 / W_OLD ** 2) >= 0.5) for s in sig]
axC.plot(sig, pB_exact, color=C_INK)
axC.plot(sig, pB_old, color=C_OLD, ls="--", lw=1.2)
axC.axhline(0.9, color=C_GREY, lw=0.8, ls=":")
axC.plot([sB[0]], [0.9], "o", color=C_INK, ms=4)
axC.plot([gB], [0.9], "o", color=C_OLD, ms=4)
axC.text(sB[0] + 6, 0.93, f"{sB[0]:.0f} nm", color=C_INK, fontsize=6.5)
axC.text(gB - 6, 0.84, f"{gB:.0f} nm", color=C_OLD, fontsize=6.5, ha="right")
axC.set_xlabel("Radial placement σ (nm)")
axC.set_ylabel("Single defects with u ≥ 0.5\n(ideal depth)")
axC.set_title(f"Metric B: 90% usable up to σ = {sB[0]:.0f} nm\n(range {min(sigB_all):.0f}–{max(sigB_all):.0f} nm; old model {gB:.0f} nm)")
axC.set_ylim(0, 1.03)

names = [q["case"] for q in rows]
vals = [q["V_sw"] for q in rows]
yy = np.arange(len(rows))[::-1]
axD.axvline(md.LUKIN_V_LAMBDA_N3, color=C_OLD, lw=1.0)
axD.text(md.LUKIN_V_LAMBDA_N3 + 2, yy[0] + 0.45, "Lukin et al.\nsimulation: 128", color=C_OLD, fontsize=6.5, va="bottom")
axD.plot(vals, yy, "o", color=C_INK, ms=4)
for v_, y_ in zip(vals, yy):
    axD.plot([md.LUKIN_V_LAMBDA_N3, v_], [y_, y_], color=C_GREY, lw=0.8)
axD.set_yticks(yy)
axD.set_yticklabels(names)
axD.set_xlabel("Standing-wave mode volume ((λ/n)³)")
axD.set_ylim(-0.6, len(rows) + 0.4)
axD.set_title(f"Independent check: V = {base['V_sw']:.0f} vs 128\n({min(vals):.0f}–{max(vals):.0f} across geometry range)")
for ax, letter in zip((axA, axB, axC, axD), "abcd"):
    ax.text(-0.22 if ax is not axD else -0.45, 1.13, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
out = os.path.join(OUT_DIR, "microdisk_mode.png")
fig.savefig(out)
fig.canvas.draw()
r_ = fig.canvas.get_renderer()
texts = [(t, mpl.text.Text.get_window_extent(t, r_)) for t in fig.findobj(mpl.text.Text)
         if t.get_text().strip() and t.get_visible()]
ov = [(a.get_text()[:20], b.get_text()[:20]) for i, (a, ba) in enumerate(texts) for b, bb in texts[i + 1:]
      if ba.overlaps(bb)]
print(f"\nfigure: {out}; text overlaps: {len(ov)} {ov[:5]}")

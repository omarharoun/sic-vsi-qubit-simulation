
"""
run_scaling_analysis.py

Attacks the scaling problem with the lithography a SiC fab owns (i-line, KrF),
instead of leading-edge nodes it does not have.

The question is reframed from "can a fab place a defect to ~22 nm?" (the
nanobeam requirement, see run_laser_analysis.py) to "which photonic structure
makes the placement a mature fab CAN deliver good enough, and what does that
cost in redundancy and tuning?"

Every route is scored on the same footing as run_litho_analysis.py: sites
fabricated per usable node, where usable = exactly one defect AND normalized
coupling >= 0.5.

Run with:  python run_scaling_analysis.py
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import laser_writing as lw
import lithographic_placement as lp
import qubit_performance as qp
import scaling as sc

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
RNG = np.random.default_rng(20260927)
N_MC = 100_000
T_PHC, T_WGM = qp.MEMBRANE_THICKNESS_NM, qp.WGM_FILM_THICKNESS_NM
W0 = qp.WGM_RADIAL_HALF_WIDTH_NM
W_LO, W_HI = qp.WGM_RADIAL_HALF_WIDTH_RANGE_NM
USABLE = 0.5
P_POISSON = lw.POISSON_SINGLE_CEILING

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
C_INK, C_GREY = "#1b2a49", "#9aa0a6"

# Common random numbers: every route/structure/depth sees the same draws, so
# differences between cells are not Monte Carlo noise.
Z1, Z2, Z3 = RNG.standard_normal((3, N_MC))
PHI = RNG.uniform(0.0, np.pi, N_MC)                 # standing-wave phase, resolved doublet
Z_LASER = {}                                        # pre-sampled depth profiles for laser routes

lam_fb = float(lw.lambda_for_feedback_target(0.90))
P_FB = float(lw.feedback_single_probability(lam_fb))
PULSES_FB = float(lw.feedback_expected_pulses(lam_fb))

ROUTES = [
    dict(name="i-line, 350 nm opening", kind="implant", p1=P_POISSON, d=350.0,
         ov=sc.overlay_sigma_nm(sc.ILINE_OVERLAY_NM), tool=350.0, col="#8a6cc4"),
    dict(name="i-line, 220 nm opening", kind="implant", p1=P_POISSON, d=220.0,
         ov=sc.overlay_sigma_nm(sc.ILINE_OVERLAY_NM), tool=220.0, col="#7d5ba6"),
    dict(name="KrF, 110 nm opening", kind="implant", p1=P_POISSON, d=110.0,
         ov=sc.overlay_sigma_nm(sc.KRF_OVERLAY_NM), tool=110.0, col="#4a2c7a"),
    dict(name="fs laser writing", kind="laser", p1=lw.FS_STABLE_SINGLE_YIELD,
         sxy=lw.FS_SIGMA_XY_NM, sz=lw.FS_SIGMA_Z_NM, tool=None, col="#0b7d8c"),
    dict(name="fs laser + PL feedback", kind="laser", p1=P_FB,
         sxy=lw.FS_SIGMA_XY_NM, sz=lw.FS_SIGMA_Z_NM, tool=None, col="#c2185b"),
    dict(name="UV laser writing", kind="laser", p1=lw.UV_SINGLE_YIELD[0.24],
         sxy=lw.UV_SIGMA_XY_NM, sz=None, tool=None, col="#b0530a"),
    dict(name="e-beam 20 nm opening (research)", kind="implant", p1=P_POISSON, d=20.0,
         ov=lp.EUV_OVERLAY_NM, tool=20.0, col=C_GREY),
]
STRUCTURES = [("nanobeam PhC", "PhC", False), ("microdisk", "WGM", False),
              ("microdisk, split doublet", "WGM", True)]
PHC_SMALLEST = sc.PHC_HOLE_FRACTION * qp.lattice_constant_nm()


def positions(route, thickness, depth=None):
    if route["kind"] == "implant":
        sxy = float(lp.placement_sigma_nm(route["d"], depth, route["ov"]))
        z = depth - thickness / 2 + lp.LATERAL_STRAGGLE_PER_DEPTH * depth * Z3
        z = np.clip(z, -thickness / 2, thickness / 2)
    else:
        sxy = route["sxy"]
        key = (route["sz"], thickness)
        if key not in Z_LASER:
            Z_LASER[key] = lw.sample_positions(N_MC, 1.0, route["sz"], thickness, RNG)[2]
        z = Z_LASER[key]
    return sxy * Z1, sxy * Z2, z, sxy


def coupling(kind, x, y, z, resolved=False, w_r=W0):
    if kind == "PhC":
        return qp.mode_overlap(x, y, z)
    return qp.wgm_mode_overlap(x, z, PHI if resolved else None, w_r_nm=w_r)


def evaluate(route, kind, resolved=False, w_r=W0):
    """Best depth (implant routes), sites per usable node, P(coupling>=0.5), lateral sigma."""
    t = T_PHC if kind == "PhC" else T_WGM
    depths = np.arange(10.0, t, 10.0) if route["kind"] == "implant" else [None]
    best = None
    for dep in depths:
        x, y, z, sxy = positions(route, t, dep)
        u = coupling(kind, x, y, z, resolved, w_r)
        pg = float(np.mean(u >= USABLE))
        cost = np.inf if pg == 0 else 1.0 / (route["p1"] * pg)
        if best is None or cost < best["cost"]:
            best = dict(cost=cost, pg=pg, depth=dep, sxy=sxy, u=u)
    return best


def printable(route, kind):
    """
    Can the structure be printed with mature-node (i-line / KrF) lithography?
      nanobeam : needs ~104 nm holes -> no mature tool; only the e-beam row qualifies.
      microdisk: needs a bus gap inside the assumed 200-300 nm range -> any tool
                 resolving <= 300 nm (i-line annular / high-res, KrF). Laser rows
                 assume the disk is printed with such a tool.
    """
    if route["tool"] is not None and route["tool"] <= 20.0:
        return True                              # research e-beam: prints anything here
    if kind == "PhC":
        return False
    return route["tool"] is None or route["tool"] <= sc.WGM_SMALLEST_FEATURE_NM[1]


# ---------------------------------------------------------------------------
print("=" * 80)
print("1. WHAT A MATURE NODE CAN PRINT (V2 at 917 nm)")
print("=" * 80)
print(f"   nanobeam PhC: period {qp.lattice_constant_nm():.0f} nm, holes ~{PHC_SMALLEST:.0f} nm (0.5 a, assumed)")
print(f"   microdisk/ring: disk several um; narrowest feature = bus gap "
      f"{sc.WGM_SMALLEST_FEATURE_NM[0]:.0f}-{sc.WGM_SMALLEST_FEATURE_NM[1]:.0f} nm (assumed)")
tools = [(f"i-line {k}", v) for k, v in sc.ILINE_RESOLUTION_NM.items()] + [("KrF", sc.KRF_RESOLUTION_NM)]
for name, res in tools:
    ok_phc = res <= PHC_SMALLEST
    ok_wgm = "yes" if res <= sc.WGM_SMALLEST_FEATURE_NM[0] else (
        "only gaps >= %d nm" % res if res <= sc.WGM_SMALLEST_FEATURE_NM[1] else "no")
    print(f"   {name:<24}{res:>5.0f} nm   PhC: {'yes' if ok_phc else 'no':<4}  microdisk: {ok_wgm}")

print("\n" + "=" * 80)
print("2. PLACEMENT TOLERANCE, lateral error only (defect at the ideal depth)")
print("=" * 80)
s_phc90 = float(qp.sigma_for_standing_wave_factor(0.9))
print(f"   nanobeam: mean along-beam factor >= 0.9 needs sigma <= {s_phc90:.1f} nm")
for w in (W_LO, W0, W_HI):
    print(f"   microdisk, radial half-width {w:.0f} nm: mean radial factor >= 0.9 needs sigma <= "
          f"{float(qp.sigma_for_radial_factor(0.9, w)):.1f} nm")
sig_grid = np.linspace(0.0, 160.0, 81)
zero = np.zeros(N_MC)
p_phc = np.array([np.mean(qp.mode_overlap(s * Z1, s * Z2, zero) >= USABLE) for s in sig_grid])
p_wgm = {w: np.array([np.mean(qp.wgm_mode_overlap(s * Z1, zero, w_r_nm=w) >= USABLE) for s in sig_grid])
         for w in (W_LO, W0, W_HI)}
tol_phc = float(np.interp(0.9, p_phc[::-1], sig_grid[::-1]))
tol_wgm = {w: float(np.interp(0.9, p[::-1], sig_grid[::-1])) for w, p in p_wgm.items()}
print(f"   sigma at which 90% of single defects are usable: nanobeam {tol_phc:.1f} nm; microdisk "
      f"{tol_wgm[W0]:.1f} nm (range {tol_wgm[W_LO]:.0f}-{tol_wgm[W_HI]:.0f} nm) -> "
      f"{tol_wgm[W0] / tol_phc:.1f}x ({tol_wgm[W_LO] / tol_phc:.1f}-{tol_wgm[W_HI] / tol_phc:.1f}x)")

print("\n" + "=" * 80)
print("3. SITES FABRICATED PER USABLE NODE (implant depth optimized per structure)")
print("=" * 80)
print(f"   usable = one defect AND coupling >= {USABLE}; implant routes at the Poisson optimum "
      f"P(single) = {P_POISSON:.3f}")
print(f"   feedback row: stop-at-first-defect with lambda {lam_fb:.2f}/pulse -> P(single) {P_FB:.2f}, "
      f"{PULSES_FB:.1f} pulses per site (model, not demonstrated in SiC)")
hdr = "".join(f"{s[0]:>26}" for s in STRUCTURES)
print(f"   {'route':<33}{hdr}")
COST = np.zeros((len(ROUTES), len(STRUCTURES)))
RES = {}
for i, r in enumerate(ROUTES):
    cells = []
    for j, (label, kind, resolved) in enumerate(STRUCTURES):
        b = evaluate(r, kind, resolved)
        COST[i, j] = b["cost"]
        RES[(i, j)] = b
        dep = f"@{b['depth']:.0f}nm" if b["depth"] is not None else ""
        flag = "" if printable(r, kind) else " (x)"
        cells.append(f"{b['cost']:>7.1f}  s={b['sxy']:>3.0f} {dep:>7}{flag:>4}")
    print(f"   {r['name']:<33}" + "".join(f"{c:>26}" for c in cells))
print("   (x) = that lithography generation cannot print the structure itself")
wr = {}
for i, r in enumerate(ROUTES):
    wr[i] = (evaluate(r, "WGM", False, W_LO)["cost"], evaluate(r, "WGM", False, W_HI)["cost"])
print(f"   microdisk column across radial half-width {W_LO:.0f}-{W_HI:.0f} nm:")
for i, r in enumerate(ROUTES):
    print(f"     {r['name']:<33}{wr[i][1]:>6.1f} - {wr[i][0]:<6.1f}")

print("\n" + "=" * 80)
print("4. PHOTON EFFICIENCY: microdisk vs nanobeam")
print("=" * 80)
F_wgm = float(qp.purcell_from_q_over_v(qp.LUKIN_Q_LOADED, qp.LUKIN_MODE_VOLUME_LAMBDA_N3))
print(f"   microdisk ideal Purcell (3/4pi^2) Q/V = {F_wgm:.1f}  (Lukin 2023 quote {qp.LUKIN_PURCELL_MAX:.0f}; "
      f"measured {qp.LUKIN_PURCELL_MEASURED[0]:.0f}, {qp.LUKIN_PURCELL_MEASURED[1]:.0f} -> "
      f"F/Fmax {qp.LUKIN_PURCELL_MEASURED[0] / F_wgm:.2f}, {qp.LUKIN_PURCELL_MEASURED[1] / F_wgm:.2f} "
      f"for two UNtargeted emitters)")
b_ideal_wgm = float(qp.zpl_beta(1.0, F_wgm))
print(f"   beta at perfect placement: microdisk {b_ideal_wgm:.3f}; nanobeam "
      f"{float(qp.zpl_beta(1.0, 20.0)):.3f} (Fmax 20) - {float(qp.zpl_beta(1.0, 200.0)):.3f} (Fmax 200)")
i220 = [r["name"] for r in ROUTES].index("i-line, 220 nm opening")
u220 = RES[(i220, 1)]["u"]
b220 = qp.zpl_beta(u220[u220 >= USABLE], F_wgm)
print(f"   i-line 220 nm + microdisk, usable nodes: median beta {np.median(b220):.3f}, "
      f"median two-node entanglement rate {np.median(b220[:len(b220)//2] * b220[len(b220)//2:2*(len(b220)//2)]) / b_ideal_wgm**2:.2f} of ideal")

print("\n" + "=" * 80)
print("5. REDUNDANCY: sites to build for N usable microdisk nodes (99% confidence)")
print("=" * 80)
N_LIST = (10, 100, 1000)
red_routes = ["i-line, 350 nm opening", "i-line, 220 nm opening", "KrF, 110 nm opening",
              "fs laser writing", "fs laser + PL feedback", "UV laser writing"]
M = {}
print(f"   {'route':<33}{'p(usable)':>10}" + "".join(f"{'N=' + str(n):>9}" for n in N_LIST))
for name in red_routes:
    i = [r["name"] for r in ROUTES].index(name)
    p = 1.0 / COST[i, 1]
    M[name] = [sc.sites_for_nodes(n, p) for n in N_LIST]
    print(f"   {name:<33}{p:>10.3f}" + "".join(f"{m:>9d}" for m in M[name]))

print("\n" + "=" * 80)
print("6. SPECTRAL MATCHING AND STARK TUNING")
print("=" * 80)
kap = sc.cavity_linewidth_ghz(qp.LUKIN_Q_LOADED)
kap_phc = [sc.cavity_linewidth_ghz(q) for q in qp.CAVITY_Q_RANGE]
f_kap = float(sc.fraction_within(kap / 2.0))
p_pair = sc.pair_match_probability(sc.V2_HOMOGENEOUS_LINEWIDTH_MHZ)
h99 = sc.half_range_for_fraction(0.99)
E99 = float(sc.stark_field_mv_m(h99))
print(f"   inhomogeneous FWHM {sc.V2_INHOMOGENEOUS_FWHM_GHZ:.0f} GHz; homogeneous ~{sc.V2_HOMOGENEOUS_LINEWIDTH_MHZ:.0f} MHz")
print(f"   two untuned V2 within one linewidth of each other: {p_pair * 100:.2f}%")
print(f"   microdisk linewidth (Q {qp.LUKIN_Q_LOADED:.1e}): {kap:.2f} GHz -> only {f_kap * 100:.1f}% of V2 fall "
      f"inside a fixed resonance; nanobeam (Q {qp.CAVITY_Q_RANGE[1]}-{qp.CAVITY_Q_RANGE[0]}): "
      f"{kap_phc[1]:.0f}-{kap_phc[0]:.0f} GHz covers the whole distribution")
print(f"   99% of V2 onto one frequency: +/-{h99:.1f} GHz -> {E99:.1f} MV/m along c at "
      f"{sc.V2_STARK_PARALLEL_GHZ_PER_MV_M} GHz/(MV/m); demonstrated fields reach "
      f"{sc.DEMONSTRATED_FIELD_MV_M:.0f} MV/m ({sc.DEMONSTRATED_FIELD_MV_M / E99:.1f}x margin)")

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(7.4, 6.0))
gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.70)
axA, axB, axC, axD = (fig.add_subplot(gs[k]) for k in range(4))

# (a) tolerance curves
axA.fill_between(sig_grid, p_wgm[W_LO], p_wgm[W_HI], color=C_INK, alpha=0.15, lw=0)
axA.plot(sig_grid, p_wgm[W0], color=C_INK)
axA.plot(sig_grid, p_phc, color=C_GREY)
axA.text(150, float(np.interp(150, sig_grid, p_wgm[W0])) - 0.04, "microdisk", color=C_INK,
         fontsize=6.5, ha="right", va="top")
axA.text(150, float(np.interp(150, sig_grid, p_wgm[W_LO])) - 0.03, f"mode half-width\n{W_LO:.0f}–{W_HI:.0f} nm",
         color="#5f6368", fontsize=6.5, ha="right", va="top")
axA.text(47, 0.42, "nanobeam", color=C_GREY, fontsize=6.5, ha="right", va="center")
marks = [("KrF", ROUTES[2]), ("fs", ROUTES[3]), ("i-line 220", ROUTES[1]),
         ("UV", ROUTES[5]), ("i-line 350", ROUTES[0])]
for lab, r in marks:
    i = ROUTES.index(r)
    s = RES[(i, 1)]["sxy"]
    axA.axvline(s, color=r["col"], lw=0.8, ls=":", ymax=0.97)
    axA.text(s - 1.0, 0.02, lab, color=r["col"], fontsize=6.5, rotation=90, ha="right", va="bottom",
             bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.85))
axA.set_xlim(0, 160)
axA.set_ylim(0, 1.02)
axA.set_xlabel("Lateral placement σ (nm)")
axA.set_ylabel("Single defects usable\n(coupling ≥ 0.5, ideal depth)")
axA.set_title(f"A microdisk tolerates {tol_wgm[W0] / tol_phc:.1f}× the\nplacement error of a nanobeam")

# (b) node-cost matrix
im = axB.imshow(COST, cmap="viridis_r", norm=LogNorm(vmin=1.0, vmax=max(40.0, COST[np.isfinite(COST)].max())),
                aspect="auto")
for i in range(COST.shape[0]):
    for j in range(COST.shape[1]):
        v = COST[i, j]
        txt = f"{v:.0f}" if v >= 10 else f"{v:.1f}"
        rgba = im.cmap(im.norm(v))
        lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
        if printable(ROUTES[i], STRUCTURES[j][1]):
            axB.text(j, i, txt, ha="center", va="center", fontsize=6.5,
                     color="white" if lum < 0.5 else "black")
        else:                                    # fade: not printable at a mature node
            axB.add_patch(mpl.patches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="white",
                                                alpha=0.72, lw=0))
            axB.text(j, i, txt, ha="center", va="center", fontsize=6.5, color="#5f6368", style="italic")
axB.set_xticks(range(len(STRUCTURES)))
axB.set_xticklabels(["nanobeam", "microdisk", "microdisk,\nsplit doublet"])
axB.set_yticks(range(len(ROUTES)))
axB.set_yticklabels([r["name"] for r in ROUTES])
for tl, r in zip(axB.get_yticklabels(), ROUTES):
    tl.set_color(r["col"] if r["col"] != C_GREY else "#5f6368")
axB.tick_params(length=0)
for sp in axB.spines.values():
    sp.set_visible(False)
cb = fig.colorbar(im, ax=axB, fraction=0.05, pad=0.03)
cb.set_label("Sites per usable node\n(faded: not printable at i-line/KrF)", fontsize=6.5)
cb.ax.tick_params(labelsize=6.5)
c_il = COST[i220, 1]
c_eb = COST[[r["name"] for r in ROUTES].index("e-beam 20 nm opening (research)"), 1]
axB.set_title(f"i-line + microdisk: {c_il:.1f} sites per node,\nvs {c_eb:.1f} with e-beam placement")

# (c) redundancy
Ns = np.unique(np.round(np.logspace(0, 3, 25)).astype(int))
ends = []
for name, short in [("fs laser writing", "fs laser"), ("i-line, 220 nm opening", "i-line 220 nm"),
                    ("fs laser + PL feedback", "fs + feedback")]:
    r = ROUTES[[q["name"] for q in ROUTES].index(name)]
    p = 1.0 / COST[ROUTES.index(r), 1]
    ms = [sc.sites_for_nodes(n, p) for n in Ns]
    axC.plot(Ns, ms, color=r["col"])
    ends.append([np.log10(ms[-1]), short, r["col"]])
axC.plot(Ns, Ns, color=C_GREY, ls="--", lw=1.0)
ends.append([np.log10(Ns[-1]), "perfect yield", "#5f6368"])
ends.sort(key=lambda e: e[0])
GAP_DEC = 0.27                                   # minimum label separation, decades
for k in range(1, len(ends)):
    ends[k][0] = max(ends[k][0], ends[k - 1][0] + GAP_DEC)
for y, lab, col in ends:
    axC.text(Ns[-1] * 1.12, 10 ** y, lab, color=col, fontsize=6.5, va="center")
axC.set_xscale("log")
axC.set_yscale("log")
axC.set_xlim(0.8, 1.2e3)
axC.set_xlabel("Usable nodes wanted")
axC.set_ylabel("Microdisks to build\n(99% confidence)")
axC.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axC.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
m_il, m_fb = M["i-line, 220 nm opening"][1], M["fs laser + PL feedback"][1]
axC.set_title(f"100 nodes: build {m_il} implanted or\n{m_fb} feedback-written microdisks")

# (d) spectral tuning
h = np.logspace(-2, np.log10(300.0), 300)
axD.plot(h, sc.fraction_within(h), color=C_INK)
axD.plot([kap / 2], [f_kap], "o", color=C_INK, ms=4)
axD.annotate(f"inside one microdisk\nlinewidth: {f_kap * 100:.0f}%", (kap / 2, f_kap), xytext=(0.012, 0.42),
             fontsize=6.5, color=C_INK, arrowprops=dict(arrowstyle="-", lw=0.6, color=C_INK))
axD.plot([h99], [0.99], "o", color="#c2185b", ms=4)
axD.annotate(f"99%: ±{h99:.0f} GHz = {E99:.1f} MV/m", (h99, 0.99), xytext=(0.012, 0.86),
             fontsize=6.5, color="#c2185b", arrowprops=dict(arrowstyle="-", lw=0.6, color="#c2185b"))
h_demo = sc.DEMONSTRATED_FIELD_MV_M * sc.V2_STARK_PARALLEL_GHZ_PER_MV_M
axD.axvline(h_demo, color=C_GREY, lw=0.8, ls=":")
axD.text(h_demo * 0.85, 0.08, "field reached with\ngraphene electrodes", color="#5f6368", fontsize=6.5,
         ha="right", va="bottom")
axD.set_xscale("log")
axD.set_xlim(1e-2, 300.0)
axD.set_ylim(0, 1.05)
axD.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axD.set_xlabel("Tuning half-range (GHz)")
axD.set_ylabel("Fraction of V2 on one\ncommon frequency")
top = axD.secondary_xaxis("top", functions=(lambda g: g / sc.V2_STARK_PARALLEL_GHZ_PER_MV_M,
                                            lambda e: e * sc.V2_STARK_PARALLEL_GHZ_PER_MV_M))
top.set_xlabel("Stark field along c (MV/m)", fontsize=6.5)
top.tick_params(labelsize=6.5)
top.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axD.set_title(f"±{h99:.0f} GHz Stark tuning puts 99% of V2\non one frequency", pad=26)

for ax, letter in zip((axA, axB, axC, axD), "abcd"):
    ax.text(-0.02, 1.0, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            ha="right", va="bottom")
    ax.texts[-1].set_position((-0.30 if ax is not axB else -0.74, 1.12))

os.makedirs(OUT_DIR, exist_ok=True)
out = os.path.join(OUT_DIR, "mature_node_scaling.png")
fig.savefig(out)

# Render-then-verify: no overlapping text, nothing outside the canvas
fig.canvas.draw()
r_ = fig.canvas.get_renderer()
texts = [(t, mpl.text.Text.get_window_extent(t, r_)) for t in fig.findobj(mpl.text.Text)
         if t.get_text().strip() and t.get_visible()]
overl = [(a.get_text()[:25], b.get_text()[:25]) for k, (a, ba) in enumerate(texts)
         for b, bb in texts[k + 1:] if ba.overlaps(bb)]
print(f"\nfigure: {out}\ntext overlaps: {len(overl)} {overl[:6]}")

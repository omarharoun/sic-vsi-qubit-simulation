
"""
run_node_budget.py

End-to-end yield and performance budget, fabricated sites -> operational
spin-photon nodes, for the baseline microdisk flow (B) and the waveguide
fallback (F). Conservative / base / optimistic cases, a global uncertainty
run, a one-at-a-time sensitivity sweep, and correlation-aware resource counts
for 100 and 1000 usable nodes.

Run with:  python run_node_budget.py      (numpy, scipy, matplotlib)
"""

import os
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

import node_budget as nb
import microdisk_mode as md
import scaling as sc

OUT_DIR = os.path.join(os.path.dirname(__file__), "outputs")
RNG = np.random.default_rng(20260928)
SCEN = ("conservative", "base", "optimistic")
LAM_GRID = (0.5, 1.0, 1.5, 2.0, 3.0)          # <= ~3x the Lukin-like density (see text)
ETA_GRID = (0.3, 0.5, 0.65, 0.8)
N_LIST = (100, 1000)
N_DISKS = 20_000

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titlepad": 6,
    "legend.frameon": False, "lines.linewidth": 1.6,
})
COL = {"conservative": "#b0530a", "base": "#1b2a49", "optimistic": "#0b7d8c", "fallback": "#7d5ba6"}

report = dict(warning="Exploratory scenarios; the linewidth fidelity proxy is not a protocol result (see link_protocol.py). Conservative rare-event estimates may be undersampled. Fallback uses different photon acceptance criteria.", criteria=dict(u_min=nb.U_MIN, v_min=nb.V_MIN, eta_node_min=nb.ETA_NODE_MIN, u_crowd=nb.U_CROWD),
              scenarios={}, fallback={}, notes=[])

# ---------------------------------------------------------------------------
print("=" * 80)
print("1. DESIGN CHOICE per scenario (V2 per disk with u>=0.5, overcoupling)")
print("=" * 80)
design = {}
for s in SCEN:
    p = nb.scenario(s)
    best = None
    for lam in LAM_GRID:
        for eo in ETA_GRID:
            r = nb.simulate_microdisks(p, 5000, lam, eo, RNG, keep_links=False)
            if best is None or r["p_usable"] > best[0]:
                best = (r["p_usable"], lam, eo)
    design[s] = best[1:]
    print(f"   {s:<13} lambda_good {best[1]:.1f}, eta_out {best[2]:.2f}  (p_usable {best[0]:.4f})")
p_hi = nb.simulate_microdisks(nb.scenario("base"), 5000, 6.0, 0.8, RNG, keep_links=False)["p_usable"]
print(f"   base at lambda_good 6 (unvalidated density, ~6x Lukin-like): p_usable {p_hi:.3f}")
report["notes"].append(f"base p_usable at lambda_good=6 (outside validated density) = {p_hi:.3f}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 80)
print("2. BASELINE B: waterfall, nodes, links, resources")
print("=" * 80)
runs = {}
for s in SCEN:
    p = nb.scenario(s)
    lam, eo = design[s]
    r = nb.simulate_microdisks(p, N_DISKS, lam, eo, RNG)
    runs[s] = r
    print(f"\n   [{s}]  p_usable = {r['p_usable']:.4f}  (mean V2 in sampled annulus {r['mean_emitters']:.1f}; "
          f"'exactly one coupled emitter' would be {r['exactly_one_coupled']:.3f})")
    prev = 1.0
    for lab, v in r["waterfall"]:
        print(f"     {lab:<42}{v:8.4f}   step {v / prev if prev > 0 else float('nan'):.3f}")
        prev = v
    res = dict(design=dict(lambda_good=lam, eta_out=eo), p_usable=r["p_usable"],
               waterfall=r["waterfall"], exactly_one=r["exactly_one_coupled"])
    if "node" in r and r["node"]["eta_node"].size >= 2:
        lk = nb.link_metrics(r["node"], p, RNG)
        rate_med = float(np.median(lk["rate_hz"]))
        mem = nb.memory_requirement_s(rate_med)
        fid = lk["fidelity"]
        res.update(link=dict(rate_hz_median=rate_med, rate_hz_p10=float(np.quantile(lk["rate_hz"], 0.1)),
                             rate_hz_p90=float(np.quantile(lk["rate_hz"], 0.9)),
                             fidelity_median=float(np.median(fid)), fidelity_p10=float(np.quantile(fid, 0.1)),
                             fidelity_p90=float(np.quantile(fid, 0.9)),
                             frac_proxy_above_reference_0867=float(np.mean(fid >= 0.867)),
                             eta_total_median=float(np.median(lk["eta_total"])),
                             memory_required_s=mem),
                   node=dict(u_median=float(np.median(r["node"]["u"])), F_median=float(np.median(r["node"]["F"])),
                             field_median=float(np.median(r["node"]["field"])),
                             field_p90=float(np.quantile(r["node"]["field"], 0.9))))
        print(f"     links: rate median {rate_med:.2g} Hz (10-90% {res['link']['rate_hz_p10']:.2g}-"
              f"{res['link']['rate_hz_p90']:.2g}); raw fidelity median {res['link']['fidelity_median']:.3f} "
              f"(10-90% {res['link']['fidelity_p10']:.3f}-{res['link']['fidelity_p90']:.3f}); "
              f"{100 * res['link']['frac_proxy_above_reference_0867']:.0f}% of links above the illustrative 0.867 proxy reference")
        print(f"     [proxy, superseded] ad hoc 10-pair memory estimate {mem:.2g} s; use "
              f"link_protocol.memory_requirement (waiting-time model) instead")
    need = {}
    for N in N_LIST:
        m_boot = nb.sites_needed(r, N, RNG) if r["p_usable"] > 0 else np.inf
        m_bin = sc.sites_for_nodes(N, r["p_usable"]) if r["p_usable"] > 0 else np.inf
        need[N] = dict(sites_chip_bootstrap=m_boot, sites_independent_binomial=m_bin)
        if np.isfinite(m_boot):
            print(f"     N={N:>4}: disks to fabricate (99%) {m_boot:,.0f}  [independent-binomial would say {m_bin:,}]")
        else:
            n_ok = int(r["usable"].sum())
            print(f"     N={N:>4}: not estimable - {n_ok} usable of {r['usable'].size:,} simulated disks "
                  f"(rule-of-three 95% bound: p_usable < {3 / r['usable'].size:.1e})")
            need[N]["not_estimable"] = dict(usable=n_ok, simulated=int(r["usable"].size),
                                            p_upper_95=3 / r["usable"].size)
    res["sites"] = need
    # test overhead and hardware
    if np.isfinite(need[100]["sites_chip_bootstrap"]):
        ov = {}
        for N in N_LIST:
            M = need[N]["sites_chip_bootstrap"]
            n_cand = max(N, r["waterfall"][-2][1] * M)          # disks reaching qualification
            hours = M * p["t_screen_h"] + n_cand * p["t_qual_h"]
            ov[N] = dict(cryostat_hours=hours, cryostat_weeks_at_100h=hours / 100.0,
                         dc_stark_lines=N, optical_io_channels=N, operating_duty=1 - p["recal_duty"])
        res["overhead"] = ov
        print(f"     test time: N=100 {ov[100]['cryostat_hours']:,.0f} h, N=1000 {ov[1000]['cryostat_hours']:,.0f} h "
              f"(~{ov[1000]['cryostat_weeks_at_100h']:.0f} setup-weeks at 100 h/week)")
    report["scenarios"][s] = res

# ---------------------------------------------------------------------------
print("\n" + "=" * 80)
print("3. FALLBACK F: cavity-free a-plane waveguide nodes (>=0.7 um film)")
print("=" * 80)
fb_runs = {}
for s in SCEN:
    p = nb.scenario(s)
    best = None
    for lam in (0.5, 1.0, 2.0, 3.0):
        r = nb.simulate_waveguides(p, 6000, lam, RNG, keep_links=False)
        if best is None or r["p_usable"] > best[0]:
            best = (r["p_usable"], lam)
    r = nb.simulate_waveguides(p, N_DISKS, best[1], RNG)
    fb_runs[s] = r
    res = dict(lambda_seg=best[1], p_usable=r["p_usable"])
    if "node" in r and r["node"]["eta_node"].size >= 2:
        lk = nb.link_metrics(r["node"], p, RNG)
        res["link"] = dict(rate_hz_median=float(np.median(lk["rate_hz"])),
                           fidelity_median=float(np.median(lk["fidelity"])),
                           frac_proxy_above_reference_0867=float(np.mean(lk["fidelity"] >= 0.867)),
                           memory_required_s=nb.memory_requirement_s(float(np.median(lk["rate_hz"]))))
    res["sites"] = {N: nb.sites_needed(r, N, RNG) if r["p_usable"] > 0 else np.inf for N in N_LIST}
    report["fallback"][s] = res
    lnk = res.get("link", {})
    print(f"   {s:<13} p_usable {r['p_usable']:.3f}; sites for 100/1000: {res['sites'][100]:,.0f} / "
          f"{res['sites'][1000]:,.0f}; link rate {lnk.get('rate_hz_median', float('nan')):.2g} Hz, "
          f"fidelity {lnk.get('fidelity_median', float('nan')):.3f}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 80)
print("4. SENSITIVITY: one parameter group to its conservative / optimistic value (base design)")
print("=" * 80)
GROUPS = {
    "cavity registration": ["sigma_reg_ghz"],
    "thin-film spectral diffusion": ["gsd_ref_mhz", "gsd_exponent", "gsd_lognorm"],
    "Stark reach": ["field_mode", "c2_ghz_per_mvm2", "c1_ghz_per_mvm", "e_max_mvm"],
    "tuning degradation": ["e_deg_mvm"],
    "inhomogeneous width": ["sigma_inh_ghz"],
    "charge/photo-stability": ["p_stable"],
    "intrinsic Q": ["q_int_med", "q_int_sigma_ln"],
    "backscatter doublet": ["doublet_resolved"],
    "extra-emitter handling": ["ionize_extras"],
    "device yield": ["p_dev"],
    "T2 retention": ["p_t2"],
    "dose calibration": ["dose_cal_sigma_ln"],
}
lam_b, eo_b = design["base"]
p_base = nb.simulate_microdisks(nb.scenario("base"), 8000, lam_b, eo_b, RNG, keep_links=False)["p_usable"]
tornado = []
for gname, keys in GROUPS.items():
    vals = {}
    for side in ("conservative", "optimistic"):
        over = {k: nb.SCENARIOS[k][side] for k in keys}
        vals[side] = nb.simulate_microdisks(nb.scenario("base", **over), 8000, lam_b, eo_b, RNG,
                                            keep_links=False)["p_usable"]
    tornado.append((gname, vals["conservative"], vals["optimistic"]))
tornado.sort(key=lambda t: np.log10(max(t[2], 1e-5)) - np.log10(max(t[1], 1e-5)), reverse=True)
for g, lo, hi in tornado:
    print(f"   {g:<46} p_usable {lo:.4f} .. {hi:.4f}   (base {p_base:.4f})")
report["tornado"] = dict(base=p_base, groups=[dict(group=g, conservative=lo, optimistic=hi) for g, lo, hi in tornado])

# ---------------------------------------------------------------------------
print("\n" + "=" * 80)
print("5. GLOBAL UNCERTAINTY (all parameters drawn between their bounds; base design fixed)")
print("=" * 80)
LOG_KEYS = {"gsd_ref_mhz", "sigma_reg_ghz", "q_int_med", "e_max_mvm", "c1_ghz_per_mvm"}
K = 160
pu, mneed = [], {N: [] for N in N_LIST}
for _ in range(K):
    over = {}
    for k, v in nb.SCENARIOS.items():
        lo, hi = v["conservative"], v["optimistic"]
        if isinstance(lo, (bool, str, np.bool_)) or isinstance(hi, (bool, str)):
            over[k] = v[RNG.choice(SCEN)]
        elif not np.isfinite(hi) or not np.isfinite(lo):
            over[k] = np.exp(RNG.uniform(np.log(v["conservative"] if np.isfinite(v["conservative"]) else 1e3),
                                         np.log(1e3)))
        elif k in LOG_KEYS:
            over[k] = float(np.exp(RNG.uniform(np.log(min(lo, hi)), np.log(max(lo, hi)))))
        else:
            over[k] = float(RNG.uniform(min(lo, hi), max(lo, hi)))
    r = nb.simulate_microdisks(nb.scenario("base", **over), 3000, lam_b, eo_b, RNG, keep_links=False)
    pu.append(r["p_usable"])
    for N in N_LIST:
        mneed[N].append(sc.sites_for_nodes(N, r["p_usable"]) if r["p_usable"] > 1e-4 else np.inf)
pu = np.array(pu)
glob = dict(p_usable_p10=float(np.quantile(pu, 0.1)), p_usable_median=float(np.median(pu)),
            p_usable_p90=float(np.quantile(pu, 0.9)), frac_draws_p_below_1pct=float(np.mean(pu < 0.01)))
for N in N_LIST:
    arr = np.array(mneed[N], float)
    glob[f"sites_{N}_p10"] = float(np.quantile(arr, 0.1))
    glob[f"sites_{N}_median"] = float(np.quantile(arr, 0.5))
    glob[f"sites_{N}_p90"] = float(np.quantile(arr, 0.9))
report["global_uncertainty"] = glob
print(f"   p_usable: median {glob['p_usable_median']:.3f}, 10-90% {glob['p_usable_p10']:.4f}-{glob['p_usable_p90']:.3f}; "
      f"{100 * glob['frac_draws_p_below_1pct']:.0f}% of draws below 1%")
for N in N_LIST:
    print(f"   sites for N={N}: median {glob[f'sites_{N}_median']:,.0f}, 10-90% "
          f"{glob[f'sites_{N}_p10']:,.0f} - {glob[f'sites_{N}_p90']:,.0f}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 80)
print("6. ALIGNED-IMPLANT VARIANT: depth, straggle, damage in this same device")
print("=" * 80)
mode = nb.mode_tables()
t_mid = 535.0
# Only verified anchor: 14 keV He -> 95 nm projected range in 3C-SiC (arXiv:2405.02035, full text).
# The mid-film energy is NOT estimated here (needs SRIM); straggle below is an assumed bracket.
print("   verified anchor: 14 keV He -> Rp 95 nm (3C-SiC, simulation quoted in arXiv:2405.02035)")
print("   mid-film depth 225-310 nm needs He well above 14 keV (Babin used 6 keV for 30-40 nm);")
print("   energy and straggle require a SRIM run; stopping.py gives 187 nm at 14 keV (~2x too deep)")
imp = {}
for sig_lat in (50.0, 70.0, 95.0):
    s_xy = np.sqrt((220.0 / 4) ** 2 + sig_lat ** 2 + (sc.ILINE_OVERLAY_NM / 3) ** 2)
    zz = RNG.normal(0.0, 80.0, 100000)                     # ASSUMED vertical straggle (40-100 nm bracket, mid value)
    rr = -30.0 + RNG.normal(0.0, s_xy, 100000)
    u = md.coupling(rr, zz, mode["base"])
    imp[sig_lat] = (s_xy, float(np.mean(u >= 0.5)))
    print(f"   i-line 220 nm opening, lateral straggle {sig_lat:.0f} nm: sigma_xy {s_xy:.0f} nm -> "
          f"{100 * imp[sig_lat][1]:.0f}% of implanted V2 at u >= 0.5 (metric-B limit 138 nm)")
for lam_ion in (0.085, 0.27):
    n_ion = 1.0 / lam_ion
    flu = n_ion / (np.pi * (110e-7) ** 2)
    print(f"   conversion {lam_ion:.3f}/ion: {n_ion:.1f} ions per opening for lambda=1 -> local fluence "
          f"{flu:.1e} cm^-2 = {flu / 1e11:.2f}x Babin's 1e11 cm^-2")
report["aligned_implant"] = dict(energy_keV="not estimated (needs SRIM)", vertical_straggle_nm_assumed=80.0,
                                 coupled_fraction={str(k): v for k, v in imp.items()})

os.makedirs(OUT_DIR, exist_ok=True)
json.dump(report, open(os.path.join(OUT_DIR, "node_budget.json"), "w"), indent=1, default=float)

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(7.4, 6.4))
gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.95, width_ratios=[1.15, 1.0])
axA, axB, axC, axD = (fig.add_subplot(gs[i]) for i in range(4))

labels = [lab for lab, _ in runs["base"]["waterfall"]]
xs = np.arange(len(labels) + 1)
for s in SCEN:
    vals = [1.0] + [max(v, 1e-5) for _, v in runs[s]["waterfall"]]
    axA.plot(vals, xs, "-o", color=COL[s], ms=3, lw=1.2)
    axA.text(1.2e-4, {"conservative": 1.0, "base": 1.8, "optimistic": 2.6}[s], (f"{s}: {runs[s]['p_usable']:.2g}" if runs[s]['p_usable'] > 0 else f"{s}: 0 of {N_DISKS // 1000}k simulated"),
             color=COL[s], fontsize=6.5, ha="left", va="center")
axA.set_yticks(xs)
axA.set_yticklabels(["fabricated sites"] + labels)
axA.invert_yaxis()
axA.set_xscale("log")
axA.set_xlim(8e-5, 1.6)
axA.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axA.set_xlabel("Fraction of fabricated disks remaining")
b_final = runs["base"]["p_usable"]
axA.set_title(f"Base keeps {100 * b_final:.0f}% of disks\n(conservative: {100 * runs['conservative']['p_usable']:.2g}%)")

gl = [t[0] for t in tornado][:8][::-1]
lo = [max(t[1], 1e-4) for t in tornado][:8][::-1]
hi = [max(t[2], 1e-4) for t in tornado][:8][::-1]
yy = np.arange(len(gl))
for y_, l_, h_ in zip(yy, lo, hi):
    axB.plot([l_, h_], [y_, y_], color="#9aa0a6", lw=3, solid_capstyle="butt")
    axB.plot([l_], [y_], "o", color=COL["conservative"], ms=4)
    axB.plot([h_], [y_], "o", color=COL["optimistic"], ms=4)
axB.axvline(p_base, color=COL["base"], lw=1.0)
axB.set_yticks(yy)
axB.set_yticklabels(gl)
axB.set_xscale("log")
axB.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axB.set_xlabel("Usable fraction (others at base)")
axB.set_title(f"Largest lever: {tornado[0][0]}")

Ns = np.unique(np.round(np.logspace(1, 3, 12)).astype(int))
ends = []
for s in SCEN:
    if runs[s]["p_usable"] <= 0:
        continue
    ms = [nb.sites_needed(runs[s], n, RNG, n_boot=150) for n in Ns]
    axC.plot(Ns, ms, color=COL[s])
    ends.append([np.log10(ms[-1]), s, COL[s]])
fb = fb_runs["base"]
if fb["p_usable"] > 0:
    ms = [nb.sites_needed(fb, n, RNG, n_boot=150) for n in Ns]
    axC.plot(Ns, ms, color=COL["fallback"], ls="--")
    ends.append([np.log10(ms[-1]), "fallback (base)", COL["fallback"]])
ends.sort(key=lambda e: e[0])
for k in range(1, len(ends)):
    ends[k][0] = max(ends[k][0], ends[k - 1][0] + 0.42)
for y_, lab, col in ends:
    axC.text(Ns[-1] * 1.1, 10 ** y_, lab, color=col, fontsize=6.5, va="center")
for N, dx in ((100, 1.08), (1000, 0.93)):
    g_ = report["global_uncertainty"]
    axC.errorbar([N * dx], [g_[f"sites_{N}_median"]],
                 yerr=[[g_[f"sites_{N}_median"] - g_[f"sites_{N}_p10"]], [g_[f"sites_{N}_p90"] - g_[f"sites_{N}_median"]]],
                 fmt="s", ms=3, color="#5f6368", capsize=2, lw=0.9)
axC.text(11, 3.5e3, "grey: all-parameter\n10-90% range", color="#5f6368", fontsize=6.5, va="center")
axC.plot(Ns, Ns, color="#9aa0a6", lw=0.8, ls=":")
axC.set_xscale("log")
axC.set_yscale("log")
axC.set_xlim(9, 1.15e3)
axC.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axC.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
axC.set_xlabel("Usable nodes wanted")
axC.set_ylabel("Disks / sites to fabricate\n(99%, chip-correlated)")
m100 = report["scenarios"]["base"]["sites"][100]["sites_chip_bootstrap"]
m1000 = report["scenarios"]["base"]["sites"][1000]["sites_chip_bootstrap"]
axC.set_title(f"Base: {m100:,.0f} disks for 100 nodes,\n{m1000:,.0f} for 1,000")

for s, col in (("base", COL["base"]), ("optimistic", COL["optimistic"])):
    if "node" not in runs[s] or runs[s]["node"]["eta_node"].size < 2:
        continue
    lk = nb.link_metrics(runs[s]["node"], nb.scenario(s), RNG, n_pairs=3000)
    axD.scatter(lk["rate_hz"], lk["fidelity"], s=2, color=col, alpha=0.25, lw=0)
    if s == "base":
        axD.text(np.median(lk["rate_hz"]), np.quantile(lk["fidelity"], 0.995) + 0.006, "microdisk,\nbase",
                 color=col, fontsize=6.5, ha="center", va="bottom")
    else:
        axD.text(np.quantile(lk["rate_hz"], 0.01) * 0.75, 0.905, "microdisk, optimistic",
                 color=col, fontsize=6.5, ha="right", va="center")
if "node" in fb_runs["base"] and fb_runs["base"]["node"]["eta_node"].size >= 2:
    lk = nb.link_metrics(fb_runs["base"]["node"], nb.scenario("base"), RNG, n_pairs=3000)
    axD.scatter(lk["rate_hz"], lk["fidelity"], s=2, color=COL["fallback"], alpha=0.25, lw=0)
    axD.text(np.quantile(lk["rate_hz"], 0.5) * 0.7, np.quantile(lk["fidelity"], 0.995) + 0.006, "waveguide\nfallback",
             color=COL["fallback"], fontsize=6.5, ha="left", va="bottom")
axD.axhline(0.867, color="#5f6368", lw=0.8, ls=":")
axD.text(0.03, 0.873, "illustrative proxy reference 0.867", color="#5f6368", fontsize=6.5, transform=axD.get_yaxis_transform())
axD.set_xscale("log")
axD.set_xlim(0.5, 3e5)
axD.set_ylim(0.715, 0.92)
axD.set_xticks([1, 10, 100, 1e3, 1e4, 1e5])
axD.set_xticklabels(["1", "10", "100", "1k", "10k", "100k"])
axD.set_yticks([0.72, 0.76, 0.80, 0.84, 0.88, 0.92])
axD.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
axD.set_xlabel("proxy link rate (Hz)")
axD.set_ylabel("linewidth fidelity proxy")
fbase = report["scenarios"]["base"]["link"]["fidelity_median"]
axD.set_title(f"Linewidth proxy (not a protocol result):\nbase median {fbase:.2f}")
fig.canvas.draw()
_r = fig.canvas.get_renderer()
for ax, letter in zip((axA, axB, axC, axD), "abcd"):
    bb = ax.get_tightbbox(_r).transformed(fig.transFigure.inverted())
    fig.text(bb.x0 - 0.005, bb.y1 + 0.004, letter, fontsize=10, fontweight="bold", ha="right", va="bottom")
out = os.path.join(OUT_DIR, "node_budget.png")
fig.savefig(out)
fig.canvas.draw()
r_ = fig.canvas.get_renderer()
texts = [(t, mpl.text.Text.get_window_extent(t, r_)) for t in fig.findobj(mpl.text.Text)
         if t.get_text().strip() and t.get_visible()]
ov = [(a.get_text()[:18], b.get_text()[:18]) for i, (a, ba) in enumerate(texts) for b, bb in texts[i + 1:]
      if ba.overlaps(bb)]
print(f"\nfigure: {out}; text overlaps: {len(ov)} {ov[:6]}")

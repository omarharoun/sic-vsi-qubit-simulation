"""
run_link_protocol.py -- Barrett-Kok link analysis for V2 microdisk nodes.

Outputs: outputs/link_protocol.png, outputs/link_protocol.json, stdout report.
Status tags: M = measured (source in sources.md), P = model prediction,
A = assumption, S = speculative requirement.
Run: PYTHONPATH=. python run_link_protocol.py
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import link_protocol as lp

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
TAU0 = 11.3e-9      # M: bulk V2 lifetime (as used in node_budget; Lukin 2023 comparison value)
XI = 0.0563         # P: effective ZPL-into-mode factor; reproduces Lukin's F = 30/39 from 4.2/3.5 ns
F_MAX, Q_INT, ETA_OUT = 77.9, 1.3e5, 0.65   # P (microdisk_mode), M (Lukin Q), A (base-design overcoupling)


def tau_from_purcell(F):
    return TAU0 / (1 + F * XI)


def beta_from_purcell(F):
    return F * XI / (1 + F * XI)


# ---------------------------------------------------------------------------
# Node pairs
# ---------------------------------------------------------------------------
F_hi, F_lo = F_MAX * (1 - ETA_OUT) * 0.8, F_MAX * (1 - ETA_OUT) * 0.5     # base design, u = 0.8 / 0.5
PAIRS = {
    "Lukin 2023 pair": dict(tau=(4.2e-9, 3.5e-9), status="M",
                            note="measured Purcell-shortened lifetimes of the two V2 in one microdisk"),
    "base-design pair": dict(tau=(tau_from_purcell(F_hi), tau_from_purcell(F_lo)), status="P",
                             beta=(beta_from_purcell(F_hi), beta_from_purcell(F_lo)),
                             note="overcoupled design (eta_out 0.65), couplings u = 0.8 and 0.5"),
}
# M: on-resonance single-scan linewidth minus lifetime limit (Lukin 2023: 54.3/63.4 MHz vs 37.9/45.5 MHz)
EXCESS_HZ = (54.3e6 - 1 / (2 * math.pi * 4.2e-9), 63.4e6 - 1 / (2 * math.pi * 3.5e-9))
T2_HAHN = (0.49e-3, 0.85e-3)   # M: V2 laser-written (Feije 2026) / V1, not V2 (Nagy 2019)
T2_DD = 3.6e-3                 # M: V2 dynamical decoupling (Feije 2026)

# ---------------------------------------------------------------------------
# Timing (one BK attempt)
# ---------------------------------------------------------------------------
TIMING = dict(t_exc=1e-9, t_pi=50e-9, t_latency=100e-9)          # A
T_INIT = {"80 us (measured, V1)": 80e-6, "10 us (speculative)": 10e-6}
T_START = 1.0e-9                                                  # A: laser-rejection gate after the pulse

# Collection chain beyond the cavity (per node, per photon)
CHAIN = dict(fiber=0.24, route=0.8, filt=0.9, det=0.9)            # fiber M (Lukin, up to 24%); others A
TOPOLOGY = {"one of two directions": 0.5, "both directions / unidirectional": 1.0}   # A: explicit switch

ERR_SETS = {
    "optimistic": dict(eps_init=0.005, eps_pi=0.002, eps_sel=0.001, eps_2ph=0.005, eps_isc=0.003, sigma_phi=0.05, snr=100.0),
    "base": dict(lp.DEFAULT_ERRORS),
    "conservative": dict(eps_init=0.05, eps_pi=0.02, eps_sel=0.02, eps_2ph=0.05, eps_isc=0.03, sigma_phi=0.2, snr=10.0),
}


def spectral_inputs(excess, interp, t_sep, tau_c):
    """Excess linewidth -> (g_A, g_B, sigma_pair, rho) under one interpretation."""
    if interp == "Markovian":
        return lp.markov_g_from_excess(excess[0]), lp.markov_g_from_excess(excess[1]), 0.0, 1.0
    s = math.hypot(lp.sigma_from_excess(excess[0]), lp.sigma_from_excess(excess[1]))
    return 0.0, 0.0, s, lp.round_correlation(t_sep, tau_c)


INTERPS = {   # label: (interpretation, tau_c)
    "all Markovian (worst)": ("Markovian", None),
    "all slow, frozen over attempt": ("slow", np.inf),
    "all slow, tau_c = 1 us": ("slow", 1e-6),
    "all slow, tau_c = 0.1 us": ("slow", 0.1e-6),
}
SHORT = {"all Markovian (worst)": "all Markovian (worst)", "all slow, frozen over attempt": "slow, frozen",
         "all slow, tau_c = 1 us": "slow, tau_c = 1 us", "all slow, tau_c = 0.1 us": "slow, tau_c = 0.1 us"}
COLORS = {"all Markovian (worst)": "#444444", "all slow, frozen over attempt": "#0072B2",
          "all slow, tau_c = 1 us": "#56B4E9", "all slow, tau_c = 0.1 us": "#E69F00"}


def evaluate(pair, interp_label, t_stop, errors, t_init, topo=0.5, chain=CHAIN, excess=EXCESS_HZ,
             tau_coinc=np.inf, match_lifetimes=False):
    tA, tB = PAIRS[pair]["tau"]
    if match_lifetimes:
        tA = tB = 0.5 * (tA + tB)
    GA, GB = 1 / tA, 1 / tB
    t_sep = TIMING["t_exc"] + t_stop + TIMING["t_pi"]
    kind, tau_c = INTERPS[interp_label]
    gA, gB, s, rho = spectral_inputs(excess, kind, t_sep, tau_c)
    ph = lp.photonic(GA, GB, gA, gB, D0=2 * math.pi * 5e6, sigma=s, rho=rho,
                     t_start=T_START, t_stop=t_stop, tau_coinc=tau_coinc, n=300)
    beta = PAIRS["base-design pair"]["beta"]
    down = chain["fiber"] * chain["route"] * chain["filt"] * chain["det"]
    etaA, etaB = beta[0] * ETA_OUT * topo * down, beta[1] * ETA_OUT * topo * down
    e = dict(errors)
    e_spin = 1 - math.exp(-(2 * t_sep / T2_HAHN[0]) ** 3)          # echo-protected dephasing over the attempt
    e["eps_pi"] = e.get("eps_pi", 0.0) + e_spin
    h = lp.herald(etaA, etaB, ph, t_stop - T_START, e)
    T_att = lp.attempt_time(t_init, TIMING["t_exc"], t_stop, TIMING["t_pi"], TIMING["t_latency"])
    mem = lp.memory_requirement(h["p_success"], T_att, eps_mem=0.01)
    return dict(F=h["F"], F_photonic=h["F_photonic"], acceptance=ph["acceptance"], p=h["p_success"],
                rate_hz=h["p_success"] / T_att, T_att=T_att, eta=(etaA, etaB), rho=rho,
                background_per_round=h["background_fraction_per_round"], spin_dephasing=e_spin, **mem)


def main():
    os.makedirs(OUT, exist_ok=True)
    rep = dict(status_legend="M measured, P model prediction, A assumption, S speculative requirement")
    tauA, tauB = PAIRS["base-design pair"]["tau"]
    print("=" * 80)
    print("BARRETT-KOK LINK MODEL: V2 microdisk nodes (conditional fidelity, success, rate, memory)")
    print("=" * 80)
    print(f"base-design pair (P): F_P = {F_hi:.1f}/{F_lo:.1f} -> tau = {tauA*1e9:.2f}/{tauB*1e9:.2f} ns, "
          f"beta = {PAIRS['base-design pair']['beta'][0]:.3f}/{PAIRS['base-design pair']['beta'][1]:.3f}")
    print(f"Lukin 2023 pair (M): tau = 4.2/3.5 ns; excess linewidth over lifetime limit = "
          f"{EXCESS_HZ[0]/1e6:.1f}/{EXCESS_HZ[1]/1e6:.1f} MHz (M)")

    # ---- 1. photonic fidelity: interpretation x pair, t_stop = 3 tau_max
    print("\n1. PHOTONIC CONDITIONAL FIDELITY (window 1 ns .. 3 tau_long; residual lock offset 5 MHz, A)")
    rows = {}
    for pair in PAIRS:
        t_stop = 3 * max(PAIRS[pair]["tau"])
        for lab in INTERPS:
            r = evaluate(pair, lab, t_stop, ERR_SETS["base"], 80e-6)
            rm = evaluate(pair, lab, t_stop, ERR_SETS["base"], 80e-6, match_lifetimes=True)
            rows[f"{pair} | {lab}"] = dict(F_photonic=r["F_photonic"], F_photonic_matched_lifetimes=rm["F_photonic"],
                                           acceptance=r["acceptance"], rho=r["rho"])
            print(f"   {pair:17s} {lab:30s} F_ph {r['F_photonic']:.4f}  (lifetimes matched: {rm['F_photonic']:.4f})"
                  f"  accept {r['acceptance']:.3f}  rho {r['rho']:.3f}")
    rep["photonic"] = rows

    # ---- 2. full conditional fidelity, success, rate, memory at the operating point
    print("\n2. FULL CONDITIONAL LINK (base-design pair, window 1 ns .. 3 tau_long)")
    t_op = 3 * max(PAIRS["base-design pair"]["tau"])
    table = []
    for es in ERR_SETS:
        for lab in ["all Markovian (worst)", "all slow, frozen over attempt", "all slow, tau_c = 0.1 us"]:
            for tl, topo in TOPOLOGY.items():
                for il, ti in T_INIT.items():
                    r = evaluate("base-design pair", lab, t_op, ERR_SETS[es], ti, topo=topo)
                    table.append(dict(errors=es, linewidth=lab, topology=tl, t_init=il, F=r["F"], p=r["p"],
                                      rate_hz=r["rate_hz"], t95_s=r["t_wait_s"], T_mem_req_s=r["T_mem_required_s"],
                                      eps_per_attempt=r["eps_per_attempt_max"], eta=r["eta"]))
    for t in table:
        if t["topology"] == "one of two directions":
            print(f"   {t['errors']:12s} {t['linewidth']:30s} init {t['t_init']:20s} F {t['F']:.3f}  p {t['p']:.2e}"
                  f"  R {t['rate_hz']:8.2f} Hz  t95 {t['t95_s']:8.3f} s  T_mem(1%) {t['T_mem_req_s']:8.1f} s")
    rep["link_table"] = table
    b = evaluate("base-design pair", "all slow, frozen over attempt", t_op, ERR_SETS["base"], 80e-6)
    print(f"   per-node detection efficiency (one direction, fiber 24%): {b['eta'][0]:.4f} / {b['eta'][1]:.4f}")
    print(f"   background fraction per round (SNR 28): {b['background_per_round']:.3f}; "
          f"echo-protected spin dephasing over one attempt: {b['spin_dephasing']:.1e}")

    # ---- 3. error budget (one-at-a-time removal), base errors, slow-frozen and Markovian
    print("\n3. INFIDELITY BUDGET (base errors; gain from removing one term at a time)")
    budget = {}
    for lab in ["all slow, frozen over attempt", "all Markovian (worst)"]:
        F_all = evaluate("base-design pair", lab, t_op, ERR_SETS["base"], 80e-6)["F"]
        terms = {}
        for k, zero in [("eps_init", 0.0), ("eps_pi", 0.0), ("eps_sel", 0.0), ("eps_2ph", 0.0), ("eps_isc", 0.0),
                        ("sigma_phi", 0.0), ("snr", np.inf)]:
            terms[k] = evaluate("base-design pair", lab, t_op, dict(ERR_SETS["base"], **{k: zero}), 80e-6)["F"] - F_all
        terms["excess_linewidth"] = evaluate("base-design pair", lab, t_op, ERR_SETS["base"], 80e-6,
                                             excess=(0.0, 0.0))["F"] - F_all
        terms["lifetime_mismatch"] = evaluate("base-design pair", lab, t_op, ERR_SETS["base"], 80e-6,
                                              match_lifetimes=True)["F"] - F_all
        budget[lab] = dict(F=F_all, gain=terms)
        print(f"   {lab}: F = {F_all:.3f}")
        for k, v in sorted(terms.items(), key=lambda kv: -kv[1]):
            print(f"      remove {k:18s} +{v:.4f}")
    rep["budget"] = budget

    # ---- 4. time filtering: coincidence gate
    print("\n4. COINCIDENCE GATE |t1 - t2| <= tau_g (base-design pair, all slow and frozen, base errors)")
    gate = []
    for tg in [np.inf, 4e-9, 2e-9, 1e-9, 0.5e-9]:
        r = evaluate("base-design pair", "all slow, frozen over attempt", t_op, ERR_SETS["base"], 80e-6, tau_coinc=tg)
        gate.append(dict(tau_gate_ns=None if np.isinf(tg) else tg * 1e9, F=r["F"], F_photonic=r["F_photonic"],
                         acceptance=r["acceptance"], rate_hz=r["rate_hz"]))
        print(f"   gate {('none' if np.isinf(tg) else f'{tg*1e9:.1f} ns'):8s} F_ph {r['F_photonic']:.4f}  F {r['F']:.4f}"
              f"  accept {r['acceptance']:.3f}  R {r['rate_hz']:.2f} Hz")
    rep["coincidence_gate"] = gate

    # ---- 5. levers: which single experimental change helps most
    print("\n5. SINGLE-CHANGE LEVERS (from base: slow-frozen linewidth, base errors, one direction, 80 us init)")
    ref = evaluate("base-design pair", "all slow, frozen over attempt", t_op, ERR_SETS["base"], 80e-6)
    levers = {
        "lifetime-limited lines (excess -> 0)": dict(excess=(0.0, 0.0)),
        "init fidelity 97% -> 99.5%": dict(errors=dict(ERR_SETS["base"], eps_init=0.005)),
        "background SNR 28 -> 100": dict(errors=dict(ERR_SETS["base"], snr=100.0)),
        "init time 80 -> 10 us (S)": dict(t_init=10e-6),
        "fiber coupling 24% -> 50% (A)": dict(chain=dict(CHAIN, fiber=0.5)),
        "collect both directions": dict(topo=1.0),
    }
    lev = {}
    for name, kw in levers.items():
        args = dict(errors=ERR_SETS["base"], t_init=80e-6, topo=0.5, chain=CHAIN, excess=EXCESS_HZ)
        args.update(kw)
        r = evaluate("base-design pair", "all slow, frozen over attempt", t_op, args["errors"], args["t_init"],
                     topo=args["topo"], chain=args["chain"], excess=args["excess"])
        lev[name] = dict(dF=r["F"] - ref["F"], rate_x=r["rate_hz"] / ref["rate_hz"],
                         T_mem_div=ref["T_mem_required_s"] / r["T_mem_required_s"])
        print(f"   {name:38s} dF {lev[name]['dF']:+.4f}   rate x{lev[name]['rate_x']:.2f}"
              f"   memory requirement /{lev[name]['T_mem_div']:.2f}")
    # Markovian-vs-slow is knowledge, not a change: report the spread it implies
    mk = evaluate("base-design pair", "all Markovian (worst)", t_op, ERR_SETS["base"], 80e-6)
    print(f"   (unknown split, not a change) Markovian instead of slow: dF {mk['F'] - ref['F']:+.4f}")
    rep["levers"] = dict(reference=dict(F=ref["F"], rate_hz=ref["rate_hz"], T_mem_req_s=ref["T_mem_required_s"],
                                        p=ref["p"], t95_s=ref["t_wait_s"], eps_per_attempt=ref["eps_per_attempt_max"]),
                         single_changes=lev, markov_minus_slow_dF=mk["F"] - ref["F"])

    # ---- 6. proxy comparison
    print("\n6. COMPARISON WITH THE node_budget PROXY")
    print("   node_budget.link_metrics assumed an attempt rate r_att = 0.1/0.3/1.0 MHz (A).")
    for il, ti in T_INIT.items():
        T_att = lp.attempt_time(ti, TIMING["t_exc"], t_op, TIMING["t_pi"], TIMING["t_latency"])
        print(f"   init {il}: attempt rate {1/T_att/1e3:.1f} kHz = {1/T_att/0.3e6:.3f} x the proxy's 0.3 MHz base")
    rep["proxy_attempt_rate_ratio"] = {il: 1 / lp.attempt_time(ti, TIMING["t_exc"], t_op, TIMING["t_pi"],
                                                               TIMING["t_latency"]) / 0.3e6 for il, ti in T_INIT.items()}

    # ---- figure
    make_figure(rep, t_op)
    rep["parameters"] = dict(
        TAU0_s=[TAU0, "M"], XI=[XI, "P"], F_MAX=[F_MAX, "P"], Q_INT=[Q_INT, "M"], ETA_OUT=[ETA_OUT, "A"],
        excess_linewidth_hz=[list(EXCESS_HZ), "M (Lukin 2023, on resonance)"],
        residual_lock_offset_hz=[5e6, "A"], t_start_s=[T_START, "A"], timing=[TIMING, "A"],
        t_init=[{k: v for k, v in T_INIT.items()}, "M(V1, Nagy 2019) / S"], chain=[CHAIN, "fiber M, rest A"],
        topology=[TOPOLOGY, "A (explicit switch)"], error_sets=[ERR_SETS, "init M(V1); SNR M(V1 bulk, Morioka 2020); rest A"],
        T2_hahn_s=[list(T2_HAHN), "M"], T2_dd_s=[T2_DD, "M"])
    with open(os.path.join(OUT, "link_protocol.json"), "w") as fh:
        json.dump(rep, fh, indent=1, default=float)


def make_figure(rep, t_op):
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"})
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.93, bottom=0.09, wspace=0.34, hspace=0.62)

    # (a) photonic fidelity vs excess linewidth
    ax = axs[0, 0]
    ex = np.linspace(0, 60e6, 25)
    for lab in INTERPS:
        F = [evaluate("base-design pair", lab, t_op, ERR_SETS["base"], 80e-6, excess=(x, x))["F_photonic"] for x in ex]
        ax.plot(ex / 1e6, F, color=COLORS[lab], lw=1.4, label=SHORT[lab])
    ax.axvspan(EXCESS_HZ[0] / 1e6, EXCESS_HZ[1] / 1e6, color="#BBBBBB", alpha=0.5, lw=0)
    ax.text(EXCESS_HZ[1] / 1e6 + 1.5, 0.755, "measured in\nmicrodisks", fontsize=7, va="bottom", color="#555555")
    ax.set_xlabel("excess optical linewidth per emitter (MHz)")
    ax.set_ylabel("photonic conditional fidelity")
    ax.set_title("Slow drift frozen over an attempt costs little;\nhomogeneous dephasing does not", loc="left")
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.03), fontsize=6)
    ax.set_ylim(0.55, 1.01)
    ax.margins(x=0.02)

    # (b) fidelity vs rate trade-off (window sweep)
    ax = axs[0, 1]
    for lab in ["all slow, frozen over attempt", "all Markovian (worst)"]:
        for il, ti in T_INIT.items():
            Fs, Rs = [], []
            for ts in np.linspace(3e-9, 40e-9, 18):
                r = evaluate("base-design pair", lab, ts, ERR_SETS["base"], ti)
                Fs.append(r["F"]); Rs.append(r["rate_hz"])
            ax.plot(Rs, Fs, color=COLORS[lab], lw=1.4, ls="-" if ti > 50e-6 else "--")
    ax.text(0.22, 0.862, "slow, frozen", fontsize=6, color=COLORS["all slow, frozen over attempt"])
    ax.text(0.22, 0.728, "all Markovian", fontsize=6, color=COLORS["all Markovian (worst)"])
    ax.axhline(0.5, color="#999999", lw=0.8, ls=":")
    ax.text(0.03, 0.51, "entanglement bound F = 0.5", transform=ax.get_yaxis_transform(), fontsize=6, color="#777777")
    ax.set_xscale("log")
    ax.set_xlabel("heralded link rate (Hz), window end swept 3-40 ns")
    ax.set_ylabel("conditional fidelity (all errors)")
    ax.set_title("Window length trades fidelity for rate;\ninitialisation time sets the rate scale", loc="left")
    ax.plot([], [], color="#666666", ls="-", label="80 us init (measured, V1)")
    ax.plot([], [], color="#666666", ls="--", label="10 us init (speculative)")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    ax.set_ylim(0.45, 0.95)

    # (c) infidelity budget
    ax = axs[1, 0]
    names = {"eps_init": "spin init. 97% (M)", "snr": "background (M)",
             "eps_2ph": "two-photon (A)", "eps_pi": "MW pi pulse (A)", "eps_isc": "ISC herald (A)",
             "eps_sel": "A1/A2 select. (A)", "sigma_phi": "phase noise (A)",
             "excess_linewidth": "excess linewidth (M)", "lifetime_mismatch": "lifetime mismatch (P)"}
    g_s = rep["budget"]["all slow, frozen over attempt"]["gain"]
    g_m = rep["budget"]["all Markovian (worst)"]["gain"]
    order = sorted(g_s, key=lambda k: g_s[k])
    y = np.arange(len(order))
    ax.barh(y + 0.18, [g_s[k] for k in order], height=0.34, color=COLORS["all slow, frozen over attempt"], label="slow, frozen")
    ax.barh(y - 0.18, [g_m[k] for k in order], height=0.34, color=COLORS["all Markovian (worst)"], label="all Markovian")
    ax.set_yticks(y, [names[k] for k in order], fontsize=6)
    ax.set_xlabel("fidelity gained by removing the term")
    ax.set_title("No single spin or detector term dominates\nunless the excess linewidth is homogeneous", loc="left")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    ax.margins(x=0.04)

    # (d) memory requirement
    ax = axs[1, 1]
    ps = np.logspace(-6, -1, 60)
    for il, ti in T_INIT.items():
        T_att = lp.attempt_time(ti, TIMING["t_exc"], t_op, TIMING["t_pi"], TIMING["t_latency"])
        req = [lp.memory_requirement(p, T_att, 0.01)["T_mem_required_s"] for p in ps]
        ax.plot(ps, req, color="#222222", lw=1.4, ls="-" if ti > 50e-6 else "--",
                label="80 us init (M, V1)" if ti > 50e-6 else "10 us init (S)")
    ax.axhspan(T2_HAHN[0], T2_HAHN[1], color="#CC79A7", alpha=0.35, lw=0)
    ax.axhline(T2_DD, color="#CC79A7", lw=1.0)
    ax.text(2e-6, T2_DD * 1.6, "electron spin, dynamical decoupling 3.6 ms (M)", fontsize=6, color="#8A3F6C")
    ax.text(2e-6, T2_HAHN[0] * 0.28, "electron Hahn echo 0.5-0.85 ms (M)", fontsize=6, color="#8A3F6C")
    for tl, topo in TOPOLOGY.items():
        r = evaluate("base-design pair", "all slow, frozen over attempt", t_op, ERR_SETS["base"], 80e-6, topo=topo)
        ax.plot(r["p"], r["T_mem_required_s"], "o", ms=5, mfc="white", mec="#0072B2", mew=1.3)
    r50 = evaluate("base-design pair", "all slow, frozen over attempt", t_op, ERR_SETS["base"], 80e-6, topo=1.0,
                   chain=dict(CHAIN, fiber=0.5))
    ax.plot(r50["p"], r50["T_mem_required_s"], "s", ms=5, mfc="#0072B2", mec="#0072B2")
    ax.annotate("base design: open = one / both\ndirections; filled = both + fiber 50% (A)",
                xy=(r["p"], r["T_mem_required_s"]), xytext=(2e-5, 3e4),
                fontsize=6, color="#0072B2", arrowprops=dict(arrowstyle="-", color="#0072B2", lw=0.7))
    ax.annotate("", xy=(r50["p"], r50["T_mem_required_s"]), xytext=(2e-4, 3e4),
                arrowprops=dict(arrowstyle="-", color="#0072B2", lw=0.7))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("success probability per attempt")
    ax.set_ylabel("required memory time (s)")
    ax.set_title("Holding one link while making the next needs\nseconds to minutes of memory, not ms", loc="left")
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.22), fontsize=6)
    ax.set_ylim(1e-4, 1e6)

    pos = axs[1, 0].get_position()
    axs[1, 0].set_position([pos.x0 + 0.09, pos.y0, pos.width - 0.09, pos.height])
    for ax, letter in zip(axs.flat, "abcd"):
        bb = ax.get_position()
        x0 = bb.x0 - (0.17 if letter == "c" else 0.065)
        fig.text(x0, bb.y1 + 0.055, letter, fontsize=10, fontweight="bold", va="top")
    fig.savefig(os.path.join(OUT, "link_protocol.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()

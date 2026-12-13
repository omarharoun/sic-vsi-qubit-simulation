
"""
node_budget.py

Site-to-node yield and performance budget for V2 (k-site V_Si) spin-photon
nodes, simulated disk by disk and emitter by emitter so that correlated
quantities stay correlated instead of being multiplied as independent
probabilities.

BASELINE FLOW "B" (see PROCESS_FLOW.md): c-cut 4H-SiC-on-insulator suspended
microdisks of the Lukin et al. (2023) geometry, V_Si created UNIFORMLY by
electron irradiation at a calibrated density, emitters selected spectrally,
Stark-tuned onto a common network frequency, cavities registered to it.

FALLBACK "F": cavity-free waveguide nodes in >= 0.7 um thick a-plane SiC
(Babin et al. 2022 platform), where lateral electrodes give fields along c.

Correlations carried explicitly
  - emitter position -> coupling u (mode from microdisk_mode.py) AND
    surface distance -> spectral-diffusion linewidth (Heiler 2024 trend)
  - film thickness (chip-level) -> vertical mode width AND surface distance
  - overcoupling -> loaded Q -> Purcell -> beta, lifetime-limited width (and
    hence visibility) AND the cavity-registration window
  - inhomogeneous offset -> Stark field needed -> field-induced degradation
  - number of emitters per disk -> choice of best emitter AND spectral
    crowding of the others
  - chip-level dose and thickness -> clustered yields (resource estimates
    bootstrap whole chips, not independent disks)

Every parameter carries a status tag in SCENARIOS: M = measured (source),
D = derived from measured values, A = assumption with a justified range,
S = speculative requirement (no demonstration found).
"""

import numpy as np
import microdisk_mode as md

NU_THZ = 299792.458 / md.LAMBDA_NM          # 327.1 THz
GAMMA0_MHZ = 1e3 / (2 * np.pi * 11.3)      # A2 lifetime limit, tau0 = 11.3 ns (Lukin) -> 14.1 MHz
XI = (11.3 / 4.2 - 1.0) / 30.0              # D: Lukin's F=30 at tau 4.2 ns -> ZPL fraction 0.056
F_MAX_REF = 3 / (4 * np.pi ** 2) * md.LUKIN_Q_LOADED / md.LUKIN_V_LAMBDA_N3   # 77 at Q = 1.3e5
DISKS_PER_CHIP = 100

# ---------------------------------------------------------------------------
# Scenarios: (value, status, note)
# ---------------------------------------------------------------------------
def _p(c, b, o, status, note):
    return dict(conservative=c, base=b, optimistic=o, status=status, note=note)


SCENARIOS = {
    # creation
    "dose_cal_sigma_ln": _p(0.5, 0.3, 0.15, "A", "chip-level spread of realized V2 density about the setpoint"),
    "sigma_inh_ghz": _p(14.0, 9.34, 9.34, "M/A", "Feije 2026: 22(1) GHz FWHM in nanopillars; x1.5 conservative for bonded films"),
    "p_stable": _p(0.6, 0.8, 0.95, "D/A", "Chen 2019: 6/20 stable singles at lambda 0.88 -> 0.82 of singles"),
    # spectral diffusion vs surface distance
    "gsd_ref_mhz": _p(80.0, 25.0, 15.0, "D/A", "EXCESS width over the lifetime limit at 250 nm from surfaces: Lukin 2023 disk emitters "
                                                "16-18 MHz excess on resonance, ~24 MHz off resonance (n=2; TOTAL linewidths "
                                                "54.3/63.4 and 37.8/38.6 MHz); Heiler 2024 <100 MHz total at 0.65 um"),
    "gsd_exponent": _p(2.5, 2.0, 1.0, "A", "power law in surface distance; Heiler 0.25 um: 116-187 MHz"),
    "gsd_lognorm": _p(0.5, 0.4, 0.3, "A", "emitter-to-emitter spread"),
    # device
    "q_int_med": _p(1.0e5, 1.3e5, 3.0e5, "M/A/S", "Lukin: loaded 1.3e5, strongly undercoupled (~intrinsic)"),
    "q_int_sigma_ln": _p(0.4, 0.25, 0.15, "A", "disk-to-disk spread"),
    "p_dev": _p(0.7, 0.9, 0.97, "A", "disk, coupler, electrodes survive fabrication and undercut"),
    "sigma_reg_ghz": _p(20.0, 5.0, 1.0, "S", "per-device cavity trimming residual; no SiC demonstration found"),
    # tuning
    "field_mode": _p("perp", "perp", "par", "M/S", "perp: lateral electrodes, quadratic (Steidl); par: vertical field, linear"),
    "c2_ghz_per_mvm2": _p(0.041, 0.047, 0.053, "M", "Steidl 2024: 0.047 +/- 0.006 GHz/(MV/m)^2, V2, field perpendicular to c"),
    "c1_ghz_per_mvm": _p(0.9, 1.8, 3.65, "M/A", "Lukin 2020: 3.65 GHz/(MV/m) for h-VSi (V1); 0.9 if dipole 0.18 D; base = log-midpoint"),
    "doublet_resolved": _p(True, False, False, "A", "resolved backscatter doublet: emitter uses the better standing wave"),
    "e_max_mvm": _p(10.0, 25.0, 50.0, "A", "field reachable in a suspended disk; 50 MV/m applied in bulk (Ruehl 2020)"),
    "e_deg_mvm": _p(30.0, 100.0, np.inf, "A", "field scale for degradation; no increased charge conversion seen (Lukin 2020)"),
    "ionize_extras": _p(False, False, True, "M/S", "Lukin 2023 ionized one of two emitters selectively; repump undoes it"),
    # coherence
    "p_t2": _p(0.7, 0.9, 0.98, "A", "electron T2(Hahn) >= 0.3 ms retained; not measured in SiCOI disks (gap)"),
    # photon chain
    "eta_fc": _p(0.24, 0.5, 0.8, "M/S", "Lukin: waveguide-to-fiber up to 24% incl. setup losses"),
    "eta_filter": _p(0.8, 0.9, 0.95, "A", "ZPL filtering"),
    "eta_det": _p(0.8, 0.9, 0.95, "A", "SNSPD at 917 nm"),
    "route_loss_db": _p(3.0, 1.5, 0.5, "S", "post-selection switch network"),
    "r_att_mhz": _p(0.1, 0.3, 1.0, "A", "Barrett-Kok attempt rate (spin init + optical cycle)"),
    "eps_other": _p(0.05, 0.03, 0.01, "A", "spin init/readout, dark counts, multiphoton"),
    "delta_res_mhz": _p(10.0, 5.0, 2.0, "A", "residual emitter detuning after frequency locking"),
    # test overhead
    "t_screen_h": _p(1.0, 0.5, 0.1, "A", "cryogenic screening per fabricated disk"),
    "t_qual_h": _p(4.0, 2.0, 0.5, "A", "full qualification per candidate node"),
    "recal_duty": _p(0.3, 0.15, 0.05, "A", "fraction of time spent re-locking (drift ~1 GHz/day in Lukin)"),
}

# Useful-node criteria (fixed across scenarios; see NODE_BUDGET.md)
U_MIN = 0.3            # normalized coupling of the operating emitter
V_MIN = 0.5            # single-node indistinguishability proxy Gamma_TL / Gamma
ETA_NODE_MIN = 0.05    # photon into bus waveguide per excitation
U_CROWD = 0.05         # other emitters coupled above this can spoil the node


def scenario(name, **over):
    p = {k: v[name] for k, v in SCENARIOS.items()}
    p.update(over)
    return p


# ---------------------------------------------------------------------------
# Mode tables (computed once)
# ---------------------------------------------------------------------------
_MODE = None


def mode_tables():
    global _MODE
    if _MODE is None:
        base = md.solve_microdisk()
        t_grid = np.linspace(440.0, 630.0, 20)
        kap = np.array([md.slab_tm0(t)["kappa"] for t in t_grid])
        v_good = md.volume_above(base, 0.5)
        _MODE = dict(base=base, t_grid=t_grid, kappa=kap, v_good=v_good,
                     r_peak=base["r_peak_nm"], R=base["R_nm"], fsr_ghz=md.free_spectral_range_ghz(base))
    return _MODE


def _kappa(t):
    m = mode_tables()
    return np.interp(t, m["t_grid"], m["kappa"])


# ---------------------------------------------------------------------------
# Stark reach
# ---------------------------------------------------------------------------
def stark_reach(delta_ghz, p):
    """Field needed for a shift (GHz) and whether it is reachable. f0 is chosen by the caller."""
    if p["field_mode"] == "perp":                       # quadratic, one-sided (shift > 0 convention)
        ok = (delta_ghz >= 0) & (delta_ghz <= p["c2_ghz_per_mvm2"] * p["e_max_mvm"] ** 2)
        field = np.sqrt(np.clip(delta_ghz, 0, None) / p["c2_ghz_per_mvm2"])
    else:                                               # linear, bipolar
        ok = np.abs(delta_ghz) <= p["c1_ghz_per_mvm"] * p["e_max_mvm"]
        field = np.abs(delta_ghz) / p["c1_ghz_per_mvm"]
    return ok, field


def network_frequency(p):
    """Common frequency relative to the ensemble centre that maximizes the reachable fraction."""
    if p["field_mode"] == "perp":
        return 0.5 * p["c2_ghz_per_mvm2"] * p["e_max_mvm"] ** 2
    return 0.0


def select_uncrowded(group, score, stable, coupled, frequency, linewidth, delta,
                     n_groups, rng, ignore_crowding=False):
    """Try candidates in score order; a crowded best candidate need not kill a disk.

    Keep each emitter's tuning-coefficient variation fixed across retries.
    """
    remaining = score.copy()
    variation = rng.normal(1.0, 0.2, group.size)
    chosen = np.full(n_groups, -1, dtype=int)
    while np.any(remaining > 0):
        order = np.lexsort((-remaining, group))
        first = np.ones(group.size, bool)
        first[1:] = group[order][1:] != group[order][:-1]
        best = order[first]
        best = best[remaining[best] > 0]
        trial = np.full(n_groups, -1, dtype=int)
        trial[group[best]] = best
        crowded = np.zeros(n_groups, bool)
        if not ignore_crowding:
            ch = trial[group]
            idx = np.where(stable & coupled & (ch >= 0) & (np.arange(group.size) != ch))[0]
            ci = ch[idx]
            final = frequency[idx] - frequency[ci] + (variation[idx] - 1.0) * delta[ci]
            bad = np.abs(final) * 1e3 <= 5 * linewidth[ci]
            crowded[group[idx][bad]] = True
        accepted = best[~crowded[group[best]]]
        chosen[group[accepted]] = accepted
        remaining[best] = -1
        remaining[chosen[group] >= 0] = -1
    return chosen


# ---------------------------------------------------------------------------
# Baseline B: suspended microdisks, uniform creation
# ---------------------------------------------------------------------------
def simulate_microdisks(p, n_disks, lam_good, eta_out, rng, keep_links=True):
    m = mode_tables()
    R, rpk = m["R"], m["r_peak"]
    n_chip = int(np.ceil(n_disks / DISKS_PER_CHIP))
    chip = np.repeat(np.arange(n_chip), DISKS_PER_CHIP)[:n_disks]
    t_chip = rng.uniform(450.0, 620.0, n_chip)
    dose_chip = np.exp(rng.normal(0.0, p["dose_cal_sigma_ln"], n_chip))
    t = t_chip[chip]
    # density fixed by dose for the nominal film; realized counts follow the sampled geometry
    r_in = R - 1600.0
    v_region = np.pi * (R ** 2 - r_in ** 2) * t / 1e9               # um^3
    density = lam_good / m["v_good"]                                 # V2 per um^3 at setpoint
    n_e = rng.poisson(density * dose_chip[chip] * v_region)
    disk = np.repeat(np.arange(n_disks), n_e)
    te = t[disk]
    r = np.sqrt(rng.uniform(r_in ** 2, R ** 2, disk.size))
    z = rng.uniform(-0.5, 0.5, disk.size) * te
    u = md.radial_factor(r - rpk, m["base"]) * np.cos(_kappa(te) * z) ** 2
    if p["doublet_resolved"]:
        phi = rng.uniform(0.0, np.pi, disk.size)
        u = u * np.maximum(np.cos(phi) ** 2, np.sin(phi) ** 2)
    d_s = np.minimum(te / 2 - np.abs(z), R - r)                       # nm to nearest surface
    stable = rng.random(disk.size) < p["p_stable"]
    f = rng.normal(0.0, p["sigma_inh_ghz"], disk.size)
    gsd = p["gsd_ref_mhz"] * (250.0 / np.maximum(d_s, 5.0)) ** p["gsd_exponent"] \
        * np.exp(rng.normal(0.0, p["gsd_lognorm"], disk.size))
    t2ok = rng.random(disk.size) < p["p_t2"]
    # per-disk cavity
    q_int = p["q_int_med"] * np.exp(rng.normal(0.0, p["q_int_sigma_ln"], n_disks))
    q_l = q_int * (1.0 - eta_out)
    kappa_l = NU_THZ * 1e3 / q_l                                      # GHz
    dcav = rng.normal(0.0, p["sigma_reg_ghz"], n_disks) if np.isfinite(p["sigma_reg_ghz"]) \
        else rng.uniform(-0.5, 0.5, n_disks) * m["fsr_ghz"]
    registered = np.abs(dcav) <= kappa_l / 2.0          # Purcell >= 50%; the Lorentzian penalty acts through F
    lorentz = 1.0 / (1.0 + (2.0 * dcav / kappa_l) ** 2)
    dev_ok = rng.random(n_disks) < p["p_dev"]
    # emitter-level optics given its disk's cavity
    F = F_MAX_REF * (q_l[disk] / md.LUKIN_Q_LOADED) * u * lorentz[disk]
    beta = F * XI / (1.0 + F * XI)
    eta_node = beta * eta_out
    g_tl = GAMMA0_MHZ * (1.0 + F * XI)
    g_tot = g_tl + gsd
    vis = g_tl / g_tot
    f0 = network_frequency(p)
    delta = f0 - f
    reach, field = stark_reach(delta, p)
    notdeg = rng.random(disk.size) < np.exp(-(field / p["e_deg_mvm"]) ** 2)
    cand = stable & reach & notdeg & t2ok & (u >= U_MIN) & (vis >= V_MIN) & (eta_node >= ETA_NODE_MIN)
    # best candidate per disk
    score = np.where(cand, vis * eta_node, -1.0)
    has_cand = np.bincount(disk[cand], minlength=n_disks).astype(bool)
    chosen = select_uncrowded(disk, score, stable, u >= U_CROWD, f, g_tot, delta,
                              n_disks, rng, ignore_crowding=p["ionize_extras"])
    usable = (chosen >= 0) & registered & dev_ok
    # cumulative waterfall: a disk passes step k if ONE emitter meets every criterion so far
    def exists(mask):
        return np.bincount(disk[mask], minlength=n_disks).astype(bool)
    steps, acc = [], np.ones(disk.size, bool)
    w = dev_ok.copy(); steps.append(("fabricated disk survives", w.mean()))
    w = w & registered; steps.append(("cavity registered to network frequency", w.mean()))
    for label, crit in (("V2 with coupling u >= %.1f" % U_MIN, u >= U_MIN), ("charge/photo-stable", stable),
                        ("electron T2 retained", t2ok), ("indistinguishability proxy >= %.1f" % V_MIN, vis >= V_MIN),
                        ("photon efficiency >= %.2f" % ETA_NODE_MIN, eta_node >= ETA_NODE_MIN),
                        ("Stark shift reachable", reach), ("no field-induced degradation", notdeg)):
        acc = acc & crit
        steps.append((label, (w & exists(acc)).mean()))
    steps.append(("other emitters spectrally clear", usable.mean()))
    out = dict(p_usable=usable.mean(), chip=chip, usable=usable, n_emitters=n_e, waterfall=steps,
               exactly_one_coupled=(np.bincount(disk[u >= U_CROWD], minlength=n_disks) == 1).mean(),
               mean_emitters=n_e.mean())
    if keep_links and usable.any():
        ci = chosen[usable]
        out["node"] = dict(eta_node=eta_node[ci], g_tl=g_tl[ci], g_tot=g_tot[ci], u=u[ci],
                           field=field[ci], F=F[ci])
    return out


# ---------------------------------------------------------------------------
# Fallback F: cavity-free a-plane waveguide nodes (>= 0.7 um film)
# ---------------------------------------------------------------------------
BETA_WG_ONE_DIRECTION = 0.15      # M: Babin 2022 simulation for their fabricated waveguides
DW_V2 = 0.085                     # M: Babin 2022 Debye-Waller 8-9%


def simulate_waveguides(p, n_nodes, lam_seg, rng, keep_links=True):
    """Each node = a waveguide segment; lam_seg = mean V2 per segment core region."""
    n_e = rng.poisson(lam_seg, n_nodes)
    seg = np.repeat(np.arange(n_nodes), n_e)
    stable = rng.random(seg.size) < p["p_stable"]
    f = rng.normal(0.0, p["sigma_inh_ghz"], seg.size)
    d_s = rng.uniform(250.0, 450.0, seg.size)            # core of a >=0.7 um film: 250-450 nm from surfaces
    gsd = p["gsd_ref_mhz"] * (250.0 / d_s) ** p["gsd_exponent"] * np.exp(rng.normal(0, p["gsd_lognorm"], seg.size))
    g_tot = GAMMA0_MHZ + gsd
    vis = GAMMA0_MHZ / g_tot
    pos = rng.uniform(0.8, 1.0, seg.size)                # Babin: TE coupling within 10% of peak for displacements
    eta_node = BETA_WG_ONE_DIRECTION * DW_V2 * pos
    q = dict(p, field_mode="par")                        # a-plane: lateral electrodes give fields along c
    f0 = 0.0
    delta = f0 - f
    reach, field = stark_reach(delta, q)
    notdeg = rng.random(seg.size) < np.exp(-(field / p["e_deg_mvm"]) ** 2)
    t2ok = rng.random(seg.size) < p["p_t2"]
    cand = stable & reach & notdeg & t2ok & (vis >= V_MIN)
    score = np.where(cand, vis, -1.0)
    chosen = select_uncrowded(seg, score, stable, np.ones(seg.size, bool), f, g_tot,
                              delta, n_nodes, rng)
    dev_ok = rng.random(n_nodes) < p["p_dev"]
    usable = (chosen >= 0) & dev_ok
    out = dict(p_usable=usable.mean(), usable=usable,
               chip=np.repeat(np.arange(int(np.ceil(n_nodes / DISKS_PER_CHIP))), DISKS_PER_CHIP)[:n_nodes])
    if keep_links and usable.any():
        ci = chosen[usable]
        out["node"] = dict(eta_node=eta_node[ci], g_tl=np.full(ci.size, GAMMA0_MHZ), g_tot=g_tot[ci],
                           field=field[ci])
    return out


# ---------------------------------------------------------------------------
# Links, memory, resources
# ---------------------------------------------------------------------------
def link_metrics(node, p, rng, n_pairs=20000):
    """Illustrative two-photon rate and linewidth-based fidelity proxy.

    This is not a protocol/noise simulation or a fault-tolerance test.
    Spectral diffusion is treated as an effective linewidth, not time-resolved noise.
    """
    k = node["eta_node"].size
    if k < 2:
        raise ValueError("At least two distinct nodes are required for a link")
    a = rng.integers(0, k, n_pairs)
    b = (a + rng.integers(1, k, n_pairs)) % k
    chain = p["eta_fc"] * p["eta_filter"] * p["eta_det"] * 10 ** (-p["route_loss_db"] / 10)
    eta_a, eta_b = node["eta_node"][a] * chain, node["eta_node"][b] * chain
    p_succ = 0.5 * eta_a * eta_b
    rate_hz = p["r_att_mhz"] * 1e6 * p_succ
    gsum = node["g_tot"][a] + node["g_tot"][b]
    vis = (node["g_tl"][a] + node["g_tl"][b]) / gsum / (1.0 + (2 * p["delta_res_mhz"] / gsum) ** 2)
    fid = 0.5 * (1.0 + vis) * (1.0 - p["eps_other"])
    return dict(rate_hz=rate_hz, fidelity=fid, visibility=vis, eta_total=np.sqrt(eta_a * eta_b), pair_a=a, pair_b=b)


def memory_requirement_s(rate_hz, raw_pairs_per_link=10, decoherence_budget=0.1):
    """Memory time so that generating one purified link costs <= 10% decoherence."""
    return raw_pairs_per_link / rate_hz / decoherence_budget


def sites_needed(result, n_nodes, rng, confidence=0.99, n_boot=400):
    """
    Disks to fabricate so that >= n_nodes are usable with the given confidence,
    bootstrapping WHOLE CHIPS so chip-level correlation is kept.
    """
    chips = result["chip"]
    per_chip = np.bincount(chips, weights=result["usable"].astype(float))
    if not per_chip.any():
        return float("inf")
    n_chip = per_chip.size
    mean_chip = max(per_chip.mean(), 1e-9)
    need = []
    max_chips = int(np.ceil(n_nodes / mean_chip * 4 + 20))
    for _ in range(n_boot):
        draw = per_chip[rng.integers(0, n_chip, max_chips)]
        c = np.cumsum(draw)
        k = np.searchsorted(c, n_nodes)
        need.append((k + 1) * DISKS_PER_CHIP if k < max_chips else np.inf)
    return float(np.quantile(need, confidence, method="higher"))

"""
test_link_protocol.py -- analytical-limit and cross-method checks for link_protocol.py.
Run:  PYTHONPATH=. python test_link_protocol.py      (or: pytest test_link_protocol.py)
"""
import json
import math
import os
import numpy as np
import link_protocol as lp

G = 1 / 5e-9                        # 5 ns lifetime
RNG = np.random.default_rng(7)


def close(a, b, tol):
    assert abs(a - b) <= tol, f"{a} vs {b} (tol {tol})"


def test_ideal_identical():
    close(lp.closed_form_gated(G, G)["F"], 1.0, 1e-12)
    close(lp.photonic(G, G)["F"], 1.0, 1e-9)


def test_mismatched_lifetimes_17_over_18():
    # amplitude overlap M = 2 sqrt(GA GB)/(GA+GB); C = M^2 = 8/9 for GB = 2 GA
    cf = lp.closed_form_gated(G, 2 * G)
    close(cf["C"], 8 / 9, 1e-12); close(cf["F"], 17 / 18, 1e-12)
    close(lp.photonic(G, 2 * G)["F"], 17 / 18, 1e-8)


def test_identical_markovian_dephasing():
    g = 0.3 * G
    target = (G / (G + 2 * g)) ** 2          # = square of the single-emitter HOM visibility G/(G+2g)
    close(lp.closed_form_gated(G, G, g, g)["C"], target, 1e-12)
    close(lp.photonic(G, G, g, g)["C"], target, 1e-8)


def test_large_detuning_gives_half():
    close(lp.closed_form_gated(G, G, D=2e3 * G)["F"], 0.5, 1e-6)
    close(lp.photonic(G, G, D0=20 * G, n=1200)["C"], lp.closed_form_gated(G, G, D=20 * G)["C"], 1e-6)


def test_tiny_window_limit():
    T = 1e-4 / G
    cf = lp.closed_form_gated(1.3 * G, G, 0.2 * G, 0.1 * G, D=0.5 * G, T=T)
    assert 1 - cf["F"] < 1e-4 and cf["acceptance"] < 1e-7
    nm = lp.photonic(1.3 * G, G, 0.2 * G, 0.1 * G, D0=0.5 * G, t_stop=T, n=40)
    close(nm["F"], cf["F"], 1e-9)


def test_numeric_matches_closed_form_general():
    for (GA, GB, gA, gB, D, T) in [(G, 1.7 * G, 0.1 * G, 0.25 * G, 0.4 * G, 3 / G),
                                   (0.8 * G, 1.2 * G, 0.0, 0.05 * G, 1.5 * G, np.inf)]:
        cf = lp.closed_form_gated(GA, GB, gA, gB, D, T)
        nm = lp.photonic(GA, GB, gA, gB, D0=D, t_stop=T, n=600)
        close(nm["C"], cf["C"], 1e-7)
        close(nm["acceptance"], cf["acceptance"], 1e-9)


def test_quasi_static_rho1_matches_1d_and_monte_carlo():
    GA, GB, g, D0, s = G, 1.3 * G, 0.05 * G, 0.3 * G, 0.6 * G
    one_d = lp.quasi_static_unlimited(GA, GB, g, g, D0, s)
    close(lp.photonic(GA, GB, g, g, D0=D0, sigma=s, rho=1.0, n=600)["C"], one_d, 1e-6)
    Ds = RNG.normal(D0, s, 200000)
    mc = np.mean([lp.closed_form_gated(GA, GB, g, g, D)["C"] for D in Ds[:4000]])
    a = 0.5 * (GA + GB) + 2 * g
    mc_fast = np.mean(GA * GB / (a ** 2 + Ds ** 2))         # unlimited-window C(D), averaged over D
    close(mc, one_d, 0.02)
    close(mc_fast, one_d, 3e-3)


def test_rho0_independent_rounds_product_form_and_mc():
    GA, GB, s = G, G, 0.8 * G
    a = G
    t = np.linspace(0, 60 / a, 200001)
    prod = (GA * GB) * np.trapezoid(np.exp(-a * t - 0.5 * s ** 2 * t ** 2), t) ** 2
    close(lp.photonic(GA, GB, sigma=s, rho=0.0, n=600)["C"], prod, 1e-6)
    D1, D2 = RNG.normal(0, s, 400000), RNG.normal(0, s, 400000)
    mc = np.mean(np.real(GA * GB / ((a + 1j * D1) * (a - 1j * D2))))
    close(mc, prod, 3e-3)
    # slow drift that is uncorrelated between rounds is worse than drift frozen over the attempt
    assert prod < lp.photonic(GA, GB, sigma=s, rho=1.0, n=600)["C"]


def test_coincidence_gate_trades_rate_for_fidelity():
    prev_F, prev_A = 0.0, 2.0
    for tc in [np.inf, 5 / G, 1 / G, 0.2 / G]:
        r = lp.photonic(G, 1.5 * G, 0.1 * G, 0.1 * G, sigma=1.0 * G, rho=1.0, tau_coinc=tc, n=500)
        assert r["F"] > prev_F - 1e-9 and r["acceptance"] < prev_A + 1e-12
        prev_F, prev_A = r["F"], r["acceptance"]


def test_known_detuning_correction():
    D0 = 2.0 * G
    base = lp.photonic(G, 1.2 * G)["C"]
    fixed = lp.photonic(G, 1.2 * G, D0=D0, D_hat=D0)["C"]
    close(fixed, base, 1e-10)
    jit = 50e-12
    close(lp.photonic(G, 1.2 * G, D0=D0, D_hat=D0, jitter=jit)["C"], base * math.exp(-(D0 * jit) ** 2), 1e-10)


def test_error_branches_and_zero_collection():
    ph = lp.photonic(G, 1.2 * G, t_start=0.2e-9, t_stop=30e-9)
    clean = dict(eps_init=0, eps_pi=0, eps_sel=0, eps_2ph=0, eps_isc=0, sigma_phi=0, snr=np.inf, dark_hz=0)
    h = lp.herald(0.1, 0.08, ph, 30e-9, clean)
    close(h["F"], ph["F"], 1e-12); close(h["p_success"], 0.5 * 0.1 * 0.08 * ph["acceptance"], 1e-15)
    h2 = lp.herald(0.1, 0.08, ph, 30e-9, dict(clean, eps_init=0.03))
    w = 0.97 ** 2
    close(h2["F"], w * ph["F"] + (1 - w) / 4, 1e-12)
    h0 = lp.herald(0.0, 0.08, ph, 30e-9, clean)
    assert h0["p_true"] == 0.0 and h0["p_success"] == 0.0
    assert lp.attempts_for(0.0) == math.inf


def test_waiting_time():
    assert lp.attempts_for(0.5, 0.75) == 2
    p = 1e-4
    n = lp.attempts_for(p, 0.95)
    close(n * p, -math.log(0.05), 0.01)                   # ~3/p for small p
    m = lp.memory_requirement(p, 1e-5, eps_mem=0.01)
    close(m["T_mem_required_s"], n * 1e-5 / -math.log(0.99), 1e-12)


def test_standing_vs_travelling_mode_volume():
    """Microdisk: CW/CCW standing-wave volume is half the travelling-wave volume; Purcell uses V_SW."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "microdisk_mode.json")
    if not os.path.exists(path):
        return
    b = json.load(open(path))["base"]
    close(b["V_tw"] / b["V_sw"], 2.0, 0.01)
    close(3 / (4 * math.pi ** 2) * 1.3e5 / b["V_sw"], b["F_max"], 1e-6 * b["F_max"])


if __name__ == "__main__":
    tests = [v for k, v in dict(globals()).items() if k.startswith("test_")]
    for t in tests:
        t()
        print("PASS", t.__name__)
    print(f"{len(tests)} tests passed")


"""
link_protocol.py

Conditional model of Barrett-Kok (BK) two-round heralded entanglement between
two V2 spin-photon nodes. It replaces the linewidth "fidelity proxy" of
node_budget.link_metrics. The proxy's outputs are kept as historical; this
module does not feed the resource Monte Carlo yet (see LINK_PROTOCOL_HANDOFF.md).

PROTOCOL (Barrett & Kok, Phys. Rev. A 71, 060310(R) (2005); frequency
mismatch and detector time resolution: Metz & Barrett, PRA 77, 042323 (2008)):
  qubit {|b>, |d>} per node, where |b> has a spin-selective, spin-conserving
  optical cycle and |d> is not excited.
  1. prepare (|b> + |d>)/sqrt2 at both nodes;
  2. round 1: pi-pulse |b> -> |e>; photons meet on a 50:50 beamsplitter;
     accept exactly one click;
  3. microwave pi pulse on both spins (b <-> d);
  4. round 2: excite again; accept exactly one click;
  5. the detector pattern heralds Psi+ or Psi-.
V2 compatibility, from primary sources: the A1/A2 optical transitions are
spin-conserving, and spin-selective initialisation reaches 97% (Nagy 2019).
Both measurements are on V1 (h-site, 861 nm), not V2. A1/A2 are split by
~1 GHz, which is what makes selective excitation possible.

UNITS: SI. Decay rates G and pure-dephasing rates g in s^-1. Detunings D and
Gaussian widths sigma are ANGULAR, in rad/s. The optical FWHM in Hz is
(G + 2g) / (2 pi) for the Markovian part only. A scanned linewidth is NOT
automatically a Markovian g.

PHOTONIC CORE (conditional on one true signal photon per round)
  Photon amplitude of node j: f_j(t) = sqrt(G_j) exp(-(G_j/2 + i w_j) t).
  Detections at t1 and t2. After the known flip:
    P1 = G_A G_B exp(-G_A t1 - G_B t2)
    P2 = G_A G_B exp(-G_B t1 - G_A t2)
    coherence c = sqrt(P1 P2) * exp(-(g_A + g_B)(t1 + t2)) * exp(-i (D1 t1 - D2 t2))
  where D_k = w_A - w_B in round k (quasi-static within a round). With
  D_k ~ N(D0, sigma^2) and corr(D1, D2) = rho:
    <c> = sqrt(P1 P2) exp(-(g_A+g_B)(t1+t2))
          * exp(-sigma^2 (t1^2 + t2^2 - 2 rho t1 t2) / 2)
          * exp(-i (D0 - D_hat)(t1 - t2)) * exp(-D_hat^2 s_jit^2)
  where D_hat is an event-by-event correction applied from the timestamps,
  with Gaussian timing jitter s_jit per detection. Over accepted windows W:
    C = int_W Re<c> / int_W (P1 + P2)/2,   F_photonic = (1 + C)/2
  The same-detuning phase cancels when t1 = t2 and rho = 1. That is the only
  sense in which BK tolerates slow drift; timing alone does not erase an
  unknown detuning.

ERROR BRANCHES (explicit; each is a depolarising approximation, F -> 1/4)
  false heralds from background or dark counts in a round: fraction b per round;
  spin initialisation error per node; microwave pi-pulse error per node;
  excitation of the dark branch (finite A1/A2 selectivity) per round;
  two-photon emission per round; ISC-mediated false herald per round;
  interferometer phase noise between rounds (multiplies C).
  Replacing each branch by a maximally mixed state is a simplification. Real
  branches produce specific wrong states, whose fidelity to Psi can differ
  from 1/4.
"""

import math
import numpy as np


# ---------------------------------------------------------------------------
# 1. Photonic core
# ---------------------------------------------------------------------------
def closed_form_gated(G_A, G_B, g_A=0.0, g_B=0.0, D=0.0, T=np.inf):
    """
    baseline-derived closed form: square window [0, T] on both arrivals, fixed D,
    no event correction. Returns C, F_photonic and acceptance A = Q_A Q_B.
    """
    a = 0.5 * (G_A + G_B) + g_A + g_B
    z = complex(a, D)
    if np.isinf(T):
        QA = QB = 1.0
        I = 1.0 / z
    else:
        QA, QB = 1 - math.exp(-G_A * T), 1 - math.exp(-G_B * T)
        I = (1 - np.exp(-z * T)) / z
    A = QA * QB
    C = G_A * G_B * abs(I) ** 2 / A
    return dict(C=C, F=0.5 * (1 + C), acceptance=A)


def quasi_static_unlimited(G_A, G_B, g_A=0.0, g_B=0.0, D0=0.0, sigma=0.0, n=200001):
    """C for rho = 1 and unlimited windows (the baseline code's 1D form), by quadrature."""
    a = 0.5 * (G_A + G_B) + g_A + g_B
    tmax = 60.0 / a
    tau = np.linspace(0.0, tmax, n)
    f = np.exp(-a * tau - 0.5 * sigma ** 2 * tau ** 2) * np.cos(D0 * tau)
    return G_A * G_B / a * np.trapezoid(f, tau)


def _gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def photonic(G_A, G_B, g_A=0.0, g_B=0.0, D0=0.0, sigma=0.0, rho=1.0,
             t_start=0.0, t_stop=np.inf, tau_coinc=np.inf, D_hat=0.0, jitter=0.0, n=400):
    """
    Numerical integration of the conditional two-round state over the window
    t_start <= t1, t2 <= t_stop, optionally with a coincidence gate
    |t1 - t2| <= tau_coinc. Returns C, F_photonic and the acceptance, i.e. the
    fraction of true two-round single-photon events kept.
    """
    G_min = min(G_A, G_B)
    hi = t_stop if np.isfinite(t_stop) else t_start + 45.0 / G_min
    t, w = _gl(t_start, hi, n)
    t1, t2 = np.meshgrid(t, t, indexing="ij")
    W = np.outer(w, w)
    if np.isfinite(tau_coinc):
        W = W * (np.abs(t1 - t2) <= tau_coinc)
    P1 = G_A * G_B * np.exp(-G_A * t1 - G_B * t2)
    P2 = G_A * G_B * np.exp(-G_B * t1 - G_A * t2)
    coh = (np.sqrt(P1 * P2) * np.exp(-(g_A + g_B) * (t1 + t2))
           * np.exp(-0.5 * sigma ** 2 * (t1 ** 2 + t2 ** 2 - 2.0 * rho * t1 * t2))
           * np.cos((D0 - D_hat) * (t1 - t2)) * math.exp(-(D_hat * jitter) ** 2))
    pop = np.sum(W * 0.5 * (P1 + P2))
    C = float(np.sum(W * coh) / pop)
    return dict(C=C, F=0.5 * (1 + C), acceptance=float(pop))


# ---------------------------------------------------------------------------
# 2. Converting measured linewidths into model inputs (each is an ASSUMPTION)
# ---------------------------------------------------------------------------
def G_from_lifetime(tau_s):
    return 1.0 / tau_s


def markov_g_from_excess(excess_fwhm_hz):
    """Treat an excess Lorentzian FWHM (Hz) above the lifetime limit as Markovian: g = pi * excess."""
    return math.pi * excess_fwhm_hz


def sigma_from_excess(excess_fwhm_hz):
    """Treat an excess FWHM (Hz) as a Gaussian quasi-static distribution of one emitter (rad/s)."""
    return 2 * math.pi * excess_fwhm_hz / (2 * math.sqrt(2 * math.log(2)))


def round_correlation(t_sep_s, tau_c_s):
    """Detuning correlation between rounds, Gaussian form (as in Morioka 2020's spectral-diffusion model)."""
    return math.exp(-(t_sep_s / tau_c_s) ** 2) if np.isfinite(tau_c_s) else 1.0


# ---------------------------------------------------------------------------
# 3. Error branches, success probability, rate
# ---------------------------------------------------------------------------
DEFAULT_ERRORS = dict(
    eps_init=0.03,     # M(V1): Nagy 2019, initialisation up to 97% after 80 us
    eps_pi=0.01,       # A: microwave pi-pulse error per node
    eps_sel=0.005,     # A: dark-branch excitation per round (A1/A2 split ~1 GHz vs pulse bandwidth)
    eps_2ph=0.02,      # A: two-photon emission per round (pulse ~1 ns vs Purcell lifetime ~4-6 ns)
    eps_isc=0.01,      # A: ISC-mediated false herald per round (emission is ISC-limited, Nagy 2019)
    sigma_phi=0.1,     # A: interferometer phase noise between rounds (rad)
    snr=28.0,          # M(V1, bulk setup): Morioka 2020 signal-to-noise; per-round background b = 1/(1+snr)
    dark_hz=10.0,      # A: dark counts per SNSPD
    n_det=2,
)


def herald(eta_A, eta_B, phot, window_s, errors=None):
    """
    Combine the photonic core with the explicit error branches.
    eta_j = probability that a round's photon from node j is detected, EXCLUDING the time window.
    """
    e = dict(DEFAULT_ERRORS, **(errors or {}))
    A = phot["acceptance"]
    A1 = math.sqrt(A)                                   # per-round acceptance (symmetric windows)
    p_sig_round = 0.5 * (eta_A + eta_B) * A1            # one signal click in a round (low-eta limit)
    p_dark_round = e["n_det"] * e["dark_hz"] * window_s
    p_bg_round = p_sig_round / e["snr"] if np.isfinite(e["snr"]) else 0.0
    b = (p_dark_round + p_bg_round) / (p_sig_round + p_dark_round + p_bg_round) if p_sig_round > 0 else 1.0
    weights = dict(
        background=(1 - b) ** 2,
        init=(1 - e["eps_init"]) ** 2,
        pi_pulse=(1 - e["eps_pi"]) ** 2,
        selectivity=(1 - e["eps_sel"]) ** 2,
        two_photon=(1 - e["eps_2ph"]) ** 2,
        isc=(1 - e["eps_isc"]) ** 2,
    )
    w = float(np.prod(list(weights.values())))
    C_eff = phot["C"] * math.exp(-0.5 * e["sigma_phi"] ** 2)
    F = w * 0.5 * (1 + C_eff) + (1 - w) * 0.25
    p_true = 0.5 * eta_A * eta_B * A
    p_total = p_true / max((1 - b) ** 2, 1e-12)          # false heralds add events
    return dict(F=F, F_photonic=phot["F"], C=phot["C"], C_eff=C_eff, p_success=p_total, p_true=p_true,
                background_fraction_per_round=b, weights=weights, w_total=w)


def attempt_time(t_init, t_exc, t_window, t_pi, t_latency):
    """One BK attempt: initialise, round 1, flip, round 2, herald latency."""
    return t_init + 2 * (t_exc + t_window) + t_pi + t_latency


# ---------------------------------------------------------------------------
# 4. Waiting time and memory
# ---------------------------------------------------------------------------
def attempts_for(p, q=0.95):
    """Attempts needed for success with probability q (geometric process)."""
    if p <= 0:
        return math.inf
    if p >= 1:
        return 1
    return math.ceil(math.log(1 - q) / math.log(1 - p) - 1e-12)


def memory_requirement(p, t_attempt, eps_mem=0.01, q=0.95):
    """
    Storage needed to hold one established link while the SAME node's
    communication qubit generates a second (simple waiting model, not a
    network schedule): exponential memory decay must cost <= eps_mem over the
    q-quantile wait.
    Returns the wait, the required memory time and the per-attempt robustness.
    """
    n = attempts_for(p, q)
    t_wait = n * t_attempt
    T_req = t_wait / (-math.log(1 - eps_mem))
    eps_per_attempt = -math.log(1 - eps_mem) / n if np.isfinite(n) else 0.0
    return dict(attempts=n, t_wait_s=t_wait, T_mem_required_s=T_req, eps_per_attempt_max=eps_per_attempt)

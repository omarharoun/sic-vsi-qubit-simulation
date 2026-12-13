"""
readout_audit_model.py -- MODEL-DEPENDENT checks used in NUCLEAR_READOUT_AUDIT.md (class INF).

This is NOT the authors' estimator. It tests which readings of a reported number are
compatible with the same paper's other reported quantities, under a simple model:
  - photon counts per readout are Poisson, with state means read from K25 Fig. 1b (M-fig);
  - the nuclear state may flip ONCE during the readout window, at the flip rates reported
    under continuous readout (K25 main text or supplement assignment);
  - counts accumulate piecewise-linearly across a flip.

Omitted: extra-Poisson broadening, charge/resonance checks, multiple flips, the authors'
histogram population method. The acceptance values this reports are model-dependent and
are not measured acceptances.

Run: python readout_audit_model.py
"""
import numpy as np
from scipy import stats

T = 7e-3                   # K25: "complete readout sequence requires approximately 7 ms" (M-src)
MU_DARK, MU_BRIGHT = 3.0, 55.0   # K25 Fig. 1b histogram centres, photons per N=1500 readout (M-fig, approximate)
ASSIGNMENTS = {
    "main text (out of bright 0.9 Hz, out of dark 0.18 Hz)": (0.9, 0.18),
    "supplement equations (bright->dark 0.18 Hz, dark->bright 0.85 Hz)": (0.18, 0.85),
    "no flips during readout": (0.0, 0.0),
}


def count_pmf(mu0, mu1, g_out, nmax=250, nt=400):
    """P(n) for a state with mean mu0 that may flip once (rate g_out) to a state with mean mu1."""
    n = np.arange(nmax)
    p = np.exp(-g_out * T) * stats.poisson.pmf(n, mu0)
    ts = (np.arange(nt) + 0.5) / nt * T
    for t in ts:
        p += g_out * np.exp(-g_out * t) * (T / nt) * stats.poisson.pmf(n, mu0 * t / T + mu1 * (1 - t / T))
    return p


def analyse(g_bright_out, g_dark_out):
    pb = count_pmf(MU_BRIGHT, MU_DARK, g_bright_out)
    pd = count_pmf(MU_DARK, MU_BRIGHT, g_dark_out)
    cb, cd = np.cumsum(pb), np.cumsum(pd)
    # single threshold, no rejection: bright if n >= k
    errs = np.array([0.5 * (cb[k - 1] + (1 - cd[k - 1])) for k in range(1, 120)])
    # two thresholds: dark if n <= lo, bright if n >= hi, otherwise reject.
    # Two DIFFERENT criteria (the baseline code audit, 30 Sep 2026); neither is experimental:
    #   macro  = 0.5 * (err_b/acc_b + err_d/acc_d)  -- balanced conditional error (used originally)
    #   pooled = (err_b + err_d) / (acc_b + acc_d)   -- error among all accepted outcomes, equal priors
    best = {"macro": None, "pooled": None}
    for lo in range(0, 40):
        for hi in range(lo + 2, 120):
            acc_b = pb[hi:].sum() + pb[:lo + 1].sum()
            acc_d = pd[hi:].sum() + pd[:lo + 1].sum()
            err_b, err_d = pb[:lo + 1].sum(), pd[hi:].sum()
            crit = {"macro": 0.5 * (err_b / acc_b + err_d / acc_d), "pooled": (err_b + err_d) / (acc_b + acc_d)}
            acc = 0.5 * (acc_b + acc_d)
            for k, e in crit.items():
                if e <= 1e-4 and (best[k] is None or acc > best[k][0]):
                    best[k] = (acc, lo, hi, e, acc_b, acc_d)
    return dict(F_no_rejection=1 - errs.min(), threshold=int(errs.argmin()) + 1,
                p_flip_bright=1 - np.exp(-g_bright_out * T), p_flip_dark=1 - np.exp(-g_dark_out * T),
                acceptance_for_1e4=best)


def occupancy(g_bright_out, g_dark_out):
    """Steady-state bright occupancy of a two-state telegraph process."""
    return g_dark_out / (g_bright_out + g_dark_out)


if __name__ == "__main__":
    for lab, (gb, gd) in ASSIGNMENTS.items():
        r = analyse(gb, gd)
        print(f"{lab}:")
        print(f"   P(flip in 7 ms): bright {r['p_flip_bright']:.2e}, dark {r['p_flip_dark']:.2e}")
        print(f"   no-rejection initial-state F (model) = {r['F_no_rejection']:.5f} at threshold n >= {r['threshold']}")
        for k, a in r["acceptance_for_1e4"].items():
            print(f"   {k:6s} criterion <= 1e-4 (model-dependent): "
                  + (f"acceptance {a[0]:.4f} (bright {a[4]:.4f}, dark {a[5]:.4f}; dark n <= {a[1]}, bright n >= {a[2]})"
                     if a else "not reachable"))
        if gb > 0:
            print(f"   predicted steady-state bright occupancy: {occupancy(gb, gd):.3f}")
    print("K25 Fig. S2 digitized bright occupancy (M-fig via pixel classification): 0.164, bounds 0.031-0.298")

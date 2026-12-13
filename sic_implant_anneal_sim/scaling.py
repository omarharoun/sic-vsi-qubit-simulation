
"""
scaling.py

What it takes to make MANY usable V_Si photonic nodes with the lithography a
SiC fab actually owns.

THE NODE QUESTION. SiC devices are made in 150 mm (moving to 200 mm) fabs on
mature-node tools: i-line (365 nm) steppers/scanners, with KrF (248 nm) for
the finest layers. "Node" labels mean little here; what matters is what the
tool prints and how well it overlays one layer on the next.

  i-line  ASML TWINSCAN XT:400L/M   350 nm standard, 280 nm annular illumination,
                                    220 nm annular + high-resolution option;
                                    overlay <= 20 nm (TOP-2; was 35 nm)
  KrF     ASML TWINSCAN XT:860M     below 110 nm resolution;
                                    overlay <= 12 nm single-machine,
                                    <= 14 nm matched-machine
  (Sources: ASML product pages, sources.md item 22.)

Three things this module supplies, each independent of the placement physics
in qubit_performance.py:
  1. tool capability constants, with overlay converted to a per-axis sigma;
  2. redundancy: how many sites must be built to be confident of N good nodes;
  3. spectral matching: what fraction of emitters a given tuning range can
     bring onto a common frequency, and the Stark field that range needs.
"""

import numpy as np
from math import erf, sqrt, lgamma, log, exp

# ---------------------------------------------------------------------------
# 1. Mature-node lithography (web-sourced vendor specifications)
# ---------------------------------------------------------------------------
ILINE_RESOLUTION_NM = {"standard": 350.0, "annular": 280.0, "high-res option": 220.0}
ILINE_OVERLAY_NM = 20.0
KRF_RESOLUTION_NM = 110.0
KRF_OVERLAY_NM = 14.0            # matched-machine (the relevant case: two tools, two layers)

OVERLAY_SPEC_SIGMAS = 3.0
# CONVENTION, not sourced here: scanner overlay specifications are normally
# quoted as |mean| + 3 sigma. The analysis uses spec/3 as the nominal per-axis
# sigma and the full spec as a conservative sigma; overlay is a minor term
# either way because the opening size dominates.


def overlay_sigma_nm(spec_nm, conservative=False):
    return float(spec_nm) if conservative else float(spec_nm) / OVERLAY_SPEC_SIGMAS


# What the photonic structures need printed (V2 at 917 nm).
PHC_PERIOD_NM = 208.0            # nanobeam lattice, from qubit_performance.lattice_constant_nm()
PHC_HOLE_FRACTION = 0.5
# ASSUMPTION: hole diameter ~ 0.5 a (~100 nm), typical of nanobeam designs; the
# real design (e.g. Xie 2025 Tidy3D) would replace it.
WGM_SMALLEST_FEATURE_NM = (200.0, 300.0)
# ASSUMPTION: the bus-waveguide-to-ring coupling gap is the narrowest feature of
# a microring/microdisk (the disk itself is micrometres across). A 200-300 nm gap
# is a typical design range, not taken from a specific SiC device.


# ---------------------------------------------------------------------------
# 2. Redundancy: sites needed for N usable nodes
# ---------------------------------------------------------------------------
def _binom_sf(k_minus_1, m, p):
    """P(X >= k) for X ~ Binomial(m, p), with k = k_minus_1 + 1 (log-space sum)."""
    k = k_minus_1 + 1
    if k <= 0:
        return 1.0
    if k > m:
        return 0.0
    lp, lq = log(p), log1m(p)
    terms = [lgamma(m + 1) - lgamma(j + 1) - lgamma(m - j + 1) + j * lp + (m - j) * lq
             for j in range(k, m + 1)]
    top = max(terms)
    return float(min(1.0, exp(top) * sum(exp(t - top) for t in terms)))


def log1m(p):
    return log(1.0 - p)


def sites_for_nodes(n_nodes, p_usable, confidence=0.99):
    """
    Smallest number of fabricated sites M such that at least n_nodes of them are
    usable with probability >= confidence, when each site is independently
    usable with probability p_usable. Post-selection then keeps the good ones.
    """
    if p_usable >= 1.0:
        return int(n_nodes)
    try:                                         # fast path (scipy); exact binomial tail
        from scipy.stats import binom
        sf = lambda m: binom.sf(n_nodes - 1, m, p_usable)
    except ImportError:                          # pure-python fallback (slow for large m)
        sf = lambda m: _binom_sf(n_nodes - 1, m, p_usable)
    from statistics import NormalDist
    z = NormalDist().inv_cdf(confidence)
    # normal-approximation starting point, then exact bisection on the binomial tail
    lo = int(n_nodes)
    hi = int(np.ceil((z * np.sqrt(n_nodes * (1 - p_usable)) + np.sqrt(z * z * (1 - p_usable) + 4 * n_nodes)) ** 2
                     / (4 * p_usable) * 1.2 + 10))
    while sf(hi) < confidence:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sf(mid) >= confidence:
            hi = mid
        else:
            lo = mid
    return hi


# ---------------------------------------------------------------------------
# 3. Spectral matching and Stark tuning
# ---------------------------------------------------------------------------
V2_INHOMOGENEOUS_FWHM_GHZ = 22.0
# Feije et al. 2026 (sources.md #16): Gaussian FWHM of the V2 inhomogeneous
# distribution in nanopillars, 22(1) GHz; laser-induced V2 follow the same
# distribution.
V2_HOMOGENEOUS_LINEWIDTH_MHZ = 38.0
# Lukin et al. 2023: off-resonant single-emitter linewidths 37.8 and 38.6 MHz.
V2_STARK_PARALLEL_GHZ_PER_MV_M = 3.7
# Linear Stark coefficient for fields along c, as quoted by Steidl et al. 2024
# (arXiv:2410.09021) from earlier work - a SECONDARY citation, not yet checked
# against the primary paper.
DEMONSTRATED_FIELD_MV_M = 50.0
# Ruehl et al., Nano Lett. (2020), DOI 10.1021/acs.nanolett.9b04419: fields up to
# 0.5 MV/cm (= 50 MV/m) applied to SiC colour centres with graphene electrodes
# (ensemble measurements).


def fwhm_to_sigma(fwhm):
    return fwhm / (2.0 * sqrt(2.0 * log(2.0)))


def pair_match_probability(window_mhz, fwhm_inhom_ghz=V2_INHOMOGENEOUS_FWHM_GHZ):
    """P(two untuned emitters lie within +/- window of each other)."""
    sig_pair_mhz = sqrt(2.0) * fwhm_to_sigma(fwhm_inhom_ghz) * 1e3
    return erf(window_mhz / (sqrt(2.0) * sig_pair_mhz))


def fraction_within(half_range_ghz, fwhm_inhom_ghz=V2_INHOMOGENEOUS_FWHM_GHZ):
    """Fraction of emitters within +/- half_range of the ensemble centre."""
    x = np.asarray(half_range_ghz, float) / (sqrt(2.0) * fwhm_to_sigma(fwhm_inhom_ghz))
    return np.vectorize(erf, otypes=[float])(x)


def half_range_for_fraction(fraction, fwhm_inhom_ghz=V2_INHOMOGENEOUS_FWHM_GHZ):
    """Tuning half-range that brings `fraction` of emitters onto the ensemble centre."""
    from statistics import NormalDist
    return NormalDist().inv_cdf(0.5 + fraction / 2.0) * fwhm_to_sigma(fwhm_inhom_ghz)


def stark_field_mv_m(shift_ghz, coeff_ghz_per_mv_m=V2_STARK_PARALLEL_GHZ_PER_MV_M):
    """Field needed for a given linear Stark shift."""
    return np.asarray(shift_ghz, float) / coeff_ghz_per_mv_m


def cavity_linewidth_ghz(q, wavelength_nm=917.0):
    return 299792.458 / wavelength_nm / q * 1e3     # nu[THz]/Q -> GHz

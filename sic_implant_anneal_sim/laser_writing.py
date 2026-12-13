
"""
laser_writing.py

Laser writing of silicon vacancies (V_Si) in 4H-SiC: what the published
experiments actually deliver, expressed as statistics a qubit-performance model
can consume. Two quantities matter:

  1. HOW MANY defects land at each written site  (number statistics)
  2. WHERE they land relative to the target     (placement statistics)

THE DETERMINISM QUESTION, ANSWERED FROM DATA

Laser writing is often described as deterministic. The measurements support a
narrower claim. It is deterministic in POSITION - the defect forms at the laser
focus - but not in NUMBER. Every single-pulse SiC yield published to date sits
under the Poisson ceiling of 1/e = 36.8%:

    fs, sub-bandgap, bulk      (Chen et al. 2019)   30%   stable single V_Si
    UV, above-bandgap, pillars (Feije et al. 2026)  23-33% one bright V2

and Chen et al. state directly that the yield "is found to be limited by
Poissonian statistics". The one near-unity result, 96% single NV centres, is
in DIAMOND (Chen et al. 2019, Optica), where it relies on a feedback-controlled
vacancy DIFFUSION step. SiC V_Si has no such step - the vacancy is itself the
qubit - and Chen et al. note that adding feedback is "difficult ... without
introducing significant additional lattice damage".

Sources (all read in full text unless marked):
  Y.-C. Chen, P. S. Salter, M. Niethammer, M. Widmann, F. Kaiser, R. Nagy,
    N. Morioka, C. Babin, J. Erlekampf, P. Berwian, M. J. Booth, J. Wrachtrup,
    "Laser writing of scalable single color centers in silicon carbide",
    Nano Lett. 19, 2377 (2019). DOI: 10.1021/acs.nanolett.8b05070
  Y.-C. Chen et al., "Laser writing of individual nitrogen-vacancy defects in
    diamond with near-unity yield", Optica 6, 662 (2019).
    DOI: 10.1364/optica.6.000662
  A. M. Day, J. R. Dietz, M. Sutula, M. Yeh, E. L. Hu, "Laser writing of spin
    defects in nanophotonic cavities", Nat. Mater. 22, 696 (2023).
    DOI: 10.1038/s41563-023-01544-x  (read as preprint arXiv:2210.00177v2,
    titled "Deterministic Laser Writing ..."; the published title dropped
    "Deterministic")
  L. J. Feije, G. M. Timmer, Y. Hu, R. Karababa, G. L. van de Stolpe,
    T. Martens, S. J. H. Loenen, T. B. A. Durant, A. Das, A. M. Day, E. L. Hu,
    T. H. Taminiau, "Laser-induced creation of coherent V2 centers in
    bulk-grown silicon carbide", Nano Lett. 26, 9143 (2026).
    DOI: 10.1021/acs.nanolett.6c01807
"""

import numpy as np

# ---------------------------------------------------------------------------
# Femtosecond, sub-bandgap writing in bulk 4H-SiC (Chen et al. 2019, Nano Lett.)
# ---------------------------------------------------------------------------
FS_WAVELENGTH_NM = 790.0
FS_PULSE_DURATION_FS = 250.0
FS_WRITE_DEPTH_UM = 20.0            # Array A; Array B was written at 40 um

FS_NONLINEARITY_K = 15.5            # mean count ~ E_pulse^k, fitted for E > 9.4 nJ
FS_NONLINEARITY_K_ERR = 1.2
FS_REF_ENERGY_NJ = 10.7
FS_REF_LAMBDA = 0.88                # Poisson mean at 10.7 nJ, from their fit
FS_REF_LAMBDA_ERR = 0.08
FS_STABLE_SINGLE_YIELD = 0.30       # 6 of 20 sites: an optically STABLE single V_Si

FS_MEAN_LATERAL_DISPLACEMENT_NM = 80.0   # Rayleigh-fit mean, image plane
FS_MEAN_LATERAL_DISPLACEMENT_ERR = 9.0
# A Rayleigh mean m corresponds to a per-axis Gaussian sigma = m / sqrt(pi/2).
FS_SIGMA_XY_NM = FS_MEAN_LATERAL_DISPLACEMENT_NM / np.sqrt(np.pi / 2.0)   # 63.8 nm

FS_CREATION_FWHM_AXIAL_NM = 364.4
# MODEL ESTIMATE, not a measurement: their Eq. 3, the axial FWHM of a 15.5-photon
# process. Axial placement accuracy was not measured. It is also larger than a
# 200 nm photonic membrane, which is the point that matters below.
FS_SIGMA_Z_NM = FS_CREATION_FWHM_AXIAL_NM / 2.3548

# ---------------------------------------------------------------------------
# Nanosecond, above-bandgap (UV) writing into nanostructures
# ---------------------------------------------------------------------------
UV_WAVELENGTH_NM = 337.1
UV_NA_DAY, UV_NA_FEIJE = 0.6, 0.7

UV_SINGLE_YIELD = {0.18: 0.23, 0.24: 0.33}
# Feije et al.: fraction of nanopillars holding one bright V2 after a single
# pulse of the given energy (uJ). Unexposed pillars: ~6% (natural occurrence),
# so the created fraction is somewhat lower than these figures.
UV_NATURAL_SINGLE_BACKGROUND = 0.06
UV_AMORPHIZATION_THRESHOLD_UJ = 0.28     # nanopillars, Feije et al.

# Lateral localization. Day et al. report V_Si emission confined to "a
# diffraction limited spot"; Feije et al. summarize laser-writing spatial
# precision as "typically on the order of 100-200 nm". The sigma below is the
# diffraction-limited spot FWHM (0.51 lambda/NA) converted to a Gaussian sigma
# - an OPTICS ESTIMATE consistent with that 100-200 nm range, not a measured
# placement accuracy. A near-threshold thermal process could localize tighter.
UV_SIGMA_XY_NM = 0.51 * UV_WAVELENGTH_NM / UV_NA_FEIJE / 2.3548          # 104 nm

# Collateral damage: Day et al. Table I, excited-state lifetimes (ns) of
# cavity-integrated V_Si versus single-pulse fluence (uJ), for one shot (SS)
# and 2-3 shots (MS), against an ion-implanted reference cavity.
DAY_LIFETIME_NS = {  # fluence: (single shot, multi shot)
    0.425: (9.66, 7.05),
    0.475: (6.73, 3.81),
    0.600: (5.79, 3.18),
}
DAY_ION_IMPLANTED_LIFETIME_NS = 9.72

# ---------------------------------------------------------------------------
# Benchmark: diamond, with feedback (Chen et al. 2019, Optica)
# ---------------------------------------------------------------------------
DIAMOND_FEEDBACK_SINGLE_YIELD = 0.96     # 24 of 25 sites
DIAMOND_FEEDBACK_ACCURACY_NM = 50.0      # "around 50 nm in the image plane"

POISSON_SINGLE_CEILING = float(np.exp(-1.0))


# ---------------------------------------------------------------------------
# Number statistics
# ---------------------------------------------------------------------------
def fs_mean_count(pulse_energy_nJ, k=FS_NONLINEARITY_K):
    """Poisson mean V_Si per site for fs writing: lambda = lambda_ref (E/E_ref)^k."""
    return FS_REF_LAMBDA * (np.asarray(pulse_energy_nJ, float) / FS_REF_ENERGY_NJ) ** k


def poisson_probability(n, lam):
    lam = np.asarray(lam, float)
    return lam ** n * np.exp(-lam) / float(np.prod(np.arange(1, n + 1)) if n > 0 else 1.0)


def single_yield(lam):
    """Probability of exactly one defect from one write: lambda e^-lambda, max 1/e."""
    lam = np.asarray(lam, float)
    return lam * np.exp(-lam)


def feedback_single_probability(lam_per_attempt):
    """
    Write, check, and write again until at least one defect appears. With perfect
    detection, the probability that the site then holds EXACTLY one is

        P = lambda e^-lambda / (1 - e^-lambda)  ->  1 as lambda -> 0.

    This is the only route to near-unity single yield, and it costs pulses.
    """
    lam = np.asarray(lam_per_attempt, float)
    return lam * np.exp(-lam) / (1.0 - np.exp(-lam))


def feedback_expected_pulses(lam_per_attempt):
    """Mean number of pulses per site under the write-until-success protocol."""
    return 1.0 / (1.0 - np.exp(-np.asarray(lam_per_attempt, float)))


def lambda_for_feedback_target(p_single):
    """Per-attempt mean needed for a target post-feedback single probability."""
    lams = np.geomspace(1e-4, 3.0, 20001)
    p = feedback_single_probability(lams)
    return float(lams[np.argmin(np.abs(p - p_single))])


def energy_stability_for_lambda_tolerance(rel_lambda_tolerance, k=FS_NONLINEARITY_K):
    """Relative pulse-energy stability needed to hold lambda within a tolerance."""
    return rel_lambda_tolerance / k


def radiative_efficiency(lifetime_ns, radiative_lifetime_ns=DAY_ION_IMPLANTED_LIFETIME_NS):
    """
    Fraction of decays that are radiative, taking the ion-implanted reference
    lifetime as the radiative limit. A shortened lifetime means a new
    non-radiative channel, i.e. collateral damage near the emitter.
    """
    return min(1.0, lifetime_ns / radiative_lifetime_ns)


# ---------------------------------------------------------------------------
# Placement statistics
# ---------------------------------------------------------------------------
def sample_positions(n, sigma_xy_nm, sigma_z_nm=None, membrane_thickness_nm=200.0, rng=None):
    """
    Written-defect positions relative to the target at the membrane mid-plane.
    Lateral: isotropic Gaussian. Axial: Gaussian truncated to the membrane,
    because a vacancy can only form in material; sigma_z=None means uniform
    through the thickness (absorption-limited above-bandgap writing).
    """
    rng = np.random.default_rng() if rng is None else rng
    x = rng.normal(0.0, sigma_xy_nm, n)
    y = rng.normal(0.0, sigma_xy_nm, n)
    half = membrane_thickness_nm / 2.0
    if sigma_z_nm is None:
        z = rng.uniform(-half, half, n)
    else:
        z = np.empty(n)
        filled = 0
        while filled < n:
            draw = rng.normal(0.0, sigma_z_nm, 2 * (n - filled) + 16)
            draw = draw[np.abs(draw) <= half]
            take = min(len(draw), n - filled)
            z[filled:filled + take] = draw[:take]
            filled += take
    return x, y, z

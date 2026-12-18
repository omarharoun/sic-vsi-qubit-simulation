
"""
qubit_performance.py

Maps defect LOCATION onto quantum-computing performance. A V_Si spin can reach
another qubit in one of two ways, and they are affected by placement very
differently:

  A. DIRECT two-qubit gates via magnetic dipole-dipole coupling between two
     electron spins, J(r) ~ 1/r^3. This needs two defects within a few nm of
     each other, so it is limited by the absolute placement precision.

  B. PHOTONIC links: each spin emits into a nanophotonic cavity, and remote
     entanglement is heralded by photon detection. This needs each defect near
     an antinode of its cavity mode, so it is limited by placement relative to
     a ~100 nm standing-wave pattern.

  C. The same photonic link through a WHISPERING-GALLERY resonator (microdisk
     or microring). Its mode is uniform around the ring, so placement only
     matters radially and through the film - the structure a mature-node
     (i-line / KrF) fab can actually print. Used by run_scaling_analysis.py.

The laser-writing statistics in laser_writing.py are fed through both A and B;
scaling.py and run_scaling_analysis.py compare B against C.

Coherence constants (all single-centre, low temperature, measured):
  T2 Hahn = 0.49(2) ms, T2 DD = 3.6(3) ms  laser-written V2, Feije et al. 2026
  T2 Hahn = 0.85 +/- 0.12 ms                  single V1 (h-site V_Si, NOT V2),
                                              Nagy et al. 2019,
                                              Nat. Commun. 10, 1954,
                                              DOI 10.1038/s41467-019-09873-9
  T2 Hahn = 0.84 +/- 0.03 ms                  V2 in bulk, Babin et al. 2022,
                                              Nat. Mater. 21, 67,
                                              DOI 10.1038/s41563-021-01148-3
Optical constants:
  V2 ZPL 917 nm, Debye-Waller factor 8-9%     Babin et al. 2022
  PhC cavities 200 nm thick, Q 2000-5500      Day et al. 2023
"""

import numpy as np

# ---------------------------------------------------------------------------
# Physical constants (CODATA 2018)
# ---------------------------------------------------------------------------
MU0_OVER_4PI = 1e-7                 # T m / A
BOHR_MAGNETON = 9.2740100783e-24    # J / T
PLANCK = 6.62607015e-34             # J s
G_FACTOR = 2.0023
# Free-electron magnitude, used only for the dipolar prefactor, where a V2
# g-factor near 2 changes nothing material. The measured V2 g-factor and its
# sign convention are published (see v2_hyperfine_parameter_audit, row E3) but
# have not been entered here; take them from the source before reusing this
# constant for a Zeeman term.

DIPOLAR_CONSTANT_HZ_NM3 = MU0_OVER_4PI * (G_FACTOR * BOHR_MAGNETON) ** 2 / PLANCK * 1e27
# = 52.1 MHz nm^3 for two g ~ 2 electron spins. The effective ZZ coupling for
# any Delta-m = 1 qubit encoding of the S = 3/2 V_Si spin takes the same
# prefactor, which is why a spin-1/2-style estimate is adequate here.

# ---------------------------------------------------------------------------
# Measured coherence (see module docstring)
# ---------------------------------------------------------------------------
T2_HAHN_LASER_WRITTEN_S = 0.49e-3
T2_DD_LASER_WRITTEN_S = 3.6e-3
T2_HAHN_NAGY_S = 0.85e-3   # V1, not V2: keep out of V2-only estimates
T2_HAHN_BABIN_S = 0.84e-3

# ---------------------------------------------------------------------------
# Optical / cavity constants
# ---------------------------------------------------------------------------
V2_ZPL_NM = 917.0
DEBYE_WALLER_V2 = 0.085             # midpoint of the measured 8-9%
MEMBRANE_THICKNESS_NM = 200.0       # Day et al. cavities
CAVITY_Q_RANGE = (2000, 5500)       # Day et al.

NANOBEAM_EFFECTIVE_INDEX = 2.2
# ASSUMPTION. Sets the photonic-crystal lattice constant a = lambda/(2 n_eff),
# i.e. the period of the standing wave the defect has to land on. Bulk 4H-SiC
# is ~2.6 near 900 nm; a 200 nm beam's guided mode is lower. Swept in the
# analysis because the conclusion scales with a.
NANOBEAM_WIDTH_FACTOR = 1.6          # beam width = 1.6 a   (ASSUMPTION)
MODE_ENVELOPE_PERIODS = 3.0          # Gaussian envelope sigma, in periods (ASSUMPTION)
SLAB_EVANESCENT_NM = 61.0
# Evanescent decay length lambda / (2 pi sqrt(n^2 - 1)) with n = 2.6, used to
# set the effective thickness of the slab-mode profile. Simplified slab model.


# ---------------------------------------------------------------------------
# A. Direct dipolar gates
# ---------------------------------------------------------------------------
def dipolar_coupling_hz(r_nm, cos_theta):
    """Secular dipolar coupling J = D0 (1 - 3 cos^2 theta) / r^3, theta from the c-axis.

    LIMITATION: this keeps only the ZZ (secular) part. For two V2 centres on
    the same transition, the flip-flop term -1/4 (S+S- + h.c.) is also
    resonant, enhanced by |<m+1|S+|m>|^2 (3 for -3/2<->-1/2, 4 for
    -1/2<->+1/2). At 3-6 nm it is comparable to 1/T2*. The CZ error estimates
    below therefore assume the two centres are detuned (e.g. by strain or
    different transitions) well beyond the coupling; without that, the
    flip-flop term must be included.
    """
    r = np.asarray(r_nm, float)
    return DIPOLAR_CONSTANT_HZ_NM3 * (1.0 - 3.0 * np.asarray(cos_theta) ** 2) / r ** 3


def cz_error(J_hz, T2_s):
    """
    Error of a controlled-phase gate driven by a static ZZ coupling J: the gate
    takes t = 1/(2|J|), during which both spins dephase, so
    error = 1 - exp(-2 t / T2). Dynamical decoupling with simultaneous pi pulses
    on both spins preserves the ZZ term, so T2 may be the decoupled value.
    """
    t_gate = 1.0 / (2.0 * np.abs(np.asarray(J_hz, float)))
    return 1.0 - np.exp(-2.0 * t_gate / T2_s)


def max_spacing_for_error(error, T2_s, angular_factor=1.0):
    """Largest spacing (nm) at which a CZ gate reaches the target error."""
    J_needed = 1.0 / (-T2_s * np.log(1.0 - error))
    return (DIPOLAR_CONSTANT_HZ_NM3 * angular_factor / J_needed) ** (1.0 / 3.0)


def pair_success_fraction(target_spacing_nm, sigma_xy_nm, sigma_z_nm, T2_s, error,
                          n=400000, rng=None):
    """
    Monte Carlo: two defects are written target_spacing_nm apart along x (in the
    c-plane, so theta = 90 deg nominally); each carries independent placement
    error. Returns the fraction of pairs whose realised gate error is below target.
    """
    rng = np.random.default_rng(1) if rng is None else rng
    dx = target_spacing_nm + rng.normal(0, sigma_xy_nm * np.sqrt(2), n)
    dy = rng.normal(0, sigma_xy_nm * np.sqrt(2), n)
    dz = rng.normal(0, sigma_z_nm * np.sqrt(2), n)          # z along the c-axis
    r = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)
    r = np.maximum(r, 0.5)   # below ~0.5 nm the two vacancies would be one complex
    J = dipolar_coupling_hz(r, dz / r)
    return float(np.mean(cz_error(J, T2_s) <= error))


# ---------------------------------------------------------------------------
# B. Photonic-crystal cavity coupling
# ---------------------------------------------------------------------------
def lattice_constant_nm(wavelength_nm=V2_ZPL_NM, n_eff=NANOBEAM_EFFECTIVE_INDEX):
    return wavelength_nm / (2.0 * n_eff)


def mode_overlap(x_nm, y_nm, z_nm, a_nm=None, thickness_nm=MEMBRANE_THICKNESS_NM):
    """
    Normalized cavity-field intensity |E(r)|^2 / |E_max|^2 at the defect, for a
    1D nanobeam photonic-crystal cavity with the target at an antinode:

      along the beam  cos^2(pi x / a) x Gaussian envelope   (standing wave)
      across it       Gaussian, 1/e^2 half-width = half the beam width
      through it      slab mode cos^2(pi z / t_eff), t_eff = t + 2 x evanescent

    Emission rate into the cavity scales with this factor, so it is the
    placement-dependent part of the Purcell factor. Dipole orientation is held
    at its optimum throughout: it multiplies every site equally and does not
    change how placement error spreads the coupling.
    """
    a = lattice_constant_nm() if a_nm is None else a_nm
    x, y, z = (np.asarray(v, float) for v in (x_nm, y_nm, z_nm))
    along = np.cos(np.pi * x / a) ** 2 * np.exp(-x ** 2 / (2 * (MODE_ENVELOPE_PERIODS * a) ** 2))
    half_width = NANOBEAM_WIDTH_FACTOR * a / 2.0
    across = np.exp(-2.0 * y ** 2 / half_width ** 2)
    t_eff = thickness_nm + 2.0 * SLAB_EVANESCENT_NM
    through = np.cos(np.pi * z / t_eff) ** 2
    return along * across * through


def mean_standing_wave_factor(sigma_nm, a_nm=None):
    """
    Closed form for the along-beam factor averaged over Gaussian placement error:
        <cos^2(pi x / a)> = (1 + exp(-2 pi^2 sigma^2 / a^2)) / 2
    which falls from 1 (perfect) toward 1/2 (fully random).
    """
    a = lattice_constant_nm() if a_nm is None else a_nm
    return 0.5 * (1.0 + np.exp(-2.0 * np.pi ** 2 * np.asarray(sigma_nm, float) ** 2 / a ** 2))


def sigma_for_standing_wave_factor(target, a_nm=None):
    """Placement sigma needed for a target mean along-beam factor (0.5 < target < 1)."""
    a = lattice_constant_nm() if a_nm is None else a_nm
    return a * np.sqrt(-np.log(2.0 * target - 1.0) / (2.0 * np.pi ** 2))


def zpl_beta(overlap, purcell_max, debye_waller=DEBYE_WALLER_V2):
    """
    Fraction of all emission that goes into the cavity-enhanced ZPL:
        beta = F xi / (1 + F xi),  F = F_max x overlap.
    Saturation at large F_max is what makes beta more tolerant of placement
    error than the Purcell factor itself.
    """
    Fxi = purcell_max * np.asarray(overlap, float) * debye_waller
    return Fxi / (1.0 + Fxi)


def entanglement_rate_ratio(beta_a, beta_b, beta_ideal):
    """
    Two-photon heralded entanglement (Barrett-Kok type) succeeds with probability
    proportional to the product of both nodes' photon efficiencies, so the rate
    relative to two perfectly placed nodes is (beta_a beta_b) / beta_ideal^2.
    """
    return np.asarray(beta_a) * np.asarray(beta_b) / beta_ideal ** 2


# ---------------------------------------------------------------------------
# C. Whispering-gallery (microdisk / microring) coupling
# ---------------------------------------------------------------------------
# Measured reference device: V_Si in 4H-SiC-on-insulator microdisks,
#   D. M. Lukin et al., "Two-Emitter Multimode Cavity Quantum Electrodynamics in
#   Thin-Film Silicon Carbide Photonics", Phys. Rev. X 13, 011005 (2023),
#   DOI 10.1103/PhysRevX.13.011005.
LUKIN_Q_LOADED = 1.3e5
LUKIN_MODE_VOLUME_LAMBDA_N3 = 128.0      # simulated, fundamental TM00 mode
LUKIN_PURCELL_MAX = 77.0                 # their theoretical maximum for the device
LUKIN_PURCELL_MEASURED = (30.0, 39.0)    # emitters A, B (lifetime 4.2 / 3.5 ns vs 11.3 ns bulk)
LUKIN_COOPERATIVITY_MAX = 0.8
LUKIN_FILM_THICKNESS_NM = (450.0, 620.0)  # SiC film after grinding/polishing/RIE thinning
LUKIN_OFFRES_LINEWIDTH_MHZ = (37.8, 38.6)
# The emitters in that work were NOT placed deliberately; F/F_max = 0.39-0.51
# is what two untargeted (and selected) emitters achieved.
#
# DIPOLE ORIENTATION (resolves the earlier Chen/Day vs Babin discrepancy):
# the V2 optical dipole lies along the c-axis. In c-cut films it is vertical and
# couples to TM modes (Lukin: TM modes "optimally align" in a c-cut wafer). Babin
# et al. worked on a-plane material, where the c-axis - and so the dipole - is
# horizontal and couples to TE modes. The two papers agree once the substrate
# cut is taken into account. Consequence: the section-B nanobeam model, which
# holds orientation at its optimum, describes an a-plane (or TM-mode) cavity;
# a TE nanobeam on c-cut material would couple V2 far more weakly.

WGM_FILM_THICKNESS_NM = 500.0
# CHOICE: inside Lukin's 450-620 nm film range.
WGM_RADIAL_HALF_WIDTH_NM = 250.0
WGM_RADIAL_HALF_WIDTH_RANGE_NM = (150.0, 350.0)
# ASSUMPTION. 1/e^2 half-width of the radial intensity lobe of the fundamental
# radial mode. Not given in the text of Lukin et al. Estimated from the Airy
# asymptotics of a first radial WGM (peak-to-edge distance ~1.05 m^(1/3)/(k n),
# ~0.2-0.3 um for radii of 2-5 um at 917 nm) and swept over 150-350 nm.


def purcell_from_q_over_v(q, v_lambda_n3):
    """Ideal Purcell factor F = (3 / 4 pi^2) Q / V, with V in units of (lambda/n)^3."""
    return 3.0 / (4.0 * np.pi ** 2) * np.asarray(q, float) / v_lambda_n3


def wgm_mode_overlap(r_nm, z_nm, azimuth_rad=None, w_r_nm=WGM_RADIAL_HALF_WIDTH_NM,
                     thickness_nm=WGM_FILM_THICKNESS_NM):
    """
    Normalized coupling of a defect to a whispering-gallery mode, relative to
    the best possible spot:

      radial (r = offset from the intensity peak)  exp(-2 r^2 / w_r^2)
      through the film                             cos^2(pi z / t_eff)
      azimuthal                                    see below

    Azimuth. A travelling-wave mode is uniform around the ring. Backscattering
    splits it into two standing waves, cos^2(m phi) and sin^2(m phi); their sum
    is 1 at every azimuth, so if the splitting is unresolved (inside the cavity
    linewidth) there is still no azimuthal dependence -> azimuth_rad=None.
    If the doublet IS resolved and the emitter is tuned to one mode, it takes
    the better of the two: max(cos^2, sin^2), which lies between 1/2 and 1 ->
    pass the (random) standing-wave phase as azimuth_rad.
    """
    r, z = np.asarray(r_nm, float), np.asarray(z_nm, float)
    radial = np.exp(-2.0 * r ** 2 / w_r_nm ** 2)
    t_eff = thickness_nm + 2.0 * SLAB_EVANESCENT_NM
    through = np.cos(np.pi * z / t_eff) ** 2
    if azimuth_rad is None:
        return radial * through
    phi = np.asarray(azimuth_rad, float)
    return radial * through * np.maximum(np.cos(phi) ** 2, np.sin(phi) ** 2)


def mean_radial_factor(sigma_nm, w_r_nm=WGM_RADIAL_HALF_WIDTH_NM):
    """<exp(-2 r^2/w^2)> for Gaussian radial error sigma: 1 / sqrt(1 + 4 sigma^2 / w^2)."""
    return 1.0 / np.sqrt(1.0 + 4.0 * np.asarray(sigma_nm, float) ** 2 / w_r_nm ** 2)


def sigma_for_radial_factor(target, w_r_nm=WGM_RADIAL_HALF_WIDTH_NM):
    """Radial placement sigma needed for a target mean radial factor (0 < target < 1)."""
    return 0.5 * w_r_nm * np.sqrt(1.0 / target ** 2 - 1.0)

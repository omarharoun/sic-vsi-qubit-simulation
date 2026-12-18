
"""
coherence_link.py

Connects residual lattice damage (post-implant, post-anneal) near a defect qubit
site to an estimated spin-coherence penalty.

CALIBRATED against measured data. The previous version of this module was an
explicitly-flagged placeholder: a linear damage-to-1/T1 scaling with an unfitted
constant (DAMAGE_RATE_SCALE_HZ_PER_DPA = 5.0e2). Fitting it to real data changed
not just the constant but the *structure* of the model, in two ways:

  1. T1 IS THE WRONG OBSERVABLE. Kasper et al. measured T1 and T2 of the silicon
     vacancy (V_Si, the V2 centre) in 4H-SiC across electron, neutron and proton
     irradiation series, and found T1 essentially INDEPENDENT of irradiation up
     to an emitter density of ~7e15 cm^-3 - it stays near 300 us, set by
     intrinsic two-phonon Raman spin-lattice relaxation, and only collapses once
     the crystal is heavily damaged. T2, by contrast, degrades continuously and
     from the very lowest doses. Residual implantation damage creates a bath of
     paramagnetic point defects, and a spin bath dephases a qubit long before it
     relaxes it. So the damage-sensitive observable is T2, not T1, and a model
     that puts the damage penalty on T1 is mis-attributing the physics.

  2. THE FUNCTIONAL FORM IS LINEAR IN DEFECT DENSITY, and the paper supplies it
     directly (their Eq. 1):

         1/T2 = 1/T2_pristine + kappa * N_defect

     which is the same parallel-rate structure the placeholder used, but in
     defect-density rather than dpa units, and with a fitted kappa.

Reference for every measured number below:
  C. Kasper et al., "Influence of Irradiation on Defect Spin Coherence in
  Silicon Carbide", Phys. Rev. Applied 13, 044054 (2020).
  DOI: 10.1103/PhysRevApplied.13.044054 (open access: arXiv:1908.06829)

See calibrate_coherence.py for the fit itself, done from that paper's data
points, and sources.md for what is measured versus inferred here.

SCOPE: these constants are for V_Si (V2) in 4H-SiC at room temperature. A
different defect - notably the divacancy, which has a different spin bath
sensitivity and a much higher thermal stability ceiling - needs its own anchor.
"""

import numpy as np

SIC_ATOMIC_DENSITY_CM3 = 9.64e22

# ---------------------------------------------------------------------------
# MEASURED constants (Kasper et al. 2020). These are read from the paper.
# ---------------------------------------------------------------------------
T2_PRISTINE_S = 48e-6
T2_PRISTINE_FIELD_MT = 15.0
# Kasper et al.'s T2 values are at room temperature and 15 mT. Room-temperature
# V_Si T2 varies several-fold with field (Carter et al. 2015), so this pristine
# value and the kappa below belong to that field.
# Pristine-limit T2 used in the paper's Eq. (1) fits for V_Si in 4H-SiC at room
# temperature. A second, cleaner wafer in the same study extrapolated to 100 us;
# 48 us is the conservative value and the one their irradiation series is fit
# against, so it is what the kappa below is consistent with.

T1_INTRINSIC_S = 300e-6
# Measured T1, flat across all irradiation types below the onset density.
# Replaces the old `intrinsic_T1_phonon_s = 2e-3` placeholder in
# run_optimization.py, which was a generic order-of-magnitude guess.

T1_DEGRADATION_ONSET_CM3 = 7e15
# Emitter density below which T1 is unaffected by irradiation.

KAPPA_ION_S1_CM3 = 9.06e-11
# Decoherence rate per unit defect density, FOR ION IRRADIATION. Fitted here
# from the paper's two proton-irradiation points (fluence 2e11 cm^-2 -> N_V =
# 3e13 cm^-3, T2 = 42 +/- 20 us; fluence 1e14 cm^-2 -> N_V = 3e14 cm^-3,
# T2 = 22 +/- 5 us), whose central values give 9.9e-11 and 8.2e-11 - agreeing to
# within 20%. That agreement is weaker than it looks: within its error bar the
# 42 +/- 20 us point allows kappa from about -1.6e-10 to 8.2e-10, so kappa rests
# mainly on the 22 +/- 5 us point (roughly -35% to +55%). Both points are protons, and
# the 1e14 point is from a different study (Kasper's ref. [50]); Al cascades
# likely carry more non-emitting damage per emitter, so kappa for Al may be
# larger than this. For comparison the
# paper's own fitted values are 0.8e-11 for electron irradiation and 3.8e-11 to
# 25.2e-11 for neutron irradiation. Ions landing between the electron and the
# worst neutron case is the expected ordering: the heavier and more localized
# the cascade, the more non-emitting damage accompanies each created emitter.

KAPPA_T1_S1_CM3 = 2.56e-13
# Above-threshold T1 degradation rate, ~350x weaker than the T2 coefficient.
# LOWER CONFIDENCE than the constants above: read off the trend in the paper's
# Fig. 5(a) (T1 falling to roughly 150 us near N_V ~ 2e16 cm^-3) rather than
# taken from a tabulated fit. Used only to stop T1 being reported as constant
# in regimes where the paper clearly shows it collapsing.

# ---------------------------------------------------------------------------
# INFERRED conversion (not measured - this is now the weakest link)
# ---------------------------------------------------------------------------
PARAMAGNETIC_YIELD_PER_DISPLACEMENT = 9.55e-5
# Paramagnetic point defects surviving per NRT displacement, i.e. the factor
# converting the implantation model's dpa into the defect density that Eq. (1)
# wants. Derived by requiring the model's own NRT displacement count for the
# paper's 1.7 MeV proton anchor (86.3 displacements/ion, spread over the
# computed 27.5 um proton range) to reproduce their measured N_V = 3e14 cm^-3
# at a fluence of 1e14 cm^-2.
#
# A yield of ~1e-4 is physically sensible - the overwhelming majority of Frenkel
# pairs recombine promptly at room temperature, and V_Si is only one of several
# resulting defect species - but treat it as an ORDER-OF-MAGNITUDE figure, not a
# fitted constant.
#
# One of its two original uncertainties has been retired: the proton range is
# now computed by `stopping.py` from ZBL/Bethe stopping powers, validated
# against the measured 100 keV Al anchor, and comes out within 2% of the range-
# table value that was previously assumed. What remains is purely geometric -
# damage along a 27.5 um proton track is strongly Bragg-peaked rather than
# uniform, while the confocal measurement volume samples only a small part of
# that track. A factor of a few is still possible on that account, so this
# remains the factor limiting the model's absolute accuracy.


def paramagnetic_defect_density_cm3(dpa_local,
                                      yield_per_displacement=PARAMAGNETIC_YIELD_PER_DISPLACEMENT,
                                      atomic_density_cm3=SIC_ATOMIC_DENSITY_CM3):
    """Convert local residual damage (dpa) into a paramagnetic defect density."""
    return yield_per_displacement * np.asarray(dpa_local) * atomic_density_cm3


def T2_seconds(dpa_local, T2_pristine_s=T2_PRISTINE_S, kappa=KAPPA_ION_S1_CM3,
                 yield_per_displacement=PARAMAGNETIC_YIELD_PER_DISPLACEMENT):
    """
    Spin coherence T2 given local residual damage, via Kasper et al. Eq. (1):

        1/T2 = 1/T2_pristine + kappa * N_defect

    Vectorized: accepts a scalar dpa or a full depth profile.
    """
    N = paramagnetic_defect_density_cm3(dpa_local, yield_per_displacement)
    return 1.0 / (1.0 / T2_pristine_s + kappa * N)


def T1_seconds(dpa_local, T1_intrinsic_s=T1_INTRINSIC_S,
                 onset_cm3=T1_DEGRADATION_ONSET_CM3, kappa_T1=KAPPA_T1_S1_CM3,
                 yield_per_displacement=PARAMAGNETIC_YIELD_PER_DISPLACEMENT):
    """
    Spin-lattice relaxation T1: flat at the intrinsic (Raman-limited) value until
    the defect density passes the measured onset, then degrading. This threshold
    behavior is the measured result, and is qualitatively different from the
    linear-from-zero penalty the previous version of this module applied.
    """
    N = paramagnetic_defect_density_cm3(dpa_local, yield_per_displacement)
    excess = np.maximum(0.0, N - onset_cm3)
    return 1.0 / (1.0 / T1_intrinsic_s + kappa_T1 * excess)


def damage_for_target_T2(target_T2_s, T2_pristine_s=T2_PRISTINE_S,
                           kappa=KAPPA_ION_S1_CM3,
                           yield_per_displacement=PARAMAGNETIC_YIELD_PER_DISPLACEMENT,
                           atomic_density_cm3=SIC_ATOMIC_DENSITY_CM3):
    """
    Invert Eq. (1): the residual damage (dpa) you are allowed to leave behind if
    you want to hit a given T2. Returns None if the target exceeds the pristine
    limit, which no amount of annealing can beat.
    """
    if target_T2_s >= T2_pristine_s:
        return None
    rate_budget = 1.0 / target_T2_s - 1.0 / T2_pristine_s
    N_allowed = rate_budget / kappa
    return N_allowed / (yield_per_displacement * atomic_density_cm3)

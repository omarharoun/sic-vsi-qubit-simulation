
"""
annealing.py

Models post-implantation thermal annealing as a defect-recovery kinetics problem:
damage (dpa) decays toward zero as a function of anneal temperature and time,
following an Arrhenius-activated recovery process. This is a standard simplified
picture for radiation/implant damage annealing in semiconductors (see README,
sources.md - Weber et al. on ionization-induced annealing of defects in SiC;
Springer chapter on annealing of radiation damage in Si/SiC).

Real SiC annealing recovery is multi-stage (several distinct defect species with
different activation energies recover at different temperature windows, roughly
300C, 700C, and >1500C stages reported in the literature for different defect
types). This module implements a two-stage Arrhenius recovery model as a
reasonable middle ground between a single-exponential toy model and a full
multi-defect kinetic simulation.
"""

import numpy as np
from dataclasses import dataclass

K_B_EV = 8.617333e-5  # Boltzmann constant in eV/K


@dataclass
class RecoveryStage:
    fraction: float        # fraction of total damage recovered via this stage
    activation_eV: float   # activation energy for this recovery process
    attempt_freq_hz: float # attempt (prefactor) frequency


# Two-stage recovery model for 4H-SiC point-defect / disorder recovery.
# Stage 1 ("low-T", ~300-700C range): fast-annealing simple defects (interstitials,
#   close Frenkel pairs) - lower activation energy.
# Stage 2 ("high-T", >1200C): recovery of more stable defect complexes / residual
#   disorder near amorphous pockets - higher activation energy, needed to fully
#   restore crystallinity and spin coherence around a defect qubit site.
# Activation energies are representative values in the range reported for
# SiC defect annealing studies (order 1-2 eV for stage 1, 3-4 eV for stage 2);
# see sources.md for the studies these are calibrated against. Treat as
# literature-informed estimates, not exact values for a specific defect.
DEFAULT_STAGES = [
    RecoveryStage(fraction=0.674, activation_eV=1.4, attempt_freq_hz=5.560e5),
    RecoveryStage(fraction=0.326, activation_eV=3.2, attempt_freq_hz=5.65e4),
]
# STAGE 1 IS NOW FITTED TO DATA (stage 2 is not - see below).
#
# Source: Kasper et al., Phys. Rev. Applied 13, 044054 (2020), Fig. 7c and the
# accompanying text. They anneal a heavily neutron-irradiated 4H-SiC sample
# (Phi_n = 1e18 cm^-2) in isochronal 120-minute steps from 100 to 500 C and
# report T2 improving "by a factor of 2.5", reaching T2 = 7.6 +/- 0.5 us. They
# attribute the improvement explicitly to "healing of paramagnetic, non-V_Si
# defects at temperatures below 500 C" - i.e. exactly the residual-damage
# population this module is supposed to track.
#
# Inverting the coherence law (1/T2 = 1/T2_pristine + kappa*N) on those two
# endpoints gives the decohering-defect population falling to 0.359 of its
# as-irradiated value by 500 C / 120 min. That is the fit target.
#
# TWO THINGS THE OLD PARAMETERS GOT WRONG:
#   1. Magnitude. They predicted 0.969 remaining at 500 C / 120 min, i.e. 21x
#      too little damage removal.
#   2. Structure. Reaching 0.359 requires a stage-1 budget f1 > 0.641, but the
#      old split had f1 = 0.60. No choice of prefactor could have fitted this
#      data with that split - the low-temperature stage simply did not have
#      enough damage assigned to it.
#
# DEGENERACY: one data point cannot determine f1, Ea1 and nu1 independently.
# Ea1 is kept at its literature-informed 1.4 eV, and the remaining f1/nu1
# trade-off is resolved by the stated convention that stage 1 is 95% complete
# at the top of the measured range (500 C, 120 min). Different conventions
# shift f1 and nu1 together while reproducing the same fitted point; the
# sensitivity of the conclusions to this choice is swept in sensitivity.py.
#
# Stage 2 (Ea = 3.2 eV, nu = 5.65e4 Hz) remains UNFITTED - back-solved against
# the qualitative 1500-1700 C recovery windows in the SiC process literature,
# as before. Its fraction is now 0.326 rather than 0.40 because stage 1 took a
# larger share. Predictions above ~1000 C still rest on it.
# Stage-2 calibration notes (stage 1 is now fitted; see the block above):
#   Stage 2 (Ea=3.2 eV, nu=5.65e4 Hz): requires temperatures approaching
#     1500-1700 C sustained for tens of minutes to hours to recover, consistent
#     with real SiC dopant activation anneal recipes (typically 1500-1700 C,
#     ~30 min or longer) and reports that full epitaxial regrowth after
#     amorphization needs ~1500 C - see sources.md.
# This prefactor was back-solved to hit that qualitative window; it is NOT an
# independently measured value. Replace it if a directly applicable
# high-temperature isochronal dataset turns up. Note that the refit of stage 1
# barely moved the high-temperature predictions (remaining damage at
# 1600 C / 4 h went from 0.054 to 0.044), so the window-non-overlap conclusion
# does not hinge on this constant.


# ---------------------------------------------------------------------------
# Defect thermal-survival ceiling
# ---------------------------------------------------------------------------
# The anneal window is bounded from ABOVE as well as below: past some
# temperature the anneal stops repairing the lattice around the qubit and starts
# destroying the qubit itself. The original version of this model ignored this
# entirely and was happy to recommend 1600-1700 C, which is the right regime for
# *dopant activation* but not necessarily for defect-qubit survival.
#
# V_Si: Kasper et al. (Phys. Rev. Applied 13, 044054, 2020) limit their annealing
# study to 500 C and note that V_Si can be eliminated at higher temperatures;
# they do not measure where. Within their 100-500 C range, higher anneal
# temperature monotonically increased both emitter density and coherence. V2 is
# known to survive 600 C / 30 min (Babin et al. 2022; see sources.md and
# lithographic_placement.py), so 500 C is a conservative LOWER BOUND on the V_Si
# ceiling, not a measured destruction temperature. The value is kept at 500 C
# so results stay conservative; the window-non-overlap conclusion holds for any
# ceiling well below the ~1500 C repair regime.
#
# The divacancy needs BOTH bounds, and an earlier version of this file got the
# kind of number wrong: it recorded 900 C as a "ceiling" when the literature
# value at that temperature is a FORMATION temperature. Falk et al. (Nat.
# Commun. 4, 1819, 2013) form divacancies by carbon-ion implantation followed by
# annealing "at 900 C for 30 min in Ar, a process designed to allow vacancies to
# diffuse and aggregate into pairs and vacancy complexes", and use 750 C / 30 min
# in Ar for their other samples. So 750-900 C is where the divacancy is MADE,
# not where it dies.
#
# That makes 900 C a demonstrated-survivable temperature and therefore a
# conservative LOWER BOUND on the divacancy ceiling, not a guess at its value.
# The true ceiling is above it and remains unsourced.
DEFECT_ANNEAL_CEILING_C = {
    "VSi": 500.0,       # LOWER BOUND: Kasper et al. 2020 stop at 500 C; V2 survives 600 C / 30 min (Babin 2022)
    "divacancy": 900.0, # LOWER BOUND, sourced: divacancies survive 900 C / 30 min
}
DEFECT_ANNEAL_FLOOR_C = {
    "VSi": 0.0,         # exists as-irradiated, no formation anneal required
    "divacancy": 750.0, # sourced: Falk et al. 2013 formation anneal
}
# Note what these two tables together imply: the divacancy's formation floor
# (750 C) is above the conservative V_Si ceiling (500 C; 600 C demonstrated).
# Whether V_Si survives a 750-900 C divacancy anneal is not sourced here, so the
# two defects are unlikely to, but not proven unable to, share a process flow.


def survives_anneal(defect: str, temperature_C: float) -> bool:
    """True if the named defect is expected to survive the given anneal temperature."""
    ceiling = DEFECT_ANNEAL_CEILING_C.get(defect)
    if ceiling is None:
        raise KeyError(f"no thermal ceiling recorded for defect '{defect}'")
    return temperature_C <= ceiling


def anneal_window_C(defect: str) -> tuple[float, float]:
    """
    (floor, ceiling) in C for the named defect: the temperature interval in
    which the defect both exists and survives. An empty or inverted interval
    means the defect cannot be processed at all.
    """
    try:
        return DEFECT_ANNEAL_FLOOR_C[defect], DEFECT_ANNEAL_CEILING_C[defect]
    except KeyError:
        raise KeyError(f"no thermal window recorded for defect '{defect}'")


def remaining_damage_fraction(temperature_C: float, time_s: float,
                                stages=None) -> float:
    """
    Fraction of initial damage (dpa) remaining after annealing at a fixed
    temperature for a given time, using an Arrhenius rate per recovery stage:

        k = nu * exp(-Ea / (kB * T))
        remaining_fraction_i(t) = exp(-k * t)

    Total remaining fraction = weighted sum over stages.
    """
    if stages is None:
        stages = DEFAULT_STAGES
    T_K = temperature_C + 273.15
    remaining = 0.0
    for stage in stages:
        k = stage.attempt_freq_hz * np.exp(-stage.activation_eV / (K_B_EV * T_K))
        remaining += stage.fraction * np.exp(-k * time_s)
    return remaining


def anneal_damage_profile(damage_profile_dpa: np.ndarray, temperature_C: float,
                            time_s: float, stages=None) -> np.ndarray:
    """
    Apply the same (depth-independent) recovery fraction to a full depth-resolved
    damage profile. This assumes recovery kinetics don't vary strongly with depth,
    a simplification reasonable for damage confined to a shallow implant region at
    roughly uniform local temperature during a furnace/RTA anneal.
    """
    remaining = remaining_damage_fraction(temperature_C, time_s, stages)
    return damage_profile_dpa * remaining


def find_anneal_time_for_target(temperature_C: float, target_remaining_fraction: float,
                                  stages=None, t_max_s: float = 3600 * 10,
                                  n_steps: int = 20000) -> float:
    """
    Simple numeric search: find the anneal time (s) at a fixed temperature needed
    to bring remaining damage fraction down to a target value. Returns None if the
    target isn't reachable within t_max_s at that temperature.
    """
    times = np.linspace(1.0, t_max_s, n_steps)
    for t in times:
        if remaining_damage_fraction(temperature_C, t, stages) <= target_remaining_fraction:
            return t
    return None

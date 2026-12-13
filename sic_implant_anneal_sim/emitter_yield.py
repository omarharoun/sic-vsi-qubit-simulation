
"""
emitter_yield.py

The missing half of the optimization: how many emitters the implant actually
creates. `coherence_link.py` tells you what damage costs you in coherence;
without a yield model the optimizer just drives the dose to zero, because
coherence alone is monotonically improved by implanting nothing at all.

Data source, as for the coherence link:
    C. Kasper et al., Phys. Rev. Applied 13, 044054 (2020).
    DOI: 10.1103/PhysRevApplied.13.044054

Two features of their data are used:

  1. Emitter density grows SUBLINEARLY with fluence. Their proton series gives
     2e11 cm^-2 -> N_V = 3e13 cm^-3 and 1e14 cm^-2 -> N_V = 3e14 cm^-3: a 500x
     increase in fluence buying only a 10x increase in emitters. Fitting a
     power law N_V ~ Phi^a to those two points gives a = 0.37.
  2. Annealing in the 100-500 C window INCREASES emitter density (their Fig. 6d,
     roughly 1e16 -> 4e16 cm^-3 over that range at 120 min) while also improving
     coherence. So within the V_Si-safe window the anneal axis is unambiguously
     good, and the optimum is pressed against the thermal ceiling.

The sublinearity is what makes the optimization well posed. See
`optimal_coherence_fraction` for the resulting design rule.
"""

import numpy as np

from implantation import SIC_ATOMIC_DENSITY_CM3

# ---------------------------------------------------------------------------
# FITTED from the two proton points above
# ---------------------------------------------------------------------------
YIELD_EXPONENT_A = 0.3705
# N_emitter ~ (displacement density)^a. Fitted from two points whose emitter
# densities are quoted to ONE significant figure, so `a` is poorly determined -
# plausibly 0.3 to 0.45. It is the single most important parameter in this
# module, because the design rule below depends on it and on nothing else.
# Refitting it against a proper dose series is the highest-value measurement
# anyone could make for this model.

YIELD_PREFACTOR = 4.28e7
# Set so that the model reproduces N_V = 3e14 cm^-3 at the proton anchor's
# displacement density (3.19e18 cm^-3). Carries every caveat that
# PARAMAGNETIC_YIELD_PER_DISPLACEMENT does, plus an extrapolation across ion
# species when applied to Al. Sets the absolute emitter density only; it does
# NOT enter the design rule.

ANNEAL_ACTIVATION_FACTOR = 4.0
# Multiplicative gain in emitter density from annealing at the top of the
# V_Si-safe window versus no anneal, read off Fig. 6d of the same paper.
# Low confidence (figure-read, and measured on a heavily neutron-irradiated
# sample). Because the anneal optimum is always at the ceiling (see
# `optimize_tradeoff.py`), this is a constant at the optimum and cancels out of
# the design rule - it scales the achievable emitter count, not the choice.


def emitter_density_cm3(dpa_as_implanted, exponent=YIELD_EXPONENT_A,
                          prefactor=YIELD_PREFACTOR,
                          anneal_gain=ANNEAL_ACTIVATION_FACTOR,
                          atomic_density_cm3=SIC_ATOMIC_DENSITY_CM3):
    """
    Emitter density from as-implanted damage. Note the argument is the
    AS-IMPLANTED damage, not the residual: emitters are created by the
    collision cascade. Residual damage is what degrades their coherence, and
    that is `coherence_link.py`'s business.
    """
    displaced = np.asarray(dpa_as_implanted) * atomic_density_cm3
    return prefactor * anneal_gain * displaced ** exponent


def optimal_coherence_fraction(fom_exponent_beta, exponent=YIELD_EXPONENT_A):
    """
    THE DESIGN RULE.

    For a figure of merit FOM = N_emitter^beta * T2 - the usual shape for
    ensemble measurements, where beta = 1/2 covers shot-noise-limited sensing
    (sensitivity ~ 1/(sqrt(N) T2)) and beta = 1 covers total signal x coherence
    - the optimum sits at

        T2* / T2_pristine = 1 - a * beta

    That is the whole result, and the reason it is worth stating separately: it
    depends ONLY on the yield exponent a and the choice of beta. It does not
    depend on the paramagnetic yield, the displacement-energy threshold, the
    annealing prefactors, or any of the other order-of-magnitude constants in
    this model. Those uncertain numbers determine WHICH DOSE reaches the
    optimum - which you would calibrate experimentally anyway - not what
    coherence you should be aiming for.

    beta = 0 (a single qubit, where only coherence matters) returns 1, i.e. the
    degenerate case: implant as little as possible. Any beta > 0 gives an
    interior optimum.
    """
    if fom_exponent_beta < 0:
        raise ValueError("beta must be non-negative")
    a_beta = exponent * fom_exponent_beta
    if a_beta >= 1.0:
        raise ValueError(f"a*beta = {a_beta:.3f} >= 1: no interior optimum, "
                         "emitter gain outruns coherence loss at all doses")
    return 1.0 - a_beta


def optimal_dose_cm2(fom_exponent_beta, T2_pristine_s, dephasing_rate_per_dose,
                       exponent=YIELD_EXPONENT_A):
    """
    The dose achieving the optimum above.

    `dephasing_rate_per_dose` is the damage-induced dephasing rate (s^-1) added
    per unit implant dose at the depth of interest, after the chosen anneal:
    kappa_dpa * (dpa per unit dose at that depth) * residual_fraction. Unlike
    the design rule, this DOES inherit every absolute-scale uncertainty in the
    model, so treat it as an order-of-magnitude starting point for a dose series
    rather than a recipe.
    """
    a_beta = exponent * fom_exponent_beta
    if a_beta >= 1.0:
        raise ValueError("no interior optimum for this beta")
    return (a_beta / (1.0 - a_beta)) / (T2_pristine_s * dephasing_rate_per_dose)


"""
creation_routes.py

Quantifies the choice the rest of this toolkit kept pointing at without being
able to evaluate: if heavy-ion implantation and V_Si coherence are close to
incompatible, how much better is creating the defect by electron irradiation
instead?

The model could not previously answer this, because `implantation.py` describes
ions only. Rather than build an electron transport model, this module works
empirically from the same source as everything else, which measured both routes
side by side:

    C. Kasper et al., Phys. Rev. Applied 13, 044054 (2020).

The electron and neutron coefficients and the yield data are read from that
paper; the ion coefficient is fitted in this project (coherence_link.py) from
two proton points, so the electron/ion ratio inherits that fit's uncertainty
(roughly -35% to +55%) and the proton-to-Al transfer. No cross-sections and
no transport calculation are needed, because the paper reports emitter density
against fluence for each route and a decoherence coefficient for each route.

THE RESULT: per created emitter, electron irradiation comes out ~11x less damaging to
coherence than ion implantation. For a fixed coherence spec that translates
directly into ~11x more usable emitters. The reason is visible in the yield
exponents below - electron irradiation creates dilute, isolated Frenkel pairs
and its yield is nearly LINEAR in fluence, while ion implantation creates dense
overlapping cascades whose yield saturates strongly. Ions deposit far more
non-emitting damage per emitter produced.
"""

import numpy as np

from coherence_link import T2_PRISTINE_S, KAPPA_ION_S1_CM3

# ---------------------------------------------------------------------------
# MEASURED decoherence coefficients, 1/T2_irradiation = kappa * N_V
# ---------------------------------------------------------------------------
KAPPA_ELECTRON_S1_CM3 = 0.8e-11
# Kasper et al., fitted by them to their electron-irradiation series with
# T2_pristine = 48 us. A second wafer fitted with the same kappa and
# T2_pristine = 100 us.

KAPPA_NEUTRON_S1_CM3 = (3.8e-11, 25.2e-11)
# Their two neutron-irradiation fits. Quoted for context: neutron irradiation
# "creates a higher defect density, but also a higher percentage of defects
# other than V_Si, resulting in a larger kappa". Ions sit between electrons and
# the worse neutron case, which is the ordering that makes KAPPA_ION credible.

# ---------------------------------------------------------------------------
# Electron-irradiation emitter yield, fitted from two of their data points
# ---------------------------------------------------------------------------
# Phi_e = 1e17 cm^-2 -> N_V = 3.9e14 cm^-3
# Phi_e = 4e18 cm^-2 -> N_V = 1.0e16 cm^-3  (their reported maximum)
ELECTRON_YIELD_EXPONENT = 0.879
ELECTRON_YIELD_PREFACTOR = 0.4478      # N_V = prefactor * Phi_e ** exponent

# For comparison, the ion (proton) series in the same paper gives an exponent of
# 0.37 - see emitter_yield.YIELD_EXPONENT_A. Near-linear versus strongly
# saturating is the quantitative expression of "isolated defects versus
# overlapping cascades".

EMITTER_DENSITY_TURNOVER_CM3 = 2e16
# Their neutron series peaks at N_V = 2e16 cm^-3 (at Phi_n = 6.7e17 cm^-2) and
# "dramatically drops down for the higher neutron fluence": emitters are
# destroyed once damage is heavy enough. Both yield models here are monotonic
# and so are NOT valid above roughly this density. The optima of interest sit
# two orders of magnitude below it, so this is a caveat rather than a problem.


def electron_emitter_density_cm3(fluence_cm2):
    """Emitter density from electron fluence, empirical power law."""
    return ELECTRON_YIELD_PREFACTOR * np.asarray(fluence_cm2, float) ** ELECTRON_YIELD_EXPONENT


def electron_fluence_for_density(target_density_cm3):
    """Inverse of the above: electron fluence needed for a target emitter density."""
    return (np.asarray(target_density_cm3, float) / ELECTRON_YIELD_PREFACTOR) \
        ** (1.0 / ELECTRON_YIELD_EXPONENT)


def T2_for_route(emitter_density_cm3, route="electron", T2_pristine_s=T2_PRISTINE_S):
    """
    T2 achieved at a given emitter density, by creation route. This is the
    comparison that matters: the routes are compared at equal emitter density,
    not equal fluence, because emitters are what you actually want.
    """
    kappa = {"electron": KAPPA_ELECTRON_S1_CM3, "ion": KAPPA_ION_S1_CM3}[route]
    return 1.0 / (1.0 / T2_pristine_s + kappa * np.asarray(emitter_density_cm3, float))


def max_emitter_density_for_T2(target_T2_s, route="electron", T2_pristine_s=T2_PRISTINE_S):
    """
    The useful engineering inverse: how many emitters can a given coherence
    spec afford, by route. Returns None if the target exceeds the pristine
    limit, which no route can beat.
    """
    if target_T2_s >= T2_pristine_s:
        return None
    kappa = {"electron": KAPPA_ELECTRON_S1_CM3, "ion": KAPPA_ION_S1_CM3}[route]
    return (1.0 / target_T2_s - 1.0 / T2_pristine_s) / kappa


def route_advantage():
    """
    Ratio of ion to electron decoherence coefficient: the factor by which
    electron irradiation beats ion implantation at equal emitter density, and
    equivalently the factor more emitters it affords at equal coherence.
    """
    return KAPPA_ION_S1_CM3 / KAPPA_ELECTRON_S1_CM3


if __name__ == "__main__":
    print("Creation-route comparison for V_Si in 4H-SiC (Kasper et al. 2020)\n")
    print(f"  kappa, electron irradiation : {KAPPA_ELECTRON_S1_CM3:.2e} s^-1 cm^3  (measured)")
    print(f"  kappa, ion implantation     : {KAPPA_ION_S1_CM3:.2e} s^-1 cm^3  (fitted here)")
    print(f"  kappa, neutron irradiation  : {KAPPA_NEUTRON_S1_CM3[0]:.1e} and "
          f"{KAPPA_NEUTRON_S1_CM3[1]:.1e} s^-1 cm^3  (measured)")
    print(f"  => electron route is {route_advantage():.1f}x less damaging per emitter\n")
    print(f"  yield exponent, electrons : {ELECTRON_YIELD_EXPONENT:.3f}  (near-linear, isolated defects)")
    print(f"  yield exponent, ions      : 0.370  (saturating, overlapping cascades)\n")
    print("  Emitter density affordable at a given coherence spec:")
    print("    T2 spec      electron route      ion route        advantage")
    for frac in (0.9, 0.5, 0.25):
        t = frac * T2_PRISTINE_S
        ne = max_emitter_density_for_T2(t, "electron")
        ni = max_emitter_density_for_T2(t, "ion")
        print(f"    {t*1e6:5.1f} us     {ne:.2e} cm^-3    {ni:.2e} cm^-3    {ne/ni:5.1f}x")
        if ne > EMITTER_DENSITY_TURNOVER_CM3:
            print(f"      (note: {ne:.1e} is above the ~{EMITTER_DENSITY_TURNOVER_CM3:.0e} cm^-3 "
                  "turnover, so the electron figure is an extrapolation)")
    print("\n  Electron fluence for the coherence-optimal emitter density:")
    for frac in (0.9, 0.5):
        ne = max_emitter_density_for_T2(frac * T2_PRISTINE_S, "electron")
        print(f"    T2 >= {frac*T2_PRISTINE_S*1e6:5.1f} us -> N_V = {ne:.2e} cm^-3 "
              f"-> Phi_e = {electron_fluence_for_density(ne):.2e} cm^-2")

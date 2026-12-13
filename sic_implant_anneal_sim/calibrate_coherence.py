
"""
calibrate_coherence.py

Shows the work behind the constants in coherence_link.py. Run it to reproduce
the fit from the published data points it is anchored to:

    C. Kasper et al., "Influence of Irradiation on Defect Spin Coherence in
    Silicon Carbide", Phys. Rev. Applied 13, 044054 (2020).
    DOI: 10.1103/PhysRevApplied.13.044054  (open access: arXiv:1908.06829)

That study measured T1 and T2 of the silicon vacancy (V_Si, V2 centre) in
4H-SiC at room temperature across electron, neutron and proton irradiation
series. Two results from it drive this model:

  (a) T1 is flat at ~300 us and independent of irradiation until the emitter
      density exceeds ~7e15 cm^-3 - so T1 is NOT the damage-sensitive
      observable at the damage levels a well-annealed implant leaves behind.
  (b) T2 follows 1/T2 = 1/T2_pristine + kappa * N_defect (their Eq. 1), with
      kappa depending on irradiation type.

The proton points are used for kappa because protons are ions, so they are the
closest available analogue to an implantation process.

Run with:  python calibrate_coherence.py
"""

import numpy as np

from implantation import (COMMON_SPECIES, displacements_per_ion, damage_energy_eV,
                          projected_range_nm, SIC_ATOMIC_DENSITY_CM3)

# ---------------------------------------------------------------------------
# Step 1: fit kappa for ion irradiation from the paper's two proton points.
# ---------------------------------------------------------------------------
T2_PRISTINE_S = 48e-6

# (proton fluence cm^-2, measured emitter density cm^-3, measured T2 s, +/- s)
PROTON_POINTS = [
    (2e11, 3e13, 42e-6, 20e-6),
    (1e14, 3e14, 22e-6,  5e-6),
]

print("Step 1 - kappa for ion irradiation, from Kasper et al. Eq. (1)")
print("  1/T2 = 1/T2_pristine + kappa * N_defect,  T2_pristine = %.0f us\n" % (T2_PRISTINE_S * 1e6))
kappas = []
for phi, N_V, T2, err in PROTON_POINTS:
    excess_rate = 1.0 / T2 - 1.0 / T2_PRISTINE_S
    kappa = excess_rate / N_V
    kappas.append(kappa)
    print("  phi = %7.1e cm^-2 | N_V = %.1e cm^-3 | T2 = %2.0f +/- %2.0f us"
          % (phi, N_V, T2 * 1e6, err * 1e6))
    print("      excess dephasing rate = %.3e s^-1  ->  kappa = %.2e s^-1 cm^3"
          % (excess_rate, kappa))

kappa_ion = float(np.mean(kappas))
spread = 100 * (max(kappas) - min(kappas)) / kappa_ion
print("\n  mean kappa_ion = %.2e s^-1 cm^3   (two points agree to %.0f%%)" % (kappa_ion, spread))
print("  for context, the paper's own fits: electron 0.8e-11, neutron 3.8e-11 to 25.2e-11")
print("  ions falling between electrons and the worst neutron case is the expected ordering.")

# ---------------------------------------------------------------------------
# Step 2: convert the anchor into the model's own dpa units.
# ---------------------------------------------------------------------------
# The implantation model produces dpa; Eq. (1) wants a defect density. The
# bridge is the fraction of NRT displacements that survive as stable
# paramagnetic defects. Pin it by making the model reproduce the paper's
# measured N_V at the proton anchor.
H = COMMON_SPECIES["H"]
E_PROTON_KEV = 1.7e3
ANCHOR_FLUENCE = 1e14
ANCHOR_N_V = 3e14

# The proton range is now COMPUTED from the stopping-power model rather than
# taken from external range tables. This was previously the model's most
# uncomfortable external input: 27.0 um, asserted, and load-bearing for every
# absolute coherence number. stopping.py returns 27.5 um for it, so the
# assumed value was right to 2% - but it is now derived rather than borrowed,
# and it is consistent with the same calculation that reproduces the measured
# 100 keV Al anchor.
PROTON_RANGE_UM = projected_range_nm(E_PROTON_KEV, H)[0] / 1000.0

N_d = displacements_per_ion(E_PROTON_KEV, H)
dpa_anchor = N_d * ANCHOR_FLUENCE / (SIC_ATOMIC_DENSITY_CM3 * PROTON_RANGE_UM * 1e-4)
yield_per_disp = ANCHOR_N_V / (dpa_anchor * SIC_ATOMIC_DENSITY_CM3)

print("\nStep 2 - dpa -> defect density, via the 1.7 MeV proton anchor")
print("  Lindhard damage energy   = %.2f keV of %.0f keV (%.2f%% into atomic motion)"
      % (damage_energy_eV(E_PROTON_KEV, H) / 1e3, E_PROTON_KEV,
         100 * damage_energy_eV(E_PROTON_KEV, H) / (E_PROTON_KEV * 1e3)))
print("  NRT displacements        = %.1f per proton" % N_d)
print("  track-averaged dpa       = %.2e  (fluence %.0e over a %.0f um range)"
      % (dpa_anchor, ANCHOR_FLUENCE, PROTON_RANGE_UM))
print("  measured N_V there       = %.1e cm^-3" % ANCHOR_N_V)
print("  => paramagnetic yield    = %.2e surviving defects per NRT displacement" % yield_per_disp)
print("\n  CAVEAT: the range is now computed (stopping.py, validated to the measured")
print("  100 keV Al anchor), so that is no longer the weak part. What remains is")
print(f"  geometric: damage along the {PROTON_RANGE_UM:.1f} um proton track is Bragg-peaked")
print("  rather than uniform, while the confocal volume samples only part of it.")
print("  Treat the yield as order-of-magnitude for that reason alone.")

kappa_dpa = kappa_ion * yield_per_disp * SIC_ATOMIC_DENSITY_CM3
print("\n  combined: kappa_dpa = %.2e s^-1 per dpa" % kappa_dpa)
print("  (the previous placeholder DAMAGE_RATE_SCALE_HZ_PER_DPA was 5.0e2 s^-1 per dpa,")
print("   and even its own docstring's stated intent implied ~1e6 - so the placeholder")
print("   understated the damage sensitivity by about six orders of magnitude.)")

# ---------------------------------------------------------------------------
# Step 3: what this implies for a damage budget.
# ---------------------------------------------------------------------------
print("\nStep 3 - resulting damage budget")
for frac_of_pristine, label in [(0.9, "90% of pristine T2"),
                                (0.5, "50% of pristine T2"),
                                (0.1, "10% of pristine T2")]:
    target = frac_of_pristine * T2_PRISTINE_S
    allowed = (1.0 / target - 1.0 / T2_PRISTINE_S) / kappa_dpa
    print("  T2 = %5.1f us (%-18s) -> residual damage budget %.2e dpa"
          % (target * 1e6, label, allowed))
print("\n  These are very tight budgets: keeping V_Si coherence near its pristine")
print("  limit requires residual damage in the 1e-6 to 1e-5 dpa range, orders of")
print("  magnitude below the 'good enough' 1%-of-initial-damage target the")
print("  original optimization script used.")

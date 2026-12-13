
"""
implantation.py

Models the depth-dependent lattice damage profile produced by ion implantation
into 4H-SiC, using standard analytic approximations to Monte-Carlo (SRIM/TRIM-like)
implant profiles.

Physics background (see README and sources.md for full citations):
- Ion implantation profiles are commonly approximated as a Gaussian (or Pearson-IV)
  distribution in depth, characterized by a projected range Rp and straggle (dRp).
- Displacement damage (vacancies/interstitials, i.e. "dpa" - displacements per atom)
  scales with the nuclear stopping power of the ion and follows a similar but
  typically broader and shallower-peaked profile than the ion concentration itself,
  because collision cascades spread damage around the ion's stopping point.
- SiC damage accumulation is dose-rate and temperature dependent; at high enough
  cumulative damage the lattice amorphizes (a "critical accumulation model").

This module does NOT reproduce SRIM's full binary-collision Monte Carlo engine.
It uses literature-calibrated analytic profile shapes so the whole pipeline runs
in pure Python/NumPy with no external simulator required. Where real SRIM/TRIM
output is available it should be substituted directly (see README, "Upgrading
fidelity").
"""

import numpy as np
from dataclasses import dataclass

import stopping


@dataclass
class ImplantSpecies:
    name: str
    mass_amu: float
    atomic_number: int  # Z1, required for the Lindhard/NRT damage-energy partition


# A couple of implant species commonly used to create/study defects in SiC
# (e.g. Al, N as dopants; He, H for damage/defect studies; C, Si self-implant).
COMMON_SPECIES = {
    "Al": ImplantSpecies("Aluminum", 26.98, 13),
    "N": ImplantSpecies("Nitrogen", 14.01, 7),
    "He": ImplantSpecies("Helium", 4.00, 2),
    "H": ImplantSpecies("Hydrogen", 1.008, 1),
    "C": ImplantSpecies("Carbon", 12.01, 6),
    "Si": ImplantSpecies("Silicon", 28.09, 14),
}


def projected_range_nm(energy_keV: float, species: ImplantSpecies) -> tuple[float, float]:
    """
    Projected range Rp and straggle dRp (in nm) for an ion of given energy and
    mass implanted into 4H-SiC.

    Rp now comes from an actual stopping-power integration (`stopping.py`):
    ZBL nuclear stopping plus Lindhard-Scharff/Bethe electronic stopping joined
    by the Varelas-Biersack interpolation, integrated for the path length and
    converted to a projected range via a nuclear-share-weighted Lindhard detour
    factor, then normalized to the one real measured anchor (Rp = 120 nm for
    100 keV Al, Linnarsson et al. 2023; see sources.md).

    This replaces the previous single-anchor power law A*E^0.66*(27/M)^0.33,
    which was flagged in-code as untrustworthy for light ions and was: it
    underestimated the 180 keV range of H by 7.6x and He by 6.8x. Those species
    are now usable. Note the medium-mass numbers moved too - 180 keV Al goes
    from 177 nm to 237 nm - because the old law's energy exponent was fixed by
    assumption rather than computed.

    Still NOT modeled: channeling, which the same anchor study shows can extend
    penetration up to ~45x along certain crystal directions. The straggle
    remains an assumed 35% of Rp rather than a computed second moment.
    """
    Rp = stopping.projected_range_nm(energy_keV, float(species.atomic_number),
                                     species.mass_amu)
    dRp = 0.35 * Rp  # straggle typically ~30-40% of Rp; still an assumption
    return Rp, dRp


def ion_concentration_profile(depth_nm: np.ndarray, dose_cm2: float,
                                energy_keV: float, species: ImplantSpecies) -> np.ndarray:
    """
    Gaussian approximation of the implanted ion concentration vs depth.
    Returns concentration in cm^-3.
    """
    Rp, dRp = projected_range_nm(energy_keV, species)
    # Convert dose (ions/cm^2) into a peak volume concentration (ions/cm^3) for a
    # Gaussian profile: dose = sqrt(2*pi) * dRp * Cpeak  (dRp in cm)
    dRp_cm = dRp * 1e-7
    Cpeak = dose_cm2 / (np.sqrt(2 * np.pi) * dRp_cm)
    profile = Cpeak * np.exp(-0.5 * ((depth_nm - Rp) / dRp) ** 2)
    return profile


# ---------------------------------------------------------------------------
# Target constants for 4H-SiC and the Lindhard / NRT displacement-damage model
# ---------------------------------------------------------------------------
SIC_ATOMIC_DENSITY_CM3 = 9.64e22
# 4H-SiC: rho = 3.21 g/cm^3, M(SiC) = 40.10 g/mol -> 4.82e22 formula units/cm^3,
# i.e. 9.64e22 atoms/cm^3 counting both sublattices.

SIC_Z2_EFF = 10.0    # (Z_Si + Z_C)/2 = (14 + 6)/2, the standard compound average
SIC_A2_EFF = 20.05   # (28.09 + 12.01)/2

SIC_DISPLACEMENT_ENERGY_EV = 25.0
# Effective threshold displacement energy averaged over the two sublattices.
# Sublattice-resolved values commonly quoted for SiC are Ed(C) ~ 20 eV and
# Ed(Si) ~ 35 eV; 25 eV is a conventional single averaged value for NRT-dpa
# estimates in SiC. Every dpa number below scales as 1/Ed, so the 20-35 eV
# spread maps to roughly +25% / -30% on all damage levels. Exposed as a
# parameter so that sensitivity can be checked directly.


def damage_energy_eV(energy_keV: float, species: ImplantSpecies,
                       Z2: float = SIC_Z2_EFF, A2: float = SIC_A2_EFF) -> float:
    """
    Damage energy nu(E): the portion of the incident ion's energy that ends up
    in atomic motion (nuclear stopping) rather than electronic excitation, via
    the Lindhard partition in Robinson's analytic form:

        eps    = E / E_L,  E_L = 30.724 Z1 Z2 sqrt(Z1^(2/3)+Z2^(2/3)) (A1+A2)/A2  [eV]
        g(eps) = eps + 0.40244 eps^(3/4) + 3.4008 eps^(1/6)
        k_d    = 0.1337 Z1^(2/3) / sqrt(A1)
        nu(E)  = E / (1 + k_d g(eps))

    This is the standard partition underlying NRT-dpa calculations. Applying it
    to the incident ion (rather than summing over individual PKAs) is the usual
    approximation for an implantation damage budget, and is what makes the total
    displacement count bounded by the energy actually available to create it.
    """
    Z1 = float(species.atomic_number)
    A1 = species.mass_amu
    E_eV = energy_keV * 1e3
    E_L = 30.724 * Z1 * Z2 * np.sqrt(Z1 ** (2 / 3) + Z2 ** (2 / 3)) * (A1 + A2) / A2
    eps = E_eV / E_L
    g = eps + 0.40244 * eps ** 0.75 + 3.4008 * eps ** (1 / 6)
    k_d = 0.1337 * Z1 ** (2 / 3) / np.sqrt(A1)
    return E_eV / (1.0 + k_d * g)


def displacements_per_ion(energy_keV: float, species: ImplantSpecies,
                            displacement_energy_eV: float = SIC_DISPLACEMENT_ENERGY_EV) -> float:
    """
    Norgett-Robinson-Torrens (NRT) displacement count per incident ion:

        N_d = 0.8 * nu(E) / (2 * E_d)

    The 0.8 cascade-efficiency factor and the factor of 2 are the NRT convention.
    """
    return 0.8 * damage_energy_eV(energy_keV, species) / (2.0 * displacement_energy_eV)


def damage_profile_dpa(depth_nm: np.ndarray, dose_cm2: float,
                         energy_keV: float, species: ImplantSpecies,
                         damage_broadening: float = 1.6,
                         displacement_energy_eV: float = SIC_DISPLACEMENT_ENERGY_EV,
                         atomic_density_cm3: float = SIC_ATOMIC_DENSITY_CM3) -> np.ndarray:
    """
    Estimate displacement damage (displacements per atom, dpa) vs depth.

    SHAPE: a Gaussian broader than the ion profile itself (collision cascades
    spread damage beyond the final resting point of the ion), peaked slightly
    shallower than Rp. This qualitative shape (damage peak at ~0.7-0.9 Rp,
    broader than the ion profile) is well established for SiC implants; see
    sources.md. Unchanged from the original model.

    AMPLITUDE: set by the NRT displacement count per ion, not by a free
    calibration knob. The number of displacements produced per unit area is
    N_d(E) * dose; spreading that over the Gaussian depth profile and dividing
    by the target atomic density gives dpa directly:

        peak_dpa = N_d * dose / (sqrt(2*pi) * sigma * n_atoms)

    This replaces the earlier `dpa_per_dose_scale` knob, which was tuned so that
    a 180 keV Al / 1e14 cm^-2 implant landed at ~0.2 dpa peak. That knob made
    peak dpa linear in energy while the profile width simultaneously grew as
    Rp ~ E^0.66, so the depth-integrated displacement count scaled as E^1.66:
    displacements grew faster than the energy available to create them, which is
    unphysical. It also made integrated damage scale only as mass^0.17, far too
    weak a dependence on ion species. The NRT form is bounded by the Lindhard
    damage energy by construction, so integrated damage now grows sublinearly
    with energy and steeply with ion mass, as it should.

    NOTE the amplitude change: the NRT model puts the default 180 keV Al /
    1e14 cm^-2 case near 0.04 dpa peak rather than 0.2 dpa. The lower value is
    the better-supported one - it implies crossing the 0.3 dpa amorphization
    threshold somewhere in the high-1e14 to 1e15 cm^-2 range for this ion and
    energy, consistent with reported room-temperature amorphization doses for
    medium-mass ions in SiC, whereas the old knob implied amorphization barely
    above 1e14 cm^-2.
    """
    Rp, dRp = projected_range_nm(energy_keV, species)
    damage_Rp = 0.8 * Rp
    damage_sigma = damage_broadening * dRp                     # nm
    N_d = displacements_per_ion(energy_keV, species, displacement_energy_eV)
    sigma_cm = damage_sigma * 1e-7
    peak_dpa = N_d * dose_cm2 / (np.sqrt(2 * np.pi) * sigma_cm * atomic_density_cm3)
    profile = peak_dpa * np.exp(-0.5 * ((depth_nm - damage_Rp) / damage_sigma) ** 2)
    return profile


AMORPHIZATION_THRESHOLD_DPA = 0.3
# Widely cited rough threshold above which 4H-SiC damage transitions toward a fully
# amorphous state under room-temperature implantation (order-of-magnitude value;
# real threshold depends on temperature, dose rate, ion species - see sources.md).

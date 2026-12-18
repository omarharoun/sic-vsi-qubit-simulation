"""rt_vsi_echo.py -- bounded, *illustrative* room-temperature V2 (V_Si) echo-envelope model.

DRAFT / ILLUSTRATIVE ONLY.
=========================
This module is a **scenario generator**, not a fit, not a hardware
calibration, and not a validated device model. It contains **no digitized
data, no fitted values, no confidence intervals, and no calibrated
modulation parameters**. The only measured anchors it *records* are the two
published room-temperature observations quoted in ``CARTER_2015`` and
``WIDMANN_2015`` below; the numbers in the default ``FieldT2Scenario`` and
``NuclearSpinModulation`` are **arbitrary illustrative choices** constrained
only to be physically bounded and monotone-consistent with the Carter
statement.

Time convention (IMPORTANT)
===========================
``tau`` is the **inter-pulse delay** of the Hahn echo pi/2 - tau - pi - tau,
so the echo forms at a total time ``2 tau``. This is the convention of
Carter et al.'s echo-versus-delay plots and of their ESEEM formula
(:func:`carter_eseem`). With this convention the nuclear-spin modulation of
a weakly coupled nucleus revives at ``tau = k / nu_L`` (integer ``k``), where
``nu_L`` is the nuclear Larmor frequency.

``T2`` in :func:`coherence_envelope` is defined against the same ``tau``:
``exp(-(tau / T2)**stretch)``. Carter et al. quote T2 from an exponential fit
but do not state whether the exponent is written in ``tau`` or ``2 tau``, so
the anchor values carry an unresolved factor-of-2 ambiguity. Do not compare
the T2 here with a T2 defined against total time ``2 tau`` without converting.

Physics kept explicit
=====================
The echo coherence envelope is the product of two factors::

    E(tau; B) = exp( -(tau / T2_scen(B))**stretch )   x   M(tau)

Two modulation models are offered.

1. Phenomenological (``NuclearSpinModulation``)::

       M(tau) = 1 - A * [1/2 - 1/2 * cos(2 pi f tau) * D(tau)]
       D(tau) = 1                    if no damping
              = exp(-tau / tau_mod)  if damping given

   Without damping this equals ``1 - A sin^2(pi f tau)``. With damping the
   oscillation decays and ``M`` relaxes to its mean ``1 - A/2``, as a
   dephased ensemble of modulations does. (An earlier version damped the
   whole ``sin^2`` term, so ``M -> 1`` and coherence wrongly "recovered" at
   long times.) ``0 <= A <= 1`` keeps ``M in [1 - A, 1] subset [0, 1]``.
   :meth:`NuclearSpinModulation.larmor_tracking` sets ``f`` to the nuclear
   Larmor frequency at the applied field, so there is no modulation at zero
   field. The amplitude ``A`` is still an illustrative constant; in reality
   it shrinks with field as ``A'/omega_I`` falls.

2. Carter per-nucleus product formula (:func:`carter_eseem`), with
   field-dependent precession frequencies and site-resolved secular ``A`` and
   pseudo-secular ``A'`` hyperfine couplings. This is the physical form, but
   no site-resolved ``(A, A')`` list is shipped here: the repository has
   measured ``A_par`` values (K25) but no ``A_perp``/``A'`` values, so the
   caller must supply sites. A single strongly mixed site can drive ``M``
   below zero (the echo inverts), so this factor lies in ``[-1, 1]``.

Double-counting warning: Carter attributes the fast low-field echo decay to
many interfering nuclear modulation frequencies. The linear ``T2_scen(B)``
below absorbs that decay into the envelope. If you combine it with
:func:`carter_eseem`, use a field-independent envelope instead, or the
low-field decay is counted twice.

Systems (IMPORTANT)
===================
Both anchors are the **V2 silicon vacancy** (V_Si at the k site) in 4H-SiC,
at room temperature. They differ in sample type, not in defect:

* Carter et al. measure an **ensemble** of V2 centres: echo T2 below 10 us
  at low field, ~80 us at 68 mT, with nuclear-spin modulation described by a
  model. That statement is the *anchor* this scenario is shaped around -- but
  the curve here is **not** a fit to it.
* Widmann et al. measure **single** V2 centres: T1 = 500 us, an echo trace
  too modulated for a conclusive T2, a revival near 160 us that is a **lower
  bound**, and ~1 ms that is an **upper-limit estimate from T1**. These are
  exposed via :func:`widmann_reference` and are **never** used as ensemble
  curve points or as a "measured T2", because single-centre and ensemble
  coherence are different quantities.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

__all__ = [
    "CARTER_2015",
    "WIDMANN_2015",
    "WIDMANN_T1_US",
    "WIDMANN_REVIVAL_LOWER_BOUND_US",
    "WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US",
    "CARTER_FIELD_REF_MT",
    "CARTER_T2_AT_REF_US",
    "CARTER_T2_LOW_FIELD_UPPER_BOUND_US",
    "NUCLEAR_GYROMAGNETIC_MHZ_PER_T",
    "NUCLEAR_NATURAL_ABUNDANCE",
    "larmor_frequency_mhz",
    "CarterSite",
    "carter_eseem",
    "FieldT2Scenario",
    "NuclearSpinModulation",
    "coherence_envelope",
    "modulation_values",
    "simulate",
    "widmann_reference",
]

# --------------------------------------------------------------------------
# Provenance (verbatim bibliographic data supplied by the reviewer).
# --------------------------------------------------------------------------
CARTER_2015 = {
    "citation": "S. G. Carter et al., Phys. Rev. B 92, 161202(R) (2015)",
    "doi": "10.1103/PhysRevB.92.161202",
    "arxiv": "https://arxiv.org/abs/1506.05641",
    "system": "room-temperature ENSEMBLE of V2 silicon vacancies (V_Si, k site) in 4H-SiC",
    "measured": (
        "spin-echo T2 below 10 us at low field, rising to ~80 us at 68 mT over a "
        "field sweep; the echo envelope is modulated and the modulation is "
        "attributed to nuclear spins and described by a model. Time axis: "
        "inter-pulse delay tau; whether the exponential T2 fit uses tau or "
        "2 tau is not stated"
    ),
    "used_here_for": "shape anchor only (field-dependent T2 endpoints + modulation)",
}

WIDMANN_2015 = {
    "citation": "M. Widmann et al., Nature Materials 14, 164-168 (2015)",
    "doi": "10.1038/nmat4145",
    "arxiv": "https://arxiv.org/abs/1407.0180",
    "system": "room-temperature SINGLE V2 silicon vacancies (V_Si) in 4H-SiC",
    "measured": (
        "T1 = 500 us; the Hahn-echo trace is too modulated for a conclusive T2; "
        "a revival near 160 us is only a LOWER BOUND; ~1 ms is only an "
        "UPPER-LIMIT estimate derived from T1"
    ),
    "used_here_for": (
        "exposed as a SEPARATE bounds-only reference for single centres; NOT an "
        "ensemble curve point and NOT a measured T2"
    ),
}

# Widmann single-V2 reference numbers (bounds only -- never a T2 fit input).
WIDMANN_T1_US = 500.0
WIDMANN_REVIVAL_LOWER_BOUND_US = 160.0
WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US = 1000.0

# Carter ensemble V2 anchor numbers (documentation constants).
CARTER_FIELD_REF_MT = 68.0
CARTER_T2_AT_REF_US = 80.0
CARTER_T2_LOW_FIELD_UPPER_BOUND_US = 10.0

# Nuclear gyromagnetic ratios gamma / 2 pi (MHz/T, signed) and natural
# abundances of the two spin-1/2 lattice nuclei in SiC. Standard tabulated
# values; 29Si has a negative gyromagnetic ratio.
NUCLEAR_GYROMAGNETIC_MHZ_PER_T = {"29Si": -8.465, "13C": 10.7084}
NUCLEAR_NATURAL_ABUNDANCE = {"29Si": 0.0467, "13C": 0.0107}


def larmor_frequency_mhz(field_mt, nucleus: str = "29Si"):
    """Signed nuclear Larmor frequency ``gamma/2pi * B`` in MHz (field in mT)."""
    if nucleus not in NUCLEAR_GYROMAGNETIC_MHZ_PER_T:
        raise ValueError(f"unknown nucleus {nucleus!r}")
    field = np.asarray(field_mt, dtype=float)
    if np.any(field < 0.0):
        raise ValueError("field_mt must be >= 0")
    return NUCLEAR_GYROMAGNETIC_MHZ_PER_T[nucleus] * field * 1e-3


# --------------------------------------------------------------------------
# Model parameters
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class FieldT2Scenario:
    """Illustrative, UNFITTED field dependence of T2 for an ensemble of V2 centres.

    The two endpoints are the only inputs. The shape is a straight
    interpolation between them and is **not** derived from, or fitted to,
    Carter's data. Values are clamped (no extrapolation beyond the reference
    field), consistent with the "do not extrapolate beyond measured
    temperatures/fields" rule.

    Parameters
    ----------
    field_ref_mt : float
        Reference (highest measured) field in mT. Default 68.0 (Carter).
    t2_at_ref_us : float
        Illustrative T2 at ``field_ref_mt`` in microseconds. Default 80.0,
        matching the *approximately 80 us at 68 mT* Carter statement.
    t2_at_low_field_us : float
        Illustrative T2 extrapolated to zero field, in microseconds. Default
        8.0, chosen **below** the Carter "<10 us at low fields" bound. This is
        a scenario choice, NOT a measurement.
    """

    field_ref_mt: float = CARTER_FIELD_REF_MT
    t2_at_ref_us: float = CARTER_T2_AT_REF_US
    t2_at_low_field_us: float = 8.0

    def __post_init__(self) -> None:
        if self.field_ref_mt <= 0.0:
            raise ValueError("field_ref_mt must be > 0")
        if self.t2_at_ref_us <= 0.0:
            raise ValueError("t2_at_ref_us must be > 0")
        if self.t2_at_low_field_us <= 0.0:
            raise ValueError("t2_at_low_field_us must be > 0")

    def t2_us(self, field_mt):
        """Illustrative T2 (microseconds) at ``field_mt`` (mT), clamped."""
        field = np.asarray(field_mt, dtype=float)
        if np.any(field < 0.0):
            raise ValueError("field_mt must be >= 0")
        frac = np.clip(field / self.field_ref_mt, 0.0, 1.0)
        return self.t2_at_low_field_us + (
            self.t2_at_ref_us - self.t2_at_low_field_us
        ) * frac


@dataclass(frozen=True)
class NuclearSpinModulation:
    """Bounded phenomenological nuclear-spin echo modulation.

    ``M(tau) = 1 - amplitude * [1/2 - 1/2 cos(2 pi f tau) * D(tau)]``

    Undamped, this is ``1 - amplitude * sin(pi f tau)**2``. Damped, the
    oscillation decays and ``M`` relaxes to ``1 - amplitude / 2``.

    Parameters
    ----------
    amplitude : float
        Modulation depth ``A`` in ``[0, 1]``. Bounded so that
        ``M in [1 - A, 1] subset [0, 1]``. Default 0.0 (no modulation).
        **Uncalibrated** -- not tied to any measured modulation parameter.
    frequency_mhz : float
        Modulation frequency ``f`` (MHz), ``>= 0``, against the inter-pulse
        delay ``tau``. Default 0.5 MHz, an arbitrary illustrative value. Use
        :meth:`larmor_tracking` to tie ``f`` to the applied field instead.
    damping_us : float or None
        Optional exponential damping time ``tau_mod`` (microseconds) of the
        oscillatory part. ``None`` (default) means no damping.
    """

    amplitude: float = 0.0
    frequency_mhz: float = 0.5
    damping_us: Optional[float] = None

    def __post_init__(self) -> None:
        if not (0.0 <= self.amplitude <= 1.0):
            raise ValueError("amplitude must lie in [0, 1]")
        if self.frequency_mhz < 0.0:
            raise ValueError("frequency_mhz must be >= 0")
        if self.damping_us is not None and self.damping_us <= 0.0:
            raise ValueError("damping_us must be > 0 when provided")

    @classmethod
    def larmor_tracking(
        cls,
        field_mt: float,
        nucleus: str = "29Si",
        amplitude: float = 0.0,
        damping_us: Optional[float] = None,
    ) -> "NuclearSpinModulation":
        """Modulation at the nuclear Larmor frequency for ``field_mt``.

        ``f = |gamma/2pi| * B``: 0.576 MHz for 29Si at 68 mT, and zero (no
        modulation) at zero field. ``amplitude`` stays illustrative.
        """
        f = float(abs(larmor_frequency_mhz(field_mt, nucleus)))
        return cls(amplitude=amplitude, frequency_mhz=f, damping_us=damping_us)

    def values(self, tau_us):
        """Return modulation factor ``M`` at inter-pulse delays ``tau_us``."""
        tau = np.asarray(tau_us, dtype=float)
        if np.any(tau < 0.0):
            raise ValueError("tau_us must be >= 0")
        oscillation = np.cos(2.0 * np.pi * self.frequency_mhz * tau)
        if self.damping_us is not None:
            oscillation = oscillation * np.exp(-tau / self.damping_us)
        return 1.0 - self.amplitude * (0.5 - 0.5 * oscillation)


@dataclass(frozen=True)
class CarterSite:
    """One lattice site for :func:`carter_eseem`.

    Parameters
    ----------
    nucleus : str
        ``"29Si"`` or ``"13C"``.
    a_mhz : float
        Secular hyperfine coupling ``A`` (MHz, signed, in the same sign
        convention as the Larmor frequency).
    a_prime_mhz : float
        Pseudo-secular hyperfine coupling ``A'`` (MHz). With ``A' = 0`` the
        site produces no modulation.
    """

    nucleus: str
    a_mhz: float
    a_prime_mhz: float

    def __post_init__(self) -> None:
        if self.nucleus not in NUCLEAR_GYROMAGNETIC_MHZ_PER_T:
            raise ValueError(f"unknown nucleus {self.nucleus!r}")


def carter_eseem(tau_us, field_mt, sites, *, abundance_weighted: bool = True,
                 manifolds=(0.5, 1.5)):
    """Two-pulse ESEEM factor of Carter et al. (2015) for given sites.

    For each site, with electron manifolds ``j`` (default ``1/2`` and ``3/2``,
    the V2 transition Carter drove)::

        omega_j = 2 pi * sqrt((nu_I + j A)**2 + (j A')**2)
        K(tau)  = 1 - 2 sin(theta)**2 sin(omega_a tau / 2)**2 sin(omega_b tau / 2)**2

    where ``sin(theta) = nu_I A' |j_b - j_a| / (nu_a nu_b)`` is the angle
    between the nuclear quantization axes in the two manifolds. For
    ``(1/2, 3/2)`` this is Carter's ``2 omega_I^2 A'^2 / (omega_3/2^2
    omega_1/2^2)`` prefactor. The result is checked in the tests against an
    exact two-level propagator.

    With ``abundance_weighted=True`` each site is occupied independently with
    its nucleus's natural abundance ``p``, and the configuration average is
    ``prod_sites [(1 - p) + p K]`` (exact for independent occupation). With
    ``False`` every listed site is taken as occupied and the result is
    ``prod_sites K``.

    ``tau_us`` is the inter-pulse delay. Returns values in ``[-1, 1]``; at
    zero field, or with every ``A' = 0``, the result is exactly 1.
    """
    tau = np.asarray(tau_us, dtype=float)
    if np.any(tau < 0.0):
        raise ValueError("tau_us must be >= 0")
    field = float(field_mt)
    ja, jb = (float(m) for m in manifolds)
    out = np.ones_like(tau)
    for site in sites:
        nu_i = float(larmor_frequency_mhz(field, site.nucleus))
        nu_a = np.hypot(nu_i + ja * site.a_mhz, ja * site.a_prime_mhz)
        nu_b = np.hypot(nu_i + jb * site.a_mhz, jb * site.a_prime_mhz)
        if nu_a == 0.0 or nu_b == 0.0:
            continue
        sin_theta = nu_i * site.a_prime_mhz * (jb - ja) / (nu_a * nu_b)
        k_site = 1.0 - 2.0 * sin_theta**2 * (
            np.sin(np.pi * nu_a * tau) ** 2 * np.sin(np.pi * nu_b * tau) ** 2
        )
        if abundance_weighted:
            p = NUCLEAR_NATURAL_ABUNDANCE[site.nucleus]
            k_site = (1.0 - p) + p * k_site
        out = out * k_site
    return out


# --------------------------------------------------------------------------
# Core functions
# --------------------------------------------------------------------------
def coherence_envelope(tau_us, t2_us, stretch: float = 1.0):
    """Bounded coherence envelope ``exp(-(tau / T2)**stretch)``.

    ``stretch = 1`` is the pure exponential limit. Returns values in ``(0, 1]``
    with ``envelope(0) = 1``.
    """
    tau = np.asarray(tau_us, dtype=float)
    if np.any(tau < 0.0):
        raise ValueError("tau_us must be >= 0")
    if np.any(np.asarray(t2_us, dtype=float) <= 0.0):
        raise ValueError("t2_us must be > 0")
    if stretch <= 0.0:
        raise ValueError("stretch must be > 0")
    return np.exp(-(tau / np.asarray(t2_us, dtype=float)) ** stretch)


def modulation_values(tau_us, modulation: NuclearSpinModulation):
    """Convenience wrapper around ``NuclearSpinModulation.values``."""
    return modulation.values(tau_us)


def simulate(
    tau_us,
    field_mt,
    *,
    scenario: Optional[FieldT2Scenario] = None,
    modulation: Optional[NuclearSpinModulation] = None,
    stretch: float = 1.0,
    grid: bool = False,
):
    """Compute envelope, modulation and echo.

    ``tau_us`` is the inter-pulse delay. ``field_mt`` may be a scalar, an
    array of the same shape as ``tau_us`` (values are paired element by
    element), or, with ``grid=True``, a 1-D array of fields of any length:
    the outputs then have shape ``(len(field_mt), len(tau_us))``.

    Returns a dict with keys ``t2_us``, ``envelope``, ``modulation`` and
    ``echo``. ``echo = envelope * modulation`` and lies in ``[0, 1]``.
    """
    scenario = scenario or FieldT2Scenario()
    modulation = modulation or NuclearSpinModulation()
    tau = np.asarray(tau_us, dtype=float)
    field = np.asarray(field_mt, dtype=float)
    if grid:
        field = np.atleast_1d(field)
        if field.ndim != 1 or tau.ndim != 1:
            raise ValueError("grid=True needs 1-D tau_us and field_mt")
        t2 = scenario.t2_us(field)[:, None]
        tau_b = tau[None, :]
    else:
        if field.ndim > 0 and field.shape != tau.shape:
            raise ValueError(
                "field_mt must be a scalar or match the shape of tau_us; "
                "pass grid=True to evaluate every field on the full tau grid"
            )
        t2 = scenario.t2_us(field)
        tau_b = tau
    envelope = coherence_envelope(tau_b, t2, stretch=stretch)
    mod = modulation.values(tau_b)
    if grid:
        mod = np.broadcast_to(mod, envelope.shape)
        t2 = t2[:, 0]
    return {
        "t2_us": t2,
        "envelope": envelope,
        "modulation": mod,
        "echo": envelope * mod,
    }


def widmann_reference() -> dict:
    """Return the Widmann single-V2 reference strictly as BOUNDS.

    Widmann et al. measured single V2 centres; the curves here describe a V2
    ensemble. This reference is kept separate from the curve path and must
    never be consumed as a T2 fit input or reported as a measured T2.
    """
    return {
        "system": "single V2 silicon vacancies at room temperature (Widmann 2015)",
        "t1_us": WIDMANN_T1_US,
        "coherence_revival_lower_bound_us": WIDMANN_REVIVAL_LOWER_BOUND_US,
        "t1_derived_upper_limit_estimate_us": WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US,
        "t2_measured": False,
        "conclusive_t2": None,
        "note": (
            "echo trace too modulated for a conclusive T2; ~1 ms is an "
            "upper-limit estimate from T1, NOT a measured T2"
        ),
        "not_for_vsi_fit": True,
    }

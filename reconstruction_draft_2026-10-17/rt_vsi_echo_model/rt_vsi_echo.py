"""rt_vsi_echo.py -- bounded, *illustrative* room-temperature V_Si echo-envelope model.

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

Physics kept explicit
=====================
The echo coherence envelope is the product of two bounded factors::

    E(tau; B) = exp( -(tau / T2_scen(B))**stretch )   x   M(tau)

    M(tau)    = 1 - A * sin(pi * f * tau)**2 * D(tau)
    D(tau)    = 1                                  if no damping
              = exp(-tau / tau_mod)                if damping given

with
    0 <= A <= 1            (modulation amplitude, bounded)
    f >= 0                 (modulation frequency, MHz)
    T2_scen(B) > 0         (illustrative field-dependent T2, microseconds)
    stretch > 0            (stretch exponent; stretch = 1 is the pure
                            exponential limit)
    tau_mod > 0            (optional modulation damping time, microseconds)

Result is bounded: 0 <= E <= 1 with E(0) = 1, because
``exp(...) in (0, 1]`` and ``M in [1 - A, 1] subset [0, 1]``.

Separation of systems (IMPORTANT)
================================
* Carter et al. measure a room-temperature **ensemble V_Si** echo T2 that is
  field dependent (below 10 us at low field, ~80 us at 68 mT) with
  nuclear-spin-attributed modulation. That statement is the *anchor* this
  scenario is shaped around -- but the curve here is **not** a fit to it.
* Widmann et al. measure a room-temperature **single V2** (divacancy):
  T1 = 500 us, an echo trace too modulated for a conclusive T2, a revival
  near 160 us that is a **lower bound**, and ~1 ms that is an **upper-limit
  estimate from T1**. These are exposed via :func:`widmann_reference` and are
  **never** used as V_Si curve points or as a "measured T2".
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
    "system": "room-temperature ENSEMBLE Si-vacancy (V_Si / VSi) in 4H-SiC",
    "measured": (
        "spin-echo T2 below 10 us at low field, rising to ~80 us at 68 mT over a "
        "field sweep; the echo envelope is modulated and the modulation is "
        "attributed to nuclear spins and described by a model"
    ),
    "used_here_for": "shape anchor only (field-dependent T2 endpoints + modulation)",
}

WIDMANN_2015 = {
    "citation": "M. Widmann et al., Nature Materials 14, 164-168 (2015)",
    "doi": "10.1038/nmat4145",
    "arxiv": "https://arxiv.org/abs/1407.0180",
    "system": "room-temperature SINGLE V2 (divacancy) in 4H-SiC",
    "measured": (
        "T1 = 500 us; the Hahn-echo trace is too modulated for a conclusive T2; "
        "a revival near 160 us is only a LOWER BOUND; ~1 ms is only an "
        "UPPER-LIMIT estimate derived from T1"
    ),
    "used_here_for": (
        "exposed as a SEPARATE bounds-only reference; NOT a V_Si fit point and "
        "NOT a measured T2"
    ),
}

# Widmann single-V2 reference numbers (bounds only -- never a T2 fit input).
WIDMANN_T1_US = 500.0
WIDMANN_REVIVAL_LOWER_BOUND_US = 160.0
WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US = 1000.0

# Carter ensemble V_Si anchor numbers (documentation constants).
CARTER_FIELD_REF_MT = 68.0
CARTER_T2_AT_REF_US = 80.0
CARTER_T2_LOW_FIELD_UPPER_BOUND_US = 10.0


# --------------------------------------------------------------------------
# Model parameters
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class FieldT2Scenario:
    """Illustrative, UNFITTED field dependence of T2 for ensemble V_Si.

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

    ``M(tau) = 1 - amplitude * sin(pi * frequency_mhz * tau)**2 * D(tau)``

    Parameters
    ----------
    amplitude : float
        Modulation depth ``A`` in ``[0, 1]``. Bounded so that
        ``M in [1 - A, 1] subset [0, 1]``. Default 0.0 (no modulation).
        **Uncalibrated** -- not tied to any measured modulation parameter.
    frequency_mhz : float
        Modulation frequency ``f`` (MHz), ``>= 0``. Default 0.5 MHz, an
        arbitrary illustrative value. In reality the modulation would be set
        by hyperfine-coupled nuclear-spin transitions (e.g. the 29Si / 13C
        Larmor-hyperfine scale at the applied field); no such value is
        calibrated here.
    damping_us : float or None
        Optional exponential damping time ``tau_mod`` (microseconds) applied
        to the oscillatory term. ``None`` (default) means no damping and the
        modulation persists as a pure bounded sinusoid.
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

    def values(self, tau_us):
        """Return modulation factor ``M`` at times ``tau_us``."""
        tau = np.asarray(tau_us, dtype=float)
        if np.any(tau < 0.0):
            raise ValueError("tau_us must be >= 0")
        oscillator = np.sin(np.pi * self.frequency_mhz * tau) ** 2
        if self.damping_us is not None:
            oscillator = oscillator * np.exp(-tau / self.damping_us)
        return 1.0 - self.amplitude * oscillator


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
):
    """Compute envelope, modulation and echo for the given grid.

    Returns a dict with keys ``t2_us``, ``envelope``, ``modulation`` and
    ``echo``. ``echo = envelope * modulation`` and is guaranteed to lie in
    ``[0, 1]``.
    """
    scenario = scenario or FieldT2Scenario()
    modulation = modulation or NuclearSpinModulation()
    t2 = scenario.t2_us(field_mt)
    envelope = coherence_envelope(tau_us, t2, stretch=stretch)
    mod = modulation.values(tau_us)
    return {
        "t2_us": t2,
        "envelope": envelope,
        "modulation": mod,
        "echo": envelope * mod,
    }


def widmann_reference() -> dict:
    """Return the Widmann single-V2 reference strictly as BOUNDS.

    This is deliberately separate from the V_Si curve path. It must never be
    consumed as a T2 fit input or reported as a measured T2.
    """
    return {
        "system": "single V2 at room temperature (Widmann 2015)",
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

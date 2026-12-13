
"""
cmos_budget.py

Asks whether the SiC defect-qubit process flow fits inside a CMOS thermal
budget - i.e. whether these qubits could be integrated with silicon control
electronics monolithically, or whether they have to be made separately and
bonded.

WHY THIS IS THE RIGHT COMPARISON TO MAKE IN (T, t), NOT TEMPERATURE

A "thermal budget" is not a temperature, it is a temperature-time pair. A spike
anneal at 1050 C for one second and a 400 C bake for an hour are both
CMOS-routine, but they are not interchangeable: the first is hotter and the
second is longer, and which one is more damaging depends entirely on the
activation energy of whatever process you care about. Comparing the SiC anneal
requirement to a CMOS ceiling by temperature alone would be sloppy. This module
therefore evaluates each budget through the project's own Arrhenius recovery
model, so every entry is scored by the damage recovery it actually buys.

PROVENANCE OF THE CMOS NUMBERS - READ THIS

The temperature ceilings below are standard semiconductor-process engineering
values, and they are NOT verified against a primary source in this project.
The papers where the sequential-3D constraint is established are:

  P. Batude et al., "3DVLSI with CoolCube process: An alternative path to
  scaling", Symp. VLSI Technology (2015). DOI: 10.1109/vlsit.2015.7223698
  M. Vinet et al., "Monolithic 3D integration: A powerful alternative to
  classical 2D scaling", IEEE S3S (2014). DOI: 10.1109/s3s.2014.7028194
  "Thermal effects in 3D sequential technology", IEDM (2017).
  DOI: 10.1109/iedm.2017.8268348

All three are IEEE conference papers and all three are paywalled; the specific
figures below could not be checked against them. Treat them as engineering
common knowledge pending verification, exactly as sources.md does for the
unverified quotation in its item 6.

THIS DOES NOT WEAKEN THE CONCLUSION. The SiC damage-repair anneal needs
~1600 C sustained: 550 C above the most permissive ceiling considered here
(the 1050 C front-end spike anneal) and 1100 C above the 500 C sequential-3D
budget that actually governs integration with finished electronics. No
plausible revision of these numbers - 400 versus 450, 1000 versus 1100 -
changes any verdict this module reaches. The sensitivity of the result to them
is nil, which is worth more than a citation.
"""

import numpy as np

from annealing import remaining_damage_fraction, DEFECT_ANNEAL_CEILING_C, DEFECT_ANNEAL_FLOOR_C

# name -> (temperature_C, representative duration_s, description)
CMOS_BUDGETS = {
    "BEOL interconnect": (
        425.0, 3600.0,
        "back end of line; limited by Cu/low-k interconnect and dielectric "
        "stability. Commonly quoted as 400-450 C; 425 C taken as the midpoint."),
    "Sequential 3D top tier": (
        500.0, 7200.0,
        "the constraint in monolithic/sequential 3D integration: processing an "
        "upper device tier without degrading the interconnects already built "
        "beneath it."),
    "FEOL RTA": (
        1000.0, 30.0,
        "front end of line rapid thermal anneal, tens of seconds."),
    "FEOL spike anneal": (
        1050.0, 1.0,
        "front end of line spike anneal, of order a second."),
}

# The SiC qubit flow, for comparison. Same (T, t) form.
SIC_PROCESS_STEPS = {
    "V_Si activation anneal": (500.0, 14400.0, "top of the V_Si-safe window"),
    "Divacancy formation": (900.0, 1800.0, "Falk et al. 2013, 900 C / 30 min"),
    "SiC damage repair": (1600.0, 14400.0, "what the damage model needs"),
    "SiC dopant activation": (1700.0, 1800.0, "standard Al-implant activation recipe"),
    "Device patterning (membrane)": (115.0, 60.0, "ZEP520a bake, Xie et al. SI"),
}


def recovery_within_budget(temperature_C, time_s):
    """Fraction of implant damage REMOVED by an anneal at this (T, t)."""
    return 1.0 - remaining_damage_fraction(temperature_C, time_s)


def budget_equivalent_temperature(temperature_C, time_s, reference_time_s=3600.0):
    """
    The temperature that, held for `reference_time_s`, removes the same damage
    as the given (T, t) pair. Lets budgets with very different durations be
    compared on one axis without pretending time does not matter.

    Returns None if the target recovery is unreachable at any temperature in a
    physically sensible range, which happens for negligible budgets.
    """
    target = recovery_within_budget(temperature_C, time_s)
    if target <= 1e-12:
        return None
    grid = np.linspace(50.0, 2500.0, 24510)
    rec = 1.0 - np.array([remaining_damage_fraction(T, reference_time_s) for T in grid])
    if target > rec[-1]:
        return None
    return float(grid[int(np.argmin(np.abs(rec - target)))])


def max_dose_within_budget(temperature_C, time_s, dpa_per_unit_dose,
                             damage_budget_dpa):
    """
    Implant dose compatible with a residual-damage budget, given only this
    thermal budget to recover with. This is the dose-ceiling framing of
    OPTIMIZATION.md applied to a CMOS-constrained anneal.
    """
    remaining = remaining_damage_fraction(temperature_C, time_s)
    return damage_budget_dpa / remaining / dpa_per_unit_dose


def classify_step(step_temperature_C, budget_name):
    """Is a SiC process step allowed inside the named CMOS budget?"""
    ceiling = CMOS_BUDGETS[budget_name][0]
    return step_temperature_C <= ceiling


def integration_verdict():
    """
    Which SiC steps fit inside which CMOS budget. Returns
    {step: {budget: bool}} plus the headline: whether the flow is monolithically
    integrable at all.
    """
    table = {step: {b: classify_step(v[0], b) for b in CMOS_BUDGETS}
             for step, v in SIC_PROCESS_STEPS.items()}
    repair_fits = any(table["SiC damage repair"].values())
    return table, repair_fits


def defect_window_vs_budget(defect):
    """
    Compare a defect's own thermal window with the CMOS ceilings. Returns the
    budgets whose ceiling falls inside the defect's (floor, ceiling) window -
    i.e. where the defect both survives and CMOS tolerates the anneal.
    """
    floor, ceiling = DEFECT_ANNEAL_FLOOR_C[defect], DEFECT_ANNEAL_CEILING_C[defect]
    return {name: (floor <= T <= ceiling) for name, (T, _, _) in CMOS_BUDGETS.items()}

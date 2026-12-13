
"""
lithographic_placement.py

Could semiconductor-fab lithography place V_Si defects to the ~22 nm the
photonic architecture needs (run_laser_analysis.py)?

FIRST, THE NUMBER THAT DOES NOT MATTER. Process-node names ("22 nm", "7 nm")
stopped describing any physical feature long ago; a "7 nm" process has a gate
pitch near 60 nm and a metal pitch near 40 nm. The 22 nm in this project is a
PLACEMENT TOLERANCE relative to a cavity, which is a different quantity. What a
leading-edge fab offers that matters here is (i) small apertures and (ii)
layer-to-layer ALIGNMENT: EUV scanners reach 1.1-2 nm matched-machine overlay
(ASML specifications).

SECOND, WHAT LITHOGRAPHY CANNOT DO. It does not make defects. It defines WHERE
ions may enter; the defect still comes from implantation through the opening,
which brings back three things:
  1. lateral straggle, which grows with implant depth
  2. Poisson statistics in the number of defects per opening
  3. implantation damage, now at few-ion doses rather than device doses

The budget below combines these. The measured reference point is Babin et al.
(Nat. Mater. 21, 67, 2022; DOI 10.1038/s41563-021-01148-3), who did exactly
this with electron-beam lithography: 6 keV He+ at 1e11 cm^-2 through 100 nm
holes in a 200 nm PMMA mask, 600 C / 30 min anneal. They measured a Poisson
mean of 0.67 +/- 0.06 V2 per spot, an 8.5 +/- 0.8% conversion yield per ion,
a lateral spread of 54 nm (one standard deviation) "mainly determined by the
implantation mask hole size", and a V2 depth of 30-40 nm (their Sentaurus
simulation).
"""

import numpy as np

# ---------------------------------------------------------------------------
# Measured / specified constants
# ---------------------------------------------------------------------------
BABIN_HOLE_DIAMETER_NM = 100.0
BABIN_LATERAL_SIGMA_NM = 54.0
BABIN_DEPTH_NM = 35.0                  # midpoint of their simulated 30-40 nm
BABIN_MEAN_PER_SPOT = 0.67
BABIN_CONVERSION_PER_ION = 0.085
BABIN_ANNEAL = (600.0, 1800.0)         # C, s  - V2 SURVIVES this (see note below)

EUV_OVERLAY_NM = 1.5
# ASML: NXE:3400B 2 nm, NXE:3400C 1.5 nm, NXE:3800E < 1.1 nm matched-machine
# overlay. Treated as a per-axis sigma, which is conservative.

# ---------------------------------------------------------------------------
# Assumptions
# ---------------------------------------------------------------------------
LATERAL_STRAGGLE_PER_DEPTH = 0.35
# Lateral straggle as a fraction of implant depth. Same 0.35 ratio the project
# uses for longitudinal straggle - an ASSUMPTION, not computed; bracketed
# 0.25-0.50 in the analysis. Light-ion lateral straggle is not modelled from
# first principles here, and the stopping model itself overestimates the depth
# of 6 keV He by ~1.5-2x against Babin's simulation, so the budget is written
# in terms of TARGET DEPTH rather than implant energy.

# NOTE ON THE V_Si THERMAL CEILING. The project caps V_Si at 500 C, following
# Kasper et al. Babin et al. anneal their implanted V2 at 600 C for 30 min and
# the defects survive. The 500 C ceiling is therefore conservative - a lower
# bound, like the divacancy ceiling - not a destruction temperature.


def aperture_sigma_nm(diameter_nm):
    """Per-axis sigma of positions uniformly filling a circular opening: d / 4."""
    return np.asarray(diameter_nm, float) / 4.0


def placement_sigma_nm(diameter_nm, depth_nm, overlay_nm=EUV_OVERLAY_NM,
                       straggle_per_depth=LATERAL_STRAGGLE_PER_DEPTH):
    """
    Per-axis lateral placement sigma for implantation through a lithographic
    opening aligned to the cavity:
        sigma^2 = (d/4)^2 + (k z)^2 + overlay^2
    If the opening is written in the SAME exposure as the cavity holes
    (self-aligned), overlay -> ~0 and only pattern-placement error remains.
    """
    return np.sqrt(aperture_sigma_nm(diameter_nm) ** 2
                   + (straggle_per_depth * np.asarray(depth_nm, float)) ** 2
                   + overlay_nm ** 2)


def max_depth_for_target(target_sigma_nm, diameter_nm, overlay_nm=EUV_OVERLAY_NM,
                         straggle_per_depth=LATERAL_STRAGGLE_PER_DEPTH):
    """Deepest implant that still meets a lateral placement target (None if impossible)."""
    rem = target_sigma_nm ** 2 - aperture_sigma_nm(diameter_nm) ** 2 - overlay_nm ** 2
    return None if rem <= 0 else float(np.sqrt(rem) / straggle_per_depth)

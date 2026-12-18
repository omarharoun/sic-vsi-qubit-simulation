"""Stand-in for the lost sic_takeover/qec_reference.py, used only by notebook 15.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Provides BASE (where notebook 15
writes its outputs) and re-exports stim.
"""
from pathlib import Path

import stim  # noqa: F401

BASE = Path(__file__).resolve().parent.parent / "results" / "notebook15"
(BASE / "outputs").mkdir(parents=True, exist_ok=True)

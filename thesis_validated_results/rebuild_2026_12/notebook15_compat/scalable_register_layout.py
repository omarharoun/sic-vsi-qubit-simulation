"""Stand-in for the lost sic_takeover/scalable_register_layout.py (notebook 15).

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Returns the saved register from
../../data/scalable_register_layout.json.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from register import register_layout  # noqa: E402,F401

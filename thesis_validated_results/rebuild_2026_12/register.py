"""Register layout for the December 2026 rebuild.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. The original layout module
(scalable_register_layout.py) is lost, but its output is saved in
../data/scalable_register_layout.json: every cell, its role (data, syndrome or
flag), the checks with their data qubits in gate order, logical operators and
transversal pairs. This module only reads that file, so the rebuilt compiler
uses exactly the original register.
"""
import json
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


@lru_cache(maxsize=None)
def register_layout(d):
    layouts = json.loads((DATA / "scalable_register_layout.json").read_text())["layouts"]
    for layout in layouts:
        if layout["distance"] == d:
            return layout
    raise ValueError(f"no saved layout for distance {d}")

"""Reconstructed logical-level layout: two rotated surface-code patches.

RECONSTRUCTION, December 2026. The original `scalable_register_layout.py` from the
research workspace is not in this repository. This module rebuilds only the
logical structure that notebooks 12, 15 and 16 rely on (data qubits, stabilizer
checks, logical operators, transversal pairings, code orientation). It has no
cells, nuclear/electron roles, flag qubits, optical links or timing, so physical
counts such as remote CNOTs after compilation, cell numbers and optical pairs
cannot be reproduced from it.

Orientation 0: X-type weight-2 checks on the top and bottom boundaries.
Orientation 1: the image under transversal Hadamard (X and Z checks swapped).
"""
from dataclasses import dataclass, field


@dataclass
class Patch:
    distance: int
    offset: int
    orientation: int = 0
    data: list = field(init=False)
    checks: list = field(init=False)
    logical_x: list = field(init=False)
    logical_z: list = field(init=False)

    def __post_init__(self):
        d, off = self.distance, self.offset
        self.data = [off + r * d + c for r in range(d) for c in range(d)]
        checks = []
        for r in range(-1, d):
            for c in range(-1, d):
                qs = [off + rr * d + cc for rr in (r, r + 1) for cc in (c, c + 1)
                      if 0 <= rr < d and 0 <= cc < d]
                kind = "X" if (r + c) % 2 == 0 else "Z"
                if len(qs) == 4:
                    checks.append(dict(axis=kind, data=qs))
                elif len(qs) == 2:
                    top_or_bottom = r in (-1, d - 1)
                    if (kind == "X" and top_or_bottom) or (kind == "Z" and not top_or_bottom):
                        checks.append(dict(axis=kind, data=qs))
        col0 = [off + r * d for r in range(d)]
        row0 = [off + c for c in range(d)]
        lx, lz = col0, row0
        if self.orientation:
            swap = {"X": "Z", "Z": "X"}
            checks = [dict(axis=swap[c["axis"]], data=c["data"]) for c in checks]
            lx, lz = lz, lx
        self.checks, self.logical_x, self.logical_z = checks, lx, lz

    def grid(self, q):
        q -= self.offset
        return divmod(q, self.distance)


def transversal_pairs(control: Patch, target: Patch):
    """Qubit pairing for a transversal CNOT.

    Aligned patches pair (r, c) with (r, c). If the orientations differ, the target
    code is the control code rotated by 90 degrees (for odd d this swaps the bulk
    checkerboard and the boundary types), so (r, c) pairs with (c, d - 1 - r).
    """
    d = control.distance
    pairs = []
    for q in control.data:
        r, c = control.grid(q)
        rr, cc = (r, c) if control.orientation == target.orientation else (c, d - 1 - r)
        pairs.append((q, target.offset + rr * d + cc))
    return pairs


def register_layout(d, orientations=(0, 0)):
    a = Patch(d, 0, orientations[0])
    b = Patch(d, d * d, orientations[1])
    return dict(distance=d, qubits=2 * d * d, patches=(a, b), transversal_pairs=transversal_pairs(a, b))

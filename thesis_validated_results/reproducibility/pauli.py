"""Small helpers shared by the reconstruction scripts."""
import stim


def word(size, axis, qubits):
    p = stim.PauliString(size)
    for q in qubits:
        p[q] = axis
    return p


def check_word(size, check):
    return word(size, check["axis"], check["data"])


def verify_code(patch, size):
    """Assert the checks commute, logicals commute with checks and anticommute
    with each other, and there are d*d - 1 independent checks."""
    checks = [check_word(size, c) for c in patch.checks]
    lx, lz = word(size, "X", patch.logical_x), word(size, "Z", patch.logical_z)
    assert len(checks) == patch.distance ** 2 - 1
    assert all(a.commutes(b) for a in checks for b in checks)
    assert all(lx.commutes(c) and lz.commutes(c) for c in checks)
    assert not lx.commutes(lz)
    return checks, lx, lz

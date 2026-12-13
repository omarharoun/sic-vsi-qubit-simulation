"""
axial_sites.py -- crystallographic enumeration of nuclear sites on the C3 axis of a k-site
silicon vacancy (V2) in 4H-SiC. Class INF (ideal lattice, no relaxation, no hyperfine).

Purpose: establish how many axial lattice sites exist. The source-measured status is separate:
K25 (arXiv:2512.20281v1) Table I lists exactly ONE on-axis spin, Si1 at z = +5.04 A
(A|| = -4811.8 kHz); the K25 reconstruction covers only the y < 0.2 nm half-space.

Conventions: a = 3.073 A, c = 10.053 A, ABCB stacking, C displaced +u*c (u = 3/16) above each Si.
The +/- labels therefore follow this polarity convention. K25's z-sign is not tied to it in the
text read. Site symmetry of V2 is C3v (no horizontal mirror), so sites at +z and -z are NOT
symmetry-equivalent.

Run: python axial_sites.py
"""
import numpy as np

A_LAT, C_LAT, U = 3.0730, 10.053, 3.0 / 16.0
A1 = np.array([A_LAT, 0, 0])
A2 = np.array([-A_LAT / 2, A_LAT * np.sqrt(3) / 2, 0])
A3 = np.array([0, 0, C_LAT])
COLUMNS = {"A": (0, 0), "B": (1 / 3, 2 / 3), "C": (2 / 3, 1 / 3)}
STACK = [("A", 0.00), ("B", 0.25), ("C", 0.50), ("B", 0.75)]     # 4H: ABCB


def site_type(i):
    """h if both neighbouring layers are identical, k otherwise."""
    prev, nxt = STACK[i - 1][0], STACK[(i + 1) % len(STACK)][0]
    return "h" if prev == nxt else "k"


def lattice(n=4, m=2):
    si, c = [], []
    for n1 in range(-n, n + 1):
        for n2 in range(-n, n + 1):
            for n3 in range(-m, m + 1):
                for i, (L, z) in enumerate(STACK):
                    f1, f2 = COLUMNS[L]
                    r = (n1 + f1) * A1 + (n2 + f2) * A2 + (n3 + z) * A3
                    si.append((r, site_type(i)))
                    c.append((r + np.array([0.0, 0.0, U * C_LAT]), site_type(i)))
    return si, c


def axial(sites, origin, rmax):
    out = []
    for r, lab in sites:
        d = r - origin
        if np.hypot(d[0], d[1]) < 1e-6 and 1e-6 < abs(d[2]) <= rmax:
            out.append((round(float(d[2]), 3), lab))
    return sorted(out)


if __name__ == "__main__":
    assert [site_type(i) for i in range(4)] == ["h", "k", "h", "k"]
    si, c = lattice()
    vac = COLUMNS["B"][0] * A1 + COLUMNS["B"][1] * A2 + 0.25 * A3      # k-site V_Si
    ax_si, ax_c = axial(si, vac, 12.0), axial(c, vac, 12.0)
    print("axial Si sites (dz in A, host-layer type):", ax_si)
    print("axial C sites (dz in A):", ax_c)
    n_half_c = sum(1 for dz, _ in ax_si if abs(abs(dz) - C_LAT / 2) < 1e-3)
    print(f"axial Si sites at |dz| = c/2: {n_half_c} (symmetry-inequivalent under C3v)")
    print("source-measured acceptable axial readout sites: 1 (K25 Si1); second site not characterised")

"""Ideal-circuit checks for V2_GATE_IMPLEMENTATION_AUDIT.md (no hardware content).

Qubit conventions:
- E is the electron pseudospin in one working pair; K25 uses |0> = ms -3/2 and
  |1> = ms -1/2.
- CX(c, t) is CNOT with control c and target t.
- Rx(t) = exp(-i t X / 2).

Native model (K25 SM p.13):
- DDRF gives an electron-conditional rotation, Rx(+s*pi/2) for E = |0> and
  Rx(-s*pi/2) for E = |1>, followed by an unconditional nuclear phase Rz(phi).
- The sign convention s = +-1 and phi are not reported, so both signs and
  random phi are tested.

Checks:
1. CX(E,n) = (S_E^-s x Rx(-s*pi/2)_n) Rz(-phi)_n U_DDRF.
2. CX(n,E) = (H x H) CX(E,n) (H x H).
3. Selective-MW model: U_sel = |d><d| x I + |u><u| x (-iX) on (n, E) gives
   CX(n,E) = (S_n x I) U_sel.
4. Bus using only DDRF (the native direction) plus electron gates:
   CX(A,E) CX(E,B) CX(A,E) with E = |0> equals CX(A,B) and returns E to |0>.
   Every nuclear single-qubit rotation is placed at the start or end, when
   E = |0>. Check 4b tests the exact electron-zero input isometry.
5. Single-qubit identities (baseline code): H = Ry(pi/2) Z and
   H Rx(-s*pi) = i*s*Ry(-pi/2).
6. Equatorial form of check 4: a start Z_A frame update, then three
   equatorial pi/2 rotations (Ry(pi/2)_A; Ry(-pi/2)_A and Rx(-s pi/2)_B at
   the end). This holds only if calibrated RF axes and frame propagation are
   available.
7. Sign gauge: U_pm = (diag(1, e^(±i phi))_n x I) CX(n,E) have identical
   truth tables, yet an equal mixture over the sign scales n-E coherence by
   |cos phi|.
"""
import numpy as np

I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1, -1]).astype(complex)
H = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
P0, P1 = np.diag([1, 0]).astype(complex), np.diag([0, 1]).astype(complex)
Rx = lambda t: np.cos(t / 2) * I2 - 1j * np.sin(t / 2) * X
Rz = lambda t: np.diag([np.exp(-1j * t / 2), np.exp(1j * t / 2)])
S = np.diag([1, 1j])
Spow = lambda s: S if s == 1 else S.conj().T


def kron(*ops):
    out = np.array([[1.0 + 0j]])
    for o in ops:
        out = np.kron(out, o)
    return out


def phase_dist(U, V):
    """Distance between U and V up to a global phase."""
    k = np.vdot(V.flatten(), U.flatten())
    ph = k / abs(k) if abs(k) > 1e-12 else 1.0
    return float(np.max(np.abs(U - ph * V)))


def on(op, q, n=3):
    """Single-qubit op on qubit q of an n-qubit register ordered (E, A, B)."""
    ops = [I2] * n; ops[q] = op
    return kron(*ops)


def ctrl(c, t, U, n=3, anti=False):
    """Controlled-U with control qubit c and target t."""
    a = [I2] * n; b = [I2] * n
    a[c] = P1 if anti else P0
    b[c] = P0 if anti else P1; b[t] = U
    return kron(*a) + kron(*b)


def ddrf(t, s, phi, n=3, e=0):
    """Electron-conditional rotation on nucleus t, then the nuclear phase Rz(phi)."""
    a = [I2] * n; b = [I2] * n
    a[e] = P0; a[t] = Rx(s * np.pi / 2)
    b[e] = P1; b[t] = Rx(-s * np.pi / 2)
    return on(Rz(phi), t, n) @ (kron(*a) + kron(*b))


def cx_from_ddrf(t, s, phi, n=3, e=0):
    return on(Spow(-s), e, n) @ on(Rx(-s * np.pi / 2), t, n) @ on(Rz(-phi), t, n) @ ddrf(t, s, phi, n, e)


rng = np.random.default_rng(7)
res = {}
# check 1 and 2 on two qubits (E, n)
for s in (+1, -1):
    for phi in rng.uniform(0, 2 * np.pi, 5):
        cx_en = cx_from_ddrf(1, s, phi, n=2)
        res.setdefault("1_CX(E,n)_from_DDRF", []).append(phase_dist(cx_en, ctrl(0, 1, X, n=2)))
        cx_ne = kron(H, H) @ cx_en @ kron(H, H)
        res.setdefault("2_CX(n,E)_by_H_conjugation", []).append(phase_dist(cx_ne, ctrl(1, 0, X, n=2)))
# check 3: selective MW pi pulse, ordering (n, E)
U_sel = kron(P0, I2) + kron(P1, -1j * X)
res["3_CX(n,E)_from_selective_MW"] = [phase_dist(kron(S, I2) @ U_sel, ctrl(0, 1, X, n=2))]

# check 4: bus schedule on (E, A, B), time-ordered list; right-multiply in order
for s in (+1, -1):
    phA1, phB, phA2 = rng.uniform(0, 2 * np.pi, 3)
    E, A, B = 0, 1, 2
    start = [on(H, A)]                                   # H_A while E = |0>
    core = [on(H, E), ddrf(A, s, phA1), on(Rz(-phA1), A), on(Spow(-s), E), on(H, E),   # CX(A,E), minus A rotations
            ddrf(B, s, phB), on(Rz(-phB), B), on(Spow(-s), E),                        # CX(E,B), minus B rotation
            on(H, E), ddrf(A, s, phA2), on(Rz(-phA2), A), on(Spow(-s), E), on(H, E)]  # CX(A,E), minus A rotations
    end = [on(Rx(-s * np.pi / 2) @ Rx(-s * np.pi / 2), A), on(H, A), on(Rx(-s * np.pi / 2), B)]  # deferred, E = |0>
    U = np.eye(8, dtype=complex)
    for g in start + core:
        U = g @ U
    U_core = U.copy()
    for g in end:
        U = g @ U
    target = ctrl(A, B, X)
    errs, eres = [], []
    for _ in range(20):
        psi = rng.normal(size=4) + 1j * rng.normal(size=4); psi /= np.linalg.norm(psi)
        full_in = np.kron(np.array([1, 0]), psi)          # E = |0>
        out = U @ full_in; ref = target @ full_in
        errs.append(abs(1 - abs(np.vdot(ref, out))))
        mid = (U_core @ full_in).reshape(2, 4)            # E amplitude before the deferred rotations
        eres.append(float(np.linalg.norm(mid[1])))        # weight on E = |1>
    res[f"4_bus_equals_CX(A,B)_s={s:+d}"] = errs
    res[f"4_E_weight_on_|1>_before_end_rotations_s={s:+d}"] = eres
    # exact electron-zero input isometry V0 = |0>_E x I_AB (8x4), up to one global phase
    V0 = np.kron(np.array([[1], [0]]), np.eye(4))
    res[f"4b_bus_isometry_E0_s={s:+d}"] = [phase_dist(U @ V0, target @ V0)]

    # check 6: equatorial form. Start: Z_A frame update, then Ry(pi/2)_A (H = Ry(pi/2) Z).
    # End: Ry(-pi/2)_A (= H Rx(-s pi) up to the phase i*s) and Rx(-s pi/2)_B.
    start_eq = [on(Z, A), on(np.cos(np.pi / 4) * I2 - 1j * np.sin(np.pi / 4) * np.array([[0, -1j], [1j, 0]]), A)]
    end_eq = [on(np.cos(-np.pi / 4) * I2 - 1j * np.sin(-np.pi / 4) * np.array([[0, -1j], [1j, 0]]), A),
              on(Rx(-s * np.pi / 2), B)]
    U_eq = np.eye(8, dtype=complex)
    for g in start_eq + core + end_eq:
        U_eq = g @ U_eq
    res[f"6_equatorial_bus_isometry_E0_s={s:+d}"] = [phase_dist(U_eq @ V0, target @ V0)]

# check 5: single-qubit identities (baseline code): H = Ry(pi/2) Z, and H Rx(-s pi) = i s Ry(-pi/2), exactly
Y = np.array([[0, -1j], [1j, 0]])
Ry = lambda t: np.cos(t / 2) * I2 - 1j * np.sin(t / 2) * Y
res["5_H_eq_Ry(pi/2)Z_exact"] = [float(np.max(np.abs(H - Ry(np.pi / 2) @ Z)))]
res["5_H_Rx(-s*pi)_eq_i*s*Ry(-pi/2)_exact"] = [float(np.max(np.abs(H @ Rx(-s * np.pi) - 1j * s * Ry(-np.pi / 2)))) for s in (+1, -1)]

# check 7: sign gauge. U_pm = (diag(1, e^{+-i phi})_n x I_E) CX(n,E) have identical truth tables,
# but an equal mixture over the unresolved sign scales the n-E coherence by |cos phi|.
for phi in (np.pi / 4, np.pi / 2):
    Upm = [kron(np.diag([1, np.exp(1j * sg * phi)]), I2) @ ctrl(0, 1, X, n=2) for sg in (+1, -1)]
    same_truth = float(np.max(np.abs(np.abs(Upm[0]) ** 2 - np.abs(Upm[1]) ** 2)))
    psi_in = np.kron(np.array([1, 1]) / np.sqrt(2), np.array([1, 0]))
    rho = sum(np.outer(u @ psi_in, (u @ psi_in).conj()) for u in Upm) / 2
    res[f"7_sign_gauge_phi={phi:.4f}_truth_table_diff"] = [same_truth]
    res[f"7_sign_gauge_phi={phi:.4f}_coherence_ratio_minus_|cos phi|"] = [abs(abs(rho[0, 3]) / 0.5 - abs(np.cos(phi)))]

with open("outputs/gate_synthesis_check.txt", "w") as fh:
    for k, v in res.items():
        line = f"{k}: max deviation = {max(v):.2e} over {len(v)} cases"
        print(line); fh.write(line + "\n")

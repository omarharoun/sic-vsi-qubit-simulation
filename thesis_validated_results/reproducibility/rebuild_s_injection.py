"""Notebook 15 rebuilt at the logical level: encoded S injection with an ideal |Y_L>.

The notebook's own source is kept in the notebook. It needs three modules that are
not in this repository (qec_reference, scalable_register_layout and
scalable_physical_check). This script follows the same procedure with the
reconstructed layout in layout.py, and replaces the missing physical compiler
with the logical transversal CNOT and direct ancilla readout. The trial design,
seeds, lookup decoder and pass conditions are the same as in the notebook.

Reproduces: trials, corrected failures, uncorrected parity failures, ancilla
readouts, readout-syndrome table size and the logical transversal CNOT count.
Does not reproduce: the physical compilation into nuclear/electron operations,
so it says nothing about the compiled circuit's record mapping.
"""
import json
from pathlib import Path

import stim

from layout import register_layout
from pauli import check_word, verify_code, word

DATA = Path(__file__).resolve().parent.parent / "data"


def run_distance(d):
    layout = register_layout(d)
    n = layout["qubits"]
    size, ref = n + 1, n
    a, b = layout["patches"]
    verify_code(a, size)
    verify_code(b, size)
    ax, az = word(size, "X", a.logical_x), word(size, "Z", a.logical_z)
    ay = 1j * ax * az
    bx, bz = word(size, "X", b.logical_x), word(size, "Z", b.logical_z)
    by = 1j * bx * bz
    checks = [check_word(size, c) for p in (a, b) for c in p.checks]
    stabilizers = checks + [ax * word(size, "X", [ref]), az * word(size, "Z", [ref]), by]
    prep = stim.TableauSimulator()
    prep.set_state_from_stabilizers(stabilizers)
    initial = prep.current_inverse_tableau().inverse().to_circuit()

    circuit = stim.Circuit()
    for c, t in layout["transversal_pairs"]:
        circuit.append("CX", [c, t])
    circuit.append("M", b.data)

    zchecks = [c for c in b.checks if c["axis"] == "Z"]
    positions = {q: j for j, q in enumerate(b.data)}

    def syndrome(bits):
        return tuple(sum(bits[positions[q]] for q in c["data"]) % 2 for c in zchecks)

    def parity(bits):
        return sum(bits[positions[q]] for q in b.logical_z) % 2

    table = {syndrome([0] * (d * d)): 0}
    for j in range(d * d):
        bits = [int(k == j) for k in range(d * d)]
        key, val = syndrome(bits), parity(bits)
        assert key not in table or table[key] == val
        table[key] = val

    outputs = [check_word(size, c) for c in a.checks] + [ay * word(size, "X", [ref]), az * word(size, "Z", [ref])]
    trials = raw_failures = corrected_failures = 0
    for flipped in [None] + list(range(d * d)):
        for _ in range(4):
            sim = stim.TableauSimulator(seed=982000 + 100 * d + trials)
            sim.do(initial)
            sim.do(circuit)
            bits = [int(x) for x in sim.current_measurement_record()]
            if flipped is not None:
                bits[flipped] ^= 1
            raw = parity(bits)
            corrected = raw ^ table[syndrome(bits)]
            uncorrected = sim.copy()
            if raw:
                for q in a.logical_z:
                    uncorrected.z(q)
            raw_failures += any(uncorrected.peek_observable_expectation(p) != 1 for p in outputs)
            if corrected:
                for q in a.logical_z:
                    sim.z(q)
            corrected_failures += any(sim.peek_observable_expectation(p) != 1 for p in outputs)
            trials += 1
    return dict(distance=d, trials=trials, corrected_failures=corrected_failures,
                uncorrected_parity_failures=raw_failures, transversal_CX=len(layout["transversal_pairs"]),
                ancilla_readouts=d * d, readout_syndromes=len(table))


def compare():
    """Frozen values are the stored output of notebook 15 (no data/*.json exists for it)."""
    frozen = {3: dict(trials=40, corrected_failures=0, uncorrected_parity_failures=12, remote_CX=9,
                      ancilla_readouts=9, readout_syndromes=8),
              5: dict(trials=104, corrected_failures=0, uncorrected_parity_failures=20, remote_CX=25,
                      ancilla_readouts=25, readout_syndromes=22),
              7: dict(trials=200, corrected_failures=0, uncorrected_parity_failures=28, remote_CX=49,
                      ancilla_readouts=49, readout_syndromes=44)}
    out = []
    for d in (3, 5, 7):
        got, want = run_distance(d), frozen[d]
        same = all(got[k] == want[k] for k in want if k != "remote_CX") and got["transversal_CX"] == want["remote_CX"]
        out.append(dict(distance=d, rebuilt=got, frozen=want, match=same))
    return out


if __name__ == "__main__":
    res = compare()
    print(json.dumps(res, indent=1))
    raise SystemExit(0 if all(r["match"] for r in res) else 1)

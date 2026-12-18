"""Abstract-to-physical compiler for the two-patch SiC register.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. The original physical compiler
(scalable_physical_check.py and related files in the lost sic_takeover code)
is not available. This module rebuilds it from what the notebooks, the saved
JSON and the audit files describe:

* one nuclear role per cell; every nucleus-nucleus CNOT is a remote,
  Bell-assisted CNOT between two cells (Eisert et al. 2000): Bell pair between
  the two cell electrons, local electron-nuclear CNOTs, electron readouts and
  Pauli feedforward;
* nuclear reset by measure-and-flip; nuclear measurement through the electron;
* flagged check extraction with the saved gate order; every flag is a detector;
* homogeneous operation layers, at most 16 simultaneous links, mean link waits
  (maximum of k exponential links) and marginal buffer ages;
* layer-lumped nuclear dephasing (T2 = 10 s), electron buffer dephasing
  (T2 = 1 s), depolarizing primitive noise 1e-4 after every local operation and
  on every Bell pair, readout flips 1e-4, and 1e-4 cell-local optical
  disturbance on both nuclei of every link.

Where a detail was not documented, the choice made here is listed in
README.md. Nothing was tuned to reproduce saved counts.
"""
from dataclasses import dataclass, field

import stim

from register import register_layout
from timing import DEFAULT, Params

# Slot pattern: data corner order for each check type, with the flag CNOTs after
# the first and before the last data slot. Corners: NW, NE, SW, SE.
X_ORDER = ("SE", "SW", "NE", "NW")
Z_ORDER = ("SE", "NE", "SW", "NW")
SLOTS = ("D0", "F", "D1", "D2", "F", "D3")


@dataclass
class Op:
    kind: str            # R, RX, H, CX, M, MX
    qubits: tuple
    tag: object = None   # measurement tag


@dataclass
class Program:
    ops: list = field(default_factory=list)
    detectors: list = field(default_factory=list)    # list of lists of tags
    observables: list = field(default_factory=list)  # list of lists of tags

    def add(self, kind, *qubits, tag=None):
        self.ops.append(Op(kind, tuple(qubits), tag))


def corner_slots(check, d):
    """Map each data qubit of a check to its corner, checking the saved order."""
    cells = [divmod(q % (d * d), d) for q in check["data"]]
    rows = sorted({r for r, _ in cells})
    cols = sorted({c for _, c in cells})
    if len(rows) == 2 and len(cols) == 2:
        r0, c0 = rows[0], cols[0]
    elif len(rows) == 1:          # top or bottom boundary (horizontal pair)
        r0 = rows[0] - 1 if rows[0] == 0 else rows[0]
        c0 = cols[0]
    else:                         # left or right boundary (vertical pair)
        r0 = rows[0]
        c0 = cols[0] - 1 if cols[0] == 0 else cols[0]
    names = {}
    for q, (r, c) in zip(check["data"], cells):
        names[q] = ("N" if r == r0 else "S") + ("W" if c == c0 else "E")
    order = X_ORDER if check["axis"] == "X" else Z_ORDER
    slot = {q: order.index(names[q]) for q in check["data"]}
    # the saved data order must agree with the corner order
    assert [slot[q] for q in check["data"]] == sorted(slot[q] for q in check["data"]), check
    return slot


def all_checks(layout):
    out = []
    for pi, patch in enumerate(layout["patches"]):
        for c in patch["checks"]:
            out.append((pi, c))
    return out


def extraction_round(prog, layout, label):
    d = layout["distance"]
    checks = all_checks(layout)
    for _, c in checks:
        if c["axis"] == "X":
            prog.add("RX", c["syndrome"]); prog.add("R", c["flag"])
        else:
            prog.add("R", c["syndrome"]); prog.add("RX", c["flag"])
    slots = {id(c): corner_slots(c, d) for _, c in checks}
    data_slot = 0
    for s in SLOTS:
        for _, c in checks:
            syn, flag = c["syndrome"], c["flag"]
            if s == "F":
                if c["axis"] == "X":
                    prog.add("CX", syn, flag)
                else:
                    prog.add("CX", flag, syn)
                continue
            for q, k in slots[id(c)].items():
                if k == data_slot:
                    if c["axis"] == "X":
                        prog.add("CX", syn, q)
                    else:
                        prog.add("CX", q, syn)
        if s != "F":
            data_slot += 1
    for pi, c in checks:
        prog.add("MX" if c["axis"] == "X" else "M", c["syndrome"], tag=(label, "s", pi, c["check"]))
        prog.add("M" if c["axis"] == "X" else "MX", c["flag"], tag=(label, "f", pi, c["check"]))


def memory_cnot_program(d, basis, rounds_before, rounds_after, prep_rounds=1):
    """Physical basis preparation, prep_rounds + rounds_before extraction rounds,
    transversal CNOT (patch 0 controls patch 1), rounds_after rounds, readout."""
    layout = register_layout(d)
    prog = Program()
    data = [q for p in layout["patches"] for q in p["data"]]
    for q in data:
        prog.add("R" if basis == "Z" else "RX", q)
    checks = all_checks(layout)
    labels = []
    total_before = prep_rounds + rounds_before
    for r in range(total_before):
        extraction_round(prog, layout, r)
        labels.append(r)
    for c, t in layout["transversal_pairs"]:
        prog.add("CX", c, t)
    for r in range(total_before, total_before + rounds_after):
        extraction_round(prog, layout, r)
        labels.append(r)
    for q in data:
        prog.add("M" if basis == "Z" else "MX", q, tag=("final", q))
    # detectors
    for i, r in enumerate(labels):
        for pi, c in checks:
            prog.detectors.append([(r, "f", pi, c["check"])])
            s = (r, "s", pi, c["check"])
            if i == 0:
                if c["axis"] == basis:
                    prog.detectors.append([s])
                continue
            prev = [(labels[i - 1], "s", pi, c["check"])]
            if r == total_before:  # first round after the transversal CNOT
                if pi == 0 and c["axis"] == "X":
                    prev.append((labels[i - 1], "s", 1, c["check"]))
                if pi == 1 and c["axis"] == "Z":
                    prev.append((labels[i - 1], "s", 0, c["check"]))
            prog.detectors.append([s] + prev)
    last = labels[-1]
    for pi, c in checks:
        if c["axis"] == basis:
            prog.detectors.append([("final", q) for q in c["data"]] + [(last, "s", pi, c["check"])])
    a, b = layout["patches"]
    if basis == "Z":
        prog.observables = [[("final", q) for q in a["logical_z"]],
                            [("final", q) for q in a["logical_z"] + b["logical_z"]]]
    else:
        prog.observables = [[("final", q) for q in a["logical_x"] + b["logical_x"]],
                            [("final", q) for q in b["logical_x"]]]
    return layout, prog


KIND = {"R": "R", "RX": "R", "H": "H", "CX": "CX", "M": "M", "MX": "M"}


def schedule(prog, params: Params = DEFAULT, measurement_order=True):
    """Greedy homogeneous layering. measurement_order=True is the legacy policy
    (measurements keep their program order); False lets independent
    measurements move earlier (the notebook 21 revision)."""
    layers, last, last_meas = [], {}, 0
    for op in prog.ops:
        kind = KIND[op.kind]
        earliest = max((last.get(q, -1) + 1 for q in op.qubits), default=0)
        if kind == "M" and measurement_order:
            earliest = max(earliest, last_meas)
        placed = None
        for li in range(earliest, len(layers)):
            L = layers[li]
            if L["kind"] != kind or any(q in L["busy"] for q in op.qubits):
                continue
            if kind == "CX" and len(L["ops"]) >= params.max_links:
                continue
            placed = li
            break
        if placed is None:
            layers.append(dict(kind=kind, ops=[], busy=set()))
            placed = len(layers) - 1
        layers[placed]["ops"].append(op)
        layers[placed]["busy"].update(op.qubits)
        for q in op.qubits:
            last[q] = placed
        if kind == "M":
            last_meas = max(last_meas, placed)
    return layers


def layer_duration(L, params: Params = DEFAULT):
    if L["kind"] == "R":
        return params.nuclear_reset_s
    if L["kind"] == "M":
        return params.nuclear_measure_s
    if L["kind"] == "H":
        return params.nuclear_H_s
    return params.mean_link_wait(len(L["ops"])) + params.remote_local_s


def emit(layout, prog, layers, params: Params = DEFAULT, noisy=True, wait_override=None, dephasing_scale=1.0):
    """Build the physical Stim circuit. wait_override(layer_index, k) may return a
    sampled link wait and per-link buffer ages (used for joint random timing).
    dephasing_scale multiplies the time used for layer-lumped nuclear dephasing
    only (a sensitivity variant that stretches the rebuilt schedule to a saved
    duration); it does not change gate order, link waits or buffer ages."""
    nuclei = [r["nucleus"] for r in layout["roles"]]
    electron = {r["nucleus"]: r["electron"] for r in layout["roles"]}
    p = params.primitive_p if noisy else 0.0
    po = params.cell_local_optical_p if noisy else 0.0
    circ = stim.Circuit()
    meas_index = {}
    nmeas = 0
    duration = 0.0
    link_wait = local = 0.0
    nuclear_intervals = 0

    def add_noise(name, targets, prob):
        if noisy and prob > 0 and targets:
            circ.append(name, targets, prob)

    for li, L in enumerate(layers):
        kind, ops = L["kind"], L["ops"]
        ages = None
        if kind == "CX":
            k = len(ops)
            if wait_override is not None:
                wait, ages = wait_override(li, k)
            else:
                wait = params.mean_link_wait(k)
                ages = [params.mean_marginal_buffer_age(k)] * k
            dt = wait + params.remote_local_s
            link_wait += wait
            local += params.remote_local_s
        else:
            dt = layer_duration(L, params)
            local += dt
        duration += dt
        # layer-lumped nuclear dephasing over this layer
        add_noise("Z_ERROR", nuclei, params.dephasing(dt * dephasing_scale, params.nuclear_T2_s))
        nuclear_intervals += 1 if dt > 0 else 0
        if kind == "R":
            for op in ops:
                q = op.qubits[0]
                circ.append("R", [q])
                add_noise("X_ERROR", [q], p)
                nmeas += 0
                if op.kind == "RX":
                    circ.append("H", [q])
                    add_noise("DEPOLARIZE1", [q], p)
        elif kind == "H":
            for op in ops:
                circ.append("H", list(op.qubits))
                add_noise("DEPOLARIZE1", list(op.qubits), p)
        elif kind == "M":
            for op in ops:
                q = op.qubits[0]
                if op.kind == "MX":
                    circ.append("H", [q])
                    add_noise("DEPOLARIZE1", [q], p)
                add_noise("X_ERROR", [q], p)
                circ.append("M", [q])
                meas_index[op.tag] = nmeas
                nmeas += 1
        else:  # remote CNOTs
            for op, age in zip(ops, ages):
                nc, nt = op.qubits
                ea, eb = electron[nc], electron[nt]
                circ.append("R", [ea, eb])
                add_noise("X_ERROR", [ea, eb], p)
                circ.append("H", [ea])
                circ.append("CX", [ea, eb])                       # ideal Bell resource
                add_noise("DEPOLARIZE2", [ea, eb], p)             # assigned Bell-pair noise
                # one marginal buffer phase per remote CNOT, on the control side
                # (scalable provenance: "marginal buffer phase on remote control")
                add_noise("Z_ERROR", [ea], params.dephasing(age, params.buffer_T2_s))
                add_noise("DEPOLARIZE1", [nc, nt], po)            # cell-local optical disturbance
                circ.append("CX", [nc, ea])
                add_noise("DEPOLARIZE2", [nc, ea], p)
                circ.append("CX", [eb, nt])
                add_noise("DEPOLARIZE2", [eb, nt], p)
                circ.append("H", [eb])
                add_noise("DEPOLARIZE1", [eb], p)
                add_noise("X_ERROR", [ea, eb], p)
                circ.append("M", [ea, eb])
                nmeas += 2
                circ.append("CX", [stim.target_rec(-2), nt])       # feedforward
                circ.append("CZ", [stim.target_rec(-1), nc])
                add_noise("DEPOLARIZE1", [nc, nt], p)             # correction-target Pauli
        circ.append("TICK")
    for det in prog.detectors:
        circ.append("DETECTOR", [stim.target_rec(meas_index[t] - nmeas) for t in det])
    for i, obs in enumerate(prog.observables):
        circ.append("OBSERVABLE_INCLUDE", [stim.target_rec(meas_index[t] - nmeas) for t in obs], i)
    stats = dict(duration_s=duration, dephasing_duration_s=duration * dephasing_scale, link_wait_s=link_wait, local_service_s=local, layers=len(layers),
                 remote_CX=sum(len(L["ops"]) for L in layers if L["kind"] == "CX"),
                 detectors=len(prog.detectors), measurements=nmeas, nuclear_memory_intervals=nuclear_intervals)
    return circ, stats


def build(d, basis, rounds_before, rounds_after, params: Params = DEFAULT, measurement_order=True, noisy=True,
          match_duration_s=None):
    """Compile, schedule and emit. match_duration_s, when given, stretches only the
    nuclear dephasing so the total dephasing time equals that duration."""
    layout, prog = memory_cnot_program(d, basis, rounds_before, rounds_after)
    layers = schedule(prog, params, measurement_order)
    scale = 1.0
    if match_duration_s is not None:
        _, base = emit(layout, prog, layers, params, noisy=False)
        scale = match_duration_s / base["duration_s"]
    circ, stats = emit(layout, prog, layers, params, noisy, dephasing_scale=scale)
    return circ, stats

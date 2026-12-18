"""Duration-matched bare (unencoded) remote CNOT between two nuclei.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Mirrors the saved comparator's
description (unencoded_duration_matched_cnot.json): both nuclei prepared at
the start, the extra idle placed before the remote CNOT, then readout, with
the same primitive and optical noise and nuclear T2 as the coded circuits.
The output error is computed exactly from the detector error model.
"""
import stim

from timing import DEFAULT, Params


def bare_circuit(basis, total_duration_s, params: Params = DEFAULT):
    p, po = params.primitive_p, params.cell_local_optical_p
    nc, nt, ea, eb = 0, 1, 2, 3
    c = stim.Circuit()
    op_time = params.nuclear_reset_s + params.mean_link_wait(1) + params.remote_local_s + params.nuclear_measure_s
    idle = max(0.0, total_duration_s - op_time)
    deph = lambda t: params.dephasing(t, params.nuclear_T2_s)
    c.append("R", [nc, nt]); c.append("X_ERROR", [nc, nt], p)
    if basis == "X":
        c.append("H", [nc, nt]); c.append("DEPOLARIZE1", [nc, nt], p)
    c.append("Z_ERROR", [nc, nt], deph(params.nuclear_reset_s + idle))
    wait = params.mean_link_wait(1)
    c.append("Z_ERROR", [nc, nt], deph(wait + params.remote_local_s))
    c.append("R", [ea, eb]); c.append("X_ERROR", [ea, eb], p)
    c.append("H", [ea]); c.append("CX", [ea, eb]); c.append("DEPOLARIZE2", [ea, eb], p)
    c.append("Z_ERROR", [ea], params.dephasing(params.mean_marginal_buffer_age(1), params.buffer_T2_s))
    c.append("DEPOLARIZE1", [nc, nt], po)
    c.append("CX", [nc, ea]); c.append("DEPOLARIZE2", [nc, ea], p)
    c.append("CX", [eb, nt]); c.append("DEPOLARIZE2", [eb, nt], p)
    c.append("H", [eb]); c.append("DEPOLARIZE1", [eb], p)
    c.append("X_ERROR", [ea, eb], p); c.append("M", [ea, eb])
    c.append("CX", [stim.target_rec(-2), nt]); c.append("CZ", [stim.target_rec(-1), nc])
    c.append("DEPOLARIZE1", [nc, nt], p)
    c.append("Z_ERROR", [nc, nt], deph(params.nuclear_measure_s))
    if basis == "X":
        c.append("H", [nc, nt]); c.append("DEPOLARIZE1", [nc, nt], p)
    c.append("X_ERROR", [nc, nt], p); c.append("M", [nc, nt])
    if basis == "Z":   # outputs Z_a (input Z_a) and Z_a Z_b (input Z_b)
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-2)], 0)
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-2), stim.target_rec(-1)], 1)
    else:              # outputs X_a X_b (input X_a) and X_b (input X_b)
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-2), stim.target_rec(-1)], 0)
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-1)], 1)
    return c, dict(bare_operation_duration_s=op_time, extra_idle_s=idle)


def exact_output_error(circ):
    """Exact probability that at least one output bit is wrong."""
    dist = [1.0, 0.0, 0.0, 0.0]
    for inst in circ.detector_error_model(approximate_disjoint_errors=True).flattened():
        if inst.type != "error":
            continue
        q = inst.args_copy()[0]
        m = 0
        for t in inst.targets_copy():
            if t.is_logical_observable_id():
                m ^= 1 << t.val
        if m:
            dist = [(1 - q) * dist[s] + q * dist[s ^ m] for s in range(4)]
    return 1 - dist[0], dist


if __name__ == "__main__":
    for basis in "ZX":
        for t in (0.155, 1.1216, 3.6616):
            c, info = bare_circuit(basis, t)
            print(basis, t, info, exact_output_error(c)[0])

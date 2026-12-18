"""Stand-in for the lost sic_takeover/scalable_physical_check.py (notebook 15).

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. load() returns two noiseless
compilation passes with the interface notebook 15 calls:

expand(source, qmap, n): each nuclear CX c->t becomes the Bell-assisted remote
    CNOT used by the rebuilt compiler (electron of nucleus q is n + q):
    R ea eb; H ea; CX ea eb; CX c ea; CX eb t; H eb; M ea eb;
    CX rec[-2] t; CZ rec[-1] c.  Nuclear M passes through.
compile_readout(remote, qmap, n, ...): each nuclear Z readout becomes an
    electron-mediated readout R e; CX q e; M e.

Both return (circuit, info) with info["record_map"] mapping each input record
index to its output record index; expand also reports info["remote_CX"].
"""
import stim


def _expand(source, qmap, n):
    out, rmap, nin, nout, remote = stim.Circuit(), {}, 0, 0, 0
    for inst in source.flattened():
        name, targets = inst.name, inst.targets_copy()
        if name == "CX":
            for c, t in zip(targets[::2], targets[1::2]):
                c, t = qmap(c.value), qmap(t.value)
                ea, eb = n + c, n + t
                out.append("R", [ea, eb]); out.append("H", [ea]); out.append("CX", [ea, eb])
                out.append("CX", [c, ea]); out.append("CX", [eb, t]); out.append("H", [eb])
                out.append("M", [ea, eb]); nout += 2
                out.append("CX", [stim.target_rec(-2), t]); out.append("CZ", [stim.target_rec(-1), c])
                remote += 1
        elif name == "M":
            for t in targets:
                out.append("M", [qmap(t.value)])
                rmap[nin] = nout
                nin += 1; nout += 1
        else:
            raise ValueError(f"unsupported instruction in source: {name}")
    return out, dict(record_map=rmap, remote_CX=remote)


def _compile_readout(remote, qmap, n, *_):
    out, rmap, nin, nout = stim.Circuit(), {}, 0, 0
    for inst in remote.flattened():
        name, targets = inst.name, inst.targets_copy()
        if name == "M" and all(t.value < n for t in targets):
            for t in targets:
                q = qmap(t.value); e = n + q
                out.append("R", [e]); out.append("CX", [q, e]); out.append("M", [e])
                rmap[nin] = nout
                nin += 1; nout += 1
        else:
            out.append(inst)
            if name == "M":
                for _ in targets:
                    rmap[nin] = nout
                    nin += 1; nout += 1
    return out, dict(record_map=rmap)


def load():
    return {"expand": _expand, "compile_readout": _compile_readout}

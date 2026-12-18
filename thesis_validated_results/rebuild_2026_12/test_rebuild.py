"""Tests for the December 2026 rebuild (not the original code).

Run from this directory: python -m pytest -q test_rebuild.py
"""
import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bare import bare_circuit, exact_output_error  # noqa: E402
from compiler import build  # noqa: E402
from decoder import MilpDecoder  # noqa: E402
from structure import UNTIMED, signature_groups  # noqa: E402

DATA = os.path.join(HERE, "..", "data")


@pytest.mark.parametrize("basis", "ZX")
@pytest.mark.parametrize("rounds", [(0, 1), (3, 3)])
def test_noiseless_detectors_and_observables_are_deterministic(basis, rounds):
    circ, _ = build(3, basis, *rounds, noisy=False)
    det, obs = circ.compile_detector_sampler(seed=1).sample(64, separate_observables=True)
    assert not det.any() and not obs.any()


@pytest.mark.parametrize("d,rounds,remote_cx,detectors", [
    (3, (0, 1), 169, 64), (5, (0, 1), 537, None), (3, (3, 3), 569, 224), (5, (5, 5), 2841, 1056)])
def test_structural_counts_match_saved(d, rounds, remote_cx, detectors):
    _, stats = build(d, "Z", *rounds, noisy=False)
    assert stats["remote_CX"] == remote_cx
    if detectors is not None:
        assert stats["detectors"] == detectors


@pytest.mark.parametrize("basis", "ZX")
def test_untimed_dem_matches_saved_d3_certificate(basis):
    saved = {r["basis"]: r for r in json.load(open(os.path.join(DATA, "scalable_d3_distance_certificate.json")))["rows"]}
    circ, _ = build(3, basis, 3, 3, params=UNTIMED)
    g = signature_groups(circ)
    assert g["dem_mechanisms"] == saved[basis]["mechanisms"]
    assert g["ambiguous_groups"] == 0 and g["silent_logical_effects"] == []


def test_matched_duration_scales_only_dephasing_time():
    _, base = build(3, "X", 0, 1, noisy=False)
    _, st = build(3, "X", 0, 1, match_duration_s=0.4840309840159839)
    assert st["duration_s"] == pytest.approx(base["duration_s"])
    assert st["dephasing_duration_s"] == pytest.approx(0.4840309840159839)


def test_decoder_zero_and_single_mechanism_syndromes():
    circ, _ = build(3, "X", 0, 1)
    dec = MilpDecoder(circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True))
    assert dec.decode(np.zeros(dec.num_detectors, dtype=bool))[:2] == (0, True)
    for j in range(0, len(dec.keys), 97):
        dets, obs = dec.keys[j]
        s = np.zeros(dec.num_detectors, dtype=bool)
        s[list(dets)] = True
        pred, ok, _ = dec.decode(s)
        assert ok
        # the decoder may pick an equal-or-lower weight explanation; with no
        # ambiguous signatures a single mechanism's own label is the answer
        assert pred == obs


def test_bare_comparator_follows_dephasing_over_total_time():
    err_x, _ = exact_output_error(bare_circuit("X", 1.1216)[0])
    assert 0.09 < err_x < 0.12
    err_z, _ = exact_output_error(bare_circuit("Z", 1.1216)[0])
    assert err_z < 0.005


def test_notebook15_cell_runs_on_rebuild_and_matches_saved():
    nb = json.load(open(os.path.join(HERE, "..", "notebooks", "15_encoded_s_readout_check.ipynb")))
    src = "".join(nb["cells"][1]["source"])
    code = "import json\n" + src
    r = subprocess.run([sys.executable, "-c", code], cwd=os.path.join(HERE, "..", "notebooks"),
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr
    rows = json.loads(r.stdout)["rows"]
    saved = json.load(open(os.path.join(DATA, "scalable_s_injection.json")))["rows"]
    assert rows == saved

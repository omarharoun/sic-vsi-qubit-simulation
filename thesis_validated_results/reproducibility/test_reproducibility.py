"""Tests for the reproducibility checks of notebooks 11 to 21.

    pytest -q                    # fast tests
    RUN_SLOW=1 pytest -q         # includes the distance-5 pair search (~75 s)
"""
import os

import pytest
import stim

import check_frozen_statistics
import rebuild_distance_bounds as rdb
import rebuild_distillation
import rebuild_orientation
import rebuild_s_injection
import rebuild_y_projection
from layout import Patch, register_layout
from pauli import verify_code
from stats import clopper_pearson, fisher_exact_two_sided, paired_sign_test_two_sided


def test_clopper_pearson_known_values():
    lo, hi = clopper_pearson(0, 500, 0.05 / 8)
    assert lo == 0 and abs(hi - (1 - (0.05 / 16) ** (1 / 500))) < 1e-12
    lo, hi = clopper_pearson(500, 500, 0.05)
    assert hi == 1 and abs(lo - (0.025) ** (1 / 500)) < 1e-12


def test_exact_tests():
    assert paired_sign_test_two_sided(3, 1) == 0.625
    assert paired_sign_test_two_sided(0, 0) == 1.0
    assert abs(fisher_exact_two_sided(1, 10, 1, 10) - 1.0) < 1e-12


@pytest.mark.parametrize("result", check_frozen_statistics.run(), ids=lambda r: f"nb{r['notebook']}")
def test_frozen_statistics(result):
    assert result["reproduced"], result


@pytest.mark.parametrize("result", rebuild_distillation.run(), ids=lambda r: f"nb{r['notebook']}")
def test_distillation(result):
    assert result["reproduced"], result


def test_hamming_enumerators():
    assert rebuild_distillation.hamming_weight_enumerator(3) == {0: 1, 3: 7, 4: 7, 7: 1}
    assert sum(rebuild_distillation.hamming_weight_enumerator(4).values()) == 2048


@pytest.mark.parametrize("d", [3, 5, 7])
@pytest.mark.parametrize("orients", [(0, 0), (0, 1), (1, 0), (1, 1)])
def test_layout_is_a_valid_code(d, orients):
    layout = register_layout(d, orients)
    for p in layout["patches"]:
        verify_code(p, layout["qubits"])


def test_orientation_reconstruction():
    res = rebuild_orientation.compare()
    assert res["match"] and res["total_trajectories"] == 1632


def test_s_injection_reconstruction():
    assert all(r["match"] for r in rebuild_s_injection.compare())


def test_y_projection_reconstruction():
    assert all(r["match"] for r in rebuild_y_projection.compare())


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_distance3_circuit_minimum_weight(basis):
    circ = rdb.build(3, basis)
    assert not circ.without_noise().compile_detector_sampler().sample(32, append_observables=True).any()
    mechs = rdb.mechanisms(circ)
    assert rdb.no_undetected_upto2(mechs)
    assert rdb.search_weight(circ) == 3


def test_weight4_search_positive_control():
    """At d=3 a weight-3 undetected error exists, so the <=4 search must find one."""
    circ = rdb.build(3, "Z")
    excluded, _ = rdb.no_undetected_upto4(rdb.mechanisms(circ), circ.num_detectors)
    assert not excluded


def test_weight4_search_collision_control():
    """Forced hash collisions: with every 64-bit key set to zero, all pairs share one
    hash, so only the full detector-set comparison decides. The answer must not
    change, on a clean subset (no weight <= 4) and with a planted weight-3 error."""
    circ = rdb.build(5, "X")
    mechs = rdb.mechanisms(circ)[:120]
    (d1, o1), (d2, o2) = mechs[0], mechs[1]
    planted = mechs + [(d1 ^ d2, o1 ^ o2 ^ 1)]

    class Zero:
        def __init__(self, *_):
            pass

        def getrandbits(self, _):
            return 0

    normal = [rdb.no_undetected_upto4(m, circ.num_detectors)[0] for m in (mechs, planted)]
    original = rdb.random.Random
    rdb.random.Random = Zero
    try:
        forced = [rdb.no_undetected_upto4(m, circ.num_detectors)[0] for m in (mechs, planted)]
    finally:
        rdb.random.Random = original
    assert normal == forced == [True, False]


@pytest.mark.skipif(not os.environ.get("RUN_SLOW"), reason="distance-5 pair search takes about 75 s")
def test_distance5_circuit_minimum_weight():
    for row in rdb.audit(5):
        assert row["weight_le4_excluded"] and row["undetected_weight_found"] == 5

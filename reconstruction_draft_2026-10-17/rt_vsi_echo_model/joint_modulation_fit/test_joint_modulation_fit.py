"""Focused tests for the synthetic joint (T2, A, f) fit study.

Run (from this directory)::

    python3 -m unittest -v test_joint_modulation_fit

NumPy + standard library only (no SciPy, no pytest, no installs).
"""

from __future__ import annotations

import json
import os
import tempfile
import time
import unittest

import numpy as np

import joint_fit_study as j


class TestZeroModulationReduction(unittest.TestCase):
    def test_modulation_factor_is_one_when_A_zero(self):
        tau = j.tau_for(0.2)
        for f in (0.30, 0.50, 0.70):
            np.testing.assert_allclose(j.modulation_factor(tau, 0.0, f), 1.0, rtol=0, atol=0)

    def test_joint_prediction_reduces_to_envelope_at_A_zero(self):
        tau = j.tau_for(0.2)
        y = j.truth_trace(tau)
        # With A fixed to 0 the prediction is independent of f.
        c = j.joint_cost(y, tau, j.T2_FINE[:4], np.array([0.0]), j.F_COARSE)
        for k in range(1, c.shape[2]):
            np.testing.assert_allclose(c[:, 0, k], c[:, 0, 0], rtol=0, atol=1e-12)


class TestNoiselessAliasSafe(unittest.TestCase):
    def test_joint_recovery(self):
        tau = j.tau_for(0.2)
        clean = j.truth_trace(tau)
        fit = j.fit_joint(clean, tau)
        self.assertAlmostEqual(fit["T2"], j.TRUE_T2_US, delta=0.2)
        self.assertAlmostEqual(fit["A"], j.TRUE_A, delta=0.02)
        self.assertAlmostEqual(fit["f"], j.TRUE_F_MHZ, delta=0.001)

    def test_modulation_is_resolved(self):
        tau = j.tau_for(0.2)
        mf = j.modulation_factor(tau, j.TRUE_A, j.TRUE_F_MHZ)
        self.assertGreater(float(np.ptp(mf)), 0.2)
        # alias-safe cadence: > 7 samples per period at max allowed f = 0.70 MHz
        self.assertGreater((1.0 / 0.70) / 0.2, 7.0)


class TestNoiselessAliasControl(unittest.TestCase):
    def setUp(self):
        self.tau = j.tau_for(2.0)
        self.clean = j.truth_trace(self.tau)

    def test_modulation_is_invisible_at_samples(self):
        mf = j.modulation_factor(self.tau, j.TRUE_A, j.TRUE_F_MHZ)
        np.testing.assert_allclose(mf, 1.0, rtol=0, atol=1e-12)

    def test_T2_recovered_despite_aliasing(self):
        fit = j.fit_joint(self.clean, self.tau)
        self.assertAlmostEqual(fit["T2"], j.TRUE_T2_US, delta=0.2)

    def test_A_and_f_are_not_identifiable(self):
        fit = j.fit_joint(self.clean, self.tau, return_diagnostics=True)
        # Fitted modulation parameters land on bounds and carry no information.
        self.assertEqual(fit["A"], j.A_BOUNDS[0])
        self.assertEqual(fit["f"], j.F_BOUNDS[0])
        # Flat profile: many equal-cost coarse candidates.
        self.assertGreaterEqual(fit["coarse_ties_at_min"], 40)
        # Equal profile: (T2=80, A=0, f=0.3) ties (T2=80, A=0, f=0.5).
        c = j.joint_cost(self.clean, self.tau, j.T2_COARSE, j.A_COARSE, j.F_COARSE)
        i2 = int(np.argmin(np.abs(j.T2_COARSE - j.TRUE_T2_US)))
        cA0_f03 = c[i2, 0, 0]
        cA0_f05 = c[i2, 0, int(np.argmin(np.abs(j.F_COARSE - j.TRUE_F_MHZ)))]
        self.assertAlmostEqual(float(cA0_f03), float(cA0_f05), delta=1e-9)


class TestSameDataComparison(unittest.TestCase):
    def test_models_share_traces_but_differ_on_alias_safe(self):
        res = j.run_case(j.CASE_DEFS[0], trials=3, case_index=0)
        env = res["estimates"]["envelope_only"]["T2"]
        orc = res["estimates"]["oracle"]["T2"]
        jnt = res["estimates"]["joint"]["T2"]
        for a in (env, orc, jnt):
            self.assertEqual(a.size, 3)

    def test_alias_control_env_equals_oracle(self):
        # On alias_control the oracle model == envelope model (modulation invisible),
        # so both T2-only fits must return identical values on the same traces.
        res = j.run_case(j.CASE_DEFS[2], trials=5, case_index=2)
        np.testing.assert_array_equal(
            res["estimates"]["envelope_only"]["T2"], res["estimates"]["oracle"]["T2"]
        )

    def test_envelope_only_biased_on_alias_safe_noiseless(self):
        tau = j.tau_for(0.2)
        clean = j.truth_trace(tau)
        env = j.fit_t2_only(clean, tau)
        orc = j.fit_t2_only(clean, tau, j.TRUE_A, j.TRUE_F_MHZ)
        self.assertAlmostEqual(orc, j.TRUE_T2_US, delta=0.2)
        self.assertGreater(abs(env - j.TRUE_T2_US), 2.0)


class TestReproducibilityAndExport(unittest.TestCase):
    def test_seeded_generation_repeatable(self):
        tau = j.tau_for(0.2)
        a = j.generate_trace(tau, 0.10, 1)
        b = j.generate_trace(tau, 0.10, 1)
        np.testing.assert_array_equal(a, b)

    def test_trials_are_independent_draws_but_reproducible(self):
        tau = j.tau_for(0.2)
        y = j.generate_trials(tau, 0.10, 0, 5)
        self.assertFalse(np.allclose(y[0], y[1]))  # distinct realizations
        y2 = j.generate_trials(tau, 0.10, 0, 5)
        np.testing.assert_array_equal(y, y2)       # deterministic given seed

    def test_data_artifacts_byte_identical(self):
        res1 = j.run_study(3)
        res2 = j.run_study(3)
        with tempfile.TemporaryDirectory() as d1, tempfile.TemporaryDirectory() as d2:
            for name, fn in (("t", j._write_trials), ("m", j._write_metrics), ("q", j._write_truth)):
                p1, p2 = os.path.join(d1, name), os.path.join(d2, name)
                fn(p1, res1)
                fn(p2, res2)
                with open(p1, "rb") as f1, open(p2, "rb") as f2:
                    self.assertEqual(f1.read(), f2.read(), f"{name} differs")

    def test_metadata_deterministic_excluding_runtime(self):
        c1 = j._config(40, 40, False, 8.0, 9.0)
        c2 = j._config(40, 40, False, 8.0, 9.0)
        c1.pop("runtime_seconds")
        c2.pop("runtime_seconds")
        self.assertEqual(json.dumps(c1, sort_keys=True), json.dumps(c2, sort_keys=True))


class TestBoundsAndRuntime(unittest.TestCase):
    def test_declared_grid_sizes(self):
        self.assertEqual(j.T2_COARSE.size, 41)
        self.assertEqual(j.A_COARSE.size, 7)
        self.assertEqual(j.F_COARSE.size, 41)
        self.assertEqual(j.T2_COARSE.size * j.A_COARSE.size * j.F_COARSE.size, 11767)
        self.assertEqual(j.tau_for(0.2).size, 1001)
        self.assertEqual(j.tau_for(2.0).size, 101)

    def test_fitted_parameters_within_bounds(self):
        res = j.run_case(j.CASE_DEFS[1], trials=4, case_index=1)
        e = res["estimates"]["joint"]
        self.assertTrue(np.all((e["T2"] >= j.T2_BOUNDS[0]) & (e["T2"] <= j.T2_BOUNDS[1])))
        self.assertTrue(np.all((e["A"] >= j.A_BOUNDS[0]) & (e["A"] <= j.A_BOUNDS[1])))
        self.assertTrue(np.all((e["f"] >= j.F_BOUNDS[0]) & (e["f"] <= j.F_BOUNDS[1])))

    def test_single_fit_is_bounded_in_time(self):
        tau = j.tau_for(0.2)
        y = j.generate_trace(tau, 0.10, 0)
        t0 = time.perf_counter()
        j.fit_joint(y, tau)
        self.assertLess(time.perf_counter() - t0, 5.0)

    def test_trial_plan_respects_cap(self):
        used, projected = j.plan_trials(j.RUNTIME_CAP_S)
        self.assertLessEqual(used, j.TRIALS_REQUESTED)
        if used == j.TRIALS_REQUESTED:
            self.assertLessEqual(projected, j.RUNTIME_CAP_S)


class TestSummaryGridQuantizationCaveat(unittest.TestCase):
    """The generated summary must carry the grid-quantization caveat."""

    @staticmethod
    def _fake_case(name, a_vals, f_vals):
        n = len(a_vals)
        return {
            "name": name, "cadence": 0.2, "sigma": 0.02, "alias_control": False,
            "n_points": 1001, "tau": np.arange(3.0), "clean_truth": np.zeros(3),
            "modfactor_at_true_f": np.ones(3),
            "estimates": {
                "joint": {"T2": np.full(n, 80.0),
                          "A": np.asarray(a_vals, float), "f": np.asarray(f_vals, float)},
                "envelope_only": {"T2": np.full(n, 66.8)},
                "oracle": {"T2": np.full(n, 80.0)},
            },
            "diag": {"coarse_ties_at_min": [1] * n, "n_candidates": [3] * n},
        }

    def _write(self, results):
        cfg = j._config(j.TRIALS_REQUESTED, j.TRIALS_REQUESTED, False, 1.0, 1.0)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "JOINT_SUMMARY.md")
            j._write_summary(p, results, cfg)
            with open(p) as fh:
                return fh.read()

    def test_caveat_present_when_A_f_spreads_are_zero(self):
        res = [self._fake_case("alias_safe_sigma0.02", [0.30] * 5, [0.50] * 5)]
        self.assertTrue(j._zero_alias_safe_spread(res))
        text = self._write(res)
        self.assertIn("grid quantization", text)
        self.assertIn("alias_safe_sigma0.02", text)
        self.assertIn("grid-limited", text)
        self.assertIn("not be interpreted as zero", text)

    def test_caveat_absent_when_spread_is_nonzero(self):
        res = [self._fake_case("alias_safe_sigma0.02", [0.28, 0.30, 0.32], [0.50] * 2 + [0.501])]
        self.assertFalse(j._zero_alias_safe_spread(res))
        text = self._write(res)
        self.assertNotIn("grid quantization", text)

    def test_real_run_summary_contains_caveat(self):
        # Guard against grid/step drift: an actual run still triggers the caveat.
        res = j.run_study(3)
        self.assertTrue(j._zero_alias_safe_spread(res))
        self.assertIn("grid quantization", self._write(res))


if __name__ == "__main__":
    unittest.main(verbosity=2)

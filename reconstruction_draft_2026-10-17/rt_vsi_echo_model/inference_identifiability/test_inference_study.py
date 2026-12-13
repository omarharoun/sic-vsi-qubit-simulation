"""Unit tests for the synthetic inference-identifiability study.

Run (from this directory)::

    python3 -m unittest -v test_inference_study

NumPy + standard library only (no SciPy, no pytest, no installs).
"""

from __future__ import annotations

import filecmp
import os
import tempfile
import unittest

import numpy as np

import inference_study as inf


class TestPredictorsAndAliasing(unittest.TestCase):
    def test_zero_modulation_predictors_equal_exactly(self):
        tau = inf.CASES[0]["tau"]
        env = inf.envelope_predictor(tau, inf.T2_GRID)
        # With A = 0 the oracle-modulation model must be *exactly* the envelope.
        km = inf.known_modulation_predictor(tau, inf.T2_GRID, amplitude=0.0)
        np.testing.assert_array_equal(env, km)

    def test_predeclared_modulation_factor_is_identically_one(self):
        for case in inf.CASES:
            if case["predeclared"]:
                mf = inf.modulation_factor(case["tau"], inf.TRUE_A, inf.TRUE_F_MHZ)
                np.testing.assert_allclose(mf, 1.0, rtol=0, atol=1e-12)

    def test_predeclared_predictors_coincide_with_modulation_on(self):
        tau = inf.CASES[0]["tau"]
        env = inf.envelope_predictor(tau, inf.T2_GRID)
        km = inf.known_modulation_predictor(tau, inf.T2_GRID)  # A = 0.30
        np.testing.assert_allclose(env, km, rtol=0, atol=1e-12)

    def test_resolved_grid_does_not_alias(self):
        tau = inf.CASES[3]["tau"]  # 0.1 us spacing
        mf = inf.modulation_factor(tau, inf.TRUE_A, inf.TRUE_F_MHZ)
        self.assertGreater(float(np.ptp(mf)), 0.2)  # modulation genuinely resolved


class TestNoiselessRecovery(unittest.TestCase):
    def test_recovery_modulation_off(self):
        # Truth = bare exponential (A = 0); envelope-only fit must recover T2.
        tau = inf.CASES[0]["tau"]
        clean = (np.exp(-tau / inf.TRUE_T2_US))[None, :]
        est, _ = inf.fit_t2_grid(clean, inf.envelope_predictor(tau, inf.T2_GRID))
        self.assertAlmostEqual(float(est[0]), inf.TRUE_T2_US, delta=0.05)

    def test_recovery_known_modulation_oracle(self):
        # Truth modulated; oracle-modulation fit (same A, f) must recover T2.
        tau = inf.CASES[3]["tau"]  # resolved grid
        clean = inf.truth_trace(tau)[None, :]
        est, _ = inf.fit_t2_grid(clean, inf.known_modulation_predictor(tau, inf.T2_GRID))
        self.assertAlmostEqual(float(est[0]), inf.TRUE_T2_US, delta=0.05)

    def test_envelope_only_is_biased_on_resolved_grid(self):
        # Misspecified model on the resolved grid: strong noiseless bias.
        tau = inf.CASES[3]["tau"]
        clean = inf.truth_trace(tau)[None, :]
        env_est, _ = inf.fit_t2_grid(clean, inf.envelope_predictor(tau, inf.T2_GRID))
        km_est, _ = inf.fit_t2_grid(clean, inf.known_modulation_predictor(tau, inf.T2_GRID))
        self.assertGreater(abs(float(env_est[0]) - inf.TRUE_T2_US), 5.0)
        self.assertLess(float(env_est[0]), inf.TRUE_T2_US)  # pulled to shorter T2
        self.assertAlmostEqual(float(km_est[0]), inf.TRUE_T2_US, delta=0.05)

    def test_predeclared_grid_has_no_envelope_only_bias(self):
        # Degenerate by aliasing: both models recover T2 exactly (noiseless).
        tau = inf.CASES[0]["tau"]
        clean = inf.truth_trace(tau)[None, :]
        env_est, _ = inf.fit_t2_grid(clean, inf.envelope_predictor(tau, inf.T2_GRID))
        km_est, _ = inf.fit_t2_grid(clean, inf.known_modulation_predictor(tau, inf.T2_GRID))
        self.assertAlmostEqual(float(env_est[0]), inf.TRUE_T2_US, delta=0.05)
        np.testing.assert_array_equal(env_est, km_est)


class TestReliabilityDetection(unittest.TestCase):
    def test_weak_case_is_unreliable(self):
        weak = [c for c in inf.CASES if c["name"] == "weak_observability_sigma0.10"][0]
        res = inf.run_case(weak, trials=inf.N_TRIALS)
        for assumption in inf.ASSUMPTIONS:
            m = res["assumptions"][assumption]["metrics"]
            self.assertEqual(m["decision"], "unreliable")
            self.assertTrue(m["relative_std"] > inf.REL_STD_MAX)

    def test_resolved_diagnostic_decisions(self):
        resolved = [c for c in inf.CASES if c["name"] == "diag_resolved_full_sigma0.10"][0]
        res = inf.run_case(resolved, trials=inf.N_TRIALS)
        self.assertEqual(res["assumptions"]["envelope_only"]["metrics"]["decision"], "unreliable")
        self.assertEqual(res["assumptions"]["known_modulation"]["metrics"]["decision"], "reliable")


class TestReproducibility(unittest.TestCase):
    def test_repeated_generation_is_identical(self):
        tau = inf.CASES[0]["tau"]
        y1 = inf.generate_trials(tau, 0.10, 0, trials=25)
        y2 = inf.generate_trials(tau, 0.10, 0, trials=25)
        np.testing.assert_array_equal(y1, y2)

    def test_repeated_estimates_are_identical(self):
        case = inf.CASES[0]
        r1 = inf.run_case(case, trials=25)
        r2 = inf.run_case(case, trials=25)
        for a in inf.ASSUMPTIONS:
            np.testing.assert_array_equal(
                r1["assumptions"][a]["estimates"], r2["assumptions"][a]["estimates"]
            )

    def test_export_is_byte_identical_across_runs(self):
        with tempfile.TemporaryDirectory() as d1, tempfile.TemporaryDirectory() as d2:
            p1 = inf.export(d1, trials=10)
            p2 = inf.export(d2, trials=10)
            for key in p1:
                self.assertTrue(
                    filecmp.cmp(p1[key], p2[key], shallow=False),
                    f"{key} differs between runs",
                )

    def test_export_artifacts_exist_with_disclaimer(self):
        with tempfile.TemporaryDirectory() as d:
            paths = inf.export(d, trials=5)
            for path in paths.values():
                self.assertTrue(os.path.exists(path))
            with open(paths["trials_csv"]) as fh:
                head = fh.read().splitlines()[0]
            self.assertIn("SYNTHETIC", head)


class TestMetricsMath(unittest.TestCase):
    def test_known_statistics(self):
        est = np.array([70.0, 80.0, 90.0])
        m = inf.compute_metrics(est)
        self.assertAlmostEqual(m["bias_us"], 0.0, places=12)
        self.assertAlmostEqual(m["std_us"], 10.0, places=12)
        self.assertAlmostEqual(m["relative_std"], 0.125, places=12)
        self.assertAlmostEqual(m["rmse_us"], np.sqrt(200.0 / 3.0), places=12)
        self.assertAlmostEqual(m["pct2_5_us"], 70.5, places=9)
        self.assertAlmostEqual(m["pct97_5_us"], 89.5, places=9)
        self.assertAlmostEqual(m["frac_outside_10pct"], 2.0 / 3.0, places=12)
        self.assertAlmostEqual(m["boundary_hit_fraction"], 0.0, places=12)
        self.assertEqual(m["decision"], "unreliable")  # rel_std 0.125 > 0.10

    def test_criterion_boundaries(self):
        # Exactly at truth: reliable.
        m = inf.compute_metrics(np.full(50, inf.TRUE_T2_US))
        self.assertEqual(m["decision"], "reliable")
        # Relative bias 12.5% -> unreliable.
        self.assertEqual(inf.compute_metrics(np.full(50, 90.0))["decision"], "unreliable")
        # Boundary hits > 5% -> detected and unreliable.
        boundary = np.full(100, inf.TRUE_T2_US)
        boundary[:10] = inf.T2_GRID[0]   # 10% at the grid minimum
        mb = inf.compute_metrics(boundary)
        self.assertAlmostEqual(mb["boundary_hit_fraction"], 0.10, places=12)
        self.assertEqual(mb["decision"], "unreliable")


if __name__ == "__main__":
    unittest.main(verbosity=2)

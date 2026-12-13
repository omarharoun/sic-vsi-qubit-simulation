"""Unit tests for the illustrative RT V_Si echo-envelope model.

Run (from this directory)::

    python3 -m unittest -v test_rt_vsi_echo

Uses only the standard library plus NumPy (SciPy/pytest are not required).
"""

from __future__ import annotations

import filecmp
import os
import tempfile
import unittest

import numpy as np

import rt_vsi_echo as model
import export_scenarios as export


class TestZeroModulation(unittest.TestCase):
    def test_amplitude_zero_means_no_modulation(self):
        tau = np.linspace(0.0, 200.0, 401)
        mod = model.NuclearSpinModulation(amplitude=0.0)
        res = model.simulate(tau, 68.0, modulation=mod)
        np.testing.assert_allclose(res["modulation"], 1.0, rtol=0, atol=0)
        np.testing.assert_allclose(res["echo"], res["envelope"], rtol=0, atol=0)

    def test_frequency_zero_also_gives_no_modulation(self):
        tau = np.linspace(0.0, 50.0, 101)
        mod = model.NuclearSpinModulation(amplitude=0.7, frequency_mhz=0.0)
        # sin(0) = 0 everywhere -> M == 1 even with non-zero amplitude.
        np.testing.assert_allclose(mod.values(tau), 1.0, rtol=0, atol=0)


class TestExponentialLimit(unittest.TestCase):
    def test_stretch_one_is_pure_exponential(self):
        tau = np.linspace(0.0, 100.0, 201)
        t2 = 25.0
        env = model.coherence_envelope(tau, t2, stretch=1.0)
        np.testing.assert_allclose(env, np.exp(-tau / t2), rtol=1e-15, atol=1e-15)

    def test_envelope_zero_time_is_unity(self):
        env = model.coherence_envelope(np.array([0.0]), 12.0, stretch=1.0)
        self.assertAlmostEqual(float(env[0]), 1.0, places=15)

    def test_envelope_monotone_decreasing(self):
        tau = np.linspace(0.0, 200.0, 2001)
        env = model.coherence_envelope(tau, 40.0, stretch=1.0)
        self.assertTrue(np.all(np.diff(env) <= 0.0))

    def test_stretch_greater_than_one_is_not_exponential(self):
        tau = np.array([10.0, 20.0, 30.0])
        env1 = model.coherence_envelope(tau, 20.0, stretch=1.0)
        env2 = model.coherence_envelope(tau, 20.0, stretch=2.0)
        self.assertFalse(np.allclose(env1, env2))


class TestPhysicalBounds(unittest.TestCase):
    def test_echo_and_factors_bounded(self):
        tau = np.linspace(0.0, 200.0, 501)
        scenario = model.FieldT2Scenario()
        for field in [0.0, 5.0, 17.0, 34.9, 68.0, 120.0]:
            for amp in [0.0, 0.5, 1.0]:
                for damp in [None, 50.0]:
                    mod = model.NuclearSpinModulation(
                        amplitude=amp, frequency_mhz=0.7, damping_us=damp
                    )
                    res = model.simulate(tau, field, scenario=scenario, modulation=mod)
                    env = res["envelope"]
                    m = res["modulation"]
                    echo = res["echo"]
                    self.assertTrue(np.all(env > 0.0) and np.all(env <= 1.0))
                    self.assertTrue(np.all(m >= 1.0 - amp - 1e-12) and np.all(m <= 1.0 + 1e-12))
                    self.assertTrue(np.all(echo >= 0.0) and np.all(echo <= 1.0))
                    self.assertAlmostEqual(float(echo[0]), 1.0, places=12)

    def test_field_clamping_no_extrapolation(self):
        scenario = model.FieldT2Scenario(field_ref_mt=68.0, t2_at_ref_us=80.0, t2_at_low_field_us=8.0)
        self.assertAlmostEqual(float(scenario.t2_us(0.0)), 8.0, places=12)
        self.assertAlmostEqual(float(scenario.t2_us(68.0)), 80.0, places=12)
        # Beyond the reference field the value is clamped (no extrapolation).
        self.assertAlmostEqual(float(scenario.t2_us(500.0)), 80.0, places=12)


class TestSyntheticReproducibility(unittest.TestCase):
    def test_repeated_computation_is_identical(self):
        tau = np.linspace(0.0, 150.0, 301)
        mod = model.NuclearSpinModulation(amplitude=0.4, frequency_mhz=0.6, damping_us=80.0)
        a = model.simulate(tau, 42.0, modulation=mod)
        b = model.simulate(tau, 42.0, modulation=mod)
        self.assertTrue(np.array_equal(a["echo"], b["echo"]))
        self.assertTrue(np.array_equal(a["envelope"], b["envelope"]))
        self.assertTrue(np.array_equal(a["modulation"], b["modulation"]))

    def test_export_is_byte_identical_across_runs(self):
        with tempfile.TemporaryDirectory() as d1, tempfile.TemporaryDirectory() as d2:
            p1 = export.export(d1)
            p2 = export.export(d2)
            for key in ("long_csv", "summary_csv", "metadata_json"):
                self.assertTrue(
                    filecmp.cmp(p1[key], p2[key], shallow=False),
                    f"{key} differs between runs",
                )

    def test_export_artifacts_exist_and_have_disclaimer(self):
        with tempfile.TemporaryDirectory() as d:
            paths = export.export(d)
            for path in paths.values():
                self.assertTrue(os.path.exists(path))
            with open(paths["long_csv"]) as fh:
                first = fh.readline()
            self.assertIn("ILLUSTRATIVE", first)
            self.assertIn("NOT HARDWARE CALIBRATION", first)


class TestParameterValidation(unittest.TestCase):
    def test_invalid_modulation_amplitude(self):
        with self.assertRaises(ValueError):
            model.NuclearSpinModulation(amplitude=1.5)
        with self.assertRaises(ValueError):
            model.NuclearSpinModulation(amplitude=-0.1)

    def test_invalid_frequency_and_damping(self):
        with self.assertRaises(ValueError):
            model.NuclearSpinModulation(frequency_mhz=-1.0)
        with self.assertRaises(ValueError):
            model.NuclearSpinModulation(damping_us=0.0)

    def test_invalid_t2_and_stretch(self):
        with self.assertRaises(ValueError):
            model.FieldT2Scenario(t2_at_ref_us=0.0)
        with self.assertRaises(ValueError):
            model.coherence_envelope(np.array([1.0]), 10.0, stretch=0.0)

    def test_negative_field_and_time_rejected(self):
        with self.assertRaises(ValueError):
            model.FieldT2Scenario().t2_us(-1.0)
        with self.assertRaises(ValueError):
            model.coherence_envelope(np.array([-1.0]), 10.0)


class TestWidmannSeparation(unittest.TestCase):
    def test_reference_is_bounds_only(self):
        ref = model.widmann_reference()
        self.assertEqual(ref["t1_us"], 500.0)
        self.assertEqual(ref["coherence_revival_lower_bound_us"], 160.0)
        self.assertEqual(ref["t1_derived_upper_limit_estimate_us"], 1000.0)
        self.assertFalse(ref["t2_measured"])
        self.assertIsNone(ref["conclusive_t2"])
        self.assertTrue(ref["not_for_vsi_fit"])

    def test_vsi_curves_independent_of_widmann_constants(self):
        tau = np.linspace(0.0, 120.0, 241)
        mod = model.NuclearSpinModulation(amplitude=0.3, frequency_mhz=0.5)
        baseline = model.simulate(tau, 68.0, modulation=mod)["echo"]

        saved = (
            model.WIDMANN_T1_US,
            model.WIDMANN_REVIVAL_LOWER_BOUND_US,
            model.WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US,
        )
        try:
            model.WIDMANN_T1_US = 12345.0
            model.WIDMANN_REVIVAL_LOWER_BOUND_US = 1.0
            model.WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US = 42.0
            changed = model.simulate(tau, 68.0, modulation=mod)["echo"]
        finally:
            (
                model.WIDMANN_T1_US,
                model.WIDMANN_REVIVAL_LOWER_BOUND_US,
                model.WIDMANN_T2_UPPER_LIMIT_ESTIMATE_US,
            ) = saved
        self.assertTrue(np.array_equal(baseline, changed))


if __name__ == "__main__":
    unittest.main(verbosity=2)

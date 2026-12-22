import unittest

import numpy as np

from evo_sim.drift import drift_summary, simulate_drift


class DriftTests(unittest.TestCase):
    def test_absorbing_boundaries(self):
        for frequency, expected in ((0, "lost"), (1, "fixed")):
            with self.subTest(frequency=frequency):
                counts = simulate_drift(10, frequency, 8, 2, np.random.default_rng(7))
                np.testing.assert_array_equal(counts, np.full((2, 9), frequency * 20))
                self.assertEqual(drift_summary(counts, 10)[0], (1, expected, 0, frequency))

    def test_zero_generations_preserves_initial_state(self):
        counts = simulate_drift(5, 0.25, 0, 2, np.random.default_rng(7))
        np.testing.assert_array_equal(counts, [[3], [3]])
        self.assertEqual(drift_summary(counts, 5), [
            (1, "segregating", None, 0.3), (2, "segregating", None, 0.3),
        ])

    def test_first_absorbing_generation(self):
        counts = np.array([[2, 4, 4], [2, 1, 0], [2, 1, 2]])
        self.assertEqual(drift_summary(counts, 2), [
            (1, "fixed", 1, 1.0), (2, "lost", 2, 0.0), (3, "segregating", None, 0.5),
        ])

    def test_seed_and_initial_frequency_rounding(self):
        first = simulate_drift(5, 0.25, 20, 3, np.random.default_rng(9))
        second = simulate_drift(5, 0.25, 20, 3, np.random.default_rng(9))
        np.testing.assert_array_equal(first, second)
        np.testing.assert_array_equal(first[:, 0], [3, 3, 3])
        self.assertTrue(np.all((first >= 0) & (first <= 10)))

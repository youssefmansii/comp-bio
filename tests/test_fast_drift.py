import unittest

import numpy as np

from evo_sim.fast_drift import backends, simulate_drift_fast


class FastDriftTests(unittest.TestCase):
    def test_every_backend_gives_the_same_counts(self):
        # Sizes cover full and partly used groups of eight copies.
        for size, frequency, generations, replicates in (
            (1, 0.5, 20, 5), (3, 0.4, 30, 10), (25, 0.4, 60, 12), (101, 0.7, 20, 4), (6, 0, 5, 2), (6, 1, 5, 2),
        ):
            runs = [
                simulate_drift_fast(size, frequency, generations, replicates, np.random.default_rng(42), backend)
                for backend in backends()
            ]
            for run in runs:
                with self.subTest(size=size, frequency=frequency):
                    np.testing.assert_array_equal(run, runs[0])

    def test_known_counts_on_every_computer(self):
        counts = simulate_drift_fast(5, 0.4, 8, 2, np.random.default_rng(42))
        np.testing.assert_array_equal(counts, [[4, 3, 1, 1, 0, 0, 0, 0, 0], [4, 3, 1, 0, 0, 0, 0, 0, 0]])

    def test_one_generation_has_the_binomial_mean_and_variance(self):
        counts = simulate_drift_fast(25, 0.4, 1, 20000, np.random.default_rng(3))[:, 1]
        self.assertAlmostEqual(counts.mean(), 50 * 0.4, delta=0.12)
        self.assertAlmostEqual(counts.var(), 50 * 0.4 * 0.6, delta=0.6)

    def test_rejects_bad_settings(self):
        for settings in ((0, 0.4, 5, 1), (5, 2, 5, 1), (5, 0.4, 5, 0)):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                simulate_drift_fast(*settings, np.random.default_rng(1))

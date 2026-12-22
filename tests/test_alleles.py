from pathlib import Path
import unittest

import demes
import numpy as np

from evo_sim.alleles import Allele, load_alleles, select_and_mutate
from evo_sim.demography import Demography
from evo_sim.simulator import simulate_demes


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class AlleleTests(unittest.TestCase):
    def test_selection_orders_equal_starting_counts(self):
        result = select_and_mutate(
            np.array([10, 10, 10]), np.array([1.0, 1.02, 0.995]), np.zeros(2), np.zeros(2),
        )
        self.assertGreater(result[1], result[0])
        self.assertGreater(result[0], result[2])
        self.assertAlmostEqual(sum(result), 1)

    def test_mutation_is_simultaneous(self):
        result = select_and_mutate(
            np.array([50, 30, 20]), np.ones(3), np.array([0.1, 0.2]), np.array([0.4, 0.5]),
        )
        np.testing.assert_allclose(result, [0.57, 0.23, 0.20])

    def test_introduction_gates_mutation_and_seeds_only_the_origin(self):
        graph = demes.loads("""
time_units: generations
demes:
  - name: A
    epochs: [{start_size: 20}]
  - name: B
    epochs: [{start_size: 20}]
""")
        allele = Allele("X", "A", 2, copies=2, from_wild=1)
        records = simulate_demes(Demography(graph), [allele], 1, np.random.default_rng(7), start=3)
        counts = {(time, deme): values.tolist() for _, time, deme, _, values in records}
        self.assertEqual(counts[3, "A"], [40, 0])
        self.assertEqual(counts[2, "A"], [38, 2])
        self.assertEqual(counts[2, "B"], [40, 0])
        self.assertEqual(counts[1, "B"], [0, 40])

    def test_example_repeats_with_seed_and_conserves_counts(self):
        model = Demography.load(EXAMPLES / "split_and_merge.yaml")
        alleles = load_alleles(EXAMPLES / "alleles.json")
        def run():
            return [
                (replicate, time, deme, size, counts.tolist())
                for replicate, time, deme, size, counts in
                simulate_demes(model, alleles, 2, np.random.default_rng(13))
            ]

        rows = run()
        self.assertEqual(rows, run())
        self.assertTrue(all(sum(counts) == 2 * size for _, _, _, size, counts in rows))

    def test_rejects_forward_mutation_rates_over_one(self):
        model = Demography.load(EXAMPLES / "split_and_merge.yaml")
        alleles = [
            Allele("X", "Present", 5, from_wild=0.6),
            Allele("Y", "Present", 4, from_wild=0.5),
        ]
        with self.assertRaisesRegex(ValueError, "at most 1"):
            list(simulate_demes(model, alleles, 1, np.random.default_rng(7)))

    def test_rejects_introduction_into_absent_deme(self):
        model = Demography.load(EXAMPLES / "split_and_merge.yaml")
        allele = Allele("X", "Present", 50)
        with self.assertRaisesRegex(ValueError, "absent"):
            list(simulate_demes(model, [allele], 1, np.random.default_rng(7)))

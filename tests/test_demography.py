from pathlib import Path
import unittest
import warnings

import demes

from evo_sim.demography import Demography


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class DemographyTests(unittest.TestCase):
    def setUp(self):
        self.model = Demography.load(EXAMPLES / "split_and_merge.yaml")

    def weights_at(self, time):
        return self.model.parent_weights(time, self.model.sizes_at(time), self.model.sizes_at(time - 1))

    def test_split_and_merge(self):
        self.assertEqual(self.model.sizes_at(60), {"Ancestral": 60})
        self.assertEqual(set(self.model.sizes_at(59)), {"East", "West"})
        self.assertEqual(self.weights_at(60), {
            "East": {"Ancestral": 1.0}, "West": {"Ancestral": 1.0},
        })
        self.assertEqual(self.weights_at(15), {"Present": {"East": 0.65, "West": 0.35}})
        self.assertEqual(self.model.sizes_at(0), {"Present": 100})

    def test_growth_and_years(self):
        model = Demography.load(EXAMPLES / "bottleneck.yaml")
        self.assertEqual(model.default_start, 41)
        self.assertEqual(model.sizes_at(40), {"Mainland": 300})
        self.assertEqual(model.sizes_at(39), {"Mainland": 30})
        self.assertEqual(model.sizes_at(10), {"Mainland": 95})
        self.assertEqual(model.sizes_at(0), {"Mainland": 300})

    def test_migration_window_and_pulse(self):
        self.assertEqual(self.weights_at(50)["West"], {"West": 1.0})
        self.assertEqual(self.weights_at(49)["West"], {"West": 0.98, "East": 0.02})
        self.assertAlmostEqual(self.weights_at(25)["West"]["East"], 0.265)
        self.assertEqual(self.weights_at(20)["West"], {"West": 0.98, "East": 0.02})
        self.assertEqual(self.weights_at(19)["West"], {"West": 1.0})

    def test_same_time_pulses_follow_file_order(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Multiple pulses.*", category=UserWarning)
            graph = demes.loads("""
time_units: generations
demes:
  - name: A
    epochs: [{start_size: 20}]
  - name: B
    epochs: [{start_size: 20}]
  - name: C
    epochs: [{start_size: 20}]
pulses:
  - {sources: [A], dest: C, time: 5, proportions: [0.25]}
  - {sources: [B], dest: C, time: 5, proportions: [0.20]}
""")
        model = Demography(graph)
        weights = model.parent_weights(5, model.sizes_at(5), model.sizes_at(4))["C"]
        self.assertAlmostEqual(weights["A"], 0.2)
        self.assertAlmostEqual(weights["B"], 0.2)
        self.assertAlmostEqual(weights["C"], 0.6)

    def test_pulse_at_foundation_can_use_ending_deme(self):
        graph = demes.loads("""
time_units: generations
demes:
  - name: Parent
    epochs: [{start_size: 20}]
  - name: Source
    epochs: [{start_size: 20, end_time: 5}]
  - name: Child
    start_time: 5
    ancestors: [Parent]
    epochs: [{start_size: 20}]
pulses:
  - {sources: [Source], dest: Child, time: 5, proportions: [0.25]}
""")
        model = Demography(graph)
        weights = model.parent_weights(5, model.sizes_at(5), model.sizes_at(4))
        self.assertEqual(weights["Child"], {"Parent": 0.75, "Source": 0.25})

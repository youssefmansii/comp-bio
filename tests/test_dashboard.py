import json
from pathlib import Path
import re
import tempfile
import unittest

from evo_sim.dashboard import MAX_REPLICATES, write_dashboard


def page_data(page):
    """Read back the data that the page draws."""
    text = page.read_text(encoding="utf-8")
    return json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', text, re.S)[1])


class DashboardTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)

    def write(self, name, *lines):
        (self.folder / name).write_text("\n".join(lines) + "\n", encoding="utf-8")

    def test_drift_page_matches_the_csv(self):
        self.write("frequencies.csv", "replicate,generation,copies,frequency",
                   "1,0,2,0.5", "1,1,4,1.0", "2,0,2,0.5", "2,1,0,0.0")
        self.write("summary.csv", "replicate,status,first_fixed_or_lost_generation,final_frequency",
                   "1,fixed,1,1.0", "2,lost,1,0.0")
        data = page_data(write_dashboard(self.folder, "drift", "Two runs"))
        self.assertEqual([card[0] for card in data["cards"]], [1, 1, 0, 1])
        self.assertEqual([line["v"] for line in data["panels"][0]["lines"]], [[0.5, 1.0], [0.5, 0.0]])
        self.assertEqual([line["s"] for line in data["panels"][0]["lines"]], ["Fixed", "Lost"])

    def test_demes_page_keeps_times_sizes_and_unusual_names(self):
        name = "</script><b>A"
        self.write("frequencies.csv", "replicate,time_ago,deme,population_size,allele,copies,frequency",
                   f"1,3,Old,5,{name},10,1.0", f"1,2,New,6,{name},12,1.0", f"1,1,New,8,{name},16,1.0")
        data = page_data(write_dashboard(self.folder, "demes", "Two populations"))
        self.assertEqual(data["series"], [name])
        self.assertEqual((data["x0"], data["steps"]), (3, 2))
        self.assertEqual(data["sizes"], [{"name": "Old", "x": 3, "v": [5]}, {"name": "New", "x": 2, "v": [6, 8]}])

    def test_large_runs_show_a_limited_number_of_replicates(self):
        total = MAX_REPLICATES + 5
        self.write("frequencies.csv", "replicate,generation,copies,frequency",
                   *(f"{number},0,2,0.5" for number in range(1, total + 1)))
        self.write("summary.csv", "replicate,status,first_fixed_or_lost_generation,final_frequency",
                   *(f"{number},segregating,,0.5" for number in range(1, total + 1)))
        data = page_data(write_dashboard(self.folder, "drift", "Many runs"))
        self.assertEqual(len(data["panels"][0]["lines"]), MAX_REPLICATES)
        self.assertEqual(data["cards"][2][0], total)
        self.assertIn(f"first {MAX_REPLICATES} of {total}", data["sub"])

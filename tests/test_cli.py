import csv
from contextlib import redirect_stderr
import io
from pathlib import Path
import tempfile
import unittest

from evo_sim.cli import main


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class CliTests(unittest.TestCase):
    def test_drift_outputs(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            main([
                "drift", "--size", "10", "--frequency", "1", "--generations", "4",
                "--replicates", "2", "--seed", "13", "--out", str(output),
            ])
            with (output / "summary.csv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual([row["status"] for row in rows], ["fixed", "fixed"])
            self.assertTrue((output / "frequencies.png").read_bytes().startswith(b"\x89PNG"))

    def test_negative_seed_fails_without_writing_results(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "invalid"
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as result:
                main([
                    "drift", "--size", "10", "--frequency", "0.4", "--generations", "4",
                    "--seed", "-1", "--out", str(output),
                ])
            self.assertEqual(result.exception.code, 2)
            self.assertFalse(output.exists())

    def test_html_option_adds_a_page_without_changing_the_csv(self):
        with tempfile.TemporaryDirectory() as temporary:
            plain, page = Path(temporary) / "plain", Path(temporary) / "page"
            for output, extra in ((plain, []), (page, ["--html"])):
                main([
                    "demes", str(EXAMPLES / "split_and_merge.yaml"), "--alleles", str(EXAMPLES / "alleles.json"),
                    "--seed", "13", "--out", str(output), *extra,
                ])
            self.assertFalse((plain / "dashboard.html").exists())
            self.assertTrue((page / "dashboard.html").exists())
            self.assertEqual((plain / "frequencies.csv").read_bytes(), (page / "frequencies.csv").read_bytes())

    def test_demes_outputs(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            main([
                "demes", str(EXAMPLES / "split_and_merge.yaml"), "--alleles", str(EXAMPLES / "alleles.json"),
                "--replicates", "2", "--seed", "13", "--out", str(output),
            ])
            with (output / "frequencies.csv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual({row["allele"] for row in rows}, {"wild", "A", "B", "C"})
            self.assertTrue(any(row["deme"] == "Present" and row["time_ago"] == "0" for row in rows))
            self.assertTrue((output / "frequencies.png").read_bytes().startswith(b"\x89PNG"))

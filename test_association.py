import csv
import tempfile
import unittest
from pathlib import Path

from association import ASSAYS, FIELDS, associate

CANDIDATE = {"circ": "hsa_circ_0000001", "mir": "hsa-miR-21-5p", "gene": "GENE"}


def records(histology="LUAD", shift=0):
    rows = []
    for i in range(12):
        for role, feature in CANDIDATE.items():
            value = -i if role == "mir" else i
            rows.append(dict(cohort="example", histology=histology,
                             patient=f"privatepatient{i+shift}", specimen=f"privatespecimen{i+shift}",
                             sample_type="primary_tumor", assay=ASSAYS[role],
                             feature=feature, value=str(value)))
    return rows


class AssociationTests(unittest.TestCase):
    def analyze(self, rows, candidates=None):
        with tempfile.TemporaryDirectory() as dirname:
            path = Path(dirname) / "input.csv"
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=sorted(FIELDS))
                writer.writeheader()
                writer.writerows(rows)
            return associate(candidates or [CANDIDATE], path)

    def test_rank_matching_adjustment_and_deduplication(self):
        data = records()
        data.reverse()
        result = self.analyze(data, [CANDIDATE, CANDIDATE])
        self.assertEqual(result["summary"]["planned"], 3)
        for row in result["tests"]:
            self.assertEqual(row["n"], 12)
            self.assertEqual(row["rho"], -1 if "mir" in (row["left_type"], row["right_type"]) else 1)
            self.assertLess(row["q"], .05)
            self.assertGreaterEqual(row["q"], row["p"])
        self.assertNotIn("privatepatient", str(result))
        self.assertNotIn("privatespecimen", str(result))

    def test_separate_histologies_missing_measurements_and_ties(self):
        rows = records()[:21] + records("LUSC", 100)
        for row in rows:
            if row["assay"] == ASSAYS["gene"]:
                row["value"] = "1"
        result = self.analyze(rows)
        self.assertEqual(result["summary"]["planned"], 6)
        self.assertEqual(result["summary"]["tested"], 1)
        self.assertEqual({t["status"] for t in result["tests"]},
                         {"tested", "constant_feature", "insufficient_pairs"})
        tested = next(t for t in result["tests"] if t["status"] == "tested")
        self.assertAlmostEqual(tested["q"], tested["p"]*6)

    def test_reject_duplicate_multiple_specimens_and_proxy(self):
        rows = records()
        for bad in (rows[0], dict(rows[0], specimen="other"),
                    dict(rows[0], assay="inferred_activity")):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    self.analyze(rows + [bad])

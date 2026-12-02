import csv
import tempfile
import unittest
from pathlib import Path

from discover import discover


class DiscoveryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.left = ["hsa_circ_0000001", "GENEA", "hsa-let-7a-5p", "predicted", "LUAD", "fixture1"]
        self.right = ["hsa-let-7a-5p", "GENEB", "experimental", "luad", "fixture2"]

    def run_graph(self, left, right):
        paths = []
        for name, header, rows in [
            ("circ.csv", "circ host mir evidence context source", left),
            ("targets.csv", "mir gene evidence context source", right),
        ]:
            path = self.directory / name
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(header.split())
                writer.writerows(rows)
            paths.append(path)
        return discover(*paths)

    def test_deduplicates_joins_retains_sources_and_context(self):
        another = self.left[:-1] + ["fixture3"]
        second = self.right[:1] + ["GENEC", "curated", "LUSC", "fixture4"]
        result = self.run_graph([self.left, self.left, another], [second, self.right])
        first, other = result["candidates"]
        self.assertEqual(first["gene"], "GENEB")
        self.assertEqual(len(first["circ_mir_evidence"]), 2)
        self.assertEqual(first["shared_contexts"], ["luad"])
        self.assertEqual(other["context_status"], "cross_context")

    def test_unknown_context_is_unresolved(self):
        left = self.left.copy()
        right = self.right.copy()
        left[-2] = right[-2] = "unknown"
        self.assertEqual(self.run_graph([left], [right])["candidates"][0]["context_status"], "unresolved")

    def test_all_original_nodes_and_mismatched_arms_excluded(self):
        old_host = self.left[:1] + ["FNDC3B"] + self.left[2:]
        old_target = self.right[:1] + ["MCM5"] + self.right[2:]
        old_mir = "hsa-miR-885-3p"
        old_arm = self.left[:2] + [old_mir] + self.left[3:]
        right_old = [old_mir] + self.right[1:]
        wrong_arm = ["hsa-let-7a-3p"] + self.right[1:]
        new_circ = ["GRCh38:chrX:120-130:-"] + self.left[1:]
        result = self.run_graph([new_circ, old_host, old_arm[:1] + ["FNDC3B"] + old_arm[2:]],
                                [old_target, right_old, wrong_arm])
        self.assertEqual(result["candidates"], [])
        self.assertEqual(result["excluded_rows"], {"circ": 2, "target": 2})

    def test_invalid_inputs_fail_closed(self):
        for index, value in [(0, "circGENEA"), (0, "GRCh38:chr1:25-25:+"), (2, "hsa-miR-885"),
                             (3, "true"), (5, "")]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                edited = self.left.copy()
                edited[index] = value
                self.run_graph([edited], [self.right])
        with self.assertRaisesRegex(ValueError, "conflicting host"):
            self.run_graph([self.left, self.left[:1] + ["OTHER"] + self.left[2:]], [self.right])


if __name__ == "__main__":
    unittest.main()

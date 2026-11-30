import tempfile
import unittest
from pathlib import Path

from homobench.models import Hit, load_dataset, normalize_hits
from homobench.tasks import evaluate_tasks


class ApplicationMetricsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.write("queries.fasta", ">q\nACDEFGHIKL\n>v\nMNPQRSTVWY\n")
        self.write("targets.fasta", ">a\nACDEFGHIKL\n>b\nMNPQRSTVWY\n>c\nAAAAACCCCC\n")
        self.write("queries.tsv", "query\tfamily\tsplit\nq\tf1\ttest\nv\tf2\tvalidation\n")
        self.write("labels.tsv", "query\ttarget\tlabel\nq\ta\tpositive\nq\tb\tnegative\n")

    def write(self, filename, text):
        (self.root / filename).write_text(text, encoding="utf-8")

    def test_architecture_can_disagree_with_homology(self):
        self.write("architecture.tsv", "query\ttarget\tlabel\nq\ta\tnegative\n")
        dataset = load_dataset(self.root)
        hits = normalize_hits(dataset, [Hit("q", "a", 10), Hit("q", "c", 5)])
        result = evaluate_tasks(dataset, hits, (2,))["architecture"]["at_k"]["2"]
        self.assertEqual((result["positive"], result["negative"], result["unknown"]), (0, 1, 1))

    def test_domain_coordinates_require_both_sides(self):
        self.write("domains.tsv", "query\ttarget\tqstart\tqend\ttstart\ttend\nq\ta\t1\t4\t2\t5\n")
        dataset = load_dataset(self.root)
        hits = normalize_hits(dataset, [Hit("q", "a", 10, 1, 4, 2, 6), Hit("q", "b", 5), Hit("q", "c", 3)])
        stats = evaluate_tasks(dataset, hits, (3,))["domain_localization"]["at_k"]["3"]
        self.assertEqual(stats["correct"], 1)
        self.assertEqual(stats["query_mean_iou"], 1)
        self.assertEqual(stats["target_mean_iou"], 0.8)
        self.assertEqual(stats["incorrect"], 1)
        self.assertEqual(stats["unjudged"], 1)
        self.assertEqual(stats["judged_pair_f1"], 2 / 3)

    def test_no_coordinates_and_empty_evidence(self):
        dataset = load_dataset(self.root)
        self.assertEqual(evaluate_tasks(dataset, [], (2,)), {})
        self.write("domains.tsv", "query\ttarget\tqstart\tqend\ttstart\ttend\nq\ta\t1\t4\t2\t5\n")
        stats = evaluate_tasks(
            dataset, [Hit("q", "a", 10)], (1,),
        )["domain_localization"]["at_k"]["1"]
        self.assertEqual(stats["coordinates_unavailable_on_known_pair"], 1)
        self.assertEqual(stats["missed_domain_pairs"], 1)
        self.assertEqual(stats["judged_pair_f1"], 0)


if __name__ == "__main__":
    unittest.main()

import tempfile
import unittest
from pathlib import Path

from homobench.models import Hit, dataset_digest, load_dataset, normalize_hits, read_hits, write_hits


class DatasetTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "queries.fasta").write_text(">q\nACDE\n", encoding="utf-8")
        (self.root / "targets.fasta").write_text(">q\nACDE\n>t\nFGHI\n", encoding="utf-8")
        (self.root / "labels.tsv").write_text("query\ttarget\tlabel\nq\tt\tpositive\n", encoding="utf-8")

    def test_standardized_hits_round_trip(self):
        dataset = load_dataset(self.root)
        best = Hit("q", "t", 5, 1, 4, 1, 4)
        hits = normalize_hits(dataset, [Hit("q", "q", 10), Hit("q", "t", 3), best])
        path = self.root / "hits.tsv"
        write_hits(path, hits)
        self.assertEqual(list(read_hits(path)), [best])

    def test_digest_includes_evidence(self):
        initial = dataset_digest(load_dataset(self.root))
        (self.root / "function.tsv").write_text("query\ttarget\tlabel\nq\tt\tnegative\n", encoding="utf-8")
        self.assertNotEqual(dataset_digest(load_dataset(self.root)), initial)

    def test_rejects_alignment_coordinates_beyond_lengths(self):
        with self.assertRaisesRegex(ValueError, "alignment interval"):
            normalize_hits(load_dataset(self.root), [Hit("q", "t", 1, 1, 5)])


if __name__ == "__main__":
    unittest.main()

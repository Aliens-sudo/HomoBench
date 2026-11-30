import tempfile
import unittest
from pathlib import Path

from homobench.models import Hit
from homobench.rep_workers import _clean_fasta
from homobench.representation import _erast_hits, _numeric_hits


class RepresentationOutputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_numeric_hits_use_query_and_target_ids(self):
        path = self.root / "rankings.tsv"
        path.write_text("q1\tt2\t0.25\nq1\tt1\t-0.5\n", encoding="utf-8")
        self.assertEqual(list(_numeric_hits(path)), [Hit("q1", "t2", 0.25), Hit("q1", "t1", -0.5)])

    def test_erast_rank_with_self_and_duplicate(self):
        path = self.root / "rankings.jsonl"
        path.write_text('{"query":"q","res":["q","t2","t2","t1"]}\n', encoding="utf-8")
        self.assertEqual(
            list(_erast_hits(path, ("q",), ("q", "t1", "t2"))),
            [Hit("q", "t2", -1.0), Hit("q", "t1", -2.0)],
        )

    def test_erast_missing_candidate_is_an_error(self):
        path = self.root / "rankings.jsonl"
        path.write_text('{"query":"q","res":["t1"]}\n', encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "invalid ERAST query ranking"):
            list(_erast_hits(path, ("q",), ("t1", "t2")))

    def test_normalized_fasta_preserves_ids_and_residue_order(self):
        raw = self.root / "raw.fasta"
        cooked = self.root / "cooked.fasta"
        raw.write_text(">abc protein description\nac\nGH\n\n>x2\nkIi\n", encoding="utf-8")
        _clean_fasta(raw, cooked)
        self.assertEqual(cooked.read_text(encoding="utf-8"), ">abc\nACGH\n>x2\nKII\n")

import contextlib
import importlib.util
import io
import pickle
import tempfile
import unittest
from pathlib import Path


@unittest.skipUnless(importlib.util.find_spec("numpy"), "NumPy only required for descriptor scoring")
class StructuralDescriptorTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)

    def write_descriptors(self, side, filename, descriptors):
        batch = self.work / side / "batch-000000"
        pdbs = batch / "pdb"
        pdbs.mkdir(parents=True)
        for name in descriptors:
            (pdbs / name).touch()
        with (batch / filename).open("wb") as stream:
            pickle.dump(descriptors, stream)

    def test_grasr_uses_library_maximum_length_and_descending_score(self):
        from homobench._rep_structure_worker import _score

        filename = "query_descriptors.pkl"
        self.write_descriptors("queries", filename, {"q.pdb": [1, 0, 100]})
        self.write_descriptors(
            "targets", filename, {"t1.pdb": [0, 1, 100], "t2.pdb": [0, 1, 200]},
        )
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            _score("GraSR", self.work)
        rows = [line.split("\t") for line in output.getvalue().splitlines()]
        self.assertEqual([row[:2] for row in rows], [["q", "t1"], ["q", "t2"]])
        self.assertAlmostEqual(float(rows[0][2]), -1.0)
        self.assertAlmostEqual(float(rows[1][2]), -2 / 3)

    def test_foldexplorer_uses_cosine_similarity(self):
        from homobench._rep_structure_worker import _score

        filename = "descriptors.pkl"
        self.write_descriptors("queries", filename, {"q.pdb": [2, 0]})
        self.write_descriptors("targets", filename, {"a.pdb": [1, 0], "b.pdb": [-2, 0]})
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            _score("FoldExplorer", self.work)
        self.assertEqual(output.getvalue(), "q\ta\t1.0\nq\tb\t-1.0\n")

    def test_missing_descriptor_is_error(self):
        from homobench._rep_structure_worker import _read_descriptors

        filename = "query_descriptors.pkl"
        self.write_descriptors("queries", filename, {"q.pdb": [1, 2, 3]})
        (self.work / "queries" / "batch-000000" / "pdb" / "missing.pdb").touch()
        with self.assertRaisesRegex(ValueError, "missing.pdb"):
            _read_descriptors(self.work / "queries", filename)

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from homobench.__main__ import ADAPTERS, main
from homobench.models import Hit


class WorkflowTest(unittest.TestCase):
    def test_one_method_failure_keeps_other_results_and_fails_command(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            dataset = path / "data"
            dataset.mkdir()
            (dataset / "queries.fasta").write_text(">q\nACDE\n", encoding="utf-8")
            (dataset / "targets.fasta").write_text(">t\nACDK\n", encoding="utf-8")
            (dataset / "labels.tsv").write_text("query\ttarget\tlabel\nq\tt\tpositive\n", encoding="utf-8")
            working = Mock()
            working.search.return_value = [Hit("q", "t", 4, 1, 4, 1, 4)]
            broken = Mock()
            broken.deploy.side_effect = RuntimeError("missing test executable")
            output, diagnostics = io.StringIO(), io.StringIO()
            args = [
                "all", "--dataset-dir", str(dataset), "--workspace", str(path / "workspace"),
                "--methods", "TMvec", "BLAST", "--k", "1",
            ]
            with (
                patch.dict(ADAPTERS, {"TMvec": broken, "BLAST": working}),
                contextlib.redirect_stdout(output),
                contextlib.redirect_stderr(diagnostics),
            ):
                self.assertEqual(main(args), 1)
            summary = json.loads(Path(output.getvalue().strip()).read_text(encoding="utf-8"))
            tmvec = summary["methods"]["TMvec"]
            blast = summary["methods"]["BLAST"]
            self.assertEqual((tmvec["status"], tmvec["stage"]), ("failed", "deploy"))
            self.assertEqual(blast["status"], "ok")
            metrics = json.loads(Path(blast["metrics"]).read_text(encoding="utf-8"))
            self.assertEqual(metrics["metrics"]["at_k"]["1"]["positive"], 1)
            self.assertIn("missing test executable", diagnostics.getvalue())
            self.assertTrue(Path(summary["comparison_tsv"]).is_file())


if __name__ == "__main__":
    unittest.main()

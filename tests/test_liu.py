import gzip
import os
import tempfile
import unittest
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from homobench import data, liu
from homobench.models import load_dataset, read_rows


def classification_fixture():
    rows = []
    for class_id in (1, 2, 3):
        for group in range(1, 6):
            for member in (1, 2, 3):
                identifier = f"1{class_id}{group}{member}A00"
                rows.append(f"{identifier} {class_id} 10 20 {group}")
    return "\n".join(rows)


class LiuCathTest(unittest.TestCase):
    def test_subset_has_disjoint_query_and_target_ids_and_family_splits(self):
        rows = classification_fixture().splitlines()
        classes = liu._read_cath(rows)
        splits, targets = liu._subset(classes)
        self.assertEqual((splits, targets), liu._subset(liu._read_cath(reversed(rows))))
        self.assertEqual(len(splits), 12)
        self.assertEqual(len(targets), 24)
        self.assertEqual(sum(value == "validation" for value in splits.values()), 3)
        self.assertFalse(set(splits) & set(targets))
        self.assertEqual(len({classes[identifier] for identifier in splits}), 12)
        for query in splits:
            self.assertEqual(sum(classes[target] == classes[query] for target in targets), 2)

    def test_local_cath_input_and_classification_endpoint(self):
        fixture = classification_fixture()

        def copy_catalog(source, target):
            self.assertEqual(source, liu.LABEL_SOURCE)
            target.write_text(fixture, encoding="ascii")

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta = root / "cath-v4.4.fa.gz"
            with gzip.open(fasta, "wt", encoding="ascii") as stream:
                for index, identifier in enumerate(liu._read_cath(fixture.splitlines())):
                    alphabet = "ACDEFGHIKLMNPQRSTVWY"
                    sequence = "M" + alphabet[index // len(alphabet)] + alphabet[index % len(alphabet)] + "GM"
                    stream.write(f">cath|4_4_0|{identifier}/1-5 test\n{sequence}\n")
            output = root / "panel"
            with (
                patch.dict(os.environ, {"HOMOBENCH_CATH_FASTA": str(fasta), "HOMOBENCH_CATH_PDBS": ""}),
                patch.object(liu, "_fetch", side_effect=copy_catalog) as fetched,
            ):
                data.prepare("liu-cath-s20", output)
                data.prepare("liu-cath-s20", output)
            self.assertEqual(fetched.call_count, 1)
            dataset = load_dataset(output)
            self.assertIsNone(dataset.query_structures)
            self.assertEqual(len(dataset.labels), 24)
            self.assertEqual(set(dataset.labels.values()), {"positive"})
            category = list(read_rows(output / "cath_superfamily.tsv", ("query", "target", "label")))
            self.assertEqual(len(category), 12 * 24)
            self.assertEqual(sum(row["label"] == "negative" for row in category), 264)

    def test_cath_input_errors_identify_release_and_missing_ids(self):
        with self.assertRaisesRegex(ValueError, "Expected CATH 4_4_0"):
            liu._select_fasta(StringIO(">cath|4_3_0|1111A00/1-3\nMEW\n"), {"1111A00"})
        with self.assertRaisesRegex(ValueError, "missing selected 4_4_0 domains: 1111A00"):
            liu._select_fasta(StringIO(">2222A00\nMEW\n"), {"1111A00"})


if __name__ == "__main__":
    unittest.main()

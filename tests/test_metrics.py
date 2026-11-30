import json
import unittest
from pathlib import Path

from homobench.metrics import evaluate
from homobench.models import Dataset, Hit


def dataset(queries, targets, labels, families=None, splits=None):
    return Dataset(
        query_fasta=Path("queries.fasta"),
        target_fasta=Path("targets.fasta"),
        query_ids=tuple(queries),
        target_ids=tuple(targets),
        labels=labels,
        families=families or {},
        splits=splits or {},
    )


class RetrievalMetricsTest(unittest.TestCase):
    def test_budget_and_precision_preserve_unjudged_hits(self):
        data = dataset(
            ["q"],
            ["u", "a", "n", "b", "q"],
            {
                ("q", "a"): "positive",
                ("q", "b"): "positive",
                ("q", "n"): "negative",
                ("q", "q"): "positive",
                ("q", "outside"): "positive",
            },
        )
        hits = [
            Hit("q", "q", 100),
            Hit("q", "b", 1),
            Hit("q", "a", 0),
            Hit("q", "n", 2),
            Hit("q", "a", 3),
            Hit("q", "u", 4),
        ]

        report = evaluate(data, iter(hits), [1, 3, 10], fp_budgets=[0, 1])
        json.dumps(report, allow_nan=False)
        query = report["per_query"][0]
        self.assertEqual(query["known_positives"], 2)
        self.assertEqual(query["returned"], 4)
        self.assertEqual(query["top_hit"], {"target": "u", "score": 4, "label": "unknown"})
        self.assertFalse(query["at_k"]["1"]["hit"])
        self.assertTrue(query["at_k"]["3"]["hit"])
        self.assertEqual(query["at_k"]["3"]["recall"], 0.5)
        self.assertEqual(
            report["at_k"]["3"]["micro"],
            {
                "judged_precision": 0.5,
                "precision_lower": 1 / 3,
                "precision_upper": 2 / 3,
                "unknown_fraction": 1 / 3,
            },
        )
        self.assertEqual(
            query["recall_at_fp"],
            {
                "0": {"confirmed_negatives_only": 0.5, "unknown_as_negative": 0.0},
                "1": {"confirmed_negatives_only": 1.0, "unknown_as_negative": 0.5},
            },
        )

    def test_query_and_family_macro_counts_have_separate_denominators(self):
        data = dataset(
            ["one", "two", "three", "no_template", "unjudged"],
            ["a", "b"],
            {
                ("one", "a"): "positive",
                ("two", "a"): "positive",
                ("three", "a"): "positive",
                ("no_template", "b"): "negative",
                ("unjudged", "b"): "unknown",
            },
            families={"one": "three", "two": "three"},
        )
        hits = [Hit("one", "a", 1), Hit("no_template", "b", 1), Hit("unjudged", "b", 1)]

        report = evaluate(data, hits, [5])
        hit = report["at_k"]["5"]["macro"]["hit"]
        self.assertEqual(hit["query_count"], 3)
        self.assertEqual(hit["family_count"], 2)
        self.assertAlmostEqual(hit["query_macro"], 1 / 3)
        self.assertEqual(hit["family_macro"], 0.25)
        self.assertEqual(report["family_count"], 4)
        self.assertEqual(report["query_count"], 5)
        self.assertEqual(report["returning_queries"], 3)
        self.assertEqual(
            report["queries_without_known_positive"],
            {
                "query_count": 2,
                "no_return": 0,
                "top_hit_labels": {"positive": 0, "negative": 1, "unknown": 1, "returned": 2},
            },
        )
        self.assertIsNone(report["per_query"][-1]["at_k"]["5"]["recall"])
        self.assertIsNone(report["per_query"][1]["at_k"]["5"]["judged_precision"])
        self.assertEqual(report["per_query"][1]["at_k"]["5"]["recall"], 0)

    def test_top_hit_ties_are_deterministic(self):
        data = dataset(["q"], ["z", "a"], {("q", "a"): "positive"})
        hits = [Hit("q", "z", 10), Hit("q", "a", 10)]
        self.assertEqual(evaluate(data, hits, [1])["per_query"][0]["top_hit"]["target"], "a")

    def test_calibrates_on_validation_and_reports_actual_test_error(self):
        data = dataset(
            ["v1", "v2", "v3", "v4", "v5", "t1", "t2", "t3", "t4"],
            ["a"],
            {
                ("v1", "a"): "positive",
                ("v2", "a"): "negative",
                ("v3", "a"): "positive",
                ("v5", "a"): "positive",
                ("t1", "a"): "negative",
                ("t3", "a"): "positive",
            },
            splits={f"v{i}": "validation" for i in range(1, 6)},
        )
        hits = [
            Hit("v1", "a", 9),
            Hit("v2", "a", 8),
            Hit("v3", "a", 8),
            Hit("v4", "a", 10),
            Hit("v5", "a", 2),
            Hit("t1", "a", 10),
            Hit("t2", "a", 3),
            Hit("t3", "a", 1),
        ]

        report = evaluate(data, hits, [1], target_error=0.3)
        self.assertEqual(report["query_count"], 4)
        calibration = report["top1_calibration"]
        self.assertEqual(calibration["threshold"], 2)
        self.assertEqual(calibration["validation"]["judged_error_rate"], 0.25)
        self.assertEqual(calibration["evaluation"]["coverage"], 0.5)
        self.assertEqual(calibration["evaluation"]["judged_error_rate"], 1)
        self.assertEqual(calibration["evaluation"]["unknown_fraction"], 0.5)
        self.assertEqual(calibration["evaluation"]["no_return"], 1)
        self.assertEqual(calibration["evaluation"]["below_threshold"], 1)

        tie_calibration = evaluate(data, hits, [1], target_error=0.2)["top1_calibration"]
        self.assertEqual(tie_calibration["threshold"], 9)
        self.assertEqual(tie_calibration["validation"]["selected"], 2)

    def test_failed_calibration_abstains_and_missing_validation_is_an_error(self):
        data = dataset(
            ["q", "v"],
            ["a"],
            {("q", "a"): "positive", ("v", "a"): "negative"},
            splits={"v": "validation"},
        )
        hits = [Hit("q", "a", 5), Hit("v", "a", 1)]
        calibration = evaluate(data, hits, [1], target_error=0)["top1_calibration"]
        self.assertEqual(calibration["status"], "no_feasible_threshold")
        self.assertIsNone(calibration["threshold"])
        self.assertEqual(calibration["evaluation"]["selected"], 0)
        self.assertIsNone(calibration["evaluation"]["judged_error_rate"])

        missing_valid = dataset(["q"], ["a"], {("q", "a"): "positive"})
        with self.assertRaisesRegex(ValueError, "explicit validation split"):
            evaluate(missing_valid, [hits[0]], [1], target_error=0)

    def test_rejects_invalid_hits_or_metric_configuration(self):
        data = dataset(["q"], ["a"], {})
        with self.assertRaisesRegex(ValueError, "invalid hit"):
            evaluate(data, [Hit("q", "a", float("nan"))], [1])
        with self.assertRaisesRegex(ValueError, "invalid hit"):
            evaluate(data, [Hit("q", "outside", 1)], [1])
        with self.assertRaisesRegex(ValueError, "Cutoffs"):
            evaluate(data, [], [0])
        with self.assertRaisesRegex(ValueError, "budgets"):
            evaluate(data, [], [1], fp_budgets=[-1])


if __name__ == "__main__":
    unittest.main()

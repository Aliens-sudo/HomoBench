"""Evaluate ranked homolog retrieval against incomplete pairwise truth."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from itertools import groupby
from math import isfinite
from statistics import mean

from .models import STATES, Dataset, Hit, normalize_hits

POSITIVE = "positive"
NEGATIVE = "negative"
UNKNOWN = "unknown"


@dataclass(frozen=True)
class _QueryResult:
    query: str
    family: str | None
    split: str
    known_positives: int
    hits: tuple[Hit, ...]
    labels: tuple[str, ...]

    @property
    def family_group(self) -> tuple[str | None, str | None]:
        return self.family, self.query if self.family is None else None


def _prepare(dataset: Dataset, hits: Iterable[Hit]) -> list[_QueryResult]:
    queries = set(dataset.query_ids)
    targets = set(dataset.target_ids)
    positives: dict[str, int] = defaultdict(int)
    for (query, target), label in dataset.labels.items():
        if label not in STATES:
            raise ValueError(f"Invalid evidence label for {query}/{target}: {label!r}")
        if label == POSITIVE and query in queries and target in targets and query != target:
            positives[query] += 1

    ranked_hits: dict[str, list[Hit]] = defaultdict(list)
    for hit in normalize_hits(dataset, hits):
        ranked_hits[hit.query].append(hit)

    results = []
    for query in dataset.query_ids:
        ranked = ranked_hits[query]
        results.append(
            _QueryResult(
                query=query,
                family=dataset.families.get(query),
                split=dataset.splits.get(query, "test"),
                known_positives=positives[query],
                hits=tuple(ranked),
                labels=tuple(dataset.labels.get((query, hit.target), UNKNOWN) for hit in ranked),
            )
        )
    return results


def _counts(labels: Sequence[str]) -> dict:
    return {
        "positive": labels.count(POSITIVE),
        "negative": labels.count(NEGATIVE),
        "unknown": labels.count(UNKNOWN),
        "returned": len(labels),
    }


def _ratio(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def _precision(counts: dict) -> dict:
    positive = counts["positive"]
    negative = counts["negative"]
    unknown = counts["unknown"]
    returned = counts["returned"]
    return {
        "judged_precision": _ratio(positive, positive + negative),
        "precision_lower": _ratio(positive, returned),
        "precision_upper": _ratio(positive + unknown, returned),
        "unknown_fraction": _ratio(unknown, returned),
    }


def _at_k(row: _QueryResult, k: int) -> dict:
    counts = _counts(row.labels[:k])
    eligible = row.known_positives > 0
    return {
        **counts,
        **_precision(counts),
        "hit": bool(counts["positive"]) if eligible else None,
        "recall": _ratio(counts["positive"], row.known_positives),
    }


def _prefix_recall(row: _QueryResult, budget: int, unknown_as_false: bool) -> float | None:
    """Stop before the first hit that exceeds the per-query error budget."""
    if not row.known_positives:
        return None
    errors = 0
    recovered = 0
    for label in row.labels:
        if label == POSITIVE:
            recovered += 1
        elif label == NEGATIVE or unknown_as_false:
            errors += 1
            if errors > budget:
                break
    return recovered / row.known_positives


def _mean(values: Iterable[float | None]) -> float | None:
    present = [value for value in values if value is not None]
    return mean(present) if present else None


def _average(rows: Sequence[dict], metric: str) -> dict:
    groups = defaultdict(list)
    for row in rows:
        if row[metric] is not None:
            groups[row["family_group"]].append(row[metric])
    return {
        "query_macro": _mean(row[metric] for row in rows),
        "family_macro": _mean(mean(values) for values in groups.values()),
        "query_count": sum(map(len, groups.values())),
        "family_count": len(groups),
    }


def _summarize_ranking(
    rows: list[dict],
    families: Sequence[tuple[str | None, str | None]],
    ks: Sequence[int],
    fp_budgets: Sequence[int],
) -> dict:
    at_k = {}
    for k in ks:
        metrics = [{"family_group": family, **row["at_k"][str(k)]} for family, row in zip(families, rows)]
        counts = {key: sum(row[key] for row in metrics) for key in ("positive", "negative", "unknown", "returned")}
        at_k[str(k)] = {
            **counts,
            "returning_queries": sum(row["returned"] > 0 for row in metrics),
            "micro": _precision(counts),
            "macro": {
                name: _average(metrics, name)
                for name in ("hit", "recall", "judged_precision", "precision_lower", "precision_upper", "unknown_fraction")
            },
        }
    budget_summary = {}
    for budget in fp_budgets:
        metrics = [
            {"family_group": family, **row["recall_at_fp"][str(budget)]}
            for family, row in zip(families, rows)
        ]
        budget_summary[str(budget)] = {
            name: _average(metrics, name)
            for name in ("confirmed_negatives_only", "unknown_as_negative")
        }
    return {"at_k": at_k, "recall_at_fp": budget_summary}


def _per_query(row: _QueryResult, ks: Sequence[int], fp_budgets: Sequence[int]) -> dict:
    top_hit = None
    if row.hits:
        top_hit = {
            "target": row.hits[0].target,
            "score": row.hits[0].score,
            "label": row.labels[0],
        }
    return {
        "query": row.query,
        "family": row.family,
        "split": row.split,
        "known_positives": row.known_positives,
        "returned": len(row.hits),
        "top_hit": top_hit,
        "at_k": {str(k): _at_k(row, k) for k in ks},
        "recall_at_fp": {
            str(budget): {
                "confirmed_negatives_only": _prefix_recall(row, budget, unknown_as_false=False),
                "unknown_as_negative": _prefix_recall(row, budget, unknown_as_false=True),
            }
            for budget in fp_budgets
        },
    }


def _selection_summary(rows: Sequence[_QueryResult], threshold: float | None) -> dict:
    selected_labels = []
    for row in rows:
        if threshold is not None and row.hits and row.hits[0].score >= threshold:
            selected_labels.append(row.labels[0])
    counts = _counts(selected_labels)
    selected = counts.pop("returned")
    no_return = sum(not row.hits for row in rows)
    return {
        **counts,
        "query_count": len(rows),
        "selected": selected,
        "coverage": _ratio(selected, len(rows)),
        "judged_error_rate": _ratio(counts["negative"], counts["positive"] + counts["negative"]),
        "unknown_fraction": _ratio(counts["unknown"], selected),
        "no_return": no_return,
        "below_threshold": len(rows) - selected - no_return,
    }


def _calibrate(
    validation: Sequence[_QueryResult],
    evaluation: Sequence[_QueryResult],
    target_error: float,
    min_judged: int,
) -> dict:
    """Choose among threshold prefixes on validation scores, processing score ties together."""
    if not validation:
        raise ValueError("Top-1 calibration requires an explicit validation split")
    if not isfinite(target_error) or not 0 <= target_error <= 1:
        raise ValueError("target_error must be between 0 and 1")
    if min_judged < 1:
        raise ValueError("min_judged must be at least one")

    scored = sorted(
        ((row.hits[0].score, row.labels[0]) for row in validation if row.hits),
        reverse=True,
    )
    threshold = None
    judged = 0
    errors = 0
    for score, group in groupby(scored, key=lambda pair: pair[0]):
        for _, label in group:
            if label != UNKNOWN:
                judged += 1
                errors += int(label == NEGATIVE)
        if judged >= min_judged and errors / judged <= target_error:
            threshold = score

    return {
        "threshold": threshold,
        "status": "calibrated" if threshold is not None else "no_feasible_threshold",
        "target_error": target_error,
        "min_judged": min_judged,
        "validation": _selection_summary(validation, threshold),
        "evaluation": _selection_summary(evaluation, threshold),
    }


def evaluate(
    dataset: Dataset,
    hits: Iterable[Hit],
    ks: Sequence[int],
    *,
    split: str = "test",
    fp_budgets: Sequence[int] = (0, 1, 5),
    target_error: float | None = None,
    min_judged: int = 1,
) -> dict:
    """Return JSON-compatible top-K, false-positive budget and optional calibration results.

    Hit and recall are averaged over queries with known, in-library positives.
    Precision divides by the number of returned hits. Its bounds treat unknown
    hits as all negative and all positive, respectively. An empty denominator
    yields null. Both the counts and the eligible query denominators are saved.
    """
    if not ks or any(k < 1 for k in ks):
        raise ValueError("Cutoffs must be positive and include at least one value")
    if any(budget < 0 for budget in fp_budgets):
        raise ValueError("False-positive budgets must be nonnegative")
    ks = sorted(set(ks))
    fp_budgets = sorted(set(fp_budgets))

    prepared = _prepare(dataset, hits)
    selected = [row for row in prepared if row.split == split]
    if not selected:
        raise ValueError(f"No queries in the {split!r} split")
    rows = [_per_query(row, ks, fp_budgets) for row in selected]
    families = [row.family_group for row in selected]
    no_known_positive = [row for row in selected if row.known_positives == 0]
    top_labels = [row.labels[0] for row in no_known_positive if row.hits]
    result = {
        "split": split,
        "query_count": len(rows),
        "family_count": len(set(families)),
        "target_count": len(dataset.target_ids),
        "returning_queries": sum(bool(row.hits) for row in selected),
        "queries_with_known_positive": len(rows) - len(no_known_positive),
        "queries_without_known_positive": {
            "query_count": len(no_known_positive),
            "no_return": len(no_known_positive) - len(top_labels),
            "top_hit_labels": _counts(top_labels),
        },
        **_summarize_ranking(rows, families, ks, fp_budgets),
        "per_query": rows,
    }
    if target_error is not None:
        if split != "test":
            raise ValueError("Calibrated thresholds are evaluated only on the test split")
        validation = [row for row in prepared if row.split in ("val", "validation")]
        result["top1_calibration"] = _calibrate(validation, selected, target_error, min_judged)
    return result

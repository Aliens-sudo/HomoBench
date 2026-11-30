"""Optional application-level scoring for explicitly curated evidence."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import replace
from statistics import mean
from typing import Sequence

from .metrics import evaluate
from .models import STATES, Dataset, Hit, read_rows

EVIDENCE_VIEWS = {
    "architecture": "architecture.tsv",
    "function_transfer": "function.tsv",
    "ortholog_candidates": "orthology.tsv",
    "cath_superfamily": "cath_superfamily.tsv",
}


def _evidence(dataset: Dataset, filename: str) -> dict:
    path = dataset.root / filename
    queries, targets = set(dataset.query_ids), set(dataset.target_ids)
    labels = {}
    for row in read_rows(path, ("query", "target", "label")):
        pair = row["query"], row["target"]
        if pair[0] not in queries or pair[1] not in targets:
            raise ValueError(f"{path}: pair {pair} is outside the input")
        if pair in labels or row["label"] not in STATES:
            raise ValueError(f"{path}: duplicate or invalid label for {pair}")
        labels[pair] = row["label"]
    return labels


def _intervals(dataset: Dataset) -> dict:
    path = dataset.root / "domains.tsv"
    columns = ("qstart", "qend", "tstart", "tend")
    intervals = defaultdict(set)
    for row in read_rows(path, ("query", "target", *columns)):
        query, target = row["query"], row["target"]
        bounds = dataset.query_lengths.get(query, 0), dataset.target_lengths.get(target, 0)
        coordinates = tuple(int(row[column]) for column in columns)
        for index, length in zip((0, 2), bounds):
            if not 1 <= coordinates[index] <= coordinates[index + 1] <= length:
                raise ValueError(f"{path}: invalid domain coordinates for {query}/{target}")
        if query == target:
            continue
        if dataset.labels.get((query, target)) != "positive":
            raise ValueError(f"{path}: domain coordinates require a positive pair for {query}/{target}")
        intervals[query, target].add(coordinates)
    return intervals


def _iou(left: tuple[int, int], right: tuple[int, int]) -> float:
    intersection = max(0, min(left[1], right[1]) - max(left[0], right[0]) + 1)
    union = left[1] - left[0] + right[1] - right[0] + 2 - intersection
    return intersection / union


def _domains(dataset: Dataset, hits: Sequence[Hit], ks: tuple[int, ...]) -> dict:
    intervals = _intervals(dataset)
    ranked = defaultdict(list)
    for hit in hits:
        ranked[hit.query].append(hit)
    test_queries = {query for query in dataset.query_ids if dataset.splits.get(query, "test") == "test"}
    known = sum(query in test_queries for query, _ in intervals)
    at_k = {}
    for k in ks:
        correct = wrong = unsupported = unjudged = located = 0
        query_ious, target_ious = [], []
        for query in test_queries:
            for hit in ranked[query][:k]:
                pair = hit.query, hit.target
                label = dataset.labels.get(pair)
                if label == "negative":
                    wrong += 1
                elif pair not in intervals:
                    unjudged += 1
                elif None in (hit.qstart, hit.qend, hit.tstart, hit.tend):
                    unsupported += 1
                    wrong += 1
                else:
                    pairs = [
                        (_iou((hit.qstart, hit.qend), ref[:2]), _iou((hit.tstart, hit.tend), ref[2:]))
                        for ref in intervals[pair]
                    ]
                    query_iou, target_iou = max(pairs, key=lambda values: (min(values), *values))
                    query_ious.append(query_iou)
                    target_ious.append(target_iou)
                    located += 1
                    if min(query_iou, target_iou) >= 0.5:
                        correct += 1
                    else:
                        wrong += 1
        missing = known - correct
        at_k[str(k)] = {
            "known_domain_pairs": known,
            "correct": correct,
            "missed_domain_pairs": missing,
            "incorrect": wrong,
            "coordinates_unavailable_on_known_pair": unsupported,
            "coordinates_evaluated_on_known_pair": located,
            "unjudged": unjudged,
            "query_mean_iou": mean(query_ious) if query_ious else None,
            "target_mean_iou": mean(target_ious) if target_ious else None,
            "judged_pair_f1": 2 * correct / (2 * correct + wrong + missing)
            if known or wrong else None,
        }
    return {"joint_iou_threshold": 0.5, "at_k": at_k}


def evaluate_tasks(dataset: Dataset, hits: Sequence[Hit], ks: tuple[int, ...], **calibration) -> dict:
    if dataset.root is None:
        return {}
    reports = {}
    for name, filename in EVIDENCE_VIEWS.items():
        if (dataset.root / filename).is_file():
            evidence = replace(dataset, labels=_evidence(dataset, filename))
            reports[name] = evaluate(evidence, hits, ks, **calibration)
    if (dataset.root / "domains.tsv").is_file():
        reports["domain_localization"] = _domains(dataset, hits, ks)
    return reports

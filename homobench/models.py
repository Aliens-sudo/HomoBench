"""Validated benchmark data and shared retrieval result format."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

STATES = {"positive", "negative", "unknown"}
HIT_COLUMNS = ("query", "target", "score", "qstart", "qend", "tstart", "tend")
SAFE_ID = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\Z")


@dataclass(frozen=True)
class Hit:
    query: str
    target: str
    score: float
    qstart: int | None = None
    qend: int | None = None
    tstart: int | None = None
    tend: int | None = None


@dataclass(frozen=True)
class Dataset:
    query_fasta: Path
    target_fasta: Path
    query_ids: tuple[str, ...]
    target_ids: tuple[str, ...]
    labels: dict[tuple[str, str], str] = field(default_factory=dict)
    families: dict[str, str] = field(default_factory=dict)
    splits: dict[str, str] = field(default_factory=dict)
    query_structures: Path | None = None
    target_structures: Path | None = None
    root: Path | None = None
    query_lengths: dict[str, int] = field(default_factory=dict)
    target_lengths: dict[str, int] = field(default_factory=dict)


def fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    identifier = None
    with path.open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None and not lengths[identifier]:
                    raise ValueError(f"{path}:{line_number}: empty sequence for {identifier}")
                tokens = line[1:].split()
                if not tokens or not SAFE_ID.fullmatch(tokens[0]) or tokens[0] in lengths:
                    raise ValueError(f"{path}:{line_number}: missing, unsafe, or duplicate FASTA ID")
                identifier = tokens[0]
                lengths[identifier] = 0
                continue
            if identifier is None or not re.fullmatch("[A-Za-z]+", line):
                raise ValueError(f"{path}:{line_number}: invalid unaligned protein FASTA")
            lengths[identifier] += len(line)
    if identifier is None or not lengths[identifier]:
        raise ValueError(f"{path}: missing protein sequence")
    return lengths


def read_rows(path: Path, columns: tuple[str, ...]) -> Iterator[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames is None or not set(columns).issubset(reader.fieldnames):
            raise ValueError(f"{path}: required TSV columns are {', '.join(columns)}")
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: duplicate TSV column")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: wrong number of TSV fields")
            yield row


def _structures(directory: Path, ids: dict[str, int]) -> Path | None:
    if not directory.exists():
        return None
    if not directory.is_dir():
        raise ValueError(f"{directory}: expected a directory")
    expected = {f"{identifier}.pdb" for identifier in ids}
    found = {path.name for path in directory.glob("*.pdb") if path.is_file()}
    if expected != found:
        missing = ", ".join(sorted(expected - found)[:5])
        extra = ", ".join(sorted(found - expected)[:5])
        raise ValueError(f"{directory}: PDB IDs must match FASTA IDs (missing: {missing}; extra: {extra})")
    return directory


def load_dataset(root: Path) -> Dataset:
    root = root.resolve()
    query_fasta, target_fasta = root / "queries.fasta", root / "targets.fasta"
    queries, targets = fasta_lengths(query_fasta), fasta_lengths(target_fasta)
    labels: dict[tuple[str, str], str] = {}
    families: dict[str, str] = {}
    splits: dict[str, str] = {}
    for row in read_rows(root / "labels.tsv", ("query", "target", "label")):
        pair = row["query"], row["target"]
        if pair[0] not in queries or pair[1] not in targets:
            raise ValueError(f"labels.tsv: pair {pair} is outside the dataset")
        if row["label"] not in STATES or pair in labels:
            raise ValueError(f"labels.tsv: invalid or duplicate label for {pair}")
        labels[pair] = row["label"]
    query_table = root / "queries.tsv"
    if query_table.is_file():
        for row in read_rows(query_table, ("query", "family", "split")):
            identifier = row["query"]
            if identifier not in queries or identifier in splits:
                raise ValueError(f"{query_table}: unknown or duplicate query {identifier}")
            if row["split"] not in {"validation", "test"} or not row["family"]:
                raise ValueError(f"{query_table}: invalid family or split for {identifier}")
            families[identifier] = row["family"]
            splits[identifier] = row["split"]
    if not any(splits.get(identifier, "test") == "test" for identifier in queries):
        raise ValueError(f"{root}: there are no test queries")
    return Dataset(
        query_fasta=query_fasta, target_fasta=target_fasta,
        query_ids=tuple(queries), target_ids=tuple(targets),
        labels=labels, families=families, splits=splits, root=root,
        query_structures=_structures(root / "queries", queries),
        target_structures=_structures(root / "targets", targets),
        query_lengths=queries, target_lengths=targets,
    )


def dataset_digest(dataset: Dataset) -> str:
    """Hash input sequences, PDBs, and evidence so stale results cannot be mixed."""
    assert dataset.root is not None
    paths = [
        path for path in dataset.root.iterdir()
        if path.is_file() and path.suffix in {".fasta", ".tsv", ".json"}
    ]
    for directory in (dataset.query_structures, dataset.target_structures):
        if directory is not None:
            paths.extend(directory.glob("*.pdb"))
    digest = hashlib.sha256()
    for path in sorted(paths):
        digest.update(path.relative_to(dataset.root).as_posix().encode("utf-8") + b"\0")
        with path.open("rb") as stream:
            digest.update(hashlib.file_digest(stream, "sha256").digest())
    return digest.hexdigest()


def normalize_hits(dataset: Dataset, hits: Iterable[Hit]) -> list[Hit]:
    queries = set(dataset.query_ids)
    targets = set(dataset.target_ids)
    best: dict[tuple[str, str], Hit] = {}
    for hit in hits:
        if hit.query not in queries or hit.target not in targets or not math.isfinite(hit.score):
            raise ValueError(f"invalid hit: {hit}")
        if hit.query == hit.target:
            continue
        for start, end, length in (
            (hit.qstart, hit.qend, dataset.query_lengths.get(hit.query)),
            (hit.tstart, hit.tend, dataset.target_lengths.get(hit.target)),
        ):
            if start is None and end is None:
                continue
            if start is None or end is None or start < 1 or end < start or (length and end > length):
                raise ValueError(f"invalid 1-based inclusive alignment interval: {hit}")
        pair = hit.query, hit.target
        existing = best.get(pair)
        if existing is None or _alignment_key(hit) < _alignment_key(existing):
            best[pair] = hit
    return sorted(best.values(), key=lambda hit: (hit.query, -hit.score, hit.target))


def _alignment_key(hit: Hit) -> tuple:
    coordinates = (hit.qstart, hit.qend, hit.tstart, hit.tend)
    return -hit.score, tuple(value if value is not None else float("inf") for value in coordinates)


def write_hits(path: Path, hits: Iterable[Hit]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HIT_COLUMNS)
        for hit in hits:
            writer.writerow([getattr(hit, column) for column in HIT_COLUMNS])


def read_hits(path: Path) -> Iterator[Hit]:
    for row in read_rows(path, HIT_COLUMNS):
        coordinates = [int(row[column]) if row[column] else None for column in HIT_COLUMNS[3:]]
        yield Hit(row["query"], row["target"], float(row["score"]), *coordinates)

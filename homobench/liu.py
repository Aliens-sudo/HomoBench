"""Prepare bounded fixtures from the published Liu CATH-S20 classification."""

from __future__ import annotations

import gzip
import hashlib
import os
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable, TextIO

from .data import Source, _fasta, _fetch, _observed_chain, _receipt, _sha256, _tsv

LIU_COMMIT = "dc77232d49bb6960cbf20caa3b875c04bfa44b89"
LABEL_SOURCE = Source(
    f"https://raw.githubusercontent.com/YuanLiu-SJTU/protein-search-benchmark/{LIU_COMMIT}"
    "/Fold_classification/cath-domain-list-S20-v4_4_0.txt",
    "6806c4ee0c22e0677470ab3badcd7b8c7b162bf93be91c59e7e26656a0d7307e",
)
CATH_TOOLS = (
    "https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/"
    "d29c02aa9dfe1b98d4123126b1134b054602ec6d/build-test-data/"
)
SMOKE_PDBS = {
    "1a04A02": Source(
        CATH_TOOLS + "example_pdbs/1a04A02",
        "583c509c537fa89f39d735bad21f891ed7c91aba2437bcf60137ce3ad4fdf2e1",
    ),
    "1cf7B00": Source(
        CATH_TOOLS + "example_pdbs/1cf7B00",
        "b068493070bbe31a60f8259ece3e49d105ac2cbc84e812ee5d5a8fb69d101151",
    ),
    "2j7jA03": Source(
        CATH_TOOLS + "example_pdbs/2j7jA03",
        "e50048a1590f86a13150ceba231949ada59172bab316f3484a7fa087a9c0c0b7",
    ),
    "1fi2A00": Source(
        CATH_TOOLS + "weighted_superposition/1fi2A00",
        "1489b5716064117eea6405b8a697c2f3c32715591bfc7f736a9677d629cf2794",
    ),
}
SMOKE_SPLITS = {"1a04A02": "test"}
DOMAIN_ID = re.compile(r"[A-Za-z0-9]{5}[0-9]{2}\Z")
RELEASE = "4_4_0"
RELEASE_PAGE = "https://www.cathdb.info/download"
CATH_LEVELS = ("class", "architecture", "topology", "superfamily")


def _read_cath(lines: Iterable[str]) -> dict[str, tuple[int, ...]]:
    classes = {}
    for number, line in enumerate(lines, 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        identifier = fields[0]
        if (
            len(fields) < 5
            or DOMAIN_ID.fullmatch(identifier) is None
            or not all(part.isdecimal() for part in fields[1:5])
            or identifier in classes
        ):
            raise ValueError(f"Malformed or duplicate domain row at CATH list line {number}")
        classes[identifier] = tuple(map(int, fields[1:5]))
    return classes


def _subset(classes: dict[str, tuple[int, ...]]) -> tuple[dict[str, str], list[str]]:
    """Select across the three major structural classes using a stable hash order."""
    groups = defaultdict(list)
    for identifier, category in classes.items():
        groups[category].append(identifier)
    splits = {}
    targets = []
    for class_id in (1, 2, 3):
        categories = [
            category for category, members in groups.items()
            if category[0] == class_id and len(members) >= 3
        ]
        if len(categories) < 4:
            raise ValueError(f"Fewer than four eligible superfamilies in CATH class {class_id}")
        for index, category in enumerate(sorted(categories, key=_stable_order)[:4]):
            query, *reference = sorted(groups[category], key=_stable_order)[:3]
            splits[query] = "validation" if index == 0 else "test"
            targets.extend(reference)
    return splits, targets


def _stable_order(value: object) -> bytes:
    return hashlib.sha256(f"HomoBench-CATH-S20-v1:{value}".encode("ascii")).digest()


def _select_fasta(stream: TextIO, ids: set[str]) -> dict[str, str]:
    sequences = {}
    current = None
    for line in stream:
        line = line.strip()
        if line.startswith(">"):
            tokens = line[1:].split()
            current = None
            if tokens:
                token = tokens[0]
                identifier = token.rsplit("|", 1)[-1].split("/", 1)[0]
                if identifier in ids:
                    if token.startswith("cath|") and token.split("|")[1] != RELEASE:
                        raise ValueError(f"Expected CATH {RELEASE} FASTA header for {identifier}")
                    if identifier in sequences:
                        raise ValueError(f"Duplicate CATH FASTA identifier {identifier}")
                    current = identifier
                    sequences[current] = []
        elif current is not None and line:
            if re.fullmatch(r"[A-Za-z]+", line) is None:
                raise ValueError(f"Invalid amino acid sequence for CATH domain {current}")
            sequences[current].append(line.upper())
    missing = sorted(identifier for identifier in ids if not sequences.get(identifier))
    if missing:
        raise ValueError(f"CATH FASTA is missing selected {RELEASE} domains: {', '.join(missing)}")
    return {identifier: "".join(chunks) for identifier, chunks in sequences.items()}


def _pdb_entry(location: Path, identifier: str) -> Path:
    for directory in (location, location / identifier[1:3]):
        for name in (f"{identifier}.pdb", identifier):
            candidate = directory / name
            if candidate.is_file():
                return candidate
    raise ValueError(f"No CATH domain structure for {identifier} in {location}")


def _sequences(
    name: str, output: Path, downloads: Path, splits: dict[str, str], targets: list[str]
) -> tuple[dict[str, str], list[dict], str]:
    identifiers = list(splits) + targets
    if name == "liu-cath-smoke":
        sources = [_receipt(source) for source in SMOKE_PDBS.values()]
        structure_inputs = {}
        for identifier, source in SMOKE_PDBS.items():
            snapshot = downloads / identifier
            _fetch(source, snapshot)
            structure_inputs[identifier] = snapshot
        sequences = {}
    else:
        path_value = os.environ.get("HOMOBENCH_CATH_FASTA")
        if not path_value:
            raise ValueError(
                "Set HOMOBENCH_CATH_FASTA to the extracted CATH v4.4 domain FASTA "
                f"(.fa or .fa.gz) from {RELEASE_PAGE}, or use the automatic liu-cath-smoke panel"
            )
        fasta = Path(path_value)
        opener = gzip.open if fasta.suffix == ".gz" else open
        with opener(fasta, "rt", encoding="ascii") as stream:
            sequences = _select_fasta(stream, set(identifiers))
        sources = [{"resource": "CATH v4.4 domain FASTA", "sha256": _sha256(fasta)}]
        location = os.environ.get("HOMOBENCH_CATH_PDBS")
        if not location:
            return sequences, sources, "CATH v4.4 domain FASTA"
        structure_inputs = {identifier: _pdb_entry(Path(location), identifier) for identifier in identifiers}

    for role in ("queries", "targets"):
        (output / role).mkdir()
    for identifier, snapshot in structure_inputs.items():
        role = "queries" if identifier in splits else "targets"
        structure = output / role / f"{identifier}.pdb"
        observed, _ = _observed_chain(snapshot, structure, chain=identifier[4])
        if name == "liu-cath-s20":
            if observed != sequences[identifier]:
                raise ValueError(
                    f"CATH FASTA and observed residues disagree for {identifier}. "
                    "Use matching CATH domain structures or remove HOMOBENCH_CATH_PDBS for sequence-only evaluation."
                )
            sources.append({"resource": f"CATH domain structure {identifier}", "sha256": _sha256(snapshot)})
        sequences[identifier] = observed
    return sequences, sources, "observed alpha carbons from CATH domain PDB"


def build(name: str, output: Path, downloads: Path) -> dict:
    """Assemble files in the caller's staging directory and return source receipts."""
    table = downloads / "cath-domain-list-S20-v4_4_0.txt"
    _fetch(LABEL_SOURCE, table)
    with table.open(encoding="ascii") as stream:
        classes = _read_cath(stream)

    if name == "liu-cath-smoke":
        splits = SMOKE_SPLITS
        targets = [identifier for identifier in SMOKE_PDBS if identifier not in splits]
    elif name == "liu-cath-s20":
        splits, targets = _subset(classes)
    else:
        raise ValueError(f"Unknown CATH profile: {name}")
    sequences, sources, sequence_basis = _sequences(name, output, downloads, splits, targets)
    queries = {identifier: sequences[identifier] for identifier in splits}
    references = {identifier: sequences[identifier] for identifier in targets}
    if set(queries.values()) & set(references.values()):
        raise ValueError("Identical amino acid sequences in CATH query and target splits")

    _fasta(output / "queries.fasta", queries)
    _fasta(output / "targets.fasta", references)
    _tsv(
        output / "queries.tsv", ("query", "family", "split"),
        ((query, ".".join(map(str, classes[query])), split) for query, split in splits.items()),
    )
    pairs = [
        (query, target, "positive" if classes[query] == classes[target] else "negative")
        for query in queries for target in references
    ]
    _tsv(
        output / "labels.tsv", ("query", "target", "label"),
        (pair for pair in pairs if pair[2] == "positive"),
    )
    _tsv(output / "cath_superfamily.tsv", ("query", "target", "label"), pairs)
    _tsv(
        output / "cath.tsv", ("id", *CATH_LEVELS),
        (
            (identifier, *(".".join(map(str, classes[identifier][:depth])) for depth in range(1, 5)))
            for identifier in (*queries, *references)
        ),
    )

    return {
        "sources": [_receipt(LABEL_SOURCE), *sources],
        "sequence_basis": sequence_basis,
        "label_endpoint": "positive homology evidence from CATH v4.4 superfamily, otherwise unjudged",
        "cath_superfamily_endpoint": "CATH v4.4 homologous superfamily category agreement",
        "upstream_catalog_size": len(classes),
    }

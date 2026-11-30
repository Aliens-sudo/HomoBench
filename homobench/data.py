"""Prepare small, versioned public panels in the HomoBench dataset format."""

import csv
import hashlib
import itertools
import json
import os
import shutil
import urllib.request
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import URLError


DATASETS = ("pdb-smoke", "care-ec", "liu-cath-smoke", "liu-cath-s20")
DATA_REVISION = 1
AMINO_ACIDS = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}


@dataclass(frozen=True)
class Source:
    url: str
    sha256: str


@dataclass(frozen=True)
class Structure:
    name: str
    family: str
    split: str
    source: Source


def _prody(name: str, sha256: str) -> Source:
    return Source(
        f"https://raw.githubusercontent.com/prody/ProDy/cfbbacc60722074c9e91f802f04dba0caee2f1f9"
        f"/prody/tests/datafiles/pdb{name}.pdb",
        sha256,
    )


def _cath(name: str, sha256: str) -> Source:
    return Source(
        f"https://raw.githubusercontent.com/UCLOrengoGroup/cath-tools/d29c02aa9dfe1b98d4123126b1134b054602ec6d"
        f"/build-test-data/multi_ssap_superpose_3.90.400.10/{name}",
        sha256,
    )


STRUCTURES = (
    Structure("3hsyA", "AMPA-NTD", "test", _prody(
        "3hsy", "4f6347317f333f81a2b2c3c139c081cdbc546c59c4a46996e744b4d436bb16a6"
    )),
    Structure("1g5aA03", "CATH-3.90.400.10", "validation", _cath(
        "1g5aA03", "f710a8bdda08e4d5583acf508ec6b97b2e63b01c95e7800d0113b8b37049ed9a"
    )),
    Structure("1r7aA02", "CATH-3.90.400.10", "validation", _cath(
        "1r7aA02", "ef5956d72dfb84ef37fb0bb337e23d767157abb1eb209b2f455f731e32e7bf3f"
    )),
    Structure("3o21A", "AMPA-NTD", "", _prody(
        "3o21", "815962ed748d2165e21ae8b58b5316788596d49ef6aa5d266c6ea836a0f3e784"
    )),
    Structure("1wzaA02", "CATH-3.90.400.10", "", _cath(
        "1wzaA02", "2b3bf98cdb13df6e700cf632f54e331bb5d7278eba656f17368cbe693d9a725a"
    )),
    Structure("1zjaA02", "CATH-3.90.400.10", "", _cath(
        "1zjaA02", "69089688299fe8e53b1c8e1d9229691a66b1744adaf19e5b56f7e5e1faa88184"
    )),
    Structure("1ubiA", "ubiquitin", "", _prody(
        "1ubi", "5099c2e6a871eefe14fa98b816c936fb5fa11cd4def16e4f59316d20cb3a3dd7"
    )),
    Structure("1ejgA", "crambin", "", _prody(
        "1ejg", "dc8e87e3933fb61b8dadc7e4252155f33d8395a795a272824156e45deb2c8651"
    )),
    Structure("3enlA", "enolase", "", _prody(
        "3enl", "b533f19ab11390a4493d06e6d54055e21f4f7e4c2516461f2ee5a2f6073a7151"
    )),
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _fetch(source: Source, path: Path) -> None:
    request = urllib.request.Request(source.url, headers={"User-Agent": "HomoBench/1"})
    try:
        with urllib.request.urlopen(request, timeout=60) as response, path.open("wb") as handle:
            shutil.copyfileobj(response, handle)
    except (URLError, TimeoutError) as error:
        raise RuntimeError(f"Could not download {source.url}: {error}") from error
    if _sha256(path) != source.sha256:
        raise RuntimeError(f"SHA-256 mismatch for {source.url}")


def _tsv(path: Path, fields: tuple[str, ...], rows: Iterable[tuple]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def _fasta(path: Path, entries: dict[str, str]) -> None:
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for name, sequence in entries.items():
            handle.write(f">{name}\n")
            for offset in range(0, len(sequence), 70):
                handle.write(sequence[offset:offset + 70] + "\n")


def _observed_chain(
    source: Path, output: Path, chain: str = "A"
) -> tuple[str, list[tuple[str, int, str]]]:
    """Make the coordinate and sequence residue numbering identical."""
    residues: dict[str, list[str]] = {}
    with source.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith(("END", "ENDMDL")):
                break
            if (line.startswith(("ATOM  ", "HETATM")) and line[21] == chain
                    and line[17:20] in AMINO_ACIDS):
                residues.setdefault(line[22:27], []).append(line.rstrip("\r\n"))

    sequence = []
    mapping = []
    with output.open("w", encoding="ascii", newline="\n") as handle:
        serial = 0
        for original_number, atoms in residues.items():
            alpha_carbons = [line for line in atoms if line[12:16].strip() == "CA"]
            if not alpha_carbons:
                continue
            # Prefer the highest-occupancy conformer. Stable order resolves ties.
            ca = max(alpha_carbons, key=lambda line: (float(line[54:60]), line[16] == " "))
            code = AMINO_ACIDS[ca[17:20]]
            sequence.append(code)
            number = len(sequence)
            mapping.append((original_number.strip(), number, code))
            names = set()
            for line in atoms:
                atom_name = line[12:16]
                if line[16] not in (" ", ca[16]) or line[17:20] != ca[17:20]:
                    continue
                if atom_name in names:
                    continue
                names.add(atom_name)
                serial += 1
                handle.write(f"{line[:6]}{serial:5}{line[11:16]} {line[17:21]}A{number:4} {line[27:]}\n")
        handle.write("TER\nEND\n")
    if not sequence:
        raise ValueError(f"No observed chain {chain!r} amino acids in {source}")
    return "".join(sequence), mapping


def _receipt(source: Source) -> dict[str, str]:
    return {"url": source.url, "sha256": source.sha256}


def _pdb_smoke(output: Path, downloads: Path) -> dict:
    queries = {}
    targets = {}
    coordinates = []
    metadata = []
    (output / "queries").mkdir()
    (output / "targets").mkdir()
    for entry in STRUCTURES:
        role = "queries" if entry.split else "targets"
        snapshot = downloads / entry.name
        _fetch(entry.source, snapshot)
        sequence, mapping = _observed_chain(snapshot, output / role / f"{entry.name}.pdb")
        sequences = queries if entry.split else targets
        sequences[entry.name] = sequence
        coordinates.extend((entry.name, *residue) for residue in mapping)
        metadata.append({
            "id": entry.name, "family": entry.family, "role": role,
            "observed_residues": len(sequence), **_receipt(entry.source),
        })

    if set(queries.values()) & set(targets.values()):
        raise ValueError("pdb-smoke has identical sequences across queries and targets")

    by_id = {entry.name: entry for entry in STRUCTURES}
    labels = []
    for query, target in itertools.product(queries, targets):
        if by_id[query].family == by_id[target].family:
            label = "positive"
        elif by_id[target].family in {"ubiquitin", "crambin"}:
            label = "negative"
        else:
            label = "unknown"
        labels.append((query, target, label))
    _fasta(output / "queries.fasta", queries)
    _fasta(output / "targets.fasta", targets)
    _tsv(output / "queries.tsv", ("query", "family", "split"), (
        (entry.name, entry.family, entry.split) for entry in STRUCTURES if entry.split
    ))
    _tsv(output / "labels.tsv", ("query", "target", "label"), labels)
    _tsv(output / "residues.tsv", ("id", "pdb_residue", "sequence_position", "amino_acid"), coordinates)
    return {"sources": metadata, "structure_chain": "A", "sequence_basis": "observed alpha carbons"}


def _care_source(file_name: str, sha256: str) -> Source:
    return Source(
        "https://raw.githubusercontent.com/jsunn-y/CARE/e570c36300bce1dd345bb726612784e518aae6b9"
        f"/splits/task1/{file_name}",
        sha256,
    )


CARE_INPUTS = (
    (
        _care_source("30_protein_test.csv", "3a5ee217d18caa10bccbf4162bf5de7dd5b72cc58f6347839562b408d50ca949"),
        {
            "P40601": ("3.1.1.3", "validation"),
            "P16218": ("3.2.1.4", "test"),
        },
    ),
    (
        _care_source("30-50_protein_test.csv", "9c9e900024548a6bb94ba3fd0530163ac6c61da48051d98efe26575acfedd3ad"),
        {"O08342": ("3.2.1.4", "test")},
    ),
    (
        _care_source("protein_train.csv", "d9a3b2f47011c35cf110d625774d438c3f02fa70463ae7aab3789f8a5e8f7140"),
        {
            "P00591": ("3.1.1.3", ""),
            "P04634": ("3.1.1.3", ""),
            "O46559": ("3.1.1.3", ""),
            "P07981": ("3.2.1.4", ""),
            "P07982": ("3.2.1.4", ""),
            "P07984": ("3.2.1.4", ""),
            "P10475": ("3.2.1.4", ""),
            "Q38890": ("3.2.1.4", ""),
            "P36218": ("3.2.1.8", ""),
            "P55330": ("3.2.1.8", ""),
            "P00693": ("3.2.1.1", ""),
            "P00924": ("4.2.1.11", ""),
            "P12709": ("5.3.1.9", ""),
            "P06525": ("1.1.1.1", ""),
        },
    ),
)


def _care_ec(output: Path, downloads: Path) -> dict:
    queries = {}
    targets = {}
    annotations = {}
    query_metadata = []
    for source, requested in CARE_INPUTS:
        snapshot = downloads / source.url.rsplit("/", 1)[-1]
        _fetch(source, snapshot)
        observed = {}
        with snapshot.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                name = row["Entry"]
                if name not in requested:
                    continue
                sequence, codes = observed.setdefault(name, (row["Sequence"], set()))
                if sequence != row["Sequence"]:
                    raise ValueError(f"Conflicting CARE sequences for {name}")
                codes.add(row["EC number"])
        for name, (ec, split) in requested.items():
            if name not in observed or ec not in observed[name][1]:
                raise ValueError(f"Expected CARE annotation missing: {name} {ec}")
            if name in annotations:
                raise ValueError(f"Duplicate CARE panel record: {name}")
            sequence, codes = observed[name]
            entries = queries if split else targets
            entries[name] = sequence
            annotations[name] = codes
            if split:
                query_metadata.append((name, f"EC-{ec}", split))
    if set(queries.values()) & set(targets.values()):
        raise ValueError("care-ec has identical sequences across queries and targets")

    pairs = [
        (query, target, "positive" if annotations[query] & annotations[target] else "unknown")
        for query, target in itertools.product(queries, targets)
    ]
    fields = ("query", "target", "label")
    _fasta(output / "queries.fasta", queries)
    _fasta(output / "targets.fasta", targets)
    _tsv(output / "labels.tsv", fields, ())
    _tsv(output / "function.tsv", fields, pairs)
    _tsv(output / "queries.tsv", ("query", "family", "split"), query_metadata)
    _tsv(output / "ec.tsv", ("id", "ec"), (
        (name, code) for name, codes in annotations.items() for code in sorted(codes)
    ))
    return {
        "sources": [_receipt(source) for source, _ in CARE_INPUTS],
        "functional_endpoint": "CARE complete EC agreement",
        "primary_homology_evidence": "unavailable",
    }


def _verify_existing(output: Path, name: str) -> None:
    manifest = output / "provenance.json"
    if not manifest.is_file():
        raise ValueError(f"Output directory is not empty: {output}")
    saved = json.loads(manifest.read_text(encoding="utf-8"))
    if saved.get("dataset") != name or saved.get("revision") != DATA_REVISION:
        raise ValueError(f"Output contains a different dataset or dataset revision: {output}")
    required = {"queries.fasta", "targets.fasta", "labels.tsv", "queries.tsv"}
    if name == "care-ec":
        required |= {"function.tsv", "ec.tsv"}
    elif name == "pdb-smoke":
        required.add("residues.tsv")
        required.update(
            f"{'queries' if entry.split else 'targets'}/{entry.name}.pdb" for entry in STRUCTURES
        )
    else:
        required |= {"cath.tsv", "cath_superfamily.tsv"}
    files = saved.get("files", {})
    if not required <= files.keys():
        raise ValueError(f"Incomplete dataset manifest in {output}")
    for relative, expected in files.items():
        path = output / relative
        if not path.resolve().is_relative_to(output.resolve()):
            raise ValueError(f"Invalid dataset manifest path: {relative}")
        if not path.is_file() or _sha256(path) != expected:
            raise ValueError(f"Prepared dataset checksum mismatch: {path}")


def prepare(name: str, output: Path) -> None:
    """Atomically prepare a new panel or verify a previously prepared copy."""
    if name not in DATASETS:
        raise ValueError(f"Unknown public dataset: {name}")
    output = Path(output)
    if output.is_dir() and any(output.iterdir()):
        _verify_existing(output, name)
        return
    if output.exists() and not output.is_dir():
        raise ValueError(f"Dataset output is not a directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".homobench-data-", dir=output.parent) as directory:
        staging = Path(directory) / "data"
        downloads = Path(directory) / "downloads"
        staging.mkdir()
        downloads.mkdir()
        builders = {"pdb-smoke": _pdb_smoke, "care-ec": _care_ec}
        if name in builders:
            details = builders[name](staging, downloads)
        else:
            from .liu import build
            details = build(name, staging, downloads)
        digest_by_path = {
            path.relative_to(staging).as_posix(): _sha256(path)
            for path in sorted(staging.rglob("*")) if path.is_file()
        }
        manifest = {"dataset": name, "revision": DATA_REVISION, "files": digest_by_path, **details}
        (staging / "provenance.json").write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        os.replace(staging, output)

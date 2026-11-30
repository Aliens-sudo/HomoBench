"""Run embedding-dependent helpers inside the method's isolated Python environment."""

from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np


def _read_descriptors(directory: Path, filename: str) -> tuple[list[str], np.ndarray]:
    names: list[str] = []
    vectors: list[np.ndarray] = []
    for batch in sorted(directory.glob("batch-*")):
        expected = {path.name for path in (batch / "pdb").glob("*.pdb")}
        # These files are produced by the encoder in this attempt's own work area.
        with (batch / filename).open("rb") as stream:
            descriptors = pickle.load(stream)
        if set(descriptors) != expected:
            missing = ", ".join(sorted(expected - set(descriptors))[:5])
            raise ValueError(f"{batch}: descriptor IDs do not match the input PDBs (missing: {missing})")
        for name in sorted(expected):
            names.append(Path(name).stem)
            vectors.append(np.asarray(descriptors[name], dtype=np.float32))
    if not vectors or len(names) != len(set(names)):
        raise ValueError(f"{directory}: missing or duplicate structure descriptors")
    matrix = np.stack(vectors)
    if matrix.ndim != 2 or not np.isfinite(matrix).all():
        raise ValueError(f"{directory}: malformed or non-finite structure descriptors")
    return names, matrix


def _score(method: str, work: Path) -> None:
    grasr = method == "GraSR"
    filename = "query_descriptors.pkl" if grasr else "descriptors.pkl"
    query_ids, queries = _read_descriptors(work / "queries", filename)
    target_ids, targets = _read_descriptors(work / "targets", filename)
    if grasr:
        # The last descriptor element contains the parsed C-alpha count.
        query_lengths, target_lengths = queries[:, -1], targets[:, -1]
        if np.any(query_lengths <= 0) or np.any(target_lengths <= 0):
            raise ValueError("GraSR returned a non-positive structure length")
        max_length = target_lengths.max()
        queries, targets = queries[:, :-1], targets[:, :-1]
    if queries.shape[1] != targets.shape[1] or queries.shape[1] == 0:
        raise ValueError("query and target descriptors have incompatible dimensions")

    query_norms = np.linalg.norm(queries, axis=1)
    target_norms = np.linalg.norm(targets, axis=1)
    if not grasr and (np.any(query_norms == 0) or np.any(target_norms == 0)):
        raise ValueError("FoldExplorer returned a zero descriptor")

    for i, identifier in enumerate(query_ids):
        norms = query_norms[i] * target_norms
        similarity = targets @ queries[i] / (np.maximum(norms, 1e-6) if grasr else norms)
        if grasr:
            # Invert the upstream length-scaling cosine distance for descending rank.
            scaling = 1 + np.maximum((target_lengths - query_lengths[i]) / max_length, 0)
            similarity = -(1 - similarity) / scaling
        for target, score in zip(target_ids, similarity):
            print(identifier, target, float(score), sep="\t")


def _foldexplorer(upstream: Path, threads: int) -> None:
    from argparse import Namespace
    from collections import defaultdict
    from typing import Any

    import torch
    from omegaconf import DictConfig, ListConfig
    from omegaconf.base import ContainerMetadata, Metadata
    from omegaconf.nodes import AnyNode, BooleanNode, FloatNode, IntegerNode, StringNode

    sys.path.insert(0, str(upstream))
    from extract import generate_descriptors
    from util import ESM, GAT, GetFasta

    # The official ESM-2 checkpoint stores its model configuration and tensors.
    config_types = [
        Namespace, Any, defaultdict, dict, list,
        DictConfig, ListConfig, ContainerMetadata, Metadata,
        AnyNode, BooleanNode, FloatNode, IntegerNode, StringNode,
    ]
    device = torch.device("cpu")
    torch.set_num_threads(threads)
    names = sorted(path.name for path in Path("pdb").glob("*.pdb"))
    Path("tmp").mkdir()
    fasta = GetFasta("pdb", names, "tmp", 1)
    fasta.write_fasta(fasta.run_get_single_fasta(names))
    esm = ESM("tmp/proteins.fasta", "tmp", device)
    graph = GAT("pdb", names, 1)
    with torch.serialization.safe_globals(config_types):
        features = esm.run_esm2("tmp/proteins.fasta")
    generate_descriptors(
        {"esm_feature_dict": features, "raw_data_dict": graph.run_single_proc(names)},
        ".",
        device,
    )


if __name__ == "__main__":
    if sys.argv[1] == "score":
        _score(sys.argv[2], Path(sys.argv[3]))
    elif sys.argv[1] == "extract":
        _foldexplorer(Path(sys.argv[2]), int(sys.argv[3]))
    else:
        raise ValueError(f"unknown worker action: {sys.argv[1]}")

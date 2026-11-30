"""Worker process run by an individual representation method's Python environment."""

from __future__ import annotations

import argparse
import csv
import json
import os
import runpy
import subprocess
import sys
import types
from pathlib import Path


def _fasta(path: Path):
    sequence = []
    identifier = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(sequence).upper()
                identifier = line[1:].split()[0]
                sequence = []
            elif line:
                sequence.append(line)
    if identifier is not None:
        yield identifier, "".join(sequence).upper()


def _clean_fasta(path: Path, destination: Path) -> Path:
    with destination.open("w", encoding="utf-8") as stream:
        for identifier, sequence in _fasta(path):
            stream.write(f">{identifier}\n{sequence}\n")
    return destination


def _plmsearch(source, query, target, output):
    import torch

    root = source.parent
    model = root / "models" / "plmsearch.sav"
    esm_file = root / "models" / "esm1b_t33_650M_UR50S.pt"
    esm_name = esm_file if esm_file.is_file() else esm_file.stem
    scripts = source / "plmsearch"
    query_embedding = output.parent / "queries.pkl"
    target_embedding = output.parent / "targets.pkl"
    encode = runpy.run_path(str(scripts / "embedding_generate.py"))["embedding_generate"]
    # Official fair-esm ESM-1 checkpoints store model arguments as a Namespace.
    with torch.serialization.safe_globals([argparse.Namespace]):
        for fasta, embedded, side in (
            (query, query_embedding, "queries"), (target, target_embedding, "targets"),
        ):
            fasta = _clean_fasta(fasta, output.parent / f"{side}.fasta")
            encode(str(esm_name), fasta, embedded, False)
    subprocess.run(
        [sys.executable, scripts / "main_similarity.py", "-iqe", query_embedding,
         "-ite", target_embedding, "-smp", model, "-osr", output],
        check=True,
    )


def _tmvec(source, query, target, output):
    import torch

    sys.path.insert(0, str(source / "src"))
    from tmvec import PLM_REPO, TMVEC_REPO, TMVEC_SEQ_LIM
    from tmvec.database import build_vector_index, query as find_neighbors
    from tmvec.vectorizer import TMVec

    queries = dict(_fasta(query))
    targets = dict(_fasta(target))
    with output.with_name("length-filtered.tsv").open("w", encoding="utf-8") as excluded:
        excluded.write("role\tid\tlength\n")
        for role, records in (("query", queries), ("target", targets)):
            for identifier, seq in tuple(records.items()):
                if len(seq) > TMVEC_SEQ_LIM:
                    excluded.write(f"{role}\t{identifier}\t{len(seq)}\n")
                    del records[identifier]
    if not queries or not targets:
        raise ValueError(f"TMvec requires queries and targets of at most {TMVEC_SEQ_LIM} residues")

    root = source.parent
    tm_model = root / "models" / "tmvec"
    t5_model = root / "models" / "prott5"
    t5_location = str(t5_model) if t5_model.is_dir() else PLM_REPO
    vectorizer = TMVec.from_pretrained(
        model_folder=str(tm_model) if tm_model.is_dir() else TMVEC_REPO,
        protlm_path=t5_location,
        protlm_tokenizer_path=t5_location,
    )
    target_ids = tuple(targets)
    query_ids = tuple(queries)
    torch.set_num_threads(int(os.environ["OMP_NUM_THREADS"]))
    with torch.no_grad(), output.open("w", encoding="utf-8", newline="") as stream:
        result = csv.writer(stream, delimiter="\t", lineterminator="\n")
        index = build_vector_index(vectorizer.vectorize_proteins(list(targets.values())))
        for start in range(0, len(query_ids), 32):
            batch_ids = query_ids[start:start + 32]
            vectors = vectorizer.vectorize_proteins([queries[identifier] for identifier in batch_ids])
            scores, indices = find_neighbors(index, vectors, len(target_ids))
            for identifier, rank_scores, ranking in zip(batch_ids, scores, indices, strict=True):
                for score, target_index in zip(rank_scores, ranking, strict=True):
                    result.writerow((identifier, target_ids[target_index], float(score)))


def _dhr(source, query, target, output):
    import torch

    sys.path.insert(0, str(source))
    from mydpr.model.biencoder import MyEncoder, dot_product_scores

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = MyEncoder.load_from_checkpoint(
        source.parent / "models" / "fastmsa-cpu.ckpt", map_location="cpu",
    )
    model = model.to(device).eval()
    # The upstream benchmark's SingleConverter takes at most 400 residues and
    # otherwise uses the alphabet's standard ESM special tokens and padding.
    convert_batch = model.alphabet.get_batch_converter(truncation_seq_length=400)

    def encode(records):
        vectors = []
        for start in range(0, len(records), 16):
            _, _, tokens = convert_batch(records[start:start + 16])
            vectors.append(model.forward_once(tokens.to(device)).cpu())
        return torch.cat(vectors, dim=0)

    queries = list(_fasta(query))
    targets = list(_fasta(target))
    with torch.no_grad(), output.open("w", encoding="utf-8", newline="") as stream:
        result = csv.writer(stream, delimiter="\t", lineterminator="\n")
        target_vectors = encode(targets)
        for start in range(0, len(queries), 16):
            batch = queries[start:start + 16]
            scores = dot_product_scores(encode(batch), target_vectors)
            for (identifier, _), row in zip(batch, scores.tolist(), strict=True):
                for (target_id, _), value in zip(targets, row, strict=True):
                    result.writerow((identifier, target_id, value))


def _replace_upstream(source: str, original: str, replacement: str) -> str:
    if source.count(original) != 1:
        raise RuntimeError(f"ERAST portability fix no longer matches pinned source: {original!r}")
    return source.replace(original, replacement)


def _scan_pfam(script: Path, fasta: Path, database: Path, output: Path) -> None:
    subprocess.run(
        [sys.executable, script, "-out", output, "-outfmt", "json",
         "-cpu", os.environ["OMP_NUM_THREADS"], fasta, database],
        check=True,
    )
    annotated = json.loads(output.read_text(encoding="utf-8"))
    # Upstream scanner omits sequences without a Pfam match, while
    # predict.py expects a mapping entry even for those inputs.
    for identifier, _ in _fasta(fasta):
        annotated.setdefault(identifier, [])
    output.write_text(json.dumps(annotated), encoding="utf-8")


def _erast(source, query, target, output):
    import torch

    scripts = source / "pipeline"
    root = source.parent
    sys.path.insert(0, str(scripts))
    # The local protein pipeline does not use the nucleotide-only Caduceus model.
    encode_path = scripts / "encode.py"
    encode_code = _replace_upstream(
        encode_path.read_text(encoding="utf-8"),
        "from models import CaduceusForSequenceClassification",
        "",
    )
    encode_code = _replace_upstream(
        encode_code, "    model.cuda()",
        '    model.to("cuda" if torch.cuda.is_available() else "cpu")',
    )
    encode = {}
    exec(compile(encode_code, str(encode_path), "exec"), encode)

    # Upstream predict.py omits the torch import and imports a reranking helper
    # that concatenates empty batches and duplicates the first hit for no clan.
    utils_path = scripts / "utils.py"
    utils_code = _replace_upstream(
        utils_path.read_text(encoding="utf-8"),
        "        labels=infer_batch(model,tokenizer,q, t_seqs)\n"
        "        indices=rerank(cands,labels)\n"
        "        new_indices=res[i][:1]+res[i][1:lengths[i]]+indices",
        "        labels=infer_batch(model,tokenizer,q, t_seqs) if cands else []\n"
        "        indices=rerank(cands,labels)\n"
        "        new_indices=res[i][:lengths[i]]+indices",
    )
    utils = types.ModuleType("utils")
    utils.torch = torch
    exec(compile(utils_code, str(utils_path), "exec"), utils.__dict__)
    sys.modules["utils"] = utils
    predict = runpy.run_path(str(scripts / "predict.py"), init_globals={"torch": torch})

    local_model = root / "models" / "esm2"
    model, tokenizer = encode["load_model"](
        str(local_model) if local_model.is_dir() else "facebook/esm2_t33_650M_UR50D", "p",
    )
    import numpy as np

    intermediates = []
    for input_fasta, name in ((query, "queries"), (target, "targets")):
        fasta = _clean_fasta(input_fasta, output.parent / f"{name}.fasta")
        pfam = output.parent / f"{name}.pfam.json"
        emb = output.parent / f"{name}.npy"
        _scan_pfam(scripts / "pfam_scan.py", fasta, root / "pfam", pfam)
        sequences = [sequence for _, sequence in _fasta(fasta)]
        # The upstream get_embs omits the required mode argument to infer_seq.
        vectors = [encode["infer_seq"](model, tokenizer, sequence, "p") for sequence in sequences]
        embeddings = torch.cat(vectors, dim=0).cpu().numpy()
        np.save(emb, embeddings, allow_pickle=False)
        intermediates.append((fasta, pfam, emb))
    del model, tokenizer
    torch.cuda.empty_cache()

    query_fasta, query_pfam, query_emb = intermediates[0]
    target_fasta, target_pfam, target_emb = intermediates[1]
    reranker = root / "models" / "ehsm"
    reranker_location = None if os.environ.get("HOMOBENCH_ERAST_NO_RERANK") == "1" else str(reranker)
    predict["pipeline"](
        output, query_pfam, target_pfam, query_emb, target_emb,
        query_fasta, target_fasta, reranker_location, "p",
    )


def main(argv):
    method, *paths = argv
    source, query, target, output = map(Path, paths)
    worker = {"PLMSearch": _plmsearch, "TMvec": _tmvec, "DHR": _dhr, "ERAST": _erast}[method]
    worker(source, query, target, output)


if __name__ == "__main__":
    main(sys.argv[1:])

"""Adapters for the six representation methods in the benchmark."""

from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Iterable

from . import native, rep_assets
from .models import Dataset, Hit

METHODS = ("GraSR", "TMvec", "PLMSearch", "DHR", "FoldExplorer", "ERAST")

_SOURCES = {
    "TMvec": ("valentynbez/tmvec", "6bdf11adff9884cff54e4f69927d40edebc80038"),
    "PLMSearch": ("maovshao/PLMSearch", "d6df1dc11fbdabb1365f183ac05f509e2d758636"),
    "DHR": ("ml4bio/Dense-Homolog-Retrieval", "d569ac23ddba15a18d0feb80da7f79b119620256"),
    "ERAST": ("TencentAILabHealthcare/ERAST", "4a649b4792bfe7bf8d4239f697664a6ae868923a"),
}
_DEPS = {
    "TMvec": (
        "numpy==1.26.4", "pandas==2.2.3", "lightning==2.5.1.post0", "pysam==0.23.3",
        "transformers==4.51.3", "sentencepiece==0.2.0", "faiss-cpu==1.10.0", "tqdm==4.67.1",
    ),
    "PLMSearch": (
        "numpy==1.26.4", "biopython==1.85", "fair-esm==2.0.0", "logzero==1.7.0", "tqdm==4.67.1",
    ),
    "DHR": (
        "numpy==1.26.4", "pytorch-lightning==2.5.1.post0", "fair-esm==2.0.0", "gdown==5.2.0",
    ),
    "ERAST": ("numpy==1.26.4", "transformers==4.51.3", "tqdm==4.67.1"),
}
_TORCH_VERSION = "torch==2.7.1"
_WORKER = Path(__file__).with_name("rep_workers.py").resolve()


def _run(argv, log: Path, *, cwd=None, env=None) -> None:
    with log.open("a", encoding="utf-8") as stream:
        stream.write(f"\n$ {shlex.join([str(arg) for arg in argv])}\n")
        stream.flush()
        result = subprocess.run(argv, cwd=cwd, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{Path(argv[0]).name} exited {result.returncode}. See {log}")


def _checkout(method: str, root: Path) -> Path:
    repo, revision = _SOURCES[method]
    source = root / "source"
    if not source.exists():
        with tempfile.TemporaryDirectory(prefix=".checkout-", dir=root) as stage_dir:
            stage = Path(stage_dir) / "source"
            stage.mkdir()
            _run(["git", "init", "-q", stage], root / "deploy.log")
            _run(
                ["git", "-C", stage, "fetch", "-q", "--depth", "1",
                 f"https://github.com/{repo}.git", revision],
                root / "deploy.log",
            )
            _run(["git", "-C", stage, "checkout", "-q", "--detach", "FETCH_HEAD"], root / "deploy.log")
            stage.rename(source)
    current = subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip()
    if current != revision:
        raise ValueError(f"{source}: expected upstream commit {revision}, found {current}")
    return source


def _python(method: str, root: Path) -> Path:
    name = f"HOMOBENCH_{method.upper()}_PYTHON"
    override = os.environ.get(name)
    if override:
        python = Path(override).expanduser().absolute()
        if not python.is_file() or not os.access(python, os.X_OK):
            raise ValueError(f"{name}: expected an executable Python path, found {python}")
        return python
    return root / "venv" / "bin" / "python"


def _environment(root: Path, threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env.setdefault("HF_HOME", str(root / "huggingface"))
    env.setdefault("TORCH_HOME", str(root / "torch"))
    env["OMP_NUM_THREADS"] = str(threads)
    env["MKL_NUM_THREADS"] = str(threads)
    return env


def deploy(method: str, tools: Path) -> None:
    if method in ("GraSR", "FoldExplorer"):
        from . import rep_structure

        rep_structure.deploy(method, tools)
        return
    import fcntl

    root = tools / method
    root.mkdir(parents=True, exist_ok=True)
    with (root / "deploy.lock").open("a", encoding="utf-8") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _checkout(method, root)
        python = _python(method, root)
        if not os.environ.get(f"HOMOBENCH_{method.upper()}_PYTHON"):
            requirements = (_TORCH_VERSION, *_DEPS[method])
            state = root / "requirements.installed"
            expected = "\n".join(requirements) + "\n"
            if not python.is_file() or not state.is_file() or state.read_text() != expected:
                (root / "tmp").mkdir(exist_ok=True)
                deploy_env = os.environ | {"TMPDIR": str(root / "tmp"), "PIP_NO_CACHE_DIR": "1"}
                _run([sys.executable, "-m", "venv", root / "venv"], root / "deploy.log", env=deploy_env)
                torch_index = os.environ.get("HOMOBENCH_TORCH_INDEX")
                if not torch_index:
                    build = "cu126" if shutil.which("nvidia-smi") else "cpu"
                    torch_index = f"https://download.pytorch.org/whl/{build}"
                _run(
                    [python, "-m", "pip", "install", "--index-url", torch_index, _TORCH_VERSION],
                    root / "deploy.log", env=deploy_env,
                )
                _run(
                    [python, "-m", "pip", "install", *_DEPS[method]],
                    root / "deploy.log", env=deploy_env,
                )
                state.write_text(expected, encoding="utf-8")
        if method == "DHR" and not _dhr_weights(root).is_file():
            _download_dhr(python, root)
        if method == "PLMSearch":
            rep_assets.prepare_plmsearch(root)
        if method == "ERAST":
            if not _erast_no_rerank():
                rep_assets.prepare_erast_model(root)
            hmmpress, hmmscan = _hmm_tools(tools, install=True)
            rep_assets.prepare_pfam(root, hmmpress, _with_hmmer_path(_environment(root, 1), hmmscan))
        _check_assets(method, root)


def _hmm_tools(tools: Path, *, install: bool = False) -> tuple[Path, Path]:
    try:
        return tuple(native._binary(tools, name, "Jackhmmer") for name in ("hmmpress", "hmmscan"))
    except RuntimeError:
        if not install:
            raise
    native.deploy("Jackhmmer", tools)
    return tuple(native._binary(tools, name, "Jackhmmer") for name in ("hmmpress", "hmmscan"))


def _with_hmmer_path(env: dict[str, str], hmmscan: Path) -> dict[str, str]:
    return env | {"PATH": str(hmmscan.parent) + os.pathsep + env.get("PATH", "")}


def _dhr_weights(root: Path) -> Path:
    return root / "models" / "fastmsa-cpu.ckpt"


def _download_dhr(python: Path, root: Path) -> None:
    # The official v1 README links a Google Drive checkpoint without a filename endpoint.
    asset = _dhr_weights(root)
    asset.parent.mkdir(exist_ok=True)
    temp = asset.with_suffix(".download")
    try:
        _run(
            [python, "-m", "gdown", "1fRqMwaiWnZ0msW_pp3ircaMIeIVxc4CX", "-O", temp],
            root / "deploy.log",
        )
        if not temp.is_file() or temp.stat().st_size < 1_000_000:
            raise ValueError(f"{temp}: DHR checkpoint download is missing or truncated")
        temp.replace(asset)
    finally:
        temp.unlink(missing_ok=True)


def _check_assets(method: str, root: Path) -> None:
    if method == "PLMSearch":
        predictor = root / "models" / "plmsearch.sav"
        if not predictor.is_file():
            raise FileNotFoundError(f"{predictor}: extract the official predictor (docs/representation.md)")
    if method == "DHR" and not _dhr_weights(root).is_file():
        raise FileNotFoundError(f"{_dhr_weights(root)}: deploy DHR or stage the official v1 checkpoint")
    if method == "ERAST":
        pfam = root / "pfam"
        for suffix in ("", ".dat", ".h3f", ".h3i", ".h3m", ".h3p"):
            path = pfam / f"Pfam-A.hmm{suffix}"
            if not path.is_file():
                raise FileNotFoundError(f"{path}: prepare a fixed Pfam release with hmmpress")
        if not _erast_no_rerank() and not (root / "models" / "ehsm" / "config.json").is_file():
            raise FileNotFoundError(f"{root / 'models' / 'ehsm'}: extract the official EHSM checkpoint")


def _erast_no_rerank() -> bool:
    return os.environ.get("HOMOBENCH_ERAST_NO_RERANK") == "1"


def _numeric_hits(path: Path) -> Iterable[Hit]:
    with path.open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            try:
                query, target, score = line.rstrip("\n").split("\t")
                yield Hit(query, target, float(score))
            except ValueError:
                raise ValueError(f"{path}:{line_number}: expected ID, ID, numerical score") from None


def _erast_hits(path: Path, queries: tuple[str, ...], targets: tuple[str, ...]) -> Iterable[Hit]:
    seen_queries = set()
    expected_targets = set(targets)
    with path.open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            row = json.loads(line)
            if not isinstance(row, dict):
                raise ValueError(f"{path}:{line_number}: invalid ERAST query ranking")
            query, ranking = row.get("query"), row.get("res")
            if (not isinstance(query, str) or query in seen_queries or not isinstance(ranking, list)
                    or any(not isinstance(target, str) for target in ranking)
                    or set(ranking) != expected_targets):
                raise ValueError(f"{path}:{line_number}: invalid ERAST query ranking")
            seen_queries.add(query)
            distinct = dict.fromkeys(target for target in ranking if target != query)
            for rank, target in enumerate(distinct, start=1):
                yield Hit(query, target, float(-rank))
    if seen_queries != set(queries):
        raise ValueError(f"{path}: ERAST did not return all input query IDs")


def search(method: str, dataset: Dataset, work: Path, tools: Path, threads: int) -> Iterable[Hit]:
    if method in ("GraSR", "FoldExplorer"):
        from . import rep_structure

        return rep_structure.search(method, dataset, work, tools, threads)
    root = tools / method
    python = _python(method, root)
    source = root / "source"
    if not python.is_file() or not source.is_dir():
        raise FileNotFoundError(f"{method}: deploy this method before running the benchmark")
    _check_assets(method, root)
    repository, commit = _SOURCES[method]
    metadata = {"repository": repository, "commit": commit}
    if method == "ERAST":
        metadata.update(score="negative_rank", ehsm_reranking=not _erast_no_rerank())
    (work / "method.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    output = work / ("rankings.jsonl" if method == "ERAST" else "rankings.tsv")
    env = _environment(root, threads)
    if method == "ERAST":
        _, hmmscan = _hmm_tools(tools)
        env = _with_hmmer_path(env, hmmscan)
    _run(
        [python, _WORKER, method, source, dataset.query_fasta, dataset.target_fasta, output],
        work / "search.log", env=env,
    )
    if method == "ERAST":
        return _erast_hits(output, dataset.query_ids, dataset.target_ids)
    return _numeric_hits(output)

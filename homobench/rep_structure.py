"""Pinned structural-embedding adapters for GraSR and FoldExplorer."""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Iterator

from .models import Dataset, Hit

_SOURCES = {
    "GraSR": (
        "chunqiux/GraSR",
        "476cd934c9a44f513e0dc101bda8700d07b94a55",
        {
            "LICENSE": "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986",
            "MoCo_LICENSE": "4b531055125dcda36059651634bdb424ad2612f4759b3d2067a731d2823d1cdc",
            "main.py": "485681fcb45eb7b113c8699354da269632ea112d6f05df7f1e1b6dd0e955b51b",
            "encode.py": "b8e2ff93cb2a5dfb9bf7cfadc5f809410eb58d6eb19b8310f578c7f44688022b",
            "model.py": "ee7a53b186663d7f4926b332e9d07bb58270d92540e3de046528893cb71ec33d",
            "moco.py": "0cd1c1d8064d1eacf2837471484a99ad368d1ade9fca135ba88acf26eb84d42d",
            "retrieval.py": "b765cfe1b722677d883f5058a9ed808854e42b833fd834bc128aa6ccb3189056",
            "saved_models/grasr_fold0.pkl": "dfa40290fa8a94fcea8038d9c1cc0162171542ca539fe6c852c10c44c4ee8c58",
            "saved_models/grasr_fold1.pkl": "4bd2a7e43ce528d24b5aa3b8becda75660f6b392a5e612a0ed6888abdfda878c",
            "saved_models/grasr_fold2.pkl": "5d7a6d1558b26ed04e3de856ff39aae4a74260b019713072bb40efb2931cf95e",
            "saved_models/grasr_fold3.pkl": "829bb20f355e159255f328926351e9b6942e15ba42c50aebd6eb5990b20ec035",
            "saved_models/grasr_fold4.pkl": "63d09d58b6150bc5d454f3609c9ba91ab59abd2b69cfe259cca1a900e5bb34a1",
        },
    ),
    "FoldExplorer": (
        "YuanLiu-SJTU/FoldExplorer",
        "4ca9cf52cffc33567021933c46564b01c8bccf95",
        {
            "LICENSE": "82656a050544ab820c9aa7b61433f5181f8e80cacd042377140962a3e3eb5721",
            "MoCo_LICENSE": "4b531055125dcda36059651634bdb424ad2612f4759b3d2067a731d2823d1cdc",
            "extract.py": "7bc88630a478708c1dddb8165f0e4ccebccbf8bab13ad1b199d709cce3b2053f",
            "util.py": "84846a2317985b8b3ab1ebec073f02814f57043ac7074e08b509f4f3112d5778",
            "encoder.py": "ae5f22f787da6ed49b0319c47de13f2c44eacc7f29f00e950059f094eb57a2e1",
            "moco.py": "4030f2521d9b0f2f217721dddf6bbc3c59803fab8b9a782fdb54a7b67ab4ecbe",
            "models/m1.pt": "8ac245e49f85a5bafe3a73e0e98dfddec34c2a9382dd04874334030ce4635fd4",
            "models/m2.pt": "f4a8bdbc780abf5985c39f4207bd649ac701f9bc24cb8e83e48dd6da353fc3c2",
            "models/m3.pt": "aa37212ca50302b40fbfc8d72a78adbb88a13d43dca79b74b26a95668439392d",
            "models/m4.pt": "e8c63fe7c5e19f965c7ea26cc4642e7e2245aef4136b7f3181cb6dfaba55d725",
            "models/m5.pt": "20044086b0e167570c01a99e85b9b3a5874c296f9b1a23a1dc0ffe25afcb2cbb",
        },
    ),
}

_ESM_BASE = "https://dl.fbaipublicfiles.com/fair-esm"
_ESM_FILES = (
    "models/esm2_t33_650M_UR50D.pt",
    "regression/esm2_t33_650M_UR50D-contact-regression.pt",
)
_FOLD_DEPS = (
    "einops==0.8.1", "fair-esm==2.0.0", "omegaconf==2.3.0",
    "torch-geometric==2.3.1", "tqdm==4.67.1",
)
_WORKER = Path(__file__).with_name("_rep_structure_worker.py").resolve()


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _download(url: str, path: Path, sha256: str | None = None) -> None:
    if path.is_file() and path.stat().st_size and (sha256 is None or _digest(path) == sha256):
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        partial = Path(stream.name)
    try:
        with urllib.request.urlopen(url, timeout=120) as response, partial.open("wb") as stream:
            shutil.copyfileobj(response, stream)
        if not partial.stat().st_size or (sha256 is not None and _digest(partial) != sha256):
            raise ValueError(f"failed integrity check for {url}")
        partial.replace(path)
    except OSError as error:
        raise RuntimeError(f"could not download {url}: {error}") from error
    finally:
        partial.unlink(missing_ok=True)


def _torch_home(installation: Path) -> Path:
    return Path(os.environ.get("TORCH_HOME", installation / "torch-cache")).expanduser().resolve()


def _install(python: Path, packages: tuple[str, ...], log_path: Path) -> None:
    pip = [str(python), "-m", "pip", "install", "--disable-pip-version-check", "--no-cache-dir"]
    commands = [
        [*pip, "--index-url", "https://download.pytorch.org/whl/cpu", packages[0]],
        [*pip, *packages[1:]],
    ]
    if not python.is_file():
        commands.insert(0, [sys.executable, "-m", "venv", str(python.parents[1])])
    with log_path.open("a", encoding="utf-8") as log:
        for command in commands:
            log.write(f"\n$ {subprocess.list2cmdline(command)}\n")
            log.flush()
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"installation failed (exit {result.returncode}), see {log_path}")


def deploy(method: str, tools: Path) -> None:
    import fcntl

    root = (tools / method).resolve()
    root.mkdir(parents=True, exist_ok=True)
    with (root / "deploy.lock").open("a", encoding="utf-8") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        _deploy(method, root)


def _deploy(method: str, root: Path) -> None:
    repo, commit, files = _SOURCES[method]
    # Fetch only inference code and the model ensemble. Some upstream repositories
    # also carry large prebuilt benchmark indices that are irrelevant here.
    for name, sha256 in files.items():
        url = f"https://raw.githubusercontent.com/{repo}/{commit}/{name}"
        _download(url, root / "upstream" / name, sha256)

    python = root / "venv" / "bin" / "python"
    ready = root / "environment-version"
    packages = ("torch==2.6.0", "numpy==1.26.4", "biopython==1.84")
    if method == "FoldExplorer":
        packages += _FOLD_DEPS
    version = "\n".join(packages) + "\n"
    if not python.is_file() or not ready.is_file() or ready.read_text() != version:
        ready.unlink(missing_ok=True)
        _install(python, packages, root / "deploy.log")
        ready.write_text(version)

    if method == "FoldExplorer":
        checkpoint_dir = _torch_home(root) / "hub" / "checkpoints"
        for remote in _ESM_FILES:
            _download(f"{_ESM_BASE}/{remote}", checkpoint_dir / Path(remote).name)


def _encode(
    method: str, side: str, source: Path, ids: tuple[str, ...], work: Path, root: Path,
    python: Path, env: dict[str, str], threads: int,
) -> None:
    upstream = root / "upstream"
    # Bound encoder memory when preparing a large structure library.
    batch_size = 10_000
    output = work / side
    output.mkdir()
    for i in range(0, len(ids), batch_size):
        batch = output / f"batch-{i // batch_size:06}"
        input_dir = batch / "pdb"
        input_dir.mkdir(parents=True)
        for identifier in ids[i : i + batch_size]:
            name = f"{identifier}.pdb"
            (input_dir / name).symlink_to((source / name).resolve())
        if method == "GraSR":
            command = [
                str(python), str(upstream / "main.py"), "-m", str(upstream / "saved_models"),
                "-q", "pdb", "-o", ".",
            ]
        else:
            (batch / "models").symlink_to(upstream / "models", target_is_directory=True)
            command = [
                str(python), str(_WORKER), "extract", str(upstream), str(threads),
            ]
        log_path = batch / "encode.log"
        with log_path.open("w", encoding="utf-8") as log:
            result = subprocess.run(command, cwd=batch, env=env, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"{method}: encoding failed (exit {result.returncode}), see {log_path}")
        filename = "query_descriptors.pkl" if method == "GraSR" else "descriptors.pkl"
        if not (batch / filename).is_file():
            raise RuntimeError(f"{method}: missing descriptor output, see {log_path}")


def search(
    method: str, dataset: Dataset, work: Path, tools: Path, threads: int,
) -> Iterator[Hit]:
    if dataset.query_structures is None or dataset.target_structures is None:
        raise ValueError(f"{method} needs PDB structures for both queries and targets")
    root = (tools / method).resolve()
    python = root / "venv" / "bin" / "python"
    if not python.is_file() or not (root / "environment-version").is_file():
        raise RuntimeError(f"{method} is missing its environment. Run deploy --methods {method} first.")
    torch_home = _torch_home(root)
    if method == "FoldExplorer" and not all(
        (torch_home / "hub" / "checkpoints" / Path(remote).name).is_file() for remote in _ESM_FILES
    ):
        raise RuntimeError("FoldExplorer is missing official ESM-2 weights. Run deploy --methods FoldExplorer.")
    env = {
        **os.environ,
        "TORCH_HOME": str(torch_home),
        "TORCH_FORCE_WEIGHTS_ONLY_LOAD": "1",
        "OMP_NUM_THREADS": str(threads),
        "MKL_NUM_THREADS": str(threads),
        "OPENBLAS_NUM_THREADS": str(threads),
    }
    _encode(method, "queries", dataset.query_structures, dataset.query_ids, work, root, python, env, threads)
    _encode(method, "targets", dataset.target_structures, dataset.target_ids, work, root, python, env, threads)

    command = [str(python), str(_WORKER), "score", method, str(work)]
    with (work / "score.log").open("w", encoding="utf-8") as log:
        with subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=log, text=True) as process:
            assert process.stdout is not None
            count = 0
            for line in process.stdout:
                query, target, score = line.rstrip("\n").split("\t")
                count += 1
                yield Hit(query, target, float(score))
            if process.wait():
                raise RuntimeError(f"{method}: descriptor scoring failed, see {work / 'score.log'}")
    if count != len(dataset.query_ids) * len(dataset.target_ids):
        raise RuntimeError(f"{method}: descriptor output omitted one or more query/target IDs")

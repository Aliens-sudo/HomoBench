"""Published assets for the local PLMSearch and ERAST workflows."""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import subprocess
import tarfile
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path, PurePosixPath

PLM_RECORD = "11480660"
ERAST_RECORD = "16879060"
PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.0/"


def _record_files(record: str):
    url = f"https://zenodo.org/api/records/{record}"
    try:
        with urllib.request.urlopen(url, timeout=120) as response:
            return json.load(response)["files"]
    except urllib.error.URLError as error:
        raise RuntimeError(f"Could not access {url}. See docs/representation.md for offline assets.") from error


def _zenodo_download(record: str, metadata: dict, path: Path) -> None:
    name = urllib.parse.quote(metadata["key"], safe="")
    url = f"https://zenodo.org/api/records/{record}/files/{name}/content"
    algorithm, expected = metadata["checksum"].split(":", maxsplit=1)
    with urllib.request.urlopen(url, timeout=120) as response, path.open("wb") as destination:
        shutil.copyfileobj(response, destination)
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, algorithm).hexdigest()
    if actual != expected or path.stat().st_size != metadata["size"]:
        raise ValueError(f"Zenodo release integrity check failed for {metadata['key']}")


def prepare_plmsearch(root: Path) -> None:
    models = root / "models"
    if (models / "plmsearch.sav").is_file():
        return
    release = next(
        (item for item in _record_files(PLM_RECORD)
         if item["key"].endswith("plmsearch_data.tar.gz")),
        None,
    )
    if release is None:
        raise ValueError("PLMSearch release lacks plmsearch_data.tar.gz. See docs/representation.md")
    names = {
        "plmsearch_data/model/plmsearch.sav": "plmsearch.sav",
        "plmsearch_data/model/esm/esm1b_t33_650M_UR50S.pt": "esm1b_t33_650M_UR50S.pt",
        "plmsearch_data/model/esm/esm1b_t33_650M_UR50S-contact-regression.pt":
            "esm1b_t33_650M_UR50S-contact-regression.pt",
    }
    models.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".plmsearch-", dir=root) as directory:
        staging = Path(directory)
        archive = staging / "release.tar.gz"
        _zenodo_download(PLM_RECORD, release, archive)
        with tarfile.open(archive, "r|*") as bundle:
            for entry in bundle:
                name = names.get(str(PurePosixPath(entry.name)))
                if name and entry.isfile():
                    with bundle.extractfile(entry) as source, (staging / name).open("wb") as output:
                        shutil.copyfileobj(source, output)
        if not (staging / "plmsearch.sav").is_file():
            raise ValueError("PLMSearch release lacks the published similarity predictor")
        for name in names.values():
            path = staging / name
            if path.is_file() and not (models / name).exists():
                path.rename(models / name)


def _classifier_checkpoint(directory: Path) -> Path:
    candidates = [
        config.parent for config in directory.rglob("config.json")
        if any((config.parent / filename).is_file() for filename in (
            "model.safetensors", "pytorch_model.bin", "model.safetensors.index.json",
            "pytorch_model.bin.index.json",
        ))
    ]
    if len(candidates) > 1:
        candidates = [
            path for path in candidates if any(
                name.endswith("ForSequenceClassification")
                for name in json.loads((path / "config.json").read_text()).get("architectures", [])
            )
        ]
    if len(candidates) != 1:
        raise ValueError("ERAST archive checkpoint is ambiguous. See docs/representation.md")
    return candidates[0]


def prepare_erast_model(root: Path) -> None:
    model = root / "models" / "ehsm"
    if (model / "config.json").is_file():
        return
    model.parent.mkdir(exist_ok=True)
    files = _record_files(ERAST_RECORD)
    archives = [item for item in files if item["key"].endswith((".zip", ".tar.gz", ".tgz", ".tar"))]
    if len(archives) > 1:
        archives = [item for item in archives if "ehsm" in item["key"].lower()]
    with tempfile.TemporaryDirectory(prefix=".erast-", dir=root) as directory:
        staging = Path(directory)
        unpacked = staging / "unpacked"
        unpacked.mkdir()
        if len(archives) == 1:
            archive = staging / "release"
            _zenodo_download(ERAST_RECORD, archives[0], archive)
            if zipfile.is_zipfile(archive):
                with zipfile.ZipFile(archive) as bundle:
                    bundle.extractall(unpacked)
            else:
                with tarfile.open(archive, "r:*") as bundle:
                    bundle.extractall(unpacked, filter="data")
        elif not archives:
            for item in files:
                name = PurePosixPath(item["key"])
                if name.is_absolute() or ".." in name.parts:
                    raise ValueError(f"Unsafe ERAST artifact name {name}")
                if name.suffix in (".json", ".safetensors", ".bin", ".txt", ".model"):
                    path = unpacked / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    _zenodo_download(ERAST_RECORD, item, path)
        _classifier_checkpoint(unpacked).rename(model)


def prepare_pfam(root: Path, hmmpress: Path, env: dict[str, str]) -> None:
    pfam = root / "pfam"
    if all((pfam / f"Pfam-A.hmm{suffix}").is_file()
           for suffix in ("", ".dat", ".h3f", ".h3i", ".h3m", ".h3p")):
        return
    pfam.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pfam-", dir=root) as directory:
        staging = Path(directory)
        for name in ("Pfam-A.hmm", "Pfam-A.hmm.dat"):
            if (pfam / name).is_file():
                (staging / name).symlink_to(pfam / name)
                continue
            with urllib.request.urlopen(f"{PFAM_URL}{name}.gz", timeout=120) as response:
                with gzip.GzipFile(fileobj=response) as compressed, (staging / name).open("wb") as dest:
                    shutil.copyfileobj(compressed, dest)
        with (root / "deploy.log").open("a", encoding="utf-8") as log:
            subprocess.run(
                [hmmpress, staging / "Pfam-A.hmm"], check=True, env=env, stdout=log,
                stderr=subprocess.STDOUT,
            )
        for path in staging.iterdir():
            if not path.is_symlink():
                path.replace(pfam / path.name)

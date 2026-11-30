"""Command-line workflow for downloading data, running methods, and scoring hits."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
import time
import uuid
from pathlib import Path

from . import data, native, representation
from .metrics import evaluate
from .models import dataset_digest, load_dataset, normalize_hits, read_hits, write_hits
from .tasks import evaluate_tasks

ADAPTERS = {
    **{name: native for name in native.METHODS},
    **{name: representation for name in representation.METHODS},
}
METHODS = (
    "GTalign", "TM-align", "Dali", "Foldseek",
    "GraSR", "TMvec", "PLMSearch", "DHR", "FoldExplorer", "ERAST",
    "BLAST", "DIAMOND", "Jackhmmer", "MMseqs2",
)
DEFAULT_K = (1, 5, 10, 50)
STRUCTURE_METHODS = {"GTalign", "TM-align", "Dali", "Foldseek", "GraSR", "FoldExplorer"}


def _method(value: str) -> str:
    matches = [name for name in METHODS if name.casefold() == value.casefold()]
    if not matches:
        raise argparse.ArgumentTypeError(f"unknown method: {value}")
    return matches[0]


def _positive_int(value: str) -> int:
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("expected a positive integer") from None
    if number < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return number


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    sub.add_parser("list", help="list benchmark datasets and retrieval methods")

    def add(stage, help_text):
        command = sub.add_parser(stage, help=help_text)
        command.add_argument(
            "--workspace", type=Path, default=Path(".homobench"),
            help="data, installations, and results root (default: .homobench)",
        )
        return command

    def input_dataset(command):
        group = command.add_mutually_exclusive_group(required=True)
        group.add_argument("--dataset", choices=data.DATASETS)
        group.add_argument("--dataset-dir", type=Path, help="prepared local dataset directory")

    def choose_methods(command, *, optional=False):
        command.add_argument(
            "--methods", type=_method, nargs="+", default=METHODS if optional else None,
            required=not optional, metavar="METHOD",
        )

    download = add("download", "download and prepare a reusable benchmark dataset")
    download.add_argument("--dataset", required=True, choices=data.DATASETS)
    deploy = add("deploy", "deploy selected retrieval methods")
    choose_methods(deploy)
    run = add("run", "run selected methods with an existing dataset and installation")
    input_dataset(run)
    choose_methods(run)
    run.add_argument("--threads", type=_positive_int, default=1)
    score = add("evaluate", "score benchmark run(s) or a standalone normalized hit TSV")
    input_dataset(score)
    choose_methods(score, optional=True)
    score.add_argument("--hits", type=Path, help="standalone TSV with HomoBench hit columns")
    score.add_argument("--output", type=Path, help="metrics JSON for --hits")
    score.add_argument("--k", type=_positive_int, nargs="+", default=DEFAULT_K)
    score.add_argument(
        "--target-error", type=float, help="calibrate Top-1 on an explicit validation split",
    )
    score.add_argument("--min-judged", type=_positive_int, default=1)
    workflow = add("all", "prepare data, deploy, search, and score in one command")
    input_dataset(workflow)
    choose_methods(workflow, optional=True)
    workflow.add_argument("--threads", type=_positive_int, default=1)
    workflow.add_argument("--k", type=_positive_int, nargs="+", default=DEFAULT_K)
    return parser


def _save_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(payload, stream, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _download(name: str, workspace: Path) -> Path:
    directory = workspace / "data" / name
    data.prepare(name, directory)
    load_dataset(directory)
    return directory


def _sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _revision() -> dict:
    repo = Path(__file__).resolve().parents[1]
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()
        changed = subprocess.check_output(["git", "status", "--porcelain"], cwd=repo, text=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        return {"revision": None, "working_tree_dirty": None}
    return {"revision": commit, "working_tree_dirty": bool(changed)}

def _dataset(args, workspace: Path):
    if args.dataset_dir is not None:
        root = args.dataset_dir
    elif args.stage == "all":
        root = _download(args.dataset, workspace)
    else:
        root = workspace / "data" / args.dataset
    return load_dataset(root)


def _search(method, dataset, digest, destination, tools, threads):
    # Each attempt owns its logs and intermediates. The pointer advances only after success.
    attempts = destination / "attempts"
    work = attempts / uuid.uuid4().hex
    work.mkdir(parents=True)
    print(f"[{method}] work directory: {work}", file=sys.stderr, flush=True)
    started = time.perf_counter()
    try:
        hits = normalize_hits(dataset, ADAPTERS[method].search(method, dataset, work, tools, threads))
        elapsed = time.perf_counter() - started
        write_hits(work / "hits.tsv", hits)
        manifest = {
            "status": "ok", "method": method, "dataset_sha256": digest,
            "hits_sha256": _sha256(work / "hits.tsv"), "hit_count": len(hits),
            "threads": threads, "wall_seconds": elapsed, "python": platform.python_version(),
            "platform": platform.platform(), **_revision(), "attempt": work.name,
        }
        _save_json(work / "run.json", manifest)
        _save_json(destination / "latest.json", manifest)
        return manifest
    except Exception as error:
        _save_json(work / "run.json", {"status": "failed", "method": method, "error": str(error)})
        raise


def _evaluate_run(method, dataset, digest, destination, ks, manifest=None, **calibration):
    if manifest is None:
        manifest = json.loads((destination / "latest.json").read_text(encoding="utf-8"))
    if manifest.get("status") != "ok" or manifest.get("dataset_sha256") != digest:
        raise ValueError(f"{method}: saved run is missing or uses different benchmark inputs")
    work = destination / "attempts" / manifest["attempt"]
    results = work / "hits.tsv"
    if _sha256(results) != manifest["hits_sha256"]:
        raise ValueError(f"{results}: hit file changed since the recorded run")
    hits = list(read_hits(results))
    if method == "ERAST" and calibration.get("target_error") is not None:
        raise ValueError("ERAST's rank-only output cannot calibrate a global score threshold")
    payload = {"run": manifest, **_score(dataset, hits, ks, **calibration)}
    report = work / f"metrics-{uuid.uuid4().hex}.json"
    _save_json(report, payload)
    return str(report)


def _score(dataset, hits, ks, **calibration):
    payload = {"metrics": evaluate(dataset, hits, ks, **calibration)}
    tasks = evaluate_tasks(dataset, hits, ks, **calibration)
    if tasks:
        payload["application_metrics"] = tasks
    return payload


def _comparison_table(path, results):
    fields = (
        "method", "status", "failed_stage", "evidence", "k", "eligible_queries", "returned",
        "query_macro_hit", "query_macro_recall", "family_macro_recall",
        "judged_precision", "precision_lower", "precision_upper", "unknown_fraction",
        "wall_seconds",
    )
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for method, result in results.items():
            base = {"method": method, "status": result["status"]}
            if "metrics" not in result:
                writer.writerow({**base, "failed_stage": result.get("stage")})
                continue
            payload = json.loads(Path(result["metrics"]).read_text(encoding="utf-8"))
            evidence = {"homology": payload["metrics"], **payload.get("application_metrics", {})}
            for view, metrics in evidence.items():
                for k, row in sorted(metrics["at_k"].items(), key=lambda item: int(item[0])):
                    if "macro" not in row:
                        continue
                    writer.writerow({
                        **base, "evidence": view, "k": k,
                        "eligible_queries": row["macro"]["recall"]["query_count"],
                        "returned": row["returned"],
                        "query_macro_hit": row["macro"]["hit"]["query_macro"],
                        "query_macro_recall": row["macro"]["recall"]["query_macro"],
                        "family_macro_recall": row["macro"]["recall"]["family_macro"],
                        "wall_seconds": payload["run"]["wall_seconds"],
                        **row["micro"],
                    })


def _failure(result, method, stage, error):
    error_text = str(error) or type(error).__name__
    result[method] = {"status": "failed", "stage": stage, "error": error_text,
                      "error_type": type(error).__name__}
    print(f"[{method}] {stage} failed: {error_text}", file=sys.stderr, flush=True)


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    if args.stage == "list":
        print("Datasets:", *data.DATASETS, sep="\n  ")
        print("Methods:", *METHODS, sep="\n  ")
        return 0

    try:
        return _execute(args)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        print(f"homobench: {error}", file=sys.stderr)
        return 1


def _execute(args) -> int:
    workspace = args.workspace.resolve()
    tools = workspace / "tools"
    if args.stage == "download":
        print(_download(args.dataset, workspace))
        return 0

    methods = tuple(dict.fromkeys(args.methods))
    if args.stage == "deploy":
        tools.mkdir(parents=True, exist_ok=True)
        results = {}
        for method in methods:
            try:
                ADAPTERS[method].deploy(method, tools)
                results[method] = {"status": "ok"}
            except Exception as error:
                _failure(results, method, "deploy", error)
        print(json.dumps(results, ensure_ascii=False, indent=2))
        return int(any(value["status"] != "ok" for value in results.values()))

    dataset = _dataset(args, workspace)
    digest = dataset_digest(dataset)
    calibration = (
        {"target_error": args.target_error, "min_judged": args.min_judged}
        if args.stage == "evaluate" else {}
    )
    if args.stage == "evaluate" and args.hits is not None:
        hits = normalize_hits(dataset, read_hits(args.hits))
        payload = {"dataset_sha256": digest, **_score(dataset, hits, tuple(args.k), **calibration)}
        if args.output is None:
            print(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False))
        else:
            _save_json(args.output.resolve(), payload)
            print(args.output.resolve())
        return 0
    if args.stage == "evaluate" and args.output is not None:
        raise ValueError("--output requires --hits")

    root = workspace / "results" / digest
    results = {}
    for method in methods:
        destination = root / method
        stage = args.stage
        try:
            manifest = None
            if args.stage in {"run", "all"} and method in STRUCTURE_METHODS:
                if dataset.query_structures is None or dataset.target_structures is None:
                    stage = "inputs"
                    raise ValueError(f"{method} requires both query and target PDB directories")
            if args.stage == "all":
                stage = "deploy"
                tools.mkdir(parents=True, exist_ok=True)
                ADAPTERS[method].deploy(method, tools)
            if args.stage in {"run", "all"}:
                stage = "run"
                manifest = _search(method, dataset, digest, destination, tools, args.threads)
            result = {"status": "ok"}
            if manifest is not None:
                result["run"] = str(destination / "attempts" / manifest["attempt"] / "run.json")
            if args.stage in {"evaluate", "all"}:
                stage = "evaluate"
                result["metrics"] = _evaluate_run(
                    method, dataset, digest, destination, tuple(args.k), manifest, **calibration,
                )
            results[method] = result
        except Exception as error:
            _failure(results, method, stage, error)
    summary = {"stage": args.stage, "dataset_sha256": digest, "methods": results}
    summary_path = root / f"{args.stage}-{uuid.uuid4().hex}.json"
    if args.stage in {"all", "evaluate"}:
        comparison = summary_path.with_suffix(".tsv")
        _comparison_table(comparison, results)
        summary["comparison_tsv"] = str(comparison)
    _save_json(summary_path, summary)
    print(summary_path)
    return int(any(value["status"] != "ok" for value in results.values()))


if __name__ == "__main__":
    sys.exit(main())

"""Command-line adapters for the sequence and structural alignment methods."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Iterable

from .models import Dataset, Hit

METHODS = (
    "BLAST", "DIAMOND", "Jackhmmer", "MMseqs2",
    "GTalign", "TM-align", "Dali", "Foldseek",
)

SEQUENCE_PACKAGES = {
    "BLAST": ("blast", "2.16.0", ("blastp", "makeblastdb")),
    "DIAMOND": ("diamond", "2.1.11", ("diamond",)),
    "Jackhmmer": ("hmmer", "3.4", ("jackhmmer", "hmmscan", "hmmpress")),
    "MMseqs2": ("mmseqs2", "15.6f452", ("mmseqs",)),
}
PIXI = (
    "https://github.com/prefix-dev/pixi/releases/download"
    "/v0.59.0/pixi-x86_64-unknown-linux-musl.tar.gz",
    "5155e776a75d9e9a79e672eca119154572a8641614afcf70b634b71ad9e5f4f2",
)
GTALIGN = (
    "https://raw.githubusercontent.com/minmarg/gtalign_alpha"
    "/852f491fa2e90d95138281f6b85fc41f92ef571f/Linux_installer_mp/bin/gtalign",
    "5b2a175081c7c0003d4ece3207be1fd682aaa962556e98bf7a82b8b935c14c63",
)
TMALIGN = (
    "https://codeload.github.com/pylelab/USalign/tar.gz"
    "/23f14ffcf8647f2dc1c0e01043db3a7f3a661c28",
    "2d485ac1e10ce04ce78372d4c7ea9b59567cffe3fa0463882b17bd71e9f79765",
)
FOLDSEEK = (
    "https://github.com/steineggerlab/foldseek/releases/download"
    "/10-941cd33/foldseek-linux-avx2.tar.gz",
    "e6a3e3860e76b0b7b858736f627fe680d4d7f0fc7298301d8a92b9f711d74ac7",
)
DALI = (
    "https://codeload.github.com/liisaholm/DaliLite.v5/tar.gz"
    "/152dc04c257019d1714bf198592a69853c3f4681",
    "0f7d0abc705d3ff3d691382747dd0797cee703c5c340553fa5b64f336e178c82",
)


def _binary(tools: Path, name: str, method: str) -> Path:
    candidates = [
        tools / "bin" / name,
        tools / "sequence" / method / ".pixi" / "envs" / "default" / "bin" / name,
    ]
    if method == "Dali":
        if os.environ.get("HOMOBENCH_DALI_HOME"):
            candidates.append(Path(os.environ["HOMOBENCH_DALI_HOME"]) / "bin" / name)
        candidates.extend((tools / "dali").glob(f"*/bin/{name}"))
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return path.resolve()
    found = shutil.which(name)
    if found:
        return Path(found).resolve()
    raise RuntimeError(f"{method} requires {name}. Run its deploy step or add it to PATH.")


def _run(args: list[str | Path], log: Path, cwd: Path | None = None,
         env: dict[str, str] | None = None) -> None:
    command = [str(arg) for arg in args]
    with log.open("a", encoding="utf-8") as output:
        print(f"$ {shlex.join(command)}", file=output, flush=True)
        try:
            subprocess.run(command, cwd=cwd, env=env, stdout=output,
                           stderr=subprocess.STDOUT, check=True)
        except (OSError, subprocess.CalledProcessError) as error:
            raise RuntimeError(f"{command[0]} failed: {error}. See {log}.") from error


def _download(url: str, destination: Path, sha256: str | None = None) -> None:
    with urllib.request.urlopen(url, timeout=120) as response, destination.open("wb") as out:
        shutil.copyfileobj(response, out)
    if sha256 is not None:
        with destination.open("rb") as source:
            actual = hashlib.file_digest(source, "sha256").hexdigest()
        if actual != sha256:
            raise RuntimeError(f"SHA-256 mismatch for {url}: {actual} != {sha256}.")


def _copy_executable(source: Path, destination: Path) -> None:
    temporary = source.parent / f".{destination.name}.install"
    shutil.copyfile(source, temporary)
    temporary.chmod(0o755)
    temporary.replace(destination)


def _extract_executable(artifact: Path, member_name: str, destination: Path) -> None:
    executable = artifact.parent / f".extract-{destination.name}"
    with tarfile.open(artifact) as archive:
        member = archive.extractfile(member_name)
        if member is None:
            raise RuntimeError(f"{artifact} lacks {member_name}.")
        with member, executable.open("wb") as output:
            shutil.copyfileobj(member, output)
    _copy_executable(executable, destination)


def _linux_amd64(method: str) -> None:
    if platform.system() != "Linux" or platform.machine() not in ("x86_64", "AMD64"):
        raise RuntimeError(f"Automatic {method} deployment requires Linux x86_64. "
                           "Install the upstream tool and add it to PATH.")


def _pixi_install(method: str, package: str, version: str, tools: Path,
                  temp: Path, log: Path) -> None:
    _linux_amd64(method)
    pixi = tools / "bin" / "pixi"
    if not pixi.exists():
        artifact = temp / "pixi.tar.gz"
        _download(PIXI[0], artifact, PIXI[1])
        _extract_executable(artifact, "pixi", pixi)
    prefix = tools / "sequence" / method
    prefix.mkdir(parents=True, exist_ok=True)
    manifest = prefix / "pixi.toml"
    manifest.write_text(
        '[workspace]\nname = "homobench-native"\n'
        'channels = ["conda-forge", "bioconda"]\nplatforms = ["linux-64"]\n\n'
        f'[dependencies]\n{package} = "={version}"\n',
        encoding="utf-8",
    )
    env = os.environ | {"PIXI_CACHE_DIR": str(tools / "pixi-cache")}
    _run([pixi, "install", "--manifest-path", manifest], log, env=env)


def _shell_safe(path: Path) -> str:
    # The upstream Makefile and Perl scripts interpolate some paths in shell commands.
    if not re.fullmatch(r"[A-Za-z0-9_./-]+", str(path)):
        raise RuntimeError(f"Dali requires paths without spaces or shell metacharacters: {path}")
    return str(path)


def _deploy_dali(tools: Path, temp: Path, log: Path) -> None:
    _shell_safe(tools)
    artifact = temp / "DaliLite.v5.tar.gz"
    _download(DALI[0], artifact, DALI[1])
    with tarfile.open(artifact) as archive:
        archive.extractall(temp, filter="data")
    source = next(path for path in temp.glob("DaliLite.v5-*") if path.is_dir())
    # Date() formats a two-digit day and a trailing NUL. The original
    # 11-byte buffer corrupts the current residue count on some builds.
    dssp = source / "src" / "dsspcmbi" / "DsspCMBI.c"
    content = dssp.read_bytes()
    old = b"char datestring[11];"
    if content.count(old) != 1:
        raise RuntimeError("Could not apply the DSSP date-buffer compatibility fix.")
    dssp.write_bytes(content.replace(old, b"char datestring[32];"))
    compiler = shutil.which("gfortran")
    if compiler is None:
        _pixi_install("Dali", "gfortran_linux-64", "14.4.0", tools, temp, log)
        compiler = _binary(tools, "x86_64-conda-linux-gnu-gfortran", "Dali")
    compiler = _shell_safe(Path(compiler))
    version = subprocess.check_output([compiler, "-dumpversion"], text=True).strip()
    flags = "-O3 -static-libgfortran"
    if int(version.split(".", 1)[0]) >= 10:
        flags += " -fallow-argument-mismatch"
    _run(["make", f"FC={compiler}", f"CFLAGS={flags}",
          "serialcompare", "pipe", "filter95fitz", "selfdccp", "pipedccp",
          "fssp", "puu", "puutos", "dsspcmbi"], log, cwd=source / "bin")
    # Serial pairwise searches use local DAT files and have no BLAST or MPI dependency.
    (source / "bin" / "dali.conf").write_text(
        "BLAST_DB = unused\nBLASTP_EXE = /bin/false\nMPIRUN_EXE = /bin/false\n",
        encoding="ascii",
    )
    dali_dir = tools / "dali"
    dali_dir.mkdir(exist_ok=True)
    source.replace(dali_dir / source.name)


def deploy(method: str, tools: Path) -> None:
    """Install an upstream tool locally, or reuse its executables on PATH."""
    if method not in METHODS:
        raise ValueError(f"Unknown native method: {method}")
    tools = tools.resolve()
    bin_dir = tools / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    executables = SEQUENCE_PACKAGES.get(method, ("", "", ()))[2]
    if not executables:
        executables = {
            "Foldseek": ("foldseek",), "TM-align": ("TMalign",),
            "GTalign": ("gtalign",), "Dali": ("dali.pl", "import.pl", "serialcompare"),
        }[method]
    try:
        for binary in executables:
            _binary(tools, binary, method)
        return
    except RuntimeError:
        pass

    log = tools / f"deploy-{method}.log"
    with tempfile.TemporaryDirectory(prefix=f".install-{method}-", dir=tools) as directory:
        temp = Path(directory)
        if method in SEQUENCE_PACKAGES:
            package, version, _ = SEQUENCE_PACKAGES[method]
            _pixi_install(method, package, version, tools, temp, log)
        elif method == "GTalign":
            _linux_amd64(method)
            artifact = temp / "gtalign-bin"
            _download(GTALIGN[0], artifact, GTALIGN[1])
            _copy_executable(artifact, bin_dir / "gtalign")
        elif method == "Foldseek":
            _linux_amd64(method)
            artifact = temp / "foldseek.tar.gz"
            _download(FOLDSEEK[0], artifact, FOLDSEEK[1])
            _extract_executable(artifact, "foldseek/bin/foldseek", bin_dir / "foldseek")
        elif method == "TM-align":
            artifact = temp / "usalign.tar.gz"
            _download(TMALIGN[0], artifact, TMALIGN[1])
            with tarfile.open(artifact) as archive:
                archive.extractall(temp, filter="data")
            source_dir = next(temp.glob("USalign-*"))
            _run(["make", "TMalign"], log, cwd=source_dir)
            _copy_executable(source_dir / "TMalign", bin_dir / "TMalign")
        elif method == "Dali":
            _deploy_dali(tools, temp, log)
        for binary in executables:
            _binary(tools, binary, method)


def _tabular_hits(output: Path) -> Iterable[Hit]:
    with output.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 7:
                raise ValueError(f"{output}:{number}: expected seven tab-separated columns.")
            yield Hit(fields[0], fields[1], float(fields[2]), *map(int, fields[3:]))


def _jackhmmer_hits(output: Path) -> Iterable[Hit]:
    with output.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 6:
                raise ValueError(f"{output}:{number}: bad Jackhmmer target table.")
            yield Hit(fields[2], fields[0], float(fields[5]))


def _sequence_hits(method: str, ds: Dataset, run: Path, tools: Path,
                   threads: int) -> Iterable[Hit]:
    output = run / "native-hits.tsv"
    log = run / "command.log"
    query = ds.query_fasta
    target = ds.target_fasta
    count = str(len(ds.target_ids))
    if method == "BLAST":
        database = run / "blast-db"
        _run([_binary(tools, "makeblastdb", method), "-in", target,
              "-dbtype", "prot", "-out", database], log)
        _run([_binary(tools, "blastp", method), "-query", query, "-db", database,
              "-out", output, "-outfmt", "6 qseqid sseqid bitscore qstart qend sstart send",
              "-max_target_seqs", count, "-num_threads", str(threads)], log)
    elif method == "DIAMOND":
        database = run / "diamond-db"
        diamond = _binary(tools, "diamond", method)
        _run([diamond, "makedb", "--in", target, "--db", database,
              "--threads", str(threads)], log)
        _run([diamond, "blastp", "--query", query, "--db", database, "--out", output,
              "--outfmt", "6", "qseqid", "sseqid", "bitscore", "qstart", "qend", "sstart", "send",
              "--max-target-seqs", "0", "--threads", str(threads)], log)
    elif method == "Jackhmmer":
        _run([_binary(tools, "jackhmmer", method), "--cpu", str(threads),
              "--tblout", output, "--noali", query, target], log)
        yield from _jackhmmer_hits(output)
        return
    elif method == "MMseqs2":
        _run([_binary(tools, "mmseqs", method), "easy-search", query, target,
              output, run / "tmp", "--format-output",
              "query,target,bits,qstart,qend,tstart,tend", "--max-seqs", count,
              "--threads", str(threads)], log)
    yield from _tabular_hits(output)


def _pdb_id(description: str) -> str:
    file_part = description.rsplit(" Chn:", 1)[0]
    return Path(file_part.removesuffix(".pdb")).name


def _gtalign_hits(run: Path, tools: Path, query: Path, target: Path,
                  count: int) -> Iterable[Hit]:
    out = run / "gtalign"
    out.mkdir()
    _run([_binary(tools, "gtalign", "GTalign"), f"--qrs={query}", f"--rfs={target}",
          "-o", out, "--outfmt=1", "--sort=2", f"--nhits={count}", f"--nalns={count}",
          "--cpu-threads=1", "--dev-min-length=3", "--pre-score=0", "-s", "0"],
         run / "command.log")
    for path in sorted(out.glob("*.json")):
        with path.open(encoding="utf-8") as stream:
            result = json.load(stream)["gtalign_search"]
        query_id = _pdb_id(result["query"]["description"])
        for row in result["search_results"]:
            record = row["hit_record"]
            target_id = _pdb_id(record["reference_description"])
            aln = record["alignment"]
            yield Hit(query_id, target_id, float(aln["tmscore_query"]),
                      int(aln["query_from"]), int(aln["query_to"]),
                      int(aln["refn_from"]), int(aln["refn_to"]))


def _tmalign_hit(binary: Path, query: Path, target: Path) -> Hit:
    cmd = [str(binary), str(query), str(target), "-outfmt", "1"]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    lines = result.stdout.splitlines()
    indices = [index for index, line in enumerate(lines) if line.startswith(">")]
    if len(indices) != 2:
        raise RuntimeError(f"TM-align produced no pairwise alignment for {query} and {target}. "
                           f"{result.stdout}\n{result.stderr}")
    first, second = indices
    score = float(lines[first].split("TM-score=", 1)[1].split()[0])
    qpos = tpos = 0
    pairs = []
    for qletter, tletter in zip(lines[first + 1], lines[second + 1], strict=True):
        qpos += qletter != "-"
        tpos += tletter != "-"
        if qletter != "-" and tletter != "-":
            pairs.append((qpos, tpos))
    if not pairs:
        return Hit(query.stem, target.stem, score)
    return Hit(query.stem, target.stem, score,
               pairs[0][0], pairs[-1][0], pairs[0][1], pairs[-1][1])


def _tmalign_hits(tools: Path, queries: tuple[Path, ...], targets: tuple[Path, ...],
                  threads: int) -> Iterable[Hit]:
    binary = _binary(tools, "TMalign", "TM-align")
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for query in queries:
            yield from pool.map(lambda target: _tmalign_hit(binary, query, target), targets)


def _dali_code(number: int) -> str:
    digits = "0123456789abcdefghijklmnopqrstuvwxyz"
    if not 0 <= number < len(digits) ** 3:
        raise ValueError("Dali adapter supports at most 46,656 structures per run.")
    return "h" + "".join(digits[number // 36 ** place % 36] for place in (2, 1, 0))


def _dali_stage(source: Path, destination: Path) -> None:
    with source.open(encoding="ascii") as stream, destination.open("w", encoding="ascii") as out:
        chain = None
        for line in stream:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            if chain is None:
                chain = line[21]
            if line[21] == chain:
                out.write(line[:21] + "A" + line[22:])
        out.write("END\n")


def _dali_hits(run: Path, tools: Path, queries: tuple[Path, ...],
               targets: tuple[Path, ...]) -> Iterable[Hit]:
    import_script = _binary(tools, "import.pl", "Dali")
    dali = _binary(tools, "dali.pl", "Dali")
    _shell_safe(import_script)
    _shell_safe(dali)
    dat = run / "DAT"
    dat.mkdir()
    log = run / "command.log"
    entries: dict[Path, str] = {}
    for path in (*queries, *targets):
        if path in entries:
            continue
        code = _dali_code(len(entries))
        entries[path] = code
        staged = run / f"{code}.pdb"
        _dali_stage(path, staged)
        _run([import_script, "--pdbfile", staged.name, "--pdbid", code, "--dat", dat.name,
              "--clean"], log, cwd=run)
        dat_file = dat / f"{code}A.dat"
        if not dat_file.is_file():
            raise RuntimeError(f"Dali import did not produce {code}A.dat for {path}. See {log}.")
        with dat_file.open(encoding="ascii") as stream:
            header = stream.readline().split()
        if len(header) < 3 or header[:2] != [">>>>", f"{code}A"] or int(header[2]) < 1:
            raise RuntimeError(f"Dali import produced no usable residues for {path}. See {log}.")
    summary_row = re.compile(r"^\s*\d+:\s+([a-z0-9]{4})-?A\s+(-?\d+(?:\.\d+)?)\b", re.I)
    segment_row = re.compile(
        r"^\s*\d+:\s+[a-z0-9]{4}-?A\s+([a-z0-9]{4})-?A"
        r"\s+(\d+)\s*-\s*(\d+)\s*<=>\s*(\d+)\s*-\s*(\d+)",
        re.I,
    )
    (run / "query.list").write_text("".join(f"{entries[q]}A\n" for q in queries), encoding="ascii")
    (run / "target.list").write_text("".join(f"{entries[t]}A\n" for t in targets), encoding="ascii")
    _run([dali, "--query", "query.list", "--db", "target.list", "--dat1", dat.name,
          "--dat2", dat.name, "--outfmt", "summary,equivalences", "--clean"], log, cwd=run)
    by_code = {entries[target]: target.stem for target in targets}
    for query in queries:
        report = run / f"{entries[query]}A.txt"
        if not report.is_file():
            raise RuntimeError(f"Dali did not report results for {query.stem}. See {log}.")
        summary = report.read_text(encoding="utf-8")
        if not re.search(r"^#\s*No:\s+Chain\s+Z\b", summary, re.M):
            raise RuntimeError(f"Dali's report for {query.stem} lacks the summary table. See {log}.")
        scores: dict[str, float] = {}
        segments: dict[str, list[tuple[int, ...]]] = {}
        for line in summary.splitlines():
            score = summary_row.match(line)
            segment = segment_row.match(line)
            if score:
                scores[score[1].lower()] = float(score[2])
            if segment:
                segments.setdefault(segment[1].lower(), []).append(tuple(map(int, segment.groups()[1:])))
        for code, score in scores.items():
            if code not in by_code:
                raise RuntimeError(f"Dali's report contains an unexpected structure {code}. See {report}.")
            if code in segments:
                qstarts, qends, tstarts, tends = zip(*segments[code])
                yield Hit(query.stem, by_code[code], score,
                          min(qstarts), max(qends), min(tstarts), max(tends))
            else:
                yield Hit(query.stem, by_code[code], score)


def _structures(directory: Path | None, ids: tuple[str, ...], staged: Path) -> tuple[Path, ...]:
    if directory is None:
        raise RuntimeError("This method requires prepared query and target PDB structures.")
    staged.mkdir()
    paths = []
    for identifier in ids:
        source = directory / f"{identifier}.pdb"
        if source.is_file():
            destination = staged / source.name
            destination.symlink_to(source.resolve())
            paths.append(destination)
    return tuple(paths)


def search(method: str, dataset: Dataset, work: Path, tools: Path,
           threads: int) -> Iterable[Hit]:
    """Execute a method, keeping the underlying tool's files and command log."""
    if method not in METHODS:
        raise ValueError(f"Unknown native method: {method}")
    if threads < 1:
        raise ValueError("threads must be at least 1.")
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=f"{method}-", dir=work))
    if method in SEQUENCE_PACKAGES:
        yield from _sequence_hits(method, dataset, run, tools, threads)
        return

    query = run / "query"
    target = run / "target"
    queries = _structures(dataset.query_structures, dataset.query_ids, query)
    targets = _structures(dataset.target_structures, dataset.target_ids, target)
    if not queries or not targets:
        raise RuntimeError(f"{method} requires at least one query and target PDB.")
    if method == "Foldseek":
        output = run / "native-hits.tsv"
        _run([_binary(tools, "foldseek", method), "easy-search", query, target,
              output, run / "tmp", "--format-output",
              "query,target,bits,qstart,qend,tstart,tend", "--max-seqs", str(len(targets)),
              "--threads", str(threads)], run / "command.log")
        for hit in _tabular_hits(output):
            yield Hit(_pdb_id(hit.query), _pdb_id(hit.target), hit.score,
                      hit.qstart, hit.qend, hit.tstart, hit.tend)
    elif method == "GTalign":
        yield from _gtalign_hits(run, tools, query, target, len(targets))
    elif method == "TM-align":
        yield from _tmalign_hits(tools, queries, targets, threads)
    elif method == "Dali":
        yield from _dali_hits(run, tools, queries, targets)

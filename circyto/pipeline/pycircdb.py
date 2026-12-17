"""Run a separately installed pycircdb CLI and attach audited, feature-level evidence."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import anndata as ad

from circyto import __version__
from circyto.multimodal.sync import read_h5mu, write_h5mu
from circyto.pipeline.import_circ import _sha256, _table
from circyto.pipeline.pycircdb_match import (
    DATABASES,
    declarations,
    parse_databases,
    queries,
    reconcile,
    summarize,
)


def _read_input(path):
    if path.suffix.lower() == ".tsv":
        var = _table(path, ["circ_id", "chrom", "start", "end", "strand"])
        return var.set_index("circ_id"), {}, None
    if path.suffix.lower() == ".h5ad":
        data = circ = ad.read_h5ad(path)
    elif path.suffix.lower() == ".h5mu":
        try:
            data = read_h5mu(path)
        except ImportError as exc:
            raise ValueError("H5MU annotation requires circyto[mudata]") from exc
        if "circ" not in data.mod:
            raise ValueError("H5MU requires a circ modality")
        circ = data.mod["circ"]
    else:
        raise ValueError("Expected .tsv, .h5ad or .h5mu")
    if "pycircdb" in circ.uns:
        raise ValueError(
            "Input already contains pycircdb provenance. Use the original input."
        )
    return circ.var, circ.uns, data


def _save_object(data, summary, metrics, stage):
    if data is None:
        return
    circ = data.mod["circ"] if hasattr(data, "mod") else data
    if not circ.var_names.equals(summary.index):
        raise ValueError("Feature order changed during annotation")
    for key in summary:
        circ.var[key] = summary[key].to_numpy()
    circ.uns["pycircdb"] = {
        "schema_version": metrics["schema_version"],
        "summary_json": json.dumps(metrics, sort_keys=True),
    }
    if circ is data:
        circ.write_h5ad(stage / "circ_annotated.h5ad")
    else:
        # Pull only the new columns. Existing global and RNA metadata remain authoritative.
        if any(f"circ:{key}" in data.var for key in summary):
            raise ValueError("Conflicting global MuData annotation columns")
        data.pull_var(columns=list(summary), mods=["circ"], prefix_unique=True)
        write_h5mu(data, stage / "annotated.h5mu")


def _run_backend(stage, build, keys, databases, executable, cache):
    command_path = shutil.which(executable)
    if not command_path:
        raise ValueError(
            "Install pycircdb separately or set --pycircdb-bin to its executable"
        )
    cache.mkdir(exist_ok=True, parents=True)
    config = {
        "global_parameters": {
            "output_dir": "raw",
            "tmp_dir": str(cache),
            "max_tasks": 1,
        },
        "samples": {"circyto": {"reference": build, "file_path": "queries.txt"}},
    }
    (stage / "queries.txt").write_text(
        "".join(k + "\n" for k in keys), encoding="utf-8"
    )
    (stage / "config.json").write_text(
        json.dumps(config, indent=2) + "\n", encoding="utf-8"
    )
    command = [
        str(Path(command_path).absolute()),
        "-c",
        "config.json",
        "annotate",
        "-d",
        ",".join(databases),
    ]
    # The upstream CLI can warn about a missing reference and still exit zero.
    with (stage / "backend.log").open("wb") as log:
        result = subprocess.run(
            command,
            cwd=stage,
            stdout=log,
            stderr=subprocess.STDOUT,
            env={**os.environ, "NO_COLOR": "1"},
            check=False,
        )
    output = (stage / "backend.log").read_text(encoding="utf-8", errors="replace")
    if result.returncode:
        raise RuntimeError(
            f"pycircdb exited with code {result.returncode}: {output[-1200:]}"
        )
    failure = re.search(
        r"failed\s+to\s+download[^\n]*|checksum\s+mismatch[^\n]*|md5\s+mismatch[^\n]*",
        output,
        re.IGNORECASE,
    )
    if failure:
        raise RuntimeError(f"Incomplete pycircdb database run: {failure.group()}")
    for db in databases:
        filename = ("circRNADb" if db == "circrnadb" else db) + "_lookup.parquet"
        lookup = cache / "lookup_tables" / filename
        if not lookup.is_file() or not lookup.stat().st_size:
            raise RuntimeError(f"Missing pycircdb lookup table: {filename}")
    return _verify_report(stage / "raw", build, databases, len(keys))


def _verify_report(raw, build, databases, n_keys):
    reports = list(raw.glob("execution_report_*.txt"))
    if len(reports) != 1:
        raise ValueError("Expected exactly one pycircdb execution report")
    report = reports[0].read_text(encoding="utf-8")

    def field(name):
        values = re.findall(
            rf"^[ \t]*{re.escape(name)}[ \t]*:[ \t]*(.+)$", report, re.MULTILINE
        )
        if len(values) != 1 or not values[0].strip():
            raise ValueError(f"Missing or ambiguous pycircdb report field: {name}")
        return values[0].strip()

    if field("reference") != build or set(
        parse_databases(field("Annotation databases"))
    ) != set(databases):
        raise ValueError("pycircdb report disagrees with requested build or databases")
    versions = {
        "pycircdb_version": field("pycircdb version"),
        "database_version": field("Database version"),
    }
    if "Mapping Statistics" not in report:
        raise ValueError("Incomplete pycircdb execution report")
    stats = {}
    for name, count, total in re.findall(
        r"^\s*(\w+)\s+\[(\d+)/(\d+)\]", report, re.MULTILINE
    ):
        if int(total) != n_keys or name.lower() in stats:
            raise ValueError(
                "Incorrect or duplicate query totals in pycircdb execution report"
            )
        stats[name.lower()] = int(count)
    # Empty lookups produce neither a file nor a statistics line in pycircdb 1.0.3.
    files = {}
    for path in (raw / "circyto").glob("*_hits.txt"):
        db = path.name.removesuffix("_hits.txt").lower()
        if db in files or db not in databases or db not in stats:
            raise ValueError(f"Unexpected or unreported hit file: {path.name}")
        files[db] = (path, stats[db])
    if set(stats) != set(files):
        raise ValueError("Missing hit file listed in pycircdb report")
    return versions, files


def annotate_pycircdb(
    *,
    input_path: Path,
    outdir: Path,
    genome_build: str | None = None,
    coordinate_convention: str | None = None,
    databases: str = "circatlas,circbase",
    executable: str = "pycircdb",
    cache_dir: Path | None = None,
) -> dict:
    """Stage a fresh, non-destructive annotation bundle for one human assembly."""
    input_path, outdir = Path(input_path), Path(outdir)
    if outdir.exists() or outdir.is_symlink():
        raise ValueError(f"Output already exists: {outdir}")
    cache = Path(cache_dir or "~/.cache/circyto/pycircdb").expanduser().resolve()
    if cache.is_relative_to(outdir.resolve()):
        raise ValueError("Use a separate cache outside the new output directory")
    for managed in ("lookup_tables", "annotation_tables"):
        if any(
            path.resolve().is_relative_to((cache / managed).resolve())
            for path in (input_path, outdir)
        ):
            raise ValueError(
                "Keep inputs and results outside the managed database cache"
            )
    databases = parse_databases(databases)
    source_hash = _sha256(input_path)
    var, uns, data = _read_input(input_path)
    build, convention = declarations(
        var, uns, genome_build, coordinate_convention, data=data
    )
    features = queries(var, convention)
    keys = sorted({str(q) for q in features.values() if q})
    outdir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=".circyto-pycircdb-", dir=outdir.parent
    ) as tmp:
        stage = Path(tmp) / "bundle"
        stage.mkdir()
        versions, files = _run_backend(stage, build, keys, databases, executable, cache)
        try:
            hits, loci = reconcile(features, files, build)
        except csv.Error as exc:
            raise ValueError(f"Malformed pycircdb TSV: {exc}") from exc
        # Upstream writes no-hits across ALL lookups before applying -d.
        missing = {str(q) for name, q in features.items() if q and name not in hits}
        no_hits = stage / "raw/circyto_no_hits.txt"
        reported = (
            set(no_hits.read_text(encoding="utf-8").splitlines())
            if no_hits.exists()
            else set()
        )
        if reported - missing or (
            len(databases) == len(DATABASES) and reported != missing
        ):
            raise ValueError(
                "pycircdb no-hit evidence contradicts selected database results"
            )
        summary = summarize(features, hits, loci, databases, stage)
        exact_counts = Counter(
            r.database
            for rows in hits.values()
            for r in rows
            if r.match_class == "exact_stranded"
        )
        metrics = {
            "schema_version": "circyto.pycircdb.v1",
            "circyto_version": __version__,
            **versions,
            "genome_build": build,
            "input_coordinate_convention": convention,
            "query_coordinate_convention": "0-based-half-open",
            "database_names": list(databases),
            "input_sha256": source_hash,
            "n_features": len(features),
            "n_unique_queries": len(keys),
            "n_queried_features": sum(q is not None for q in features.values()),
            "n_exact_features": int((summary.pycircdb_n_exact_databases > 0).sum()),
            "status_counts": dict(Counter(summary.pycircdb_annotation_status)),
            "exact_feature_counts": {
                db: sum(
                    db in names.split(";") for names in summary.pycircdb_exact_sources
                )
                for db in databases
            },
            "exact_record_counts": {db: exact_counts[db] for db in databases},
            "evidence_sha256": {
                path.relative_to(stage).as_posix(): _sha256(path)
                for path in sorted(stage.rglob("*.txt"))
                + [stage / "matches.tsv", stage / "candidate_metadata.tsv"]
            },
        }
        _save_object(data, summary, metrics, stage)
        (stage / "summary.json").write_text(
            json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        if _sha256(input_path) != source_hash:
            raise ValueError("Input changed during annotation")
        if outdir.exists() or outdir.is_symlink():
            raise ValueError("Output was created during annotation")
        stage.rename(outdir)
    return metrics

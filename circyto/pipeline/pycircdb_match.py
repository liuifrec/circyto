"""Reconcile pycircdb's pooled hits to original BSJs without inferring IDs."""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from circyto.pipeline.import_circ import COORDINATES, _ids

BUILDS = {"hg19": "hg19", "grch37": "hg19", "hg38": "hg38", "grch38": "hg38"}
DATABASES = (
    "arraystar",
    "circatlas",
    "circbank",
    "circbase",
    "circpedia",
    "circrnadb",
    "cscd",
    "exorbase",
)
CHROM = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)")
COORD = re.compile(r"(chr\w+):([0-9]+)-([0-9]+)(?:\|([+-]))?")


def parse_databases(value: str) -> tuple[str, ...]:
    if value.strip().lower() == "all":
        return DATABASES
    names = tuple(name.strip().lower() for name in value.split(","))
    if set(names) - set(DATABASES) or len(names) != len(set(names)):
        raise ValueError(
            f"Choose unique annotation databases from {', '.join(DATABASES)}"
        )
    return names


def declarations(var, uns, genome_build, coordinate_convention, *, data=None):
    """Require one consistent declaration for the complete feature set."""

    metadata_sources = [uns, uns.get("circyto", {})]
    cells = []
    if data is not None:
        cells.append(data.obs)
        if hasattr(data, "mod"):
            cells.append(data.mod["circ"].obs)
            metadata_sources.extend([data.uns, data.uns.get("circyto", {})])

    def resolve(fields, supplied, choices):
        values = set()
        for field in fields:
            for metadata in metadata_sources:
                if isinstance(metadata, dict) and field in metadata:
                    values.add(str(metadata[field]))
            if field in var:
                if var[field].isna().any():
                    raise ValueError(f"Missing {field} in feature metadata")
                values.update(map(str, var[field].unique()))
        if supplied is not None:
            values.add(supplied)
        normalized = {choices.get(v.strip().lower()) for v in values}
        if len(normalized) != 1 or None in normalized:
            flag = "--" + fields[0].replace("_", "-")
            raise ValueError(
                f"Missing, unsupported or conflicting {fields[0]}: {sorted(values)}. Check {flag}."
            )
        selected = normalized.pop()
        # Partial cell metadata cannot establish a build, but may contradict it.
        for obs in cells:
            for field in fields:
                if field in obs:
                    for value in obs[field].dropna().unique():
                        if (
                            str(value).strip()
                            and choices.get(str(value).strip().lower()) != selected
                        ):
                            raise ValueError(f"Conflicting {field} in cell metadata")
        return selected

    return (
        resolve(("genome_build", "assembly"), genome_build, BUILDS),
        resolve(
            ("coordinate_convention",),
            coordinate_convention,
            {c: c for c in COORDINATES},
        ),
    )


@dataclass(frozen=True, order=True)
class Junction:
    chrom: str
    start: int
    end: int
    strand: str

    def __str__(self):
        suffix = f"|{self.strand}" if self.strand else ""
        return f"{self.chrom}:{self.start}-{self.end}{suffix}"


def queries(var: pd.DataFrame, convention: str) -> dict[str, Junction | None]:
    """Keep unsupported contigs in the result, with no lookup attempted."""
    required = ["chrom", "start", "end", "strand"]
    if not var.columns.is_unique or not set(required).issubset(var.columns):
        raise ValueError(
            "Expected distinct feature columns including chrom, start, end and strand"
        )
    ids = _ids(var.index, "circRNA feature")
    if "circ_id" in var and _ids(var.circ_id, "circ_id") != ids:
        raise ValueError("circ_id must equal the circRNA feature index in order")
    if any(col.startswith("pycircdb_") for col in var.columns):
        raise ValueError(
            "Input already contains pycircdb_ annotations. Use the original input."
        )
    result = {}
    for name, chrom, start, end, strand in var[required].itertuples(name=None):
        if (
            not isinstance(chrom, str)
            or not re.fullmatch(r"[\w.-]+", chrom)
            or chrom in {".", "NA", "chr"}
        ):
            raise ValueError(f"{name}: invalid chromosome")
        chrom = chrom.removeprefix("chr")
        chrom = "chr" + ("M" if chrom == "MT" else chrom)
        if not all(re.fullmatch(r"[0-9]+(?:\.0+)?", str(v)) for v in (start, end)):
            raise ValueError(f"{name}: start and end must be finite integers")
        start = int(str(start).split(".")[0]) - int(convention == "1-based-closed")
        end = int(str(end).split(".")[0])
        if not 0 <= start < end:
            raise ValueError(f"{name}: invalid interval for {convention}")
        if pd.isna(strand) or strand in ("", "."):
            strand = ""
        if strand not in ("", "+", "-"):
            raise ValueError(f"{name}: strand must be +, -, . or empty")
        result[name] = (
            Junction(chrom, start, end, strand) if CHROM.fullmatch(chrom) else None
        )
    if not any(result.values()):
        raise ValueError(
            "No supported human BSJs to query. Check chromosome names and features."
        )
    return result


@dataclass(frozen=True, order=True)
class Hit:
    database: str
    identifier: str
    hg19: str
    hg38: str
    offset: int
    match_class: str


def _read_hits(path: Path, db: str, build: str):
    # CSCD identifies its records by the native hg38 junction, even for hg19 queries.
    id_col = {"cscd": "hg38", "circrnadb": "circRNADb"}.get(db, db)
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", strict=True)
        columns = rows.fieldnames or []
        if len(set(columns)) != len(columns) or not {id_col, "hg19", "hg38"} <= set(
            columns
        ):
            raise ValueError(f"{path.name}: missing or duplicate hit columns")
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(
                    f"{path.name}: malformed record at line {rows.line_num}"
                )
            identifier = row[id_col].strip()
            key = COORD.fullmatch(row[build].strip())
            if not key or not identifier or any(c in identifier for c in "\t\n\r;"):
                raise ValueError(
                    f"{path.name}: invalid ID or {build} coordinate at line {rows.line_num}"
                )
            chrom, start, end, strand = key.groups()
            yield (
                Junction(chrom, int(start), int(end), strand or ""),
                identifier,
                row["hg19"].strip(),
                row["hg38"].strip(),
            )


def reconcile(features, files, build):
    """Reverse the upstream start ±1 expansion. Never use file order to assign hits."""
    index = defaultdict(list)
    for name, query in features.items():
        if query:
            index[query].append(name)
    hits = defaultdict(set)
    loci = defaultdict(set)
    for db, (path, expected) in files.items():
        observed = set()
        for target, identifier, hg19, hg38 in _read_hits(path, db, build):
            matched = False
            for offset in (0, -1, 1):
                for strand in {target.strand, ""}:
                    query = Junction(
                        target.chrom, target.start - offset, target.end, strand
                    )
                    if query not in index:
                        continue
                    matched = True
                    kind = (
                        "shifted"
                        if offset
                        else ("exact_stranded" if strand else "strand_unverified")
                    )
                    hit = Hit(db, identifier, hg19, hg38, offset, kind)
                    for name in index[query]:
                        hits[name].add(hit)
            if not matched:
                raise ValueError(f"{path.name}: unrelated {build} hit {target}")
            observed.add(target)
            loci[db, identifier].add(target)
        if len(observed) != expected or not observed:
            raise ValueError(
                f"{path.name}: coordinate count disagrees with execution report"
            )
    return hits, loci


def summarize(features, hits, loci, databases, stage: Path):
    """Write all evidence and expose only unique exact IDs as explorer aliases."""
    records = []
    with (stage / "matches.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "circ_id",
                "query_0based",
                "database",
                "database_id",
                "hg19",
                "hg38",
                "start_delta",
                "match_class",
                "strand_verified",
                "ambiguous",
            ]
        )
        for name, query in features.items():
            rows = sorted(hits.get(name, ()))
            sources = {r.database for r in rows}
            exact = defaultdict(set)
            for row in rows:
                if row.match_class == "exact_stranded":
                    exact[row.database].add(row.identifier)
            ambiguous = {
                db
                for db, ids in exact.items()
                if len(ids) > 1
                or any(len(loci[db, identifier]) > 1 for identifier in ids)
            }
            ids = {
                db: next(iter(values))
                for db, values in exact.items()
                if db not in ambiguous
            }
            if query is None:
                status = "not_queried"
            elif not rows:
                status = "unmatched"
            elif ambiguous:
                status = "ambiguous"
            elif exact:
                status = "exact_stranded"
            elif any(r.offset == 0 for r in rows):
                status = "strand_unverified"
            else:
                status = "shifted"
            for r in rows:
                writer.writerow(
                    [
                        name,
                        query,
                        r.database,
                        r.identifier,
                        r.hg19,
                        r.hg38,
                        r.offset,
                        r.match_class,
                        bool(query.strand),
                        r.database in ambiguous,
                    ]
                )
            records.append(
                {
                    "circ_id": name,
                    "pycircdb_annotation_status": status,
                    "pycircdb_n_database_hits": len(sources),
                    "pycircdb_n_exact_databases": len(exact),
                    "pycircdb_database_sources": ";".join(sorted(sources)),
                    "pycircdb_exact_sources": ";".join(sorted(exact)),
                    "pycircdb_ambiguous_sources": ";".join(sorted(ambiguous)),
                    "pycircdb_shifted_sources": ";".join(
                        sorted({r.database for r in rows if r.offset})
                    ),
                    "pycircdb_exact_aliases": ";".join(
                        sorted({v for db, v in ids.items() if db != "cscd"})
                    ),
                    **{f"pycircdb_{db}_id": ids.get(db, "") for db in databases},
                }
            )
    summary = pd.DataFrame(records).set_index("circ_id")
    summary.to_csv(stage / "candidate_metadata.tsv", sep="\t", lineterminator="\n")
    return summary

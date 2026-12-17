"""Offline pycircdb contract tests. The executable example uses real tables."""

import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from typer.testing import CliRunner

from circyto.cli.circyto import app
from circyto.multimodal.sync import mudata_from_modalities, read_h5mu, write_h5mu
from circyto.pipeline import pycircdb
from circyto.pipeline.pycircdb_match import declarations, parse_databases, queries
from circyto.pipeline.single_cell_explorer import ExplorerOptions, load_explorer


@pytest.fixture
def circ():
    var = pd.DataFrame(
        {
            "chrom": [
                "1",
                "chr1",
                "chr1",
                "chr1",
                "chr1",
                "chr2",
                "GL000001.1",
                "chr1",
            ],
            "start": [11, 12, 13, 11, 11, 11, 11, 11],
            "end": [20] * 8,
            "strand": ["+", "+", "+", ".", "-", "-", "+", "+"],
            "host_gene": ["OLD"] * 8,
        },
        index=list("ABCDEFGH"),
    )
    obj = ad.AnnData(
        sparse.csr_matrix([[2, 0, 3, 2, 1, 4, 0, 8], [0] * 8]),
        obs=pd.DataFrame(
            {"detector_status": ["completed", "failed"]}, index=["b", "a"]
        ),
        var=var,
        uns={
            "circyto": {
                "genome_build": "GRCh38",
                "coordinate_convention": "1-based-closed",
            }
        },
    )
    obj.layers["original"] = obj.X.copy()
    obj.obsm["X_umap"] = np.array([[1.0, 2.0], [3.0, 4.0]])
    return obj


@pytest.fixture
def backend(monkeypatch):
    settings = {"mode": "ok", "calls": []}

    def fake(command, *, cwd, stdout, **kwargs):
        assert command[1:5] == ["-c", "config.json", "annotate", "-d"]
        assert not kwargs.get("shell")
        cfg = json.loads((cwd / "config.json").read_text())
        sample = cfg["samples"]["circyto"]
        keys = (cwd / sample["file_path"]).read_text().splitlines()
        settings["calls"].append(keys)
        dbs = command[-1].split(",")
        mode = settings["mode"]
        raw = cwd / cfg["global_parameters"]["output_dir"]
        raw.mkdir()
        cache = Path(cfg["global_parameters"]["tmp_dir"]) / "lookup_tables"
        cache.mkdir(exist_ok=True)
        for db in dbs:
            if mode != "incomplete":
                (
                    cache
                    / (("circRNADb" if db == "circrnadb" else db) + "_lookup.parquet")
                ).write_bytes(b"fixture")
        if mode == "failure":
            return SimpleNamespace(returncode=12)
        if mode == "warning":
            stdout.write(
                b"Warning: Failed to download \n     circbase_lookup.parquet\n"
            )
        if mode == "contradiction":
            (raw / "circyto_no_hits.txt").write_text("chr1:10-20|+\n")
        report = (
            "pycircdb version : 1.0.3\nDatabase version : 1.0\n"
            f"    reference : {sample['reference']}\n"
            f"  Annotation databases : {', '.join(dbs)}\nMapping Statistics\n"
        )
        if mode not in ("empty", "missing_report"):
            directory = raw / "circyto"
            directory.mkdir()
            rows = {
                "circbase": [
                    ("ID-b", "chr5:100-200|+", "chr1:11-20|+"),
                    ("ID-a", "chr5:98-200|+", "chr1:10-20|+"),
                    ("ID-a", "chr5:98-200|+", "chr1:10-20|+"),
                    ("ID-m1", "chr6:1-20|-", "chr2:10-20|-"),
                    ("ID-m2", "chr6:2-20|-", "chr2:10-20|-"),
                ],
                "circatlas": [("atlas-a", "", "chr1:10-20|+")],
                "circrnadb": [("ra", "", "chr1:10-20|+")],
                "cscd": [("chr1:10-20|+", "chr5:98-200|+", "external")],
            }
            for db in dbs:
                name = "circRNADb" if db == "circrnadb" else db
                head = (
                    ["hg38", "hg19", "circbase_id"]
                    if db == "cscd"
                    else [name, "hg19", "hg38"]
                )
                frame = pd.DataFrame(rows[db], columns=head)
                if mode == "unrelated":
                    frame.loc[0, "hg38"] = "chr1:10-21|+"
                count = frame[sample["reference"]].nunique()
                report += f"    {name}  [{count}/{len(keys)}] 50.0%\n"
                if mode == "missing_file":
                    continue
                if mode == "malformed":
                    frame = frame.drop(columns="hg38")
                if mode == "truncated":
                    frame = frame.iloc[1:]
                frame.to_csv(directory / f"{name}_hits.txt", sep="\t", index=False)
        if mode != "missing_report":
            if mode == "wrong_build":
                report = report.replace("hg38", "hg19")
            if mode == "wrong_dbs":
                report = report.replace("circbase, circatlas", "circbase")
            (raw / "execution_report_fixture.txt").write_text(report)
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(pycircdb.subprocess, "run", fake)
    return settings


def run(tmp_path, source, name="out", **options):
    return pycircdb.annotate_pycircdb(
        input_path=source,
        outdir=tmp_path / name,
        cache_dir=tmp_path / "cache",
        executable=sys.executable,
        **options,
    )


def test_h5ad_pooled_exact_shifted_unknown_ambiguous_and_explorer(
    tmp_path, circ, backend
):
    source = tmp_path / "input.h5ad"
    circ.write_h5ad(source)
    before = hashlib.sha256(source.read_bytes()).hexdigest()
    out = tmp_path / "out"
    res = CliRunner().invoke(
        app,
        [
            "annotate-pycircdb",
            "--input",
            str(source),
            "--genome-build",
            "hg38",
            "--databases",
            "circBase,circatlas,CSCD,circRNADb",
            "--outdir",
            str(out),
            "--pycircdb-bin",
            sys.executable,
            "--cache-dir",
            str(tmp_path / "cache"),
        ],
    )
    assert res.exit_code == 0, (res.output, res.exception)
    assert backend["calls"] == [
        sorted(
            [
                "chr1:10-20|+",
                "chr1:11-20|+",
                "chr1:12-20|+",
                "chr1:10-20",
                "chr1:10-20|-",
                "chr2:10-20|-",
            ]
        )
    ]
    obj = ad.read_h5ad(out / "circ_annotated.h5ad")
    assert hashlib.sha256(source.read_bytes()).hexdigest() == before
    assert (obj.X != circ.X).nnz == 0 and (obj.layers["original"] != circ.X).nnz == 0
    np.testing.assert_array_equal(obj.obsm["X_umap"], circ.obsm["X_umap"])
    pd.testing.assert_frame_equal(obj.obs, circ.obs)
    pd.testing.assert_frame_equal(obj.var[circ.var.columns], ad.read_h5ad(source).var)
    assert obj.var.pycircdb_annotation_status.tolist() == [
        "exact_stranded",
        "exact_stranded",
        "shifted",
        "strand_unverified",
        "unmatched",
        "ambiguous",
        "not_queried",
        "exact_stranded",
    ]
    assert obj.var.pycircdb_circbase_id.tolist() == [
        "ID-a",
        "ID-b",
        "",
        "",
        "",
        "",
        "",
        "ID-a",
    ]
    assert obj.var.pycircdb_n_exact_databases.tolist() == [4, 1, 0, 0, 0, 1, 0, 4]
    assert obj.var.at["A", "pycircdb_cscd_id"] == "chr1:10-20|+"
    assert obj.var.at["A", "pycircdb_circrnadb_id"] == "ra"
    assert obj.var.at["A", "pycircdb_exact_aliases"] == "ID-a;atlas-a;ra"
    hits = pd.read_csv(out / "matches.tsv", sep="\t")
    assert not hits.duplicated().any()
    assert set(hits.loc[hits.circ_id == "B", "start_delta"]) == {-1, 0}
    assert set(hits.loc[hits.circ_id == "F", "database_id"]) == {"ID-m1", "ID-m2"}
    assert not hits.loc[hits.circ_id == "D", "strand_verified"].any()
    metrics = json.loads((out / "summary.json").read_text())
    assert metrics["n_features"] == 8 and metrics["n_unique_queries"] == 6
    assert (
        metrics["exact_feature_counts"]["circbase"] == 4
        and metrics["exact_record_counts"]["circbase"] == 5
    )
    assert (
        metrics["input_sha256"] == before
        and json.loads(obj.uns["pycircdb"]["summary_json"]) == metrics
    )
    for path, sha in metrics["evidence_sha256"].items():
        assert hashlib.sha256((out / path).read_bytes()).hexdigest() == sha
    for path, sidecar in [
        (source, out / "candidate_metadata.tsv"),
        (out / "circ_annotated.h5ad", None),
    ]:
        payload = load_explorer(
            path,
            options=ExplorerOptions(circs=("ID-b",)),
            candidate_metadata_path=sidecar,
        )
        assert [r["id"] for r in payload["circs"]] == ["B"]
        with pytest.raises(ValueError, match="no exact"):
            load_explorer(
                path,
                options=ExplorerOptions(circs=("ID-m1",)),
                candidate_metadata_path=sidecar,
            )


def test_mudata_roundtrip(tmp_path, circ, backend):
    pytest.importorskip("mudata")
    rna = ad.AnnData(
        sparse.csr_matrix([[1], [9], [3]]),
        obs=pd.DataFrame(index=["a", "r", "b"]),
        var=pd.DataFrame({"symbol": ["G"]}, index=["gene"]),
    )
    data = mudata_from_modalities({"rna": rna, "circ": circ})
    data.obs["cohort"] = ["one", "two", "three"]
    source = tmp_path / "test.h5mu"
    write_h5mu(data, source)
    run(tmp_path, source)
    result = read_h5mu(tmp_path / "out/annotated.h5mu")
    original = read_h5mu(source)
    for k in ("rna", "circ"):
        assert (result.mod[k].X != original.mod[k].X).nnz == 0
        assert result.mod[k].var_names.equals(original.mod[k].var_names)
        assert result.mod[k].obs_names.equals(original.mod[k].obs_names)
        np.testing.assert_array_equal(result.obsmap[k], original.obsmap[k])
        np.testing.assert_array_equal(result.varmap[k], original.varmap[k])
    pd.testing.assert_frame_equal(result.obs, original.obs)
    pd.testing.assert_frame_equal(result.mod["rna"].var, original.mod["rna"].var)
    assert result.var.at["A", "circ:pycircdb_circbase_id"] == "ID-a"
    assert pd.isna(result.var.at["gene", "circ:pycircdb_circbase_id"])
    assert result.mod["circ"].var.at["B", "pycircdb_circbase_id"] == "ID-b"


def test_hg19_tsv(tmp_path, backend):
    source = tmp_path / "features.tsv"
    source.write_text(
        "circ_id\tchrom\tstart\tend\tstrand\nopaque\tchr5\t98\t200\t+\n"
        "other\tchr5\t100\t200\t+\nminus\tchr6\t1\t20\t-\nminus2\tchr6\t2\t20\t-\n"
    )
    run(
        tmp_path,
        source,
        genome_build="GRCh37",
        coordinate_convention="0-based-half-open",
        databases="circbase",
    )
    assert "chr5:98-200|+" in backend["calls"][0]
    metadata = pd.read_csv(tmp_path / "out/candidate_metadata.tsv", sep="\t")
    assert metadata.pycircdb_circbase_id.tolist() == ["ID-a", "ID-b", "ID-m1", "ID-m2"]


@pytest.mark.parametrize(
    "mode",
    [
        "failure",
        "warning",
        "incomplete",
        "missing_report",
        "missing_file",
        "contradiction",
        "wrong_build",
        "wrong_dbs",
        "unrelated",
        "malformed",
        "truncated",
    ],
)
def test_bad_backend_never_publishes(tmp_path, circ, backend, mode):
    source = tmp_path / "input.h5ad"
    circ.write_h5ad(source)
    backend["mode"] = mode
    with pytest.raises((ValueError, RuntimeError)):
        run(tmp_path, source, databases="circbase,circatlas")
    assert not (tmp_path / "out").exists()
    assert not list(tmp_path.glob(".circyto-pycircdb-*"))


def test_empty_success_and_repeatability(tmp_path, circ, backend):
    source = tmp_path / "input.h5ad"
    circ.write_h5ad(source)
    backend["mode"] = "empty"
    for name in ("out", "other"):
        result = run(tmp_path, source, name)
        assert result["status_counts"] == {"not_queried": 1, "unmatched": 7}
    for f in ["queries.txt", "matches.tsv", "candidate_metadata.tsv"]:
        assert (tmp_path / "out" / f).read_bytes() == (
            tmp_path / "other" / f
        ).read_bytes()
    with pytest.raises(ValueError, match="already exists"):
        run(tmp_path, source)
    with pytest.raises(ValueError, match="already contains"):
        run(tmp_path, tmp_path / "out/circ_annotated.h5ad", "third")


@pytest.mark.parametrize(
    ("field", "value"),
    [("start", 0), ("end", 9), ("start", "2.5"), ("strand", "?"), ("chrom", "")],
)
def test_bad_feature_fields(circ, field, value):
    var = circ.var.copy().astype(object)
    var.at["C", field] = value
    with pytest.raises(ValueError):
        queries(var, "1-based-closed")


def test_invalid_declarations_and_identities(circ):
    for build, conv in [("mm10", None), ("hg19", None), ("hg38", "0-based-half-open")]:
        with pytest.raises(ValueError):
            declarations(circ.var, circ.uns, build, conv)
    with pytest.raises(ValueError, match="coordinate_convention"):
        declarations(circ.var, {}, "hg38", None)
    with pytest.raises(ValueError, match="genome_build"):
        declarations(
            circ.var.assign(genome_build=["hg38", "hg19"] * 4), circ.uns, None, None
        )
    with pytest.raises(ValueError, match="duplicate"):
        queries(circ.var.iloc[[0, 0]], "1-based-closed")
    with pytest.raises(ValueError, match="circ_id"):
        queries(circ.var.assign(circ_id="another"), "1-based-closed")
    for db in ("", "circnet", "circbase,circBase", "all,exorbase"):
        with pytest.raises(ValueError):
            parse_databases(db)
    assert len(parse_databases("all")) == 8


def test_missing_executable_and_invalid_cache(tmp_path, circ):
    source = tmp_path / "input.h5ad"
    circ.write_h5ad(source)
    with pytest.raises(ValueError, match="Install pycircdb"):
        pycircdb.annotate_pycircdb(
            input_path=source,
            outdir=tmp_path / "out",
            executable=str(tmp_path / "missing"),
        )
    with pytest.raises(ValueError, match="cache"):
        pycircdb.annotate_pycircdb(
            input_path=source, outdir=tmp_path / "out", cache_dir=tmp_path / "out/tmp"
        )
    assert not (tmp_path / "out").exists()


def test_inconsistent_cell_and_global_metadata(tmp_path, circ, backend):
    source = tmp_path / "input.h5ad"
    circ.obs["genome_build"] = ["hg38", "hg19"]
    circ.write_h5ad(source)
    with pytest.raises(ValueError, match="Conflicting genome_build"):
        run(tmp_path, source)
    assert not backend["calls"]
    del circ.obs["genome_build"]
    pytest.importorskip("mudata")
    combined = mudata_from_modalities({"circ": circ})
    combined.uns["assembly"] = "GRCh37"
    with pytest.raises(ValueError, match="genome_build"):
        declarations(circ.var, circ.uns, None, None, data=combined)


def test_all_sources_require_complete_no_hit_evidence(tmp_path, circ, backend):
    source = tmp_path / "input.h5ad"
    circ.write_h5ad(source)
    backend["mode"] = "empty"
    with pytest.raises(ValueError, match="no-hit"):
        run(tmp_path, source, databases="all")

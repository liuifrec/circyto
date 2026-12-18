"""Cross-file guards for official CIRI-long collapse tables, without a detector."""

import csv
from pathlib import Path

import pytest

from circyto.pipeline.ciri_long_adapter import normalize_ciri_long_outputs

FIXTURES = Path(__file__).parents[1] / "testdata" / "ciri_long"


@pytest.fixture
def cohort(tmp_path):
    for suffix in ("info", "expression", "isoforms", "reads"):
        path = FIXTURES / f"cohort.{suffix}"
        (tmp_path / path.name).write_bytes(path.read_bytes())
    return tmp_path


def normalize(cohort):
    return normalize_ciri_long_outputs(collapse_dir=cohort, outdir=cohort / "output")


def replace(cohort, suffix, old, new):
    path = cohort / f"cohort.{suffix}"
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


@pytest.mark.parametrize(
    ("suffix", "old", "new", "error"),
    [
        ("info", "chr1:101-250", "chr1:100-250", "coordinates"),
        ("info", "\t3\t+", "\t-3\t+", "integer support"),
        ("info", "\t3\t+", "\t3\t?", "strand"),
        ("info", 'circ_type "exon";', 'circ_id "extra";', "duplicate .info"),
        ("info", "101-150,201-250", "101-250", "duplicate isoform"),
        ("info", "101-150,201-250", "101-220,201-250", "exon blocks"),
        ("expression", "sampleB", "sampleA", "duplicate header"),
        ("expression", "sampleB", "", "header"),
        ("expression", "\t2\t1", "\t2\t1\t0", "row width"),
        ("expression", "\t2\t1", "\t2", "row width"),
        ("expression", "chr2:401-500", "chr1:101-250", "duplicate circ_ID"),
        ("expression", "chr2:401-500", "chr2:401-501", "expression circ_IDs"),
        ("isoforms", "sampleA", "sampleC", "unknown sample"),
        ("isoforms", "101-150,201-250", "101-250", "duplicate isoform_ID"),
        ("isoforms", "chr2:401-500|", "chr2:401-501|", "isoform_IDs"),
        ("isoforms", "101-150,201-250", "101-151,201-250", "isoform_IDs"),
        ("reads", "tmp_id", "read_id", "duplicate header"),
        ("reads", "tmp_id", "source_cohort", "conflict"),
        ("reads", "sampleA\tfull", "sampleA\tfull\textra", "row width"),
        ("reads", "sampleA\tfull", "sampleC\tfull", "unknown circ_id or sample"),
        ("reads", "chr2:401-500", "chr2:401-501", "unknown circ_id or sample"),
        ("reads", "sampleA\tfull", "\tfull", "empty or padded sample"),
        ("reads", "\nreadA1", "\nreadA1\tchr1:101-250", "row width"),
    ],
)
def test_inconsistent_tables_fail_before_export(cohort, suffix, old, new, error):
    replace(cohort, suffix, old, new)
    with pytest.raises(ValueError, match=error):
        normalize(cohort)
    assert not (cohort / "output").exists()


@pytest.mark.parametrize("value", ["NaN", "-inf", "Inf", "-1", "0.5", "9007199254740992.1"])
def test_invalid_expression(cohort, value):
    replace(cohort, "expression", "\t2\t1", f"\t{value}\t1")
    with pytest.raises(ValueError, match="integer support"):
        normalize(cohort)


@pytest.mark.parametrize("value", ["NaN", "Inf", "-0.01", "1.000000000000000001"])
def test_invalid_usage(cohort, value):
    replace(cohort, "isoforms", "\t0.75\t", f"\t{value}\t")
    with pytest.raises(ValueError, match="isoform usage"):
        normalize(cohort)


def test_duplicate_read_assignment(cohort):
    path = cohort / "cohort.reads"
    text = path.read_text(encoding="utf-8")
    path.write_text(text + text.splitlines(keepends=True)[1], encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate read assignment"):
        normalize(cohort)


def test_subset_usage_samples_and_original_values(cohort):
    # A sample with no isoform contribution may have no usage column.
    path = cohort / "cohort.isoforms"
    lines = path.read_text(encoding="utf-8").splitlines()
    path.write_text("".join(line.rsplit("\t", 1)[0] + "\n" for line in lines), encoding="utf-8")
    replace(cohort, "info", "\t3\t+", "\t3\tNone")
    replace(cohort, "expression", "\t2\t1", "\t2.00\t1.0")
    summary = normalize(cohort)
    assert summary["record_counts"]["isoform_usage_records"] == 3
    out = Path(summary["normalized_outputs"]["circRNA_expression"]["path"])
    with out.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["original_value"] for row in rows] == ["2.00", "1.0", "0", "2"]


def test_official_no_calls_layout(cohort):
    for suffix, header in [
        ("info", ""),
        ("expression", "circ_ID\n"),
        ("isoforms", "isoform_ID\n"),
        ("reads", "read_id\tcirc_id\tsample\n"),
    ]:
        (cohort / f"cohort.{suffix}").write_text(header, encoding="utf-8")
    assert set(normalize(cohort)["record_counts"].values()) == {0}

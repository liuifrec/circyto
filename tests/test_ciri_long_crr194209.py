"""The accession-specific preparation helper only touches synthetic local data here."""

import gzip
import hashlib
from pathlib import Path

import pytest

from circyto.manifest.ciri_long import read_ciri_long_manifest_tsv
from scripts import prepare_ciri_long_crr194209 as prep


@pytest.fixture
def local_files(tmp_path, monkeypatch):
    demo = tmp_path / "demo"
    reference = demo / "extracted/test_data/mm10_chr12.fa"
    reference.parent.mkdir(parents=True)
    reference.write_text(">chr12\nACGT\n")
    (demo / "official_demo_smoke_summary.json").write_text(
        '{"executed":true,"import_summary":{"status":"completed"}}'
    )
    reads = tmp_path / "test.fq.gz"
    reads.write_bytes(gzip.compress(b"@a one\nACGT\n+\nIIII\n@b two\nCGTA\n+\nIIII\n"))
    gtf = tmp_path / "test.gtf.gz"
    gtf.write_bytes(gzip.compress(b"#header\nchr1\tx\nchr12\ty\nchr120\tz\n"))
    for key, path in (("READS", reads), ("GTF", gtf)):
        digest = hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest()
        monkeypatch.setattr(prep, key, (path.stat().st_size, digest))
    monkeypatch.setattr(prep, "N_READS", 1)
    monkeypatch.setattr(prep, "DEMO_CHR12_SHA256", prep.sha256_file(reference))
    return demo, reads, gtf, tmp_path / "result"


def test_bounded_bulk_inputs(local_files):
    _, reads, gtf, output = local_files
    row, = read_ciri_long_manifest_tsv(prep.prepare(*local_files))
    assert row.source_accession == "CRR194209"
    assert row.extra["observation_unit"] == "bulk"
    assert row.extra["source_reads_sha256"] == prep.sha256_file(reads)
    assert row.extra["source_gtf_sha256"] == prep.sha256_file(gtf)
    assert row.reference_id.endswith("chr12_only")
    assert gzip.decompress(Path(row.reads_path).read_bytes()) == b"@a one\nACGT\n+\nIIII\n"
    assert (output / "chr12.gtf").read_bytes() == b"#header\nchr12\ty\n"
    with pytest.raises(FileExistsError):
        prep.prepare(*local_files)


@pytest.mark.parametrize("invalid", ["demo", "reference", "reads", "gtf"])
def test_unverified_sources_are_rejected_before_writing(local_files, invalid):
    demo, reads, gtf, output = local_files
    if invalid == "demo":
        (demo / "official_demo_smoke_summary.json").write_text('{"executed": false}')
    elif invalid == "reference":
        (demo / "extracted/test_data/mm10_chr12.fa").write_text(">other\nACCT\n")
    else:
        path = reads if invalid == "reads" else gtf
        path.write_bytes(bytes(path.stat().st_size))
    with pytest.raises(ValueError, match="demo|MD5 mismatch"):
        prep.prepare(*local_files)
    assert not output.exists()

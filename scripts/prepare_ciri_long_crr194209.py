"""Prepare a bounded bulk CRR194209 interoperability check from local files.

No network, indexing or detector execution. See docs/validation/ciri_long_crr194209.md
for the archive sources, demo prerequisite, reference comparison and scope.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

from circyto.manifest.ciri_long import CiriLongManifestRow, write_ciri_long_manifest_tsv
from circyto.pipeline.ciri_long_adapter import sha256_file

# NGDC CRA003317/md5sum.txt and GENCODE mouse release M25/MD5SUMS.
READS = (1293153736, "0d84d3835567962e364b08ee8abfb139")
GTF = (28542432, "0c38fc4ccbc731a2708fc91e7f1c2efd")
DEMO_CHR12_SHA256 = "df14dca22a5007c6995e4320978b386bcae65e60e62b1c9c49ddfad858c3ee03"
N_READS = 10000


def _verify(path: Path, expected: tuple[int, str]) -> str:
    if path.stat().st_size != expected[0]:
        raise ValueError(f"Unexpected file size for {path}")
    md5 = hashlib.md5(usedforsecurity=False)
    sha256 = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            md5.update(chunk)
            sha256.update(chunk)
    if md5.hexdigest() != expected[1]:
        raise ValueError(f"Archive MD5 mismatch for {path}")
    return sha256.hexdigest()


def prepare(demo: Path, reads: Path, gtf: Path, outdir: Path) -> Path:
    result = json.loads((demo / "official_demo_smoke_summary.json").read_text())
    if result.get("executed") is not True or not result.get("import_summary"):
        raise ValueError("Run the official CIRI-long demo with --execute first")
    reference = demo / "extracted/test_data/mm10_chr12.fa"
    if sha256_file(reference) != DEMO_CHR12_SHA256:
        raise ValueError("Unexpected demo chr12 reference")
    evidence = {
        "observation_unit": "bulk",
        "protocol_evidence": "https://doi.org/10.1038/s41596-023-00815-w",
        "source_reads_sha256": _verify(reads, READS),
        "source_gtf_sha256": _verify(gtf, GTF),
        "subset": f"first {N_READS} raw records in archive order, chr12 only",
    }
    outdir = outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=False)
    subset = outdir / "CRR194209.subset.fq.gz"
    ids: set[bytes] = set()
    with (
        gzip.open(reads, "rb") as src,
        subset.open("wb") as raw,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
        ) as dest,
    ):
        for i in range(N_READS):
            h, seq, plus, qual = (src.readline() for _ in range(4))
            name = h.split(b" ", 1)[0].rstrip().lstrip(b"@")
            if (
                not h.startswith(b"@")
                or not name
                or name in ids
                or not plus.startswith(b"+")
                or not seq.strip()
                or len(seq.rstrip()) != len(qual.rstrip())
            ):
                raise ValueError(f"Invalid or duplicate FASTQ record {i + 1}")
            ids.add(name)
            dest.write(h + seq + plus + qual)

    with gzip.open(gtf, "rb") as src, (outdir / "chr12.gtf").open("wb") as dest:
        for line in src:
            if line.startswith((b"#", b"chr12\t")):
                dest.write(line)

    row = CiriLongManifestRow(
        sample_id="CRR194209",
        reads_path=str(subset),
        source_accession="CRR194209",
        dataset_id="CRA003317",
        reference_id="GRCm38.p6_chr12_only",
        reference_build="GRCm38.p6",
        extra=evidence,
    )
    manifest = outdir / "manifest.tsv"
    write_ciri_long_manifest_tsv([row], manifest)
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--demo", "--reads", "--gtf", "--outdir"):
        parser.add_argument(option, type=Path, required=True)
    args = parser.parse_args()
    print(prepare(args.demo, args.reads, args.gtf, args.outdir))

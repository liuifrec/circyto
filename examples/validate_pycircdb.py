"""Exercise an installed circyto CLI against real pycircdb 1.0.3, database bundle 1.0.

Run python validate_pycircdb.py --outdir smoke. An uncached run downloads
public reference tables. The checks validate annotation mechanics only.
"""

import argparse
import csv
import json
import subprocess
from pathlib import Path

# Chr1, 0-based half-open. The six hg19 loci come from pycircdb init-demo
# (Digby et al., doi:10.1093/bioadv/vbag311). IDs are circBase expectations.
DEMO = [
    (100459092, 100464971, "hsa_circ_0013298"),
    (100515464, 100535241, "hsa_circ_0000096"),
    (100889777, 100908552, "hsa_circ_0000097"),
    (101372407, 101379362, "hsa_circ_0013339"),
    (101372407, 101387397, "hsa_circ_0000098"),
    (27087346, 27089776, "hsa_circ_0006913"),
]
# Public hg38 lookups and negative controls, restricted to circBase and circBank.
CHALLENGE = [
    ("multiple", 147966553, 147969959, "+", "ambiguous"),
    ("left", 161118116, 161119388, "+", "exact_stranded"),
    ("right", 161118117, 161119388, "+", "exact_stranded"),
    ("shift", 161118118, 161119388, "+", "shifted"),
    ("unknown", 148961836, 148962640, ".", "strand_unverified"),
    ("reverse", 161118116, 161119388, "-", "unmatched"),
    ("absent", 1, 25, "+", "unmatched"),
]


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: expected {expected!r}, observed {actual!r}")


def run(args, build, features, databases):
    source = args.outdir / f"{build}.tsv"
    result = args.outdir / build
    with source.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["circ_id", "chrom", "start", "end", "strand"])
        for name, start, end, strand, _ in features:
            writer.writerow([name, "chr1", start, end, strand])
    command = [
        "circyto",
        "annotate-pycircdb",
        "--input",
        str(source),
        "--outdir",
        str(result),
        "--genome-build",
        build,
        "--coordinate-convention",
        "0-based-half-open",
        "--databases",
        databases,
        "--pycircdb-bin",
        args.pycircdb_bin,
    ]
    if args.cache_dir:
        command += ["--cache-dir", str(args.cache_dir)]
    subprocess.run(command, check=True)
    summary = json.loads((result / "summary.json").read_text(encoding="utf-8"))
    check(summary["database_version"], "1.0", f"{build} reference version")

    def read(name):
        with (result / name).open(newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    rows = read("candidate_metadata.tsv")
    check(
        [(r["circ_id"], r["pycircdb_annotation_status"]) for r in rows],
        [(f[0], f[4]) for f in features],
        f"{build} ordered statuses",
    )
    return rows, read("matches.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--pycircdb-bin", default="pycircdb")
    parser.add_argument("--cache-dir", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=False)

    demo = [
        (f"demo{i}", start, end, "+", "exact_stranded")
        for i, (start, end, _) in enumerate(DEMO)
    ]
    rows, hits = run(args, "hg19", demo, "all")
    check(len(hits), 48, "hg19 associations")
    check([r["pycircdb_n_exact_databases"] for r in rows], ["8"] * 6, "exact sources")
    check(
        [r["pycircdb_circbase_id"] for r in rows], [d[2] for d in DEMO], "circBase IDs"
    )

    rows, hits = run(args, "hg38", CHALLENGE, "circbase,circbank")
    check(len(hits), 16, "hg38 associations")
    check(
        [r["pycircdb_circbase_id"] for r in rows],
        ["", "hsa_circ_0014967", "hsa_circ_0014968", "", "", "", ""],
        "neighbor IDs",
    )
    check(
        [r["circ_id"] for r in rows if r["pycircdb_exact_aliases"]],
        ["left", "right"],
        "unambiguous aliases",
    )
    check(
        {
            h["database_id"]
            for h in hits
            if h["circ_id"] == "multiple" and h["database"] == "circbase"
        },
        {"hsa_circ_0008553", "hsa_circ_0004917"},
        "multiple IDs",
    )
    check(
        {h["hg38"][-1] for h in hits if h["circ_id"] == "unknown"},
        {"+", "-"},
        "strands",
    )
    check(
        {
            (h["circ_id"], int(h["start_delta"]))
            for h in hits
            if h["match_class"] == "shifted"
        },
        {("left", 1), ("right", -1), ("shift", -1)},
        "signed shifts",
    )
    print("Validated six hg19 demo junctions and seven hg38 controls.")


if __name__ == "__main__":
    main()

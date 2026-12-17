# Annotate human back-splice junctions with pycircdb

Use this optional command after collecting candidate junctions. The existing
`annotate-circs` workflow and published 0.11.0 installation are unchanged.
The adapter runs the external [pycircdb CLI](https://github.com/BarryDigby/pycircdb)
once per input for all distinct supported junctions. Installation of circyto
alone does not run pycircdb or download its tables.

## Install and run

From a checkout that includes the adapter, install circyto in your active
environment. Install pycircdb in its own environment. These shell examples
use Python 3.12 on Linux.

```bash
python -m pip install ".[mudata]"
python -m venv "$HOME/.venvs/pycircdb"
"$HOME/.venvs/pycircdb/bin/python" -m pip install pycircdb==1.0.3
PYCIRCDB="$HOME/.venvs/pycircdb/bin/pycircdb"
circyto annotate-pycircdb --help
```

Choose the build and convention from the upstream analysis. For a GRCh38
table with 1-based closed boundaries, run the following command.

```bash
circyto annotate-pycircdb --input work/qc/circ_qc.tsv \
  --genome-build GRCh38 --coordinate-convention 1-based-closed \
  --pycircdb-bin "$PYCIRCDB" --databases all --outdir work/catalogue
```

To annotate an imported H5AD that already declares both fields and look
up an exact alias, use the following example. Replace the ID with one in
your own output.

```bash
circyto annotate-pycircdb --input work/anndata/circ_counts.h5ad \
  --pycircdb-bin "$PYCIRCDB" --databases circatlas,circbase \
  --outdir work/catalogue_h5ad
circyto report --explorer work/catalogue_h5ad/circ_annotated.h5ad \
  --circ hsa_circ_0000118 --output-dir work/explorer
```

Use `--input full_length.h5mu` for a MuData object with a `circ` modality.
H5MU requires the mudata extra. H5AD and H5MU are loaded into memory.
For larger studies the TSV route needs only feature metadata. The explorer
also accepts the resulting TSV via `--candidate-metadata` alongside the
original object.

The default sources are circAtlas and circBase. The option `--databases all`
also selects Arraystar, circBank, CIRCpedia, circRNADb, CSCD and exoRBase.
The separate FASTA, miRNA and RBP modules are outside this command.
The backend may fetch all eight lookup tables even for a subset. Public
reference downloads use the backend's cache, by default configured here as
`~/.cache/circyto/pycircdb`. Set `--cache-dir` to reuse a dedicated cache.
The command passes a local file of coordinates to the executable. Cell
identifiers and expression matrices are excluded from that file. Treat
the result directory as study data, including raw results, logs and paths.

## Coordinate and identity rules

- TSV requires unique `circ_id` plus `chrom`, `start`, `end`, `strand`.
  H5AD uses those four fields in `.var` and unique `.var_names` for identity.
  An optional `circ_id` column must agree with the index.
- Supply hg19/GRCh37 or hg38/GRCh38 and either `0-based-half-open` or
  `1-based-closed`. Explicit flags, feature metadata and object declarations
  must agree. The adapter reads `genome_build` or `assembly` and
  `coordinate_convention` from feature columns, `.uns` and
  `.uns["circyto"]`. Contradictory cell declarations are rejected.
  Check the reference provenance yourself. No assembly is inferred from IDs.
- The lookup file is 0-based, half-open. For a 1-based closed interval,
  subtract one from the lower coordinate on **either** strand and keep the
  upper coordinate fixed. Original feature coordinates are preserved.
  Only canonical human chromosomes 1–22, X, Y and M are queried. The chr
  prefix is optional. MT is normalized to chrM. Other contigs stay in place
  as `not_queried`. An input with no eligible junctions is rejected.
- pycircdb searches the original start and both adjacent bases, holding
  the end fixed. circyto compares each returned record to the original
  normalized query on the requested build. Unknown strands (empty or
  `.`) can retrieve both orientations. No local liftover is performed.
  The backend's cross-build mappings may be nonunique.

## Outputs and interpretation

Use a **new** result directory for every run. The input stays untouched.
A failed command leaves no published result directory. Cached downloads
may remain. Check for download failures and retry with the same cache.

| File | Contents |
| --- | --- |
| `candidate_metadata.tsv` | One row per original feature, in order, suitable for the explorer |
| `matches.tsv` | Distinct feature-to-record links with both builds, ID, signed start difference (database minus normalized query), strand evidence and ambiguity |
| `circ_annotated.h5ad` or `annotated.h5mu` | New object for H5AD or H5MU input, with `pycircdb_` columns in the circRNA features and provenance in `.uns["pycircdb"]` |
| `summary.json` | Versions, declarations, hashes, query denominators, feature counts and record counts |
| `queries.txt`, `config.json`, `backend.log`, `raw/` | Sorted unique query list, run configuration, log and original backend evidence |

`pycircdb_n_database_hits` includes tolerant evidence. Use
`pycircdb_n_exact_databases > 0` for exact stranded catalogue coverage,
including features with ambiguous identities. Count each original feature
once. A database with two exact IDs still contributes one exact source.
For distinct-junction estimates, collapse repeated normalized keys first.

| `pycircdb_annotation_status` | Meaning |
| --- | --- |
| `exact_stranded` | At least one exact stranded match with no detected exact-ID ambiguity |
| `ambiguous` | Multiple exact IDs for a database or a matched ID observed at multiple loci within this run |
| `strand_unverified` | Boundaries agree but the query lacks a strand |
| `shifted` | Only a start shifted by one base matched |
| `unmatched` | No match in the selected sources |
| `not_queried` | Unsupported chromosome |

An exact hit takes precedence over a simultaneous shifted hit.
`pycircdb_shifted_sources` and the match table retain shifted evidence.
Ambiguity is evaluated per database. Only unambiguous exact matches populate
`pycircdb_<database>_id`. CSCD's native hg38 coordinate serves as its key
and is omitted from the searchable alias list. Existing host assignments
and previous annotation fields are preserved. A catalogue match alone
cannot establish expression, circularity or function. An unmatched junction
does not establish novelty. Source catalogues may share studies.

## Verify with public reference data

```bash
python examples/validate_pycircdb.py --outdir work/pycircdb_smoke \
  --pycircdb-bin "$PYCIRCDB"
```

This checks six public hg19 demo junctions and seven hg38 controls with
pycircdb 1.0.3 and database bundle 1.0. It exercises adjacent junctions,
multiple IDs, both orientations, missing strand and absent records.
The offline tests in `tests/test_pycircdb.py` use simulated backend output.

Cite Digby, Finn and Ó Broin, [Bioinformatics Advances, vbag311](https://doi.org/10.1093/bioadv/vbag311),
and the source catalogues used in your analysis. The external program
and its database tables are separate from the circyto distribution.

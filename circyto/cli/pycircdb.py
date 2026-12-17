"""Optional post-detection annotation with a separate pycircdb executable."""

from pathlib import Path
from typing import Annotated

import typer


def annotate_pycircdb(
    input_path: Annotated[
        Path,
        typer.Option(
            "--input",
            exists=True,
            dir_okay=False,
            help="CircRNA H5AD, H5MU with a circ modality, or circ_qc.tsv.",
        ),
    ],
    outdir: Annotated[
        Path, typer.Option("--outdir", "-o", help="New result directory.")
    ],
    genome_build: str | None = typer.Option(
        None,
        "--genome-build",
        help="hg19/GRCh37 or hg38/GRCh38. Required if absent from input.",
    ),
    coordinate_convention: str | None = typer.Option(
        None,
        "--coordinate-convention",
        help="0-based-half-open or 1-based-closed. Required if absent from input.",
    ),
    databases: str = typer.Option(
        "circatlas,circbase",
        "--databases",
        help="Comma-separated annotation sources, or 'all' for all eight.",
    ),
    executable: str = typer.Option(
        "pycircdb",
        "--pycircdb-bin",
        help="Path or command for the separately installed pycircdb CLI.",
    ),
    cache_dir: Annotated[
        Path | None,
        typer.Option(
            "--cache-dir",
            file_okay=False,
            help="Reusable pycircdb table cache. Defaults to ~/.cache/circyto/pycircdb.",
        ),
    ] = None,
) -> None:
    """Annotate human BSJs. The external tool may download reference tables.

    Only unambiguous exact stranded IDs become searchable aliases. Shifted and
    unstranded evidence stays separate. No detector runs or input edits.
    """
    from circyto.pipeline.pycircdb import annotate_pycircdb as run

    try:
        result = run(
            input_path=input_path,
            outdir=outdir,
            genome_build=genome_build,
            coordinate_convention=coordinate_convention,
            databases=databases,
            executable=executable,
            cache_dir=cache_dir,
        )
    except (ValueError, OSError, RuntimeError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    typer.echo(
        f"{result['n_features']} features, {result['n_unique_queries']} unique queries, "
        f"{result['n_exact_features']} features with exact stranded evidence. "
        f"Summary: {outdir / 'summary.json'}"
    )

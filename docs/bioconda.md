# Bioconda installation and packaging

## Current status

**As of 1 December 2026, Bioconda publication is pending.** The
[proposed recipe](https://github.com/liuifrec/bioconda-recipes/blob/add-circyto-0.11.0/recipes/circyto/meta.yaml)
is prepared for the published `circyto 0.11.0` source distribution. Recipe
submission, passing CI, maintainer review, merge and channel publication are
separate steps; direct `conda install circyto` should not be assumed to work
until the package is available in the channel.

Version `0.11.0` is already available from
[PyPI](https://pypi.org/project/circyto/0.11.0/) and
[GitHub Releases](https://github.com/liuifrec/circyto/releases/tag/v0.11.0).
The [release record](release_process.md#published-release-record) identifies
the immutable source commit and archive checksum.

## Use a Conda environment now

This installs the published PyPI package inside a fresh Conda environment and
does not depend on Bioconda publication:

```bash
conda create -n circyto-pypi --override-channels --strict-channel-priority \
  -c conda-forge python=3.12 pip
conda activate circyto-pypi
python -m pip install "circyto[mudata]==0.11.0"
python -m pip check
circyto --version
circyto doctor
```

Use `"circyto==0.11.0"` if you do not need the optional MuData dependency.

## Install directly from Bioconda after publication

**Use this route only after Bioconda publishes the package.** The package
can be checked in the channel with:

```bash
conda search --override-channels -c conda-forge -c bioconda "circyto=0.11.0"
```

Once available, create a dedicated environment with strict channel priority:

```bash
conda create -n circyto --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda circyto=0.11.0
conda activate circyto
circyto --version
circyto doctor
circyto import-circ --help
circyto report --help
```

The channel order gives `conda-forge` priority over `bioconda`, following
[Bioconda's installation guidance](https://bioconda.github.io/#usage).
`--override-channels` makes this command independent of user-configured
default channels. Bioconda targets Linux and macOS; Windows users can use a
supported Linux environment such as WSL for detector workflows.

## What the package provides

The proposed recipe builds the Python CLI from the same versioned source
archive published on PyPI. It declares Python >=3.10 and the core dependencies
from `pyproject.toml`: Typer, Rich, NumPy, SciPy, pandas and AnnData. It does not
download detector JARs or reference genomes.

Optional Python features can be added to a Bioconda environment through Conda:

| Feature | Optional package |
| --- | --- |
| RNA+circ MuData integration | `mudata>=0.3` |
| Scanpy downstream analysis | `scanpy>=1.10` and `mudata>=0.3` |
| BAM helpers | `pysam>=0.22` |
| Loom support | `loompy>=3.0` |

For example, after the direct Bioconda installation above:

```bash
conda install -n circyto --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda "mudata>=0.3"
```

Importing existing circRNA results, AnnData export and offline reports work
without an external caller. New detection requires the appropriate Java,
BWA/STAR/SAMtools and detector installation. Use the
[external detector guide](external_detectors.md) and inspect both
`circyto doctor` and `circyto detectors`; a successful package installation
does not establish that a calling workflow is ready.

## Maintaining the recipe

The authoritative recipe belongs in `recipes/circyto/` in the
[`bioconda/bioconda-recipes` repository](https://github.com/bioconda/bioconda-recipes).
Maintain it there to keep the recipe used by channel CI in one place.

For subsequent releases:

1. Publish a new immutable Circyto release and PyPI source archive using the
   [release process](release_process.md).
2. Update the recipe version and SHA-256 from the published archive. Reconcile
   build and runtime dependencies with that release's `pyproject.toml`.
3. Preserve the `noarch: python` entry point and installation tests, the
   third-party asset exclusions, and all applicable license files.
4. Set build number `0` for a new software version. Increment the build number
   for recipe fixes rebuilding the same software version.
5. Submit a pull request against Bioconda, resolve its lint/build failures and
   obtain maintainer review. Update this status page after the package is
   visible in the channel and a clean Conda installation succeeds.

Consult the official [recipe guidelines](https://bioconda.github.io/contributor/guidelines.html),
[contribution workflow](https://bioconda.github.io/contributor/workflow.html) and
[local testing guide](https://bioconda.github.io/contributor/building-locally.html).
PyPI publication does not automatically publish or update the Bioconda package.

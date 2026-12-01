# Releases, PyPI and Bioconda

A Git tag identifies source, a GitHub Release publishes release information,
PyPI hosts Python distributions, and Bioconda builds a separate Conda package
from a reviewed recipe. Each publication has its own status.

## Published release record

Version **0.11.0** was published on **26 November 2026**:

| Item | Recorded value |
| --- | --- |
| GitHub Release | [v0.11.0](https://github.com/liuifrec/circyto/releases/tag/v0.11.0) |
| PyPI package | [circyto 0.11.0](https://pypi.org/project/circyto/0.11.0/) |
| Tag commit | `fb237eef12ac5ce5cec1fbbf39c6fbb5b5d49806` |
| Publication workflow | [Run 45774753621](https://github.com/liuifrec/circyto/actions/runs/45774753621) |
| Bioconda | Pending; see [packaging status and instructions](bioconda.md) |

Published artifact SHA-256 hashes, also available in the
[PyPI release metadata](https://pypi.org/pypi/circyto/0.11.0/json):

```text
1edf0efcea814fce1daef4814a1ebdb390d7e7320ee96e6dfddcfc66873f4039  circyto-0.11.0-py3-none-any.whl
48519f6d8ca28e5733c97a3002169568a0849d4c2b7712491de5546569bb2ea9  circyto-0.11.0.tar.gz
```

The historical annotated `v0.10.0` tag remains at its June 2026 commit. Neither
that tag nor `v0.11.0` may be moved or reused. The CMPB manuscript was submitted
on 20 November 2026; the software release does not change its submission
status or frozen analytical provenance.

The `0.11.0` wheel, source distribution and Git source archive exclude Java
JARs/classes and the unresolved CIRI-full manual. Preserved third-party sources
retain their upstream licenses. See [third-party notices](../THIRD_PARTY_NOTICES.md)
and [distribution validation](detector_distribution_validation.md). Historical
artifacts and repository history are unchanged.

## Verify installation of the published release

Run outside a source checkout, using Python 3.10+:

```bash
python3 -m venv circyto-clean
source circyto-clean/bin/activate
python -m pip install "circyto[mudata]==0.11.0"
python -m pip check
circyto --version
circyto doctor
circyto import-circ --help
circyto report --help
```

On Windows PowerShell, activate with `circyto-clean\Scripts\Activate.ps1`
instead of `source`. Full detector workflows have separate platform and
external-tool requirements.

The `[mudata]` extra enables RNA+circ MuData integration. The core package
already includes AnnData support. Missing optional detectors in `doctor` do
not prevent imports or reporting; follow the
[external detector guide](external_detectors.md) for calling workflows.

## Prepare the next software release

The following procedure is for a **new, unused version**, not another upload
of `0.11.0`.

1. Update `pyproject.toml`, `circyto/__init__.py`, `CITATION.cff`, release notes
   and version-dependent demonstration metadata together. Review the change
   in a pull request and require the Python 3.10 and 3.12 CI jobs to pass.
2. Review distribution contents and third-party notices when packaging changes.
   Confirm release authorization and preserve the existing asset exclusions.
3. Merge the reviewed changes and record the exact main commit. Create the
   new `vVERSION` tag at that commit, then publish the GitHub Release with
   notes describing the released software. A GitHub Release does not upload
   to PyPI.
4. Run **Actions > Release validation and manual PyPI publication > Run
   workflow** from `main`, entering the existing new tag as the `tag` input.
5. Review the validation results before approving the protected `pypi`
   environment job. Verify the resulting files on PyPI and perform a clean
   installation outside the repository using the new version.
6. Update installation documentation, record the release commit and artifact
   hashes, and update the separate Bioconda recipe as described below.

If a correction requires changing a published Python artifact, issue a new
version. Documentation commits on `main` do not replace the README embedded
in an already published PyPI wheel or source distribution; the next software
release carries those updates.

### Existing PyPI Trusted Publisher configuration

The first publication already established this GitHub Trusted Publisher:

| Setting | Value |
| --- | --- |
| PyPI project | `circyto` |
| GitHub owner/repository | `liuifrec/circyto` |
| Workflow filename | `release.yml` |
| GitHub environment | `pypi` |

Keep this association aligned with the workflow and its protected environment.
It uses OIDC (`id-token: write`) and `pypa/gh-action-pypi-publish`; a long-lived
PyPI API token is not required. A new pending publisher is unnecessary for
routine releases of the existing project.

### What the publication workflow checks

The workflow checks out the supplied existing tag, verifies version metadata
and main ancestry, runs the detector-independent tests and their execution
audit on Python 3.10 and 3.12, and checks generated source archives for excluded
assets. It builds one wheel and one source distribution, runs `twine check`,
and exercises the installed wheel in a fresh environment outside the checkout
before entering the protected upload job.

These are software distribution checks. They do not rerun the CMPB study or
establish biological validation for additional workflows.

## Submit or update the Bioconda package

The authoritative recipe belongs in `recipes/circyto/` in
[`bioconda/bioconda-recipes`](https://github.com/bioconda/bioconda-recipes).
It uses the released PyPI source distribution and its SHA-256 checksum.
A documentation update or recipe in the Circyto repository cannot publish a
package to the Bioconda channel.

For a new software version, update the recipe's version, source checksum,
dependency constraints and tests, then submit a Bioconda pull request. Start
the build number at `0` for each new version; increment it for a recipe-only
rebuild of the same version. Bioconda review, CI and channel publication are
separate from PyPI Trusted Publishing. Follow the
[Bioconda packaging guide](bioconda.md#maintaining-the-recipe) and
[official contribution workflow](https://bioconda.github.io/contributor/workflow.html).

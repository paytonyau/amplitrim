# Releasing AmpliTrim

A release is one GitHub release. The workflow `.github/workflows/release.yml` then checks it, tests it, builds it, publishes it to PyPI (trusted publishing: no token is stored)
and attaches the package files to the release page. Zenodo archives the release by itself.

## One-time check
PyPI must trust this workflow: on https://pypi.org open the project `amplitrim`, Manage, Publishing, and look for a GitHub publisher with owner `paytonyau`, repository `amplitrim`,
workflow `release.yml`, environment `pypi`. On GitHub the environments `pypi` and `testpypi` must exist (Settings, Environments). A manual run of the workflow (Actions, release, Run workflow)
publishes to TestPyPI instead, which needs its own publisher on https://test.pypi.org.

## Each release
1. Set the new version in `amplitrim/__init__.py` and `CITATION.cff`, and add a `## X.Y.Z` section at the top of `CHANGELOG.md`. Commit to `main`; the `tests` workflow must be green.
2. On GitHub: Releases, Draft a new release, create the tag `vX.Y.Z` on `main`, title `AmpliTrim X.Y.Z`, paste the changelog section, Publish.
3. Watch the Actions tab (`release`). Nothing is published if the tag, `__version__` and the changelog disagree, or if a test fails.

**Upload by hand or by the workflow, not both.** PyPI never accepts a version twice. If the release workflow has failed and you upload with `twine`, a rerun of its `pypi` job will fail with
"File already exists", which is harmless.

## After PyPI has the new version
* **Bioconda:** the bot opens a pull request for the new version some days to weeks later. To be faster, edit `recipes/amplitrim/meta.yaml` in your fork of bioconda-recipes: `version` and `sha256`
  (the checksum of the source file on PyPI), then open a pull request.
* **Galaxy:** the wrapper lives in `galaxy/amplitrim` (two tools: AmpliTrim and AmpliTrim trim). It can move to a new version only after Bioconda has it: then set `@TOOL_VERSION@` in
  `galaxy/amplitrim/macros.xml` (and `@VERSION_SUFFIX@` to 0), run `planemo lint galaxy/amplitrim` and `planemo test galaxy/amplitrim` (Linux, macOS or WSL), and send the folder to the IUC as
  `tools/amplitrim` in https://github.com/galaxyproject/tools-iuc. The release workflow lints the wrapper and WARNS (it never fails the release) when the wrapper is behind the release.
  The repository's tests fail if the wrapper uses an option that `amplitrim` no longer has.
* **QIIME 2:** not yet; a plugin would be a separate package that depends on this one.

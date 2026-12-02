---
name: release
description: Prepare a cacoa release - version numbers, NEWS, checks of both packages, the self-contained R tarball for CRAN, and the tag that builds the Python wheels for PyPI. Use when cutting a version.
---

# Releasing cacoa

R and Python are released together with the same version number.

## Steps

1. **Version.** Set it in `r/DESCRIPTION` (`Version:`) and `python/pyproject.toml` (`version`), the same in both (they
   still differ during development: 0.5.0 and 0.0.1); turn the development heading of `r/NEWS.md` into the version's
   heading.
2. **Checks.**
   - Core and both packages pass their tests (skill `build-and-test`).
   - R as CRAN builds it:
     ```sh
     bash tools/sync_core.sh && R CMD build r && R CMD check --as-cran cacoa_*.tar.gz
     git checkout -- r/src/Makevars r/src/Makevars.win
     ```
     No errors or warnings; explain any note in `r/cran-comments.md` (create it for the first submission and add it to
     `r/.Rbuildignore`).
   - Python: `pip wheel ./python` builds; the tests pass on the wheel.
3. **Tutorials and docs.** Re-render the tutorials if anything they show changed (skill `render-tutorials`); the docs
   workflow must pass on the release commit.
4. **Tag.** `git tag v<version> && git push origin v<version>`: `wheels.yml` builds the wheels and the sdist and publishes
   them to PyPI by trusted publishing (the `pypi` environment; the PyPI project must list this repository and workflow as a
   trusted publisher). Submit the R tarball from step 2 to CRAN.
5. **Examples.** If results changed, re-render and republish the example notebooks (skill `example-notebooks`).

Never force-push or rewrite a pushed tag; a broken release gets a new patch version.

# Instructions for AI coding agents

This file is for AI coding agents (and the people running them) working on a
clone or fork of lme4. The full contribution guidelines are in
[`.github/CONTRIBUTING.md`](.github/CONTRIBUTING.md); the points below are the
ones that matter most for automated or LLM-assisted work.

## Before opening an issue or pull request

- **Do not open issues or pull requests on the upstream repository
  (`lme4/lme4`) without explicit approval from the human you are working
  for**, who must have reviewed the content.
- **No bulk submissions.** Do not open multiple issues or PRs as part of an
  automated sweep. Collect the problems in a single issue and wait for a
  maintainer's response before opening any PR.
- **Open an issue before a PR** for anything beyond a trivial fix, and wait
  for the maintainers to agree that the change is wanted.
- **Disclose LLM assistance** in every issue, PR, and comment you draft, and
  say whether the problem was encountered in real use or found by code review.

## Writing issues and PRs

- Keep descriptions short and plain: the problem, a minimal reproducible
  example, the fix, and the tests that were run. Human maintainers read every
  word; long, exhaustive write-ups make review harder, not easier.
- One problem per PR.
- Don't claim tests pass unless you ran them; report the command and result.

## Code changes

- The R package is at the top level of the repository: R code in `R/`, C++
  (RcppEigen) code in `src/`, vignettes in `vignettes/`.
- Documentation is *not* generated with roxygen2: edit the `.Rd` files in
  `man/` directly, and add exports to `NAMESPACE` by hand. Don't add roxygen
  comments or run `roxygen2::roxygenise()`.
- Add a NEWS entry to `inst/NEWS.Rd` and regression tests under
  `tests/testthat/`. Tests that take more than a few seconds should run only
  at a higher test level (`LME4_TEST_LEVEL`; see `tests/README.md`) or be
  gated behind `skip_on_cran()`.
- `R CMD check` rebuilds the vignettes, which call many lme4 functions in
  ways the tests don't; run it (not just the tests) before reporting that a
  change works. Run the tests and the check with the environment variable
  `LME4_TEST_LEVEL` set to 2 or higher (e.g.
  `LME4_TEST_LEVEL=2 R CMD check ...`), as the GitHub CI does; the default
  level (1) skips many tests. Build the tarball with
  `R CMD build --compact-vignettes=both` before checking it; otherwise the
  check warns about the size of the vignette PDFs.
- Any user-visible change, including a bug fix, breaks backward compatibility
  and may break some of lme4's several hundred downstream packages. Flag such
  changes explicitly in the PR description.
- Keep changes minimal and focused; don't reformat or refactor unrelated
  code.

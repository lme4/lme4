# Contributing to lme4

Thank you for your interest in improving lme4! Bug reports, documentation
fixes, and code contributions are all welcome.

## Reporting problems

- Please open an [issue](https://github.com/lme4/lme4/issues) with a
  minimal reproducible example: the smallest data set and model that show the
  problem, using only lme4 and base R packages if possible.
- Include the output of `packageVersion("lme4")` (and `sessionInfo()` if
  the problem might depend on your platform).
- Please search existing issues first; if your problem is already reported,
  add to that discussion rather than opening a new issue.

## Pull requests

- For anything beyond a small, obvious fix (e.g. a typo), please **open an
  issue first** so we can agree that the change is wanted and on how to make
  it. This saves effort on both sides.
- Keep each pull request focused on a single problem. If you have found
  several problems, separate PRs are easier to review than one large one.
- lme4 does not use roxygen2: edit the help pages in `man/` and the
  `NAMESPACE` file directly.
- Include a NEWS entry (`inst/NEWS.Rd`) and regression tests
  (`tests/testthat/`). If the new tests add more than a few seconds of
  check time, run them only at a higher test level (`LME4_TEST_LEVEL`; see
  `tests/README.md`) or put them behind `skip_on_cran()`.
- Remember that any user-visible change, even one that fixes a bug, breaks
  backward compatibility and may break tests in downstream packages (lme4
  has several hundred reverse dependencies on CRAN). Point out such changes
  explicitly in the PR description.
- Run the relevant tests locally before submitting, and say which tests you
  ran. Set the environment variable `LME4_TEST_LEVEL` to 2 or higher when
  testing (e.g. `LME4_TEST_LEVEL=2 R CMD check ...`), as our GitHub CI does;
  the default level (1) skips many tests. `R CMD check` also rebuilds the
  vignettes, which exercise a lot of the package. Use
  `R CMD build --compact-vignettes=both` to build the tarball for checking,
  to avoid a warning about the size of the vignette PDFs.

## Contributions written with AI/LLM assistance

Using an LLM or coding agent to help find problems, write code, or write the
text of an issue or PR is OK. Please read the
[contributor pledge](https://contributorpledge.com) and consider signing.

When using a coding agent:

- **Disclose it.** Say in the issue or PR that you used an LLM, and roughly
  for what (finding the problem, writing the fix, writing the tests, writing
  the description).
- **You are responsible for every line.** Review the code, tests and text
  yourself before submitting, and be ready to explain and defend each change
  in your own words. We are happy to discuss ambiguous points in the issue or
  PR.
- **Your PR will be read by human beings.** Keep issue and PR descriptions
  *concise*: state the problem, the fix, and how it was tested. Please don't
  paste long LLM-generated explanations (or have your agent post them).
- **Tell us whether you hit the problem in real use.** Problems you
  encountered in your own work are especially valuable. If a problem was found
  by an automated or LLM-assisted code review, say so; such reports are still
  welcome, but we may prioritize them differently. In particular, we would like
  to know the reasons for/context in which you are running code audits or test
  suites; is this for a company that is basing a consulting platform in part on
  this package?
- **No bulk or automated submissions.** Please don't open many issues or PRs
  at once from an automated pipeline. Open one issue that collects the
  problems you found, and wait for a response before opening PRs.

We may close issues or PRs that don't follow these guidelines.

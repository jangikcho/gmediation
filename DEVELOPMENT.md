# Development notes for gmediation 2.0.0

(Not part of the built package; see `NEWS.md` for the user-facing changes.)

## Goals of the 2.0.0 refactor

Readable, maintainable code with shared helpers for `gmediate()` and
`gmedsens()`; a unit test for every helper; a structure that passes
`R CMD check` for CRAN; identical results to 1.0.0 except for documented bug
fixes. Changes were made in three stages, each verified before the next:

1. **Stage A** - restructure only; results identical to 1.0.0 (verified
   bit-for-bit on 30 fixed-seed configurations; the only difference was a stray
   empty PDF that 1.0.0 left behind on an error).
2. **Stage B** - bug fixes and input validation (missing values scoped to model
   variables, convergence check over all mediators, RR scale, negative-binomial
   dispersion, vectorised discrete draws, seeding only on request, ...).
3. **Stage C** - `gmedsens()` shares bootstrap samples and model fits across
   assumption pairs; binary second-stage correction fixed.

## File layout

| File | Contents |
|---|---|
| `R/gmediate.R` | exported `gmediate()` (orchestrator, about 60 lines of code) |
| `R/gmedsens.R` | exported `gmedsens()` (orchestrator) |
| `R/setup.R` | `gm_count_mediators`, `gm_check_convergence`, `gm_family_name`, `gm_model_spec`, `gm_check_spec`, `gm_decomp_index`, `gm_normalise_ref`, `gm_complete_data`, `gm_check_args`, `gm_set_seed`, `gm_reference_data`, `gm_prediction_data`, `gm_boot_samples` |
| `R/simulate.R` | `gm_refit`, `gm_draw_m1`, `gm_draw_m2`, `gm_dispersion`, `gm_discrepant_draw` (Gaussian copula for non-identifiable paths) |
| `R/summarise.R` | `gm_boot_summary`, `gm_boot_pvalue`, `gm_ci_probs`, `gm_path_effect` (MeanDiff / OR / RR in one place), `gm_total_effect` |
| `R/engine-gmediate.R` | `gm_fit_boot_models`, `gm_boot_iteration`, `gm_run_bootstrap` |
| `R/engine-gmedsens.R` | `gs_context`, `gs_new_state`, `gs_new_arrays`, `gs_fit_boot_models`, `gs_draw_first_stage`, `gs_path_shown`, `gs_is_discrepant`, `gs_path_predictions`, `gs_correction`, `gs_outcome_mean`, `gs_expected_outcome`, `gs_scale_effect`, `gs_boot_iteration`, `gs_run_pairs` |
| `R/tables-gmediate.R`, `R/tables-gmedsens.R` | summary tables and sensitivity curves |
| `R/plots-gmedsens.R` | one ggplot builder, one paginator, PDF device with Cairo fallback, arrow-glyph handling |
| `R/print-*.R` | `print.gmediate`, `print.gmedsens`, `plot.gmedsens`, text-table utilities |
| `R/export.R` | xlsx / CSV writers, output-folder checks, assumption pairs |

Helpers are internal (`@noRd`, not exported) and are tested through
`gmediation:::`.

## Sensitivity grid (gmedsens)

`rho = -1 + i * deltsi` for `i = 1 .. round(2 / deltsi) - 1`. Assumption pairs
`(i1, i2)`: `i1 = 1` is the outcome, `i1 = k + 1` is second-stage mediator `k`;
`i2 <= n1` is a first-stage mediator, otherwise a second-stage mediator.

## Tests

* `tests/testthat/test-*.R`: unit tests for the helpers of every file, plus
  integration tests of `gmediate()` / `gmedsens()`.
* `test-print.R`: snapshot tests of printed output (skipped on CRAN).
* `test-golden.R`: reproduces frozen version 1 results
  (`fixtures/golden.rds`: gmediate decomp 1 and 2, Gaussian outcome, cluster
  bootstrap with two mediators per stage, gmedsens single pair) and the
  corrected results for the RR scale and for a second `gmedsens()` pair.
  Run with `NOT_CRAN=true` (skipped on CRAN).
* Coverage with `covr::package_coverage()`: about 97%.
* Golden files were produced in a C locale (`unset LANG LC_ALL`); the helper
  `compare_gmedsens` normalises the rho column name for other locales.

Run: `devtools::test()`; full: `Sys.setenv(NOT_CRAN = "true"); devtools::test()`.

## Verification against 1.0.0

Harness of 30 fixed-seed configurations (families gaussian, binomial, Poisson,
negative binomial; 1x1 and 2x2 mediators; cluster bootstrap; subset reference;
`decomp` 1 and 2; scales).

* After Stage A: `gmediate` 15/15 identical, `gmedsens` 14/15 identical.
* After Stages B and C: `gmediate` 12/15 identical; the 3 differences are the
  RR fix and two cases that crashed in 1.0.0. `gmedsens`: single-pair cases
  identical where no bug applied; others differ for the documented reasons
  (binary second-stage correction, per-partner proportions, Poisson
  second-stage standard deviation, shared resamples).

## Known issues not changed (see NEWS.md)

`refmult` handling differs between functions; `binom_power = 2` for outcome
versus first-stage mediator; start index of the Poisson outcome loop.

## Changes after the first review round

Reported by a reviewer and fixed in 2.0.0 (see NEWS.md): the original estimate
inside the `gmedsens()` confidence limits; cluster bootstrap probability
proportional to cluster size; OR/RR p-values tested against 0 and mixed
log/exponentiated scales; truncation at `maxcnt` for large counts; transformed
terms such as `I(x^2)`; single-predictor mediator models. The golden fixtures
for the cluster case and the single-pair `gmedsens()` cases were regenerated
(only CI columns, or the clustered resamples, differ from 1.0.0).

## Release checklist

1. `roxygen2::roxygenise()` (use a UTF-8 locale, e.g. `LANG=C.UTF-8`).
2. `devtools::check(args = "--as-cran")`, `devtools::check_win_devel()`.
3. Fill in the test-environment and check-result lines in `cran-comments.md`;
   confirm the maintainer e-mail.

## Full 2.0.0 release notes (detailed NEWS used for the internal review)

The submitted `NEWS.md` is a short version of this text.

Version 2.0.0 is a rewrite of the internals of `gmediate()` and `gmedsens()`
(same arguments, same statistical method) together with bug fixes, S3
classes, and a test suite. Results are unchanged from 1.0.0 except where a
bug fix below says otherwise. Development notes, the file layout and the
verification against 1.0.0 are in `DEVELOPMENT.md` (source repository only).

### Behaviour changes you may notice

* **Printing.** `gmediate()` and `gmedsens()` now return objects of class
  `"gmediate"` and `"gmedsens"`.
  * `res <- gmediate(...)` no longer prints. Type `res` or `print(res)` to
    see the settings and tables, as before.
  * `gmedsens()` is the exception: its report (settings, the paths of the CSV
    tables and of the plots PDF) is shown when the analysis finishes, even
    if the result is assigned, because the report says where the results
    were written. From 2.0.1 it is issued with `message()`; use the argument
    `print_report = FALSE` or `suppressMessages()` to suppress it;
    `print(res)` shows it again.
* **Return value of `gmedsens()`.** It used to return `NULL`. It now returns
  a `"gmedsens"` list with `path`, `first.stage` and `second.stage` (the
  tables written to the CSV files), `curves` (every plotted curve, in long
  format), `settings` and `files` (paths written). `gmediate()` results gain
  a `settings` element; the other elements are unchanged.
* **`plot(res)` for `gmedsens` objects** redraws the sensitivity plots on the
  current device.
* **`ref = NULL`** is accepted as the entire sample (it was the default
  before 1.0.0), in both functions; a `ref` that is neither `"entire sample"`,
  `NULL` nor `c(variable, value, ...)` is reported with a clear message.
* **`gmedsens()` rejects Poisson and negative-binomial first-stage
  mediators** with a clear error. Version 1 failed for them with the obscure
  error "the condition has length > 1". Binomial and Gaussian first-stage
  mediators, and all families for second-stage mediators and the outcome,
  are supported as before.
* **`gmedsens(tolx = )`** is deprecated and ignored (the iterative search it
  controlled was replaced by a direct computation); `tol` and `maxcnt` are
  kept.
* **OR / RR output is on one scale.** With `scale = "OR"` or `"RR"`, every
  table of `gmediate()` now reports exponentiated estimates and confidence
  limits (previously the individual-path and total-effect tables showed log
  ratios while the mediator tables were exponentiated), with the column named
  `OR` or `RR`. `gmedsens()` first- and second-stage curves and tables are
  exponentiated like its path tables. `boot.est` stays on the log scale, and
  proportions of the total effect are computed on the log scale.
* **Cluster bootstrap.** With `cluster`, the unique clusters are now resampled
  with equal probability and all rows of a selected cluster are kept.
  Version 1 drew cluster ids from the rows, so large clusters were selected
  with probability proportional to their size. Results of clustered analyses
  change.
* **`gmedsens()` confidence limits** are the percentiles of the `boots`
  bootstrap estimates; version 1 also included the original-sample estimate
  among the replicates. Limits shift slightly (order 1/`boots`); estimates are
  unchanged.
* **Several assumption pairs share bootstrap samples.** With
  `assumvars = "ALL"`, version 1 redrew the bootstrap samples and refitted
  every model for each pair. Version 2 draws the samples once and fits each
  model once per sample, so all pairs use common resamples and the run is
  faster. Results for the second and later pairs therefore differ from
  version 1 at Monte Carlo noise level (about 0.01 to 0.02 at `boots = 3`,
  smaller for realistic `boots`). A single pair gives the same numbers as
  version 1 unless a bug fix below applies.
* **Missing values** are removed only for the variables that are used (outcome
  and mediators with their covariates, exposure, cluster and reference
  variables). Version 1 removed every row with a missing value in *any* column
  of `data` (one unused all-`NA` column left 5 of 205 rows). Sample sizes, and
  hence estimates, change when unused columns contain `NA`.
* **Seeding.** From 2.0.1 `seed` defaults to `NULL` (no seed is set, results
  follow the user's `set.seed()`); a number is passed to `set.seed()`. The
  package does not touch `.Random.seed` (CRAN policy). The seed used is kept
  in `settings$seed`.

### Bug fixes (numbers change)

* `gmediate(scale = "RR")`: all path effects were exactly 0 (the code took
  `log(E / E)`); they are now `log(E1 / E0)`.
* `gmediate()`, negative-binomial models: the dispersion used for the draws
  was wrong; it is now the model's `theta`. Count-valued (Poisson,
  negative-binomial) first-stage mediators crashed in version 1 with an NA
  error and a negative-binomial second-stage mediator crashed with
  "subscript out of bounds"; both now run. The slow search over a fixed
  1..100 grid that also truncated counts above 100 was replaced by the exact
  inverse CDF (`qpois` / `qnbinom`).
* `gmedsens()`, binary second-stage mediator: the correction was inverted,
  so that at `rho = 0` the mediator was drawn as 1 with probability
  `1 - mu` instead of `mu` (mean 0.70 instead of 0.30 at `mu = 0.3`).
  Sensitivity curves for pairs involving a binary second-stage mediator
  change, and the first-stage curves for different pairs now agree at
  `rho = 0`, as they should.
* `gmedsens()`: mediator proportions (`pm1`, `pm2`) were taken from the last
  partner model instead of the partner of each pair; the standard deviation
  for a Poisson second-stage mediator was computed from stale data. Both are
  fixed. `scale = "OR"` and `"RR"` no longer stop with "the condition has
  length > 1".
* P-values of exponentiated (OR / RR) mediator effects in `gmediate()` tested
  the ratio against 0, so they were reported as 0.0000 for any positive
  ratio (for example RR = 0.98, 95% CI 0.95 to 1.06, p = 0.0000). They now
  test against 1 (the log ratio against 0).
* `gmedsens()` with a Poisson or negative-binomial outcome: expected values
  were computed with counts up to `maxcnt` (default 100) only, which gave
  wrong results (about 0 for a mean of 200). The upper limit is now extended
  automatically from the predicted means; `maxcnt` is the minimum.
* Models with transformed terms (`I(x^2)`, `log(x)`, `factor(x)`, `poly()`)
  failed ("undefined columns selected" or "variables not found in data");
  the data variables are now taken from the model formula. Mediator models
  with a single predictor failed ("incorrect number of subscripts on matrix");
  fixed.
* The convergence check looped over the last mediator only; it now checks
  every mediator model.
* `gmedsens()` output folders: an empty folder name now gives a warning, and
  file paths no longer treat `{` `}` in a folder name specially (`glue` was
  replaced by `file.path()`).
* Invalid `boots`, `CIPCT`, `scale`, `decomp`, `refmult`, `xcorrv`, `deltsi`
  and `g` are reported with clear messages (an invalid `g` gives a warning and
  the default 1 is used). A model formula that uses a variable missing from
  `data` is reported by name.
* Plotting: `ggplot2::aes_string()` (deprecated) is no longer used. Drawing
  the arrow in plot titles on a device without the glyph no longer warns;
  `plot(res, ascii_arrows = TRUE)` or `options(gmediation.ascii_arrows =
  TRUE)` writes `->` instead, and the base `pdf()` fallback does so
  automatically. A stray empty PDF is no longer left behind when an analysis
  fails.

### Internal changes

* `gmediate()` (about 1,450 lines) and `gmedsens()` (about 2,270 lines) are
  now short functions that call about 75 internal helpers in 15 files
  (`setup.R`, `simulate.R`, `summarise.R`, `engine-*.R`, `tables-*.R`,
  `plots-gmedsens.R`, `print-*.R`, `export.R`). Code shared by both functions
  (model specification, reference data, bootstrap, draws, summaries) exists
  once. The random-number stream is unchanged, so results match version 1.
* Dependencies: removed the imports `plyr`, `VGAM`, `dplyr`, `kableExtra`,
  `glue` and `stringr`; `knitr` moved to Suggests (vignettes only). Added
  `testthat (>= 3.0.0)` and `covr` to Suggests. Imports are now MASS,
  ggplot2, gridExtra, grid, writexl, grDevices, utils and stats.
* Source files are ASCII only (non-ASCII characters are written as `\u`
  escapes).
* New testthat 3e suite (389 expectations, about 97% line coverage):
  unit tests for every helper, print snapshots, and regression tests against
  frozen version 1 results (`tests/testthat/fixtures/golden.rds`).

### Known issues, deliberately not changed in 2.0.0

These behave as in version 1 and are flagged for a later decision.

* `refmult` is ignored for the entire-sample reference group in `gmediate()`
  but applied in `gmedsens()`.
* The binomial-outcome correction uses a power of 2 for outcome versus
  first-stage mediator and 1 elsewhere.
* The Poisson-outcome loop in `gmedsens()` starts at the first second-stage
  index.

### gmediation 1.0.0

### New features

* Added `gmedsens()`, a probabilistic sensitivity analysis for `gmediate()`
  path effects. `gmedsens()` re-evaluates non-identifiable path effects
  across a user-specified grid of assumed correlations (`xcorrv`) and
  reports both tabular summaries and sensitivity plots, with optional
  CSV export via `table_out` and optional export of all plots to a single
  PDF via `plot_out`. Supports cluster bootstrap resampling via `cluster`.
* `gmedsens()` evaluates every pair of assumption variables when
  `assumvars = "ALL"` and exports all pairs (identified by the new
  `Rho.Between` column) to the CSV files and the plots PDF. Output
  folders given in `plot_out` / `table_out` are created if missing.
* `gmediate()` gains a `table_out` argument to write its summary tables to
  an Excel workbook, and its printed output now uses base-R formatted tables.
* New example data set `dental`.
* New vignette `vignette("gmedsens")` documenting `gmedsens()`; the
  `gmediate` vignette now points to it.

### Breaking changes

* In `gmediate()`, the default value of `ref` changed from `NULL` to
  `"entire sample"`. Behavior is unchanged: as before, the default is to
  use the whole complete-case sample as the reference group. Code that
  explicitly passed `ref = NULL` should be updated to omit `ref` or pass
  `ref = "entire sample"`.
* Several `gmediate()` arguments were renamed relative to the previously
  archived CRAN release (0.1.1): `bootsims` -> `boots`, `sig.level` ->
  `CIPCT`, `sens.par` -> `xcorrv`. The default `seed` also changed.

* The package now depends on R (>= 4.1.0) (native pipe `|>`), and imports
  `knitr`, `stringr` and `writexl`.

### Other changes

* This is the first CRAN submission since the package was archived on
  2020-05-19.

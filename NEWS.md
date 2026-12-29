# gmediation 2.0.1

Changes made in response to the CRAN review of 2.0.0.

* `print()` of a `"gmediate"` result is now headed "Causal Mediation Analysis" (it was wrongly headed "Causal Mediation Sensitivity Analysis").
* `gmedsens()` no longer prints its report with `print()`. The report is now
  issued with `message()`, so it can be silenced with `print_report = FALSE`
  or `suppressMessages()`. `print()` of a `"gmedsens"` object is unchanged.
* The arguments `plot_out` and `table_out` have no default folder any more:
  they default to `NULL` (nothing is written). Use `c("true", folder)` to
  save files, for example `c("true", tempdir())`; the old default
  `c("false", "")` is still accepted.
* The package no longer assigns into the global environment or touches
  `.Random.seed`. The default of `seed` is now `NULL` (it was 443095): no
  seed is set and results follow the user's own `set.seed()`. A number is
  passed to `set.seed()`, which resets the session's random number stream.
  The seed used is stored in `settings$seed` of the result. Pass the same
  `seed` (with the same `boots`, `refmult` and `cluster`) to reproduce
  results.
* The Description field cites Albert et al. (2019)
  <doi:10.1177/0962280218776483>, the paper describing the method.

# gmediation 2.0.0

This release adds sensitivity analysis, reorganises the code, and fixes
several bugs. It supersedes version 0.1.1, which was archived in 2020.

## New features

* New function `gmedsens()`: probabilistic sensitivity analysis of the path
  effects from `gmediate()` to assumed correlations between the residuals of
  non-identifiable paths. It writes tables (CSV) and plots (PDF) and returns
  the results as an object of class `"gmedsens"` with `print()` and `plot()`
  methods. Its report, which says where the files were written, is shown as
  a message; use `print_report = FALSE` to suppress it.
* `gmediate()` now returns an object of class `"gmediate"` with a `print()`
  method; assigning the result no longer prints it.
* `gmediate()` gains `table_out` and `gmedsens()` gains `plot_out` and
  `table_out` to save tables and plots to a folder.
* Models may contain transformed terms such as `I(x^2)`, `log(x)` or
  `factor(x)`.
* Two vignettes (`gmediate` and `gmedsens`) and a test suite were added.

## Changes to existing behaviour

* Arguments were renamed: `bootsims` to `boots`, `sig.level` to `CIPCT`,
  `sens.par` to `xcorrv`. The default `ref = "entire sample"` replaces `NULL`
  (`NULL` is still accepted).
* With `scale = "OR"` or `"RR"` all tables report exponentiated estimates and
  confidence limits, and p-values test the log ratio against 0.
* With `cluster`, whole clusters are resampled with equal probability.
* Missing values are removed only from the variables that are used.

## Bug fixes

* `scale = "RR"` returned path effects of exactly 0.
* P-values for OR and RR mediator effects were tested against 0 and reported
  as 0.0000.
* Wrong dispersion for negative-binomial models; count-valued mediators now
  work.
* `gmedsens()`: inverted correction for binary second-stage mediators,
  mismatched mediator proportions, confidence limits that included the
  original estimate, and truncation of expected counts at `maxcnt` for
  Poisson and negative-binomial outcomes (now extended automatically).
* Mediator models with a single predictor no longer fail.
* The package no longer depends on VGAM (`VGAM::probit` is deprecated),
  and long examples run in `\donttest{}`.

The full list of changes is in the source repository
(https://github.com/jangikcho/gmediation).

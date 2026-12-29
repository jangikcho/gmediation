# CRAN comments

## Version 2.0.1: response to the review of 2.0.0

2.0.0 was reviewed by the CRAN team; this version addresses each point.

* Console output (`R/gmedsens.R`): the report of `gmedsens()` is now issued
  with `message()` instead of `print()`, and can be suppressed with
  `print_report = FALSE` or `suppressMessages()`. `print()` methods still use
  `cat()`.
* Files in the user's filespace (`R/export.R`): `plot_out` and `table_out`
  now default to `NULL`; no default path is used and nothing is written unless
  the user supplies a folder. Examples, vignettes and tests write only to
  `tempdir()` (or a temporary folder that is removed afterwards).
* Global environment (`R/setup.R`): the package no longer assigns into
  `.GlobalEnv` or touches `.Random.seed`. `seed` now defaults to `NULL`
  (no seed is set); a number is passed to `set.seed()` and this is documented.
  Examples, vignettes and tests set the seed explicitly.
* The Description field now cites Albert et al. (2019)
  <doi:10.1177/0962280218776483>. The sensitivity analysis implemented in
  `gmedsens()` has no published reference yet.

## Resubmission after archival

`gmediation` (version 0.1.1) was archived on 2020-05-19 because check
problems were not corrected in time. The check results of that date reported
(1) a WARNING in the examples, "'VGAM::probit' is deprecated" (on all
platforms), together with the `gmediate()` example exceeding the 5-second time
limit, and (2) a NOTE that the vignette `gmediate.Rmd` had the placeholder
title "Vignette Title". In version 2.0.0 the dependency on VGAM is removed (the
probit link is computed with `qnorm()` / `pnorm()`), the long examples are
wrapped in `\donttest{}`, and both vignettes have proper titles. This
submission is version 2.0.0.

## Summary of changes since the archived version

* Added a new exported function, `gmedsens()`, providing a probabilistic
  sensitivity analysis for path effects estimated by `gmediate()`.
* In `gmediate()`, the default value of `ref` changed from `NULL` to the
  string `"entire sample"`; behavior for the default case is unchanged
  (whole complete-case sample used as the reference group).
* `gmedsens()` gains `plot_out` and `table_out` options, and `gmediate()`
  gains `table_out`.
* Renamed several `gmediate()` arguments for consistency with `gmedsens()`:
  `bootsims` -> `boots`, `sig.level` -> `CIPCT`, `sens.par` -> `xcorrv`.

* Version 2.0.0 refactors `gmediate()` and `gmedsens()` into small internal
  functions with unit tests, adds S3 classes with `print()`/`plot()` methods
  (assigned results no longer print), drops six imports, and fixes several
  bugs (RR scale, negative-binomial dispersion, binary second-stage
  mediators in `gmedsens()`, missing-value handling); see NEWS.md for the full
  list and for the behaviour changes.

## Maintainer

The maintainer e-mail address changed from the one used for version 0.1.1
(jxc864@case.edu) to cho.jangik@gmail.com. The maintainer is the same person,
Jang Ik Cho.

## Test environments

* Linux (Ubuntu 24.04), R 4.3.3: `R CMD check --run-donttest` on the built
  tarball, including the `\donttest{}` examples, the tests and both vignettes.
* macOS (Apple silicon), local `devtools::check(args = c("--as-cran", "--run-donttest"))`.
* Windows Server 2022 (win-builder), R-devel (2026-11-17 r90926 ucrt).

## R CMD check results

* Linux, R 4.3.3: 0 errors | 0 warnings | 1 note. The note is that the
  Suggested package `mediation` was not installed on the check machine.
* macOS: 0 errors | 0 warnings | 0 notes.
* win-builder, R-devel: 0 errors | 0 warnings | 1 note. The note is
  "New submission / Package was archived on CRAN": gmediation 0.1.1 was
  archived on 2020-05-19, and the reasons are explained and addressed above.

## Downstream dependencies

* None. There are no reverse dependencies, as the package was archived.

# FitVerse 1.0-6

* **Bug fix (CRAN macOS x86_64):** `nigFit()` and `ghypFit()` from the
  suggested `GeneralizedHyperbolic` package can hang indefinitely on macOS
  x86_64 due to threading conflicts in their underlying Fortran routines.
  Both calls are now wrapped with `setTimeLimit(elapsed = 30, transient = TRUE)`,
  which interrupts a hang after 30 seconds and falls back to FitVerse's own
  pure-R reparametrised optimiser (already the default when
  `GeneralizedHyperbolic` is not installed).  Fit quality is unaffected on
  platforms where `GeneralizedHyperbolic` runs correctly.  This resolves the
  CRAN check failure on `r-release-macos-x86_64` and `r-oldrel-macos-x86_64`
  reported on 2026-12-07.

* Added `coef.fitverse_censored()` so that `coef()` correctly returns the
  best-fit parameter vector for objects of class `"fitverse_censored"`.
* Added `ranking.fitverse_censored()` so that the `ranking()` accessor works
  for censored fits, returning the ranked comparison table.
* Replication script (`inst/replication.R`) synchronised with the submitted
  paper replication material; both are now identical.
* KS-test ties warning in the censored replication example suppressed with
  `suppressWarnings()` and documented with an explanatory comment.

# FitVerse 1.0-5

* Initial CRAN release.

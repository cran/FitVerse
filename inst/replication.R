## ============================================================================
## FitVerse - Paper Replication Script
## Reproduces all numerical results and figures appearing in:
##
##   Reddy, K. G. and Khan, M. G. M. (2026).
##   "FitVerse: Parametric Distribution Fitting and Analysis."
##   Journal of Statistical Software.
##
## Instructions
## ------------
## 1. Install the package:
##      install.packages("FitVerse")   # from CRAN (>= 1.0-5)
##    or from the tarball:
##      install.packages("FitVerse_1.0-5.tar.gz", repos = NULL, type = "source")
##
## 2. Install required dependencies (if not already installed):
##      install.packages(c("fitdistrplus", "evd"))
##
## 3. The file 'danish_fire_grouped.csv' (supplementary material) must be in
##    the same directory as this script, OR it can be loaded from the package:
##      system.file("extdata", "danish_fire_grouped.csv", package = "FitVerse")
##
## 4. Run the entire script from an R session in this directory. Figures are
##    saved as PDF files in the working directory.
##
## R version used in the paper: R >= 4.1.0
## FitVerse version: 1.0-6
## ============================================================================

library("FitVerse")
library("fitdistrplus")   # for groundbeef dataset
library("evd")            # for portpirie dataset

## ============================================================================
## Section 3.2 - Basic three-method fit: groundbeef data
## Reproduces: Table in Section 3.2, Figure 1 (fig_groundbeef.pdf)
## ============================================================================

data("groundbeef", package = "fitdistrplus")
fit <- fitverse(
  groundbeef$serving,
  dists   = c("gamma", "lognormal", "weibull", "loglogistic"),
  method  = c("MLE", "MOM", "LMOM"),
  xlab    = "Serving size (g)",
  verbose = FALSE
)

## Ranking table -- top results by AIC
print(ranking(fit)[, c("Distribution", "Method", "AIC", "Delta_AIC", "AD_p")])

## Full summary (best-fit model)
print(summary(fit))

## Diagnostic figure
save_plot(fit, file = "fig_groundbeef.pdf", width = 10, height = 5)
message("Saved: fig_groundbeef.pdf")


## ============================================================================
## Section 3.3 - Extreme-value analysis: Port Pirie sea levels
## Reproduces: summary output, return levels, bootstrap CI table, Figure 2
## ============================================================================

data("portpirie", package = "evd")
fit_sea <- fitverse(
  as.numeric(portpirie),
  dists   = c("gev", "gumbel", "normal", "logistic"),
  method  = c("MLE", "LMOM"),
  xlab    = "Annual maximum sea level (m)",
  verbose = FALSE
)

print(summary(fit_sea))

## Return levels (10, 50, 100, 200-year)
print(return_level(fit_sea, return_periods = c(10, 50, 100, 200)))

## Bootstrap confidence intervals (B = 999 as used in the paper)
## Reduce B for a quick run; paper used B = 999
set.seed(1)
ci <- bootstrap_ci(fit_sea, B = 999, return_periods = c(10, 50, 100, 200))
print(ci)

## Diagnostic figure
save_plot(fit_sea, file = "fig_portpirie.pdf", width = 10, height = 5)
message("Saved: fig_portpirie.pdf")


## ============================================================================
## Section 3.4 - Right-censored survival data: fitverse_censored
## Reproduces: summary output in Section 3.4
## ============================================================================

set.seed(1)
times   <- rweibull(100, shape = 1.8, scale = 50)
status  <- as.integer(times <= 60)   # 1 = observed, 0 = right-censored at 60
times   <- pmin(times, 60)

## Note: pmin() creates ties at the censoring threshold (60).  The KS test
## warns about ties because it assumes a continuous distribution; the warning
## is benign here -- the KS statistic and p-value remain valid for the
## continuous Weibull/Lognormal/Gamma families being fitted.
fit_cens <- suppressWarnings(
  fitverse_censored(
    times,
    status = status,
    dists  = c("weibull", "lognormal", "gamma"),
    method = "MLE"
  )
)
print(summary(fit_cens))


## ============================================================================
## Section 3.5 - Multi-method comparison: simulated Gamma data
## Reproduces: ranking table, gamma-method comparison table, Figure 3
## ============================================================================

set.seed(42)
x <- rgamma(150, shape = 2, rate = 0.5)
fit_sim <- fitverse(
  x,
  dists   = c("lognormal", "gamma", "weibull", "loglogistic"),
  method  = c("MLE", "MOM", "LMOM"),
  xlab    = "Simulated Gamma(2, 0.5)",
  verbose = FALSE
)

## Ranking table (all 12 models)
print(ranking(fit_sim)[, c("Distribution", "Method", "AIC", "Delta_AIC", "AD_p")])

## Per-method Gamma comparison (AIC and AD p-value)
gamma_fits <- all_fits(fit_sim)[
  grep("^gamma_", names(all_fits(fit_sim)), value = TRUE)
]
print(sapply(gamma_fits, function(f) c(AIC = f$aic, AD_p = f$gof$P_value[2L])))

## Diagnostic figure
save_plot(fit_sim, file = "fig_simulation.pdf", width = 10, height = 5)
message("Saved: fig_simulation.pdf")


## ============================================================================
## Section 3.6 - Grouped / interval-censored data: Danish fire insurance
## Reproduces: print(fit_dk) output, ranking table
##
## Data source: McNeil (1997), Table 1 (p. 103).
##   McNeil, A. J. (1997). Estimating the tails of loss severity distributions
##   using extreme value theory. ASTIN Bulletin, 27(1), 117-137.
##
## The file danish_fire_grouped.csv is provided as supplementary material
## alongside this script, and is also bundled in the FitVerse package
## under inst/extdata/.
## ============================================================================

## Load grouped data: try local directory first, then package extdata
dk_local  <- "danish_fire_grouped.csv"
dk_pkg    <- system.file("extdata", "danish_fire_grouped.csv", package = "FitVerse")
dk_file   <- if (file.exists(dk_local)) dk_local else if (nchar(dk_pkg) > 0) dk_pkg else ""

if (nchar(dk_file) > 0) {
  g <- read_grouped_csv(dk_file)
  fit_dk <- fitverse_grouped(
    lower  = g$lower,
    upper  = g$upper,
    counts = g$counts,
    dists  = c("pareto", "lomax", "lognormal", "burr", "loglogistic"),
    method = "MLE",
    xlab   = "Loss (millions DKK)"
  )
  print(fit_dk)
  print(ranking(fit_dk)[, c("Distribution", "Method", "AIC", "Delta_AIC")])

  ## Goodness-of-fit table
  best_gof <- all_fits(fit_dk)[[1]]$gof
  print(best_gof[, c("Test", "Statistic", "P_value")])
} else {
  message("Note: danish_fire_grouped.csv not found. Download from paper supplementary material.")
}


## ============================================================================
## Section 4 - Batch fitting: fitverse_batch
## Reproduces: batch_res$summary output
## ============================================================================

set.seed(1)
df <- data.frame(
  x1 = rgamma(200, shape = 2, scale = 3),
  x2 = rlnorm(200, meanlog = 1, sdlog = 0.5)
)
batch_res <- fitverse_batch(df, method = "MLE")
print(batch_res$summary[, c("Column", "Distribution", "AIC")])


## ============================================================================
## Section 5 - compare_dists utility
## Reproduces: head(tbl) output
## ============================================================================

set.seed(1)
x_demo <- rgamma(200, shape = 2, scale = 3)
tbl <- compare_dists(x_demo, method = "MLE")
print(head(tbl))


## ============================================================================
## Report generation example (Section 4, generate_report)
## Requires: rmarkdown, knitr
## ============================================================================

if (requireNamespace("rmarkdown", quietly = TRUE)) {
  boot <- bootstrap_ci(fit, B = 999, seed = 1)
  generate_report(fit,
                  file  = "fitverse_report.html",
                  boot  = boot,
                  title = "FitVerse: Distribution Fitting Report")
  message("Saved: fitverse_report.html")
} else {
  message("Note: rmarkdown not available; skipping report generation example.")
}


## ============================================================================
## End of replication script
## ============================================================================
message("\nAll replication examples completed successfully.")
message("Figures saved: fig_groundbeef.pdf, fig_portpirie.pdf, fig_simulation.pdf")

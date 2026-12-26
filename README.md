# FMM

**Bayesian functional mixed-effects models for genome-wide association with bilevel repeated measurements**

Research package source, version 0.1.0 (pre-release). Based on the archived
simulation implementation accompanying the manuscript by Xiaotian Dai and
Guifang Fu. The original user-facing calling convention is retained; the
Gibbs sampler and downstream calculations have been revised.

## Install locally

Install R (4.0 or later), Rcpp, and a C++ toolchain appropriate for your
platform (e.g., Xcode command-line tools on macOS or matching Rtools on Windows).

In R:

```r
install.packages("Rcpp")
install.packages("/absolute/path/to/FMM", repos = NULL, type = "source")
library(FMM)
```

Use the extracted **FMM** folder, not the ZIP file. Alternatively, from
its parent directory in a terminal:

```sh
R CMD INSTALL FMM
R CMD build FMM
R CMD check --no-manual FMM_0.1.0.tar.gz
```

Once the public GitHub repository is available, install directly from R:

```r
install.packages("remotes")
remotes::install_github("xiaotian-stat/FMM")
```

## Original function calls

The package is named FMM; the fitting function retains its original name,
`MFGWAS()`, for compatibility with existing analysis scripts.

Replace the old `source("MFGWAS.R")`, `source("selectSNP.R")` and
`source("CI.R")` statements with `library(FMM)`.

```r
library(FMM)
set.seed(2026)

result <- MFGWAS(Y, X, Xc, afterburnin = 1000)
SNP <- selectSNP(result, Y, X, Xc, afterburnin = 1000)
CIs <- CI(result, afterburnin = 1000)
am_CI <- CIs$am_CI
dm_CI <- CIs$dm_CI
```

The first arguments and defaults are unchanged:

* `MFGWAS(Y, X, Xc, afterburnin = 100)`
* `selectSNP(iter_res, Y, X, Xc, afterburnin = 1000)`
* `CI(iter_res, p = 3000, afterburnin = 1000)`

The fitting wrapper uses the archived 498 Gibbs burn-in updates (the archive
started indexing at 2 and iterated while the index was below 500). For new
manuscript simulations, set `burnin = 1000` explicitly. Set `seed` or call
`set.seed()` before fitting. For small datasets, omitting `p` in CI uses the
actual fitted marker count. The legacy `afterburnin` arguments in selectSNP
and CI use all retained post-burn-in updates and warn on an explicit mismatch.

**Inputs:** `Y` is numeric with I × J rows and K columns, with J successive
curves from each subject. `X` is I × p, coded aa, Aa/aA, AA or 0, 1, 2.
`Xc` is I × q, or NULL. Use finite numeric data and a common grid. No
missing genotypes, unbalanced visits, or irregular grids are supported by
this version. Include a column of ones in Xc if a fixed intercept is desired.

**Outputs:** SNP is an integer vector of original marker column indices,
sorted for compatibility with the archived simulations. The result contains
`am_mean`, `dm_mean` (p × d) and `ck_mean` (q × dc), plus `fit` and
`prep`. Full historical nested lists such as `am_vec` and `dm_vec` are
not returned. Existing scripts using these private internals must be updated.

## Scalar fixed-effect comparison

```r
# Functional model (default)
result_fun <- MFGWAS(Y, X, Xc, afterburnin = 1000, burnin = 1000)
SNP_fun <- selectSNP(result_fun, Y, X, Xc, afterburnin = 1000)

# Scalar additive and dominance genetic effects; covariates remain functional
result_fixed <- MFGWAS(Y, X, Xc, afterburnin = 1000,
                       burnin = 1000, model = "scalar_genetic")
SNP_fixed <- selectSNP(result_fixed, Y, X, Xc, afterburnin = 1000)

# All fixed effects are scalars, including non-genetic covariates
result_all <- MFGWAS(Y, X, Xc, afterburnin = 1000,
                     burnin = 1000, model = "scalar_all")
```

In all cases the functional random effects and residual model remain the
same. The scalar genetic model replaces each additive and dominance curve
with a constant, a(t) = a and d(t) = d, so the genetic coefficient dimension
changes from v (default 5) to 1. A scalar is still an estimated random
posterior quantity under the Bayesian prior; "fixed effect" means a
regression effect rather than a curve-level random effect, not a known value.
In scalar_all, the covariate basis also becomes a constant.

For the fairest paired comparison, reuse the covariance decomposition:

```r
prep <- prepare_fmm(Y, X, Xc)
fit_fun <- fit_fmm(prep, "functional", burnin = 1000, draws = 1000, seed = 1)
fit_fixed <- fit_fmm(prep, "scalar_genetic", burnin = 1000, draws = 1000, seed = 2)
sel_fun <- select_markers(fit_fun, prep)
sel_fixed <- select_markers(fit_fixed, prep)
selection_metrics(sel_fun$selected, sel_fun$score, true_markers = 1:5)
selection_metrics(sel_fixed$selected, sel_fixed$score, true_markers = 1:5)
```

The default archived basis is a cubic B-spline basis without intercept. A
nonzero constant is not strictly in that basis. For a nested sensitivity
comparison, set `basis_mode = "nested"` on prepare_fmm (or MFGWAS), which
adds a constant to the genetic spline basis; the functional model then has
v+1 genetic basis coefficients. The covariance setup is shared across models
but posterior variance parameters are estimated separately.

## Changes relative to the archived implementation

The new implementation is *call-compatible, not numerically identical*.

- Pair-difference covariance uses an algebraically equivalent
  cross-product identity; the archived eigenvector smoothing and FPCA
  selection rule are retained (not a claim of FACE implementation).
- The C++ kernel samples genetic groups in reduced-dimensional space using
  an orthogonal rotation of the spline basis and rank updates of the
  subject-level residuals. The nuisance, score and variance updates avoid
  repeated full-design matrix inversions.
- The residual variance conditional uses the new coefficients and random
  scores and includes the sigma-squared-scaled normal prior terms.
- The marker selection rule uses the actual ranked marker IDs rather than
  confusing ranks with indices. The default uses the same curve-scale
  importance score and a marginal BIC-style plug-in criterion for both
  scalar and functional models: 2d log(I) penalty per selected marker.
  This is not a BIC calculated by refitting every candidate model.
  Zero-to-100 markers (or all if fewer) can be selected, without forcing
  five discoveries. To approximate the archived conditional criterion,
  use `criterion = "legacy", score = "basis", min_markers = 5` (when p >= 5).
  That option still corrects the ranking error.
- The old CI used batch-means Monte Carlo standard errors of posterior means.
  The new CI returns approximate pointwise *coefficient* posterior credible
  intervals using posterior mean ± normal quantile times posterior SD.
  It does not fetch external scripts. With `keep_draws = TRUE`, use
  `CI(result, method = "quantile")` for empirical posterior quantiles.
  The output shape and names am_CI and dm_CI match the original.
  For uncertainty in fitted curves, set `track_markers = c(1,2,3)` and call
  `credible_bands(result$fit, 1)` for pointwise curve intervals.
- By default, posterior means and variances are accumulated online; keeping
  all genetic draws is opt-in. This avoids creating multi-gigabyte lists
  of every MCMC state. It does not retain all old private chain components.

Neither scalar nor functional fits alone establish causality. The marker
screening criterion quantifies statistical association, not biological
mechanism. Results should be checked separately for convergence and
sensitivity to prior specification.

## Run the eight archived simulation scenarios

Copying archived data into a public repository is not necessary. Use the
existing eight `Simulation I` through `Simulation VIII` folders containing
`simuY1.csv`, `simuX1.csv`, `simuXc1.csv` and so on.

After installing the package, locate the runner:

```r
system.file("scripts", "run_comparison.R", package = "FMM")
```

In your terminal (replace the paths with the installed script and your
actual directories):

```sh
# Pilot: one completed replicate, all model types, short MCMC
Rscript /path/to/run_comparison.R /path/to/Simulations /path/to/pilot \
  --scenarios=I --replicates=1 --baseline=both --burnin=20 --draws=20

# Full paired comparison; all available replicate files, all eight scenarios
Rscript /path/to/run_comparison.R /path/to/Simulations /path/to/results \
  --baseline=both --burnin=1000 --draws=1000 --test-fraction=0.2
```

The runner uses identical training/test subjects and FPCA preparation for
each pair. It writes checkpoints, per-replicate results, scenario summaries,
selection power, false-positive rates, curve MSE, optional held-out RMSE,
paired differences and run settings to a separate output directory.
The pilot's short MCMC settings are for software validation only. Resume
an interrupted run by adding `--resume=true` with identical options and
the same package version and script. Each output folder is protected from
accidental overwrites. Use an output directory outside the original
simulation data root.

The installed `audit_archive.R` script computes selection metrics from
existing archived selections without refitting. The installed `power.R`
script calculates power and Type I error for one archived SelectedSNP.csv
and uses the actual completed replicate rows. The null markers begin at
column 6, correcting the archive's column-5 inclusion error.

The package also provides `simulate_archive_design("I", p = 20)` for
fresh simulated data using the archived design; these are not the same
random realizations as the saved CSVs. For paired comparisons use the
original saved replicates. The archived non-spline design uses
1 - 2^t for the fourth additive curve.

## Validation and license

- Standalone C++ tests and independent mathematical checks passed in the
  preparation environment. Their commands and logs are in tools/validation.
- R integration tests and R CMD check are run using R 4.5.0 and Rcpp.
  A GitHub Actions workflow is included for Windows, macOS, and Linux.
- The functional and all-scalar models were fitted to the same archived
  simulation data (eight scenarios, ten replicates per scenario).
  The source repository does not include those data or results.

This package is released under the GNU General Public License, version 3.
See LICENSE. No manuscript, reviewer documents, original data files, or
simulation results are included in the repository.

# FMM

FMM is an R package for Bayesian functional mixed-effects modeling and genetic marker selection with bilevel repeated measurements.

## Installation

```r
install.packages("remotes")
remotes::install_github("xiaotian-stat/FMM")
library(FMM)
```

A C++ compiler is required.

## Main functions

- `MFGWAS()` fits the Bayesian functional mixed-effects model.
- `selectSNP()` returns the indices of selected genetic markers.
- `CI()` computes posterior credible intervals for additive and dominance effect coefficients.

```r
result <- MFGWAS(Y, X, Xc, afterburnin = 1000, burnin = 1000)
SNP <- selectSNP(result, Y, X, Xc, afterburnin = 1000)
CIs <- CI(result, afterburnin = 1000)
```

`Y` contains balanced repeated response curves, `X` contains genotypes, and `Xc` contains covariates (or `NULL`).

The `model` argument in `MFGWAS()` supports `"functional"` (default), `"scalar_genetic"` (scalar genetic effects), and `"scalar_all"` (all fixed effects scalar). Functional random effects are retained in all three models.

Citations:

Dai, X. & Fu, G. (2027). Functional Mixed-effect Model for Bilevel Repeated Measurements.

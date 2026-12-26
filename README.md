# FMM

**Bayesian functional mixed-effects models for genome-wide association with bilevel repeated measurements**

## Install locally

Install R (4.0 or later), Rcpp, and a C++ toolchain appropriate for your
platform (e.g., Xcode command-line tools on macOS or matching Rtools on Windows).

In R:

install.packages("remotes")
remotes::install_github("xiaotian-stat/FMM")
```

## Example function calls

```r
library(FMM)
set.seed(2026)

# Main function
result <- MFGWAS(Y, X, Xc, afterburnin = 1000)
# Select important markers
SNP <- selectSNP(result, Y, X, Xc, afterburnin = 1000)
# Obtain confidence intervals for effects
CIs <- CI(result, afterburnin = 1000)
am_CI <- CIs$am_CI
dm_CI <- CIs$dm_CI
```

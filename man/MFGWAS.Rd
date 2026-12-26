\name{MFGWAS}
\alias{MFGWAS}
\alias{selectSNP}
\alias{CI}
\title{Fit a Functional Mixed-Effects GWAS and Select Markers}
\description{
Legacy-compatible entry points for fitting a Bayesian functional mixed-effects
model, selecting genetic markers, and summarizing posterior coefficient
uncertainty. Fixed genetic effects may instead be time-invariant scalars.
}
\usage{
MFGWAS(Y, X, Xc, afterburnin = 100,
       model = c("functional", "scalar_genetic", "scalar_all"),
       burnin = 498L, v = 5L, basis_mode = c("archived", "nested"),
       seed = NULL, keep_draws = FALSE, track_markers = integer(0),
       pve = .90, next_fraction = NULL, smooth = TRUE,
       progress_every = 0L, ...)

selectSNP(iter_res, Y, X, Xc, afterburnin = 1000,
          criterion = c("marginal", "legacy"),
          score = c("curve", "basis"), max_markers = 100L,
          min_markers = 0L, details = FALSE)

CI(iter_res, p = 3000, afterburnin = 1000,
   level = .95, method = c("normal", "quantile"))
}
\arguments{
\item{Y}{Finite numeric response matrix with \eqn{I J} rows and \eqn{K}
columns; the \eqn{J} consecutive rows of each subject must be ordered together.
All subjects have the same number of curves and share a common grid.}
\item{X}{An \eqn{I} by \eqn{p} genotype matrix or data frame, coded
aa, Aa/aA, AA or numeric 0, 1, 2. Missing genotypes are not supported.}
\item{Xc}{An \eqn{I} by \eqn{q} numeric covariate matrix or data frame;
use \code{NULL} for no covariates. Add an explicit column of ones if a
fixed intercept is desired.}
\item{afterburnin}{Number of retained Gibbs updates for \code{MFGWAS}.
For \code{selectSNP} and \code{CI}, this legacy argument is retained;
the functions use the actual number of retained draws and warn on an
explicit mismatch.}
\item{model}{Functional genetic and covariate effects, scalar genetic
effects only, or scalar genetic and covariate effects. Random functional
effects are retained in every model.}
\item{burnin}{Number of discarded updates. The default 498 reproduces the
number of burn-in updates in the archive, not the manuscript's stated count.}
\item{v}{Cubic spline degrees of freedom (at least 4 and less than \eqn{K}).}
\item{basis_mode}{Use the archived spline basis or augment the genetic
basis with a constant so the scalar genetic model is nested.}
\item{seed}{Integer RNG seed, or \code{NULL} to respect the ambient R RNG.}
\item{keep_draws}{If true, retain genetic coefficient draws for every marker.
Otherwise keep online moments and draws only for explicitly tracked markers.}
\item{track_markers}{Integer marker indices to retain posterior draws for.}
\item{pve}{Minimum proportion of within-curve variance explained.}
\item{next_fraction}{Include subsequent principal components while their
variance fraction exceeds this threshold; default is \eqn{1/K}.}
\item{smooth}{Whether to smooth the empirical covariance eigenvectors.}
\item{progress_every}{Report progress every this many iterations; zero disables.}
\item{...}{Additional prior settings passed to \code{fit_fmm}.}
\item{iter_res}{An object returned by this package's \code{MFGWAS}.}
\item{criterion}{Marginal plug-in screening criterion or corrected
legacy conditional-residual criterion. Neither refits candidates.}
\item{score}{Mean squared fitted genetic curves or squared coefficient norm.}
\item{max_markers,min_markers}{Largest and smallest candidate model sizes,
respectively.}
\item{details}{Return selection details rather than the selected integer indices.}
\item{p}{Number of leading marker rows to summarize. When omitted, use
the fitted number of markers rather than the displayed legacy default.}
\item{level}{Posterior interval probability.}
\item{method}{Moment-based normal approximation or empirical posterior
quantiles. Quantiles require the relevant retained draws.}
}
\value{
\code{MFGWAS} returns an object with \code{fit}, \code{prep},
\code{afterburnin}, and original-basis posterior coefficient mean matrices
\code{am_mean}, \code{dm_mean}, and \code{ck_mean} (one row per effect).
\code{selectSNP} returns sorted integer marker column indices by default,
or the detailed result from \code{select_markers}.
\code{CI} returns \code{am_CI} and \code{dm_CI}, each a \eqn{p}
by \eqn{2d} matrix with alternating lower and upper bounds for each
coefficient, where \eqn{d} is the genetic basis dimension.
}
\details{
The three principal calling conventions retain the original leading arguments
and defaults. Sample paths and selected markers are not guaranteed to match
the original implementation: the sampler and selection criterion have been
corrected and accelerated. Old nested lists of complete MCMC states are not
returned. The former batch-means standard errors quantified Monte Carlo
error of estimated means, not posterior credibility; \code{CI} now
summarizes posterior uncertainty. The coefficient intervals are not
simultaneous bands for the effect curves; see \code{credible_bands}.
}
\examples{
set.seed(10)
X <- matrix(sample(0:2, 12*8, replace = TRUE), 12, 8)
Xc <- matrix(rnorm(12), 12, 1)
Y <- matrix(rnorm(12*3*10), 12*3, 10)
result <- MFGWAS(Y, X, Xc, afterburnin = 10, burnin = 5)
SNP <- selectSNP(result, Y, X, Xc, afterburnin = 10)
CIs <- CI(result, afterburnin = 10)
scalar <- MFGWAS(Y, X, Xc, afterburnin = 10, burnin = 5,
                 model = "scalar_genetic")
}
\seealso{\code{\link{fit_fmm}}, \code{\link{select_markers}},
\code{\link{credible_bands}}}

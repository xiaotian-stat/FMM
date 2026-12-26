\name{fit_fmm}
\alias{prepare_fmm}
\alias{fit_fmm}
\title{Prepare and Fit a Functional Mixed-Effects Model}
\description{
Prepare the response covariance, spline design and genotype matrices once,
then fit one or more models using the compiled Gibbs sampler.
}
\usage{
prepare_fmm(Y, X, Xc = NULL, v = 5L, pve = .90,
            next_fraction = NULL, smooth = TRUE,
            basis_mode = c("archived", "nested"))

fit_fmm(prep, mode = c("functional", "scalar_genetic", "scalar_all"),
        burnin = 1000L, draws = 1000L, seed = 1L,
        alpha_sigma = .01, beta_sigma = 1e-6,
        alpha_lambda = .01, alpha_global = .1, beta_global = .01,
        nuisance_var = 5, track_markers = integer(0),
        progress_every = 0L)
}
\arguments{
\item{Y,X,Xc,v,pve,next_fraction,smooth,basis_mode}{See \code{\link{MFGWAS}}.}
\item{prep}{A data preparation list returned by \code{prepare_fmm}.}
\item{mode}{Functional or scalar fixed-effect specification; see \code{MFGWAS}.}
\item{burnin,draws}{Discarded and retained Gibbs updates, respectively.}
\item{seed}{RNG seed, or \code{NULL} to preserve the ambient RNG stream.}
\item{alpha_sigma,beta_sigma}{Inverse-gamma shape and rate (on inverse
variance) for residual variance.}
\item{alpha_lambda}{Inverse-gamma shape for random score variances;
the rate is this value times the corresponding covariance eigenvalue.}
\item{alpha_global,beta_global}{Gamma shape and rate hyperparameters for
global genetic shrinkage.}
\item{nuisance_var}{Positive covariate coefficient prior variance multiplier,
relative to residual variance.}
\item{track_markers,progress_every}{See \code{\link{MFGWAS}}.}
}
\value{
\code{prepare_fmm} returns prepared data matrices, basis matrices, eigenvectors,
norms and dimensions. \code{fit_fmm} returns posterior mean genetic and
covariate curves (\code{A}, \code{D}, \code{C}); original-basis coefficient
means and standard deviations; retained marker draws when requested; mean latent
scores and variances; iteration variance traces, timings, and model metadata.
}
\details{
The empirical within-subject covariance is calculated without materializing
pair differences, then smoothed and eigendecomposed. Orthonormal basis rotations
diagonalize coefficient conditional precision matrices without changing
isotropic prior norms. The C++ Gibbs kernel uses subject means and rank
updates rather than recomputing every fitted repeated curve at each marker.
}
\seealso{\code{\link{MFGWAS}}, \code{\link{select_markers}}}

\name{select_markers}
\alias{select_markers}
\alias{predict_fmm}
\alias{credible_bands}
\alias{selection_metrics}
\title{Screen Markers, Predict Curves, and Summarize Posterior Effects}
\description{
Screen additive and dominance effects jointly at the marker level,
predict new subjects' mean curves, compute pointwise posterior credible
bands for tracked markers, or evaluate marker selection.
}
\usage{
select_markers(fit, prep, max_markers = 100L,
               criterion = c("marginal", "legacy"),
               score = c("curve", "basis"), min_markers = 0L)

predict_fmm(fit, X, Xc = NULL, selected = NULL)

credible_bands(fit, marker, prob = .95,
               effect = c("additive", "dominance"))

selection_metrics(selected, scores, true_markers = 1:5)
}
\arguments{
\item{fit}{Result returned by \code{fit_fmm} (or \code{MFGWAS(...)$fit}).}
\item{prep}{Matching result returned by \code{prepare_fmm}.}
\item{max_markers,min_markers,criterion,score}{See \code{\link{MFGWAS}}.}
\item{X,Xc}{Prediction predictors, with columns in the training order.
For named genotype columns their names must match training names.}
\item{selected}{Selected marker column indices. For prediction, \code{NULL}
uses all fitted markers; \code{integer(0)} uses none.}
\item{marker}{One tracked marker's integer column index.}
\item{prob}{Pointwise posterior interval probability.}
\item{effect}{Additive or dominance genetic effect.}
\item{scores}{Numeric screening scores for all markers.}
\item{true_markers}{Integer column indices of the true non-null markers.}
}
\value{
\code{select_markers} returns selected indices in score order, names,
scores, ranking, size, criterion path and elapsed time.
\code{predict_fmm} returns a subject by grid matrix of fixed-effect means
(without estimating random effects using test outcomes).
\code{credible_bands} returns a grid by four matrix containing grid,
mean, lower and upper pointwise limits.
\code{selection_metrics} returns named TPR, FPR, strict power, model
size, true and false positives, ranking AUC and marker-specific power.
}
\details{
The marginal screening rule uses the fitted covariance and nuisance
coefficients and penalizes \eqn{2d} coefficients per marker with
\eqn{\log(I)}. It is a BIC-style plug-in criterion; restricted models
are not refitted. The legacy option uses conditional residual variance
and the archived marker-count penalty, with corrected marker IDs.
}

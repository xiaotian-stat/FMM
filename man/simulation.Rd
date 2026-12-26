\name{simulate_archive_design}
\alias{simulate_archive_design}
\alias{archive_truth}
\alias{estimation_metrics}
\title{Reproduce the Eight Archived Simulation Designs}
\description{
Generate new synthetic datasets under the archived design, recover true
effect curves, or calculate active-marker estimation error.
}
\usage{
simulate_archive_design(scenario, seed = 1L, J = 10L, K = 50L,
                        p = 3000L)

archive_truth(scenario, K = 50L)

estimation_metrics(fit, selection, truth)
}
\arguments{
\item{scenario}{One of the strings I, II, III, IV, V, VI, VII, VIII.}
\item{seed}{Integer random number generator seed.}
\item{J}{Number of repeated curves per subject.}
\item{K}{Number of common time grid points.}
\item{p}{Number of candidate markers, at least 5.}
\item{fit}{Model result returned by \code{fit_fmm}.}
\item{selection}{Marker selection returned by \code{select_markers}.}
\item{truth}{True curves returned by \code{archive_truth}.}
}
\value{
\code{simulate_archive_design} returns a list of response, genotype and
covariate matrices, true effect curves and design metadata.
\code{archive_truth} returns additive, dominance and covariate true-curve
matrices. \code{estimation_metrics} returns mean squared error across active
additive and dominance curves, before and after selection.
}
\details{
The generator follows the archived scripts, not necessarily every printed
manuscript formula. In particular, the fourth additive effect in V--VIII
is \eqn{1-2^t}, not \eqn{1-2t}. Random-number order is different from the
old generator; these are newly simulated data, not the archived replicates.
Use the existing archived CSV files for a paired reanalysis.
}

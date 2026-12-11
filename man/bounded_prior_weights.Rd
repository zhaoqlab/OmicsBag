\name{bounded_prior_weights}
\alias{bounded_prior_weights}
\title{Convert named support scores to bounded prior weights}
\description{Convert external support scores into bounded feature weights using
rank transformation and normalization. Missing scores receive neutral weight one.
For ordinary user priors, use \code{prior_features} or \code{prior_weights} in
\code{OmicsBag()}.}
\usage{
bounded_prior_weights(
  scores, feature_names = names(scores), strength = 0.5,
  lower = 0.5, upper = 2, return_report = FALSE,
  duplicate_action = c("error", "mean", "max")
)
}
\arguments{
\item{scores}{Named numeric vector of external support scores. Missing scores
may be represented by \code{NA}.}
\item{feature_names}{Unique, non-empty feature names in the required output order.}
\item{strength}{Finite prior strength between zero and 20. Zero returns uniform weights.}
\item{lower, upper}{Bounds satisfying \eqn{0 < lower < 1 < upper}.}
\item{return_report}{Return aligned scores and mapping diagnostics in addition to weights.}
\item{duplicate_action}{How duplicated score names are handled. The default
\code{"error"} rejects duplicates; \code{"mean"} and \code{"max"} aggregate finite values.}
}
\value{A named numeric vector with a \code{prior_report} attribute, or a list
containing \code{weights}, \code{scores} and \code{report} if
\code{return_report = TRUE}.}

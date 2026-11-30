\name{bounded_prior_weights}
\alias{bounded_prior_weights}
\title{Build bounded feature prior weights}
\description{Public OmicsBag helper. The function validates its inputs and
returns a documented vector, diagnostic object, or method result.}
\usage{
bounded_prior_weights(scores, feature_names = names(scores), strength = 0.5, lower = 0.5, upper = 2, return_report = FALSE, duplicate_action = c("error", "mean", "max"))
}
\arguments{
\item{scores}{Argument for \code{bounded_prior_weights()}.}
\item{feature_names}{Argument for \code{bounded_prior_weights()}.}
\item{strength}{Argument for \code{bounded_prior_weights()}.}
\item{lower}{Argument for \code{bounded_prior_weights()}.}
\item{upper}{Argument for \code{bounded_prior_weights()}.}
\item{return_report}{Argument for \code{bounded_prior_weights()}.}
\item{duplicate_action}{Argument for \code{bounded_prior_weights()}.}
}
\value{A result object appropriate to the selected helper or method.}
\keyword{internal}

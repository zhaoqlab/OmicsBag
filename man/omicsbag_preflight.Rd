\name{omicsbag_preflight}
\alias{omicsbag_preflight}
\title{Check an OmicsBag analysis before fitting}
\usage{
omicsbag_preflight(
  data, outcome,
  family = c("gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"),
  learner = "glmnet", bootstrap_replicates = 1000L,
  bootstrap_indices = NULL, foldid = NULL, nfolds = 4L,
  selection_method = c("CEP", "PST", "PERT"), cox_event = 1,
  positive_class = NULL, bootstrap_sample_ratio = 1, bootstrap_replace = TRUE
)
}
\arguments{
\item{data}{A SummarizedExperiment with features in rows and samples in columns.}
\item{outcome}{Outcome column name(s) in \code{colData(data)}.}
\item{family}{Outcome family accepted by \code{OmicsBag()}.}
\item{learner}{Learner specification passed to \code{OmicsBag()}.}
\item{bootstrap_replicates}{Number of bootstrap replicates.}
\item{bootstrap_indices}{Optional list of bootstrap sample-index vectors.}
\item{cox_event}{Original status label denoting an observed Cox event (default 1).}
\item{foldid}{Optional integer CV-fold label for every original sample.}
\item{nfolds}{Requested CV fold count when \code{foldid} is absent.}
\item{selection_method}{Selection method accepted by \code{OmicsBag()}.}
\item{positive_class}{Positive class label for binomial outcomes.}
\item{bootstrap_sample_ratio}{Number of observations per bag relative to the original sample size.}
\item{bootstrap_replace}{Whether bootstrap sampling uses replacement.}
}
\value{A list with \code{ok}, \code{errors}, \code{warnings}, and session metadata.}
\description{Performs non-fitting validation of package availability, input structure,
outcome encoding, bootstrap sample sizes and indices, and optional sample-level CV folds. It never changes
model settings. Use \code{network_preflight()} for network-resource diagnostics.}

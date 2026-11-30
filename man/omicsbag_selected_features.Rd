\name{omicsbag_selected_features}
\alias{omicsbag_selected_features}
\title{Extract the feature panel selected by an OmicsBag cutoff}
\usage{
omicsbag_selected_features(
  object,
  method = c("auto", "PST", "PERT", "CEP", "positive"),
  p_value_cutoff = 0.05,
  elbow_point = c("middle", "first", "last"),
  score_column = NULL,
  p_value_column = NULL
)
}
\arguments{
\item{object}{An OmicsBag result list or its \code{results} data frame.}

\item{method}{Cutoff method: \code{"auto"}, \code{"PST"}, \code{"PERT"},
\code{"CEP"}, or \code{"positive"}. Auto detects the stored OmicsBag method.}

\item{p_value_cutoff}{Adjusted P-value threshold for PST or PERT.}

\item{elbow_point}{Which CEP elbow to use: \code{"first"},
\code{"middle"}, or \code{"last"}.}

\item{score_column}{Optional result-table column used for ranking. This is
useful when an OOB-weighted score is present alongside raw frequency.}

\item{p_value_column}{Optional result-table adjusted-P column used for PST or
PERT selection. Supply this when ordinary and weighted adjusted P-values are
both present.}
}
\value{
Character vector of selected feature names.
}
\description{
Converts the result table returned by \code{\link{OmicsBag}} into the feature
panel selected by PST or CEP. This is useful when ranking-based and
native-cutoff evaluations need to be reported separately.
}
\examples{
result_table <- data.frame(
  feature = c("A", "B", "C"),
  frequency = c(10, 8, 2),
  pst_p_adjust = c(0.001, 0.02, 0.5)
)
omicsbag_selected_features(result_table, method = "PST")
}

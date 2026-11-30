\name{integrate_omics_data}
\alias{integrate_omics_data}
\title{Integrate patient-by-feature omics matrices}
\description{Public OmicsBag helper. The function validates its inputs and
returns a documented vector, diagnostic object, or method result.}
\usage{
integrate_omics_data(assays, sample_policy = c("intersect", "error"), prefix_sep = "::")
}
\arguments{
\item{assays}{Argument for \code{integrate_omics_data()}.}
\item{sample_policy}{Argument for \code{integrate_omics_data()}.}
\item{prefix_sep}{Argument for \code{integrate_omics_data()}.}
}
\value{A list containing the integrated patient-by-feature matrix, omics_groups, feature_map, standardized feature_mapping, sample IDs, and sample-retention diagnostics.}
\keyword{internal}

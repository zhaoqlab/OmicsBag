% Generated manually pending roxygen2 regeneration
\name{omicsbag_session_info}
\alias{omicsbag_session_info}
\title{Report the OmicsBag analysis environment}
\usage{
omicsbag_session_info()
}
\value{A named list containing R, Bioconductor, OmicsBag and relevant package versions,
platform information, and a source hash when a development installation provides one.}
\description{Reports versions relevant to reproducibility. CRAN installations normally do
not carry a source-control hash, in which case \code{source_hash} is \code{NA}.}

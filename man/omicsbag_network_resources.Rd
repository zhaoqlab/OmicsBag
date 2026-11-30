\name{omicsbag_network_resources}
\alias{omicsbag_network_resources}
\title{Inspect optional public human network resources}
\usage{
omicsbag_network_resources()
}
\value{
A data.frame with one row per supported source and columns \code{source},
\code{bundled}, \code{usable}, \code{reason}, and \code{path}.
}
\description{
Reports which versioned public human network-resource directories are distributed
under \code{inst/extdata/networks/human}. When \code{network_snapshots = NULL},
OmicsBag automatically uses bundled directories that are present. Named
\code{network_snapshots} entries override only their matching source. Hetionet still
requires an explicit disease node ID when used.
}

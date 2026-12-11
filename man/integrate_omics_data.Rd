\name{integrate_omics_data}
\alias{integrate_omics_data}
\title{Integrate patient-by-feature omics matrices}
\description{Align samples across named omics blocks, prefix feature identifiers,
and construct a joint matrix with feature mapping and sample-retention diagnostics.}
\usage{
integrate_omics_data(assays, sample_policy = c("intersect", "error"),
                     prefix_sep = "::")
}
\arguments{
\item{assays}{Named list of finite numeric matrices or data frames with patients
in rows and features in columns. Each matrix must have unique non-empty row and
column names.}
\item{sample_policy}{\code{"intersect"} retains samples present in every assay;
\code{"error"} requires identical sample sets.}
\item{prefix_sep}{Non-empty separator between the omics block name and the
original feature identifier. It must not occur in block names or feature IDs.}
}
\value{A list containing the integrated patient-by-feature \code{matrix},
\code{omics_groups}, \code{feature_map}, \code{feature_mapping}, \code{sample_ids},
\code{sample_policy}, \code{sample_report} and \code{prefix_sep}. Transpose the
matrix before using it as a SummarizedExperiment assay.}

#' Simulated Example Data for OmicsBag Application
#'
#' @docType data
#' @keywords datasets
#' @format A \code{SummarizedExperiment} with 500 simulated features and 200 samples.
#' The assay is arranged as features by samples. The clinical data include
#' \code{y} (continuous), \code{label} (0/1, with 1 as the positive class),
#' \code{time} and \code{status} (follow-up and event indicator), and
#' \code{pois} (counts). The paired columns \code{multi.y.D_1} and
#' \code{multi.y.D_2} contain continuous outcomes. The corresponding
#' \code{multi.label.D_1} and \code{multi.label.D_2} are binary labels.
#' Features 1 through 10 carry simulated signal for the first outcome and
#' features 6 through 15 for the second. Survival outcomes were simulated
#' using a function derived from \code{coxed::sim.survdata} with a target
#' right-censoring rate of 0.5.
#'
#' @source Jiaqi Liang and Chaoye Wang, \pkg{VSOLassoBag} 0.99.0 (GPL-3).
#'   The simulated dataset is redistributed unchanged.
#' @examples
#' data("ExpressionData")
"ExpressionData"


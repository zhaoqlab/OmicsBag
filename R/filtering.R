.filter_rank <- function(p_adjust, estimate) {
  rank <- rep(NA_integer_, length(p_adjust))
  valid <- which(is.finite(p_adjust) & is.finite(estimate))
  if (length(valid)) {
    ordering <- valid[order(
      p_adjust[valid], -abs(estimate[valid]), valid
    )]
    rank[ordering] <- seq_along(ordering)
  }
  rank
}

.validate_filter_inputs <- function(mat, out.mat, filter_method,
                                    filter_threshold_method, filter_fdr_cutoff,
                                    filter_rank_fraction, filter_min_features,
                                    filter_max_features, cox_ties) {
  if (!is.matrix(mat) || !is.numeric(mat) || !nrow(mat) || !ncol(mat) ||
      any(!is.finite(mat))) {
    stop("mat must be a non-empty finite numeric matrix", call. = FALSE)
  }
  outcome_rows <- if (is.matrix(out.mat) || is.data.frame(out.mat)) {
    nrow(out.mat)
  } else length(out.mat)
  if (outcome_rows != nrow(mat)) {
    stop("out.mat must contain exactly one outcome value per row of mat",
         call. = FALSE)
  }
  if (!is.character(filter_method) || length(filter_method) != 1L ||
      is.na(filter_method) ||
      !filter_method %in% c("spearman", "pearson", "kendall", "cox")) {
    stop("filter_method must be one of: spearman, pearson, kendall, cox",
         call. = FALSE)
  }
  if (filter_method == "cox" &&
      (!is.matrix(out.mat) || ncol(out.mat) != 2L)) {
    stop("Cox filtering requires a two-column time/status outcome matrix",
         call. = FALSE)
  }
  outcome_values <- if (is.matrix(out.mat) || is.data.frame(out.mat)) {
    as.matrix(out.mat)
  } else {
    out.mat
  }
  if (!is.numeric(outcome_values) || any(!is.finite(outcome_values))) {
    stop("out.mat must contain finite numeric outcome values", call. = FALSE)
  }
  if (filter_method == "cox") {
    if (any(outcome_values[, 1L] < 0)) {
      stop("Cox time values must be non-negative", call. = FALSE)
    }
    if (length(unique(outcome_values[, 1L])) < 2L) {
      stop("Cox time values must contain at least two distinct values", call. = FALSE)
    }
    if (!all(outcome_values[, 2L] %in% c(0, 1))) {
      stop("Cox status values must be coded as 0 or 1", call. = FALSE)
    }
  } else if (is.matrix(outcome_values) && ncol(outcome_values) != 1L) {
    stop("Non-Cox filtering requires a single outcome column", call. = FALSE)
  }
  if (!filter_threshold_method %in% c("fdr", "rank")) {
    stop("filter_threshold_method must be 'fdr' or 'rank'", call. = FALSE)
  }
  if (!is.numeric(filter_fdr_cutoff) || length(filter_fdr_cutoff) != 1L ||
      !is.finite(filter_fdr_cutoff) || filter_fdr_cutoff < 0 || filter_fdr_cutoff > 1 ||
      !is.numeric(filter_rank_fraction) || length(filter_rank_fraction) != 1L ||
      !is.finite(filter_rank_fraction) || filter_rank_fraction <= 0 ||
      filter_rank_fraction > 1) {
    stop("filter_fdr_cutoff must be in [0,1] and filter_rank_fraction in (0,1]",
         call. = FALSE)
  }
  if (!is.numeric(filter_min_features) || length(filter_min_features) != 1L ||
      is.na(filter_min_features) ||
      !(identical(filter_min_features, -Inf) ||
        (is.finite(filter_min_features) &&
         filter_min_features >= 0 &&
         filter_min_features == as.integer(filter_min_features)))) {
    stop("filter_min_features must be -Inf or a non-negative integer",
         call. = FALSE)
  }
  if (!is.numeric(filter_max_features) || length(filter_max_features) != 1L ||
      is.na(filter_max_features) ||
      !(identical(filter_max_features, Inf) ||
        (is.finite(filter_max_features) &&
         filter_max_features >= 0 &&
         filter_max_features == as.integer(filter_max_features)))) {
    stop("filter_max_features must be Inf or a non-negative integer",
         call. = FALSE)
  }
  if (filter_min_features > filter_max_features) {
    stop("filter_min_features cannot exceed filter_max_features",
         call. = FALSE)
  }
  match.arg(cox_ties, c("efron", "breslow"))
  invisible(TRUE)
}

.omicsbag_single_filter <- function(mat,out.mat,covariates=NULL,
                       filter_method="spearman",filter_threshold_method="rank",filter_fdr_cutoff=0.05,filter_rank_fraction=0.05,
                       filter_min_features=-Inf,filter_max_features=Inf,
                       cox_ties="efron"){

  .validate_filter_inputs(
    mat, out.mat, filter_method, filter_threshold_method, filter_fdr_cutoff,
    filter_rank_fraction, filter_min_features, filter_max_features,
    cox_ties
  )
  if (!is.null(covariates) && filter_method != "cox") {
    stop("covariates is currently supported only for Cox filtering.",
         call. = FALSE)
  }
  # filter_fdr_cutoff applies in FDR mode; filter_rank_fraction is the retained
  # proportion in rank mode. Multi-outcome families filter each response/class
  # separately and use the union of the retained features.
  cox_test <- function(index) {
    test<-function(index,surv.y,covariates=NULL){
      fit <- tryCatch({
        cox_data <- data.frame(
          .omicsbag_feature = as.numeric(mat[, index]),
          check.names = FALSE
        )
        if (!is.null(covariates)) {
          covariate_data <- as.data.frame(
            covariates,
            check.names = FALSE,
            stringsAsFactors = FALSE
          )
          if (!ncol(covariate_data)) {
            stop("covariates must contain at least one column")
          }
          if (is.null(names(covariate_data))) {
            names(covariate_data) <- paste0("covariate_", seq_len(ncol(covariate_data)))
          }
          names(covariate_data) <- make.unique(names(covariate_data), sep = "_")
          cox_data <- cbind(cox_data, covariate_data)
          names(cox_data) <- make.unique(names(cox_data), sep = "_")
        }
        survival::coxph(surv.y ~ ., data = cox_data, ties = cox_ties)
      }, error = function(error) NULL)
      if (is.null(fit)) return(c(NA_real_, NA_real_))
      estimate<-fit$coefficients[1]
      p<-summary(fit)$coefficients[1, "Pr(>|z|)"]
      names(estimate)<-NULL
      names(p)<-NULL
      return(c(estimate,p))
    }

    y<-out.mat[index,]  # Permutate or not
    marker<-colnames(mat)
    surv.y<-survival::Surv(y[,1],y[,2])

    res <- lapply(
      seq_len(ncol(mat)), test, surv.y = surv.y,
      covariates = covariates
    )
    res <- do.call(rbind, res)
    if (!is.matrix(res) || ncol(res) != 2L) {
      stop("Cox filter fits must return one estimate and one P value per feature",
           call. = FALSE)
    }
    estimate_set <- as.numeric(res[, 1L])
    p_set <- as.numeric(res[, 2L])
    if (!any(is.finite(p_set))) {
      stop("All Cox filter fits failed; check outcome coding, covariates, and feature variability",
           call. = FALSE)
    }
    fdr_set<-stats::p.adjust(p_set,method="fdr")
    ord <- .filter_rank(fdr_set, estimate_set)
    report<-data.frame(rank=ord,feature=marker,estimate=estimate_set,P=p_set,P.adjust=fdr_set) # estimate here is actually the coefficient of the feature in the univariable cox model
    return(report)
  }

  cor_test <- function(index) {
    test<-function(index,y,method){
      res <- tryCatch(
        stats::cor.test(mat[,index],y,method=method,exact=FALSE),
        error = function(error) NULL
      )
      if (is.null(res)) return(c(NA_real_, NA_real_))
      estimate<-res$estimate
      names(estimate)<-NULL
      return(c(estimate,res$p.value))
    }
    y<-out.mat[index]
    res <- lapply(seq_len(ncol(mat)), test, y = y, method = filter_method)
    res <- do.call(rbind, res)
    if (!is.matrix(res) || ncol(res) != 2L) {
      stop("Correlation filter fits must return one estimate and one P value per feature",
           call. = FALSE)
    }
    estimate_set <- as.numeric(res[, 1L])
    p_set <- as.numeric(res[, 2L])
    fdr_set<-stats::p.adjust(p_set,method="fdr")
    ord <- .filter_rank(fdr_set, estimate_set)
    report<-data.frame(rank=ord,feature=colnames(mat),estimate=estimate_set,P=p_set,P.adjust=fdr_set)
    return(report)
  }


  if (!is.null(covariates)){
    if (is.atomic(covariates) && is.null(dim(covariates))){
      covariates<-as.matrix(covariates,ncol=1)
    }
    if (nrow(covariates) != nrow(mat)) {
      stop("covariates must have one row per filtering sample",
           call. = FALSE)
    }
    if (anyNA(covariates)) {
      stop("covariates must not contain missing values",
           call. = FALSE)
    }
    numeric_covariates <- vapply(
      seq_len(ncol(covariates)),
      function(j) is.numeric(covariates[, j]),
      logical(1)
    )
    if (any(numeric_covariates) &&
        any(!is.finite(as.matrix(covariates[, numeric_covariates, drop = FALSE])))) {
      stop("numeric covariates columns must contain finite values",
           call. = FALSE)
    }
    covariate_df <- as.data.frame(
      covariates,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    if (is.null(names(covariate_df))) {
      names(covariate_df) <- paste0("covariate_", seq_len(ncol(covariate_df)))
    }
    zero_variance <- vapply(
      covariate_df,
      function(x) length(unique(x)) < 2L,
      logical(1)
    )
    if (any(zero_variance)) {
      stop(
        "covariates contains constant columns: ",
        paste(names(covariate_df)[zero_variance], collapse = ", "),
        call. = FALSE
      )
    }
  }

  p<-ncol(mat)
  sel<-integer(0)
  report <- NULL
  if (filter_method %in% c("spearman", "pearson", "kendall")){
    out.mat<-as.vector(out.mat)
    report <- cor_test(seq_len(nrow(mat)))
    ## Correlation and Cox filters use the same rank definition: adjusted
    ## P-value ascending, then absolute effect size descending.
  }
  if (filter_method=="cox"){
    # For cox filter, univariable cox regression is applied
    report <- cox_test(seq_len(nrow(mat)))
  }



  if (filter_threshold_method=="fdr"){
    valid_p <- which(is.finite(report$P.adjust))
    sel <- valid_p[report$P.adjust[valid_p] <= filter_fdr_cutoff]
    if (is.finite(filter_min_features) &&
        length(sel) < filter_min_features) {
      ordered <- valid_p[order(report$P.adjust[valid_p],
                               -abs(report$estimate[valid_p]), valid_p)]
      sel <- utils::head(ordered, min(as.integer(filter_min_features), length(ordered)))
    }
    if (is.finite(filter_max_features) &&
        length(sel) > filter_max_features) {
      sel <- sel[order(report$P.adjust[sel], -abs(report$estimate[sel]), sel)]
      sel <- utils::head(sel, as.integer(filter_max_features))
    }
  }

  if (filter_threshold_method=="rank"){
    # Rank mode retains the requested fraction using adjusted-P/effect ranking.
    valid_rank <- which(is.finite(report$rank))
    target_n <- ceiling(filter_rank_fraction * p)
    if (is.finite(filter_min_features)) {
      target_n <- max(target_n, as.integer(filter_min_features))
    }
    if (is.finite(filter_max_features)) {
      target_n <- min(target_n, as.integer(filter_max_features))
    }
    target_n <- min(target_n, length(valid_rank))
    sel <- valid_rank[report$rank[valid_rank] <= target_n]

  }


  list(sel = sel, rank = report$rank[sel])
}


.omicsbag_filter <- function(fmat,fout.mat,covariates=NULL,
                  filter_method="auto",family,filter_threshold_method="rank",filter_fdr_cutoff=0.05,filter_rank_fraction=0.05,
                  filter_min_features=-Inf,filter_max_features=Inf,
                  cox_ties="efron"){
  supported_families <- c(
    "gaussian", "binomial", "poisson", "multinomial", "cox", "mgaussian"
  )
  if (!is.character(family) || length(family) != 1L || is.na(family) ||
      !family %in% supported_families) {
    stop(
      "Unsupported family. Choose one of: ",
      paste(supported_families, collapse = ", "),
      call. = FALSE
    )
  }
  if (!is.character(filter_method) || length(filter_method) != 1L ||
      is.na(filter_method) ||
      !filter_method %in% c("auto", "spearman", "pearson", "kendall", "cox")) {
    stop("filter_method must be one of: auto, spearman, pearson, kendall, cox",
         call. = FALSE)
  }
  # Outcome-aware prefiltering reduces the candidate feature space before fitting.
  sel<-integer(0)

  if (is.vector(fout.mat)){  ## Force to be matrix
    fout.mat<-as.matrix(fout.mat,ncol=1)
    colnames(fout.mat)<-"out"
    rownames(fout.mat)<-rownames(fmat)
  }
  if (anyNA(fout.mat)) {
    stop("fout.mat must not contain NA, NaN, or infinite values.", call. = FALSE)
  }
  numeric_outcome_required <- !(family == "multinomial" && ncol(fout.mat) == 1L)
  if (numeric_outcome_required &&
      any(!is.finite(suppressWarnings(as.numeric(as.matrix(fout.mat)))))) {
    stop("fout.mat must not contain NA, NaN, or infinite values.", call. = FALSE)
  }
  outcome_columns <- ncol(fout.mat)
  if (family %in% c("gaussian", "binomial", "poisson") && outcome_columns != 1L) {
    stop(family, " filtering requires exactly one outcome column.", call. = FALSE)
  }
  if (family == "cox" && outcome_columns != 2L) {
    stop("Cox filtering requires exactly two outcome columns: time and status.", call. = FALSE)
  }
  if (family == "mgaussian" && outcome_columns < 2L) {
    stop("mgaussian filtering requires at least two outcome columns.", call. = FALSE)
  }
  if (family == "multinomial" && outcome_columns > 1L &&
      (!is.numeric(fout.mat) || outcome_columns < 3L ||
       any(!fout.mat %in% c(0, 1)) ||
       any(rowSums(fout.mat) != 1) || any(colSums(fout.mat) < 1))) {
    stop("Multinomial one-hot outcomes require at least three non-empty 0/1 classes with exactly one class per row.", call. = FALSE)
  }

  if (filter_method=="auto"){
    if (family=="cox"){
      filter_method<-"cox"
    }else{
      filter_method<-"spearman"
    }
  }
  if (family=="multinomial" & ncol(fout.mat)==1){
    ## Transform one-column class labels before numeric outcome validation.
    cl<-unique(fout.mat)
    if (is.numeric(fout.mat) && any(!is.finite(fout.mat))) {
      stop("Multinomial class labels must be finite.", call. = FALSE)
    }
    if (length(cl) < 3L) {
      stop("Multinomial filtering requires at least three classes.", call. = FALSE)
    }
    temp_out<-as.vector(fout.mat)
    temp.fout.mat<-matrix(0,nrow=length(temp_out),ncol=length(cl))
    for (i in seq_along(cl)){
      cur_var<-integer(nrow(fout.mat))
      cur_var[which(temp_out==cl[i])]<-1
      temp.fout.mat[,i]<-cur_var
    }
    fout.mat<-temp.fout.mat
  }
  validation_outcome <- if (filter_method == "cox") {
    fout.mat
  } else {
    fout.mat[, 1L, drop = FALSE]
  }
  .validate_filter_inputs(
    fmat, validation_outcome, filter_method, filter_threshold_method, filter_fdr_cutoff,
    filter_rank_fraction, filter_min_features, filter_max_features,
    cox_ties
  )
  if (!is.null(covariates) && filter_method != "cox") {
    stop("covariates is currently supported only for Cox filtering.",
         call. = FALSE)
  }
  if (filter_min_features>ncol(fmat)){
    filter_min_features<-ncol(fmat)
  }
  if (filter_max_features>ncol(fmat)){
    filter_max_features<-ncol(fmat)
  }
  if (family == "cox" && filter_method != "cox") {
    stop(
      "Cox outcomes require filter_method='cox'; correlation filtering would discard censored observations.",
      call. = FALSE
    )
  }
  if (filter_method!="cox"){
    selected_rank <- stats::setNames(numeric(), character())
    for (i in seq_len(ncol(fout.mat))){
      filterre <- .omicsbag_single_filter(
        mat = fmat, out.mat = fout.mat[, i], filter_method = filter_method,
        filter_threshold_method = filter_threshold_method,
        filter_fdr_cutoff = filter_fdr_cutoff,
        filter_rank_fraction = filter_rank_fraction,
        filter_min_features = filter_min_features,
        filter_max_features = filter_max_features,
        covariates = covariates, cox_ties = cox_ties
      )
      sel <- union(sel, filterre$sel)
      selected_rank <- c(
        selected_rank, stats::setNames(filterre$rank, filterre$sel)
      )
    }
  }else{
      filterre <- .omicsbag_single_filter(
        mat = fmat, out.mat = fout.mat, filter_method = filter_method,
        filter_threshold_method = filter_threshold_method,
        filter_fdr_cutoff = filter_fdr_cutoff,
        filter_rank_fraction = filter_rank_fraction,
        filter_min_features = filter_min_features,
        filter_max_features = filter_max_features,
        covariates = covariates, cox_ties = cox_ties
      )
      sel <- union(sel, filterre$sel)
  }
  if (family %in% c("multinomial", "mgaussian") &&
      is.finite(filter_max_features) && length(sel) > filter_max_features) {
    rank_score <- vapply(sel, function(feature) {
      values <- selected_rank[names(selected_rank) == feature]
      if (!length(values) || !any(is.finite(values))) Inf else min(values, na.rm = TRUE)
    }, numeric(1))
    ord <- order(rank_score, sel, method = "radix")
    sel <- sel[ord[seq_len(as.integer(filter_max_features))]]
  }
  sel
}

#' Fit limma-voom for differential contrasts
#'
#' @inheritParams diff_counts_deseq2
#' @inheritParams diff_counts
#' @returns List with contrast statistics, voom expression, and the mean-variance plot.
#' @keywords internal
diff_counts_limma <- function(
  counts_dat,
  feature_id_colname,
  design,
  contrast_matrix,
  input_in_log_counts,
  voom_normalization_method
) {
  gene_names <- list(GeneID = counts_dat[[feature_id_colname]])
  if (input_in_log_counts == TRUE) {
    counts_dat <- counts_dat |>
      dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ 2^.x))
  }
  x <- edgeR::DGEList(counts = counts_dat, genes = gene_names)

  if (
    voom_normalization_method %in% c("TMM", "TMMwzp", "RLE", "upperquartile")
  ) {
    x <- edgeR::calcNormFactors(x, method = voom_normalization_method)
    rownames(x) <- x$genes$GeneID
    v <- limma::voom(x, design = design, normalize = "none")
  } else {
    v <- limma::voom(
      x,
      design = design,
      normalize = voom_normalization_method,
      save.plot = TRUE
    )
  }

  rownames(v$E) <- v$genes$GeneID
  fit <- limma::lmFit(v, design)
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)
  logFC <- fit2$coefficients
  colnames(logFC) <- paste(colnames(logFC), "logFC", sep = "_")
  tstat <- fit2$t
  colnames(tstat) <- paste(colnames(tstat), "tstat", sep = "_")
  FC <- 2^fit2$coefficients
  FC <- ifelse(FC < 1, -1 / FC, FC)
  colnames(FC) <- paste(colnames(FC), "FC", sep = "_")
  pvalall <- fit2$p.value
  colnames(pvalall) <- paste(colnames(pvalall), "pval", sep = "_")
  pvaladjall <- apply(pvalall, 2, function(x) {
    return(stats::p.adjust(x, "BH"))
  })
  colnames(pvaladjall) <- paste(
    colnames(fit2$coefficients),
    "adjpval",
    sep = "_"
  )

  return(list(
    stats = list(FC, logFC, tstat, pvalall, pvaladjall),
    expr = v$E,
    mean_variance_plot = plot_mean_variance(voom_elist = v)
  ))
}

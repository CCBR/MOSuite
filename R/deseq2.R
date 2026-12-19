#' Run DESeq2 on a multiOmicDataSet
#'
#' @param moo multiOmicDataSet object
#' @param design   model formula for experimental design. Columns must exist in `meta_dat`.
#' @param ...      remaining variables are forwarded to `DESeq2::DESeq()`.
#'
#' @return multiOmicDataSet object with DESeq2 slot filled
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' moo <- create_multiOmicDataSet_from_files(
#'   system.file("extdata", "sample_metadata.tsv.gz",
#'     package = "MOSuite"
#'   ),
#'   system.file("extdata",
#'     "RSEM.genes.expected_count.all_samples.txt.gz",
#'     package = "MOSuite"
#'   )
#' ) |> filter_counts()
#' moo <- run_deseq2(moo, ~condition)
#' }
#' @family moo methods
run_deseq2 <- S7::new_generic("run_deseq2", "moo", function(moo, design, ...) {
  return(S7::S7_dispatch())
})

S7::method(run_deseq2, multiOmicDataSet) <- function(
  moo,
  design,
  feature_id_colname = "gene_id",
  min_count = 10,
  ...
) {
  if (is.null(moo@counts$filt)) {
    stop(
      "moo must contain filtered counts for DESeq2. Hint: Did you forget to run filter_counts()?"
    )
  }
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = moo@counts$filt |>
      dplyr::mutate(dplyr::across(dplyr::where(is.numeric), round)) |> # DESeq2 requires integer counts
      counts_dat_to_matrix(feature_id_colname = feature_id_colname),
    colData = moo@sample_meta,
    design = design
  )
  moo@analyses$deseq2_ds <- DESeq2::DESeq(dds, ...)
  moo@analyses$deseq2_results <- DESeq2::results(moo@analyses$deseq2_ds)
  return(moo)
}

#' Run DESeq2 for a set of limma-style contrasts
#'
#' Fits a DESeq2 model once using the same design matrix as the limma-voom workflow in [diff_counts()] and extracts
#' each contrast from the contrast matrix, so effect directions match limma (numerator minus denominator).
#'
#' @param counts_dat data frame of untransformed counts with a feature ID column and one column per sample, in the
#'   same order as the rows of `design`
#' @param feature_id_colname name of the feature ID column in `counts_dat`
#' @param design model matrix with one row per sample
#' @param contrast_matrix contrast matrix from `limma::makeContrasts()` with rows matching `colnames(design)`
#' @inheritParams diff_counts
#' @param ... additional arguments forwarded to `DESeq2::DESeq()`
#'
#' @returns list with `stats`, a list of matrices (`FC`, `logFC`, `lfcSE`, `stat`, `pval`, `adjpval`) with columns
#'   named `{contrast}_{estimate}`, and `expr`, a matrix of `log2(normalized counts + 1)`
#' @keywords internal
diff_counts_deseq2 <- function(
  counts_dat,
  feature_id_colname,
  design,
  contrast_matrix,
  input_in_log_counts,
  ...
) {
  if (isTRUE(input_in_log_counts)) {
    stop(
      "DESeq2 requires untransformed counts. Use counts that are not log-transformed, or set diff_method = 'limma'."
    )
  }
  count_mat <- counts_dat |>
    counts_dat_to_matrix(feature_id_colname = feature_id_colname) |>
    as_deseq2_count_matrix()
  if (!identical(nrow(design), ncol(count_mat))) {
    stop("The number of samples in the counts does not match the design matrix")
  }
  rownames(design) <- colnames(count_mat)

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = data.frame(
      row.names = colnames(count_mat),
      sample_id = colnames(count_mat)
    ),
    design = ~1
  ) |>
    DESeq2::DESeq(full = design, quiet = TRUE, ...)

  contrast_names <- colnames(contrast_matrix)
  if (length(DESeq2::resultsNames(dds)) != nrow(contrast_matrix)) {
    stop("DESeq2 coefficients do not match the rows of the contrast matrix")
  }
  res_lst <- purrr::map(contrast_names, \(contrast) {
    result <- DESeq2::results(
      dds,
      contrast = unname(contrast_matrix[colnames(design), contrast])
    )
    return(result)
  })
  names(res_lst) <- contrast_names

  get_stat_mat <- function(res_colname, suffix) {
    mat <- res_lst |>
      purrr::map(\(res) res[[res_colname]]) |>
      do.call(what = cbind)
    rownames(mat) <- rownames(count_mat)
    colnames(mat) <- paste(contrast_names, suffix, sep = "_")
    return(mat)
  }
  logFC <- get_stat_mat("log2FoldChange", "logFC")
  FC <- 2^logFC
  FC <- ifelse(FC < 1, -1 / FC, FC)
  colnames(FC) <- paste(contrast_names, "FC", sep = "_")

  expr_mat <- log2(DESeq2::counts(dds, normalized = TRUE) + 1)
  return(list(
    stats = list(
      FC,
      logFC,
      get_stat_mat("lfcSE", "lfcSE"),
      get_stat_mat("stat", "stat"),
      get_stat_mat("pvalue", "pval"),
      get_stat_mat("padj", "adjpval")
    ),
    expr = expr_mat
  ))
}

#' Validate and convert a counts matrix for DESeq2
#'
#' DESeq2 requires untransformed, non-negative integer counts. Non-integer counts (e.g. RSEM expected counts) are
#' rounded.
#'
#' @param count_mat numeric matrix of counts with features in rows and samples in columns
#'
#' @returns integer matrix
#' @keywords internal
as_deseq2_count_matrix <- function(count_mat) {
  if (anyNA(count_mat)) {
    stop("DESeq2 does not allow missing values in counts")
  }
  if (any(count_mat < 0)) {
    stop(
      "DESeq2 requires untransformed, non-negative counts. Did you provide normalized or log-transformed counts?"
    )
  }
  if (any(count_mat != round(count_mat))) {
    message("  Rounding non-integer counts to integers for DESeq2")
  }
  count_mat <- round(count_mat)
  storage.mode(count_mat) <- "integer"
  return(count_mat)
}

#' Normalize counts with DESeq2 size factors
#'
#' Scales counts by DESeq2 median-of-ratios size factors and log2-transforms them with a pseudocount of 1.
#'
#' @param count_mat matrix of untransformed counts with features in rows and samples in columns
#'
#' @returns matrix of `log2(normalized counts + 1)`
#' @keywords internal
calc_deseq2_log_norm_counts <- function(count_mat) {
  count_mat <- as_deseq2_count_matrix(count_mat)
  size_factors <- DESeq2::estimateSizeFactorsForMatrix(count_mat)
  norm_mat <- log2(sweep(count_mat, 2, size_factors, "/") + 1)
  return(norm_mat)
}

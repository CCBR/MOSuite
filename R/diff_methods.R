diff_methods_available <- c("limma", "deseq2")

#' Validate the differential analysis method
#'
#' @param diff_method method for differential analysis. One of `"limma"` or `"deseq2"`.
#'
#' @returns lowercase method name
#' @keywords internal
match_diff_method <- function(diff_method = "limma") {
  diff_method <- diff_method |>
    unlist() |>
    tolower()
  if (length(diff_method) != 1 || !(diff_method %in% diff_methods_available)) {
    stop(glue::glue(
      "diff_method must be one of: {toString(diff_methods_available)}. ",
      "Got: {toString(diff_method)}"
    ))
  }
  return(diff_method)
}

#' Store differential results for a method
#'
#' Store results under the method name in `moo@analyses`. Backfill older limma
#' results and mirror them to the top-level entries during the API transition.
#'
#' @param moo multiOmicDataSet object
#' @param results differential results from [diff_counts()] or [filter_diff()]
#' @inheritParams match_diff_method
#' @param filtered whether the results are from [filter_diff()]
#'
#' @returns `multiOmicDataSet` with updated analyses
#' @keywords internal
store_diff_results <- function(moo, results, diff_method, filtered = FALSE) {
  analyses <- moo@analyses
  result_name <- if (filtered) "diff_filt" else "diff"
  analyses[[diff_method]][[result_name]] <- results
  for (name in c("diff", "diff_filt")) {
    limma_result <- analyses[["limma"]][[name]] %||% analyses[[name]]
    if (!is.null(limma_result)) {
      analyses[["limma"]][[name]] <- limma_result
      analyses[[name]] <- limma_result
    }
  }
  moo@analyses <- analyses
  return(moo)
}

#' Get differential results for a method from a multiOmicDataSet
#'
#' @inheritParams store_diff_results
#' @param required whether to error if results are missing
#'
#' @returns named list of differential results data frames, one per contrast, or `NULL` if absent and not required
#' @keywords internal
get_diff_results <- function(moo, diff_method = "limma", required = TRUE) {
  diff_method <- match_diff_method(diff_method)
  diff_res <- moo@analyses[[diff_method]][["diff"]]
  if (is.null(diff_res) && diff_method == "limma") {
    diff_res <- moo@analyses[["diff"]]
  }
  if (is.null(diff_res) && required) {
    stop(glue::glue(
      "moo@analyses${diff_method}$diff not found. ",
      "Hint: run diff_counts(diff_method = '{diff_method}') first."
    ))
  }
  return(diff_res)
}


#' Combine differential results from multiple methods
#'
#' Collect the estimates shared by all differential methods (e.g. limma and DESeq2) from a `multiOmicDataSet` into a
#' single table so results can be compared across methods. Run [diff_counts()] once per method on the same object
#' first.
#'
#' A `rank` column (`-log10(pval) * sign(logFC)`) is computed for each method and contrast, suitable as a pre-ranked
#' input for gene set enrichment analysis.
#'
#' @param moo multiOmicDataSet containing results from [diff_counts()]
#' @param diff_methods Differential methods to combine (e.g. `c("limma", "deseq2")`). Default: `NULL` uses all methods
#'   with results in `moo@analyses`.
#' @param contrasts Contrasts to include. Default: `NULL` includes all contrasts.
#' @param estimates Columns to include from each method's results. Must be present in all methods' results. Default:
#'   `c("FC", "logFC", "pval", "adjpval", "rank")`.
#' @param format `"long"` (default) for one row per feature, contrast, and method with a `diff_method` column, or
#'   `"wide"` for one row per feature and contrast with columns named `{estimate}_{diff_method}`.
#' @param feature_id_colname Name of the feature ID column in the output. Default: `NULL` uses the first column of the
#'   first method's results.
#'
#' @returns data frame with a feature ID column, a `contrast` column, and the requested `estimates`
#' @export
#' @family moo methods
#'
#' @examples
#' \donttest{
#' moo <- multiOmicDataSet(
#'   sample_metadata = as.data.frame(nidap_sample_metadata),
#'   anno_dat = data.frame(),
#'   counts_lst = list(
#'     "raw" = as.data.frame(nidap_raw_counts),
#'     "filt" = as.data.frame(nidap_filtered_counts)
#'   )
#' )
#' for (method in c("limma", "deseq2")) {
#'   moo <- moo |>
#'     diff_counts(
#'       sample_id_colname = "Sample",
#'       feature_id_colname = "Gene",
#'       covariates_colnames = "Group",
#'       contrast_colname = "Group",
#'       contrasts = c("B-A", "C-A"),
#'       diff_method = method
#'     )
#' }
#' combine_diff_results(moo) |> head()
#' combine_diff_results(moo, format = "wide") |> head()
#' }
combine_diff_results <- function(
  moo,
  diff_methods = NULL,
  contrasts = NULL,
  estimates = c("FC", "logFC", "pval", "adjpval", "rank"),
  format = "long",
  feature_id_colname = NULL
) {
  contrast <- diff_method <- NULL
  if (!(format %in% c("long", "wide"))) {
    stop(glue::glue("format must be 'long' or 'wide', not '{format}'"))
  }
  diff_methods <- unlist(diff_methods)
  if (is.null(diff_methods)) {
    diff_methods <- purrr::keep(diff_methods_available, \(method) {
      return(!is.null(get_diff_results(moo, method, required = FALSE)))
    })
    if (length(diff_methods) == 0) {
      stop("No differential results found. Hint: run diff_counts() first.")
    }
  }
  diff_methods <- purrr::map_chr(diff_methods, match_diff_method)
  estimates <- unlist(estimates)
  if (is.null(feature_id_colname)) {
    feature_id_colname <- colnames(get_diff_results(moo, diff_methods[1])[[1]])[
      1
    ]
  }

  long_dat <- purrr::map(diff_methods, \(method) {
    diff_lst <- get_diff_results(moo, method)
    if (!is.null(contrasts)) {
      missing_contrasts <- setdiff(unlist(contrasts), names(diff_lst))
      if (length(missing_contrasts) > 0) {
        stop(glue::glue(
          "Contrast(s) not found in {method} results: {toString(missing_contrasts)}"
        ))
      }
      diff_lst <- diff_lst[unlist(contrasts)]
    }
    method_dat <- purrr::imap(diff_lst, \(dat, contrast_name) {
      dat <- as.data.frame(dat)
      colnames(dat)[1] <- feature_id_colname
      dat$rank <- -log10(dat$pval) * sign(dat$logFC)
      missing_estimates <- setdiff(estimates, colnames(dat))
      if (length(missing_estimates) > 0) {
        stop(glue::glue(
          "Estimate(s) not found in {method} results for contrast {contrast_name}: ",
          "{toString(missing_estimates)}"
        ))
      }
      result <- dat |>
        dplyr::select(tidyselect::all_of(c(feature_id_colname, estimates))) |>
        dplyr::mutate(contrast = contrast_name, diff_method = method)
      return(result)
    }) |>
      dplyr::bind_rows()
    return(method_dat)
  }) |>
    dplyr::bind_rows() |>
    dplyr::relocate(
      tidyselect::all_of(feature_id_colname),
      contrast,
      diff_method
    )

  if (format == "wide") {
    id_cols <- c(feature_id_colname, "contrast", "diff_method")
    if (anyDuplicated(long_dat[, id_cols]) > 0) {
      stop(glue::glue(
        "Feature IDs in {feature_id_colname} are not unique within each contrast, so results cannot be pivoted wide. ",
        "Use format = 'long' instead."
      ))
    }
    combined_dat <- long_dat |>
      tidyr::pivot_wider(
        id_cols = tidyselect::all_of(c(feature_id_colname, "contrast")),
        names_from = diff_method,
        values_from = tidyselect::all_of(estimates),
        names_glue = "{.value}_{diff_method}"
      ) |>
      as.data.frame()
  } else {
    combined_dat <- long_dat |> as.data.frame()
  }
  return(combined_dat)
}

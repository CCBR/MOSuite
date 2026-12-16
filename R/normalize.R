#' Normalize counts
#'
#' @inheritParams filter_counts
#' @inheritParams option_params
#'
#' @param norm_type normalization type. Options: `"voom"` (default) uses `limma::voom` to compute normalized log2-CPM;
#'   `"deseq2"` scales counts by DESeq2 median-of-ratios size factors and returns `log2(normalized counts + 1)`.
#' @param input_in_log_counts set this to `TRUE` if counts are already log2-transformed
#' @param voom_normalization_method Normalization method to be applied to the logCPM values when using `limma::voom`.
#'   Only used when `norm_type` is `"voom"`.
#'
#' @return `multiOmicDataSet` with normalized counts in `moo@counts$norm[[norm_type]]`, so multiple normalization
#'   types can coexist (e.g. `moo@counts$norm$voom` and `moo@counts$norm$deseq2`)
#' @export
#'
#' @examples
#' moo <- multiOmicDataSet(
#'   sample_metadata = as.data.frame(nidap_sample_metadata),
#'   anno_dat = data.frame(),
#'   counts_lst = list(
#'     "raw" = as.data.frame(nidap_raw_counts),
#'     "clean" = as.data.frame(nidap_clean_raw_counts),
#'     "filt" = as.data.frame(nidap_filtered_counts)
#'   )
#' ) |>
#'   normalize_counts(
#'     group_colname = "Group",
#'     label_colname = "Label"
#'   )
#' head(moo@counts[["norm"]][["voom"]])
#' @family moo methods
#' @family main analysis
normalize_counts <- function(
  moo,
  count_type = "filt",
  norm_type = "voom",
  feature_id_colname = NULL,
  samples_to_include = NULL,
  sample_id_colname = NULL,
  group_colname = "Group",
  label_colname = "Label",
  input_in_log_counts = FALSE,
  voom_normalization_method = "quantile",
  samples_to_rename = c(""),
  add_label_to_pca = TRUE,
  principal_component_on_x_axis = 1,
  principal_component_on_y_axis = 2,
  legend_position_for_pca = "top",
  label_offset_x_ = 2,
  label_offset_y_ = 2,
  label_font_size = 3,
  point_size_for_pca = 5,
  color_histogram_by_group = TRUE,
  set_min_max_for_x_axis_for_histogram = FALSE,
  minimum_for_x_axis_for_histogram = -1,
  maximum_for_x_axis_for_histogram = 1,
  legend_font_size_for_histogram = NULL,
  legend_position_for_histogram = "top",
  number_of_histogram_legend_columns = 6,
  plot_corr_matrix_heatmap = TRUE,
  colors_for_plots = NULL,
  print_plots = options::opt("print_plots"),
  save_plots = options::opt("save_plots"),
  interactive_plots = FALSE,
  plots_subdir = "norm"
) {
  if (!(norm_type %in% c("voom", "deseq2"))) {
    stop(glue::glue("norm_type must be 'voom' or 'deseq2', not '{norm_type}'"))
  }
  counts_dat <- moo@counts[[count_type]] |> as.data.frame()
  sample_metadata <- moo@sample_meta |> as.data.frame()
  plots_subdir <- file.path(plots_subdir, norm_type)
  if (is.null(sample_id_colname)) {
    sample_id_colname <- colnames(sample_metadata)[1]
  }
  if (is.null(feature_id_colname)) {
    feature_id_colname <- colnames(counts_dat)[1]
  }
  if (is.null(samples_to_include)) {
    samples_to_include <- sample_metadata |> dplyr::pull(sample_id_colname)
  }
  pca_label_colname <- if (isTRUE(add_label_to_pca)) label_colname else NULL
  if (is.null(label_colname)) {
    label_colname <- sample_id_colname
  }
  message(glue::glue("* normalizing {count_type} counts"))
  df.filt <- counts_dat |>
    dplyr::select(tidyselect::all_of(samples_to_include))

  ## --------------- ##
  ## Main Code Block ##
  ## --------------- ##
  gene_names <- NULL
  gene_names$feature_id <- counts_dat |> dplyr::pull(feature_id_colname)

  ### PH: START Limma Normalization
  ##############################
  #### Limma Normalization
  ##############################

  # If input is in log space, linearize
  if (input_in_log_counts == TRUE) {
    df.filt <- 2^df.filt
  }
  if (norm_type == "deseq2") {
    norm_mat <- df.filt |>
      as.matrix() |>
      calc_deseq2_log_norm_counts()
    rownames(norm_mat) <- gene_names$feature_id
  } else {
    x <- edgeR::DGEList(counts = df.filt, genes = gene_names)
    v <- limma::voom(x, normalize = voom_normalization_method)
    rownames(v$E) <- v$genes$feature_id
    norm_mat <- v$E
  }
  df.voom <- as.data.frame(norm_mat) |>
    tibble::rownames_to_column(feature_id_colname)
  message(paste0("Total number of features included: ", nrow(df.voom)))
  ### PH: END Limma Normalization
  if (isTRUE(print_plots) || isTRUE(save_plots)) {
    default_group_colors <- get_moo_default_colors(
      moo = moo,
      colname = group_colname
    )
    default_label_colors <- get_moo_default_colors(
      moo = moo,
      colname = label_colname
    )
    colors_for_plots <- colors_for_plots %||% default_group_colors

    if (isTRUE(color_histogram_by_group)) {
      colors_for_histogram <- colors_for_plots
    } else {
      colors_for_histogram <- default_label_colors
    }
    pca_plot <- plot_pca(
      df.voom,
      sample_metadata = sample_metadata,
      sample_id_colname = sample_id_colname,
      samples_to_rename = samples_to_rename,
      group_colname = group_colname,
      label_colname = pca_label_colname,
      color_values = colors_for_plots,
      principal_components = c(
        principal_component_on_x_axis,
        principal_component_on_y_axis
      ),
      legend_position = legend_position_for_pca,
      point_size = point_size_for_pca,
      label_font_size = label_font_size,
      label_offset_y_ = label_offset_y_,
      label_offset_x_ = label_offset_x_,
      log_transform = FALSE,
      print_plots = FALSE,
      save_plots = FALSE
    ) +
      ggplot2::labs(caption = "normalized counts")
    hist_plot <- plot_histogram(
      df.voom,
      sample_metadata = sample_metadata,
      sample_id_colname = sample_id_colname,
      feature_id_colname = feature_id_colname,
      group_colname = group_colname,
      label_colname = label_colname,
      color_values = colors_for_histogram,
      color_by_group = color_histogram_by_group,
      x_axis_label = "Normalized Counts",
      set_min_max_for_x_axis = set_min_max_for_x_axis_for_histogram,
      minimum_for_x_axis = minimum_for_x_axis_for_histogram,
      maximum_for_x_axis = maximum_for_x_axis_for_histogram,
      legend_position = legend_position_for_histogram,
      legend_font_size = legend_font_size_for_histogram,
      number_of_legend_columns = number_of_histogram_legend_columns,
      interactive_plots = interactive_plots
    )
    if (!isTRUE(interactive_plots)) {
      hist_plot <- hist_plot + ggplot2::labs(caption = "normalized counts")
    }
    if (isTRUE(plot_corr_matrix_heatmap)) {
      corHM_plot <- plot_corr_heatmap(
        df.voom,
        sample_metadata = sample_metadata,
        sample_id_colname = sample_id_colname,
        feature_id_colname = feature_id_colname,
        group_colname = group_colname,
        label_colname = label_colname,
        color_values = colors_for_plots
      )
      print_or_save_plot(
        corHM_plot,
        filename = file.path(plots_subdir, "corr_heatmap.png"),
        print_plots = print_plots,
        save_plots = save_plots,
        caption = "normalized counts"
      )
    }
    plot_ext <- "png"
    if (isTRUE(interactive_plots)) {
      pca_plot <- pca_plot |> plotly::ggplotly(tooltip = "text")
      plot_ext <- "html"
    }
    if (identical(plot_ext, "png")) {
      print_or_save_plot(
        pca_plot,
        filename = file.path(plots_subdir, glue::glue("pca.{plot_ext}")),
        print_plots = print_plots,
        save_plots = save_plots,
        width = 7,
        height = 7,
        units = "in"
      )
    } else {
      print_or_save_plot(
        pca_plot,
        filename = file.path(plots_subdir, glue::glue("pca.{plot_ext}")),
        print_plots = print_plots,
        save_plots = save_plots
      )
    }
    print_or_save_plot(
      hist_plot,
      filename = file.path(plots_subdir, glue::glue("histogram.{plot_ext}")),
      print_plots = print_plots,
      save_plots = save_plots
    )
  }

  message(paste(
    "Sample columns:",
    paste(colnames(df.voom)[!colnames(df.voom) %in% feature_id_colname]),
    collapse = ", "
  ))

  if (isFALSE("norm" %in% names(moo@counts))) {
    moo@counts[["norm"]] <- list()
  }
  moo@counts[["norm"]][[norm_type]] <- df.voom
  return(moo)
}

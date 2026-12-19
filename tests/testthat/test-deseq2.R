set.seed(20231228)
moo <- create_multiOmicDataSet_from_files(
  sample_meta_filepath = system.file(
    "extdata",
    "sample_metadata.tsv.gz",
    package = "MOSuite"
  ),
  feature_counts_filepath = system.file(
    "extdata",
    "RSEM.genes.expected_count.all_samples.txt.gz",
    package = "MOSuite"
  )
) |>
  suppressMessages()
moo@sample_meta <- moo@sample_meta |>
  dplyr::mutate(
    condition = factor(condition, levels = c("wildtype", "knockout"))
  )

test_that("run_deseq2 works", {
  expect_error(
    run_deseq2(moo, design = ~condition),
    "moo must contain filtered counts"
  )

  min_count <- 10
  genes_above_threshold <- moo@counts$raw |>
    tidyr::pivot_longer(
      !tidyselect::any_of(c("gene_id", "GeneName")),
      names_to = "sample_id",
      values_to = "count"
    ) |>
    dplyr::group_by(gene_id) |>
    dplyr::summarize(count_sum = sum(count)) |>
    dplyr::filter(count_sum >= min_count) |>
    dplyr::pull(gene_id)
  moo@counts$filt <- moo@counts$raw |>
    dplyr::filter(gene_id %in% (genes_above_threshold))
  moo <- moo |>
    run_deseq2(
      moo,
      design = ~condition,
      fitType = "local",
      feature_id_colname = "gene_id"
    ) |>
    suppressMessages()
  dds <- moo@analyses$deseq2_ds

  # check colData
  expect_equal(
    dds@colData |> as.data.frame(),
    structure(
      list(
        sample_id = c("KO_S3", "KO_S4", "WT_S1", "WT_S2"),
        condition = structure(
          c(2L, 2L, 1L, 1L),
          levels = c("wildtype", "knockout"),
          class = "factor"
        ),
        sizeFactor = c(
          0.739974960000608,
          0.717118872451827,
          1.34164078649987,
          1.69303431346171
        )
      ),
      class = "data.frame",
      row.names = c("KO_S3", "KO_S4", "WT_S1", "WT_S2")
    )
  )

  # check some of the counts
  expect_equal(
    dds@assays@data@listData |>
      as.data.frame() |>
      dplyr::filter(counts.KO_S3 > 15),
    structure(
      list(
        counts.KO_S3 = c(25L, 16L, 19L),
        counts.KO_S4 = c(22L, 10L, 26L),
        counts.WT_S1 = c(74L, 0L, 10L),
        counts.WT_S2 = c(104L, 0L, 8L),
        mu.1 = c(23.8682703018296, 13.1709993621292, 22.8847421174049),
        mu.2 = c(23.131035523431, 12.7641781441173, 22.1778862132993),
        mu.3 = c(78.660598086526, 0.163744933328453, 8.02129153499216),
        mu.4 = c(99.2628526338571, 0.20663190443383, 10.1221742389411),
        H.1 = c(0.507689382133648, 0.502052019764842, 0.503779946658291),
        H.2 = c(0.492310572696009, 0.497947673454118, 0.496219957488281),
        H.3 = c(0.446124908477968, 0.499997692127505, 0.459429993613616),
        H.4 = c(0.553875066333655, 0.499997692127505, 0.540569676700414),
        cooks.1 = c(0.0157542703049353, 0.0289351707384892, 0.0400561954057841),
        cooks.2 = c(0.0151418002975461, 0.0286548510838955, 0.0393806789741918),
        cooks.3 = c(0.0212216674791077, 0.130797161405866, 0.058560061396526),
        cooks.4 = c(0.026938300726748, 0.156792088506772, 0.0711568961752663)
      ),
      class = "data.frame",
      row.names = c(
        "ENSG00000185658.13",
        "ENSG00000233922.2",
        "ENSG00000157601.14"
      )
    )
  )
})

moo_nidap_subset <- multiOmicDataSet(
  sample_metadata = as.data.frame(nidap_sample_metadata),
  anno_dat = data.frame(),
  counts_lst = list(
    "raw" = as.data.frame(nidap_raw_counts),
    "filt" = as.data.frame(nidap_filtered_counts)[1:500, ]
  )
)
nidap_diff_args <- list(
  sample_id_colname = "Sample",
  feature_id_colname = "Gene",
  covariates_colnames = c("Group", "Batch"),
  contrast_colname = "Group",
  contrasts = c("B-A", "C-A")
)
run_nidap_diff <- function(moo, ...) {
  return(do.call(diff_counts, c(list(moo), nidap_diff_args, list(...))))
}

test_that("diff_counts stores limma and DESeq2 side by side, including older results", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  moo_limma <- run_nidap_diff(moo_nidap_subset) |> suppressMessages()
  expect_identical(moo_limma@analyses$diff, moo_limma@analyses$limma$diff)

  legacy_moo <- moo_limma
  legacy_moo@analyses$limma <- NULL
  moo_both <- legacy_moo |>
    run_nidap_diff(diff_method = "deseq2") |>
    suppressMessages()

  expect_identical(moo_both@analyses$limma$diff, moo_limma@analyses$limma$diff)
  expect_identical(moo_both@analyses$diff, moo_both@analyses$limma$diff)
  expect_named(moo_both@analyses$deseq2$diff, c("B-A", "C-A"))
  expect_named(
    moo_both@analyses$deseq2$diff[["B-A"]],
    c("Gene", "FC", "logFC", "lfcSE", "stat", "pval", "adjpval")
  )
  expect_identical(
    moo_both@analyses$deseq2$diff[["B-A"]]$Gene,
    moo_both@analyses$limma$diff[["B-A"]]$Gene
  )
})

test_that("diff_counts DESeq2 results match DESeq2 run directly", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  moo <- run_nidap_diff(moo_nidap_subset, diff_method = "deseq2") |>
    suppressMessages()
  expect_false("diff" %in% names(moo@analyses))

  sample_meta <- as.data.frame(nidap_sample_metadata) |>
    dplyr::mutate(Batch = factor(Batch), Group = factor(Group))
  rownames(sample_meta) <- sample_meta$Sample
  count_mat <- moo_nidap_subset@counts$filt |>
    counts_dat_to_matrix(feature_id_colname = "Gene")
  dds <- DESeq2::DESeqDataSetFromMatrix(
    count_mat[, sample_meta$Sample],
    colData = sample_meta,
    design = ~ Group + Batch
  ) |>
    DESeq2::DESeq(quiet = TRUE)
  expected <- DESeq2::results(dds, contrast = c("Group", "B", "A"))

  actual <- moo@analyses$deseq2$diff[["B-A"]]
  # same model with a different parameterization, so allow for convergence differences
  expect_equal(
    actual$logFC,
    unname(expected$log2FoldChange),
    tolerance = 1e-4
  )
  expect_equal(actual$pval, unname(expected$pvalue), tolerance = 1e-4)
  expect_equal(actual$adjpval, unname(expected$padj), tolerance = 1e-4)
})

test_that("diff_counts DESeq2 validates inputs", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  expect_error(
    run_nidap_diff(moo_nidap_subset, diff_method = "edger"),
    "diff_method must be one of"
  )
  expect_error(
    run_nidap_diff(
      moo_nidap_subset,
      diff_method = "deseq2",
      input_in_log_counts = TRUE
    ) |>
      suppressMessages(),
    "DESeq2 requires untransformed counts"
  )
  expect_error(
    run_nidap_diff(moo_nidap_subset, fitType = "local") |> suppressMessages(),
    "Unused argument\\(s\\): fitType"
  )
  moo_neg <- moo_nidap_subset
  moo_neg@counts$filt[1, 2] <- -1
  expect_error(
    run_nidap_diff(moo_neg, diff_method = "deseq2") |> suppressMessages(),
    "non-negative counts"
  )
})

test_that("DESeq2 rejects missing counts and rounds fractional counts", {
  expect_error(as_deseq2_count_matrix(matrix(NA_real_)), "missing values")
  expect_message(
    counts <- as_deseq2_count_matrix(matrix(c(1.2, 2.8))),
    "Rounding non-integer counts"
  )
  expect_identical(counts, matrix(c(1L, 3L)))
})

test_that("DESeq2 checks sample and coefficient dimensions", {
  counts <- moo_nidap_subset@counts$filt
  design <- matrix(
    1,
    nrow = ncol(counts) - 1,
    dimnames = list(NULL, "Intercept")
  )
  contrast <- matrix(c(1, -1), dimnames = list(c("A", "B"), "A-B"))
  expect_error(
    diff_counts_deseq2(
      counts,
      "Gene",
      design[-1, , drop = FALSE],
      contrast,
      FALSE
    ),
    "number of samples in the counts does not match the design matrix"
  )
  expect_error(
    diff_counts_deseq2(counts, "Gene", design, contrast, FALSE),
    "coefficients do not match the rows of the contrast matrix"
  )
})

test_that("downstream functions select results by diff_method", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  moo <- moo_nidap_subset |>
    run_nidap_diff() |>
    run_nidap_diff(diff_method = "deseq2") |>
    suppressMessages()
  # missing adjusted p-values must not be selected as significant
  moo@analyses$deseq2$diff[["B-A"]]$adjpval[1:5] <- NA
  moo_limma_filtered <- moo |>
    filter_diff(significance_column = "pval", change_cutoff = 0) |>
    suppressMessages()
  moo <- moo_limma_filtered |>
    filter_diff(diff_method = "deseq2", change_cutoff = 0) |>
    suppressMessages()
  expect_identical(moo@analyses$limma, moo_limma_filtered@analyses$limma)
  expect_identical(moo@analyses$diff_filt, moo@analyses$limma$diff_filt)
  expect_true("B-A_tstat" %in% colnames(moo@analyses$limma$diff_filt))
  deseq2_filt <- moo@analyses$deseq2$diff_filt
  expect_true("B-A_logFC" %in% colnames(deseq2_filt))
  expect_false(any(
    moo@analyses$deseq2$diff[["B-A"]]$Gene[1:5] %in%
      deseq2_filt$Gene[
        is.na(deseq2_filt$`C-A_adjpval`) | deseq2_filt$`C-A_adjpval` >= 0.05
      ]
  ))

  # avoid consuming once-per-session EnhancedVolcano deprecation warnings that other snapshot tests expect
  withr::local_options(lifecycle_verbosity = "quiet")
  volc <- plot_volcano_summary(moo, diff_method = "deseq2") |>
    suppressMessages()
  expect_true("stat" %in% colnames(volc))
  expect_false(anyNA(volc$Gene))
  expect_equal(
    plot_venn_diagram(moo, diff_method = "deseq2") |> suppressMessages(),
    plot_venn_diagram(volc) |> suppressMessages()
  )

  expect_error(
    moo_nidap_subset |> filter_diff(diff_method = "deseq2"),
    "moo@analyses$deseq2$diff not found",
    fixed = TRUE
  )
})

test_that("combine_diff_results compares methods in long and wide formats", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  moo <- moo_nidap_subset |>
    run_nidap_diff() |>
    run_nidap_diff(diff_method = "deseq2") |>
    suppressMessages()

  long_dat <- combine_diff_results(moo)
  expect_named(
    long_dat,
    c(
      "Gene",
      "contrast",
      "diff_method",
      "FC",
      "logFC",
      "pval",
      "adjpval",
      "rank"
    )
  )
  expect_equal(nrow(long_dat), 500 * 2 * 2)
  expect_setequal(long_dat$diff_method, c("limma", "deseq2"))

  wide_dat <- combine_diff_results(moo, contrasts = "B-A", format = "wide")
  expect_equal(nrow(wide_dat), 500)
  expect_true(all(
    c("logFC_limma", "logFC_deseq2", "rank_limma", "rank_deseq2") %in%
      colnames(wide_dat)
  ))
  expect_equal(
    wide_dat$logFC_deseq2,
    moo@analyses$deseq2$diff[["B-A"]]$logFC
  )

  expect_error(
    combine_diff_results(moo, estimates = "tstat"),
    "Estimate\\(s\\) not found in deseq2"
  )

  legacy_moo <- moo
  legacy_moo@analyses$limma <- NULL
  expect_identical(combine_diff_results(legacy_moo), long_dat)

  moo@analyses$diff[["B-A"]]$logFC <- 0
  expect_identical(combine_diff_results(moo), long_dat)
})

test_that("combine_diff_results validates selections and wide-format keys", {
  moo <- moo_nidap_subset
  expect_error(combine_diff_results(moo), "No differential results found")
  expect_error(combine_diff_results(moo, format = "other"), "format must be")

  moo@analyses$deseq2$diff <- list(
    "B-A" = data.frame(Gene = c("g1", "g1"), logFC = c(1, 2), pval = 0.01)
  )
  expect_error(
    combine_diff_results(moo, contrasts = "C-A"),
    "not found in deseq2 results: C-A"
  )
  expect_error(
    combine_diff_results(moo, estimates = "logFC", format = "wide"),
    "Feature IDs in Gene are not unique"
  )
})

test_that("normalize_counts supports DESeq2 normalization alongside voom", {
  withr::local_options(moo_print_plots = FALSE, moo_save_plots = FALSE)
  moo <- moo_nidap_subset |>
    normalize_counts(norm_type = "voom") |>
    normalize_counts(norm_type = "deseq2") |>
    suppressMessages()
  expect_named(moo@counts$norm, c("voom", "deseq2"))

  count_mat <- moo_nidap_subset@counts$filt |>
    counts_dat_to_matrix(feature_id_colname = "Gene")
  size_factors <- DESeq2::estimateSizeFactorsForMatrix(round(count_mat))
  expect_equal(
    moo@counts$norm$deseq2 |>
      counts_dat_to_matrix(feature_id_colname = "Gene"),
    log2(sweep(round(count_mat), 2, size_factors, "/") + 1)
  )
  logged <- moo_nidap_subset
  logged@counts$filt[-1] <- log2(logged@counts$filt[-1])
  logged <- normalize_counts(
    logged,
    norm_type = "deseq2",
    input_in_log_counts = TRUE
  ) |>
    suppressMessages()
  expect_equal(logged@counts$norm$deseq2, moo@counts$norm$deseq2)

  expect_error(
    normalize_counts(moo_nidap_subset, norm_type = "tmm"),
    "norm_type must be"
  )
})

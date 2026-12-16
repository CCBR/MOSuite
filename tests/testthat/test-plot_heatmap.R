colors_vec <- c(
  "#5954d6",
  "#e1562c",
  "#b80058",
  "#00c6f8",
  "#d163e6",
  "#00a76c",
  "#ff9287",
  "#008cf9",
  "#006e00",
  "#796880",
  "#FFA500",
  "#878500"
)
test_that("correlation heatmap works", {
  p <- plot_corr_heatmap(
    nidap_filtered_counts |>
      dplyr::select(tidyselect::all_of(
        c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3")
      )) |>
      as.data.frame(),
    sample_metadata = as.data.frame(nidap_sample_metadata),
    sample_id_colname = "Sample",
    label_colname = "Label",
    group_colname = "Group",
    color_values = colors_vec
  )
  expect_s4_class(p, "Heatmap")
  expect_equal(
    p@matrix,
    structure(
      c(
        0,
        0.0349436686640265,
        0.0346707459478316,
        0.136436292332774,
        0.145504435322238,
        0.165715414451367,
        0.266892740192968,
        0.310669867608233,
        0.281044606820525,
        0.0349436686640265,
        0,
        0.026894587617103,
        0.139740412452416,
        0.144024768162842,
        0.156995761981556,
        0.256516858290949,
        0.289312631501573,
        0.275306551391499,
        0.0346707459478316,
        0.026894587617103,
        0,
        0.113462670330904,
        0.132707949438905,
        0.146137196349944,
        0.2518982836951,
        0.307893394909586,
        0.277982555134354,
        0.136436292332774,
        0.139740412452416,
        0.113462670330904,
        0,
        0.0467104077868874,
        0.0778256905442303,
        0.18935488124329,
        0.238494284141649,
        0.209007629325352,
        0.145504435322238,
        0.144024768162842,
        0.132707949438905,
        0.0467104077868874,
        0,
        0.0532124359450156,
        0.140242067145314,
        0.179723372754429,
        0.15251602311055,
        0.165715414451367,
        0.156995761981556,
        0.146137196349944,
        0.0778256905442303,
        0.0532124359450156,
        0,
        0.141067943113981,
        0.160160263560895,
        0.14605974755951,
        0.266892740192968,
        0.256516858290949,
        0.2518982836951,
        0.18935488124329,
        0.140242067145314,
        0.141067943113981,
        0,
        0.104501003317621,
        0.0500950924722408,
        0.310669867608233,
        0.289312631501573,
        0.307893394909586,
        0.238494284141649,
        0.179723372754429,
        0.160160263560895,
        0.104501003317621,
        0,
        0.0899444885709063,
        0.281044606820525,
        0.275306551391499,
        0.277982555134354,
        0.209007629325352,
        0.15251602311055,
        0.14605974755951,
        0.0500950924722408,
        0.0899444885709063,
        0
      ),
      dim = c(9L, 9L),
      dimnames = list(
        c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3"),
        c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3")
      )
    )
  )
})

test_that("correlation heatmap resolves annotation colors by first observed group order", {
  counts_dat <- nidap_filtered_counts[, c(
    "Gene",
    "B1",
    "B2",
    "B3",
    "A1",
    "A2",
    "A3",
    "C1",
    "C2",
    "C3"
  )]
  sample_metadata <- as.data.frame(nidap_sample_metadata)
  sample_metadata <- sample_metadata[
    match(colnames(counts_dat)[-1], sample_metadata$Sample),
  ]

  p <- plot_corr_heatmap(
    counts_dat,
    sample_metadata = sample_metadata,
    sample_id_colname = "Sample",
    feature_id_colname = "Gene",
    label_colname = "Label",
    group_colname = "Group",
    color_values = c("#5954d6", "#e1562c", "#b80058")
  )

  expect_equal(
    p@top_annotation@anno_list$Group@color_mapping@colors[c("B", "A", "C")],
    c(B = "#5954D6FF", A = "#E1562CFF", C = "#B80058FF")
  )
})

test_that("plot_corr_heatmap method dispatch works", {
  moo <- multiOmicDataSet(
    sample_metadata = as.data.frame(nidap_sample_metadata),
    anno_dat = data.frame(),
    counts_lst = list(
      "raw" = as.data.frame(nidap_raw_counts),
      "clean" = as.data.frame(nidap_clean_raw_counts),
      "filt" = as.data.frame(nidap_filtered_counts),
      "norm" = list("voom" = as.data.frame(nidap_norm_counts))
    )
  )
  expect_equal(
    plot_corr_heatmap(moo, "filt")@matrix,
    plot_corr_heatmap(
      as.data.frame(nidap_filtered_counts),
      sample_metadata = as.data.frame(nidap_sample_metadata),
      feature_id_colname = "Gene"
    )@matrix
  )
})

# TODO get heatmap working on tibbles also
# test_that("heatmap works", {
#   corHM <- plot_corr_heatmap(
#     counts_dat = nidap_filtered_counts |>
#       dplyr::select(tidyselect::all_of(c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3"))),
#     sample_metadata = nidap_sample_metadata,
#     sample_id_colname = "Sample",
#     label_colname = "Label",
#     group_column = "Group",
#     color_values = colors_vec
#   )
# })

test_that("expression heatmap applies a partial palette by group name", {
  p <- plot_expr_heatmap(
    as.data.frame(nidap_norm_counts),
    count_type = "norm",
    sample_metadata = as.data.frame(nidap_sample_metadata),
    feature_id_colname = "Gene",
    group_columns = "Group",
    color_values = c(B = "red"),
    print_plots = FALSE,
    save_plots = FALSE
  )

  colors <- p@top_annotation@anno_list$Group@color_mapping@colors
  expect_identical(colors[c("A", "B")], c(A = "#5954D6FF", B = "#FF0000FF"))
})

test_that("plot_expr_heatmap works", {
  moo <- multiOmicDataSet(
    sample_metadata = as.data.frame(nidap_sample_metadata),
    anno_dat = data.frame(),
    counts_lst = list(
      "raw" = as.data.frame(nidap_raw_counts),
      "clean" = as.data.frame(nidap_clean_raw_counts),
      "filt" = as.data.frame(nidap_filtered_counts),
      "norm" = list("voom" = as.data.frame(nidap_norm_counts))
    )
  )
  expect_message(
    {
      set.seed(20250226)
      p_moo <- plot_expr_heatmap(
        moo,
        count_type = "norm",
        sub_count_type = "voom",
        feature_id_colname = "Gene"
      )
    },
    "total number of genes in heatmap",
    fixed = FALSE
  )
  expect_equal(
    head(p_moo@matrix),
    structure(
      c(
        -0.469646298150098,
        -0.999122775178692,
        -1.63914985230916,
        -1.11065487632401,
        1.06508157716121,
        0.129357631742822,
        -1.6308124461643,
        -0.700059853143015,
        -1.5189464375787,
        -0.224167735591629,
        1.06508157716121,
        -1.56168918461362,
        -1.6308124461643,
        -1.89235880186714,
        -0.541702967261003,
        -2.0463972593436,
        1.06508157716121,
        -1.79694425364586,
        0.329750044812768,
        0.0301570520160167,
        0.167894484181845,
        -0.0423239634814564,
        -0.120254965774652,
        0.199342022111398,
        0.642860459417498,
        0.367952795408648,
        0.373030023826938,
        0.474515861027971,
        -0.0390725679377215,
        0.117730807477454,
        0.728033358831939,
        0.385380968911897,
        0.599797184786654,
        0.453174107982841,
        -0.104093868102577,
        0.461536877004385,
        0.623852071863989,
        0.835927627565177,
        0.888284230577201,
        0.725967683142828,
        -1.99037275585028,
        0.831065997888202,
        0.825036578059704,
        1.0208559858833,
        0.853098375022516,
        0.922704248230578,
        -0.758155232754779,
        0.657242141825761,
        0.581738677492799,
        0.951267000403811,
        0.817694958753715,
        0.847181934356472,
        -0.183295341063619,
        0.962357960209459
      ),
      dim = c(6L, 9L),
      dimnames = list(
        c("Il2rb", "Rora", "Tcrg-C1", "Pdcd1", "Dntt", "Eya2"),
        c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3")
      )
    )
  )

  expect_message(
    {
      set.seed(20250226)
      p_dat <- plot_expr_heatmap(
        as.data.frame(nidap_norm_counts),
        sample_metadata = as.data.frame(nidap_sample_metadata),
        feature_id_colname = "Gene"
      )
    },
    "total number of genes in heatmap",
    fixed = FALSE
  )

  expect_equal(p_moo@matrix, p_dat@matrix)
})

test_that("plot_expr_heatmap uses stored colors for all group_columns from moo@analyses$colors", {
  moo <- multiOmicDataSet(
    sample_metadata = as.data.frame(nidap_sample_metadata),
    anno_dat = data.frame(),
    counts_lst = list(
      "raw" = as.data.frame(nidap_raw_counts),
      "norm" = list("voom" = as.data.frame(nidap_norm_counts))
    )
  )
  custom_colors <- list(
    Group = c(A = "#AA0000", B = "#00AA00", C = "#0000AA"),
    Replicate = c("1" = "#111111", "2" = "#222222", "3" = "#333333"),
    Batch = c("1" = "#AAAAAA", "2" = "#BBBBBB")
  )
  moo@analyses$colors <- custom_colors

  expect_message(
    p <- plot_expr_heatmap(
      moo,
      count_type = "norm",
      sub_count_type = "voom",
      feature_id_colname = "Gene",
      group_columns = c("Group", "Replicate", "Batch")
    ),
    "total number of genes in heatmap",
    fixed = FALSE
  )

  expect_equal(
    p@top_annotation@anno_list$Group@color_mapping@colors,
    c(A = "#AA0000FF", B = "#00AA00FF", C = "#0000AAFF")
  )
  expect_equal(
    p@top_annotation@anno_list$Replicate@color_mapping@colors,
    c("1" = "#111111FF", "2" = "#222222FF", "3" = "#333333FF")
  )
  expect_equal(
    p@top_annotation@anno_list$Batch@color_mapping@colors,
    c("1" = "#AAAAAAFF", "2" = "#BBBBBBFF")
  )
})

test_that("plot_expr_heatmap resolves annotation colors by first observed group order", {
  counts_dat <- nidap_norm_counts[, c(
    "Gene",
    "B1",
    "B2",
    "B3",
    "A1",
    "A2",
    "A3",
    "C1",
    "C2",
    "C3"
  )]
  sample_metadata <- as.data.frame(nidap_sample_metadata)
  sample_metadata <- sample_metadata[
    match(colnames(counts_dat)[-1], sample_metadata$Sample),
  ]

  expect_message(
    p <- plot_expr_heatmap(
      as.data.frame(counts_dat),
      sample_metadata = sample_metadata,
      feature_id_colname = "Gene",
      samples_to_include = colnames(counts_dat)[-1],
      group_columns = "Group",
      group_colors = c("#5954d6", "#e1562c", "#b80058")
    ),
    "total number of genes in heatmap",
    fixed = FALSE
  )

  expect_equal(
    p@top_annotation@anno_list$Group@color_mapping@colors[c("B", "A", "C")],
    c(B = "#5954D6FF", A = "#E1562CFF", C = "#B80058FF")
  )
})

test_that("plot_expr_heatmap uses selected gene distance metric", {
  counts_dat <- data.frame(
    Gene = paste0("g", 1:8),
    s1 = c(
      -0.6264538,
      0.1836433,
      -0.8356286,
      1.5952808,
      0.3295078,
      -0.8204684,
      0.4874291,
      0.7383247
    ),
    s2 = c(
      0.57578135,
      -0.30538839,
      1.51178117,
      0.38984324,
      -0.62124058,
      -2.21469989,
      1.12493092,
      -0.04493361
    ),
    s3 = c(
      -0.01619026,
      0.94383621,
      0.82122120,
      0.59390132,
      0.91897737,
      0.78213630,
      0.07456498,
      -1.98935170
    ),
    s4 = c(
      0.61982575,
      -0.05612874,
      -0.15579551,
      -1.47075238,
      -0.47815006,
      0.41794156,
      1.35867955,
      -0.10278773
    ),
    s5 = c(
      0.38767161,
      -0.05380504,
      -1.37705956,
      -0.41499456,
      -0.39428995,
      -0.05931340,
      1.10002537,
      0.76317575
    ),
    check.names = FALSE
  )
  sample_metadata <- data.frame(
    Sample = paste0("s", 1:5),
    Group = c("A", "A", "B", "B", "C")
  )

  common_args <- list(
    moo_counts = counts_dat,
    sample_metadata = sample_metadata,
    sample_id_colname = "Sample",
    feature_id_colname = "Gene",
    include_all_genes = TRUE,
    filter_top_genes_by_variance = FALSE,
    center_and_rescale_expression = FALSE,
    cluster_genes = TRUE,
    gene_clustering_method = "complete",
    cluster_samples = FALSE,
    arrange_sample_columns = TRUE,
    group_columns = "Group",
    print_plots = FALSE,
    save_plots = FALSE
  )

  expect_message(
    p_euclidean <- do.call(
      plot_expr_heatmap,
      c(common_args, list(gene_distance_metric = "euclidean"))
    ),
    "total number of genes in heatmap"
  )
  expect_message(
    p_correlation <- do.call(
      plot_expr_heatmap,
      c(common_args, list(gene_distance_metric = "correlation"))
    ),
    "total number of genes in heatmap"
  )

  expect_equal(
    p_euclidean@row_dend_param$obj$order,
    c(2, 5, 4, 3, 1, 7, 8, 6)
  )
  expect_equal(
    p_correlation@row_dend_param$obj$order,
    c(2, 5, 6, 3, 4, 1, 7, 8)
  )
})

test_that("plot_expr_heatmap uses selected sample clustering method", {
  counts_dat <- data.frame(
    Gene = paste0("g", 1:8),
    s1 = c(
      -0.89691455,
      0.18484918,
      1.58784533,
      -1.13037567,
      -0.08025176,
      0.13242028,
      0.70795473,
      -0.23969802
    ),
    s2 = c(
      1.9844739,
      -0.1387870,
      0.4176508,
      0.9817528,
      -0.3926954,
      -1.0396690,
      1.7822290,
      -2.3110691
    ),
    s3 = c(
      0.87860458,
      0.03580672,
      1.01282869,
      0.43226515,
      2.09081921,
      -1.19992582,
      1.58963820,
      1.95465164
    ),
    s4 = c(
      0.004937777,
      -2.451706388,
      0.477237303,
      -0.596558169,
      0.792203270,
      0.289636710,
      0.738938604,
      0.318960401
    ),
    s5 = c(
      1.0761644,
      -0.2841577,
      -0.7766753,
      -0.5956605,
      -1.7259798,
      -0.9025845,
      -0.5590619,
      -0.2465126
    ),
    s6 = c(
      -0.38358623,
      -1.95910318,
      -0.84170506,
      1.90354747,
      0.62249393,
      1.99092044,
      -0.30548372,
      -0.09084424
    ),
    check.names = FALSE
  )
  sample_metadata <- data.frame(
    Sample = paste0("s", 1:6),
    Group = c("A", "A", "B", "B", "C", "C")
  )

  common_args <- list(
    moo_counts = counts_dat,
    sample_metadata = sample_metadata,
    sample_id_colname = "Sample",
    feature_id_colname = "Gene",
    include_all_genes = TRUE,
    filter_top_genes_by_variance = FALSE,
    center_and_rescale_expression = FALSE,
    cluster_genes = FALSE,
    cluster_samples = TRUE,
    arrange_sample_columns = FALSE,
    smpl_distance_metric = "euclidean",
    group_columns = "Group",
    print_plots = FALSE,
    save_plots = FALSE
  )

  expect_message(
    p_complete <- do.call(
      plot_expr_heatmap,
      c(common_args, list(smpl_clustering_method = "complete"))
    ),
    "total number of genes in heatmap"
  )
  expect_message(
    p_single <- do.call(
      plot_expr_heatmap,
      c(common_args, list(smpl_clustering_method = "single"))
    ),
    "total number of genes in heatmap"
  )

  expect_equal(p_complete@column_dend_param$obj$order, c(6, 5, 2, 3, 4, 1))
  expect_equal(p_single@column_dend_param$obj$order, c(2, 3, 5, 6, 4, 1))
})

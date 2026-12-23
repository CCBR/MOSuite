test_that("render_report runs in a temporary directory", {
  skip_if_not_installed("quarto")
  skip_if_not_installed("knitr")
  skip_if_not_installed("rmarkdown")

  work_dir <- withr::local_tempdir()
  out_dir <- withr::local_tempdir()
  withr::local_dir(work_dir)

  expect_no_error(
    render_report(
      quarto_args = c("--output-dir", out_dir),
      execute_params = list(
        counts_csv = system.file(
          "extdata",
          "nidap",
          "Raw_Counts.csv.gz",
          package = "MOSuite"
        ),
        samplesheet_csv = system.file(
          "extdata",
          "nidap",
          "Sample_Metadata_Bulk_RNA-seq_Training_Dataset_CCBR.csv.gz",
          package = "MOSuite"
        ),
        group_colname = "Group",
        label_colname = "Label",
        batch_colname = "Batch",
        contrasts = c("B-A", "C-A", "B-C")
      )
    )
  )

  expect_true(file.exists("report.qmd"))
  report_path <- file.path(out_dir, "report.html")
  expect_true(file.exists(report_path))
  report <- readChar(report_path, file.size(report_path), useBytes = TRUE)
  expect_match(report, "limma-voom filtered results</caption>", fixed = TRUE)
  expect_match(report, "DESeq2 filtered results</caption>", fixed = TRUE)
  expect_match(report, "DESeq2 volcano summary</h4>", fixed = TRUE)
  expect_match(report, ">logFC_limma</th>", fixed = TRUE)
  expect_match(report, ">logFC_deseq2</th>", fixed = TRUE)
  expect_false(file.exists("report.html"))
})

# KIT-332: getGlimmaVolcanoProteomics read `gene_names` that was only set when some proteins lacked counts
library(testthat)

kit332_run_writer <- function(env = parent.frame()) {
  skip_if_not_installed("Glimma")
  loadNamespace("Glimma")
  glimma_namespace <- asNamespace("Glimma")
  captured <- new.env()

  output_dir <- tempfile("kit332-glimma-", tmpdir = getwd())
  dir.create(output_dir)
  withr::defer(unlink(output_dir, recursive = TRUE, force = TRUE), envir = env)

  original <- get("glimmaXY", envir = glimma_namespace)
  was_locked <- bindingIsLocked("glimmaXY", glimma_namespace)
  if (was_locked) unlockBinding("glimmaXY", glimma_namespace)
  assign("glimmaXY", function(..., counts = NULL, html) {
    captured$counts <- counts
    writeLines("<html><head></head><body>mock glimma</body></html>", html)
    structure(list(html = html), class = "glimmaXY")
  }, envir = glimma_namespace)
  if (was_locked) lockBinding("glimmaXY", glimma_namespace)
  withr::defer({
    if (bindingIsLocked("glimmaXY", glimma_namespace)) unlockBinding("glimmaXY", glimma_namespace)
    assign("glimmaXY", original, envir = glimma_namespace)
    if (was_locked) lockBinding("glimmaXY", glimma_namespace)
  }, envir = env)

  volcano_input <- data.frame(
    Protein.Ids = c("P1-1", "P2", "P3"),
    best_uniprot_acc = c("P1", "P2", "P3"),
    gene_name = c("GENE1", "GENE2", ""),
    PROTEIN_NAMES = c("Protein 1", "Protein 2", "Protein 3"),
    fdr_qvalue = c(0.01, 0.02, 0.5),
    log2FC = c(2.1, -1.8, 0.1),
    stringsAsFactors = FALSE
  )
  # Every plotted protein has counts; rows deliberately in another order than the table
  counts_tbl <- matrix(
    seq_len(12), nrow = 3,
    dimnames = list(c("P3", "P1", "P2"), c("s1", "s2", "s3", "s4"))
  )

  getGlimmaVolcanoProteomics(
    volcano_plot_tab = volcano_input,
    uniprot_column = best_uniprot_acc,
    gene_name_column = gene_name,
    display_columns = "PROTEIN_NAMES",
    counts_tbl = counts_tbl,
    groups = c("A", "A", "B", "B"),
    output_dir = output_dir,
    contrast_name = "A_vs_B"
  )

  list(html = file.path(output_dir, "A_vs_B.html"), counts = captured$counts)
}

test_that("getGlimmaVolcanoProteomics writes the html and labels counts by gene name when every protein has counts", {
  res <- kit332_run_writer()

  expect_true(file.exists(res$html))
  # annotation gene names in table row order; the blank gene name falls back to the accession
  expect_identical(rownames(res$counts), c("GENE1", "GENE2", "P3"))
  # counts follow the table order, not the counts-table order
  expect_identical(unname(res$counts[, "s1"]), c(2L, 3L, 1L))
})

test_that("a global gene_names object does not change the labels", {
  assign("gene_names", c("X", "Y", "Z"), envir = globalenv())
  withr::defer(rm("gene_names", envir = globalenv()))

  res <- kit332_run_writer()

  expect_true(file.exists(res$html))
  expect_identical(rownames(res$counts), c("GENE1", "GENE2", "P3"))
})

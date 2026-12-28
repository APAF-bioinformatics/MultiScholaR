library(testthat)

# A first column called X, No or n that numbers the rows was proposed as the gene ID although a gene-ID column followed.
test_that("a row-number column is not proposed as the gene ID where a gene-ID column follows", {
  preview <- function(first, second, values = 1:6) {
    file <- tempfile(fileext = ".tsv")
    on.exit(unlink(file))
    table <- data.frame(values, paste0("ENSG", 1:6), 11:16, 21:26)
    names(table) <- c(first, second, "S1", "S2")
    utils::write.table(table, file, sep = "\t", row.names = FALSE, quote = FALSE)
    result <- previewTrxCountsImport(file)
    list(id = result$updates$id$selected, samples = result$import_result$sample_columns)
  }
  for (first in c("X", "x", "No", "n")) for (second in c("Geneid", "gene_id", "ensembl_gene_id")) {
    expect_identical(preview(first, second), list(id = second, samples = c("S1", "S2")), info = paste(first, second))
  }
  # Unchanged: a first column that does not number the rows stays the ID, as does a number column with no other ID column.
  expect_identical(preview("X", "Geneid", c(7157L, 672L, 5290L, 1956L, 4609L, 7422L))$id, "X")
  expect_identical(preview("X", "transcript")$id, "X")
  expect_identical(preview("EntrezID", "Geneid")$id, "EntrezID")
})

library(testthat)

# Audit corrections to the omics import (made-up data only). B2: the decimal mark is decided over the whole file, a mark
# that could separate thousands refuses the file, and every saved value is the value written in the source file.

audit_samples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

# The written cells of a table: numbers as text with a point, `decimal` swaps the mark.
audit_table <- function(id = "Alignment ID", n = 8L, decimal = ".", whole = FALSE) {
  x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, "Name"))
  value <- function(k) if (whole) as.character(100L + seq_len(n) * k) else sprintf("%.1f", 174028.5 + seq_len(n) * k / 10)
  for (i in seq_along(audit_samples)) x[[audit_samples[[i]]]] <- value(i)
  if (!whole) x$KO_1[2] <- "2.5"
  if (identical(decimal, ",")) for (s in audit_samples) x[[s]] <- sub(".", ",", x[[s]], fixed = TRUE)
  x
}

audit_write <- function(x, name, sep = "\t", quote = FALSE, dir = tempfile()) {
  dir.create(dir, showWarnings = FALSE)
  path <- file.path(dir, name)
  utils::write.table(x, path, sep = sep, row.names = FALSE, quote = quote)
  path
}

audit_preview <- function(omic, path) {
  import <- omicGuiConfig(omic)$import
  omicImportFeatureTablePreview(path, omicGuiConfig(omic))
}

# Import a previewed file and return the saved table as text, read from disk.
audit_saved <- function(omic, path) {
  config <- omicGuiConfig(omic)
  preview <- audit_preview(omic, path)
  source_dir <- tempfile("src")
  dir.create(source_dir)
  request <- list(assay1_name = "A", assay1_data = preview$assay_data, assay1_file = path,
    vendor_format = config$import$default_format, detected_format = preview$detected_format,
    id_col = preview$assay_data |> names() |> utils::head(1L), annotation_col = preview$updates$annotation$selected %||% "",
    sample_columns = preview$import_result$sample_columns, sanitize_names = FALSE,
    experiment_paths = list(source_dir = source_dir))
  importOmicsTables(request, config)
  utils::read.delim(file.path(source_dir, "data_cln_A.tab"), check.names = FALSE, colClasses = "character")
}

audit_omics <- list(lipidomics = "Alignment ID", metabolomics = "Alignment ID", lipidsearch = "LipidName")

test_that("B2: decimal commas are never read as thousands marks, with any separator, and every saved value is the file's", {
  for (omic in names(audit_omics)) {
    real <- if (omic == "lipidsearch") "lipidomics" else omic
    truth <- audit_table(audit_omics[[omic]])
    comma <- audit_table(audit_omics[[omic]], decimal = ",")
    paths <- list(tab = audit_write(comma, "comma.txt"), semicolon = audit_write(comma, "comma.csv", ";"),
      quoted = audit_write(comma, "quoted.csv", ",", quote = TRUE), point = audit_write(truth, "point.tsv"))
    for (case in names(paths)) {
      saved <- audit_saved(real, paths[[case]])
      for (s in audit_samples) {
        expect_identical(as.numeric(saved[[s]]), as.numeric(truth[[s]]), info = paste(omic, case, s))
      }
    }
  }
})

test_that("B2: the mark is decided over the whole file, not its first lines", {
  late <- audit_table(n = 400L, whole = TRUE)
  late$KO_2[390] <- "2,5"
  for (sep in c("\t", ";")) {
    saved <- audit_saved("metabolomics", audit_write(late, "late.txt", sep))
    expect_identical(as.numeric(saved$KO_2[390]), 2.5)
    expect_identical(as.numeric(saved$KO_2[1]), as.numeric(late$KO_2[1]))
  }
})

test_that("B2: mixed and ambiguous marks are refused with the column and the value", {
  bad <- function(column, rows, values, sep = "\t", quote = FALSE, omic = "metabolomics") {
    x <- audit_table(whole = TRUE)
    x[[column]][rows] <- values
    path <- audit_write(x, "bad.txt", sep, quote)
    error <- tryCatch(audit_preview(omic, path), error = function(e) e)
    expect_s3_class(error, "omics_import_unreadable")
    conditionMessage(error)
  }
  for (omic in c("metabolomics", "lipidomics")) {
    expect_match(bad("WT_1", 3, "1.100,5", omic = omic), "Column 'WT_1' holds \"1.100,5\"", fixed = TRUE)
    expect_match(bad("WT_1", 1:8, "1,234", omic = omic), "Column 'WT_1' holds \"1,234\"", fixed = TRUE)
  }
  expect_match(bad("KO_3", 2, "1,234", ",", TRUE), "Column 'KO_3' holds \"1,234\"", fixed = TRUE)
  expect_match(bad("KO_3", 2, "1,234,567"), "holds \"1,234,567\"", fixed = TRUE)
  expect_match(bad("WT_2", 4, "1.100", ";"), "holds \"1.100\"", fixed = TRUE)
  mixed <- audit_table(decimal = ",")
  mixed$Version <- "1.5"
  error <- tryCatch(audit_preview("metabolomics", audit_write(mixed, "version.csv", ";")), error = function(e) e)
  expect_match(conditionMessage(error), "Column 'Version' holds \"1.5\" and column 'KO_1' holds", fixed = TRUE)
})

test_that("B2: the second file of two is read by its own decimal mark, and refused on its own", {
  config <- omicGuiConfig("lipidomics")
  point <- audit_write(audit_table(), "pos.tsv")
  comma <- audit_write(audit_table(decimal = ","), "neg.txt")
  first <- audit_preview("lipidomics", point)
  source_dir <- tempfile("src")
  dir.create(source_dir)
  request <- list(assay1_name = "A", assay1_data = first$assay_data, assay1_file = point, assay2_file = comma,
    assay2_name = "B", vendor_format = "msdial", detected_format = first$detected_format, id_col = "Alignment ID",
    annotation_col = "Name", sample_columns = audit_samples, sanitize_names = FALSE,
    experiment_paths = list(source_dir = source_dir))
  importOmicsTables(request, config)
  second <- utils::read.delim(file.path(source_dir, "data_cln_B.tab"), check.names = FALSE)
  expect_identical(second$KO_1, as.numeric(audit_table()$KO_1))
  unsure <- audit_table(whole = TRUE)
  unsure$KO_1 <- "1,234"
  request$assay2_file <- audit_write(unsure, "unsure.txt")
  expect_error(importOmicsTables(request, config), "Column 'KO_1' holds \"1,234\"", fixed = TRUE)
})

test_that("B2: a count table's decimal commas are read as decimals and refused as fractions, ambiguous ones refused", {
  counts <- audit_table("GeneID", whole = TRUE)
  names(counts)[2] <- "GeneName"
  for (sep in c("\t", ";", ",")) {
    x <- counts
    x$KO_1[2] <- "2,5"
    preview <- previewTrxCountsImport(audit_write(x, "c.txt", sep, quote = sep == ","))
    expect_identical(preview$assay_data$KO_1[[2]], 2.5)
    x$KO_1 <- "1,000"
    expect_error(previewTrxCountsImport(audit_write(x, "c2.txt", sep, quote = sep == ",")), "holds \"1,000\"", fixed = TRUE)
  }
  # Names with commas are text and change nothing.
  counts$GeneName <- "protein kinase C, alpha 1,2"
  expect_identical(previewTrxCountsImport(audit_write(counts, "names.tsv"))$assay_data$KO_1[[2]], as.numeric(counts$KO_1[2]))
})

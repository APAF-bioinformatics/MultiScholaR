# Identifiers are labels: two features with different identifiers in the file never become one. Synthetic data only.

ids_pairs <- list(long = c("12345678901234567", "12345678901234568"), trailing = c("1.10", "1.1"),
  exponent = c("1e5", "100000"), point_zero = c("5.0", "5"), plus = c("+5", "5"), logical = c("T", "TRUE"),
  grouped = c("1,10", "1,1"))

ids_write <- function(id, ids, name = id, sep = "\t", comma = FALSE, dir = tempfile()) {
  dir.create(dir, showWarnings = FALSE)
  x <- stats::setNames(data.frame(ids, ids), c(id, name))
  x$KO_1 <- if (comma) c("5,25", "7,5") else c("5", "7")
  x$WT_1 <- c("3", "4")
  path <- file.path(dir, if (sep == ",") "table.csv" else "table.tsv")
  utils::write.table(x, path, sep = sep, row.names = FALSE, quote = sep == ",")
  path
}

ids_request <- function(preview, path, id, name, source_dir, second = NULL) {
  list(assay1_name = "A", assay1_data = preview$assay_data, assay1_file = path, assay2_file = second,
    assay2_name = if (is.null(second)) "" else "B", vendor_format = preview$detected_format,
    detected_format = preview$detected_format, id_col = id, annotation_col = name,
    sample_columns = preview$import_result$sample_columns, sanitize_names = FALSE, is_pattern = "",
    experiment_paths = list(source_dir = source_dir))
}

ids_omics <- list(metabolomics = c("Alignment ID", "Metabolite name"), lipidomics = c("Alignment ID", "Metabolite name"),
  transcriptomics = c("GeneID", "GeneName"))

test_that("ID and name columns keep the text of the file, from the preview to the saved table", {
  for (omic in names(ids_omics)) for (case in names(ids_pairs)) for (sep in c("\t", ",")) {
    info <- paste(omic, case, sep)
    id <- ids_omics[[omic]][[1L]]
    name <- ids_omics[[omic]][[2L]]
    path <- ids_write(id, ids_pairs[[case]], name, sep)
    config <- omicGuiConfig(omic)
    preview <- omicImportFeatureTablePreview(path, config)
    expect_identical(as.character(preview$assay_data[[id]]), ids_pairs[[case]], info = info)
    source_dir <- tempfile("src")
    dir.create(source_dir)
    result <- suppressWarnings(importOmicsTables(ids_request(preview, path, id, name, source_dir), config))
    expect_identical(as.character(result$assays$A[[id]]), ids_pairs[[case]], info = info)
    expect_identical(as.character(result$assays$A[[name]]), ids_pairs[[case]], info = info)
    expect_true(is.numeric(result$assays$A$KO_1), info = info)
    saved <- utils::read.delim(file.path(source_dir, "data_cln_A.tab"), check.names = FALSE, colClasses = "character")
    expect_identical(saved[[id]], ids_pairs[[case]], info = info)
  }
})

test_that("beside decimal commas the identifiers stay as written and the values are numbers", {
  for (omic in c("metabolomics", "lipidomics")) for (ids in list(ids_pairs$long, c("1,10", "1,1"))) {
    path <- ids_write("Alignment ID", ids, "Metabolite name", comma = TRUE)
    config <- omicGuiConfig(omic)
    preview <- omicImportFeatureTablePreview(path, config)
    source_dir <- tempfile("src")
    dir.create(source_dir)
    result <- suppressWarnings(importOmicsTables(
      ids_request(preview, path, "Alignment ID", "Metabolite name", source_dir), config))
    expect_identical(result$assays$A[["Alignment ID"]], ids)
    expect_identical(result$assays$A$KO_1, c(5.25, 7.5))
  }
})

test_that("an ID column chosen by hand, and the second file's, keep their text", {
  x <- data.frame(Feature = ids_pairs$long, Other = c("a", "b"), KO_1 = c("5", "7"))
  path <- tempfile(fileext = ".tsv")
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
  config <- omicGuiConfig("metabolomics")
  preview <- omicImportFeatureTablePreview(path, config, "custom")
  source_dir <- tempfile("src")
  dir.create(source_dir)
  # The column was also counted as a sample by the reader: numbers that would merge two identifiers are no sample.
  result <- suppressWarnings(importOmicsTables(
    ids_request(preview, path, "Feature", "Other", source_dir, second = path), config))
  expect_identical(result$assays$A$Feature, ids_pairs$long)
  expect_identical(result$assays$B$Feature, ids_pairs$long)
  expect_identical(result$sample_columns, "KO_1")
})

test_that("a saved design folder is read back with its identifiers as written", {
  folder <- tempfile("design")
  dir.create(folder)
  writeLines("A", file.path(folder, "assay_manifest.txt"))
  utils::write.table(data.frame(Run = c("KO_1", "WT_1"), group = c("KO", "WT"), replicates = 1L),
    file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  file.copy(ids_write("metabolite_id", ids_pairs$trailing, "metabolite_name"), file.path(folder, "data_cln_A.tab"))
  jsonlite::write_json(list(metabolite_id_col = "metabolite_id", annotation_col = "metabolite_name",
    sample_columns = c("KO_1", "WT_1")), file.path(folder, "column_mapping.json"), auto_unbox = TRUE)
  imported <- readOmicsDesignImport(folder, omicGuiConfig("metabolomics"), tempdir())
  expect_identical(imported$assay_list$A$metabolite_id, ids_pairs$trailing)
  expect_identical(imported$assay_list$A$metabolite_name, ids_pairs$trailing)
  expect_true(is.numeric(imported$assay_list$A$KO_1))
})

test_that("a table that no longer matches its file is left as it is", {
  path <- ids_write("Alignment ID", ids_pairs$trailing, "Name")
  table <- data.frame(`Alignment ID` = c(1.1, 1.1, 2), check.names = FALSE)
  expect_identical(omicsImportIdsAsWritten(table, path, "Alignment ID"), table)
  expect_identical(omicsImportIdsAsWritten(table, NULL, "Alignment ID"), table)
})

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

test_that("ID and name columns keep the text of the file in the imported and saved table", {
  for (omic in names(ids_omics)) for (case in names(ids_pairs)) for (sep in c("\t", ",")) {
    info <- paste(omic, case, sep)
    id <- ids_omics[[omic]][[1L]]
    name <- ids_omics[[omic]][[2L]]
    path <- ids_write(id, ids_pairs[[case]], name, sep)
    config <- omicGuiConfig(omic)
    preview <- omicImportFeatureTablePreview(path, config)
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

test_that("times and dates used as identifiers keep their text, in all four readers", {
  times <- list(clock = c("10:00", "10:00:00"), late = c("18:10", "18:11"), date = c("2024-01-05", "2024-01-06"))
  readers <- list(metabolomics = importMetabMSDIALData, lipidomics = importLipidMSDIALData,
    search = importLipidSearchData, rna = previewTrxCountsImport)
  omics <- c(metabolomics = "metabolomics", lipidomics = "lipidomics", search = "lipidomics", rna = "transcriptomics")
  for (reader in names(readers)) for (case in names(times)) for (sep in c("\t", ",")) {
    info <- paste(reader, case, sep)
    id <- ids_omics[[omics[[reader]]]][[1L]]
    name <- ids_omics[[omics[[reader]]]][[2L]]
    path <- ids_write(id, times[[case]], name, sep)
    read <- readers[[reader]](path)
    preview <- list(assay_data = if (reader == "rna") read$assay_data else read$data,
      detected_format = if (reader == "search") "lipidsearch" else if (reader == "rna") "trx_counts" else "msdial",
      import_result = if (reader == "rna") read$import_result else read)
    source_dir <- tempfile("src")
    dir.create(source_dir)
    result <- suppressWarnings(importOmicsTables(ids_request(preview, path, id, name, source_dir),
      omicGuiConfig(omics[[reader]])))
    expect_identical(as.character(result$assays$A[[id]]), times[[case]], info = info)
    saved <- utils::read.delim(file.path(source_dir, "data_cln_A.tab"), check.names = FALSE, colClasses = "character")
    expect_identical(saved[[id]], times[[case]], info = info)
  }
})

ids_table <- function(table) {
  path <- tempfile(fileext = ".tsv")
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

test_that("a proposed ID column that is not chosen stays what it was read as", {
  config <- omicGuiConfig("transcriptomics")
  cases <- list(
    row_numbers = data.frame(n = 1:4, gene_id = c("g1", "g2", "g3", "g4"), KO_1 = c(5, 7, 9, 2), WT_1 = c(3, 4, 6, 8)),
    sample_first = data.frame(KO_1 = c(5, 7, 9, 2), gene_id = c("g1", "g2", "g3", "g4"), WT_1 = c(3, 4, 6, 8)))
  for (case in names(cases)) {
    path <- ids_table(cases[[case]])
    preview <- omicImportFeatureTablePreview(path, config)
    expect_true(is.numeric(preview$assay_data[[1L]]), info = case)
    source_dir <- tempfile("src")
    dir.create(source_dir)
    result <- suppressWarnings(importOmicsTables(ids_request(preview, path, "gene_id", "", source_dir), config))
    expect_identical(sort(result$sample_columns), c("KO_1", "WT_1"), info = case)
    expect_true(is.numeric(result$assays$A$KO_1), info = case)
  }
  for (omic in c("metabolomics", "lipidomics")) {
    path <- ids_table(data.frame(`Alignment ID` = 1:4, Other = c("a", "b", "c", "d"), KO_1 = c(5, 7, 9, 2),
      check.names = FALSE))
    preview <- omicImportFeatureTablePreview(path, omicGuiConfig(omic))
    expect_true(is.numeric(preview$assay_data[["Alignment ID"]]), info = omic)
    expect_null(attr(preview$import_result, "ids_as_read"), info = omic)
  }
})

test_that("the chosen ID and name columns are never samples, and the ID keeps its text", {
  path <- ids_table(data.frame(Feature = c("1.10", "2.5"), Other = c("a", "b"), KO_1 = c(5, 7)))
  config <- omicGuiConfig("metabolomics")
  preview <- omicImportFeatureTablePreview(path, config, "custom")
  source_dir <- tempfile("src")
  dir.create(source_dir)
  result <- suppressWarnings(importOmicsTables(ids_request(preview, path, "Feature", "Other", source_dir), config))
  expect_identical(result$sample_columns, "KO_1")
  expect_identical(result$assays$A$Feature, c("1.10", "2.5"))
})

test_that("the result workbooks read identifiers as text", {
  csv <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(GeneID = c("1.10", "1.1"), GeneName = c("007", "10"), logFC = c(1.5, -2)), csv,
    row.names = FALSE)
  read <- resultsSummaryReadCsv(csv)
  expect_identical(read$GeneID, c("1.10", "1.1"))
  expect_identical(read$GeneName, c("007", "10"))
  expect_identical(read$logFC, c(1.5, -2))
  tsv <- tempfile(fileext = ".tsv")
  writeLines(c("term_id\tintersection\tp_value", "GO:1\t1.10\t0.01", "GO:2\t100000\t0.5"), tsv)
  read <- resultsSummaryReadTsv(tsv)
  expect_identical(read$intersection, c("1.10", "100000"))
  expect_identical(read$p_value, c(0.01, 0.5))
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

test_that("rows are in the order they had while numeric identifiers were read as numbers", {
  ids <- c("10", "2", "1", "100000", "1e3")
  expect_identical(omicsArrangeById(data.frame(id = ids), "id")$id, c("1", "2", "10", "1e3", "100000"))
  # any identifier that was read as text keeps the whole column in text order, as before
  for (ids in list(c("10", "2", "a"), c("10", "2", "007"), c("M10", "M2"))) {
    expect_identical(omicsArrangeById(data.frame(id = ids), "id")$id, dplyr::arrange(data.frame(id = ids), id)$id)
  }
  table <- data.frame(id = c("10", "2", "10", "1"), KO_1 = c(5, 7, 9, 2), WT_1 = c(3, 4, 6, 8))
  for (resolve in list(resolveDuplicateFeaturesByIntensity, resolveLipidDuplicateFeaturesByIntensity)) {
    expect_identical(suppressMessages(resolve(table, "id", c("KO_1", "WT_1")))$id, c("1", "2", "10"))
  }
})

test_that("the RNA report's top genes table reads the gene identifiers as text", {
  template <- readLines(system.file("reports", "transcriptomics", "transcriptomics_report.rmd", package = "MultiScholaR"))
  line <- grep("read.delim(top_path", template, fixed = TRUE, value = TRUE)
  expect_length(line, 1L)
  ids <- c("12345678901234567", "12345678901234568", "1.10", "1.1")
  report <- new.env(parent = globalenv())
  report$top_path <- tempfile(fileext = ".tsv")
  writeLines(c("comparison\tGeneID\tDisplaySymbol\tlogFC", paste("KO", ids, ids, 1.5, sep = "\t")), report$top_path)
  eval(parse(text = line), report)
  expect_identical(report$top$GeneID, ids)
  expect_identical(report$top$DisplaySymbol, ids)
  expect_true(is.numeric(report$top$logFC))
})

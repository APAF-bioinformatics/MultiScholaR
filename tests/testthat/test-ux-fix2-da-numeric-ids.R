# Audit M2: identifiers are labels. An all-digit ID column is read as numbers, and 100000 must not become 1e+05.
numericIds <- c(100000, 200000, 1000000, 1001)
numericIdText <- c("100000", "200000", "1000000", "1001")

numericIdTable <- function(idColumn, annotationColumn = "Name") {
  table <- data.frame(id = numericIds, name = c("007", "met2", "met3", "met4"), s1 = c(5, 6, 7, 8), s2 = c(8, 7, 6, 5))
  names(table)[1:2] <- c(idColumn, annotationColumn)
  table
}

test_that("lipid, metabolite and RNA data objects hold their identifiers as text", {
  design <- data.frame(Sample_ID = c("s1", "s2"), group = c("A", "B"))
  lipid <- createLipidomicsAssayData(list(pos = numericIdTable("database_identifier", "lipid_identification")), design)
  expect_identical(lipid@lipid_data$pos$database_identifier, numericIdText)
  expect_identical(lipid@lipid_data$pos$lipid_identification[[1L]], "007")
  metab <- createMetaboliteAssayData(list(pos = numericIdTable("database_identifier", "metabolite_identification")), design)
  expect_identical(metab@metabolite_data$pos$database_identifier, numericIdText)
  trx <- createTranscriptomicsAssayData(list(counts = numericIdTable("GeneID", "GeneName")),
    data.frame(Run = c("s1", "s2"), group = c("A", "B")), c("A", "B"))
  expect_identical(trx@count_data$counts$GeneID, numericIdText)
  expect_identical(rownames(trxAssayInputs(trx)$counts), numericIdText)
})

test_that("a page of counts names its rows by the identifier as written", {
  page <- numericIdTable("GeneID", "GeneName")
  expect_identical(rownames(trxPageCounts(page, c("s1", "s2"), "GeneID")), numericIdText)
})

test_that("a proteomics import holds numeric protein and gene identifiers as text", {
  read <- function(filepath, use_precursor_norm) list(
    data = data.frame(Protein.Group = numericIds, Protein.Ids = numericIds, Genes = numericIds, Run = "r1", Precursor.Quantity = 1:4),
    column_mapping = list(protein_col = "Protein.Group"))
  result <- importProteomicsData("diann", "unused", readers = list(diann = read))
  for (column in c("Protein.Group", "Protein.Ids", "Genes")) expect_identical(result$data[[column]], numericIdText)
  expect_identical(result$data$Precursor.Quantity, 1:4)
})

test_that("the lipid, metabolite and RNA imports write and return all-digit identifiers as written", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    id <- if (omic == "transcriptomics") "GeneID" else "database_identifier"
    name <- if (omic == "transcriptomics") "GeneName" else "Name"
    dir <- file.path(tempfile(paste0("ux-ids-", omic)), "source")
    dir.create(dir, recursive = TRUE)
    file <- file.path(dir, "a1.tsv")
    writeLines(c(paste(id, name, "s1", "s2", sep = "\t"),
      paste(numericIdText, paste0("n", 1:4), 5:8, 8:5, sep = "\t")), file)
    config <- omicGuiConfig(omic)
    preview <- config$import$preview(file, import = config$import)
    result <- importOmicsTables(list(assay1_name = config$import$assay_names[[1L]] %||% "counts", assay1_data = preview$assay_data,
      assay1_file = file, vendor_format = "custom", detected_format = preview$detected_format, id_col = id,
      annotation_col = name, sample_columns = c("s1", "s2"), sanitize_names = FALSE, is_pattern = "",
      experiment_paths = list(source_dir = dir)), config)
    expect_identical(result$assays[[1L]][[id]], numericIdText, label = omic)
    written <- list.files(dir, pattern = "[.](tsv|tab|csv)$", full.names = TRUE, recursive = TRUE)
    text <- unlist(lapply(setdiff(written, file), readLines))
    expect_false(any(grepl("e[+]0", text)), label = paste(omic, "saved files"))
  }
})

test_that("an existing proteomics design is read back with its identifiers as written", {
  file <- tempfile(fileext = ".tab")
  writeLines(c("Protein.Group\tRun\tPrecursor.Quantity", paste(numericIdText, "r1", 1:4, sep = "\t")), file)
  read <- eval(formals(loadProtDesignImportedConfigAndTables)$readTabular, environment(loadProtDesignImportedConfigAndTables))
  expect_identical(read(file)$Protein.Group, numericIdText)
})

test_that("the MaxLFQ roll-up reads its protein accessions back as text", {
  body <- paste(deparse(computeDIAReferenceIQRollup), collapse = " ")
  expect_match(body, "omicsIdColumnsAsText(read_fn(iqOutputFile", fixed = TRUE)
})

library(testthat)

# The count table's card after the two import lanes are merged: it counts the samples the import will take, names the
# gene-name column the import will use, and is red for every count table the import refuses. Made-up data only.

card_counts <- function(n = 8L) {
  x <- data.frame(GeneID = sprintf("g%03d", seq_len(n)))
  for (s in c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")) x[[s]] <- 100L + seq_len(n)
  x$EntrezID <- 7000L + seq_len(n)
  x
}

card_of <- function(table) {
  withr::local_options(multischolar.test_mode = TRUE)
  path <- tempfile(fileext = ".tsv")
  utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
  workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
    processing_log = list(), data_tbl = NULL)
  card <- NULL
  shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
    experiment_paths = list(source_dir = tempdir()), config = omicGuiConfig("transcriptomics")), {
    session$setInputs(vendor_format = "trx_counts", assay1_name = "A", annotation_col = "(none)", lipid_id_col = "GeneID",
      sanitize_names = FALSE)
    session$setInputs(assay1_file_std = data.frame(name = basename(path), size = file.size(path), type = "text/plain",
      datapath = path))
    session$setInputs(lipid_id_col = "GeneID", annotation_col = "(none)")
    card <<- paste(as.character(output$format_detection_status$html), collapse = " ")
  })
  card
}

test_that("the count card counts the import's samples and names no empty gene-name column", {
  skip_if_not(workflowOwnerCapable())
  card <- card_of(card_counts())
  expect_match(card, "alert-success", fixed = TRUE)
  expect_match(card, "Read as: 8 genes, 6 samples.", fixed = TRUE)
  expect_match(card, "Gene name column: none (your gene IDs are used as names).", fixed = TRUE)
})

test_that("the count card is red for fractional, negative and missing counts", {
  skip_if_not(workflowOwnerCapable())
  for (case in list(list("2.5", "non-whole"), list("-3", "negative"), list("NA", "NA or NaN"))) {
    table <- card_counts()
    table$KO_2 <- as.character(table$KO_2)
    table$KO_2[[3]] <- case[[1]]
    card <- card_of(table)
    expect_match(card, "alert-danger", fixed = TRUE, info = case[[1]])
    expect_match(card, case[[2]], fixed = TRUE, info = case[[1]])
    expect_no_match(card, "Read as:")
    expect_no_match(card, "trx_counts")
  }
})

test_that("the count card is red with no sample column or with text in one, names the name column, and counts one", {
  html <- function(data, id, name) paste(as.character(omicImportCountsStatus(data, id, name)), collapse = " ")
  one <- data.frame(GeneID = "g1", GeneName = "a", S1 = 1)
  expect_match(html(one, "GeneID", "GeneName"),
    "Read as: 1 gene, 1 sample. Gene ID column: GeneID. Gene name column: GeneName.", fixed = TRUE)
  none <- html(one[c("GeneID", "GeneName")], "GeneID", "GeneName")
  expect_match(none, "alert-danger", fixed = TRUE)
  expect_match(none, "No sample columns are left. A count table needs a gene ID column and one column", fixed = TRUE)
  one$S2 <- "x"
  text <- html(one, "GeneID", "GeneName")
  expect_match(text, "alert-danger", fixed = TRUE)
  expect_match(text, "These sample columns hold text", fixed = TRUE)
  expect_match(text, "S2", fixed = TRUE)
})

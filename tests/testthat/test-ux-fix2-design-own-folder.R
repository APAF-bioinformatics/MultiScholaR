library(testthat)

# Opening a project's own saved design folder and pressing Save Design writes over the files that were just read. A
# table that leaves its text in the file and reads it on demand then holds the new bytes under the old positions, so the
# design in the session was garbled (or R stopped). Every reader of a saved folder reads the whole file at once.

uxOwnDesign <- function() {
  data.frame(Run = paste0(rep(c("ko_", "wt_"), each = 5), 1:5), group = rep(c("KO", "WT"), each = 5),
    factor1 = rep(c("KO", "WT"), each = 5), factor2 = NA, replicates = rep(1:5, 2), stringsAsFactors = FALSE)
}
uxOwnWrite <- function(table, path) utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)

# The file is read, then written over as Save does (rows and column order change); the table must not change.
uxOwnReadThenOverwrite <- function(read) {
  path <- withr::local_tempfile(fileext = ".tab", .local_envir = parent.frame())
  design <- uxOwnDesign()
  uxOwnWrite(design, path)
  table <- read(path)
  uxOwnWrite(design[1:9, c(1, 5, 2, 3, 4)], path)
  expect_identical(as.character(table$Run), design$Run)
  expect_identical(as.character(table$group), design$group)
  expect_identical(as.character(table$factor1), design$factor1)
}

test_that("the lipid, metabolite and RNA folder reader keeps the values when the file is written over", {
  uxOwnReadThenOverwrite(function(path) readOmicsDesignTable(path, labels = TRUE))
  uxOwnReadThenOverwrite(function(path) readOmicsDesignTable(path, labels = FALSE))
})

test_that("the proteomics folder reader keeps the values when the file is written over", {
  read <- eval(formals(loadProtDesignImportedConfigAndTables)$readTabular,
    environment(loadProtDesignImportedConfigAndTables))
  uxOwnReadThenOverwrite(read)
})

# A new import writes the new data over the folder's data files; the saved design beside them is the old one. With no
# other numeric column in the tables and other sample names, the old folder must not open.
for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("an old design folder with newly imported data of other sample names is refused (%s)", omic), {
    kind <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(what) get(sprintf("module_ci_%s_design_%s", kind, what))
    payload <- helper("payload")(layout = "combined")
    workflow <- helper("workflow")(payload)
    paths <- helper("paths")()
    root <- withr::local_tempdir()
    helper("write_import_pack")(root, payload)
    mappingFile <- file.path(root, "column_mapping.json")
    mapping <- jsonlite::read_json(mappingFile, simplifyVector = TRUE)
    samples <- mapping$sample_columns
    for (file in list.files(root, pattern = "^data_cln_.*[.]tab$", full.names = TRUE)) {
      table <- utils::read.delim(file, check.names = FALSE)
      numbers <- names(table)[vapply(table, is.numeric, logical(1))]
      table <- table[setdiff(names(table), setdiff(numbers, samples))]
      names(table)[names(table) %in% samples] <- paste0("new_", names(table)[names(table) %in% samples])
      uxOwnWrite(table, file)
    }
    mapping$sample_columns <- paste0("new_", samples)
    jsonlite::write_json(mapping, mappingFile, auto_unbox = TRUE)
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    result <- tryCatch(suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), {
      imported <- readOmicsDesignImport(root, config, paths$source_dir)
      commitOmicsDesignImport(workflow, imported, paths$source_dir, config)
    }))), error = function(error) error)
    cat("UXO", omic, "old folder, new data:", if (inherits(result, "error")) conditionMessage(result) else "OPENED",
      "\n")
    expect_true(inherits(result, "error"))
  })
})

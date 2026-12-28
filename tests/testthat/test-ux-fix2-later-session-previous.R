library(testthat)

# A load is not an import: what a session does not record is as in a new window, never what the analysis open before had.
# config.ini is replaced whole or not at all. Made-up data only.

previousFields <- list(organism_name = "Earlier organism", taxon_id = 1, aa_seq_tbl_final = data.frame(database_id = "OLD"),
  uniprot_dat_cln = data.frame(Entry = "OLD", gene_names = "OLDGENE"), column_mapping = list(protein_col = "Old.Column"),
  ruv_control_list = c("OLD1", "OLD2"), da_ui_params = list(q_value_threshold = 0.2),
  enrichment_ui_params = list(q_value_cutoff = 0.2), enrichment_organism_filter = list(enabled = TRUE))

previousLoad <- function(recorded = list(), annotation = TRUE) {
  seen <- new.env()
  module_ci_prot_da_with_globals(code = {
    paths <- module_ci_prot_da_paths()
    payload <- c(module_ci_prot_da_session_payload(), recorded)
    module_ci_prot_da_write_session(paths$source_dir, payload)
    if (!annotation) unlink(file.path(paths$source_dir, "uniprot_dat_cln.RDS"))
    da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)
    workflow_data <- module_ci_prot_da_workflow(payload$current_s4_object)
    shiny::isolate(for (field in names(previousFields)) workflow_data[[field]] <- previousFields[[field]])
    captured <- module_ci_prot_da_shiny_mocks()
    shiny::testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
      expect_s4_class(da_data$current_s4_object, "ProteinQuantitativeData")
    })
    seen$bus <- shiny::isolate(stats::setNames(lapply(names(previousFields), function(field) workflow_data[[field]]),
      names(previousFields)))
    seen$said <- vapply(captured$notifications, function(note) paste(note$message %||% note$ui %||% "", collapse = " "), "")
  })
  seen
}

test_that("a proteomics .rds session leaves nothing of the earlier analysis on the window", {
  seen <- previousLoad()
  for (field in setdiff(names(previousFields), "uniprot_dat_cln")) expect_null(seen$bus[[field]], info = field)
  expect_identical(nrow(seen$bus$uniprot_dat_cln), 6L) # the project's own file, as in a new window
})

test_that("what the session records is set", {
  seen <- previousLoad(list(organism_name = "Mus musculus", taxon_id = 10090, ruv_control_list = "P1",
    column_mapping = list(protein_col = "Protein.Ids")))
  expect_identical(seen$bus$organism_name, "Mus musculus")
  expect_identical(seen$bus$taxon_id, 10090)
  expect_identical(seen$bus$ruv_control_list, "P1")
  expect_identical(seen$bus$column_mapping, list(protein_col = "Protein.Ids"))
})

test_that("a session without annotation, in a project without it, has none and says so", {
  seen <- previousLoad(annotation = FALSE)
  expect_null(seen$bus$uniprot_dat_cln)
  expect_true(any(grepl("holds no protein annotation", seen$said)))
})

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("an .rds session keeps no step settings of the earlier analysis (%s)", omic), {
    kind <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(what) get(sprintf("module_ci_%s_da_%s", kind, what))
    root <- withr::local_tempdir()
    session_data <- helper("session_data")()
    saveRDS(session_data, file.path(root, paste0(kind, "_filtered_session_data_latest.rds")))
    workflow <- helper("workflow")(session_data$current_s4_object)
    fields <- c("da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")
    for (field in fields) workflow[[field]] <- previousFields[[field]]
    result <- helper("load")(list(source_dir = root), workflow, helper("data_env")(), helper("capture_ui")())
    expect_identical(result$status, "success")
    for (field in fields) expect_null(shiny::isolate(workflow[[field]]), info = field)
  })
})

previousConfig <- function(envir = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = envir)
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group", "", "[other]", "kept = yes"),
    file.path(root, "config.ini"))
  root
}
previousFormula <- list(deAnalysisParameters = list(formula_string = "~ 0 + group + batch"))

test_that("a write of config.ini that is cut short leaves the earlier file", {
  root <- previousConfig()
  before <- readLines(file.path(root, "config.ini"))
  # a disk that fills while the formula line is written
  suppressMessages(trace("writeLines", quote(if (is.character(con)) text <- sub("batch$", "batc", text)), print = FALSE,
    where = baseenv()))
  withr::defer(suppressMessages(untrace("writeLines", where = baseenv())))
  expect_false(writeOmicsDaFormulaIni(root, previousFormula))
  expect_identical(readLines(file.path(root, "config.ini")), before)
  expect_identical(list.files(root), "config.ini")
})

test_that("in a read-only folder config.ini is left as it was", {
  skip_on_os("windows")
  root <- previousConfig()
  before <- readLines(file.path(root, "config.ini"))
  Sys.chmod(root, "0555")
  withr::defer(Sys.chmod(root, "0755"))
  skip_if(file.access(root, 2L) == 0L, "this user writes to read-only folders")
  expect_false(suppressWarnings(writeOmicsDaFormulaIni(root, previousFormula)))
  expect_identical(readLines(file.path(root, "config.ini")), before)
})

test_that("a config.ini that can be written takes the formula, and only its line changes", {
  root <- previousConfig()
  expect_true(writeOmicsDaFormulaIni(root, previousFormula))
  written <- readLines(file.path(root, "config.ini"))
  expect_match(written[[3L]], "^; formula saved: ")
  expect_identical(written[-3L],
    c("[deAnalysisParameters]", "formula_string = ~ 0 + group + batch", "", "[other]", "kept = yes"))
  expect_identical(list.files(root), "config.ini")
})

test_that("the sentence after the organism question is the one said without it", {
  said <- character()
  workflow <- new.env(parent = emptyenv())
  data <- shiny::reactiveValues(design_saved = TRUE, organism_distribution = data.frame(taxon_id = 9606L,
    organism_name = "Homo sapiens"), organism_mapping = data.frame())
  testthat::local_mocked_bindings(recordWorkflowOrganism = function(...) NULL, endSessionFilledOptions = function(...) NULL,
    dropProtImportSnapshotCopies = function(...) NULL, .package = "MultiScholaR")
  shiny::isolate(confirmProtImportOrganismSelection(9606L, FALSE, workflow, data, session = NULL,
    updateNumericInput = function(...) NULL, updateTextInput = function(...) NULL,
    showNotification = function(ui, ...) said <<- c(said, ui), removeModal = function() NULL,
    logInfo = function(...) NULL, complete = function(notify) NULL))
  expect_true(paste("Data import successful!", OMIC_SAVED_DESIGN_KEPT_TEXT) %in% said)
})

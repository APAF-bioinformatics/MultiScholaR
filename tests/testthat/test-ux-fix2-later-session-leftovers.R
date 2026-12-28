# A loaded proteomics session holds no clean-up, RUV, QC, FASTA or species settings: the replaced analysis's do not
# stay on the bus, where study_parameters.txt reads them.

uxl_protein_object <- function(args = list()) {
  methods::new(
    "ProteinQuantitativeData",
    protein_quant_table = data.frame(
      uniprot_acc = c("P1", "P2"),
      S1 = c(10, 11),
      S2 = c(20, 21),
      stringsAsFactors = FALSE
    ),
    design_matrix = data.frame(
      Run = c("S1", "S2"),
      group = c("A", "B"),
      stringsAsFactors = FALSE
    ),
    sample_id = "Run",
    group_id = "group",
    protein_id_column = "uniprot_acc",
    protein_id_table = data.frame(
      uniprot_acc = c("P1", "P2"),
      gene_names = c("GENE1", "GENE2"),
      stringsAsFactors = FALSE
    ),
    args = args
  )
}

test_that("a loaded session without those settings leaves none of the replaced analysis", {
  source_dir <- withr::local_tempdir()
  obj <- uxl_protein_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  saveRDS(list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"),
    r6_current_state_name = "correlation_filtered", final_protein_count = 2L, final_sample_count = 2L,
    r6_complete_states = list(raw_data_s4 = obj, correlation_filtered = obj),
    r6_state_history = c("raw_data_s4", "correlation_filtered"),
    contrasts_tbl = data.frame(contrasts = "groupA-groupB", full_format = "A_vs_B=groupA-groupB"),
    design_matrix = obj@design_matrix, config_list = list(globalParameters = list(workflow_type = "DIA")),
    current_s4_object = obj), file.path(source_dir, "filtered_session_data_latest.rds"))

  state_manager <- new.env(parent = emptyenv())
  state_manager$states <- list()
  state_manager$state_history <- character()
  fields <- c("fasta_metadata", "accession_cleanup_results", "ruv_optimization_result", "qc_params",
    "mixed_species_analysis")
  workflow_data <- shiny::reactiveValues(state_manager = state_manager,
    tab_status = list(normalization = "pending", differential_expression = "locked"),
    fasta_metadata = list(fasta_format = "UniProt", num_sequences = 9L),
    accession_cleanup_results = list(cleanup_applied = TRUE, aggregation_method = "sum"),
    ruv_optimization_result = list(best_k = 3L, best_percentage = 20),
    qc_params = list(protein_qc = list(minimum = 7)), mixed_species_analysis = list(enabled = TRUE))
  da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)

  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
    incProgress = function(...) invisible(NULL), showNotification = function(...) invisible(NULL),
    updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  testthat::local_mocked_bindings(log_info = function(...) invisible(NULL), log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL), .package = "logger")

  testServer(module_ci_prot_da_load_module(da_data, workflow_data, list(source_dir = source_dir)), {
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
    expect_s4_class(da_data$current_s4_object, "ProteinQuantitativeData")
    for (field in fields) expect_null(workflow_data[[field]], info = field)
  })
})

test_that("a notice of an earlier version's session is told once", {
  source_dir <- withr::local_tempdir()
  obj <- uxl_protein_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  saveRDS(list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"),
    r6_current_state_name = "correlation_filtered", final_protein_count = 2L, final_sample_count = 2L,
    r6_complete_states = list(correlation_filtered = obj), r6_state_history = "correlation_filtered",
    contrasts_tbl = data.frame(contrasts = "groupA-groupB", full_format = "A_vs_B=groupA-groupB"),
    design_matrix = obj@design_matrix, config_list = list(globalParameters = list(workflow_type = "DIA")),
    current_s4_object = obj), file.path(source_dir, "filtered_session_data_latest.rds"))

  state_manager <- new.env(parent = emptyenv())
  state_manager$states <- list()
  state_manager$state_history <- character()
  state_manager$.context <- new.env()
  state_manager$.context$session_notices <- "Saved by an earlier version."
  workflow_data <- shiny::reactiveValues(state_manager = state_manager,
    tab_status = list(normalization = "pending", differential_expression = "locked"))
  da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)

  said <- character()
  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
    incProgress = function(...) invisible(NULL), showNotification = function(ui, ...) said <<- c(said, ui),
    updateTextAreaInput = function(...) invisible(NULL), .package = "shiny")
  testthat::local_mocked_bindings(log_info = function(...) invisible(NULL), log_warn = function(...) invisible(NULL),
    log_error = function(...) invisible(NULL), .package = "logger")

  testServer(module_ci_prot_da_load_module(da_data, workflow_data, list(source_dir = source_dir)), {
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
    session$setInputs(load_filtered_session = 2)
    session$flushReact()
    expect_identical(sum(said == "Saved by an earlier version."), 1L)
  })
})

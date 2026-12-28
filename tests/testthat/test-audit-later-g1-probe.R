library(testthat)
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
  "test-workflow-native-session.R", "test-prot-07b-da-handlers-compat.R", "test-workflow-omics-sessions.R",
  "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}

aulA <- function() list(
  fasta_metadata = list(fasta_format = "AAA-FASTA", num_sequences = 9L, has_protein_evidence = TRUE, has_gene_names = TRUE,
    has_isoform_info = TRUE, has_status_info = TRUE),
  accession_cleanup_results = list(cleanup_applied = TRUE, aggregation_method = "AAA-sum", delimiter_used = ";"),
  ruv_optimization_result = list(best_k = 3L, best_percentage = 21.7, best_separation_score = 0.777, best_control_genes_index = TRUE),
  qc_params = list(protein_qc = list(minimum = 7)),
  mixed_species_analysis = list(enabled = TRUE, selected_organism = "AAA-mouse", selected_taxon_id = "10090"),
  enrichment_ui_params = list(up_log2fc_cutoff = 1.11, down_log2fc_cutoff = -1.11, q_value_cutoff = 0.0333,
    organism_selected = "AAA-10090", database_source = "AAA-gprofiler2"),
  enrichment_organism_filter = list(enabled = TRUE, filter_applied = TRUE, target_taxon_id = "AAA-10090",
    proteins_before = 77, proteins_after = 66, proteins_removed = 11),
  da_ui_params = list(q_value_threshold = 0.0777, log_fold_change_cutoff = 0.888, treat_enabled = TRUE),
  organism_name = "AAA Mus musculus", taxon_id = 10090, aa_seq_tbl_final = data.frame(a = "AAA"),
  uniprot_dat_cln = data.frame(Entry = "AAA"), ruv_control_list = "AAA1", column_mapping = list(protein_col = "AAA"),
  data_format = "AAA-format", data_type = "AAA-type", protein_counts = list(after_ruv_filtering = 99L),
  uniprot_annotation_removed = TRUE, prot_design_log2_counts = list(a = "AAA"),
  processing_log = list(setup_import = list(search_file = "AAA.tsv")))

aulStay <- function(tag, bus, before) {
  same <- vapply(names(before), function(name) identical(bus[[name]], before[[name]]), logical(1))
  null <- vapply(names(before), function(name) is.null(bus[[name]]), logical(1))
  message("AUL ", tag, " STAYS: ", paste(names(before)[same], collapse = ", "))
  message("AUL ", tag, " NULL: ", paste(names(before)[null], collapse = ", "))
  message("AUL ", tag, " OWN: ", paste(names(before)[!null & !same], collapse = ", "))
}

aulWrite <- function(tag, bus, source_dir, object, omic) {
  out <- utils::capture.output(result <- tryCatch(createWorkflowArgsFromConfig(workflow_name = "B", source_dir_path = source_dir,
    final_s4_object = object, workflow_data = bus, omic_type = omic), error = function(e) conditionMessage(e)))
  file <- file.path(source_dir, "study_parameters.txt")
  message("AUL ", tag, " writer: ", paste(unlist(result), collapse = " "))
  lines <- readLines(file, warn = FALSE)
  hit <- grep("AAA|10090|0[.]0777|0[.]888|0[.]0333|1[.]11|21[.]7|0[.]777|Mus musculus|: 99", lines)
  message("AUL ", tag, " LINES OF A: ", if (length(hit)) paste0("\n   ", lines[hit], collapse = "") else "none")
  message("AUL ", tag, " HEADINGS: ", paste(lines[pmin(length(lines), which(grepl("^-+$", lines)) - 1L)], collapse = " | "))
}

for (age in c(-3600, 3600)) test_that(paste("prot rds, A's RUV file age", age), {
  withr::local_options(multischolar.dia_native_sessions = TRUE)
  uxfShiny()
  paths <- makeDIANativeGuiPaths(withr::local_tempdir())
  value <- uxpLegacy()
  value$export_timestamp <- Sys.time()
  file <- file.path(paths$source_dir, "filtered_session_data_latest.rds")
  saveRDS(value, file)
  ruv <- file.path(paths$source_dir, "ruv_optimization_results.RDS")
  before <- aulA()
  saveRDS(before$ruv_optimization_result, ruv)
  Sys.setFileTime(ruv, Sys.time() + age)
  bus <- do.call(shiny::reactiveValues, c(list(state_manager = WorkflowState$new(audit_enabled = FALSE),
    tab_status = list(normalization = "pending", differential_expression = "locked")), before))
  seen <- character()
  testthat::local_mocked_bindings(withProgress = function(message, value, expr, ...) force(expr),
    incProgress = function(...) invisible(NULL), updateTextAreaInput = function(...) invisible(NULL),
    showNotification = function(ui, ...) { seen <<- c(seen, paste(as.character(ui), collapse = " ")); invisible("n") }, .package = "shiny")
  testthat::local_mocked_bindings(askOmicDaSessionReplace = function(session, message, go) {
    seen <<- c(seen, paste("ASKED", message)); go() })
  shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), bus, paths), {
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
    message("AUL notes: ", paste(seen, collapse = " || "))
    held <- shiny::reactiveValuesToList(bus)
    tag <- paste("prot-rds", age)
    aulStay(tag, held, before)
    message("AUL ", tag, " RUV file there: ", file.exists(ruv), "; manager ", class(held$state_manager)[[1L]])
    manager <- held$state_manager
    object <- if (inherits(manager, "DIAStateAdapter")) getDIAStateReference(manager) else value$current_s4_object
    withDIAStateScope(manager, function() aulWrite(tag, held, paths$source_dir, object, "proteomics"))
    if (inherits(manager, "DIAStateAdapter")) closeDIAStateAdapter(manager)
  })
  expect_true(TRUE)
})

test_that("prot archive", {
  uxfShiny()
  fixture <- uxpExported()
  archive <- uxpHeld(fixture)
  before <- aulA()
  saveRDS(before$ruv_optimization_result, file.path(fixture$paths$source_dir, "ruv_optimization_results.RDS"))
  bus <- do.call(shiny::reactiveValues, c(list(state_manager = WorkflowState$new(audit_enabled = FALSE),
    tab_status = list(normalization = "pending", differential_expression = "locked")), before))
  seen <- character()
  testthat::local_mocked_bindings(withProgress = function(message, value, expr, ...) force(expr),
    incProgress = function(...) invisible(NULL), updateTextAreaInput = function(...) invisible(NULL),
    showNotification = function(ui, ...) { seen <<- c(seen, paste(as.character(ui), collapse = " ")); invisible("n") }, .package = "shiny")
  testthat::local_mocked_bindings(askOmicDaSessionReplace = function(session, message, go) {
    seen <<- c(seen, paste("ASKED", message)); go() })
  shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), bus, fixture$paths), {
    session$setInputs(session_archive_standard = list(datapath = archive, name = basename(archive)))
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
    message("AUL notes: ", paste(seen, collapse = " || "))
    held <- shiny::reactiveValuesToList(bus)
    aulStay("prot-archive", held, before)
    manager <- held$state_manager
    if (inherits(manager, "DIAStateAdapter")) {
      withDIAStateScope(manager, function() aulWrite("prot-archive", held, fixture$paths$source_dir,
        getDIAStateReference(manager), "proteomics"))
      closeDIAStateAdapter(manager)
    }
  })
  expect_true(TRUE)
})

for (omic in c("lipidomics", "metabolomics")) for (route in c("rds", "archive")) local({
  omic <- omic; route <- route
  case <- omicsSessionCase(omic)
  test_that(paste(omic, route), {
    skip_if_not(workflowOwnerCapable())
    paths <- h2Project(case, file.path(withr::local_tempdir(), "a"))
    h2Export(case, paths)
    session <- omicsOwnerSession()
    workflow <- omicsSessionWorkflow(case, paths$source_dir, session, commit = FALSE)
    before <- aulA()
    before$config_list <- list(threshold = 0.5, aaaSection = list(aaa_value = "AAA-setting"))
    before[[case$counts_field]] <- list(n = 99L)
    before$normalization_ui_params <- list(a = "AAA")
    before$itsd_ui_params <- list(a = "AAA")
    for (name in names(before)) workflow[[name]] <- before[[name]]
    chosen <- if (identical(route, "rds")) file.path(paths$source_dir, paste0(case$prefix, "_filtered_session_data_latest.rds"))
    loaded <- h2Load(case, paths, chosen, replace = TRUE, workflow = workflow)
    tag <- paste(omic, route)
    message("AUL ", tag, " status ", loaded$result$status, " notes ", loaded$notes)
    held <- as.list(workflow)
    recorded <- if (identical(route, "rds")) readRDS(chosen)
    message("AUL ", tag, " rds records: ", paste(names(recorded), collapse = ","), " | config is the file's: ",
      identical(held$config_list, recorded$config_list), " | sections ", paste(names(held$config_list), collapse = ","))
    aulStay(tag, held, before)
    aulWrite(tag, held, paths$source_dir, case$object, omic)
    expect_identical(loaded$result$status, "success")
  })
})

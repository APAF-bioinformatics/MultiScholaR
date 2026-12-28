# Probe for the entry-by-entry check of the UX audit, group 1. Not for merging: it states what the app does.

g132bFixture <- function(route, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    utils::capture.output(config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"),
        create_workers = FALSE))
    config$globalParameters$workflow_type <- route
    config$fixture <- object@args$fixture
    object@args <- config
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "g132b", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType(route)
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "g132b fixture"))
    newWorkflowCompletionWorkflow(manager, NULL)
}

g132bQvalue <- function(workflow) {
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function()
        runPeptideQvalueApplyStep(workflow, 0.01, 0.01, TRUE)))
}

g132bRollup <- function(workflow) {
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function() runPeptideRollupApplyStep(workflow)))
}

g132bHistory <- function(workflow) setdiff(as.character(unlist(workflow$state_manager$getHistory())), "initial")

cg1Said <- function() {
    seen <- new.env()
    seen$text <- character()
    seen
}
cg1Text <- function(ui) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(ui), collapse = " ")))

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) test_that(paste("G1-42: Save in a session that holds no table:", omic), {
    root <- withr::local_tempdir()
    dirs <- list(base_dir = root, source_dir = file.path(root, "scripts", omic), integration_dir = file.path(root, "integration"),
        results_dir = file.path(root, "results", omic), results_summary_dir = file.path(root, "results_summary", omic))
    for (d in unlist(dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    input_dir <- file.path(dirs$integration_dir, omic)
    dir.create(input_dir)
    writeLines("{\"earlier\": true}", file.path(input_dir, INTEGRATION_INPUT_MANIFEST))
    writeLines("the study parameters of the finished project", file.path(dirs$source_dir, "study_parameters.txt"))
    bus <- shiny::reactiveValues(tab_status = list(session_summary = "pending"))
    seen <- cg1Said()
    testthat::local_mocked_bindings(omicSummaryNotify = function(message, type = "message", duration = NULL)
        seen$text <- c(seen$text, paste0("[", type, "] ", message)))
    result <- try(utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = stats::setNames(list(dirs), omic), omic_type = omic, experiment_label = "cg1",
            workflow_data = bus, config = omicGuiConfig(omic)$summary), {
            # The state owner of the app itself at the start of a session, before any import.
            workflow_data$state_manager <- createWorkflowSessionOwner(workflow_data, dirs, session, omic_type = omic)
            session$setInputs(experiment_label = "cg1", description = "")
            session$setInputs(save_workflow_args = 1L)
        })))), silent = TRUE)
    cat("\nCG1 G1-42 ", omic, " | input folder after Save: ", if (dir.exists(input_dir)) "KEPT" else "REMOVED",
        " | study_parameters: ", readLines(file.path(dirs$source_dir, "study_parameters.txt"))[1], " | error: ",
        if (inherits(result, "try-error")) trimws(as.character(result)) else "none", "\n", sep = "")
    cat(paste0("CG1 G1-42 ", omic, " said: ", seen$text), sep = "\n")
    expect_true(dir.exists(input_dir))
})

cg1Paths <- function() {
    root <- tempfile("cg1-paths-")
    names <- c("source_dir", "results_dir", "peptide_qc_dir", "protein_qc_dir", "time_dir", "qc_dir", "publication_graphs_dir")
    paths <- stats::setNames(as.list(file.path(root, names)), names)
    for (path in paths) dir.create(path, recursive = TRUE)
    paths
}

cg1Press <- function(server, workflow, inputs, press) {
    seen <- cg1Said()
    testthat::local_mocked_bindings(showModal = function(ui, ...) seen$text <- c(seen$text, paste("ASKED:", cg1Text(ui))),
        showNotification = function(ui, ..., type = "default") {
            seen$text <- c(seen$text, paste0("[", type, "] ", cg1Text(ui)))
            invisible("id")
        }, .package = "shiny")
    bus <- do.call(shiny::reactiveValues, c(as.list(workflow), list(tab_status = list(quality_control = "pending"))))
    args <- list(workflow_data = bus, omic_type = "proteomics", experiment_label = "cg1")
    if ("experiment_paths" %in% names(formals(server))) args$experiment_paths <- cg1Paths()
    before <- g132bHistory(workflow)
    result <- try(utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(server, args = args, {
        do.call(session$setInputs, inputs)
        do.call(session$setInputs, stats::setNames(list(1L), press))
    })))), silent = TRUE)
    list(before = before, after = g132bHistory(workflow), said = seen$text,
        error = if (inherits(result, "try-error")) trimws(as.character(result)) else "none")
}

cg1Steps <- list(
    DIA = list(
        `Intensity Filter` = list("mod_prot_qc_peptide_intensity_server", list(use_strict_mode = FALSE, min_reps_per_group = 1,
            min_groups = 1, intensity_cutoff_percentile = 1), "apply_intensity_filter"),
        `Sample Quality` = list("mod_prot_qc_peptide_sample_server", list(min_peptides_per_sample = 1), "apply_sample_filter"),
        `Replicate Filter` = list("mod_prot_qc_peptide_replicate_server", list(replicate_group_column = "group"),
            "apply_replicate_filter"),
        Imputation = list("mod_prot_qc_peptide_impute_server", list(proportion_missing_values = 0.5, skip_imputation = TRUE),
            "apply_imputation"),
        `IQ Protein Rollup` = list("mod_prot_qc_protein_rollup_server", list(), "apply_iq_rollup")),
    DIA_LIMPA = list(
        `Log2 Matrix` = list("mod_prot_qc_peptide_log2_server", list(), "apply_log2_matrix"),
        `Accession Cleanup` = list("mod_prot_qc_peptide_accession_server", list(delimiter = ";", aggregation_method = "sum"),
            "apply_peptide_accession"),
        `DPC Quantification` = list("mod_prot_qc_protein_dpc_quant_server", list(engine = "limpa", dpc_slope = 0.8, chunk = 500),
            "apply_dpc_quant")))

for (route in names(cg1Steps)) for (step in names(cg1Steps[[route]])) test_that(paste("G1-32: straight from the import,", route, step), {
    spec <- cg1Steps[[route]][[step]]
    out <- cg1Press(get(spec[[1]], envir = asNamespace("MultiScholaR")), g132bFixture(route), spec[[2]], spec[[3]])
    cat("\nCG1 G1-32 ", route, " ", step, " | before: ", paste(out$before, collapse = ">"), " | after: ",
        paste(out$after, collapse = ">"), " | error: ", out$error, "\n", sep = "")
    cat(paste0("CG1 G1-32 ", route, " ", step, " said: ", out$said), sep = "\n")
    # Either the step was not run, or the question came first.
    expect_true(identical(out$before, out$after) || any(grepl("Q-value filter not applied", out$said)))
})

test_that("G1-32: the whole of quality control without the rollup and without the Q-value filter", {
    for (route in names(cg1Steps)) {
        workflow <- g132bFixture(route)
        asked <- FALSE
        for (step in names(cg1Steps[[route]])) {
            spec <- cg1Steps[[route]][[step]]
            out <- cg1Press(get(spec[[1]], envir = asNamespace("MultiScholaR")), workflow, spec[[2]], spec[[3]])
            asked <- asked || any(grepl("ASKED", out$said))
            cat("\nCG1 chain ", route, " ", step, " | after: ", paste(out$after, collapse = ">"), "\n", sep = "")
            cat(paste0("CG1 chain ", route, " ", step, " said: ", out$said), sep = "\n")
        }
        cat("CG1 chain ", route, " | asked at any press: ", asked, "\n", sep = "")
        expect_true(asked || !any(c("protein_s4_created", "protein_dpc_quant") %in% g132bHistory(workflow)))
    }
})

test_that("G1-41: a reopened project with finished results: what the import asks and what the page says", {
    root <- withr::local_tempdir()
    dirs <- list(source_dir = file.path(root, "scripts"), results_dir = file.path(root, "results", "proteomics"))
    for (d in unlist(dirs)) dir.create(d, recursive = TRUE)
    writeLines("x", file.path(dirs$results_dir, "de_proteins_long.tsv"))
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics"))
        cat("CG1 G1-41 ", omic, " page: ", reopenedProjectText(omic, dirs), "\n", sep = "")
    bus <- shiny::reactiveValues(state_manager = WorkflowState$new(audit_enabled = FALSE), tab_status = list())
    cat("CG1 G1-41 an import would ask: ", omicAnalysisExists(bus), "\n", sep = "")
    expect_true(omicAnalysisExists(bus))
})

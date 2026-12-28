# KIT-216 (VAL-175, VAL-179): proteomics session files after enrichment. The tests-only commit (no R/ change): each
# row is written to fail on the base at the value the ticket states (sections 3.0 and 10; the gate ids G1 to G10
# become E1 to E10) and to pass on the fix, or, for the G rows, to hold on both as stated. On the native DIA owner of
# helper-prot-norm-core.R (the "small" recipe, committed as `protein_replicate_filtered`) and its DIA_LIMPA owner.
# Every enrichment is committed through the application's commit, `saveWorkflowEnrichmentState` with the proteomics
# enrichment configuration (ticket P10); its new argument `source` is passed only where the function has it, and a new
# function (`diaEnrichmentProduct`) is called only where it exists, after the base assertions. Lines starting
# `KIT-216` are the evidence of docs/qa/workflow-execution/kit/kit-216/.
#
# Written on staging 16112917 (KIT-215 and KIT-212 merged). E9 (the base-made archives of section 4) is added in a
# second tests-only commit once R1 has made them; with `KIT216_ARCHIVE_OUT` set, the row "R1 archives" writes them.
# G12 runs on DIA only (no LFQ or TMT native owner with a DA among the fixtures); G13 is test-go-propagation.R's.

# --- Helpers copied from test-kit206-prot-norm-export-guard.R (source lines named) --------------------------------

# :14-16, with the normalisation method as an argument.
k216Settings <- function(mode = "skip", norm_method = "quantile") list(norm_method = norm_method, ruv_mode = mode,
    auto_percentage_min = NULL, auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL,
    adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, color_variable = "group", shape_variable = NULL)

k216Aesthetics <- function() list(color_var = "group", shape_var = NULL) # :18

k216Call <- function(fn, args) do.call(fn, args[intersect(names(args), names(formals(fn)))]) # :21

k216Scope <- function(fixture, code) withDIAStateScope(fixture$manager, code) # :23

k216Head <- function(fixture) getDIAStateReference(fixture$manager) # :25

k216Revert <- function(fixture, state) k216Scope(fixture, function() selectDIAStateReference(fixture$manager, state)) # :27

k216Error <- function(code) tryCatch({ # :29-32
    force(code)
    NULL
}, error = function(e) e)

#' The design's contrast on the recipe's groups (control, treated).
k216Contrasts <- data.frame(contrasts = "grouptreated-groupcontrol",
    full_format = "treated_vs_control=grouptreated-groupcontrol", friendly_names = "treated_vs_control",
    stringsAsFactors = FALSE)

#' :35-39, with the full contrasts table.
k216Owner <- function(envir = parent.frame()) {
    fixture <- protNormCoreOwner(envir)
    fixture$workflow$contrasts_tbl <- k216Contrasts
    fixture
}

#' :42-47, with the normalisation method as an argument.
k216Click <- function(fixture, norm, mode = "skip", norm_method = "quantile") {
    protNormCoreQuiet(k216Call(runDIAReferenceNormalization, list(settings = k216Settings(mode, norm_method),
        workflow = fixture$workflow, norm_data = norm, paths = fixture$paths, omic_type = "proteomics",
        experiment_label = "core", post_qc = function(reference) invisible(NULL),
        ruv_qc = function(reference) invisible(NULL), grouping = function() "group", pre_qc = NULL)))
}

#' :50-55.
k216Correlation <- function(fixture, norm, threshold = 0.5, skipped = FALSE) {
    final <- protNormCoreQuiet(runDIAReferenceCorrelation(fixture$workflow, norm, fixture$paths, threshold, skipped,
        "proteomics", "core", if (skipped) function() NULL else function() "group", k216Aesthetics))
    norm$correlation_filtering_complete <- TRUE
    final
}

#' :83-86 (the DA's re-commit of the head's arguments only; no manifest).
k216Da <- function(fixture) protNormCoreQuiet(k216Scope(fixture, function() commitDIADaArguments(fixture$manager,
    list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"), fixture$workflow,
    data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE),
    "Protein.Ids")))

#' :98-103.
k216PassThrough <- function(fixture, norm) protNormCoreQuiet(runDIAReferenceLimpaNormalisationPassThrough(
    k216Settings("covariates"), fixture$workflow, norm, function(reference) invisible(NULL)))

k216RuvCovariates <- function(fixture, norm, mode) protNormCoreQuiet(runDIAReferenceRuvCovariates(list(ruv_mode = mode,
    color_variable = "group", shape_variable = NULL), fixture$workflow, norm, fixture$paths, "proteomics", "core",
    function(reference) invisible(NULL), function() "group"))

#' :113-121.
k216Recorder <- function() {
    seen <- new.env(parent = emptyenv())
    seen$calls <- 0L
    seen$run <- function(workflowData, normData, input, sourceDir) {
        seen$calls <- seen$calls + 1L
        list(exportArtifacts = list(sessionFilename = "recorded"))
    }
    seen
}

#' :125-145, with the tab's normalisation selector as an argument.
k216Export <- function(fixture, norm, mode = "skip", norm_method = "quantile", recorder = NULL) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    log$errors <- list()
    note <- function(ui, type = "default", duration = 5, ...) {
        log$notes <- c(log$notes, sprintf("[%s %s] %s", type, format(duration), paste(as.character(ui), collapse = " ")))
        invisible(NULL)
    }
    quiet <- function(...) invisible(NULL)
    run <- if (is.null(recorder)) function(workflowData, normData, input, sourceDir) runProtNormExportSessionWorkflow(
        workflowData, normData, input, sourceDir, withProgressFn = function(message, value, expr) force(expr),
        incProgressFn = function(...) NULL) else recorder$run
    log$value <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() runProtNormExportObserver(
        list(norm_method = norm_method, ruv_mode = mode), fixture$workflow, norm, fixture$paths,
        runExportSessionWorkflowFn = run, showNotificationFn = note, messageFn = quiet,
        handleExportErrorFn = function(e) {
            log$errors <- c(log$errors, list(e))
            handleProtNormExportError(e, showNotificationFn = note, messageFn = quiet)
        })))
    as.list(log)
}

k216Archives <- function(paths) sort(list.files(paths$source_dir, pattern = "^filtered_session_.*[.]msdia[.]tar$",
    full.names = TRUE)) # :147-148

#' :151-158.
k216Snapshot <- function(paths) {
    read <- function(name) {
        path <- file.path(paths$source_dir, name)
        if (file.exists(path)) readLines(path, warn = FALSE) else NULL
    }
    list(archives = k216Archives(paths), latest = read("filtered_session_latest.json"),
        summary = read("filtered_session_summary.txt"))
}

# --- New helpers ---------------------------------------------------------------------------------------------------

k216Text <- function(x) if (is.null(x) || !length(x)) "<none>" else paste(format(x), collapse = ",")

#' A DA on the head (`runDIAReferenceDaAnalysis`, as helper-go-propagation.R:151-156, without its publication): the
#' head's arguments re-committed and the accepted manifest on the head (`snapshot$da_results`).
k216RealDa <- function(fixture, q = 0.05) {
    da_data <- new.env(parent = emptyenv())
    da_data$current_s4_object <- k216Scope(fixture, function() getDIAStateReference(fixture$manager))
    da_data$contrasts_available <- k216Contrasts$contrasts
    protNormCoreQuiet(runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = q,
        treat_lfc_cutoff = 0), da_data, fixture$workflow, fixture$paths, contrasts = k216Contrasts, publish = FALSE))
}

#' KIT-206's enrichment object (:91-93) on the recipe's contrast.
k216EnrichmentResults <- function() methods::new("EnrichmentResults",
    contrasts = tibble::tibble(contrasts = "grouptreated-groupcontrol"),
    enrichment_data = list(`grouptreated-groupcontrol` = list(up = data.frame(term_id = "GO:0008150", p_value = 0.01))),
    enrichment_plots = list(), enrichment_plotly = list(), enrichment_summaries = list())

#' KIT-215's `not_tested` row shape (`diaEnrichmentNoIdentifiers`), committed in the record's config.
k216NotTested <- data.frame(comparison = "treated_vs_control", contrast = "grouptreated-groupcontrol", direction = "up",
    proteins = 3L, route = "gprofiler", reason = "no_gene_name", stringsAsFactors = FALSE)

#' A completed enrichment through the application's commit (`saveWorkflowEnrichmentState`, the proteomics enrichment
#' configuration), its DA manifest's source passed where the function takes it. The commit's own result.
k216Enrich <- function(fixture, manifest = NULL, q_cutoff = 0.05, not_tested = NULL) {
    parameters <- list(selected_contrast = "treated_vs_control", up_cutoff = 0, down_cutoff = 0, q_cutoff = q_cutoff,
        organism_taxid = "9606")
    declared <- list(taxon_id = "9606", up_cutoff = 0, down_cutoff = 0, q_cutoff = q_cutoff, correction_method = "gSCS")
    saved <- protNormCoreQuiet(k216Scope(fixture, function() k216Call(saveWorkflowEnrichmentState, list(
        workflow = fixture$workflow, config = omicGuiConfig("proteomics")$enrichment, results = k216EnrichmentResults(),
        declared = declared, method = list(method = "gprofiler", supported = TRUE), parameters = parameters,
        pathway_dir = file.path(fixture$root, "pathway"), source = manifest$source, not_tested = not_tested))))
    expect_true(isTRUE(saved$saved), info = paste("enrichment commit:", k216Text(saved$warning)))
    invisible(saved)
}

#' One archive opened into a private folder: its recorded current state and statements, the stored state names and the
#' enrichment marker; or the error Open raised.
k216Open <- function(path) {
    root <- tempfile("k216-archive-")
    dir.create(root)
    imported <- tryCatch(protNormCoreQuiet(openDIANativeSession(path, root)), error = function(e) e)
    if (inherits(imported, "error")) return(list(error = imported))
    on.exit(closeDIAStateAdapter(imported$manager), add = TRUE)
    snapshot <- imported$manager$.context$snapshot
    list(error = NULL, state = imported$metadata$r6_current_state_name,
        normalization_method = imported$metadata$normalization_method, ruv_mode = imported$metadata$ruv_mode,
        ruv_applied = imported$metadata$ruv_applied, checkpoint_kind = imported$metadata$checkpoint_kind,
        output_policy = imported$metadata$output_policy,
        correlation = imported$extra_references$correlation_filtered$entity_id, stored = names(snapshot$states),
        marker = snapshot$enrichment_results)
}

#' KIT-206's `k206Reopen` (:178-199): the archive opened into a new owner and project by the package's own path
#' (`openDIANativeSession`, `adoptDIANativeSession`, as Load Filtered Session does), then the tab's restore with the
#' selector's updates recorded. The stage that raised, if any.
k216Reopen <- function(archive, envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = envir)
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"),
        protein_qc_dir = file.path(root, "results", "proteomics", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "proteomics", "peptide_qc"))
    paths$publication_graphs_dir <- file.path(root, "results", "proteomics", "publication_graphs")
    paths$time_dir <- file.path(paths$publication_graphs_dir, "filtering_qc")
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$qc_params <- list()
    out <- list(error = NULL, stage = "none", selected = character(), root = root)
    imported <- tryCatch(protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir)), error = function(e) e)
    if (inherits(imported, "error")) return(utils::modifyList(out, list(error = imported, stage = "open")))
    view <- NULL
    adopted <- k216Error(view <- protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir,
        paths)))
    if (!is.null(adopted)) {
        try(closeDIAStateAdapter(imported$manager), silent = TRUE)
        return(utils::modifyList(out, list(error = adopted, stage = "adopt")))
    }
    withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    norm <- new.env(parent = emptyenv())
    updates <- character()
    testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, label = NULL, choices = NULL,
        selected = NULL) {
        updates <<- c(updates, paste0(inputId, "=", k216Text(selected)))
        invisible(NULL)
    }, .package = "shiny")
    restored <- k216Error(protNormCoreQuiet(restoreProtNormTabState(NULL, workflow, norm)))
    out$error <- restored
    out$stage <- if (is.null(restored)) "none" else "restore"
    out$selected <- updates
    out$view <- view
    out$fixture <- list(manager = workflow$state_manager, workflow = workflow, paths = paths, root = root)
    out$norm <- norm
    out
}

k216Dirs <- function(fixture) list(proteomics = c(fixture$paths, list(integration_dir = file.path(fixture$root,
    "integration"), base_dir = fixture$root)))

k216Input <- function(fixture) file.path(fixture$root, "integration", "proteomics")

#' "Save Workflow Arguments" in process (KIT-206 E11b's harness, :637-653): the notices with their type and duration,
#' `done`, `failed`, and the parameters writer and the record writer recorded (each writes its file).
k216Save <- function(fixture, dirs = k216Dirs(fixture)) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    seen$types <- character()
    seen$persistent <- logical()
    seen$failed <- list()
    seen$done <- list()
    seen$args <- list()
    seen$records <- 0L
    protNormCoreQuiet(saveWorkflowSummaryParameters(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs,
        "proteomics", "k216", "d", notify = function(message, type = NULL, duration = NULL) {
            seen$notes <- c(seen$notes, as.character(message))
            seen$types <- c(seen$types, k216Text(type))
            seen$persistent <- c(seen$persistent, is.null(duration))
            invisible(NULL)
        }, done = function(saved) seen$done <- c(seen$done, list(saved)),
        failed = function(error) seen$failed <- c(seen$failed, list(error)),
        createWorkflowArgsFn = function(...) {
            args <- list(...)
            seen$args <- c(seen$args, list(args))
            path <- file.path(args$source_dir_path, "study_parameters.txt")
            writeLines("KIT-216 study parameters", path)
            path
        }, writeAnalysisRecordFn = function(manager, path) {
            seen$records <- seen$records + 1L
            writeLines("{}", path)
            invisible(path)
        }, catFn = function(...) NULL))
    as.list(seen)
}

k216SaveLine <- function(case, fixture, seen, extra = "") cat(sprintf(
    "KIT-216 %s head=%s notes=%s types=%s done=%d failed=%s args=%d records=%d input=%s%s\n", case,
    fixture$manager$current_state, paste(seen$notes, collapse = " | "), paste(seen$types, collapse = ","),
    length(seen$done), if (length(seen$failed)) class(seen$failed[[1L]])[[1L]] else "none", length(seen$args),
    seen$records, file.exists(file.path(k216Input(fixture), "integration_input.json")), extra))

#' "Generate Report" in process with a recorded render (KIT-207 E8's harness, test-kit207-summary-head-guard.R:509-526).
k216Report <- function(fixture, dirs = k216Dirs(fixture)) {
    calls <- new.env(parent = emptyenv())
    calls$render <- 0L
    calls$notes <- character()
    notify <- function(message, type, duration) calls$notes <- c(calls$notes, paste0("[", type, "] ", message))
    protNormCoreQuiet(utils::capture.output(renderWorkflowSummaryReport(omicGuiConfig("proteomics")$summary,
        fixture$workflow, dirs, "proteomics", "k216", notify = notify, progress = function(...) NULL,
        renderFn = function(omic_type, experiment_label, rmd_filename) {
            calls$render <- calls$render + 1L
            path <- file.path(fixture$root, "k216-report.html")
            writeLines("KIT-216 report", path)
            path
        }, exportRecordFn = function(...) invisible(NULL), downloadFileFn = function(url, destfile, ...) {
            writeLines("KIT-216 template", destfile)
            invisible(0L)
        }, catFn = function(...) NULL)))
    as.list(calls)
}

#' "Export Session State" in process (KIT-207 E8's harness, :530-536): the notices and the files written.
k216SessionState <- function(fixture, dirs = k216Dirs(fixture)) {
    notes <- character()
    protNormCoreQuiet(utils::capture.output(writeWorkflowSummarySessionState(omicGuiConfig("proteomics")$summary,
        fixture$workflow, dirs, "proteomics", "k216", "", values = list(workflow_args_saved = FALSE,
            files_copied = FALSE, report_generated = FALSE, report_path = NULL),
        notify = function(message, type, duration) notes <<- c(notes, paste0("[", type, "] ", message)))))
    list(notes = notes, files = list.files(fixture$paths$source_dir, "^session_state_.*[.]RDS$", full.names = TRUE))
}

#' The proteomics Summary guard's condition on the current head, or NULL when it passes.
k216Guard <- function(fixture) k216Error(assertWorkflowSummaryHeadFinal(fixture$workflow, "proteomics"))

#' The record's enrichment steps.
k216EnrichmentSteps <- function(fixture) {
    record <- buildWorkflowAnalysisRecord(fixture$manager)
    Filter(function(step) identical(step$operation, "enrichment"), record$steps)
}

#' Normalise (RUV skip), apply the correlation filter (0.5): the default path's table.
k216Normalised <- function(envir = parent.frame()) {
    fixture <- k216Owner(envir)
    norm <- new.env(parent = emptyenv())
    k216Click(fixture, norm, "skip")
    k216Correlation(fixture, norm, 0.5)
    list(fixture = fixture, norm = norm)
}

#' Where the fix's `diaEnrichmentProduct` exists: the head has no current enrichment product.
k216ExpectNoProduct <- function(fixture, case) {
    if (exists("diaEnrichmentProduct", mode = "function")) expect_null(diaEnrichmentProduct(fixture$manager), info = case)
}


audRun <- function(term) methods::new("EnrichmentResults", contrasts = tibble::tibble(contrasts = "treated_vs_control"),
    enrichment_data = list(treated_vs_control = list(up = list(result = data.frame(term_id = term, term_name = term,
        p_value = 0.001, significant = TRUE)), down = NULL)), enrichment_plots = list(), enrichment_plotly = list(),
    enrichment_summaries = list())
audEnrich <- function(fixture, manifest, results, q, folder, method) {
    parameters <- list(selected_contrast = "treated_vs_control", up_cutoff = 0, down_cutoff = 0, q_cutoff = q, organism_taxid = "9606")
    saved <- protNormCoreQuiet(k216Scope(fixture, function() k216Call(saveWorkflowEnrichmentState, list(
        workflow = fixture$workflow, config = omicGuiConfig("proteomics")$enrichment, results = results,
        declared = list(taxon_id = "9606", up_cutoff = 0, down_cutoff = 0, q_cutoff = q, correction_method = "gSCS"),
        method = list(method = method, supported = TRUE), parameters = parameters, pathway_dir = folder, source = manifest$source))))
    expect_true(isTRUE(saved$saved))
    entry <- results@enrichment_data[[1L]]$up
    table <- if (isS4(entry)) entry@result else entry$result
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    readr::write_tsv(table, file.path(folder, "treated_vs_control_up_enrichment_results.tsv"))
}
test_that("AUD B: a session of run 1 loaded over run 2's tables", {
    q <- k216Normalised(); fixture <- q$fixture
    folder <- file.path(fixture$root, "pathway")
    manifest <- k216RealDa(fixture)
    audEnrich(fixture, manifest, audRun("GO:RUN1"), 0.05, folder, "gprofiler2")
    seen <- k216Export(fixture, q$norm)
    cat("\nAUD export notes:", paste(seen$notes, collapse = " | "), "\n")
    archive <- utils::tail(k216Archives(fixture$paths), 1L)
    audEnrich(fixture, manifest, audRun("GO:RUN2"), 0.01, folder, "clusterprofiler")
    paths <- c(fixture$paths, list(pathway_dir = folder))
    session <- new.env(); session$userData <- new.env()
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE); workflow$qc_params <- list()
    imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
    view <- tryCatch(protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths)), error = function(e) e)
    if (inherits(view, "error")) { cat("AUD adopt:", class(view)[[1L]], conditionMessage(view), "\n"); return(fail("adopt")) }
    cat("AUD moved:", k216Text(view$moved_aside_note), "\n")
    cat("AUD file on disk:", readLines(file.path(folder, "treated_vs_control_up_enrichment_results.tsv")), sep = "\n")
    cat("AUD missing:", k216Text(workflowEnrichmentMissingFiles(list(state_manager = workflow$state_manager), "proteomics", folder)), "\n")
    held <- workflowEnrichmentUnheld(list(state_manager = workflow$state_manager), "proteomics", folder)
    cat("AUD other:", k216Text(held$other), "\n")
    audEnrich2 <- audRun("GO:RUN1")@enrichment_data[[1L]]$up$result
    readr::write_tsv(audEnrich2, file.path(folder, "treated_vs_control_up_enrichment_results.tsv"))
    cat("AUD own table, missing:", k216Text(workflowEnrichmentMissingFiles(list(state_manager = workflow$state_manager), "proteomics", folder)), "\n")
    audEnrich2$significant <- FALSE
    readr::write_tsv(audEnrich2, file.path(folder, "treated_vs_control_up_enrichment_results.tsv"))
    cat("AUD same terms, other cutoff flag, missing:", k216Text(workflowEnrichmentMissingFiles(list(state_manager = workflow$state_manager), "proteomics", folder)), "\n")
    record <- file.path(fixture$root, "analysis_record.json")
    writeWorkflowAnalysisRecord(workflow$state_manager, record)
    got <- workflowRecordReportParameters(record, list(), list())
    cat("AUD report settings:", got$ui_enrichment_database_source, got$ui_enrichment_q_value_cutoff, "\n")
    expect_true(TRUE)
})
test_that("AUD A: clusterProfiler tables without a significant term", {
    q <- k216Normalised(); fixture <- q$fixture
    folder <- file.path(fixture$root, "pathway")
    manifest <- k216RealDa(fixture)
    table <- data.frame(ID = "GO:1", Description = "a", GeneRatio = "1/5", BgRatio = "10/90", pvalue = 0.6, p.adjust = 0.8,
        qvalue = 0.8, geneID = "x", Count = 1L)
    result <- audRun("x")
    result@enrichment_data <- list(treated_vs_control = list(up = methods::new(methods::getClass("enrichResult", where = asNamespace("enrichit")),
        result = table, pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.05), down = NULL))
    audEnrich(fixture, manifest, result, 0.05, folder, "clusterprofiler")
    cat("\nAUD A copied by name:", k216Text(workflowEnrichmentCurrentFiles(list(state_manager = fixture$manager), "proteomics")), "\n")
    unlink(list.files(folder, full.names = TRUE))
    cat("AUD A missing after the table is gone:", k216Text(workflowEnrichmentMissingFiles(list(state_manager = fixture$manager), "proteomics", folder)), "\n")
    expect_true(TRUE)
})

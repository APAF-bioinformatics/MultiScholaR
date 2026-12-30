# Probe, not for merge. Phase "make" (old code): a proteomics design without comparisons, the differential analysis run,
# the session exported. Phase "open" (new code): the session opened; what it says, what Copy and the report write.
phase <- commandArgs(TRUE)[[1L]]
keep <- commandArgs(TRUE)[[2L]]
tree <- commandArgs(TRUE)[[3L]]
suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE))
library(testthat)
definitions <- function(files) {
    for (file in files) for (e in parse(file.path(tree, "tests", "testthat", file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, globalenv())
    }
}
definitions(c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-kit273-limpa-ruv-delivery.R"))
say <- function(...) cat("PROBE", ..., "\n")
settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)

if (identical(phase, "make")) {
    fixture <- k273Owner("DIA", globalenv())
    fixture$manager$saveState("protein_replicate_filtered",
        makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small")), list(), "source")
    fixture$workflow$contrasts_tbl <- NULL
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    design <- fixture$workflow$design_matrix
    paths <- fixture$paths
    paths$da_output_dir <- paths$da_output_dir %||% file.path(dirname(paths$protein_qc_dir), "da_proteins")
    manager <- fixture$workflow$state_manager
    made <- protNormCoreQuiet(withDIAStateScope(manager, function() {
        data <- new.env(parent = emptyenv())
        data$current_s4_object <- getDIAStateReference(manager)
        data$contrasts_available <- utils::combn(paste0("group", unique(design$group)), 2L,
            function(x) paste0(x[[1L]], "-", x[[2L]]))
        manifest <- runDIAReferenceDaAnalysis(settings, data, fixture$workflow, paths)
        list(comparisons = manifest$contrasts$contrasts, marked = manifest$comparisons_generated,
            tables = lapply(manifest$results, function(result) as.data.frame(materializeDIATable(manager$.context,
                result$tables$da_proteins_long, result$columns))))
    }))
    uxaExport(fixture, norm)
    archive <- list.files(paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    say("made comparisons:", paste(made$comparisons, collapse = ", "), "| marked as every pair:", !is.null(made$marked))
    dir.create(keep, recursive = TRUE, showWarnings = FALSE)
    file.copy(archive, file.path(keep, "session.msdia.tar"))
    saveRDS(list(made = made, design = design, paths = paths), file.path(keep, "made.rds"))
} else {
    definitions("test-ux-fix2-session-prot.R")
    old <- readRDS(file.path(keep, "made.rds"))
    root <- tempfile("opened-")
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"),
        protein_qc_dir = file.path(root, "results", "proteomics", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "proteomics", "peptide_qc"),
        publication_graphs_dir = file.path(root, "results", "proteomics", "publication_graphs"),
        da_output_dir = file.path(root, "results", "proteomics", "da_proteins"),
        results_summary_dir = file.path(root, "results_summary", "proteomics"),
        pathway_dir = file.path(root, "results", "proteomics", "pathway_enrichment"),
        time_dir = file.path(root, "results", "proteomics", "time"),
        qc_dir = file.path(root, "results", "proteomics", "qc"),
        feature_qc_dir = file.path(root, "results", "proteomics", "feature_qc"),
        results_dir = file.path(root, "results", "proteomics"), base_dir = root)
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- protNormCoreQuiet(openDIANativeSession(file.path(keep, "session.msdia.tar"), paths$source_dir))
    view <- protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths, replace = TRUE))
    say("opened; saved comparisons in the session:", NROW(view$contrasts_tbl), "| notes:", paste(attr(view, "note"), view$note))
    manager <- workflow$state_manager
    workflow$contrasts_tbl <- view$contrasts_tbl
    workflow$design_matrix <- view$design_matrix
    workflow$config_list <- view$config_list
    held <- withWorkflowStateScope(manager, function() {
        reference <- manager$.context$snapshot$da_results
        if (!isSavedWorkflowReference(reference)) return(NULL)
        manifest <- resolveWorkflowStateValue(manager$.context, reference)
        list(manifest = manifest, tables = lapply(manifest$results, function(result) as.data.frame(materializeDIATable(
            manager$.context, result$tables$da_proteins_long, result$columns))))
    })
    say("results in the opened session:", !is.null(held))
    if (!is.null(held)) {
        say("comparisons:", paste(held$manifest$contrasts$contrasts, collapse = ", "))
        say("tables identical to the ones made:", identical(held$tables, old$made$tables))
    }
    say("status of the results:", workflowDaResultStatus(manager))
    run <- workflowDaComparisons(workflow)
    say("comparisons of the run as Copy and report read them:", paste(run$contrasts, collapse = ", "))
    text <- diaDaContrastsView(NULL, list(contrasts_none = protDaNoComparisonText()))
    say("list on the page:", gsub("\n", " / ", daAllPairsNote(text, held$manifest, TRUE)))
    attempt <- function(what, code) tryCatch(code, error = function(e) say(what, "STOPPED:", conditionMessage(e)))
    project_dirs <- list(proteomics = paths)
    assign("project_dirs", project_dirs, envir = globalenv())
    attempt("copy", {
        notes <- character()
        result <- copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, workflow, project_dirs, "proteomics",
            "old", "old project", TRUE, function(text, ...) notes <<- c(notes, text), catFn = function(...) NULL)
        say("copy error:", paste(result$error %||% "none"), "| notes:", paste(notes, collapse = " | "))
        files <- list.files(paths$results_summary_dir, recursive = TRUE)
        say("copied files:", paste(files, collapse = ", "))
        for (file in list.files(paths$results_summary_dir, "contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)) {
            say("contrasts_tbl.tab:", paste(readLines(file), collapse = " / "))
        }
    })
}

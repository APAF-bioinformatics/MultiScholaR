# audit tooling: a saved project's record replayed on a copy cut to its design; the final table and the analysis compared by value
replay_check <- function(source_dir, label, binding, record_file = NULL) {
  api <- function(name) get(name, asNamespace("MultiScholaR")); say <- function(...) cat("REPLAY", label, "|", paste(...), "\n")
  tryCatch(suppressMessages({
    kit <- new.env(parent = globalenv()); sys.source(file.path(package, "tools", "profiling", "workflow_kit.R"), kit)
    work <- tempfile("replay"); dir.create(work); for (n in c("origin", "copy")) { dir.create(file.path(work, n)); stopifnot(system2("cp", c("-a", shQuote(file.path(source_dir, ".")), shQuote(file.path(work, n)))) == 0L) }
    stores <- list.files(file.path(work, "origin"), "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)
    stores <- stores[order(file.mtime(file.path(dirname(stores), "dia-state-head.rds")), decreasing = TRUE)]; say("stores", length(stores))
    origin_root <- dirname(dirname(stores[[1L]])); copy_root <- file.path(work, "copy", substring(origin_root, nchar(file.path(work, "origin")) + 2L))
    open <- function(root) { id <- api("readSavedStoreIdentity")(file.path(root, ".workflow-entities", "store.json")); api("newDIAStateAdapter")(api("newWorkflowEntityStore")(root, id$project_id, id$workflow_id), reopen = TRUE) }
    look <- function(manager) {
      state <- manager$current_state; object <- api("readWorkflowOmicsState")(binding, manager, state); snapshot <- manager$.context$snapshot
      da <- snapshot$da_results; if (!is.null(da) && api("isSavedWorkflowReference")(da)) da <- api("resolveWorkflowStateValue")(manager$.context, da)
      list(state = state, history = unlist(snapshot$state_history), data = lapply(methods::slot(object, binding$data_slot), as.data.frame), runs = as.character(as.data.frame(object@design_matrix)$Run),
        da = if (length(da)) lapply(api("readWorkflowOmicsDaResults")(binding, manager, da)$per_assay_results, as.data.frame))
    }
    manager <- open(origin_root); json <- file.path(work, "record.json"); api("writeWorkflowAnalysisRecord")(manager, json); before <- look(manager); api("closeDIAStateAdapter")(manager)
    record <- jsonlite::read_json(json, simplifyVector = FALSE); if (!is.null(record_file)) file.copy(json, record_file, overwrite = TRUE)
    record$steps <- Filter(function(step) !identical(step$operation, "enrichment"), record$steps)
    for (step in record$steps) if (grepl("normalized|ruv_corr|correlation_filt|norm_complete", step$state)) say("step", step$state, step$operation, "result", substr(step$result_entity_id, 1, 6), "input", substr(paste(unlist(step$input_entity_ids), collapse = ","), 1, 6), if (grepl("pearson", step$operation)) paste("threshold", api("workflowReplayCorrelationThreshold")(step)))
    files <- list.files(file.path(work, "origin"), recursive = TRUE, full.names = TRUE); files <- files[file.size(files) < 5e7]; sums <- vapply(files, function(f) digest::digest(file = f, algo = "sha256"), "")
    inputs <- list(); for (input in record$inputs) { hit <- names(sums)[sums == (input$sha256 %||% "")]; if (length(hit)) inputs[[input$role]] <- hit[[1L]] else say("input without file:", input$role) }
    prepared <- kit$kitPrepareReplayProject(copy_root, vapply(record$steps[1:2], function(s) s$state, ""), api)
    paths <- lapply(stats::setNames(nm = c("source_dir", "lipid_qc_dir", "metabolite_qc_dir", "da_output_dir", "publication_graphs_dir", "integration_dir", "results_summary_dir")), function(n) { p <- file.path(work, "paths", n); dir.create(p, recursive = TRUE); p })
    dir.create(file.path(work, "scratch")); warned <- character()
    value <- withCallingHandlers(api("replayWorkflowAnalysisRecord")(record, prepared, inputs, paths, file.path(work, "scratch")), warning = function(w) { if (inherits(w, "workflow_replay_correlation_skip")) warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
    manager <- open(prepared); after <- look(manager); api("closeDIAStateAdapter")(manager)
    say("steps", paste(vapply(record$steps, function(s) s$state, ""), collapse = " ")); say("head", before$state, "/", after$state)
    say("samples", length(before$runs), "/", length(after$runs), "missing values", sum(is.na(unlist(before$data))), "/", sum(is.na(unlist(after$data))))
    say("TABLE equal", identical(before$data, after$data), "| within 1e-9", isTRUE(all.equal(before$data, after$data, tolerance = 1e-9)), "| samples equal", identical(before$runs, after$runs))
    say("DA held", !is.null(before$da), "/", !is.null(after$da), "| DA equal", identical(before$da, after$da), "| within 1e-9", isTRUE(all.equal(before$da, after$da, tolerance = 1e-9)))
    say("STATEMENT", value$correlation_statement %||% "<none>"); say("warnings", length(warned))
  }), error = function(e) say("ERROR", class(e)[[1L]], conditionMessage(e)))
}

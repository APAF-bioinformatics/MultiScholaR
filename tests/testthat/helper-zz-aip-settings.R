# Audit probe only (never merged): the same file imported again with other settings, with unsaved work on the Design page.
aipSettings <- function(lane_id, base, variants, psm = FALSE) {
  steps0 <- guiEntrySteps; p <- "setup_import-"; b <- "design_matrix-builder-"; lane0 <- guiEntryLane(lane_id); tool <- lane0$import_tool
  import <- function(api, v) {
    set <- function(l) if (length(l)) api$set(stats::setNames(l, paste0(p, names(l))))
    api$upload(paste0(p, "search_results_standard"), v$file); api$upload(paste0(p, "fasta_file_standard"), v$fasta)
    set(list(format_override = if (psm) "auto" else tool)); set(v$set); aipClick <<- aipClick + 1L
    set(stats::setNames(list(aipClick), if (psm) "psm_confirm" else "process_data")); api$session$flushReact()
    for (a in v$answer) { if (is.list(a)) set(a) else { aipClick <<- aipClick + 1L; set(stats::setNames(list(aipClick), a)) }; api$session$flushReact() }
  }
  look <- function(api) {
    f <- aipFields(api); root <- api$session$rootScope()
    fac <- gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(unlist(tryCatch(root$getOutput(paste0("proteomics_workflow-", b, "available_factors_display")), error = function(e) conditionMessage(e))), collapse = " ")))
    d <- withDIAStateScope(shiny::isolate(api$workflow_data$state_manager), function() as.data.frame(resolveDIAOwnedValue(shiny::isolate(api$workflow_data$data_tbl), shiny::isolate(api$workflow_data$state_manager))))
    ref <- tryCatch({ r <- shiny::isolate(getWorkflowReactiveReference(api$workflow_data$data_tbl)); r$entity_id %||% "resident" }, error = function(e) "?")
    list(fields = f, factors = trimws(fac), runs = api$choices(paste0(b, "selected_runs")), rows = nrow(d), hash = rlang::hash(d), tableRuns = sort(unique(as.character(d$Run))))
  }
  steps <- list(guiEntryStep("start", "setup", function(api) {
    api$defaults(mod_prot_import_ui, "setup_import")
    v <- base(api); if (!psm) api$defaults(function(id) buildProtImportFormatSpecificOptionsUi(tool, shiny::NS(id)), "setup_import")
    import(api, v); x <- look(api); aipSay(lane_id, " first import: rows ", x$rows, " runs ", paste(x$tableRuns, collapse = ","), " | ", substr(aipText(api), 1L, 200L)) }))
  for (n in names(variants)) local({ name <- n; v <- variants[[name]]
    steps <<- c(steps, list(guiEntryStep(paste0("v", length(steps)), "design", function(api) {
      import(api, base(api)); aipUnsaved(api); mark <- paste0("NEW", aipClick); x0 <- look(api)
      w <- base(api); if (is.function(v)) w <- v(api, w) else for (k in names(v)) w[[k]] <- if (k == "set") utils::modifyList(w$set, v$set) else v[[k]]
      import(api, w); x1 <- look(api)
      same <- identical(x0$hash, x1$hash); kept <- grepl(mark, x1$factors, fixed = TRUE)
      aipSay(lane_id, " [", name, "] entry shown before ", grepl(mark, x0$factors, fixed = TRUE), " | table identical ", same, " (rows ", x0$rows, "->", x1$rows, ", runs ", length(x0$tableRuns), "->", length(x1$tableRuns), ") | entry kept ", kept,
        " | page runs = table runs ", setequal(x1$runs[nzchar(x1$runs)], x1$tableRuns), " | fields changed: ", paste(aipDiff(x0$fields, x1$fields), collapse = ","), " | ", if (kept && !same) "STALE " else "", substr(aipText(api), 1L, 260L)) }))) })
  f <- guiEntryRunLane; e <- new.env(parent = environment(f)); e$guiEntrySteps <- function(lane) steps; environment(f) <- e
  rec <- f(lane_id); testthat::expect_length(rec$steps, length(steps))
}
aipWrite <- function(api, name, t) { f <- file.path(api$inputs$root, name); utils::write.table(t, f, sep = "\t", row.names = FALSE, quote = FALSE); f }
aipSeed <- function(api) utils::read.delim(file.path(api$inputs$dir, api$inputs$lane$seed_file), check.names = FALSE)
aipF <- function(api) file.path(api$inputs$dir, api$inputs$lane$fasta_file)

# audit tooling: Quality Control done again after a Reset, then a run with fewer steps: history, line, record
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); sink(file.path(normalizePath(out), "line.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat)
trial <- function(manager, history = unlist(manager$.context$snapshot$state_history)) {
    history <- as.character(history)
    snapshot <- manager$.context$snapshot
    resets <- intersect(vapply(omicsDeclarationBindings(), function(binding) paste0(binding$prefix, "_reset"), character(1)),
        names(snapshot$states))
    if (!length(resets)) return(history)
    line <- character()
    state <- snapshot$current_state
    seen <- character()
    unfound <- NULL
    while (is.character(state) && length(state) == 1L && !is.na(state) && !state %in% seen) {
        seen <- c(seen, state)
        if (state %in% resets) {
            source <- workflowResetSource(manager, state)
            if (is.null(source)) {
                unfound <- workflowLineRecord(manager, state)
                break
            }
            state <- source
            next
        }
        record <- workflowLineRecord(manager, state)
        if (is.null(record)) break
        line <- c(state, line)
        # A saved design starts from the imported table: what it was saved over did not make it.
        if (grepl("_raw_data_s4$", state)) break
        state <- workflowParentState(manager, state, record)
    }
    # trial: the walk met a name again, so what it names now is a later table; with a Reset held, only what can be shown
    if (is.null(unfound) && is.character(state) && length(state) == 1L && state %in% seen && any(resets %in% history)) unfound <- list(data = NULL)
    if (!is.null(unfound)) return(c(workflowLineShown(manager, c(list(unfound), lapply(line,
        function(name) workflowLineRecord(manager, name))), c(line, resets)), line))
    if (!length(line)) return(history)
    # What lies before the earliest state reached (the `initial` placeholder) is kept.
    start <- match(line[[1L]], history)
    before <- if (is.na(start)) character() else history[seq_len(start - 1L)]
    c(setdiff(before, c(line, resets)), line)
}
environment(trial) <- asNamespace("MultiScholaR"); assignInNamespace("workflowLineHistory", trial, "MultiScholaR"); assign("workflowLineHistory", trial, globalenv())
setwd("tests/testthat")
for (e in parse("test-ux-fix2-record-line.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && !identical(e[[2]], as.name("borrowed"))) eval(e, globalenv())
ops <- function(o) vapply(buildWorkflowAnalysisRecord(o)$steps, function(s) paste0(s$operation, "<", s$state), "")
show <- function(o) { r <- buildWorkflowAnalysisRecord(o); cat("  hist:", tail(unlist(o$.context$snapshot$state_history), 14), "\n  ops :", ops(o), "\n"); invisible(r) }
test_that("x", {
 local_edition(3)
 for (omic in c("lipidomics", "metabolomics")) for (again in c("d,f", "d,f,d,f", "d,f,d", "f,d,f", "d,d", "i,d,f,i,d,f", "d,f,U,U", "f,f", "d,f,d,f,d,f")) {
  cat("=====", omic, again, "\n"); try({
  p <- lineProject(omic); px <- p$prefix; config <- p$workflow$config_list; lip <- px == "lipid"
  lineRun(p, lineSettings()); lineReset(p)
  for (s in strsplit(again, ",")[[1]]) lineQuiet(switch(s,
   i = (if (lip) runLipidReferenceIntensityFilter else runMetabReferenceIntensityFilter)(p$owner, 1, 0.5, config, hydrate = FALSE),
   d = (if (lip) runLipidReferenceDuplicateResolution else runMetabReferenceDuplicateResolution)(p$owner, config, hydrate = FALSE),
   f = commitWorkflowOmicsStoreStep(p$owner, paste0(px, "_qc_finalize"), paste0(px, "_qc_complete"), config, "QC processing complete - ready for normalization"),
   U = lineUndo(p$owner, omic), run = lineRun(p, lineSettings(ruv = TRUE)),
   R = { p$start <- getWorkflowStateReference(p$owner, paste0(px, "_qc_complete")); lineReset(p) }))
  cat(" after QC again\n"); show(p$owner)
  if (grepl("_reset$|_raw_data_s4$|_filtered$|_resolved$|_complete$", p$owner$current_state)) {
   lineRun(p, lineSettings(ruv = FALSE, correlation = FALSE)); cat(" run without RUV, Skip\n"); r <- show(p$owner)
   d <- r$ruv_diagnostics; cat("  diagnostics:", names(d), "\n")
   bad <- grep("ruv|pearson|reset", ops(p$owner), value = TRUE); miss <- setdiff(paste0(px, c("_raw_data_s4", "_intensity_filtered", "_duplicates_resolved", "_qc_complete", "_itsd_norm", "_log2", "_normalized", "_norm_complete")), sub(".*<", "", ops(p$owner)))
   cat("  UNDONE LISTED:", bad, "| MISSING:", miss, "| legacy:", grep("legacy", ops(p$owner), value = TRUE), "\n")
   for (u in 1:12) { if (is.null(lineUndo(p$owner, omic))) break; cat("  undo", u, sub("^[a-z]+_", "", p$owner$current_state), ":", sub(".*<[a-z]+_", "", ops(p$owner)), "\n") }
  } })
 }
})

# audit tooling: Quality Control done again after a Reset, then a run with fewer steps: history, line, record
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); sink(file.path(normalizePath(out), "line.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat)
setwd("tests/testthat")
for (e in parse("test-ux-fix2-record-line.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && !identical(e[[2]], as.name("borrowed"))) eval(e, globalenv())
ops <- function(o) vapply(buildWorkflowAnalysisRecord(o)$steps, function(s) paste0(s$operation, "<", s$state), "")
for (e in parse("test-ux-fix2-record-undo.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
show <- function(o) { r <- buildWorkflowAnalysisRecord(o); cat("  hist:", tail(unlist(o$.context$snapshot$state_history), 14), "\n  ops :", ops(o), "\n"); invisible(r) }
test_that("x", {
 local_edition(3)
 for (omic in c("lipidomics", "metabolomics")) for (again in c("d,U,d,f", "d,f,U,U", "d,f,U,U,f", "d,U,f", "f,U,f", "d,f,U,d,f", "d,f,d,f", "i,d,f")) {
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
   cat("  UNDONE LISTED:", bad, "| MISSING:", miss, "| legacy:", grep("legacy", ops(p$owner), value = TRUE), "| refused:", workflowLineUnknown(p$owner), "\n")
   for (u in 1:12) { if (is.null(lineUndo(p$owner, omic))) break; cat("  undo", u, sub("^[a-z]+_", "", p$owner$current_state), ":", sub(".*<[a-z]+_", "", ops(p$owner)), if (workflowLineUnknown(p$owner)) "| REFUSED", "\n") }
  } })
 }
})

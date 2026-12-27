# audit tooling: a quality control step that changed nothing, undone; the same run again reuses the saved result
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); sink(file.path(normalizePath(out), "line.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat); setwd("tests/testthat")
undo_file <- "test-ux-fix2-record-undo.R"; have <- file.exists(undo_file)
isf <- function(e) is.call(e) && identical(e[[1]], as.name("<-"))
for (e in parse("test-ux-fix2-record-line.R")) if (isf(e)) eval(e, globalenv())
if (have) for (e in parse(undo_file)) if (isf(e) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
sh <- function(x) if (length(x)) substr(as.character(x), 1, 6) else "-"
dump <- function(o, label, full = FALSE) {
  s <- o$.context$snapshot; r <- buildWorkflowAnalysisRecord(o); st <- r$steps
  cat("  [", label, "] head", o$current_state, "\n    listed:", vapply(st, function(x) paste0(sub("^[a-z]+_", "", x$state), "<", x$operation), ""), "\n    note:", r$quality_control_note, "\n")
  if (full) for (n in names(s$states)) { rec <- workflowLineRecord(o, n); cat("     ", n, sh(s$states[[n]]$entity_id), s$step_provenance[[n]]$committed_at, "prev", rec$previous_state, "deps", sh(vapply(rec$data$dependencies, function(d) d$entity_id, "")), "\n") }
}
test_that("lm", { local_edition(3)
 for (omic in c("lipidomics", "metabolomics")) for (route in c("d f N Z i f N U:reset f N", "d f N Z d f N U:reset f N", "d i f N U:duplicates_resolved f N Z N", "d f N Z i f N U:reset N", "d f N Z i f N U:reset f M")) {
  cat("=====", omic, route, "\n"); try({
  lip <- omic == "lipidomics"; px <- if (lip) "lipid" else "metab"
  p <- c((if (lip) lipidDeclarationsOwner else metabDeclarationsOwner)(withr::local_tempdir()), list(omic = omic, prefix = px)); o <- p$owner; config <- p$workflow$config_list
  for (s in strsplit(route, " ")[[1]]) { if (startsWith(s, "U:")) { to <- paste0(px, "_", sub("U:", "", s)); for (k in 1:15) { if (o$current_state == to || is.null(lineUndo(o, omic))) break } } else lineQuiet(switch(s,
   i = (if (lip) runLipidReferenceIntensityFilter else runMetabReferenceIntensityFilter)(o, 0, 1, config, hydrate = FALSE, min_values_per_group = 1L),
   d = (if (lip) runLipidReferenceDuplicateResolution else runMetabReferenceDuplicateResolution)(o, config, hydrate = FALSE),
   f = commitWorkflowOmicsStoreStep(o, paste0(px, "_qc_finalize"), paste0(px, "_qc_complete"), config, "QC processing complete - ready for normalization"),
   N = , M = { p$start <- getWorkflowStateReference(o); lineRun(p, lineSettings(ruv = FALSE, correlation = FALSE, itsd = s == "N")) }, Z = lineReset(p)))
   obj <- withWorkflowStateScope(o, function() o$getState(o$current_state)); cat("  after", s, "rows", vapply(methods::slot(obj, if (lip) "lipid_data" else "metabolite_data"), nrow, 1L), "\n") }
  dump(o, "end", TRUE)
  cat("    counts:", unlist(lapply(buildWorkflowAnalysisRecord(o)$steps, function(x) if (grepl("intensity|dupl", x$state)) paste(names(x$outcomes), unlist(lapply(x$outcomes, toString))))), "\n") }) }
})
test_that("rna", { local_edition(3)
 b <- lineBorrow("test-ux-fix2-record-line.R")$borrowed; if (is.null(b)) b <- borrowed
 corpus <- module_ci_trx_corpus()
 for (route in c("T Z F E F T U U T", "T Z F E F T U U F T", "T Z E F T U U U F T")) { cat("===== rna", route, "\n"); try({
  p <- module_ci_trx_project(corpus); o <- p$owner; data <- omicNormReactiveState()
  for (s in strsplit(route, " ")[[1]]) { switch(s,
   E = lineQuiet(runTrxReferenceExpressionFilter(o, list())), F = lineQuiet(commitWorkflowOmicsStoreStep(o, "trx_qc_finalize", "trx_qc_complete", list(), "QC complete")),
   T = b$k264Run(p, data, b$k264Design, b$k264Start()), U = lineUndo(o, "transcriptomics"),
   Z = kit172Quiet(shiny::isolate(resetTrxNormalisation(o, data, p$workflow$config_list, function(...) NULL, function(...) NULL, function(...) NULL))))
   dump(o, s) }
  dump(o, "end", TRUE) }) }
})

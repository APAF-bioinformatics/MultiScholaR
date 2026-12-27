# audit tooling: the record line of states written step by step, printed
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); sink(file.path(normalizePath(out), "line.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat)
setwd("tests/testthat")
for (e in parse("test-ux-fix2-record-line.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && !identical(e[[2]],as.name("borrowed"))) eval(e, globalenv())
show <- function(o) { m <- o; ops <- vapply(buildWorkflowAnalysisRecord(m)$steps, function(s) paste0(s$operation,"<",s$state), ""); cat("  hist:", tail(unlist(m$.context$snapshot$state_history), 9), "\n  line:", workflowLineHistory(m), "\n  ops :", ops, "\n") }
test_that("x", {
 local_edition(3)
 for (omic in c("lipidomics","metabolomics")) {
  p <- lineProject(omic); px <- p$prefix
  lineRun(p, lineSettings()); lineReset(p)
  lineRun(p, lineSettings(ruv=TRUE, k=1L)) # filter
  cat("reset, filter\n"); show(p$owner)
  # Skip after the filter, as the tab does
  lineQuiet(selectWorkflowStateReference(p$owner, paste0(px,"_ruv_corrected")))
  cat("cut back\n"); show(p$owner)
  s <- paste0(px,"_norm_complete"); lineQuiet(commitWorkflowOmicsStoreStep(p$owner, s, s, p$workflow$config_list, "skip"))
  cat("skip\n"); show(p$owner)
  # run without RUV after the Reset, then undo steps
  q <- lineProject(omic); lineRun(q, lineSettings()); lineReset(q); lineRun(q, lineSettings(ruv=FALSE)); cat("B after reset\n"); show(q$owner)
  for (i in 1:9) { h <- unlist(q$owner$.context$snapshot$state_history); if (length(h) < 3) break; st <- h[[length(h)-1]]; r <- try(lineQuiet(selectWorkflowStateReference(q$owner, st)), silent=TRUE); cat("undo to", st, "\n"); show(q$owner) }
  # RUV after a Reset from a run without it, then undo
  q <- lineProject(omic); lineRun(q, lineSettings(ruv=FALSE)); lineReset(q); lineRun(q, lineSettings(ruv=TRUE)); cat("B2 (RUV) after reset\n"); show(q$owner)
  for (i in 1:6) { h <- unlist(q$owner$.context$snapshot$state_history); st <- h[[length(h)-1]]; r <- try(lineQuiet(selectWorkflowStateReference(q$owner, st)), silent=TRUE); cat("undo to", st, "\n"); show(q$owner) }
  # three runs, two resets
  q <- lineProject(omic); lineRun(q, lineSettings()); lineReset(q); lineRun(q, lineSettings(ruv=FALSE, correlation=FALSE)); lineReset(q); lineRun(q, lineSettings(ruv=TRUE, itsd=FALSE)); cat("three runs, two resets\n"); show(q$owner)
 }
})

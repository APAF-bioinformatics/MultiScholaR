# audit tooling: Quality Control done again after a Reset, then a run with fewer steps: history, line, record
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); sink(file.path(normalizePath(out), "line.txt"), split = TRUE)
suppressMessages(pkgload::load_all(".", helpers = TRUE, quiet = TRUE)); library(testthat)
setwd("tests/testthat")
for (e in parse("test-ux-fix2-record-line.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && !identical(e[[2]], as.name("borrowed"))) eval(e, globalenv())
show <- function(o) { ops <- vapply(buildWorkflowAnalysisRecord(o)$steps, function(s) paste0(s$operation, "<", s$state), ""); cat("  hist:", tail(unlist(o$.context$snapshot$state_history), 14), "\n  line:", workflowLineHistory(o), "\n  ops :", ops, "\n") }
test_that("x", {
 local_edition(3)
 for (omic in c("lipidomics", "metabolomics")) for (again in c("finalize", "duplicates", "duplicates+finalize")) {
  cat("=====", omic, again, "\n"); r <- try({
  p <- lineProject(omic); px <- p$prefix; config <- p$workflow$config_list
  lineRun(p, lineSettings()); lineReset(p)
  if (grepl("dup", again)) lineQuiet((if (px == "lipid") runLipidReferenceDuplicateResolution else runMetabReferenceDuplicateResolution)(p$owner, config, hydrate = FALSE))
  if (grepl("fin", again)) lineQuiet(commitWorkflowOmicsStoreStep(p$owner, paste0(px, "_qc_finalize"), paste0(px, "_qc_complete"), config, "QC processing complete - ready for normalization"))
  cat("after QC again\n"); show(p$owner)
  lineRun(p, lineSettings(ruv = FALSE, correlation = FALSE)); cat("run without RUV, Skip\n"); show(p$owner) })
 }
})

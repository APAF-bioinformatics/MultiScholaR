library(testthat)
# Audit probe (not for merge): where the analysis record of a loaded `.rds` with a declared RUV design stops.
local({ for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R", "test-ux-fix2-session-rds.R")) for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L)) })
zzTry <- function(tag, manager) {
  snap <- manager$.context$snapshot; for (state in unlist(snap$state_history)) { r <- tryCatch(readComponentMetadata(manager, snap$states[[state]]), error = function(e) NULL); if (is.null(r)) next; f <- r$data$slots$args$ruv_factors; cat(tag, "state", state, "operation", snap$step_provenance[[state]]$operation %||% "none", "legacy object", isTRUE(r$legacy_object), "ruv_factors is", if (is.null(f)) "NULL" else if (isSavedWorkflowReference(f)) "a saved reference" else paste("a", class(f)[[1L]], "named", paste(names(f), collapse = ",")), "\n") }
  out <- tryCatch(withCallingHandlers(buildWorkflowAnalysisRecord(manager), error = function(e) { cat(tag, "ERROR", conditionMessage(e), "\n"); calls <- vapply(sys.calls(), function(x) substr(paste(deparse(x, nlines = 1L), collapse = " "), 1L, 150L), ""); cat(paste("    ", utils::tail(calls, 14L)), sep = "\n") }), error = function(e) NULL)
  if (!is.null(out)) { s <- workflowRuvDesignSummary(out); cat(tag, "record built; steps", paste(vapply(out$steps, function(x) x$operation, ""), collapse = ","), "; RUV summary", if (is.null(s)) "NULL" else substr(paste(names(unlist(s)), unlist(s), sep = "=", collapse = "; "), 1L, 900L), "\n") }
  invisible(out)
}
for (omic in c("lipidomics", "metabolomics")) test_that(paste(omic, "record after an .rds load"), {
  skip_if_not(workflowOwnerCapable()); case <- omicsSessionCase(omic); root <- withr::local_tempdir()
  hand <- rdsFile(case, root, object = rdsDeclaredObject(case), edit = function(v) { v$ruv_mode <- "groups_all_features"; v })
  real <- list.files(testthat::test_path("..", "testdata", "zzold", paste0(omic, "-D")), "data_latest[.]rds$", full.names = TRUE)
  for (n in c("hand", "real")) { file <- get(n); paths <- h2Project(case, file.path(root, n)); l <- h2Load(case, paths, normalizePath(file), replace = TRUE, open_project = if (n == "real") "ZZP" else "Owner test"); cat("\n####", omic, n, l$result$status, substr(l$notes, 1, 200), "\n"); if (!identical(l$result$status, "success")) next
    m <- l$workflow$state_manager; zzTry(paste(omic, n, "as delivered:"), m)
    # the smallest repair tried here: the factor records are stored out of line, so they are read before the step is made
    orig <- omicsLoadedRuvStep; fixed <- function(binding, record) { f <- record$data$slots$args$ruv_factors; if (isSavedWorkflowReference(f)) record$data$slots$args$ruv_factors <- resolveWorkflowStateValue(m$.context, f); orig(binding, record) }
    testthat::with_mocked_bindings(zzTry(paste(omic, n, "references read:"), m), omicsLoadedRuvStep = fixed, .package = "MultiScholaR") }
  expect_true(TRUE)
})

# Audit checks on the session owner alone (test tooling only, throwaway branch). Synthetic fixtures.
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
sys.source("tests/testthat/test-ux-undo-1224-table.R", envir = globalenv())
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "unit.txt"), split = TRUE)
say <- function(...) cat(..., "\n")
testthat::test_that("classic route: a project whose history is initial > normalized > correlation_filtered", {
  f <- protNormCoreOwner(); norm <- new.env(); m <- f$manager
  say("history", unlist(m$getHistory()))
  ref <- withDIAStateScope(m, function() getDIAStateReference(m))
  norm$normalization_input_reference <- ref
  object <- withDIAStateScope(m, function() resolveDIAStateValue(m$.context, ref)$data)
  m$state_history <- list("initial"); m$current_state <- "initial"
  undo1224Quiet(withDIAStateScope(m, function() m$saveState("normalized", object, list(), "earlier version, every step undone")))
  say("history now", unlist(m$getHistory()), "| table state", withDIAStateScope(m, function() diaQcTableState(m)))
  s <- tryCatch(withDIAStateScope(m, function() diaNormalizationSource(m, norm)), error = function(e) conditionMessage(e))
  say("normalise again:", if (is.character(s)) s else paste("takes", substr(s$entity_id, 1, 12), "; the undone table is", substr(ref$entity_id, 1, 12)))
  p <- qcUndoPlan(m); say("undo:", paste(unlist(p), collapse = " / "), "|", qcUndoLabel(m))
  testthat::expect_true(TRUE)
})
testthat::test_that("limpa: undone table's covariates in a project of an earlier version, not normalised again", {
  f <- undo1224Normalised(); m <- f$manager
  old <- f$norm$normalization_input_reference
  undo1224Refilter(f)
  undo1224Quiet(withDIAStateScope(m, function() m$saveState("ruv_covariates", resolveDIAStateValue(m$.context, old)$data, list(), "undone table")))
  say("history", unlist(m$getHistory()))
  say("components of head = undone table:", identical(undo1224Components(f, undo1224Head(f)), undo1224Components(f, old)))
  for (lost in c(FALSE, TRUE)) {
    if (lost) f$norm$normalization_input_reference <- NULL
    r <- tryCatch({ undo1224Normalise(f); paste("normalise ok, input is the undone table:", identical(undo1224Components(f, f$norm$normalization_input_reference), undo1224Components(f, old)), paste(unlist(m$getHistory()), collapse = " ")) }, error = function(e) conditionMessage(e))
    say("record of the input lost:", lost, "->", r)
    if (!lost) undo1224Quiet(withDIAStateScope(m, function() m$saveState("ruv_covariates", resolveDIAStateValue(m$.context, old)$data, list(), "undone table")))
  }
  testthat::expect_true(TRUE)
})
sink()

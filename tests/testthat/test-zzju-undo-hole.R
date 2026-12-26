library(testthat)

# A load restores the whole history: after it each Undo step gives exactly the table that state held before the export,
# down to the saved design. Where the session holds no earlier table, Undo offers nothing and changes nothing.

for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-workflow-native-session.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}

# The table a state holds, as a plain data frame or matrix list; NULL where the state holds none.
.uxu_table <- function(manager, state) {
  value <- withDIAStateScope(manager, function() manager$getState(state))
  if (is.null(value)) return(NULL)
  slot <- intersect(c("protein_quant_table", "peptide_data", "lipid_data", "metabolite_data"), methods::slotNames(value))[[1L]]
  held <- methods::slot(value, slot)
  if (is.data.frame(held)) as.data.frame(held) else lapply(held, as.data.frame)
}

.uxu_history <- function(manager) setdiff(as.character(unlist(manager$getHistory())), "initial")

.uxu_tables <- function(manager) {
  states <- .uxu_history(manager)
  stats::setNames(lapply(states, function(state) .uxu_table(manager, state)), states)
}

# Press Undo until it offers nothing; at every step the table is the one `before` holds for that state.
.uxu_undo_all <- function(manager, before) {
  steps <- 0L
  while (!is.null(plan <- qcUndoPlan(manager))) {
    withDIAStateScope(manager, function() selectWorkflowStateReference(manager, plan$back))
    expect_identical(.uxu_table(manager, plan$back), before[[plan$back]], info = plan$back)
    steps <- steps + 1L
  }
  steps
}


# Audit probe (not for merge): an older file in which one step's table is missing.
test_that("ZZJ undo over a state without a table", {
  uxfShiny()
  old <- makeDIANativeSessionFixture(withr::local_tempdir()); withr::defer(closeDIAStateAdapter(old$manager))
  before <- .uxu_tables(old$manager); states <- names(before); cat("\n#### UNDO, TABLE MISSING ####\nstates:", paste(states, collapse = " > "), "\n")
  for (hole in seq_len(length(states) - 1L)) for (how in c("empty", "absent")) {
    value <- c(old$metadata, list(r6_complete_states = old$manager$states, r6_state_history = old$manager$getHistory(), r6_current_state_name = old$manager$current_state, current_s4_object = old$final, correlation_filtered_s4 = old$final)); value$export_timestamp <- Sys.time()
    if (how == "empty") value$r6_complete_states[[states[[hole]]]]["data"] <- list(NULL) else value$r6_complete_states[[states[[hole]]]] <- NULL
    loaded <- tryCatch(uxpIngest(value, makeDIANativeGuiPaths(withr::local_tempdir())), error = function(e) list(status = "error", message = conditionMessage(e)))
    cat("\n", states[[hole]], how, "-> load:", loaded$status, substr(gsub("\\s+", " ", loaded$message %||% ""), 1, 300), "\n"); if (!identical(loaded$status, "loaded")) next
    manager <- loaded$workflow$state_manager; cat("   history:", paste(.uxu_history(manager), collapse = " > "), "\n")
    for (k in 1:8) { plan <- qcUndoPlan(manager); if (is.null(plan)) { cat("   undo", k, ": nothing to undo\n"); break }
      r <- tryCatch({ withDIAStateScope(manager, function() selectWorkflowStateReference(manager, plan$back)); "done" }, error = function(e) paste("refused:", conditionMessage(e))); now <- tryCatch(.uxu_table(manager, utils::tail(.uxu_history(manager), 1)), error = function(e) "error"); cat("   undo", k, "to", plan$back, ":", substr(r, 1, 200), "; now at", utils::tail(.uxu_history(manager), 1), if (is.null(now)) "WITHOUT A TABLE" else "with its table", "; same as before:", identical(now, before[[utils::tail(.uxu_history(manager), 1)]]), "\n"); if (r != "done") break } }
  expect_true(TRUE)
})

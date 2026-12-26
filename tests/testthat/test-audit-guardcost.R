library(testthat)
# Audit tooling, never merged: what the reset and rename guard costs on a large DIA table (rows read into memory, seconds, peak memory), with and without the guard.
.hwm <- function() as.numeric(gsub("[^0-9]", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1048576
.rss <- function() as.numeric(gsub("[^0-9]", "", grep("^VmRSS", readLines("/proc/self/status"), value = TRUE))) / 1048576
test_that("COST prot_dia", {
  got <- new.env(); seen <- new.env(); seen$n <- 0L; seen$rows <- 0; use <- new.env(); use$guard <- TRUE
  real_edits <- registerOmicsDesignEdits; real_guard <- runOmicsDesignGuardedEdit; real_mat <- materializeDIATable
  with_mocked_bindings({
    kit247Lane("prot_dia", "import", function(api, probe) {
      b <- function(x) paste0("design_matrix-builder-", x); set <- function(...) { v <- list(...); names(v) <- b(names(v)); api$set(v) }; click <- function(x) { kit247Click(api, b(x)); probe$flush() }
      runs <- function() sort(setdiff(api$choices(b("selected_runs")), "")); state <- got$state; adapter <- got$adapter
      for (n in c("AA", "BB")) { set(new_factor = n); click("add_factor") }
      small <- shiny::isolate(adapter$scope(function() as.data.frame(resolveDIAOwnedValue(adapter$read_data(state$data_cln), probe$manager()))))
      cat("COST fixture rows", nrow(small), "columns", ncol(small), "\n", file = stderr())
      for (million in c(2, 8)) {
        shiny::isolate(adapter$scope(function() { big <- small[rep(seq_len(nrow(small)), length.out = million * 1e6), , drop = FALSE]; rownames(big) <- NULL; cat("COST table", million, "million rows, in memory GiB", round(as.numeric(object.size(big)) / 2^30, 2), "\n", file = stderr()); state$data_cln(big) })); probe$flush(); gc()
        for (try in 1:2) for (guard in c(FALSE, TRUE)) for (what in c("reset comparisons", "reset sample_names, nothing renamed", "rename")) {
          use$guard <- guard; gc(); seen$n <- 0L; seen$rows <- 0; writeLines("5", "/proc/self/clear_refs"); r0 <- .rss(); t0 <- proc.time()[[3L]]; probe$clear_notes()
          if (what == "rename") { was <- runs()[[1L]]; set(sample_to_rename = was, new_sample_name = paste0("nn", million, try, guard)); click("rename_sample") } else { set(reset_scope = if (what == "reset comparisons") "contrasts" else "sample_names"); kit247Click(api, b("reset_changes")); kit247Click(api, b("confirm_reset")); probe$flush() }
          cat("COST", million, "M |", if (guard) "with the guard" else "without", "|", what, "| tables read whole:", seen$n, "rows:", seen$rows, "| seconds:", round(proc.time()[[3L]] - t0, 1), "| peak above start GiB:", round(.hwm() - r0, 2), "| said:", substr(paste(probe$notes(), collapse = " | "), 1, 120), "\n", file = stderr())
          if (what == "rename") cat("COST   names now:", runs(), "\n", file = stderr())
          click_all <- NULL; set(reset_scope = "sample_names") }
      }
      cat("COST COMPLETE\n", file = stderr()) })
  }, registerOmicsDesignEdits = function(input, session, state, adapter) { got$state <- state; got$adapter <- adapter; real_edits(input, session, state, adapter) },
     runOmicsDesignGuardedEdit = function(state, adapter, action, operation) if (use$guard) real_guard(state, adapter, action, operation) else operation(),
     materializeDIATable = function(...) { out <- real_mat(...); seen$n <- seen$n + 1L; seen$rows <- seen$rows + NROW(out); out }, .package = "MultiScholaR")
  expect_true(TRUE)
})

# Audit probe (not for merge): the figure's note against the commits that follow the filter in the same window.
source(testthat::test_path("zzo-unit-source.txt"), local = TRUE)
zouSay <- function(...) cat("ZU ", ..., "\n", sep = "")
zouLook <- function(tag, fixture, paths) { f <- file.path(paths$time_dir, uxcName); n <- file.path(paths$protein_qc_dir, ".correlation_figure.json"); zouSay(tag, ": figure there ", file.exists(f), "; note ", if (file.exists(n)) substr(jsonlite::read_json(n)$state, 1, 12) else "none", "; state ", substr(getDIAStateReference(fixture$manager, "correlation_filtered")$entity_id, 1, 12), "; current ", fixture$manager$current_state) }
test_that("ZU the analysis arguments", { skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    zouLook("after the filter", fixture, paths)
    table <- data.frame(contrasts = "groupB - groupA", friendly_names = "B_vs_A", full_format = "groupB-groupA", stringsAsFactors = FALSE)
    if (exists("restoreProtCorrelationFigure")) { restoreProtCorrelationFigure(fixture$manager, paths); zouLook("Copy before an analysis", fixture, paths) }
    withDIAStateScope(fixture$manager, function() commitDIADaArguments(fixture$manager, list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"), fixture$workflow, table, "Protein.Group"))
    zouLook("after the analysis' arguments", fixture, paths)
    if (exists("restoreProtCorrelationFigure")) { restoreProtCorrelationFigure(fixture$manager, paths); zouLook("Copy after an analysis", fixture, paths) }
  }); expect_true(TRUE) })
test_that("ZU a formula saved on the Design page", { skip_if_not(workflowOwnerCapable())
  uxcDrive(function(press, fixture, paths) {
    commitDIADesignFormula(fixture$manager, "~ 0 + group"); zouLook("after a formula save", fixture, paths)
    if (exists("restoreProtCorrelationFigure")) { restoreProtCorrelationFigure(fixture$manager, paths); zouLook("Copy after a formula save", fixture, paths) }
  }); expect_true(TRUE) })

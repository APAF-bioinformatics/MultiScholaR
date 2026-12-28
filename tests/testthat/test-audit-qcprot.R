# Independent audit probes for the proteomics Quality control page. Synthetic values only.
library(testthat)
auditText <- function(value) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(unlist(lapply(value, as.character)), collapse = " ")))
auditProgress <- function(steps, proteins, peptides = NULL, per_run = NULL) {
  runs <- lapply(steps, \(s) data.frame(Run = c("s1", "s2"), n_proteins = 1))
  methods::new("FilteringProgress", steps = steps, proteins = proteins,
    total_peptides = if (is.null(peptides)) rep(NA_real_, length(steps)) else peptides, proteins_per_run = runs,
    peptides_per_protein = lapply(steps, \(s) data.frame(Protein.Ids = character(), n_peptides = integer())),
    peptides_per_run = if (is.null(per_run)) lapply(steps, \(s) data.frame(Run = character(), n_peptides = integer())) else per_run)
}
auditData <- function(type, states, progress = NULL) {
  box <- new.env(); box$states <- states
  box$data <- shiny::reactiveValues(state_manager = list(workflow_type = type, getHistory = function() as.list(box$states)),
    state_update_trigger = 0L, tab_status = list(design_matrix = "complete", quality_control = "pending"),
    filtering_progress = progress)
  box
}

test_that("B2 cards name what the step itself removed when steps are applied out of the tab order", {
  # TMT: import 1000; Protein Intensity Filter applied first (900), then Accession Cleanup (890)
  progress <- auditProgress(c("11_protein_intensity_filtered", "10_protein_accession_cleaned"), c(900, 890))
  box <- auditData("TMT", c("protein_s4_initial", "protein_intensity_filtered", "protein_accession_cleaned"), progress)
  shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
    session$flushReact()
    f <- auditText(output[["protein_qc-intensity_filter-card_head"]])
    c1 <- auditText(output[["protein_qc-cleanup-card_head"]])
    cat("\nAUDIT B2 filter card:", f, "\nAUDIT B2 cleanup card:", c1, "\n")
    expect_match(f, "900 proteins", fixed = TRUE)
    expect_match(c1, "890 of 900", fixed = TRUE)
  })
})

test_that("B3 the preview shows the table in use", {
  run <- function(n) data.frame(Run = c("s1", "s2"), n_peptides = n)
  # Q-value, rollup, evidence re-done last; then rollup and intensity again: the progress keeps its first order
  steps <- c("1_Raw_Data", "2_qval_filtered", "4_precursor_rollup", "5_intensity_filtered", "3_protein_peptide_filtered")
  progress <- auditProgress(steps, rep(100, 5), rep(1000, 5), list(run(c(900, 900)), run(c(800, 800)), run(c(600, 600)), run(c(450, 450)), run(c(700, 700))))
  box <- auditData("DIA", c("raw_data_s4", "qvalue_filtered", "protein_peptide_filtered", "precursor_rollup", "intensity_filtered"), progress)
  shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
    session$setInputs(`peptide_qc-sample_filter-min_peptides_per_sample` = 500)
    x <- auditText(output[["peptide_qc-sample_filter-preview"]])
    cat("\nAUDIT B3 preview:", x, "\n")
    expect_match(x, "450", fixed = TRUE)
    expect_match(x, "Below the limit", fixed = TRUE)
  })
})

test_that("B4 the same refusal twice stays on the bar", {
  box <- auditData("DIA", c("raw_data_s4", "qvalue_filtered"))
  shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
    session$setInputs(`peptide_qc-peptide_filter_tabs` = "Imputation")
    step <- list(ns = function(x) session$ns("peptide_qc-imputation-"), userData = session$userData)
    out <- character()
    for (i in 1:3) {
      session$setInputs(`peptide_qc-imputation-apply_imputation` = i)
      protQcSay("Error applying imputation: max proportion missing must be between 0 and 1", session = step)
      session$flushReact()
      out[i] <- auditText(output[["peptide_qc-imputation-bar_status"]])
      cat("\nAUDIT B4 press", i, ":", out[i], "| next line state:", box$data$page_states$quality_control$state, "\n")
    }
    for (x in out) expect_match(x, "Not done", fixed = TRUE)
  })
})

test_that("B1 the reason a button is off names this page's own action", {
  box <- auditData("DIA", "raw_data_s4")
  shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
    session$userData$workflow_steps_changed <- shiny::reactiveVal(1L)
    session$userData$workflow_steps <- list(list(label = "Q-value filter", active = function() list(operation = "qvalue-filter")))
    box$data$state_update_trigger <- 5L
    session$flushReact()
    x <- auditText(output[["peptide_qc-qvalue_filter-apply_qvalue_filter_why"]])
    cat("\nAUDIT B1 why:", x, "\n")
    expect_false(grepl("differential analysis", x, fixed = TRUE))
  })
})

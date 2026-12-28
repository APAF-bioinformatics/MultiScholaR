library(testthat)
source(testthat::test_path("aud-lnorm-common.R"), local = TRUE)

# The Normalization tab's choices after a new import, and the Q-value question on the routes without one.
for (lane_id in c("prot_lfq", "prot_tmt")) test_that(paste("AUD new import and protein quality control:", lane_id), {
  skip_if_no_e2e_browser()
  a <- aud_open(paste0("AUDI-", lane_id), lane_id)
  d <- a$driver
  on.exit(e2e_stop_driver(d), add = TRUE)
  a$start()
  norm <- function(id) e2e_input_id("proteomics", "norm", id)
  value <- function(id) as.character(d$get_js(sprintf("(document.getElementById(%s) || {}).value", aud_js(norm(id)))) %||% "")
  choices <- function(at) a$log(at, ": grouping", value("ruv_grouping_variable"), "| colour", value("color_variable"), "| shape",
    value("shape_variable"), "| said:", a$seen())
  open_norm <- function() { e2e_switch_workflow_tab(d, "proteomics", "normalization"); a$settle(4) }

  a$part("steps", {
    for (s in list(c("Accession Cleanup", "protein_qc-cleanup-apply_accession_cleanup"),
      c("Protein Intensity Filter", "protein_qc-intensity_filter-apply_protein_intensity_filter"),
      c("Duplicate Removal", "protein_qc-duplicate_removal-apply_duplicate_removal"),
      c("Protein Replicate Filter", "protein_qc-replicate_filter-apply_protein_replicate_filter"))) {
      m <- a$ask("Protein QC", s[[1L]], s[[2L]], 6)
      expect_false(any(grepl(AUD_Q, m, fixed = TRUE)))
    }
    a$log("history:", paste(a$hist(), collapse = ","))
    a$log("replicate filter:", gsub("\\s+", " ", a$text(a$qc("protein_qc-replicate_filter-protein_replicate_filter_results"))))
  })
  a$part("new import", {
    open_norm(); choices("first design, untouched")
    e2e_set_input_and_idle(d, norm("ruv_grouping_variable"), "factor1", timeout = 120000L)
    e2e_set_input_and_idle(d, norm("color_variable"), "factor1", timeout = 120000L)
    choices("chosen by the user")
    a$clear(); a$watch()
    a$import()
    a$log("status after the import:", e2e_digest_step_status(e2e_state_digest(d), "proteomics", "design_matrix"), "| history:", paste(a$hist(), collapse = ","))
    a$save_design()
    open_norm(); choices("after a NEW import and its design")
    expect_identical(value("ruv_grouping_variable"), "group")
  })
  succeed()
})

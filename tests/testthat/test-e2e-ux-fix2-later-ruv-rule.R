library(testthat)

# The rule for k chosen after the RUV design stays. The design and the rule are pressed in one go here, so the rule is
# chosen before the app has answered the design, as for a user whose app is busy. Made-up data only.

.later_rule_journey <- function(omic, lane_id, done) {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("E2E-LATER-RULE-", omic)
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  id <- function(input) e2e_input_id(omic, "norm", input)

  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
    if (identical(omic, "proteomics")) {
      e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_prot_protein_qc(driver, timeout = 180000L)
      e2e_switch_workflow_tab(driver, omic, "normalization", timeout = 240000L)
    } else {
      e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_lipid_qc_finalize(driver, timeout = 180000L)
      e2e_set_input_and_idle(driver, id("apply_itsd"), FALSE, timeout = 240000L)
      e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L)
    }
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)

    settle <- function() {
      Sys.sleep(5)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    radio <- function(input, value) sprintf("document.querySelector('input[name=\"%s\"][value=\"%s\"]').click();",
      id(input), value)
    press <- function(...) {
      driver$run_js(paste0(..., "true"))
      settle()
    }
    # The rule as the page shows it and as the app holds it, and the line under it.
    rule <- function() c(page = driver$get_js(sprintf("document.querySelector('input[name=\"%s\"]:checked').value",
      id("ruv_k_rule"))), app = driver$get_value(input = id("ruv_k_rule")))
    note <- function() driver$get_js(sprintf(
      "(function(e){return e && e.offsetParent !== null ? e.textContent : '';})(document.getElementById('%s'))",
      id("ruv_k_rule_note")))
    settle()

    press(radio("ruv_design", "groups_all_features"), radio("ruv_k_rule", "user"))
    expect_identical(rule(), c(page = "user", app = "user"), label = "chosen right after the design")

    own_number <- function(k) sprintf("$('[id=\"%s\"]').val(%d).trigger('change');", id("ruv_k_user"), k)
    press(radio("ruv_design", "first_pass_nulls"))
    expect_identical(rule(), c(page = "num_sv_be", app = "num_sv_be"), label = "a design change alone")
    expect_match(note(), "'Your own number' is not kept when the approach changes", fixed = TRUE)
    press(radio("ruv_design", "groups_all_features"))
    expect_identical(note(), "", label = "a choice already put back is not reported again")

    # A rule put back to the default by a change of design is forgotten.
    press(radio("ruv_design", "first_pass_nulls"))
    press(radio("ruv_k_rule", "sweep_bounded"))
    press(radio("ruv_design", "supplied_controls"))
    press(radio("ruv_design", "first_pass_nulls"))
    press(radio("ruv_design", "groups_all_features"))
    expect_identical(note(), "", label = "a rule already put back is not reported later")

    press(radio("ruv_design", "first_pass_nulls"))
    press(radio("ruv_k_rule", "sweep_bounded"))
    press(radio("ruv_design", "groups_all_features"))
    expect_identical(rule(), c(page = "num_sv_be", app = "num_sv_be"), label = "a rule the design does not offer")
    expect_match(note(), "'Separation rule' is not offered for this approach", fixed = TRUE)
    press(radio("ruv_k_rule", "user"))
    expect_identical(note(), "")
    press(own_number(2))
    press(radio("ruv_design", "first_pass_nulls"))
    expect_match(note(), "'Your own number' (k = 2) is not kept when the approach changes", fixed = TRUE)

    press(radio("ruv_design", "groups_all_features"), radio("ruv_k_rule", "user"),
      sprintf("$('[id=\"%s\"]').val(1).trigger('change');", id("ruv_k_user")),
      sprintf("document.querySelector('[data-testid=\"%s-norm-run\"]').click();", if (omic == "proteomics") "prot" else "lipid"))
    done(driver)
    settle()
    # The run's own record on the page: the number of factors is the one chosen.
    expect_match(driver$get_js(sprintf("document.getElementById('%s').textContent",
      e2e_input_id(omic, "norm", "ruv_design_summary"))), "your own number", fixed = TRUE)
    expect_identical(rule(), c(page = "user", app = "user"), label = "after a run pressed at once")
  })
}

test_that("E2E later RUV rule, proteomics: a rule chosen right after the design stays, and the run uses it", {
  .later_rule_journey("proteomics", "prot_tmt", function(driver) {
    e2e_wait_for_r6_state(driver, "proteomics", "ruv_corrected", timeout = 600000L)
  })
})

test_that("E2E later RUV rule, lipidomics: a rule chosen right after the design stays, and the run uses it", {
  .later_rule_journey("lipidomics", "lipid_canonical", function(driver) {
    e2e_wait_for_element(driver, e2e_input_selector(e2e_input_id("lipidomics", "norm", "norm_next_step")),
      "el.textContent.indexOf('Step 1 of 2 done') >= 0", "at step 1 of 2", 600000L)
  })
})

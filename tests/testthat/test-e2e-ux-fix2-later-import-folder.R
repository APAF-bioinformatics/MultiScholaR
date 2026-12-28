library(testthat)

# In the running app: one project saves a design; a second, empty project opens that folder with Import Existing Design.
# The page must say that the folder's data were taken too, and name the folder. Lines starting `UXO` are what was found.

for (expression in parse(testthat::test_path("test-e2e-ux-fix2-design-own-folder.R"), keep.source = FALSE)) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

.uxf_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxf-", lane_id, "-", Sys.getpid()))
  dir.create(file.path(root, "a"), recursive = TRUE)
  dir.create(file.path(root, "b"))
  first <- .uxo_start(paste0("UXF-a-", lane_id), omic, file.path(root, "a"))
  e2e_with_failure_artifacts(first$driver, first$label, {
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(first, lane)
  })
  app <- .uxo_start(paste0("UXF-b-", lane_id), omic, file.path(root, "b"))
  e2e_with_failure_artifacts(app$driver, app$label, {
    .uxp_design_tab(app)
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id(omic, "design", if (identical(omic, "proteomics")) "import_dir_text" else "import_dir")
    e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(app$driver, dir_input, first$source_dir, timeout = 60000L)
    e2e_click_input_id(app$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    said <- e2e_read_until(function() .uxp_said(app), "not this project's own folder", 180000L)
    cat("UXO", app$label, "after the import said:", substr(said, 1L, 900L), "\n")
    expect_match(said, "not this project's own folder", fixed = TRUE)
    expect_match(said, first$source_dir, fixed = TRUE)
  })
}

test_that("UXF DIA: a design folder from another project is said to bring its data", {
  .uxf_lane("prot_dia", "proteomics")
})
test_that("UXF metabolomics: a design folder from another project is said to bring its data", {
  .uxf_lane("metab_lc", "metabolomics")
})

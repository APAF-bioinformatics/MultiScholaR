library(testthat)

# The app, DIA: "Go on without it" is answered once per import. A saved design folder with its own data, imported into
# the open analysis, is a new import: the next step asks again and does not run by itself. Uses the helpers of the
# own-folder journey.

local({
    exprs <- parse(testthat::test_path("test-e2e-ux-fix2-design-own-folder.R"))
    for (expr in exprs) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) eval(expr, parent.env(environment()))
})

test_that("E2E-QND: after a design folder with its data is imported, the 1 % question comes again", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()$prot_dia
    root <- file.path(tempdir(), paste0("qnd-", Sys.getpid()))
    dir.create(root)
    app <- .uxo_start("E2E-QND", "proteomics", root)
    driver <- app$driver
    qc <- function(input) e2e_input_id("proteomics", "qc", paste0("peptide_qc-", input))
    confirm <- qc("sample_filter-sample_without_qvalue")
    asked <- function() isTRUE(driver$get_js(sprintf("!!document.getElementById('%s')", confirm)))
    apply_sample <- function() {
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
        e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 180000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "qc", "qc_tabs_lfq"), "Peptide QC", timeout = 180000L)
        e2e_set_input_and_idle(driver, qc("peptide_filter_tabs"), "Sample Quality", timeout = 180000L)
        e2e_set_input_and_idle(driver, qc("sample_filter-min_peptides_per_sample"), 1, timeout = 180000L)
        e2e_click_input_id(driver, qc("sample_filter-apply_sample_filter"), timeout = 180000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        Sys.sleep(3)
        asked()
    }
    e2e_with_failure_artifacts(driver, app$label, {
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        .uxp_first_design(app, lane)
        expect_true(apply_sample())
        e2e_click_input_id(driver, confirm, timeout = 120000L)
        e2e_wait_for_r6_state(driver, "proteomics", "sample_filtered", timeout = 300000L)

        open_folder <- function(dir) {
            .uxp_design_tab(app)
            e2e_click_input_id(driver, e2e_input_id("proteomics", "design", "show_import_modal"), timeout = 120000L)
            dir_input <- e2e_input_id("proteomics", "design", "import_dir_text")
            e2e_wait_for_input_id(driver, dir_input, timeout = 120000L)
            e2e_set_input_and_idle(driver, dir_input, dir, timeout = 60000L)
            e2e_click_input_id(driver, e2e_input_id("proteomics", "design", "confirm_import"), timeout = 120000L)
            e2e_wait_for_idle(driver, timeout = 180000L)
            Sys.sleep(5)
            message("E2E-QND after the import said: ", substr(.uxp_said(app), 1L, 500L))
        }
        # The same folder with the same data brings nothing new: the answer stands.
        open_folder(app$source_dir)
        expect_false(apply_sample())

        # A second project's folder: the same design with its own data (a tenth fewer rows).
        other <- file.path(root, "second-project")
        dir.create(other)
        expect_true(all(file.copy(list.files(app$source_dir, full.names = TRUE), other, recursive = TRUE)))
        data <- readLines(file.path(other, "data_cln.tab"))
        writeLines(data[seq_len(floor(length(data) * 0.9))], file.path(other, "data_cln.tab"))
        open_folder(other)
        # The folder is another project's, so the app asks first; then, as later steps exist and the data differ, again.
        e2e_click_input_id(driver, e2e_input_id("proteomics", "design", "foreign_design_confirm"), timeout = 120000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        e2e_click_input_id(driver, e2e_input_id("proteomics", "design", "confirm_design_resave"), timeout = 120000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        Sys.sleep(5)

        again <- apply_sample()
        message("E2E-QND asked again: ", again)
        expect_true(again)
    })
})

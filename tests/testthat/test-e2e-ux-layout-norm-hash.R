# Each omic's journey to the differential analysis, with the tables it writes printed by hash: the lines are compared
# between the layout branch and its base. RUV is set to no removal with the page's own control. Runs only when
# MULTISCHOLAR_NORM_HASH is set. Synthetic fixtures only.
library(testthat)

normHashPrint <- function(omic, root) {
    files <- sort(list.files(root, pattern = "[.](tsv|csv)$", recursive = TRUE))
    expect_gt(length(files), 0L)
    for (file in files) message("NORMHASH ", omic, " ", gsub("[0-9]{8}[_-]?[0-9]{6}", "TIME", file), " ",
        unname(tools::md5sum(file.path(root, file))))
}

# A load that does not answer prints what the page said, so a stopped journey can be read from the run's log.
normHashProtDa <- function(driver) {
    tryCatch(e2e_run_prot_da(driver, timeout = 240000L), error = function(e) {
        message("NORMDA notices: ", driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification'))",
            ".map(function(n) { return n.innerText; }).join(' | ')")))
        message("NORMDA log: ", paste(grep("session|Error|xport", utils::capture.output(print(driver$get_logs())),
            value = TRUE), collapse = "\n"))
        message("NORMDA seen: ", driver$get_js("window.__notes.join(' | ')"))
        message("NORMDA saved line: ", driver$get_js(paste0("Array.from(document.querySelectorAll(",
            "'[id$=session_saved]')).map(function(e) { return e.innerText; }).join(' | ')")))
        message("NORMDA files: ", paste(list.files(getOption("multischolar.norm_hash_root"),
            pattern = "session.*[.]rds$|filtered", recursive = TRUE), collapse = " | "))
        stop(e)
    })
}

normHashJourney <- function(omic, lane_name, journey) {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_NORM_HASH")), "MULTISCHOLAR_NORM_HASH is not set")
    skip_if_no_e2e_browser()
    case_id <- paste0("ux-layout-norm-hash-", omic)
    lane <- read_e2e_manifest()[[lane_name]]
    root <- tempfile("hash-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        # Every notice the page shows, also one that is taken away again.
        driver$run_js(paste0("window.__notes = []; new MutationObserver(function() { ",
            "document.querySelectorAll('.shiny-notification').forEach(function(n) { var t = n.innerText; ",
            "if (window.__notes.indexOf(t) < 0) window.__notes.push(t); }); }).observe(document.body, ",
            "{ childList: true, subtree: true });"))
        options(multischolar.norm_hash_root = root)
        journey(driver, lane, case_id, root)
        normHashPrint(omic, root)
    })
}

test_that("proteomics: tables by hash", {
    normHashJourney("proteomics", "prot_dia", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_run_prot_dia_qc(driver, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
        e2e_run_prot_dia_normalization_export(driver, timeout = 900000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
        normHashProtDa(driver)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
    })
})

# Protein-level proteomics: the normalisation runs here, and the lane imports without a question about its format.
test_that("proteomics TMT: tables by hash", {
    normHashJourney("proteomics", "prot_tmt", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_run_prot_protein_qc(driver, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 120000L)
        e2e_run_prot_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
        normHashProtDa(driver)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
        Sys.sleep(15)
    })
})

test_that("lipidomics: tables by hash", {
    normHashJourney("lipidomics", "lipid_canonical", function(driver, lane, case_id, root) {
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
        e2e_run_lipid_normalization_export(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 240000L)
        e2e_run_lipid_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 240000L)
        Sys.sleep(15)
    })
})

test_that("metabolomics: tables by hash", {
    normHashJourney("metabolomics", "metab_lc", function(driver, lane, case_id, root) {
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 120000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 120000L)
        e2e_run_metab_normalization_export(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "normalization", "complete", timeout = 240000L)
        e2e_run_metab_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "metabolomics", "differential_analysis", "complete", timeout = 240000L)
        Sys.sleep(15)
    })
})

test_that("transcriptomics: tables by hash", {
    skipWithoutTrxDeclReference()
    helpers <- new.env(parent = globalenv())
    for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    normHashJourney("transcriptomics", "prot_dia", function(driver, lane, case_id, root) {
        reference <- trxDeclReference("trx_edge_12")
        design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
        helpers$.e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = 300000L)
        helpers$.e2e_trx_design(driver, design, 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = 300000L)
        helpers$.e2e_trx_qc(driver, 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = 300000L)
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = 300000L)
        e2e_click_testid(driver, "trx-norm-run", timeout = 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = 300000L)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = 300000L)
        e2e_click_testid(driver, "trx-da-run", timeout = 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = 300000L)
        Sys.sleep(15)
    })
})

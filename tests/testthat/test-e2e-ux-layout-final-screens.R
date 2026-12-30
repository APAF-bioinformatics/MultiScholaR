# Light and dark pictures of the pages the other screen tests do not take, at 1366 pixels, after a whole analysis on each
# route; and the Design page to Summary of the DIA route with the sentence Duplicate Removal shows for an earlier max,
# min or sum run. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
library(testthat)

finalScreensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

# Both themes of the whole page, switched as the header's moon switches them; the dark page must be dark.
finalShoot <- function(driver, name) {
    background <- function() as.character(driver$get_js(
        "getComputedStyle(document.querySelector('.content-wrapper')).backgroundColor"))
    shade <- character()
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();",
            tolower(theme == "dark")))
        Sys.sleep(2)
        shade[[theme]] <- background()
        driver$get_screenshot(file.path(finalScreensDir(), paste0(name, "-", theme, ".png")),
            selector = "scrollable_area")
    }
    driver$run_js("if (document.body.classList.contains('dark-mode')) toggleDarkMode();")
    expect_false(identical(shade[["light"]], shade[["dark"]]), info = paste(name, shade[["dark"]]))
}

# One page: open its tab, let it draw, take both pictures.
finalPage <- function(driver, omic, tab, name) {
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 180000L)
    e2e_wait_for_idle(driver, timeout = 180000L)
    Sys.sleep(8)
    driver$run_js("window.scrollTo(0, 0)")
    finalShoot(driver, name)
}

finalJourney <- function(case_id, code, options = list()) {
    skip_if(!nzchar(finalScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    # MULTISCHOLAR_SCREENS_ONLY names one case (such as ux-final-lipid) to take its pictures alone
    only <- Sys.getenv("MULTISCHOLAR_SCREENS_ONLY")
    skip_if(nzchar(only) && !identical(only, case_id), "MULTISCHOLAR_SCREENS_ONLY names another case")
    dir.create(finalScreensDir(), showWarnings = FALSE, recursive = TRUE)
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        app_options <- c(list(multischolar.test_mode = TRUE), options)
        function() {
            setwd(app_project_dir)
            base::options(app_options)
            library(MultiScholaR)
            run_app(test_mode = TRUE)
        }
    })
    driver <- shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L,
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
    on.exit(e2e_stop_driver(driver), add = TRUE)
    root <- tempfile("final-screens-")
    dir.create(root)
    e2e_with_failure_artifacts(driver, case_id, code(driver, root))
}

# Proteomics: every step of one lane, then its pages.
finalProteomics <- function(lane_id, prefix, qc, normalise, before_qc = function(driver) NULL,
    after = function(driver) NULL, options = list()) {
    case_id <- paste0("ux-final-", prefix)
    finalJourney(case_id, function(driver, root) {
        lane <- read_e2e_manifest()[[lane_id]]
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_lane_inputs(driver, lane)
        if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(driver,
            e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 180000L)
        before_qc(driver)
        qc(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 600000L)
        normalise(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 600000L)
        e2e_run_prot_da(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
        pages <- c("1-import" = "setup_import", "2-design" = "design_matrix", "3-qc" = "quality_control",
            "4-norm" = "normalization", "5-da" = "differential_expression", "6-summary" = "session_summary")
        for (page in names(pages)) finalPage(driver, "proteomics", pages[[page]], paste(prefix, page, sep = "-"))
        after(driver)
    }, options = options)
}

test_that("DIA: the pages, with the Duplicate Removal sentence for an earlier max run", {
    qc <- function(input) e2e_input_id("proteomics", "qc", input)
    finalProteomics("prot_dia", "dia", e2e_run_prot_dia_qc, e2e_run_prot_dia_normalization_export,
        # the step records the earlier rule, as a project made with an earlier version holds it
        options = list(MultiScholaR.duplicate_removal_missing = "no_value_result"),
        before_qc = function(driver) e2e_set_input_and_idle(driver,
            qc("protein_qc-duplicate_removal-duplicate_aggregation_method"), "max", timeout = 60000L),
        after = function(driver) {
            e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 180000L)
            e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Protein QC", timeout = 60000L)
            e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), "Duplicate Removal", timeout = 60000L)
            Sys.sleep(5)
            note <- as.character(driver$get_js(sprintf("(document.getElementById('%s') || {}).textContent || ''",
                qc("protein_qc-duplicate_removal-duplicate_missing_note"))))
            expect_match(note, "until Duplicate Removal itself is undone", fixed = TRUE)
            finalShoot(driver, "dia-7-duplicate-removal-sentence")
        })
})

test_that("DIA with limpa: the pages", {
    finalProteomics("prot_dia_limpa", "limpa", e2e_run_prot_dia_limpa_qc, e2e_run_prot_dia_limpa_normalization_export)
})

test_that("TMT: the pages", {
    finalProteomics("prot_tmt", "tmt", e2e_run_prot_protein_qc, e2e_run_prot_normalization_export)
})

test_that("LFQ: the pages", {
    finalProteomics("prot_lfq", "lfq", e2e_run_prot_protein_qc, e2e_run_prot_normalization_export)
})

finalPages <- c("1-import" = "import", "2-design" = "design", "3-qc" = "qc", "4-norm" = "norm", "5-da" = "de",
    "6-summary" = "summary")

test_that("metabolomics: the pages", {
    case_id <- "ux-final-metab"
    finalJourney(case_id, function(driver, root) {
        lane <- read_e2e_manifest()[["metab_lc"]]
        e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
        e2e_select_omics(driver, "metabolomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 600000L)
        e2e_run_metab_normalization_export(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "normalization", "complete", timeout = 600000L)
        e2e_run_metab_da(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "differential_analysis", "complete", timeout = 600000L)
        for (page in names(finalPages)) finalPage(driver, "metabolomics", finalPages[[page]],
            paste("metab", page, sep = "-"))
    })
})

test_that("lipidomics: the pages", {
    case_id <- "ux-final-lipid"
    finalJourney(case_id, function(driver, root) {
        lane <- read_e2e_manifest()[["lipid_canonical"]]
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 600000L)
        e2e_run_lipid_normalization_export(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 600000L)
        e2e_run_lipid_da(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 600000L)
        for (page in names(finalPages)) finalPage(driver, "lipidomics", finalPages[[page]],
            paste("lipid", page, sep = "-"))
    })
})

test_that("transcriptomics: the pages", {
    case_id <- "ux-final-trx"
    helpers <- new.env(parent = environment())
    for (expr in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
        if (identical(expr[[1L]], as.name("<-"))) eval(expr, helpers)
    }
    reference <- trxDeclReference("trx_edge_12")
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    finalJourney(case_id, function(driver, root) {
        timeout <- 600000L
        e2e_wait_for_selector(driver, "tile-transcriptomics", timeout = 60000L)
        e2e_select_omics(driver, "transcriptomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        helpers$.e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = timeout)
        helpers$.e2e_trx_design(driver, design, timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "design_matrix", "complete", timeout = timeout)
        helpers$.e2e_trx_qc(driver, timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "quality_control", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "norm", timeout = timeout)
        e2e_choose_ruv_design(driver, "transcriptomics", "groups_all_features", timeout = timeout)
        e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "normalization", "complete", timeout = timeout)
        e2e_switch_workflow_tab(driver, "transcriptomics", "de", timeout = timeout)
        e2e_click_testid(driver, "trx-da-run", timeout = timeout)
        e2e_wait_for_step_status(driver, "transcriptomics", "differential_analysis", "complete", timeout = timeout)
        for (page in names(finalPages)) finalPage(driver, "transcriptomics", finalPages[[page]],
            paste("trx", page, sep = "-"))
    })
})

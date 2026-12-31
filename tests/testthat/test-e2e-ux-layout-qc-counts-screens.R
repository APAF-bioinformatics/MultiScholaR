# Pictures of the proteomics counts figure (ux-layout-qc-counts-fit-1231) at 1366x768 and 1024x768, on screen and the
# saved copy. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
library(testthat)

countsShoot <- function(driver, dir, name) {
    outside <- character()
    drawn <- function() driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-plot-output img'))",
        ".filter(i => i.offsetParent).map(i => i.width + 'x' + i.height + ':' + i.src.slice(-80)).join('|')"))
    for (width in c(1366L, 1024L)) {
        # set_window_size() waits for an idle that may never come (test-e2e-ux-layout-home.R): wait here instead
        driver$set_window_size(width, 768L, wait = FALSE)
        Sys.sleep(15)
        before <- drawn()
        Sys.sleep(5)
        expect_identical(drawn(), before, info = paste(name, width, "the figures are still being redrawn"))
        # every figure stays inside its column and the page, and its wrapper is as tall as the figure
        out <- as.character(driver$get_js(paste0("Array.from(document.querySelectorAll('.jqui-wrapper'))",
            ".filter(w => w.offsetParent).filter(w => { const b = w.getBoundingClientRect(), p = w.firstElementChild",
            ".getBoundingClientRect(), c = w.parentElement.getBoundingClientRect(), page = document.querySelector(",
            "'.content-wrapper').getBoundingClientRect(); return b.right > c.right + 1 || p.right > c.right + 1 ||",
            " p.bottom > b.bottom + 1 || p.bottom > page.bottom + 1; }).map(w => w.firstElementChild.id).join()")))
        if (nzchar(out)) outside <- c(outside, paste(name, width, out))
        driver$run_js("window.scrollTo(0, 0)")
        driver$get_screenshot(file.path(dir, sprintf("%s-%d.png", name, width)), selector = "scrollable_area")
    }
    driver$set_window_size(1366L, 768L, wait = FALSE)
    Sys.sleep(5)
    outside
}

countsJourney <- function(lane_id, prefix, qc, normalise, peptide, tabs = "qc_tabs_lfq",
        limpa = FALSE) {
    dir <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
    skip_if(!nzchar(dir), "MULTISCHOLAR_SCREENS_DIR is not set")
    # a repeat of one journey's pictures only, for example MULTISCHOLAR_SCREENS_ONLY=dia-ruv
    only <- Sys.getenv("MULTISCHOLAR_SCREENS_ONLY")
    skip_if(nzchar(only) && only != prefix, "another journey's pictures were asked for")
    skip_if_no_e2e_browser()
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            base::options(multischolar.test_mode = TRUE)
            library(MultiScholaR)
            run_app(test_mode = TRUE)
        }
    })
    case_id <- paste0("ux-counts-", prefix)
    driver <- shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L,
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
    on.exit(e2e_stop_driver(driver), add = TRUE)
    root <- tempfile("counts-screens-")
    dir.create(root)
    e2e_with_failure_artifacts(driver, case_id, {
        outside <- character()
        lane <- read_e2e_manifest()[[lane_id]]
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_lane_inputs(driver, lane)
        if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA",
            timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 180000L)
        qc(driver, timeout = 600000L)
        # the limpa route's QC tab status is not waited on (P-16): its last QC state is
        if (limpa) e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
        else e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 600000L)
        input <- function(id) e2e_input_id("proteomics", "qc", id)
        e2e_set_input_and_idle(driver, input(tabs), "Protein QC", timeout = 60000L)
        e2e_set_input_and_idle(driver, input("protein_qc-protein_filter_tabs"), if (limpa) "Peptide Count Filter" else
            "Protein Replicate Filter", timeout = 60000L)
        outside <- c(outside, countsShoot(driver, dir, paste0(prefix, "-qc-last")))
        if (peptide) {
            e2e_set_input_and_idle(driver, input("qc_tabs_lfq"), "Peptide QC", timeout = 60000L)
            e2e_set_input_and_idle(driver, input("peptide_qc-peptide_filter_tabs"), "Q-Value Filter",
                timeout = 60000L)
            outside <- c(outside, countsShoot(driver, dir, paste0(prefix, "-qc-first")))
        }
        normalise(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization", timeout = 180000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "norm", "norm_qc_tabs"), "Post-Normalisation QC",
            timeout = 60000L)
        outside <- c(outside, countsShoot(driver, dir, paste0(prefix, "-norm")))
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "norm", "norm_qc_tabs"), "Correlation Filtering",
            timeout = 60000L)
        outside <- c(outside, countsShoot(driver, dir, paste0(prefix, "-final")))
        expect_identical(outside, character())
        saved <- list.files(root, "_combined_plots\\.png$", recursive = TRUE, full.names = TRUE)
        expect_gt(length(saved), 0L)
        saved <- utils::tail(saved[order(file.mtime(saved))], 3L)
        file.copy(saved, file.path(dir, paste0(prefix, "-saved-", basename(saved))))
    })
}

test_that("DIA: the counts figure", {
    countsJourney("prot_dia", "dia", e2e_run_prot_dia_qc, e2e_run_prot_dia_normalization_export, TRUE)
})

test_that("LFQ: the counts figure", {
    countsJourney("prot_lfq", "lfq", e2e_run_prot_protein_qc, e2e_run_prot_normalization_export, FALSE,
        "qc_tabs_tmt")
})

test_that("TMT: the counts figure", {
    countsJourney("prot_tmt", "tmt", e2e_run_prot_protein_qc, e2e_run_prot_normalization_export, FALSE,
        "qc_tabs_tmt")
})

test_that("DIA with RUV: the counts figure under Post-Normalisation QC and Correlation Filtering", {
    countsJourney("prot_dia", "dia-ruv", e2e_run_prot_dia_qc,
        function(driver, timeout) e2e_run_prot_dia_normalization_export(driver, timeout,
            ruv_design = "groups_all_features"), FALSE)
})

test_that("DIA with limpa: the counts figure", {
    countsJourney("prot_dia_limpa", "limpa", e2e_run_prot_dia_limpa_qc, e2e_run_prot_dia_limpa_normalization_export,
        TRUE, limpa = TRUE)
})

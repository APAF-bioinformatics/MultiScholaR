# Screenshots of the figures that must fit their room (heat map title, comparison list, normalisation figures) on one
# lipid and one protein route, at 1366 x 768 and 1024 x 768, both themes, with long group names. Runs only when
# MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
library(testthat)

screensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
fitLong <- function(groups) paste0(groups, "_heat_inactivated_donor")

fitShoot <- function(driver, name, id) {
    driver$run_js(sprintf("document.getElementById('%s').scrollIntoView({block: 'start'}); window.scrollBy(0, -130)", id))
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(screensDir(), paste0(name, "-", theme, ".png")), selector = "viewport")
    }
    driver$run_js("document.body.classList.remove('dark-mode'); window.scrollTo(0, 0)")
}

fitJourney <- function(short, omic, lane_name, design, analyse) {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- paste0("ux-figure-fit-", short)
    lane <- read_e2e_manifest()[[lane_name]]
    lane$expected_contrasts <- list(paste(fitLong(strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]),
        collapse = "_vs_"))
    # the design helpers read the lane's groups through this one function
    env <- environment(design)
    read <- env$e2e_read_lane_design
    env$e2e_read_lane_design <- function(lane) {
        table <- read(lane)
        table$group <- fitLong(table$group)
        table
    }
    on.exit(env$e2e_read_lane_design <- read, add = TRUE)
    root <- tempfile("screens-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        analyse(driver, lane, case_id, root, design)
        heat <- function(input) e2e_input_id(omic, "da", input)
        e2e_switch_workflow_tab(driver, omic, if (omic == "proteomics") "differential_expression" else "de",
            timeout = 120000L)
        e2e_set_input_and_idle(driver, heat("da_results_tabs"), "Heatmap", timeout = 240000L)
        Sys.sleep(8)
        norm_tab <- if (omic == "proteomics") "normalization" else "norm"
        for (width in c(1366L, 1024L)) {
            driver$set_window_size(width, 768L, wait = FALSE)
            e2e_switch_workflow_tab(driver, omic, if (omic == "proteomics") "differential_expression" else "de",
                timeout = 120000L)
            Sys.sleep(8)
            fitShoot(driver, paste0(short, "-heatmap-", width), heat("da_results_tabs"))
            fitShoot(driver, paste0(short, "-heatmap-plot-", width), heat("heatmap_plot"))
            e2e_switch_workflow_tab(driver, omic, norm_tab, timeout = 120000L)
            e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "norm_qc_tabs"), "PCA", timeout = 120000L)
            Sys.sleep(8)
            message("SCREENS ", short, " ", width, " PCA figure and page width: ", driver$get_js(paste0(
                "(function() { var i = Array.from(document.querySelectorAll('.tab-pane.active .shiny-image-output img'))",
                ".filter(function(e) { return e.offsetParent !== null && e.clientWidth > 0; }); return i.map(function(e) ",
                "{ return e.clientWidth + 'x' + e.clientHeight; }).join(' ') + ' | page ' + document.documentElement.scrollWidth",
                " + ' of ' + window.innerWidth; })()")))
            fitShoot(driver, paste0(short, "-pca-", width), e2e_input_id(omic, "norm", "norm_qc_tabs"))
        }
        driver$set_window_size(1366L, 768L, wait = FALSE)
        e2e_switch_workflow_tab(driver, omic, if (omic == "proteomics") "differential_expression" else "de",
            timeout = 120000L)
        Sys.sleep(5)
        e2e_click_input_id(driver, heat("save_heatmap"), timeout = 120000L)
        Sys.sleep(8)
        saved <- list.files(root, "_heatmap[.]png$", recursive = TRUE, full.names = TRUE)
        expect_gte(length(saved), 1L) # one file per assay
        file.copy(saved[[1L]], file.path(screensDir(), paste0(short, "-saved-heatmap.png")))
    })
}

test_that("protein route: heat map and normalisation figures with long group names", {
    fitJourney("prot", "proteomics", "prot_dia", e2e_complete_prot_design_from_manifest,
        function(driver, lane, case_id, root, design) {
            e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
            guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
            e2e_upload_lane_inputs(driver, lane)
            e2e_click_process_import(driver, "proteomics")
            e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
            design(driver, lane, timeout = 120000L)
            e2e_run_prot_dia_qc(driver, timeout = 180000L)
            e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
            e2e_run_prot_dia_normalization_export(driver, timeout = 240000L)
            e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
            e2e_run_prot_da(driver, timeout = 240000L)
            e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 240000L)
            Sys.sleep(15)
        })
})

test_that("lipid route: heat map and normalisation figures with long group names", {
    fitJourney("lipid", "lipidomics", "lipid_canonical", e2e_complete_lipid_design_from_manifest,
        function(driver, lane, case_id, root, design) {
            e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
            e2e_upload_lane_inputs(driver, lane)
            e2e_click_process_import(driver, "lipidomics")
            e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 120000L)
            design(driver, lane, timeout = 180000L)
            e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
            e2e_run_lipid_normalization_export(driver, timeout = 240000L)
            e2e_wait_for_step_status(driver, "lipidomics", "normalization", "complete", timeout = 240000L)
            e2e_run_lipid_da(driver, timeout = 240000L)
            e2e_wait_for_step_status(driver, "lipidomics", "differential_analysis", "complete", timeout = 240000L)
            Sys.sleep(15)
        })
})

# The journeys above run with RUV; this is the third correlation figure of a run without it, as its file is written.
test_that("the third correlation figure of an RNA run without RUV, its title wrapped", {
    skip_if(!nzchar(screensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    dir.create(screensDir(), showWarnings = FALSE, recursive = TRUE)
    path <- file.path(screensDir(), "rna-no-ruv-correlation-file.png")
    pairs <- data.frame(pearson_correlation = seq(0.9, 0.99, length.out = 30L))
    saveFigureFile(path, omicsFitFigureTitle(trxPearsonPlot(pairs,
        "Sample correlation: after TMM (no unwanted variation removed)"), 7, 6), width = 7, height = 6, dpi = 150)
    expect_true(file.exists(path))
})

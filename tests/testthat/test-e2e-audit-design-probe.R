# Screenshots at 1366 x 768, both themes, of the states of the Design page (proteomics, lipidomics) and of the
# stand-alone design window, for the owner to look at, with a check that Save Design is on the screen. Runs only when
# MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic fixtures only.
library(testthat)

designScreensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

designScreensShoot <- function(driver, name) {
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(designScreensDir(), paste0(name, "-", theme, ".png")), selector = "viewport")
    }
    driver$run_js("document.body.classList.remove('dark-mode')")
}

# From the top: the picture, then whether Save Design is on the screen, and what the bar says.
designScreensState <- function(driver, save, name) {
    Sys.sleep(3)
    driver$run_js("window.scrollTo(0, 0)")
    designScreensShoot(driver, name)
    seen <- driver$get_js(sprintf(paste0("(function() { var e = document.getElementById('%1$s'); ",
        "if (!e) return 'absent'; var r = e.getBoundingClientRect(); var w = document.getElementById('%1$s_why'); ",
        "return [Math.round(r.top), Math.round(r.bottom), window.innerHeight, e.disabled, w ? w.textContent : '']",
        ".join(' | '); })()"), save))
    line <- paste0("SCREENS ", name, ": ", seen)
    message(line)
    cat(line, "\n", sep = "", file = file.path(designScreensDir(), "checks.txt"), append = TRUE)
    at <- suppressWarnings(as.numeric(strsplit(as.character(seen), " | ", fixed = TRUE)[[1L]][1:3]))
    expect_true(!anyNA(at) && at[[1L]] >= 0 && at[[2L]] <= at[[3L]], info = line)
    driver$run_js("window.scrollTo(0, document.body.scrollHeight / 3)")
    Sys.sleep(1)
    designScreensShoot(driver, paste0(name, "-scrolled"))
    driver$run_js("window.scrollTo(0, 0)")
}

designScreensJourney <- function(omic, lane_id, short) {
    skip_if(!nzchar(designScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(designScreensDir(), showWarnings = FALSE, recursive = TRUE)
    proteomics <- identical(omic, "proteomics")
    case_id <- paste0("ux-design-screens-", short)
    lane <- read_e2e_manifest()[[lane_id]]
    root <- tempfile("screens-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    tab <- if (proteomics) "design_matrix" else "design"
    builder <- function(input) e2e_input_id(omic, "design", paste0("builder-", input))
    set <- function(input, value) e2e_set_input_and_idle(driver, builder(input), value, timeout = 60000L)
    click <- function(input) {
        e2e_click_input_id(driver, builder(input), timeout = 60000L)
        e2e_wait_for_idle(driver, timeout = 120000L)
    }
    state <- function(name) designScreensState(driver, builder("save_results"), paste0(short, "-", name))
    note <- function(label, js = "(function(){var p=document.querySelector('.omic-design-page');var g=function(q){var e=p.querySelector(q);return e?e.innerText.replace(/\\s+/g,' '):'-'};return 'NEXT '+[].filter.call(document.querySelectorAll('.omic-next'),function(e){return e.offsetParent}).map(function(e){return e.innerText.trim()}).join(' // ')+' | BAR '+g('.omic-status')+' | CARD '+g('.omic-card')+' | STEPS '+[].map.call(p.querySelectorAll('.omic-design-steps, .omic-design-steps + p'),function(e){return e.innerText.replace(/\\s+/g,' ')}).join(' / ')+' | NOTE '+g('.alert-info')+' | TOAST '+[].map.call(document.querySelectorAll('.shiny-notification'),function(e){return e.innerText}).join(' / ')})()") {
        line <- paste0("AUDIT ", label, ": ", driver$get_js(js))
        message(line); cat(line, "\n", sep = "", file = file.path(designScreensDir(), "audit.txt"), append = TRUE)
    }
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, if (proteomics) "prot-tab-setup" else "lipid-tab-import", timeout = 60000L)
        if (proteomics) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_switch_workflow_tab(driver, omic, tab, timeout = 120000L)
        state("1-no-data")

        e2e_switch_workflow_tab(driver, omic, if (proteomics) "setup_import" else "import", timeout = 120000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, omic)
        e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
        e2e_switch_workflow_tab(driver, omic, tab, timeout = 120000L)
        set("main_tabs", "Factors")
        state("2-imported")

        design <- e2e_read_lane_design(lane)
        name_column <- intersect(c("sample", "Run"), names(design))[[1L]]
        groups <- unique(design$group)
        for (group in groups) {
            set("new_factor", group)
            click("add_factor")
        }
        set("main_tabs", "Assign Metadata")
        available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
        assign <- function(group) {
            chosen <- e2e_match_available_values(design[[name_column]][design$group == group], available)
            e2e_set_selectize_values(driver, builder("selected_runs"), chosen, timeout = 60000L)
            e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 60000L, multiple = FALSE)
            click("assign_metadata")
        }
        assign(groups[[1L]])
        state("3-one-group-assigned")
        for (group in groups[-1L]) assign(group)
        set("main_tabs", "Contrasts")
        e2e_set_selectize_values(driver, builder("contrast_group1"), groups[[2L]], timeout = 60000L, multiple = FALSE)
        e2e_set_selectize_values(driver, builder("contrast_group2"), groups[[1L]], timeout = 60000L, multiple = FALSE)
        click("add_contrast")
        state("4-ready")
        click("save_results")
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
        Sys.sleep(8)
        state("5-saved")
        note("after plain save")
        for (size in list(c(1024L, 768L), c(1440L, 900L))) {
            driver$set_window_size(size[[1L]], size[[2L]], wait = FALSE)
            Sys.sleep(5)
            busy <- vapply(1:20, function(i) { Sys.sleep(0.5); isTRUE(driver$get_js("document.documentElement.classList.contains('shiny-busy')")) }, logical(1))
            note(paste("busy of 20 looks at", size[[1L]], "=", sum(busy)))
            tag <- paste0("w", size[[1L]])
            state(paste0("size-", tag))
            note(paste("layout", tag), "(function(){var r=[];r.push('page '+document.documentElement.scrollWidth+'/'+window.innerWidth);document.querySelectorAll('.omic-design-page *').forEach(function(e){if(e.offsetParent&&e.getBoundingClientRect().right>window.innerWidth+1&&!e.closest('.dataTables_scroll'))r.push(e.tagName+'#'+e.id)});var u=[];document.querySelectorAll('.omic-design-page input,.omic-design-page select,.omic-design-page textarea').forEach(function(e){if(!(e.labels&&e.labels.length)&&!e.getAttribute('aria-label')&&!e.getAttribute('aria-labelledby'))u.push(e.id||e.name||e.type+'.'+e.className)});return r.slice(0,15).join(' ; ')+' || no label: '+u.join(' ; ')})()")
        }
        driver$set_window_size(1366L, 768L, wait = FALSE); Sys.sleep(5)
        control <- e2e_input_id(omic, "design", "ruv_control_list")
        e2e_set_input_and_idle(driver, control, "Lipid_1", timeout = 60000L)
        Sys.sleep(2)
        note("after typing a RUV control list")
        e2e_set_input_and_idle(driver, control, "", timeout = 60000L)
        driver$run_js("document.querySelectorAll('.omic-design-page details').forEach(function(d){d.open=true})")
        available <- e2e_selectize_option_values(driver, builder("sample_role_runs"), timeout = 60000L)
        e2e_set_selectize_values(driver, builder("sample_role_runs"), available[[1L]], timeout = 60000L)
        set("sample_role_type", "qc")
        click("set_sample_role")
        Sys.sleep(2)
        note("QC type set, not saved")
        click("save_results")
        Sys.sleep(12)
        note("QC type, after save")
        designScreensShoot(driver, "lipid-6-qc-saved")
    })
}

test_that("audit: lipid journey", {
    designScreensJourney("lipidomics", "lipid_canonical", "lipid")
})

test_that("audit: the design window over existing files: keep them, then save again", {
    skip_if(!nzchar(designScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    lane <- read_e2e_manifest()[["prot_dia"]]
    folder <- withr::local_tempdir(); store <- withr::local_tempdir()
    writeLines("old", file.path(folder, "design_matrix.tab"))
    inputs <- list(data_tbl = as.data.frame(vroom::vroom(e2e_lane_seed_path(lane), show_col_types = FALSE)),
        config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")),
        column_mapping = list(run_col = "Run", quantity_col = "Precursor.Quantity"))
    ns <- asNamespace("MultiScholaR")
    app <- shiny::shinyApp(ui = ns$designAppletUi(), server = ns$designAppletServer(inputs, folder,
        file.path(folder, "design_matrix_results.rds"), store, new.env(parent = emptyenv())))
    driver <- shinytest2::AppDriver$new(app, width = 1366L, height = 768L, timeout = 120000L, load_timeout = 180000L)
    on.exit(driver$stop(), add = TRUE)
    driver$wait_for_idle(timeout = 120000L)
    say <- function(label) { line <- paste0("WINDOW ", label, ": modal=", driver$get_js("(document.querySelector('.modal.in, .modal.show')||{innerText:'none'}).innerText.replace(/\\s+/g,' ')"),
        " | bar=", driver$get_js("(document.querySelector('.omic-status')||{innerText:'?'}).innerText.replace(/\\s+/g,' ')"), " | file=", readLines(file.path(folder, "design_matrix.tab"), n = 1L))
        message(line); cat(line, "\n", sep = "", file = file.path(designScreensDir(), "audit.txt"), append = TRUE) }
    id <- function(x) paste0("designBuilder-", x)
    for (g in c("WT", "KO")) { driver$set_inputs(!!id("new_factor") := g); driver$click(id("add_factor")); driver$wait_for_idle() }
    driver$set_inputs(`designBuilder-main_tabs` = "Assign Metadata"); Sys.sleep(3)
    runs <- e2e_selectize_option_values(driver, id("selected_runs"), timeout = 60000L)
    for (g in c("WT", "KO")) {
        e2e_set_selectize_values(driver, id("selected_runs"), runs[startsWith(toupper(runs), g)], timeout = 60000L)
        e2e_set_selectize_values(driver, id("factor1_select"), g, timeout = 60000L, multiple = FALSE)
        Sys.sleep(3); driver$click(id("assign_metadata")); Sys.sleep(3)
    }
    say("before save")
    driver$click(id("save_results")); Sys.sleep(5); say("first save")
    driver$run_js("document.querySelector('.modal [data-dismiss=modal], .modal [data-bs-dismiss=modal]').click()"); Sys.sleep(2); say("kept the files")
    driver$click(id("save_results")); Sys.sleep(5); say("second save")
    driver$click("confirm_replace"); Sys.sleep(5); say("replaced")
})

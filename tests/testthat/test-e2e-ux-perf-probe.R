# Measurement only: how long the browser takes to repaint and to show a tab, on the Integration pages and on the
# proteomics Differential abundance page, and which animations run. Synthetic data. Runs only when MSR_PERF_OUT is set.
library(testthat)

perfOut <- function() Sys.getenv("MSR_PERF_OUT")
perfSay <- function(...) {
    line <- paste0("PERF ", ...)
    message(line)
    cat(line, "\n", sep = "", file = file.path(perfOut(), "perf.txt"), append = TRUE)
}

# Milliseconds from a change to the second painted frame after it, `n` times; `change` is JavaScript run with `i`.
perfFrames <- function(driver, change, n = 6L) {
    driver$run_js(sprintf(paste0("window.msrMs = null; (function() { var out = [], i = 0; function one() { ",
        "var t = performance.now(); %s; requestAnimationFrame(function() { requestAnimationFrame(function() { ",
        "out.push(Math.round(performance.now() - t)); if (++i < %d) setTimeout(one, 300); else window.msrMs = out; ",
        "}); }); } one(); })()"), change, n))
    driver$wait_for_js("window.msrMs !== null", timeout = 600000L)
    paste(unlist(driver$get_js("window.msrMs")), collapse = ",")
}

perfAnimations <- function(driver) as.character(driver$get_js(paste0(
    "document.getAnimations().map(function(a) { var e = a.effect && a.effect.target; return (a.animationName || ",
    "a.transitionProperty || 'script') + ' on ' + (e ? e.tagName + '#' + e.id + '.' + String(e.className) + ",
    "' parent ' + (e.parentElement ? e.parentElement.tagName + '#' + e.parentElement.id + '.' + ",
    "String(e.parentElement.className) : '') + (e.offsetParent === null ? ' (not displayed)' : ' (displayed)') : '?') + ",
    "' ' + a.playState; }).join(' ; ') || 'none'")))

# One state: the page at rest (ten frames with no change), a full repaint (the theme toggled), and the animations.
perfState <- function(driver, state) {
    Sys.sleep(10)
    busy <- driver$get_js("document.documentElement.classList.contains('shiny-busy')")
    perfSay(state, " elements ", driver$get_js("document.getElementsByTagName('*').length"), " shiny-busy ", busy)
    perfSay(state, " animations ", perfAnimations(driver))
    perfSay(state, " frame-at-rest-ms ", perfFrames(driver, "void 0"))
    perfSay(state, " repaint-theme-ms ", perfFrames(driver, "document.body.classList.toggle('dark-mode', i % 2 === 0)"))
    driver$run_js("document.body.classList.remove('dark-mode')")
}

# Click-to-shown: leave to `away`, then click `back` and wait for two painted frames.
perfClick <- function(driver, state, away, back) {
    times <- vapply(1:4, function(k) {
        driver$run_js(sprintf("$(%s).tab('show')", jsonlite::toJSON(away, auto_unbox = TRUE)))
        Sys.sleep(3)
        perfFrames(driver, sprintf("document.querySelector(%s).click()", jsonlite::toJSON(back, auto_unbox = TRUE)), 1L)
    }, character(1))
    perfSay(state, " click-to-shown-ms ", paste(times, collapse = ","))
}

perfIntApp <- function() {
    app <- tempfile("intapp-")
    dir.create(app)
    writeLines(c("library(MultiScholaR)",
        "utils::assignInNamespace('integrationMofaCapability', function(...) list(available = TRUE, reason = NA_character_),",
        "    'MultiScholaR')",
        "MultiScholaR::run_app(test_mode = TRUE)"), file.path(app, "app.R"))
    app
}

test_that("Integration: repaint and click-to-shown", {
    skip_if(!nzchar(perfOut()), "MSR_PERF_OUT is not set")
    skip_if_no_e2e_browser()
    corpus <- normalizePath(testthat::test_path("..", "testdata", "integration", "corpus"), mustWork = TRUE)
    driver <- shinytest2::AppDriver$new(perfIntApp(), width = 1366L, height = 768L, timeout = 120000L,
        load_timeout = 180000L)
    on.exit(driver$stop(), add = TRUE)
    tab <- function(value) sprintf("ul[id$='integration_tabs'] a[data-value='%s']", value)
    open <- function(value) {
        driver$run_js(sprintf("$(%s).tab('show')", jsonlite::toJSON(tab(value), auto_unbox = TRUE)))
        Sys.sleep(10)
    }
    press <- function(testid) {
        driver$run_js(sprintf("document.querySelector('[data-testid=\"%s\"]').click()", testid))
        Sys.sleep(20)
    }
    case_id <- "ux-perf-integration"
    root <- tempfile("perf-")
    dir.create(root)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, c("proteomics", "metabolomics", "lipidomics", "transcriptomics"), timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    Sys.sleep(10)
    driver$run_js("$(\"a[data-value='integration_tab']\").tab('show')")
    Sys.sleep(10)
    perfState(driver, "int-01")
    perfClick(driver, "int-01", tab("alignment"), tab("import"))
    folders <- list.dirs(root)
    integration <- folders[basename(folders) == "integration" & !grepl("/(results|scripts)/", folders)]
    target <- integration[basename(dirname(integration)) == case_id][[1L]]
    for (omic in list.dirs(corpus, recursive = FALSE)) {
        dir.create(file.path(target, basename(omic)), showWarnings = FALSE, recursive = TRUE)
        file.copy(list.files(omic, full.names = TRUE), file.path(target, basename(omic)), overwrite = TRUE)
    }
    open("import")
    press("integration-import-rescan")
    press("integration-import-commit")
    open("alignment")
    perfState(driver, "int-05")
    perfClick(driver, "int-05", tab("import"), tab("alignment"))
    press("integration-alignment-confirm")
    perfState(driver, "int-06")
    perfClick(driver, "int-06", tab("import"), tab("alignment"))
    open("model")
    perfState(driver, "int-07")
    perfClick(driver, "int-07", tab("alignment"), tab("model"))
})

test_that("proteomics Differential abundance: repaint and click-to-shown", {
    skip_if(!nzchar(perfOut()), "MSR_PERF_OUT is not set")
    skip_if_no_e2e_browser()
    case_id <- "ux-perf-da"
    root <- tempfile("perf-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    lane <- read_e2e_manifest()[["prot_dia"]]
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_run_prot_dia_qc(driver, timeout = 600000L)
    e2e_run_prot_dia_normalization_export(driver, timeout = 600000L)
    e2e_run_prot_da(driver, timeout = 600000L)
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    Sys.sleep(15)
    perfState(driver, "prot-da")
    link <- function(value) sprintf("a[data-value='%s']", value)
    current <- as.character(driver$get_js("(function(){ var a = Array.from(document.querySelectorAll('li.active > a[data-value]')).filter(function(x){return /differential/.test(x.getAttribute('data-value')) && x.offsetParent !== null;})[0]; return a ? a.getAttribute('data-value') : ''; })()"))
    perfSay("prot-da tab value '", current, "'")
    if (nzchar(current)) perfClick(driver, "prot-da", link("normalization"), link(current))
})

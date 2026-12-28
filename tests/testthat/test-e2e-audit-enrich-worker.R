# AUDIT (throwaway branch): the Enrichment page in an app whose steps run in the background worker, as when installed.
library(testthat)
dirOut <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
note <- function(name, ...) {
    line <- gsub("[[:space:]]+", " ", paste0("AUDIT ", name, ": ", paste(..., collapse = " ")))
    message(line)
    cat(line, "\n", sep = "", file = file.path(dirOut(), "audit.txt"), append = TRUE)
}
workerDriver <- function(case_id) {
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process",
                multischolar.enrichment_background = TRUE,
                multischolar.background_launcher = function(code, args) {
                    # no outside service: the kernel answers with the test mode's fixed terms, a fetch is refused
                    if (grepl("enrichmentKernelBody", code)) code <- paste0("{ ns <- asNamespace('MultiScholaR'); ",
                        "f <- ns$runProtEnrichDeterministicProcessEnrichments; unlockBinding('processEnrichments', ns); ",
                        "assign('processEnrichments', f, ns); Sys.sleep(12); ", code, " }")
                    else if (grepl("nnotation|niprot|nrichment", code)) code <- "stop('no outside service in this test')"
                    MultiScholaR:::backgroundTaskStart(code, args)
                })
            library(MultiScholaR)
            application <- MultiScholaR:::WorkflowExecutionApplication$new()
            directory <- tempfile("application-")
            dir.create(directory)
            application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
            application$pid <- Sys.getpid()
            run_app(test_mode = TRUE, workflow_execution = application)
        }
    })
    shinytest2::AppDriver$new(app_dir = app, name = case_id, seed = 20260428L, timeout = 90000L,
        load_timeout = 180000L, width = 1440L, height = 900L, screenshot_args = list(selector = "viewport"),
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}
# With the worker a step holds the buttons until it is confirmed: wait for the button before each press.
patient <- function() {
    env <- environment(e2e_run_prot_dia_qc)
    old <- list(id = env$e2e_click_input_id, testid = env$e2e_click_testid)
    ready <- function(driver, selector) tryCatch(driver$wait_for_js(sprintf(paste0("(function() { var e = ",
        "document.querySelector('%s'); return !!e && !e.disabled && !e.classList.contains('disabled'); })()"), selector),
        timeout = 120000L), error = function(e) note("button still off after 120 s", selector))
    env$e2e_click_input_id <- function(driver, id, ...) {
        Sys.sleep(2); ready(driver, paste0("[id=\"", id, "\"]")); old$id(driver, id, ...)
    }
    env$e2e_click_testid <- function(driver, id, ...) {
        Sys.sleep(2); ready(driver, paste0("[data-testid=\"", id, "\"]")); old$testid(driver, id, ...)
    }
}

test_that("Enrichment through the worker", {
    skip_if(!nzchar(dirOut()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    case_id <- "audit-enrich-worker"
    lane <- read_e2e_manifest()[["prot_dia"]]
    root <- tempfile("audit-"); dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    patient()
    driver <- workerDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    shoot <- function(name) driver$get_screenshot(file.path(dirOut(), paste0(name, ".png")), selector = "viewport")
    seen <- 0L
    fresh <- function() {
        log <- utils::capture.output(print(driver$get_logs()))
        new <- if (length(log) > seen) log[(seen + 1L):length(log)] else character()
        seen <<- length(log)
        new
    }
    unconfirmed <- function(name) {
        new <- fresh()
        note(paste(name, "'did not confirm' lines"), sum(grepl("did not confirm", new, fixed = TRUE)),
            unique(sub(".*(.{60}did not confirm.{60}).*", "\\1", grep("did not confirm", new, value = TRUE))))
    }
    enrich <- function(id) e2e_input_id("proteomics", "enrich", id)
    js <- function(code) as.character(driver$get_js(code))
    state <- function() js(sprintf(paste0("(function() { var b = document.getElementById('%s'), r = document.getElementById('%s'); ",
        "var t = Array.from(document.querySelectorAll('.omic-bar [id$=bar_status], .omic-next')).filter(function(e) ",
        "{ return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' / '); ",
        "var w = document.getElementById('%s_why'); return 'Run ' + (b.disabled ? 'off' : 'on') + ', results box ' + ",
        "(r && r.offsetParent !== null ? 'shown' : 'hidden') + ' | ' + (w ? w.innerText : '') + ' | ' + t; })()"),
        enrich("run_enrichment_analysis"), enrich("results_box"), enrich("run_enrichment_analysis")))
    watch <- function(name, seconds, until = NULL) {
        begun <- Sys.time(); last <- ""
        while (as.numeric(difftime(Sys.time(), begun, units = "secs")) < seconds) {
            now <- state()
            if (!identical(now, last)) note(name, sprintf("%.1f s", as.numeric(difftime(Sys.time(), begun, units = "secs"))), now)
            last <- now
            if (!is.null(until) && grepl(until, now)) break
            Sys.sleep(0.5)
        }
        last
    }
    done <- FALSE
    on.exit(if (!done) message(paste(utils::tail(utils::capture.output(print(driver$get_logs())), 200L), collapse = "\n")), add = TRUE, after = FALSE)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, "proteomics", timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis", timeout = 120000L)
    Sys.sleep(3); note("before any analysis", state()); shoot("w1-not-ready")
    e2e_run_prot_dia_qc(driver, timeout = 300000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 300000L)
    unconfirmed("quality control")
    e2e_run_prot_dia_normalization_export(driver, timeout = 900000L)
    e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 900000L)
    unconfirmed("normalisation")
    e2e_run_prot_da(driver, timeout = 300000L)
    # the user moves on at once: how long the analysis on the other page keeps this page's Run off
    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis", timeout = 120000L)
    watch("differential analysis on the other tab", 150, "Run on")
    e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
    unconfirmed("differential analysis")
    driver$run_js("window.scrollTo(0, 0)"); note("ready", state()); shoot("w2-ready")

    # labels, names and what keyboard focus reaches
    note("inputs without a label", js(sprintf(paste0("Array.from(document.querySelectorAll('input, select, textarea, button'))",
        ".filter(function(e) { return e.offsetParent !== null && e.id.indexOf('-enrich-') > 0; }).filter(function(e) { return ",
        "!(e.labels && e.labels.length) && !e.getAttribute('aria-label') && !e.getAttribute('aria-labelledby') && ",
        "!(e.tagName === 'BUTTON' && e.innerText.trim()); }).map(function(e) { return e.tagName + '#' + e.id; }).join(', ')"))))
    key <- function(name, code, text) {
        browser <- driver$get_chromote_session()
        browser$Input$dispatchKeyEvent(type = "keyDown", key = name, code = code, text = text,
            windowsVirtualKeyCode = if (code == "Space") 32L else 13L)
        browser$Input$dispatchKeyEvent(type = "keyUp", key = name, code = code, windowsVirtualKeyCode = if (code == "Space") 32L else 13L)
    }
    focus <- function(id) driver$run_js(sprintf("document.getElementById('%s').focus()", id))
    fresh()
    focus(enrich("run_enrichment_analysis")); key("Enter", "Enter", "\r")
    first <- watch("run 1 (Enter)", 120, "Done [0-9]")
    expect_match(first, "Run on")
    expect_match(first, "Done")
    Sys.sleep(3); note("run 1 end", state()); unconfirmed("enrichment run 1"); shoot("w3-done")
    for (size in list(c(1024L, 768L), c(1440L, 900L), c(640L, 700L))) {
        driver$set_window_size(size[1L], size[2L], wait = FALSE); Sys.sleep(5)
        name <- paste0("w4-", size[1L])
        for (y in c(0, 600, 1200)) { driver$run_js(sprintf("window.scrollTo(0, %d)", y)); Sys.sleep(1); shoot(paste0(name, "-", y)) }
        note(name, js(paste0("(function() { var w = document.documentElement.clientWidth; var all = Array.from(document.querySelectorAll(",
            "'.tab-pane.active *')).filter(function(e) { if (e.offsetParent === null) return false; var r = e.getBoundingClientRect(); ",
            "if (r.right <= w + 1) return false; for (var p = e.parentElement; p; p = p.parentElement) { var o = getComputedStyle(p).overflowX; ",
            "if (o === 'auto' || o === 'scroll' || o === 'hidden') return false; } return true; }); ",
            "return 'page ' + document.documentElement.scrollWidth + ' of ' + w + '; sticks out: ' + all.slice(0, 5).map(function(e) ",
            "{ return e.tagName + '.' + e.className + '#' + e.id; }).join(', '); })()")))
    }
    driver$set_window_size(1440L, 900L, wait = FALSE); Sys.sleep(4)
    focus(enrich("run_enrichment_analysis")); key(" ", "Space", " ")
    watch("run 2 (Space)", 8); shoot("w5-running-again")
    driver$run_js(sprintf("document.getElementById('%s').click()", enrich("enrichment_cancel")))
    Sys.sleep(4); note("cancelled with an earlier result", state()); shoot("w6-cancelled")

    # refused twice: the message must come again
    e2e_set_input_and_idle(driver, enrich("organism_taxid"), "abc", timeout = 120000L)
    messages <- function() js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e) { return e.innerText; }).join(' ## ')")
    for (i in 1:2) {
        driver$run_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e) { e.click(); })"); Sys.sleep(2)
        focus(enrich("run_enrichment_analysis")); key("Enter", "Enter", "\r")
        Sys.sleep(5); note(paste("refused", i), state(), "MESSAGES", messages())
    }
    driver$run_js("window.scrollTo(0, 0)"); shoot("w7-refused")
    # then the differential analysis is run again: what is said now
    e2e_set_input_and_idle(driver, enrich("organism_taxid"), "9606", timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 120000L)
    e2e_click_da_run(driver, "proteomics"); Sys.sleep(60)
    e2e_switch_workflow_tab(driver, "proteomics", "enrichment_analysis", timeout = 120000L); Sys.sleep(4)
    card <- "Array.from(document.querySelectorAll('.omic-card')).filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' ')"
    note("failed run, then a new differential analysis", state(), "CARD", js(card)); shoot("w8-refused-then-new-da")
    done <- TRUE
})

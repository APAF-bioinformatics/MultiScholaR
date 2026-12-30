# The Normalisation page with the background worker, as the installed app runs it: Run, Apply, Skip, Reset and Run again,
# and a Run left before it finishes. For each press: when the page shows the outcome and when the buttons are free again
# (they must be within 15 s). A press that does not finish is printed with what the page said, and the journey goes on.
# Run through ux-layout-norm-worker-free-run.R. Synthetic fixtures only.
library(testthat)

normFreeDriver <- function(case_id) {
    project <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    app <- local({
        app_project_dir <- project
        function() {
            setwd(app_project_dir)
            options(multischolar.test_mode = TRUE, multischolar.workflow_launcher = "process")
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
        load_timeout = 180000L, width = 1366L, height = 768L,
        options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
}

# The page's ids for one omic.
normFreeIds <- function(omic) {
    norm <- function(input) e2e_input_id(omic, "norm", input)
    prefix <- c(lipidomics = "lipid", proteomics = "prot", metabolomics = "metab")[[omic]]
    list(run = paste0(prefix, "-norm-run"), apply = norm("apply_correlation_filter"),
        skip = norm("skip_correlation_filter"), reset = norm("reset_normalization"))
}

# What the page says and which of its buttons are held, as one list.
normFreeLook <- function(driver, ids) {
    own <- sub("skip_correlation_filter$", "", ids$skip)
    jsonlite::fromJSON(driver$get_js(sprintf(paste0("(function(){",
        "var one = function(i){ return document.querySelector('[data-testid=\"' + i + '\"]') || document.getElementById(i); };",
        "var off = %s.filter(function(i){ var b = one(i); return !!b && (b.disabled || b.classList.contains('disabled') ||",
        " b.classList.contains('msr-pressed')); });",
        "var own = %s;",
        "var text = function(q){ return Array.from(document.querySelectorAll(q)).map(function(e){ return e.textContent; })",
        ".join(' ').replace(/\\s+/g, ' ').trim(); };",
        "var id = function(i){ return text('[id=\"' + own + i + '\"]'); };",
        "return JSON.stringify({off: off.join(' '), card: id('norm_card'), bar: id('bar_status'),",
        " why: [id('run_normalization_why'), id('apply_correlation_filter_why'), id('skip_correlation_filter_why')]",
        ".join(' ').trim(), notices: text('.shiny-notification')}); })()"),
        jsonlite::toJSON(unname(unlist(ids))), jsonlite::toJSON(own, auto_unbox = TRUE))))
}

# What has failed so far: a failure is noted and the journey goes on; the test fails at its end.
normFreeFailed <- new.env()

normFreeCheck <- function(ok, text) {
    if (!isTRUE(ok)) {
        message("NORMFREE FAILED: ", text)
        normFreeFailed$list <- c(normFreeFailed$list, text)
    }
}

# The browser's log of the application since the last call, and what the browser has confirmed so far.
normFreeLog <- function(driver, label) {
    log <- utils::capture.output(print(driver$get_logs()))
    log <- grep("R +(stderr|stdout)", log, value = TRUE)
    seen <- normFreeFailed$seen %||% 0L
    normFreeFailed$seen <- length(log)
    if (length(log) > seen) message("NORMFREE log ", label, ":\n", paste(utils::tail(log, length(log) - seen), collapse = "\n"))
    message("NORMFREE ", label, " confirmation state: ",
        driver$get_js("JSON.stringify(window.MultiScholaRPerf107AckState || null)"))
}

normFreeShot <- function(driver, name) {
    shots <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
    dir.create(shots, recursive = TRUE, showWarnings = FALSE)
    driver$get_screenshot(file.path(shots, paste0(name, ".png")))
}

# Press one button as a user can (only once it is on), with a picture half a second later, and time the step. `away` leaves
# for the Design page in the same script as the press. Finished: the card says `words` (away: no step's notice for 3 s).
# Free: Run, Apply and Skip are on again, no step's notice stands and no reason says a step is running. `early` presses
# Skip while this step runs: it must stand there switched off, or answer with a text. `quiet` (Run on a page that already
# shows a result): finished once no step's notice has stood for 3 s.
normFreePress <- function(driver, omic, button, words, label, away = FALSE, early = FALSE, quiet_end = away || early, limit = 300) {
    ids <- normFreeIds(omic)
    held <- ids[c("run", "apply", "skip")]
    id <- ids[[button]]
    find <- sprintf("(document.querySelector('[data-testid=\"%s\"]') || document.getElementById('%s'))", id, id)
    ready <- tryCatch({
        driver$wait_for_js(sprintf(paste0("(function(){var b=%s; return !!b && !b.disabled && ",
            "!b.classList.contains('disabled') && !b.classList.contains('msr-pressed');})()"), find), timeout = 120000L)
        TRUE
    }, error = function(error) FALSE)
    if (!ready) {
        message("NORMFREE ", omic, " ", label, ": NOT PRESSED, the button stayed off | ",
            paste(unlist(normFreeLook(driver, held)), collapse = " | "))
        normFreeShot(driver, paste(omic, label, "stayed-off", sep = "-"))
        normFreeCheck(FALSE, paste(omic, label, "not pressed"))
        return(invisible(NULL))
    }
    leave <- sprintf(paste0("var a = document.querySelector('#%s_workflow-workflow_tabs a[data-value=\"design\"]'); ",
        "if (a) a.click();"), omic)
    started <- proc.time()[["elapsed"]]
    driver$run_js(sprintf("%s.click(); %s", find, if (away) leave else ""))
    Sys.sleep(0.5)
    normFreeShot(driver, paste(omic, label, "running", sep = "-"))
    message("NORMFREE ", omic, " ", label, " while running | ", paste(unlist(normFreeLook(driver, held)), collapse = " | "))
    if (early) {
        skip <- sprintf("document.getElementById('%s')", ids$skip)
        stood <- jsonlite::fromJSON(driver$get_js(sprintf(paste0("(function(){ var b=%s; return JSON.stringify({shown: ",
            "!!b && b.offsetParent !== null, off: !!b && (b.disabled || b.classList.contains('disabled'))}); })()"), skip)))
        driver$run_js(sprintf("var b=%s; if (b) b.click();", skip))
        Sys.sleep(1)
        said <- normFreeLook(driver, held)
        message("NORMFREE ", omic, " ", label, " Skip pressed while Run goes: shown ", stood$shown, ", off ", stood$off,
            " | notices: ", said$notices, " | why: ", said$why)
        normFreeShot(driver, paste(omic, label, "early-skip", sep = "-"))
        normFreeCheck(stood$shown && (stood$off || nzchar(said$notices)), paste(omic, label, "early Skip"))
    }
    finished <- free <- ended <- NA_real_
    quiet <- NA_real_
    early_done <- FALSE
    last <- ""
    repeat {
        now <- proc.time()[["elapsed"]] - started
        seen <- normFreeLook(driver, held)
        working <- grepl("Applying", seen$notices, fixed = TRUE) || grepl("still running", seen$why, fixed = TRUE)
        if (working) ended <- now
        # While the run's own progress note stands, the card must not say the run is done.
        if (grepl("Running normalisation pipeline", seen$notices, fixed = TRUE) &&
            grepl("Normalisation done", seen$card, fixed = TRUE)) early_done <- TRUE
        if (is.na(finished)) {
            if (!quiet_end) {
                if (grepl(words, seen$card, fixed = TRUE)) finished <- now
            } else if (working) quiet <- NA_real_ else if (is.na(quiet)) quiet <- now else if (now - quiet >= 3)
                finished <- quiet
        }
        off <- setdiff(strsplit(seen$off, " ")[[1L]], "")
        # Every change of what holds the page, with its time.
        holding <- paste("off:", seen$off, "| why:", seen$why, "| notices:", seen$notices, "| bar:", seen$bar, "| card:", substr(seen$card, 1L, 60L))
        if (!identical(holding, last)) message("NORMFREE ", omic, " ", label, " at ", round(now, 1), " s | ", holding)
        last <- holding
        if (!is.na(finished) && !working && !length(off)) free <- now
        if (!is.na(free) || now > limit) break
        Sys.sleep(0.5)
    }
    normFreeCheck(!early_done, paste(omic, label, "card said done while the run went"))
    message("NORMFREE ", omic, " ", label, ": finished ", round(finished, 1), " s, last step seen ", round(ended, 1),
        " s, free ", round(free, 1), " s | ",
        paste(unlist(seen), collapse = " | "))
    normFreeShot(driver, paste(omic, label, "end", sep = "-"))
    normFreeLog(driver, paste(omic, label))
    # The early press is not carried out later.
    if (early) normFreeCheck(!grepl("Correlation filter: skipped", seen$card, fixed = TRUE), paste(omic, label, "early Skip ran later"))
    normFreeCheck(!is.na(finished), paste(omic, label, "did not finish"))
    normFreeCheck(!is.na(free) && free - max(finished, ended, na.rm = TRUE) <= 15, paste(omic, label, "buttons held"))
    if (away) {
        e2e_switch_workflow_tab(driver, omic, c(lipidomics = "norm", proteomics = "normalization", metabolomics = "norm")[[omic]],
            timeout = 120000L)
        normFreePress_shown <- tryCatch({
            driver$wait_for_js(sprintf(paste0("Array.from(document.querySelectorAll('[id$=\"-norm_card\"]'))",
                ".some(function(e){ return e.textContent.indexOf('%s') !== -1; })"), words), timeout = 15000L)
            TRUE
        }, error = function(error) FALSE)
        message("NORMFREE ", omic, " ", label, ": back on the page, the result is shown: ", normFreePress_shown)
        normFreeShot(driver, paste(omic, label, "back", sep = "-"))
        normFreeCheck(normFreePress_shown, paste(omic, label, "result not shown on return"))
    }
    invisible(NULL)
}

normFreeJourney <- function(driver, omic) {
    normFreeFailed$list <- normFreeFailed$seen <- NULL
    normFreePress(driver, omic, "run", "Normalisation done", "1-run")
    normFreePress(driver, omic, "run", "Normalisation done", "1b-early-skip", early = TRUE)
    normFreePress(driver, omic, "apply", "Correlation filter: applied", "2-apply")
    normFreePress(driver, omic, "skip", "Correlation filter: skipped", "3-skip")
    normFreePress(driver, omic, "reset", "Undone.", "4-reset")
    normFreePress(driver, omic, "run", "Normalisation done", "5-run-again")
    normFreePress(driver, omic, "reset", "Undone.", "6-reset")
    normFreePress(driver, omic, "run", "Normalisation done", "7-run-away", away = TRUE)
    log <- utils::capture.output(print(driver$get_logs()))
    message("NORMFREE ", omic, " log lines 'did not confirm': ", sum(grepl("did not confirm", log, fixed = TRUE)))
    expect_false(any(grepl("did not confirm", log, fixed = TRUE)), info = omic)
    expect_identical(as.character(normFreeFailed$list), character(), info = omic)
}

test_that("lipidomics with the worker: Run, Apply, Skip, Reset, Run again, Run while on another page", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    case_id <- "UXN-lipid"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    e2e_lipidomics_project_paths(root, case_id)
    driver <- normFreeDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
        e2e_select_omics(driver, "lipidomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "lipidomics")
        e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "lipidomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_lipid_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "lipidomics", "norm", timeout = 600000L)
        e2e_wait_for_selector(driver, "lipid-tab-norm", timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("lipidomics", "norm", "apply_itsd"), FALSE, timeout = 600000L)
        e2e_choose_ruv_design(driver, "lipidomics", "groups_all_features", timeout = 600000L)
        normFreeJourney(driver, "lipidomics")
    })
})

test_that("metabolomics with the worker: Run, Apply, Skip, Reset, Run again, Run while on another page", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["metab_lc"]]
    case_id <- "UXN-metab"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    e2e_metabolomics_project_paths(root, case_id)
    driver <- normFreeDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
        e2e_select_omics(driver, "metabolomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 600000L)
        e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 600000L)
        e2e_set_input_and_idle(driver, e2e_input_id("metabolomics", "norm", "apply_itsd"), FALSE, timeout = 600000L)
        e2e_choose_ruv_design(driver, "metabolomics", "groups_all_features", timeout = 600000L)
        normFreeJourney(driver, "metabolomics")
    })
})

test_that("DIA with the worker: Run, Apply, Skip, Reset, Run again, Run while on another page", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_dia"]]
    case_id <- "UXN-prot"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- normFreeDriver(case_id)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_prot_dia_qc(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 600000L)
        e2e_switch_workflow_tab(driver, "proteomics", "normalization", timeout = 600000L)
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 600000L)
        e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 600000L)
        normFreeJourney(driver, "proteomics")
    })
})

# The Normalisation page's server alone, for its tests.

#' The page's server alone, on plain reactive values; what it shows, hides and fills is recorded.
normLayoutServer <- function(omic, norm_data, bus, rec) {
    function(input, output, session) {
        # As the omic's reset handler, registered before the page: where the press does something, the table goes.
        shiny::observeEvent(input$reset_normalization, if (isTRUE(rec$resets)) norm_data$normalization_complete <- FALSE)
        registerOmicNormPage(input, output, session, bus, norm_data, omic, omicGuiConfig(omic)$norm,
            toggle = function(id, condition) rec$on[[id]] <- condition,
            show = function(id, condition) rec$shown[[id]] <- condition,
            mark = function(id, class, condition) if (endsWith(id, "-slot")) rec$filled[[sub("-slot$", "", id)]] <- condition)
    }
}

normLayoutRecord <- function() {
    rec <- new.env()
    rec$on <- rec$shown <- rec$filled <- list()
    rec
}

# The app of the failed-run journeys. The failure is made here, in this app's process, and nowhere in the package: while
# the file `flag` stands, the run asks for its log step with an offset that is not a number.
normFailApp <- function(flag, worker = FALSE) {
    app_flag <- flag
    with_worker <- worker
    app_project_dir <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    installed <- identical(Sys.getenv("MULTISCHOLAR_E2E_INSTALLED"), "1")
    app <- function() {
        setwd(app_project_dir)
        options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = TRUE)
        if (installed) library(MultiScholaR) else pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
        real <- get("omicsLog2Step", asNamespace("MultiScholaR"))
        utils::assignInNamespace("omicsLog2Step", function(binding, offset, ...)
            real(binding, if (file.exists(app_flag)) "made to fail by the test" else offset, ...), "MultiScholaR")
        if (!with_worker) return(MultiScholaR::run_app(test_mode = TRUE))
        options(multischolar.workflow_launcher = "process")
        application <- MultiScholaR:::WorkflowExecutionApplication$new()
        directory <- tempfile("application-")
        dir.create(directory)
        application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
        application$pid <- Sys.getpid()
        MultiScholaR::run_app(test_mode = TRUE, workflow_execution = application)
    }
    app
}

normFailDriver <- function(case_id, flag, worker = FALSE) shinytest2::AppDriver$new(app_dir = normFailApp(flag, worker),
    name = case_id, seed = 20260428L, timeout = 90000L, load_timeout = 180000L, width = 1366L, height = 768L,
    options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))

# On the Normalisation page of one omic: a first run that fails, a run that works, a second run that fails. After each
# the card and the bar are read.
normFailJourney <- function(driver, omic, testid, flag) {
    text <- function(id) paste(driver$get_js(sprintf(
        "((document.getElementById(%s) || {}).textContent || '').replace(/\\s+/g, ' ')",
        jsonlite::toJSON(e2e_input_id(omic, "norm", id), auto_unbox = TRUE))), collapse = "")
    run <- function(fail, notice, label) {
        if (fail) file.create(flag) else unlink(flag)
        e2e_note_notices(driver)
        e2e_click_testid(driver, testid, timeout = 240000L)
        e2e_wait_for_noted(driver, notice, 600000L)
        e2e_wait_for_idle(driver, timeout = 600000L)
        Sys.sleep(8)
        e2e_wait_for_idle(driver, timeout = 600000L)
        shown <- list(card = text("norm_card"), bar = text("bar_status"))
        message("NORMFAIL ", omic, " ", label, " | card: ", shown$card, " | bar: ", shown$bar, " | notices: ",
            paste(unlist(driver$get_js("window.__noted || []")), collapse = " // "))
        shots <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
        if (nzchar(shots)) {
            dir.create(shots, recursive = TRUE, showWarnings = FALSE)
            driver$get_screenshot(file.path(shots, paste0(omic, "-", label, ".png")))
        }
        shown
    }
    told <- function(shown, label) {
        expect_match(shown$card, "No result yet", fixed = TRUE, info = label)
        expect_match(shown$card, "The last run did not finish. Run it again.", fixed = TRUE, info = label)
        expect_match(shown$bar, "The last run did not finish. Run it again.", fixed = TRUE, info = label)
        expect_no_match(paste(shown$card, shown$bar), "Not run yet|Normalisation done", info = label)
        expect_no_match(shown$card, "Press Run", fixed = TRUE, info = label)
    }
    failure <- "made to fail|[Ee]rror|[Ff]ailed|non-numeric|could not"
    told(run(TRUE, failure, "1-first-run-fails"), "first run fails")
    done <- run(FALSE, "Normali[sz]ation pipeline complete|Normali[sz]ation complete", "2-run-works")
    expect_match(done$card, "Normalisation done", fixed = TRUE)
    expect_no_match(paste(done$card, done$bar), "did not finish", fixed = TRUE)
    told(run(TRUE, failure, "3-second-run-fails"), "second run fails")
}

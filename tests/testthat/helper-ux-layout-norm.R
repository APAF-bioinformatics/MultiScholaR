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
normFailApp <- function(flag, worker = FALSE, directory = NULL) {
    app_flag <- flag
    app_directory <- directory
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
        directory <- if (is.null(app_directory)) tempfile("application-") else app_directory
        dir.create(directory, showWarnings = FALSE)
        application$config <- MultiScholaR:::workflowProcessApplicationConfig(directory, FALSE, 0L)
        application$pid <- Sys.getpid()
        MultiScholaR::run_app(test_mode = TRUE, workflow_execution = application)
    }
    app
}

normFailDriver <- function(case_id, flag, worker = FALSE, directory = NULL) shinytest2::AppDriver$new(
    app_dir = normFailApp(flag, worker, directory),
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
        normFailReady(driver, testid)
        e2e_note_notices(driver)
        e2e_click_testid(driver, testid, timeout = 240000L)
        normFailWait(driver, omic, label, notice, function() paste(text("norm_card"), "| bar:", text("bar_status")))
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
        expect_match(shown$card, "The last run did not finish. Reason: `offset` must be", fixed = TRUE, info = label)
        expect_match(shown$bar, "The last run did not finish. Reason: `offset` must be", fixed = TRUE, info = label)
        expect_no_match(paste(shown$card, shown$bar), "Run it again", fixed = TRUE, info = label)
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

# Waits until Run is on: a click while a step still holds it (the pictures) is lost.
normFailReady <- function(driver, testid) driver$wait_for_js(sprintf(paste0(
    "(function(){ var b = document.querySelector('[data-testid=\"%s\"]'); return !!b && !b.disabled &&",
    " !b.classList.contains('disabled') && !b.classList.contains('msr-pressed'); })()"), testid), timeout = 240000L)

# Waits for a notice and writes down, with its time, what the page says and which workers run while it waits.
normFailWait <- function(driver, omic, label, pattern, look, limit = 420) {
    started <- proc.time()[["elapsed"]]
    told <- 0
    repeat {
        noted <- unlist(driver$get_js("window.__noted || []"))
        now <- proc.time()[["elapsed"]] - started
        if (any(grepl(pattern, noted))) {
            message("NORMFAIL ", omic, " ", label, ": told after ", round(now, 1), " s")
            return(invisible(TRUE))
        }
        if (now - told >= 30 || now > limit) {
            told <- now
            message("NORMFAIL ", omic, " ", label, " at ", round(now, 1), " s | ", look(), " | workers: ",
                paste(normFailWorkers()$command, collapse = " ; "), " | notices: ", paste(noted, collapse = " // "))
        }
        if (now > limit) stop("NORMFAIL ", omic, " ", label, ": nothing told after ", limit, " s", call. = FALSE)
        Sys.sleep(1)
    }
}

# The background workers among this test process's own descendants (its apps' children), each with the operation its
# request file names.
normFailWorkers <- function() {
    found <- list(handle = list(), command = character(), operation = character())
    own <- Sys.getpid()
    # each process on its own: one that is gone while it is read is skipped
    for (pid in ps::ps_pids()) {
        read <- tryCatch({
            handle <- ps::ps_handle(pid)
            args <- ps::ps_cmdline(handle)
            above <- if (any(grepl("workflowWorkerMain", args, fixed = TRUE))) ps::ps_ppid(handle) else 0L
            while (above > 1L && above != own) above <- ps::ps_ppid(ps::ps_handle(above))
            if (above == own) list(handle = handle, args = args)
        }, error = function(error) NULL)
        if (is.null(read)) next
        handle <- read$handle
        args <- read$args
        request <- grep("request[.]rds$", args, value = TRUE)
        operation <- tryCatch(as.character(readRDS(request[[1L]])$operation), error = function(error) "unreadable")
        found$handle <- c(found$handle, list(handle))
        found$command <- c(found$command, paste(ps::ps_pid(handle), operation))
        found$operation <- c(found$operation, operation)
    }
    found
}

# Everything the case left, for the reader of the run: the project (with its .workflow-export folders), the application's
# folder (the workers' own output) and the app's log, packed so that hidden folders are kept.
normFailKeep <- function(driver, case_id, folders) {
    shots <- Sys.getenv("MULTISCHOLAR_SCREENS_DIR")
    if (!nzchar(shots)) return(invisible(NULL))
    dir.create(shots, recursive = TRUE, showWarnings = FALSE)
    shots <- normalizePath(shots)
    try(writeLines(utils::capture.output(print(driver$get_logs())), file.path(shots, paste0(case_id, "-app-log.txt"))))
    try(driver$get_screenshot(file.path(shots, paste0(case_id, "-at-end.png"))))
    system2("tar", c("czf", shQuote(file.path(shots, paste0(case_id, "-folders.tar.gz"))), "-C", shQuote(tempdir()),
        shQuote(basename(folders[file.exists(folders)]))))
    invisible(NULL)
}

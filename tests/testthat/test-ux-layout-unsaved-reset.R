# Results that are removed take the "not saved" marker with them; and a session of another analysis ends the open
# analysis' failed RUV-III request before the steps and the load message are decided.
library(testthat)

local({
    for (e in parse(testthat::test_path("test-kit276-ruv-superseded.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

test_that("an unsaved run is forgotten when a new normalisation removes its results, or changes the data", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        usesDIAReferenceStates = function(...) TRUE, isDIAResultManifest = function(...) TRUE,
        workflowDaResultStatus = function(...) "stale",
        getWorkflowStateReference = function(...) list(entity_id = "a"))
    manager <- list(current_state = "normalized", .context = list(snapshot = list(da_results = NULL)))
    unsaved <- function(results = list(1)) {
        tab <- withDaRunState(shiny::reactiveValues(da_results_list = results, analysis_complete = !is.null(results)))
        shiny::isolate(setDaRunState(tab, "unsaved", "NOT saved"))
        tab
    }
    shiny::isolate({
        # an omic that holds rows
        tab <- unsaved()
        bus <- shiny::reactiveValues(state_manager = manager, tab_status = list(differential_analysis = "pending"))
        omicDaFollowHead(bus, tab, omicGuiConfig("lipidomics")$da)
        expect_null(tab$da_results_list)
        expect_null(daRunState(tab)$unsaved)
        # proteomics
        tab <- unsaved()
        invalidateDIAVisibleResults(tab, bus)
        expect_null(tab$da_results_list)
        expect_null(daRunState(tab)$unsaved)
    })
    # nothing on the page to remove: the data the run was made on have changed
    data <- "first"
    testthat::local_mocked_bindings(daRunSignature = function(...) list(data))
    bus <- shiny::reactiveValues(state_update_trigger = 0)
    tab <- unsaved(NULL)
    shiny::testServer(function(input, output, session) {
        shiny::isolate(noteDaRunUnsaved(tab, bus, "NOT saved"))
        registerDaRunRefusalReset(tab, bus)
    }, {
        bus$state_update_trigger <- 1
        session$flushReact()
        expect_identical(shiny::isolate(daRunState(tab)$unsaved), "NOT saved")
        data <<- "second"
        bus$state_update_trigger <- 2
        session$flushReact()
        expect_null(shiny::isolate(daRunState(tab)$unsaved))
    })
})

test_that("a loaded session of another analysis ends the failed RUV-III request; the window's own export keeps it", {
    # as users have it: the RUV design panel is on
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    k276Need()
    for (e in parse(testthat::test_path("test-prot-07b-da-handlers-compat.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
    said <- character()
    testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
        incProgress = function(...) invisible(NULL),
        showNotification = function(ui, ...) said <<- c(said, paste(as.character(ui), collapse = " ")), .package = "shiny")
    withr::local_options(multischolar.test_mode = TRUE)
    here <- environment()
    # a window's analysis with its own exported session file
    analysis <- function(differential) {
        fixture <- k276Start("in process", envir = here, store_type = "DIA_LIMPA")
        norm <- new.env(parent = emptyenv())
        k276Journey(fixture, norm, "in process", c("P", "C"))
        fixture$workflow$design_matrix <- as.data.frame(k276Object(fixture, k276HeadRef(fixture))@design_matrix)
        fixture$workflow$contrasts_tbl <- k276Contrasts
        if (differential) k276Da(fixture)
        k276Export(fixture, norm, list(norm_method = "quantile", ruv_mode = "covariates"))
        fixture
    }
    other <- analysis(TRUE)
    open <- analysis(FALSE)
    # own export first: the other load replaces what the window holds
    for (case in c("own export", "another session")) {
        open$workflow$ruv_run_failed <- TRUE
        open$workflow$tab_status <- list(normalization = "pending", differential_expression = "disabled")
        said <- character()
        da_data <- withDaRunState(shiny::reactiveValues(da_results_list = NULL, analysis_complete = FALSE))
        archive <- if (case == "another session") utils::tail(k276Archives(other), 1L)
        shiny::testServer(make_prot_da_load_session_module(da_data, open$workflow, open$paths), {
            if (!is.null(archive)) session$setInputs(session_archive_standard = list(name = basename(archive),
                datapath = archive))
            session$setInputs(load_filtered_session = 1)
            session$flushReact()
            # asked first where the load replaces what the window holds
            if (!length(grep("^Session of ", said))) session$setInputs(confirm_load_session = 1)
            session$flushReact()
            # and asked a second time where this project holds files or work that the session does not
            if (!length(grep("^Session of ", said))) session$setInputs(confirm_replace_session = 1)
            session$flushReact()
        })
        message <- grep("^Session of ", said, value = TRUE)
        expect_identical(length(message), 1L, info = paste(case, paste(said, collapse = " | ")))
        last <- sub("(?s).*\n\n", "", message[[1L]], perl = TRUE)
        status <- open$workflow$tab_status$differential_expression
        if (case == "own export") {
            expect_true(open$workflow$ruv_run_failed, info = paste(said, collapse = " | "))
            expect_identical(status, "disabled")
            expect_identical(last, protNormRuvFailedTexts()$da)
        } else {
            expect_false(open$workflow$ruv_run_failed, info = paste(said, collapse = " | "))
            expect_identical(status, "complete", info = paste(said, collapse = " | "))
            expect_identical(last, "Its differential abundance results are shown. Next: open 'Summary and report'.")
        }
    }
})

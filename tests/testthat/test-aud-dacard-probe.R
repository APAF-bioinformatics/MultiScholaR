say <- function(...) cat("AUC ", sprintf(...), "\n", sep = "", file = stderr())
load_k204 <- function(env) for (e in as.list(parse(testthat::test_path("test-kit204-prot-da-not-tested.R")))) if (!grepl("^test_that", deparse(e)[1L])) eval(e, env)

test_that("aud card: every evaluation and every flush", {
    calls <- 0L; seen <- character(); renders <- list(); wf <- NULL; tab <- NULL; inp <- NULL
    original <- omicDaCardText
    testthat::local_mocked_bindings(
        diaDaSummaryStatsView = function(results, contrast, q, lfc) {
            calls <<- calls + 1L
            key <- paste(results$id, contrast, q, lfc)
            if (identical(results$id, "broken")) stop("no such entity")
            if (!key %in% seen) { seen <<- c(seen, key); wf$state_update_trigger <- stats::runif(1) } # the first read publishes a head
            paste0("Total proteins: ", key)
        },
        omicDaCardText = function(state, tab, workflowData, da, input, counted) {
            value <- original(state, tab, workflowData, da, input, counted = counted)
            r <- tab$da_results_list
            want <- if (is.null(r) || identical(r$id, "broken")) "none" else paste(r$id, input$table_contrast,
                r$da_q_val_thresh %||% input$da_q_val_thresh, r$parameters$lfc %||% input$treat_lfc_cutoff)
            renders[[length(renders) + 1L]] <<- list(state = state, got = if (is.null(counted)) "none" else sub(".*Total proteins: ", "", counted), want = want,
                head = value$headline)
            value
        })
    tab <- omicDaTabState()
    mgr <- new.env(); mgr$workflow_type <- "DIA"; mgr$current_state <- "correlation_filtered"
    wf <- shiny::reactiveValues(state_manager = mgr, state_update_trigger = 0, go = 0, undo = 0)
    make <- function(id, par = TRUE) c(list(id = id), if (par) list(da_q_val_thresh = 0.05, parameters = list(lfc = 0)))
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
        registerOmicDaPage(session, output, input, tab, wf, omicGuiConfig("proteomics")$da, NULL)
        shiny::observeEvent(wf$go, { tab$da_results_list <- wf$new; tab$analysis_complete <- !is.null(wf$new); wf$state_update_trigger <- stats::runif(1) }, ignoreInit = TRUE)
        shiny::observeEvent(wf$state_update_trigger, if (isTRUE(shiny::isolate(wf$undone))) { tab$da_results_list <- NULL; tab$analysis_complete <- FALSE })
    }), {
        step <- function(label, code) {
            renders <<- list(); calls <<- 0L
            force(code); session$flushReact()
            html <- tryCatch(gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(output$da_card$html), collapse = " "))), error = function(e) paste("ERR", conditionMessage(e)))
            bad <- sum(vapply(renders, function(r) r$state %in% c("done") && !identical(r$got, r$want), NA))
            say("%-28s reads %d renders %d mismatched %d | %s", label, calls, length(renders), bad, substr(html, 1, 210))
        }
        step("start", session$setInputs(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, table_contrast = "", formula_string = "~ 0 + group"))
        step("run 1", { wf$new <- make("R1"); wf$go <- 1; session$setInputs(table_contrast = "B_A") })
        step("comparison", session$setInputs(table_contrast = "C_A"))
        step("cutoff box, saved settings", session$setInputs(da_q_val_thresh = 0.01, treat_lfc_cutoff = 1))
        step("run again", { wf$new <- make("R2"); wf$go <- 2 })
        step("results without settings", { wf$new <- make("R3", FALSE); wf$go <- 3 })
        step("cutoff box, no settings", session$setInputs(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.5))
        step("state bump", wf$state_update_trigger <- 5)
        step("other project, unreadable", { wf$new <- list(id = "broken"); wf$go <- 4 })
        step("session loaded", { wf$new <- make("S1"); wf$go <- 5 })
        step("refused run", { st <- daRunState(tab); st$refusal <- list(signature = daRunSignature(wf), reason = "refused for a test"); wf$state_update_trigger <- 6 })
        step("undo or import", { wf$undone <- TRUE; wf$state_update_trigger <- 7 })
    })
    expect_true(TRUE)
})

test_that("aud real: heads written and time", {
    env <- new.env(parent = environment()); load_k204(env)
    env$k204MockFigures(environment())
    fx <- env$k204Owner(env$k204Object(env$k204Values()))
    manifest <- env$k204Click(fx, env$k204Contrasts(c("B.vs.A", "C.vs.A")))
    m <- fx$manager; tab <- omicDaTabState(); n <- 0L; views <- 0L
    real <- diaDaSummaryStatsView
    testthat::local_mocked_bindings(diaDaSummaryStatsView = function(...) { views <<- views + 1L; real(...) })
    wf <- shiny::reactiveValues(state_manager = m, state_update_trigger = 0, tab_status = list(), contrasts_tbl = env$k204Contrasts(c("B.vs.A", "C.vs.A")))
    m$.context$on_commit <- function() { n <<- n + 1L; wf$state_update_trigger <- stats::runif(1) }
    shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
        session$userData$dia_capacity_manager <- m
        registerOmicDaPage(session, output, input, tab, wf, omicGuiConfig("proteomics")$da, NULL)
        shiny::observeEvent(wf$state_update_trigger, invalidateDIAVisibleResults(tab, wf), ignoreInit = TRUE)
    }), {
        step <- function(label, code) { n <<- 0L; views <<- 0L; t0 <- proc.time()[[3]]; force(code); session$flushReact()
            say("real %-22s heads %d reads %d sec %.3f results kept %s products %d", label, n, views, proc.time()[[3]] - t0, !is.null(shiny::isolate(tab$da_results_list)),
                length(m$.context$snapshot$products))
            say("   card %s", tryCatch(gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(output$da_card$html), collapse = " "))), error = function(e) conditionMessage(e))) }
        step("start", session$setInputs(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, table_contrast = "B.vs.A", formula_string = "~ 0 + group"))
        step("result shown", { tab$da_results_list <- manifest; tab$analysis_complete <- TRUE })
        step("other comparison", session$setInputs(table_contrast = "C.vs.A"))
        step("state bump 1", wf$state_update_trigger <- 1)
        step("state bump 2", wf$state_update_trigger <- 2)
        obj <- env$k204Object(env$k204Values(complete = TRUE))
        step("data changed under it", { m$saveState("normalized", obj, list(), "again") })
        step("bump after", wf$state_update_trigger <- 3)
    })
    expect_true(TRUE)
})

test_that("aud helper: the browser line", {
    skip_if_no_e2e_browser()
    app <- shiny::shinyApp(shiny::fluidPage(shiny::uiOutput("a"), shiny::actionButton("b", "b")), function(input, output, session) {
        r <- shiny::reactiveVal(0)
        output$a <- shiny::renderUI({ v <- r(); if (input$b == 1L && shiny::isolate(r()) < 1) r(1); shiny::p(v) })
    })
    d <- shinytest2::AppDriver$new(app, name = "aud"); on.exit(d$stop())
    outcome <- function() { got <- "quiet"; withCallingHandlers(tryCatch(e2e_wait_for_idle(d), error = function(e) got <<- paste("caught as error:", class(e)[1L])),
        expectation = function(e) { got <<- paste(got, class(e)[1L], substr(conditionMessage(e), 1, 160)); if (!is.null(findRestart("continue_test"))) invokeRestart("continue_test") }); gsub("\\s+", " ", got) }
    say("helper clean page: %s", outcome())
    d$run_js("console.log('The state is unexpected; state of the output: idle'); console.error('some other error');")
    say("helper harmless lines: %s", outcome())
    d$click("b"); Sys.sleep(2)
    say("helper real fault: %s", outcome())
    say("log: %s", paste(utils::tail(as.character(d$get_logs()$message), 6), collapse = " || "))
    expect_true(TRUE)
})

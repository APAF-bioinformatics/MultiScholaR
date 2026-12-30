# "Out of date": what was made from a result is out of date when that result is no longer the present one.
library(testthat)

local({
    for (file in c("helper-ux-fix2-record-line.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

test_that("an optional step that is out of date holds back nothing", {
    facts <- list(tab_status = as.list(c(setup_import = "complete", design_matrix = "complete",
        quality_control = "complete", normalization = "complete", differential_expression = "complete",
        enrichment_analysis = "complete", session_summary = "pending")), ruv = FALSE, ruv_failed = FALSE,
        ruv_open = FALSE, filter_open = FALSE, normalised = TRUE, no_samples = FALSE, comparisons = 1L,
        outdated = "enrichment_analysis")
    states <- omicFactStates("proteomics", facts)
    expect_identical(states$state[states$key == "session_summary"], "now")
    expect_identical(states$state[states$key == "enrichment_analysis"], "outdated")
    line <- omicNextStep("proteomics", "DIA", c(facts, list(page = "session_summary", state = "ready",
        button = "Save Workflow Arguments")))
    expect_identical(line$text,
        "Next, step 1 of 3: press Save Workflow Arguments. Enrichment is out of date; it is optional.")
})

test_that("a finished report on a replaced result is out of date, and its page does not say finished", {
    facts <- list(tab_status = as.list(c(setup_import = "complete", design_matrix = "complete",
        quality_control = "complete", normalization = "complete", differential_analysis = "complete",
        session_summary = "complete")), ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = TRUE, no_samples = FALSE, comparisons = 1L, outdated = "session_summary")
    states <- omicFactStates("lipidomics", facts)
    expect_identical(states$word[states$key == "session_summary"], "Out of date")
    line <- omicNextStep("lipidomics", NULL, c(facts, list(page = "session_summary", state = "done")))
    expect_identical(line$text, "Next: the report holds earlier results. Save, collect and generate it again.")
})

test_that("each thing made is out of date after each later change to what it was made from", {
    changes <- list(
        "a new differential run" = function(project) {
            project$workflow$config_list$deAnalysisParameters$da_q_val_thresh <- 0.1
            lineRun(project, lineSettings(ruv = FALSE, correlation = TRUE))
        },
        "a new normalisation" = function(project) lineRun(project, lineSettings(ruv = TRUE, k = 1L)),
        "no correlation filter" = function(project) lineRun(project, lineSettings(ruv = FALSE, correlation = FALSE)),
        "a Reset" = function(project) lineReset(project),
        "a changed design" = function(project) {
            project$workflow$contrasts_tbl <- project$workflow$contrasts_tbl[0L, , drop = FALSE]
        })
    for (omic in c("lipidomics", "metabolomics")) {
        for (change in names(changes)) {
            project <- lineProject(omic)
            lineRun(project, lineSettings(ruv = FALSE))
            workflow <- project$workflow
            workflow$state_manager <- project$owner
            for (what in c("report", "copy", "session_export")) noteOmicMade(workflow, what)
            expect_false(any(c("report", "copy", "session_export") %in% shiny::isolate(omicOutdated(workflow))),
                info = paste(omic, change, "before"))
            changes[[change]](project)
            expect_true(all(c("report", "copy", "session_export") %in% shiny::isolate(omicOutdated(workflow))),
                info = paste(omic, change))
        }
    }
})

# A normalisation, filter or RUV step applied after the differential analysis counts like an Undo: the step list, the
# next line and the load message all say out of date, also where the step is the next one to run.
test_that("a differential analysis of earlier data says so also where its step is pending again", {
    facts <- list(tab_status = as.list(c(setup_import = "complete", design_matrix = "complete",
        quality_control = "complete", normalization = "complete", differential_expression = "pending",
        enrichment_analysis = "disabled", session_summary = "disabled")), ruv = FALSE, ruv_failed = FALSE,
        ruv_open = FALSE, filter_open = FALSE, normalised = TRUE, no_samples = FALSE, comparisons = 1L,
        outdated = "differential_expression")
    states <- omicFactStates("proteomics", facts)
    expect_identical(states$word[states$key == "differential_expression"], "Out of date")
    expect_false("now" %in% states$state)
    for (state in c("done", "ready")) {
        line <- omicNextStep("proteomics", "DIA", c(facts, list(page = "differential_expression", state = state,
            button = "Run differential abundance")))
        expect_identical(line$text, "Next: press Run differential abundance again: the results are out of date.")
    }
    loaded <- protDaLoadedNextText(shown = TRUE, done = FALSE, ruvFailed = FALSE, outdated = TRUE)
    expect_identical(loaded, paste0("Its differential abundance results are out of date: ", omicDaOutdatedReason(),
        ". Next: press 'Run differential abundance' again."))
    expect_no_match(loaded, "results are shown", fixed = TRUE)
})

# What the state owner answers for stored results that a later step left behind.
test_that("stored results of earlier data put a pending differential step among the outdated ones", {
    local_mocked_bindings(workflowDaResultStatus = function(manager) "stale")
    workflow <- shiny::reactiveValues()
    shiny::isolate({
        expect_true("differential" %in% omicOutdated(workflow))
        for (status in c("pending", "complete")) {
            expect_true("differential_analysis" %in%
                omicSavedOutdated(workflow, list(differential_analysis = status)), info = status)
        }
        expect_false("differential_analysis" %in%
            omicSavedOutdated(workflow, list(differential_analysis = "disabled")))
    })
})

test_that("the card of results of earlier data names the press only when Run can be pressed and keeps a refusal", {
    local_mocked_bindings(workflowDaResultStatus = function(manager) "stale")
    bus <- shiny::reactiveValues()
    tab <- withDaRunState(shiny::reactiveValues(analysis_complete = TRUE, da_results_list = list(
        significant_counts = list(a = list(up = 1L, down = 2L)))))
    da <- omicGuiConfig("lipidomics")$da
    reason <- paste0("Out of date: ", omicDaOutdatedReason(), ".")
    below <- " The results below are from the earlier run."
    shiny::isolate({
        expect_identical(omicDaCardText("ready", tab, bus, da, list()), list(headline = "Out of date",
            settings = paste0(reason, " Press '", omicDaRunLabel(da), "' again.", below)))
        expect_identical(omicDaCardText("not_ready", tab, bus, da, list())$settings, paste0(reason, below))
        setDaRunState(tab, "refusal", list(reason = "The formula names no column", signature = daRunSignature(bus)))
        expect_match(omicDaCardText("ready", tab, bus, da, list())$settings,
            "The last run was not done: The formula names no column.", fixed = TRUE)
        tab$da_results_list <- NULL
        expect_no_match(omicDaCardText("not_ready", tab, bus, da, list())$settings, "results below", fixed = TRUE)
        expect_identical(omicDaOutdatedStatus("[OK] Analysis Complete\n2 contrast(s)", bus),
            "Out of date: results of the earlier run\n2 contrast(s)")
    })
})

test_that("shown results of earlier data ask for the press only where Run can be pressed", {
    local_mocked_bindings(workflowDaResultStatus = function(manager) "stale")
    bus <- shiny::reactiveValues()
    tab <- withDaRunState(shiny::reactiveValues(analysis_complete = TRUE, da_results_list = list(
        significant_counts = list(a = list(up = 1L, down = 2L)))))
    da <- omicGuiConfig("lipidomics")$da
    facts <- list(tab_status = as.list(c(setup_import = "complete", design_matrix = "complete",
        quality_control = "complete", normalization = "complete", differential_analysis = "complete",
        session_summary = "disabled")), ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = TRUE, no_samples = FALSE, comparisons = 1L, outdated = "differential_analysis",
        page = "differential_analysis", button = omicDaRunLabel(da))
    shiny::isolate({
        shown <- omicDaShownState(tab, bus, NULL)
        expect_identical(shown, list(state = "ready", variant = "outdated"))
        expect_identical(omicNextStep("lipidomics", NULL, c(facts, shown))$text,
            paste0("Next: press ", omicDaRunLabel(da), " again: the results are out of date."))
        blocked <- omicDaShownState(tab, bus, "A threshold box is empty.")
        expect_identical(blocked, list(state = "not_ready", variant = "outdated"))
        expect_identical(omicNextStep("lipidomics", NULL, c(facts, blocked))$text, paste0(
            "Next: the results are out of date. Read beside ", omicDaRunLabel(da), " why it cannot be used yet."))
        expect_no_match(omicDaCardText(blocked$state, tab, bus, da, list())$settings, "Press", fixed = TRUE)
    })
})

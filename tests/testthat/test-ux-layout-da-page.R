# The Differential abundance / expression page on the shared page parts, and the shell's step list and next line.
library(testthat)

local({
    for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

layoutOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

test_that("each button of the action bar has exactly one sentence, and no old button is left in the page", {
    for (omic in layoutOmics) {
        html <- as.character(mod_omic_da_ui("da", omicGuiConfig(omic)$da))
        ids <- c("run_da_analysis", "download_da_results",
            if (grepl("da-load_filtered_session", html, fixed = TRUE)) "load_filtered_session")
        for (id in ids) {
            count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
            expect_identical(count(sprintf("id=\"da-%s\"", id)), 1L, info = paste(omic, id))
            expect_identical(count(sprintf("data-omic-why=\"da-%s\"", id)), 1L, info = paste(omic, id))
        }
        expect_identical(lengths(regmatches(html, gregexpr("class=\"omic-bar\"", html, fixed = TRUE))), 1L, info = omic)
        expect_match(html, "<summary>Details</summary>", fixed = TRUE, info = omic)
        # the element the server shows once there are results
        expect_match(html, "id=\"da-da_result_tabs\"", fixed = TRUE, info = omic)
    }
})

test_that("the states a finished normalisation leaves are the ones the Run button takes", {
    # proteomics (protDaNotNormalised) and lipidomics and metabolomics (omicDaFallbackHeadNormalised)
    taken <- c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered",
        outer(c("lipid", "metab"), c("_normalized", "_ruv_corrected", "_correlation_filtered", "_norm_complete"), paste0))
    for (state in taken) expect_match(state, OMIC_PAGE_NORMALISED_STATE, info = state)
})

test_that("C3: an outdated step is the work to do, in the step list and in the next line", {
    tabs <- omicPageTabs("proteomics")
    status <- stats::setNames(as.list(c(rep("complete", 6L), "pending")), vapply(tabs, `[[`, character(1), "status_key"))
    states <- omicStepStates(tabs, status, "enrichment_analysis", outdated = "enrichment_analysis")
    # enrichment is optional: it holds nothing back
    expect_identical(states$word, c(rep("Done", 5L), "Out of date", "Do this now"))
    expect_true("outdated" %in% omicRequiredFacts("proteomics", "differential_expression", list(state = "done")))
    expect_true("outdated" %in% names(omicSavedFacts(list(tab_status = status))))
})

test_that("C4: the Differential page gives its button in every state, and each state has a next line", {
    facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    for (omic in layoutOmics) {
        route <- if (omic == "proteomics") "DIA" else toupper(omic)
        label <- omicDaRunLabel(omicGuiConfig(omic)$da)
        key <- if (omic == "proteomics") "differential_expression" else "differential_analysis"
        for (state in c("not_ready", "ready", "running", "done", "refused")) {
            line <- omicNextStep(omic, route, c(facts, list(page = key, state = state, button = label)))
            expect_true(nzchar(line$text), info = paste(omic, state))
        }
    }
})

test_that("the next line of a page not yet on the shared parts only says where the work is", {
    tabs <- omicPageTabs("proteomics")
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    facts <- list(tab_status = stats::setNames(as.list(c("complete", "pending", rep("disabled", 5L))), keys))
    states <- omicFactStates("proteomics", facts)
    line <- function(open) omicWorkflowNextLine("proteomics", "DIA", open, facts, states, NULL)
    expect_null(line("design_matrix"))
    expect_identical(line("normalization")$text, "Next: go to Design. This page opens after it.")
    expect_identical(line("normalization")$button, "Go to Design")
    expect_identical(line("setup_import")$button, "Open Design")
    expect_identical(line("setup_import")$tab, states$value[[2L]])
})

test_that("C1: a lipidomics session saved before the correlation filter is what Run tests, so nothing is owed", {
    skip_if_not(workflowOwnerCapable())
    case <- omicsSessionCase("lipidomics")
    case$states <- c("lipid_raw_data_s4", "lipid_normalized")
    root <- withr::local_tempdir()
    exported <- omicsParityExported(case, file.path(root, "a"))
    loaded <- omicsParityLoad(case, exported$files, file.path(root, "b"))
    expect_identical(loaded$tab$current_state_name, "lipid_normalized")
    config <- omicGuiConfig("lipidomics")
    workflow <- loaded$workflow
    workflow$tab_status$differential_analysis <- "pending"
    run <- shiny::isolate(omicDaRunData(loaded$tab, workflow, config$da, config$binding$binding))
    expect_null(run$refusal)
    workflow$page_states <- list(differential_analysis = list(state = "ready", button = omicDaRunLabel(config$da), loaded = TRUE))
    frame <- shiny::isolate(omicWorkflowFrameValues("lipidomics", "Case", list(), workflow, "de", config$shell))
    expect_false(grepl("correlation filter", frame$next_step$text, fixed = TRUE))
    expect_identical(frame$next_step$text, "Next: check the settings, then press Run differential abundance.")
})

test_that("the shell draws the frame and no circles", {
    config <- omicGuiConfig("lipidomics")
    frame <- omicWorkflowFrameValues("lipidomics", "Case", list(results_dir = "/tmp/x"),
        list(tab_status = omicWorkflowInitialBus(config$shell)$tab_status), NULL, config$shell)
    html <- as.character(omicPageFrameUi(shiny::NS("s"), frame$where, frame$next_step, frame$states))
    expect_match(html, "Experiment: Case", fixed = TRUE)
    expect_match(html, "data-steps=", fixed = TRUE)
    expect_false(grepl("stepper-circle", html, fixed = TRUE))
})

# The page script watches class changes, so writing the step list must not itself count as a change: the page froze.
test_that("the page script comes to rest on a page with a step list", {
    skip_if_not_installed("chromote")
    skip_on_cran()
    browser <- tryCatch(chromote::ChromoteSession$new(), error = function(e) NULL)
    skip_if(is.null(browser), "no browser")
    on.exit(browser$close(), add = TRUE)
    page <- tempfile(fileext = ".html")
    writeLines(paste0("<html><body><div class='tab-pane'>",
        "<div class='omic-frame' data-steps='[{\"value\":\"a\",\"state\":\"now\",\"word\":\"Now\"}]'></div>",
        "<ul class='nav'><li><a data-value='a' href='#'>Import</a></li></ul>",
        "<div class='omic-substeps'>", as.character(omicSubStepsUi(list(list(value = "q", state = "skipped", n = 7)))),
        "<ul class='nav'><li><a data-value='q' href='#'>Imputation</a></li></ul></div></div><script>",
        pageFrameScript(), "</script></body></html>"), page)
    browser$Page$navigate(paste0("file://", normalizePath(page, winslash = "/")))
    Sys.sleep(2)
    read <- browser$Runtime$evaluate(
        "document.querySelector('ul.nav a').textContent + ' | ' + document.querySelector('ul.nav').className",
        returnByValue = TRUE, timeout_ = 20)
    expect_identical(read$result$value, "1ImportNow | nav omic-steps")
    sub <- browser$Runtime$evaluate("document.querySelector('.omic-substeps a').textContent", returnByValue = TRUE,
        timeout_ = 20)
    expect_identical(sub$result$value, "7ImputationSkipped")
})

test_that("the where line names a route only after import, and never the omic twice", {
    config <- omicGuiConfig("lipidomics")
    where <- function(omic, route, imported) {
        status <- omicWorkflowInitialBus(config$shell)$tab_status
        if (imported) status[[config$shell$tabs[[1L]]$status_key]] <- "complete"
        data <- list(tab_status = status, state_manager = list(workflow_type = route))
        omicWorkflowFrameValues(omic, "Case", list(), data, NULL, config$shell)$where$omic
    }
    expect_identical(where("lipidomics", "LIPIDOMICS", TRUE), "Lipidomics")
    expect_identical(where("proteomics", "LFQ", FALSE), "Proteomics")
    expect_identical(where("proteomics", "DIA_limpa", TRUE), "Proteomics, DIA with limpa")
})

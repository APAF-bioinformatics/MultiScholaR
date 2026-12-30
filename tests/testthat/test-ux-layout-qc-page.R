# The Quality control page of lipidomics, metabolomics and transcriptomics on the shared page parts: the numbered step
# list, the action bar of each step, the next line and the result cards.
library(testthat)

qcOmics <- c("lipidomics", "metabolomics", "transcriptomics")

qcPageSteps <- function(omic) omicQcPageSteps(omicGuiConfig(omic))

qcPageHistory <- function(omic, ...) {
    prefix <- omicGuiConfig(omic)$binding$binding$prefix
    c("initial", paste0(prefix, c("_raw_data_s4", ...)))
}

qcPageLine <- function(omic, list, value) {
    facts <- base::list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    omicNextStep(omic, toupper(omic), c(facts, base::list(page = "quality_control"), value))
}

test_that("each button of each step's bar has exactly one sentence", {
    for (omic in qcOmics) {
        config <- omicGuiConfig(omic)
        html <- as.character(omicQcTabsetUi(shiny::NS("qc"), config, config$shell$routes[[1L]]))
        buttons <- regmatches(html, gregexpr("<(button|a)[^>]*class=\"[^\"]*action-button[^\"]*\"[^>]*>", html))[[1L]]
        ids <- unname(vapply(regmatches(buttons, regexec(" id=\"([^\"]+)\"", buttons)), `[[`, "", 2L))
        count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
        # the finalise's Undo stays under the processing history, with its own label saying when there is nothing to undo
        for (id in setdiff(ids, "qc-s4_finalize-undo_last")) {
            expect_identical(count(sprintf("data-omic-why=\"%s\"", id)), 1L, info = paste(omic, id))
        }
        tabs <- length(config$qc$groups[[1L]]$tabs)
        expect_identical(count("class=\"omic-bar\""), tabs, info = omic)
        expect_identical(count("class=\"omic-substeps\""), 1L, info = omic)
    }
})

test_that("the next line, the step list and the button name the same step, in every state", {
    for (omic in qcOmics) {
        steps <- qcPageSteps(omic)
        first <- if (omic == "transcriptomics") "_expression_filtered" else "_intensity_filtered"
        second <- if (omic == "transcriptomics") NULL else "_duplicates_resolved"
        cases <- base::list(nothing = character(), first = first, filters = c(first, second),
            finished = c(first, "_qc_complete"))
        for (case in names(cases)) {
            listing <- omicQcStepList(steps, qcPageHistory(omic, cases[[case]]))
            now <- attr(listing, "now")
            expect_identical(sum(listing$status == "now"), if (case == "finished") 0L else 1L, info = paste(omic, case))
            for (open in listing$title) {
                value <- omicQcPageValue(listing, open, has_data = TRUE)
                line <- qcPageLine(omic, listing, value)
                info <- paste(omic, case, open, line$text)
                expect_true(nzchar(line$text), info = info)
                if (case == "finished") {
                    expect_match(line$text, "open Normalisation", info = info)
                    next
                }
                # a step that is neither applied nor only for looking speaks of itself; every other one of the step "now"
                at <- match(open, listing$title)
                own <- value$state == "ready" && at != 1L && line$step == open && is.null(line$button)
                # RNA's first two steps share one sentence, which names the Expression Filter
                both <- omic == "transcriptomics" && grepl(listing$title[[now]], line$text, fixed = TRUE)
                expect_true(own || both || line$step == listing$title[[now]], info = info)
            }
        }
        listing <- omicQcStepList(steps, qcPageHistory(omic))
        first_tab <- listing$title[[1L]]
        expect_identical(qcPageLine(omic, listing, omicQcPageValue(listing, first_tab, FALSE))$button, "Go to Design")
        expect_match(qcPageLine(omic, listing, omicQcPageValue(listing, first_tab, TRUE, running = TRUE))$text, "Please wait")
        failed <- qcPageLine(omic, listing, omicQcPageValue(listing, first_tab, TRUE, failed = TRUE))$text
        expect_match(failed, "read why it failed below", info = omic)
    }
})

test_that("the last step says it is needed, and a step left out is Not done, then Skipped", {
    steps <- qcPageSteps("lipidomics")
    open <- omicQcStepList(steps, qcPageHistory("lipidomics", "_duplicates_resolved"))
    expect_identical(open$status, c("not_done", "done", "optional", "optional", "now"))
    ready <- omicQcStepList(steps, qcPageHistory("lipidomics"))
    expect_identical(ready$status, c("now", "optional", "optional", "optional", "needed"))
    finished <- omicQcStepList(steps, qcPageHistory("lipidomics", "_qc_complete"))
    expect_identical(finished$status, c("skipped", "skipped", "optional", "optional", "done"))
    none <- omicQcStepList(steps, qcPageHistory("lipidomics", "_intensity_filtered"), nothing = "omic_qc_duplicates")
    expect_identical(none$status, c("done", "optional", "optional", "optional", "now"))
    words <- omicStepWords()[unique(c(open$status, ready$status, finished$status))]
    expect_false(anyNA(words))
})

test_that("a number box the filter refuses is named in the next line", {
    steps <- qcPageSteps("lipidomics")
    listing <- omicQcStepList(steps, qcPageHistory("lipidomics"))
    value <- omicQcPageValue(listing, "Intensity Filter", TRUE, box = "Groups required")
    expect_identical(qcPageLine("lipidomics", listing, value)$text,
        "Next: correct 'Groups required', then press Apply Filter.")
})

test_that("the result line gives kept and removed, per table, with the samples", {
    stats <- data.frame(Assay = c("LCMS_Pos", "LCMS_Neg"), Original = c(268, 144), Filtered = c(254, 135),
        Removed = c(14, 9))
    expect_identical(omicQcKeptLine("Intensity Filter", stats, "lipid", 6L), paste("Intensity Filter done: 389 of 412",
        "lipids kept, 23 removed (LCMS_Pos: 254 of 268 kept, 14 removed; LCMS_Neg: 135 of 144 kept, 9 removed), 6 samples."))
    expect_identical(omicQcKeptLine("Expression Filter", stats[1L, ], "gene"),
        "Expression Filter done: 254 of 268 genes kept, 14 removed.")
})

test_that("Revert names the step it undoes", {
    expect_identical(omicQcRevertLabel("Undo last step (Intensity Filter)"), "Revert (Intensity Filter)")
    expect_identical(omicQcRevertLabel("Undo last step"), "Revert")
})

test_that("removing samples warns when a group would keep fewer than two, and only then", {
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("KO", "WT"), each = 3))
    expect_length(omicQcSamplesGroupWarning(design, "Run", "group", "s1"), 0L)
    expect_identical(omicQcSamplesGroupWarning(design, "Run", "group", c("s1", "s2")),
        "Group KO will have 1 biological sample. Comparisons with this group will not be tested.")
    expect_identical(omicQcSamplesGroupWarning(design, "Run", "group", c("s4", "s5", "s6")),
        "Group WT will have no samples left. Comparisons with this group will not be tested.")
    expect_identical(omicQcSamplesGroupWarning(design, "Run", "group", c("s1", "s2", "s4", "s5")), c(
        "Group KO will have 1 biological sample. Comparisons with this group will not be tested.",
        "Group WT will have 1 biological sample. Comparisons with this group will not be tested.",
        "No group will keep two biological samples, so no comparison can be tested."))
})

test_that("a second Apply Filter is off with its reason before the press, and Revert brings it back", {
    # a reactive bus, as the app's: the card after Revert comes from the undo's announcement
    withr::local_options(shiny.suppressMissingContextError = TRUE)
    object <- module_ci_lipid_qc_object()
    workflow <- do.call(shiny::reactiveValues, base::list(config_list = base::list(qc = base::list(mode = "module-ci")),
        tab_status = base::list(setup_import = "complete", design_matrix = "complete", quality_control = "pending",
            normalization = "disabled")))
    frame <- environment()
    shiny::isolate(omicsTestOwner(object, "lipid_raw_data_s4", workflow = workflow, omic_type = "lipidomics", env = frame))
    shiny::isolate(workflow$state_manager$saveState("lipid_intensity_filtered", object, workflow$config_list,
        "the filtered object"))
    utils::capture.output(shiny::testServer(function(input, output, session) {
        session$userData$trigger <- shiny::reactiveVal(TRUE)
        context <- base::list(workflow_data = workflow, experiment_paths = base::list(), omic_type = "lipidomics",
            experiment_label = "layout", qc_trigger = session$userData$trigger, selected_tab = NULL)
        omicGuiComponentServer("lipid_qc", "qc", context)
    }, {
        session$flushReact()
        session$setInputs(`qc-intensity-min_values_per_group` = 2, `qc-intensity-min_groups` = 1,
            `qc-intensity-intensity_cutoff_percentile` = 1, `qc-intensity-proportion_below_cutoff` = 0.5)
        why <- function() output[["qc-intensity-apply_filter_why"]]
        state <- function() shiny::isolate(workflow$page_states$quality_control$state)
        card <- function() output[["qc-intensity-card"]]$html
        revert <- function(n) {
            session$setInputs(`qc-intensity-revert_filter` = n)
            session$setInputs(`qc-intensity-revert_filter_confirm` = n)
            session$elapse(1100)
        }
        # the fixture's table is filtered already: off before any press, and no count is made up for it
        expect_match(why(), "^Apply Filter is off\\. The filter is already done\\.")
        expect_match(card(), "The counts are shown after a run in this session.", fixed = TRUE)
        expect_identical(state(), "done")
        # the Revert button's own sentence has a value: empty while there is a step to undo
        expect_identical(output[["qc-duplicates-revert_duplicates_why"]], "")
        revert(1L)
        expect_identical(why(), "")
        expect_identical(state(), "ready")
        session$setInputs(`qc-intensity-apply_filter` = 1L)
        session$elapse(1100)
        expect_match(why(), "^Apply Filter is off\\. The filter is already done\\.")
        expect_match(card(), "Intensity Filter done: ", fixed = TRUE)
        expect_match(card(), "Settings: values required per group 2", fixed = TRUE)
        expect_identical(state(), "done")
        revert(2L)
        expect_identical(why(), "")
        expect_match(card(), "Undone. Press Apply Filter", fixed = TRUE)
        session$setInputs(`qc-intensity-min_groups` = 9)
        expect_match(why(), "Groups required must be a whole number", fixed = TRUE)
        expect_identical(shiny::isolate(workflow$page_states$quality_control$box), "Groups required")
    }))
})

test_that("the reads per sample before the filter: one sentence, every sample under Details, pooled samples named", {
    found <- base::list(reads = c(s1 = 1200, QC1 = 90000, s3 = 30000), pooled = "QC1",
        table = "the imported count table")
    expect_identical(trxQcReadsSentence(found), paste("Reads per sample before the filter: lowest 1,200 (s1),",
        "median 30,000, highest 90,000 (QC1, pooled or QC). Counted in the imported count table."))
    html <- as.character(trxQcReadsUi(found))
    expect_match(html, "<summary>Reads of each sample</summary>", fixed = TRUE)
    expect_match(html, "pooled or QC</td>", fixed = TRUE)
    expect_null(trxQcReadsUi(NULL))
})

test_that("the reads before the filter are the imported counts' totals, before and after the filter alike", {
    skip_if_not(workflowOwnerCapable())
    skip_if_not_installed("edgeR")
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    owner <- fixture$owner
    counts <- trxAssayInputs(fixture$object)$counts
    first <- trxQcReadsBefore(owner, unlist(owner$getHistory()))
    expect_equal(first$reads[colnames(counts)], colSums(counts))
    expect_identical(first$table, "the imported count table")
    runTrxReferenceExpressionFilter(owner, base::list())
    expect_identical(trxQcReadsBefore(owner, unlist(owner$getHistory())), first)
})

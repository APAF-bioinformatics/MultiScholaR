# The shared page parts of the new layout (R/utils_page_frame.R). The expected sentences are written out here, page by
# page and state by state, as the layout design's table has them; they are proposals until the owner sets the wording.

pfRoutes <- function() {
    list(c("proteomics", "DIA"), c("proteomics", "DIA_LIMPA"), c("proteomics", "TMT"), c("proteomics", "LFQ"),
        c("lipidomics", "LIPIDOMICS"), c("metabolomics", "METABOLOMICS"), c("transcriptomics", "TRANSCRIPTOMICS"))
}

# The statuses with every step before `at` complete and `at` open.
pfStatus <- function(tabs, at) {
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    stats::setNames(as.list(c(rep("complete", at - 1L), "pending", rep("disabled", length(keys) - at))), keys)
}

pfNext <- function(omic, route, page, state, ...) omicNextStep(omic, route, list(page = page, state = state, ...))$text

pfDaKey <- function(omic) if (omic == "proteomics") "differential_expression" else "differential_analysis"

test_that("import and design say the design table's sentences in every omic and route", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        route <- case[[2L]]
        files <- c(proteomics = "search results file and FASTA file", lipidomics = "peak table",
            metabolomics = "peak table", transcriptomics = "count table")[[omic]]
        line <- function(page, state, ...) pfNext(omic, route, page, state, ...)
        expect_identical(line("setup_import", "not_ready"),
            sprintf("Next: choose your %s, then press Import data.", files))
        expect_identical(line("setup_import", "ready"),
            "Next: check the format and the columns, then press Import data.")
        expect_identical(line("setup_import", "done"), "Next: open Design and give every sample a group.")
        expect_identical(line("setup_import", "refused", file = "report.tsv"),
            "Next: choose report.tsv, then press Import data.")
        expect_identical(line("design_matrix", "not_ready"), "Next: go to Import and import your data.")
        expect_identical(line("design_matrix", "incomplete", samples = c("WT_2", "WT_3")),
            "Next: give WT_2, WT_3 a group.")
        expect_identical(line("design_matrix", "ready"), "Next: check the table, then press Save design.")
        expect_identical(line("design_matrix", "done"), "Next: open Quality control and work from left to right.")
        expect_identical(line("design_matrix", "refused", file = "design_matrix.tab"),
            "Next: close design_matrix.tab, then press Save design again.")
    }
})

test_that("home and the design window say their sentences", {
    expect_identical(pfNext("proteomics", NULL, "home", "not_ready"), "Next: choose what you want to analyse.")
    expect_identical(pfNext("proteomics", NULL, "home", "ready"), "Next: press Start Analysis.")
    expect_identical(pfNext("proteomics", NULL, "home", "done", omic_name = "Proteomics"),
        "Next: open Proteomics in the menu on the left.")
    expect_identical(pfNext("proteomics", NULL, "home", "refused"), "Next: choose a folder you may write to.")
    expect_identical(pfNext("proteomics", NULL, "applet", "not_ready"), "Next: give every run a group.")
    expect_identical(pfNext("proteomics", NULL, "applet", "ready"), "Next: press Save Design.")
    expect_identical(pfNext("proteomics", NULL, "applet", "done"), "Design saved. You can close this tab.")
    expect_identical(pfNext("proteomics", NULL, "applet", "refused", file = "design_matrix.tab"),
        "Next: close design_matrix.tab, then press Save Design again.")
})

test_that("quality control of proteomics walks the tabs of each route", {
    count <- c(DIA = 12L, DIA_LIMPA = 7L, TMT = 4L, LFQ = 4L)
    for (route in names(count)) {
        titles <- omicQcSubStepTitles("proteomics", route)
        expect_length(titles, count[[route]])
        step <- function(state, ...) {
            omicNextStep("proteomics", route, list(page = "quality_control", state = state, ...))
        }
        expect_identical(step("not_ready")$text, "Next: go to Design, give every sample a group and save.")
        for (i in seq_along(titles)) {
            expect_identical(step("ready", step = titles[[i]])$text,
                sprintf("Next: check the settings of step %d, %s, then press Apply Filter.", i, titles[[i]]))
            done <- step("done", step = titles[[i]])
            if (i < length(titles)) {
                expect_identical(done$text, sprintf("Next: open step %d, %s.", i + 1L, titles[[i + 1L]]))
                expect_identical(done$button, sprintf("Open step %d: %s", i + 1L, titles[[i + 1L]]))
                expect_identical(done$step, titles[[i + 1L]])
                expect_identical(done$page, "quality_control")
            } else {
                expect_identical(done$text, "Next: open Normalisation.")
                expect_identical(done$button, "Open Normalisation")
                expect_identical(done$page, "normalization")
                expect_identical(done$tab, "normalization")
            }
        }
        expect_identical(step("refused", box = "Min Groups Required")$text,
            "Next: correct 'Min Groups Required', then press Apply Filter.")
        expect_null(step("refused", box = "Min Groups Required")$button)
    }
    expect_error(pfNext("proteomics", "DIA", "quality_control", "ready", step = "No such tab"),
        class = "omic_page_frame_input")
})

test_that("quality control of lipids, metabolites and RNA says the design table's sentences", {
    for (omic in c("lipidomics", "metabolomics")) {
        step <- function(state, ...) omicNextStep(omic, NULL, list(page = "quality_control", state = state, ...))
        expect_identical(step("not_ready")$text, "Next: go to Design, give every sample a group and save.")
        expect_identical(step("ready")$text, paste("Next: check the settings, then press Apply Filter. To go on without",
            "a filter, open Finish quality control."))
        expect_identical(step("done", step = "Intensity Filter")$text, "Next: open step 2, Duplicate Resolution.")
        refused <- step("refused", step = "Intensity Filter", refused = "again")
        expect_identical(refused$text,
            "Next: open step 2, Duplicate Resolution. To change this filter, press Undo first.")
        expect_identical(refused$button, "Open step 2: Duplicate Resolution")
        expect_identical(step("done", step = "Finalize QC")$text, "Next: open Normalisation.")
    }
    step <- function(state, ...) {
        pfNext("transcriptomics", NULL, "quality_control", state, ...)
    }
    expect_identical(step("ready"),
        "Next: resolve duplicate genes (only if an ID occurs twice), then apply the Expression Filter.")
    expect_identical(step("done", step = "Duplicate Genes"), "Next: open step 2, Expression Filter.")
    expect_identical(step("done", step = "Expression Filter"), "Next: open Finish quality control.")
    expect_identical(step("done", step = "Finalize QC"), "Next: open Normalisation.")
})

test_that("normalisation counts its steps by omic and route", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        route <- case[[2L]]
        line <- function(state, ...) pfNext(omic, route, "normalization", state, ...)
        expect_identical(line("not_ready"), "Next: go to Quality control and finish its steps.")
        if (omic == "transcriptomics") {
            expect_identical(line("ready"), "Next: check the settings, then press Run normalisation.")
            expect_identical(line("done"), "Next: look at the PCA and RLE plots, then open Differential expression.")
        } else {
            expect_identical(line("ready"), "Next, step 1 of 2: check the method, then press Run normalisation.")
            expect_identical(line("filter"),
                "Next, step 2 of 2: look at the PCA, then apply or skip the correlation filter.")
            expect_identical(line("done"), "Next: open Differential abundance.")
        }
        expect_identical(line("refused"), "Next, step 2 of 2: press Skip (or Apply) again.")
        expect_identical(line("refused", refused = "ruv"),
            "Next: change the RUV settings or choose no removal, then run again.")
    }
    limpa <- function(state) pfNext("proteomics", "DIA_LIMPA", "normalization", state, ruv = TRUE)
    expect_identical(limpa("ready"), "Next, step 1 of 3: check the method, then press Run normalisation.")
    expect_identical(limpa("filter"), "Next, step 2 of 3: look at the PCA, then apply or skip the correlation filter.")
    expect_identical(limpa("ruv"), "Next, step 3 of 3: press Compute RUV-III Covariates.")
    expect_identical(pfNext("proteomics", "DIA", "normalization", "ready", ruv = TRUE),
        "Next, step 1 of 2: check the method, then press Run normalisation.")
})

test_that("differential analysis, enrichment and summary say the design table's sentences", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        line <- function(page, state, ...) pfNext(omic, case[[2L]], page, state, ...)
        key <- pfDaKey(omic)
        expect_identical(line(key, "not_ready"), if (omic == "transcriptomics") "Next: go to Normalisation and run it." else
            "Next: go to Normalisation and apply or skip the correlation filter.")
        expect_identical(line(key, "not_ready", normalised = FALSE), "Next: go to Normalisation and run it.")
        expect_identical(line(key, "ready"), "Next: check the settings, then press Run.")
        expect_identical(line(key, "done"), if (omic == "proteomics")
            "Next: open Summary and report. Enrichment is optional." else "Next: open Summary and report.")
        expect_identical(line(key, "refused"),
            "Next: change the model formula, the batches or the test, then press Run.")
        expect_identical(line("session_summary", "not_ready"), paste("Next: go to Differential abundance and run it.",
            "Without it the report has no differential results."))
        expect_identical(line("session_summary", "ready"), "Next, step 1 of 3: press Save analysis settings.")
        expect_identical(line("session_summary", "collect"), "Next, step 2 of 3: press Collect results.")
        expect_identical(line("session_summary", "report"), "Next, step 3 of 3: press Generate report.")
        expect_identical(line("session_summary", "done"),
            "Finished. To combine this analysis with another omic, open Integration.")
        expect_identical(line("session_summary", "refused", file = "the workbook"),
            "Next, step 2 of 3: close the workbook, then press Collect results again.")
    }
    line <- function(state) pfNext("proteomics", "DIA", "enrichment_analysis", state)
    expect_identical(line("not_ready"), "Next: go to Differential abundance and run it.")
    expect_identical(line("ready"),
        "Next (optional): check the organism, then press Run enrichment. Or open Summary and report.")
    expect_identical(line("done"), "Next: open Summary and report.")
    expect_identical(line("refused"), "Next: correct what the message names, then press Run enrichment.")
})

test_that("integration says the design table's sentences", {
    line <- function(page, state, ...) pfNext("integration", NULL, paste0("integration_", page), state, ...)
    expect_identical(line("import", "not_ready"),
        "Next: finish at least two omics and press Save analysis settings on their Summary pages.")
    expect_identical(line("import", "ready"), "Next: check the list, then press Import selected data.")
    expect_identical(line("import", "done"), "Next: open Sample matching and check the sample table.")
    expect_identical(line("import", "refused", omic_name = "Lipidomics", action = "save the analysis settings"),
        "Next: go to Lipidomics and save the analysis settings.")
    expect_identical(line("alignment", "not_ready"), "Next: go to Import.")
    expect_identical(line("alignment", "ready"), "Next: check the pairs, then press Confirm this sample table.")
    expect_identical(line("alignment", "done"), "Next: open Model and press Train the model.")
    expect_identical(line("alignment", "refused", sample = "WT_2"), "Next: correct WT_2, then confirm again.")
    expect_identical(line("model", "not_ready"), "Next: go to Sample matching and confirm the table.")
    expect_identical(line("model", "ready"), "Next: press Train the model. The standard settings are filled in.")
    expect_identical(line("model", "done"), "Next: open Results.")
    expect_identical(line("model", "refused"), "Next: change the named setting, then train again.")
    expect_identical(line("results", "not_ready"), "Next: go to Model and train it.")
    expect_identical(line("results", "ready"),
        "Next: look at the summary box, then press Save tables and figures to the project.")
    expect_identical(line("results", "done"), "Next: open Record. Enrichment is optional.")
    expect_identical(line("results", "refused", file = "results.xlsx"), "Next: free results.xlsx, then save again.")
    expect_identical(line("enrichment", "not_ready"), "Next: go to Model.")
    expect_identical(line("enrichment", "not_ready", pathways = FALSE), "Next: download the pathway tables.")
    expect_identical(line("enrichment", "ready"), "Next: press Run the enrichment.")
    expect_identical(line("enrichment", "done"), "Next: open Record.")
    expect_identical(line("enrichment", "refused", remedy = "download them again"), "Next: download them again.")
    expect_identical(line("record", "not_ready"), "Next: go to Results and save the tables.")
    expect_identical(line("record", "ready"), "Next: press Save the record and the report.")
    expect_identical(line("record", "done", folder = "/p/report"),
        "The integration is finished. The report is in /p/report.")
    expect_identical(line("record", "refused", file = "record.json"), "Next: free record.json, then save again.")
    expect_identical(line("coregulation", "not_ready", omic_name = "Proteomics"),
        "Next: run the differential analysis of Proteomics.")
    expect_identical(line("coregulation", "ready"), "Next: choose the comparison, then press Apply.")
    expect_identical(line("coregulation", "done"), "Look at the table, or choose another comparison.")
    expect_identical(line("coregulation", "refused", omic_name = "Proteomics"),
        "Next: run the differential analysis of Proteomics.")
})

test_that("a running step says the same on every page and the bar names the step", {
    for (case in pfRoutes()) {
        for (tab in omicPageTabs(case[[1L]])) {
            running <- omicNextStep(case[[1L]], case[[2L]],
                list(page = tab$status_key, state = "running", step = "Imputation", started = "14:20"))
            expect_identical(running$text, "Please wait. The result appears on this page.")
            expect_identical(running$bar,
                "Running Imputation. Started 14:20. Other buttons are paused until it has finished.")
            expect_null(running$button)
        }
    }
})

test_that("the next line and the step list name the same step at every point of every route", {
    routes <- c(pfRoutes(), list(c("integration", "")))
    for (case in routes) {
        omic <- case[[1L]]
        route <- if (nzchar(case[[2L]])) case[[2L]]
        tabs <- omicPageTabs(omic)
        optional <- omicPageOptional(omic)
        for (at in seq_along(tabs)) {
            status <- pfStatus(tabs, at)
            states <- omicStepStates(tabs, status, optional)
            now <- states$key[states$state == "now"]
            expect_lte(length(now), 1L)
            if (!states$key[[at]] %in% optional) expect_identical(now, states$key[[at]])
            # Pages after the step where the work stands (an optional step left open is behind it).
            for (later in if (length(now)) seq_along(tabs)[-seq_len(match(now, states$key))]) {
                early <- omicNextStep(omic, route, list(page = states$key[[later]], state = "not_ready",
                    tab_status = status))
                # The design table's own target may be the step where the work stands; otherwise the early sentence is.
                if (match(early$page, states$key) > match(now, states$key)) {
                    fail(paste(omic, states$key[[later]], "sends the user past the current step to", early$page))
                }
                if (early$page != states$key[[later]]) {
                    expect_identical(early$page, now)
                    expect_match(early$button, "^Go to ")
                }
            }
        }
    }
    early <- omicNextStep("proteomics", "DIA", list(page = "differential_expression", state = "not_ready",
        tab_status = pfStatus(omicPageTabs("proteomics"), 3L)))
    expect_identical(early$text, "Next: go to Quality control. This page opens after it.")
    expect_identical(early$button, "Go to Quality control")
    expect_identical(early$tab, "qc")
})

test_that("the step list marks one step, words every state and leaves optional steps optional", {
    tabs <- omicPageTabs("proteomics")
    done <- stats::setNames(rep(list("complete"), 5L), vapply(tabs, `[[`, character(1), "status_key")[1:5])
    status <- c(done, list(enrichment_analysis = "pending", session_summary = "pending"))
    states <- omicStepStates(tabs, status, "enrichment_analysis")
    expect_identical(states$state, c(rep("done", 5L), "optional", "now"))
    expect_identical(states$word, c(rep("Done", 5L), "Optional", "Do this now"))
    expect_identical(omicStepStates(tabs, list(), "enrichment_analysis")$state,
        c("now", rep("wait", 4L), "optional", "wait"))
    all_done <- stats::setNames(rep(list("complete"), 7L), states$key)
    expect_identical(unique(omicStepStates(tabs, all_done)$state), "done")
    expect_identical(omicStepStates(tabs, list(setup_import = "complete", design_matrix = "in_progress"))$state[1:3],
        c("done", "now", "wait"))
})

test_that("the step list goes back after an undo and after a new import", {
    tabs <- omicPageTabs("proteomics")
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    bus <- shiny::reactiveValues(tab_status = stats::setNames(rep(list("complete"), 7L), keys))
    now <- function() {
        states <- omicStepStates(tabs, shiny::isolate(bus$tab_status), "enrichment_analysis")
        states$key[states$state == "now"]
    }
    expect_identical(now(), character())
    markStepsUndone(bus, c("protein_accession_cleaned"), notify = function(...) NULL, session = NULL)
    expect_identical(now(), "quality_control")
    bus$tab_status <- stats::setNames(rep(list("complete"), 7L), keys)
    markStepsUndone(bus, c("normalized"), notify = function(...) NULL, session = NULL)
    expect_identical(now(), "normalization")
    restartOmicAnalysis(bus, omicGuiConfig("proteomics"), announce = FALSE)
    expect_identical(now(), "design_matrix")
})

# A page with one action whose reason the test sets.
pfGate <- function(reason, calls) {
    function(input, output, session) {
        registerOmicAction(session, "run", reason, "Run differential abundance", output,
            toggle = function(id, condition) calls$seen <- c(calls$seen, condition))
    }
}

test_that("the grey state and the sentence come from one reason and cannot differ", {
    why <- shiny::reactiveVal(NULL)
    calls <- new.env()
    shiny::testServer(pfGate(function() why(), calls), {
        check <- function(expected) {
            session$flushReact()
            sentence <- output$run_why %||% ""
            expect_identical(utils::tail(calls$seen, 1L), !nzchar(sentence))
            expect_identical(sentence, expected)
        }
        check("")
        why("The design is not saved yet.")
        check("Run differential abundance is off. The design is not saved yet.")
        why("Another step is still running.")
        check("Run differential abundance is off. Another step is still running.")
        session$setInputs(run = 0)
        check("Run differential abundance is off. Another step is still running.")
        for (blank in list("", "  ", NA_character_, character())) {
            why("The design is not saved yet.")
            session$flushReact()
            why(blank)
            check("")
        }
    })
})

test_that("a reason that cannot be told leaves the button on and no sentence", {
    wait <- shiny::reactiveVal("The design is not saved yet.")
    calls <- new.env()
    shiny::testServer(pfGate(function() {
        value <- wait()
        shiny::req(nzchar(value))
        value
    }, calls), {
        session$flushReact()
        expect_false(utils::tail(calls$seen, 1L))
        wait("")
        session$flushReact()
        expect_true(utils::tail(calls$seen, 1L))
        expect_identical(output$run_why %||% "", "")
    })
})

test_that("a lost Skip press leaves step 2 of 2 and a Run button that says why", {
    for (case in pfRoutes()[-7L]) {
        omic <- case[[1L]]
        tabs <- omicPageTabs(omic)
        status <- shiny::reactiveVal(pfStatus(tabs, 4L))
        calls <- new.env()
        reason <- function() {
            if (status()$normalization != "complete") omicNextStepTexts()$differential.off.filter$text
        }
        shiny::testServer(pfGate(reason, calls), {
            # Refused during the figures, or never sent: nothing was saved, so both look the same here.
            session$flushReact()
            states <- omicStepStates(tabs, status(), omicPageOptional(omic))
            expect_identical(states$key[states$state == "now"], "normalization")
            expect_identical(pfNext(omic, case[[2L]], "normalization", "filter"),
                "Next, step 2 of 2: look at the PCA, then apply or skip the correlation filter.")
            early <- omicNextStep(omic, case[[2L]], list(page = pfDaKey(omic), state = "not_ready",
                tab_status = status()))
            expect_identical(early$button, "Go to Normalisation")
            expect_false(utils::tail(calls$seen, 1L))
            expect_identical(output$run_why, paste("Run differential abundance is off. The correlation filter on",
                "Normalisation is neither applied nor skipped yet. If you pressed Skip, that press was not carried out."))
            status(pfStatus(tabs, 5L))
            session$flushReact()
            expect_true(utils::tail(calls$seen, 1L))
            expect_identical(output$run_why %||% "", "")
        })
    }
})

test_that("a number box says what is wrong with -1, 0, 1e12, an empty box and text", {
    ask <- function(value) omicNumberProblem(value, min = 1, max = 10, whole = TRUE, usual = 2)
    lead <- "Enter a whole number from 1 to 10 (usual value 2). You entered: "
    expect_identical(ask(-1), paste0(lead, "-1."))
    expect_identical(ask(0), paste0(lead, "0."))
    expect_identical(ask(1e12), paste0(lead, "1,000,000,000,000."))
    expect_identical(ask(1.5), paste0(lead, "1.5."))
    expect_identical(ask(Inf), paste0(lead, "Inf."))
    for (empty in list(NULL, NA, NA_real_, "", "  ")) expect_identical(ask(empty), paste0(lead, "nothing."))
    expect_identical(ask("two"), paste0(lead, "two."))
    for (good in list(1, 2, 10, 2L, "3")) expect_null(ask(good))
    expect_identical(omicNumberProblem(0, 0.001, 0.2, usual = 0.05),
        "Enter a number from 0.001 to 0.2 (usual value 0.05). You entered: 0.")
    expect_identical(omicNumberProblem(-1, min = 0), "Enter a number of at least 0. You entered: -1.")
    expect_identical(omicNumberProblem(5, max = 2, min = NA), "Enter a number of at most 2. You entered: 5.")
    expect_identical(omicNumberProblem("x"), "Enter a number. You entered: x.")
    expect_null(omicNumberProblem(0, 0, 2))
})

test_that("the frame shows where the user is, the next line and its button, with every text escaped", {
    hostile <- "a\"b' <script>alert(1)</script> & {file}"
    ns <- shiny::NS("prot")
    tabs <- omicPageTabs("proteomics")
    states <- omicStepStates(tabs, pfStatus(tabs, 2L), "enrichment_analysis")
    step <- omicNextStep("proteomics", "DIA", list(page = "setup_import", state = "done"))
    html <- as.character(omicPageFrameUi(ns, list(omic = hostile, experiment = hostile, folder = hostile), step, states))
    expect_false(grepl("<script>", html, fixed = TRUE))
    expect_match(html, "&lt;script&gt;", fixed = TRUE)
    expect_match(html, "data-path=\"a&quot;b&#39; &lt;script&gt;", fixed = TRUE)
    expect_match(html, "id=\"prot-next_go\"", fixed = TRUE)
    expect_match(html, "Open Design", fixed = TRUE)
    expect_match(html, "Next: open Design and give every sample a group.", fixed = TRUE)
    expect_match(html, "data-steps=", fixed = TRUE)
    expect_match(html, "Do this now", fixed = TRUE)
    here <- omicNextStep("proteomics", "DIA", list(page = "setup_import", state = "ready"))
    expect_false(grepl("next_go", as.character(omicPageFrameUi(ns, list(omic = "o", experiment = "e", folder = "f"),
        here, states)), fixed = TRUE))
    # A name in braces from a file is not filled in again.
    expect_identical(pfNext("proteomics", NULL, "setup_import", "refused", file = "{button}.tsv"),
        "Next: choose {button}.tsv, then press Import data.")
    card <- as.character(omicResultCard("refused", headline = hostile, settings = hostile, body = hostile,
        details = hostile))
    expect_false(grepl("<script>", card, fixed = TRUE))
})

test_that("the action bar keeps the buttons' ids and fills only the main one", {
    ns <- shiny::NS("qc")
    button <- function(id) testid(shiny::actionButton(ns(id), id), paste0("test-", id))
    html <- as.character(omicActionBarUi(ns, button("apply"), list(button("undo"))))
    for (needle in c("id=\"qc-apply\"", "data-testid=\"test-apply\"", "id=\"qc-undo\"", "role=\"status\"",
        "id=\"qc-apply_why\"", "id=\"qc-undo_why\"", "id=\"qc-bar_status\"")) {
        expect_match(html, needle, fixed = TRUE)
    }
    expect_length(gregexpr("omic-main", html, fixed = TRUE)[[1L]], 1L)
    expect_false(grepl("omic-main", as.character(omicActionBarUi(ns, button("apply"), filled = FALSE))))
    expect_false(grepl("omic-main", as.character(omicActionBarUi(ns, others = list(button("apply"), button("skip"))))))
    expect_error(omicActionBarUi(ns, button("a"), list(button("b"), button("c"), button("d"))),
        class = "omic_page_frame_input")
    status <- as.character(omicBarStatusUi("refused", "Nothing was tested."))
    expect_match(status, "Not done", fixed = TRUE)
    expect_match(status, "Nothing was tested.", fixed = TRUE)
})

test_that("the result card has its states and keeps details closed", {
    expect_match(as.character(omicResultCard()), "No result yet", fixed = TRUE)
    expect_match(as.character(omicResultCard("running")), "omic-card-running", fixed = TRUE)
    done <- as.character(omicResultCard("done", "Kept 2,064 of 2,190 proteins", "2 values per group",
        details = shiny::verbatimTextOutput("log")))
    expect_match(done, "<details>", fixed = TRUE)
    expect_false(grepl("<details open", done, fixed = TRUE))
    expect_error(omicResultCard("done"), class = "omic_page_frame_input")
})

test_that("the style rules cover both themes and keep outlined buttons readable", {
    css <- pageFrameCss()
    for (needle in c("position: sticky", "body.dark-mode .omic-bar", "color: inherit !important", ":disabled",
        "#1f6fa8", "#1e7b45", "#8a5a00", "#b33a2b", "#17657d")) {
        expect_match(css, needle, fixed = TRUE)
    }
})

test_that("the text table is plain British English with no internal codes", {
    texts <- vapply(omicNextStepTexts(), `[[`, character(1), "text")
    expect_true(all(nzchar(texts)))
    expect_false(any(grepl("Normaliz|analyz|KIT-|VAL-|G[0-9]-|S4", texts)))
})

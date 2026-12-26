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

pfNext <- function(omic, route, page, state, ..., button = "B") {
    omicNextStep(omic, route, list(page = page, state = state, button = button, ...))$text
}

# A workflow bus with the omic's starting statuses, as the shell makes it.
pfBus <- function(omic) do.call(shiny::reactiveValues, omicWorkflowInitialBus(omicGuiConfig(omic)$shell))

# A session with the shell's own status chain on the bus; `step` runs a write of the app and lets the chain follow.
pfSession <- function(omic, code) {
    bus <- shiny::isolate(pfBus(omic))
    shiny::testServer(function(input, output, session) installOmicWorkflowChain(bus, omicGuiConfig(omic)$shell), {
        step <- function(write) {
            shiny::isolate(write)
            session$flushReact()
        }
        session$flushReact()
        code(bus, step)
    })
}

pfNow <- function(omic, facts) {
    states <- omicFactStates(omic, facts)
    states$key[states$state == "now"]
}

# Every page, done, ready and not ready, names the step the list marks "Do this now" or speaks of this page.
pfAgree <- function(omic, route, facts, expected) {
    expect_identical(pfNow(omic, facts), expected)
    keys <- vapply(omicPageTabs(omic), `[[`, character(1), "status_key")
    for (page in keys) {
        for (state in c("not_ready", "ready", "done")) {
            if (page == "quality_control" && state != "not_ready") next
            out <- omicNextStep(omic, route, utils::modifyList(facts, list(page = page, state = state, button = "B")))
            behind <- match(page, keys) < match(expected, keys)
            if (page == expected) next
            if (page %in% omicPageOptional(omic) && behind) next
            expect_identical(out$page, expected, info = paste(omic, route, page, state, out$text))
            expect_false(is.null(out$button))
        }
    }
}

pfDaKey <- function(omic) if (omic == "proteomics") "differential_expression" else "differential_analysis"

test_that("import and design say the design table's sentences in every omic and route", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        route <- case[[2L]]
        files <- c(proteomics = "search results file and FASTA file", lipidomics = "peak table",
            metabolomics = "peak table", transcriptomics = "count table")[[omic]]
        line <- function(page, state, ...) pfNext(omic, route, page, state, ..., button = "Import data")
        save <- function(state, ...) pfNext(omic, route, "design_matrix", state, ..., button = "Save Design")
        expect_identical(line("setup_import", "not_ready"),
            sprintf("Next: choose your %s, then press Import data.", files))
        expect_identical(line("setup_import", "ready"),
            "Next: check the format and the columns, then press Import data.")
        expect_identical(line("setup_import", "done"), "Next: open Design and give every sample a group.")
        expect_identical(line("setup_import", "refused", file = "report.tsv"),
            "Next: choose report.tsv, then press Import data.")
        expect_identical(save("not_ready"), "Next: go to Import and import your data.")
        expect_identical(save("incomplete", samples = c("WT_2", "WT_3")), "Next: give WT_2, WT_3 a group.")
        expect_identical(save("ready"), if (omic == "proteomics") paste("Next: check the groups and comparisons, then",
            "press Save Design. Without comparisons, every pair of groups is compared.") else
            "Next: check the groups, add at least one comparison, then press Save Design.")
        expect_identical(save("done"), "Next: open Quality control and work from left to right.")
        expect_identical(save("refused", file = "design_matrix.tab"),
            "Next: close design_matrix.tab, then press Save Design again.")
    }
})

test_that("no sentence names a button the page has not given", {
    for (case in list(c("setup_import", "ready"), c("design_matrix", "ready"), c("quality_control", "ready"),
        c("normalization", "ready"), c("differential_expression", "refused"), c("enrichment_analysis", "ready"),
        c("session_summary", "ready"))) {
        expect_error(omicNextStep("proteomics", "DIA", list(page = case[[1L]], state = case[[2L]])),
            class = "omic_page_frame_input", info = paste(case, collapse = " "))
    }
    expect_error(omicNextStep("proteomics", "DIA", list(page = "quality_control", state = "refused", box = "x")),
        class = "omic_page_frame_input")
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
            omicNextStep("proteomics", route,
                list(page = "quality_control", state = state, button = "Apply Filter", ...))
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
        step <- function(state, ...) {
            omicNextStep(omic, NULL, list(page = "quality_control", state = state, button = "Apply Filter", ...))
        }
        expect_identical(step("not_ready")$text, "Next: go to Design, give every sample a group and save.")
        expect_identical(step("ready")$text, paste("Next: check the settings, then press Apply Filter. To go on without",
            "a filter, open Finalize QC."))
        expect_identical(step("done", step = "Intensity Filter")$text, "Next: open step 2, Duplicate Resolution.")
        refused <- step("refused", step = "Intensity Filter", variant = "again")
        expect_identical(refused$text,
            "Next: open step 2, Duplicate Resolution. To change this filter, press Undo first.")
        expect_identical(refused$button, "Open step 2: Duplicate Resolution")
        expect_identical(step("done", step = "Finalize QC")$text, "Next: open Normalisation.")
        # M8: the last step never points to itself.
        for (last in list(step("done", step = "Finalize QC"), step("refused", step = "Finalize QC", variant = "again"))) {
            expect_identical(last$text, "Next: open Normalisation.")
            expect_identical(last$button, "Open Normalisation")
        }
    }
    step <- function(state, ...) {
        pfNext("transcriptomics", NULL, "quality_control", state, ..., button = "Apply Filter")
    }
    expect_identical(step("ready"),
        "Next: resolve duplicate genes (only if an ID occurs twice), then apply the Expression Filter.")
    expect_identical(step("done", step = "Duplicate Genes"), "Next: open step 2, Expression Filter.")
    expect_identical(step("done", step = "Expression Filter"), "Next: open Finalize QC.")
    expect_identical(step("done", step = "Finalize QC"), "Next: open Normalisation.")
})

test_that("normalisation counts its steps by omic and route", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        route <- case[[2L]]
        line <- function(state, ...) pfNext(omic, route, "normalization", state, ..., button = "Run")
        expect_identical(line("not_ready"), "Next: go to Quality control and finish its steps.")
        if (omic == "transcriptomics") {
            expect_identical(line("ready"), "Next: check the settings, then press Run.")
            expect_identical(line("done"), "Next: look at the PCA and RLE plots, then open Differential expression.")
            # RNA has no correlation filter: a refusal is the run's, whatever it is called.
            expect_identical(line("refused"), "Next: correct what the message names, then press Run.")
            expect_error(line("filter"), class = "omic_page_frame_input")
        } else {
            if (route != "DIA_LIMPA") {
                expect_identical(line("ready"), "Next, step 1 of 2: check the method, then press Run.")
            }
            expect_identical(line("filter"),
                "Next, step 2 of 2: look at the PCA, then apply or skip the correlation filter.")
            expect_identical(line("done"), "Next: open Differential abundance.")
            expect_identical(line("refused"), "Next, step 1 of 2: correct what the message names, then press Run.")
            expect_identical(line("refused", variant = "filter"), "Next, step 2 of 2: press Skip (or Apply) again.")
            expect_identical(line("refused", variant = "empty", threshold = 0.9),
                "Next, step 2 of 2: set the threshold to 0.9 or lower and press Apply, or press Skip.")
            expect_identical(line("refused", variant = "empty"), "Next, step 2 of 2: press Skip.")
            expect_identical(line("refused", variant = "ruv"),
                "Next: change the RUV settings or choose no removal, then run again.")
        }
    }
    limpa <- function(state, ...) pfNext("proteomics", "DIA_LIMPA", "normalization", state, ..., button = "Run")
    expect_identical(limpa("ready", ruv = TRUE), paste("Next, step 1 of 3: press Run. It draws the figures; the values",
        "stay as Quality control made them."))
    expect_identical(limpa("ready"), "Next, step 1 of 2: press Run. Without RUV there is no step 3.")
    expect_identical(limpa("filter", ruv = TRUE),
        "Next, step 2 of 3: look at the PCA, then apply or skip the correlation filter.")
    expect_identical(limpa("done", ruv = TRUE, ruv_open = TRUE), "Next, step 3 of 3: press Compute RUV-III Covariates.")
    expect_identical(limpa("ready", ruv = TRUE, ruv_open = TRUE, ruv_failed = TRUE),
        paste("Next, step 3 of 3: change the RUV settings, or choose no removal; then press Compute RUV-III",
            "Covariates."))
})

test_that("differential analysis, enrichment and summary say the design table's sentences", {
    for (case in pfRoutes()) {
        omic <- case[[1L]]
        line <- function(page, state, ..., button = "Run") pfNext(omic, case[[2L]], page, state, ..., button = button)
        key <- pfDaKey(omic)
        expect_identical(line(key, "not_ready"), if (omic == "transcriptomics") "Next: go to Normalisation and run it." else
            "Next: go to Normalisation and apply or skip the correlation filter.")
        expect_identical(line(key, "not_ready", normalised = FALSE), "Next: go to Normalisation and run it.")
        expect_identical(line(key, "ready"), "Next: check the settings, then press Run.")
        expect_identical(line(key, "done"), if (omic == "proteomics")
            "Next: open Summary and report. Enrichment is optional." else "Next: open Summary and report.")
        expect_identical(line(key, "refused"), "Next: correct what the message names, then press Run.")
        expect_identical(line(key, "refused", remedy = "change the batches"),
            "Next: change the batches, then press Run.")
        da <- if (omic == "transcriptomics") "Differential expression" else "Differential abundance"
        expect_identical(line("session_summary", "not_ready"),
            sprintf("Next: go to %s and run it. Without it the report has no differential results.", da))
        expect_identical(line("session_summary", "ready", button = "Save Workflow Arguments"),
            "Next, step 1 of 3: press Save Workflow Arguments.")
        expect_identical(line("session_summary", "collect"), "Next, step 2 of 3: press Run.")
        expect_identical(line("session_summary", "report"), "Next, step 3 of 3: press Run.")
        expect_identical(line("session_summary", "done"),
            "Finished. To combine this analysis with another omic, open Integration.")
        expect_identical(line("session_summary", "refused", file = "the workbook", button = "Generate Report", n = 3),
            "Next, step 3 of 3: close the workbook, then press Generate Report again.")
    }
    line <- function(state, ...) {
        pfNext("proteomics", "DIA", "enrichment_analysis", state, ..., button = "Run enrichment")
    }
    expect_identical(line("not_ready"), "Next: go to Differential abundance and run it.")
    expect_identical(line("ready"),
        "Next (optional): check the organism, then press Run enrichment. Or open Summary and report.")
    expect_identical(line("done"), "Next: open Summary and report.")
    expect_identical(line("refused"), "Next: correct what the message names, then press Run enrichment.")
    expect_identical(line("not_ready", variant = "organism"), paste("Next (optional): enter the taxonomy number of your",
        "organism, then press Run enrichment. Or open Summary and report."))
    expect_identical(line("not_ready", variant = "table"),
        "Next: go to Differential abundance and run it on the current table.")
    expect_identical(line("ready", variant = "stale"),
        "Next (optional): press Run enrichment to use the new differential analysis. Or open Summary and report.")
    expect_identical(line("done", variant = "nothing_tested"),
        "Next: lower the fold change cutoffs and press Run enrichment, or open Summary and report.")
    expect_identical(pfNext("transcriptomics", NULL, "session_summary", "ready", ruviii_needed = TRUE),
        paste("Next: press Run RUVIII Export. The integration file needs it before you save the analysis settings."))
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
    expect_identical(line("model", "refused"), "Next: correct what the message names, then train again.")
    expect_identical(line("model", "refused", remedy = "lower the number of factors"),
        "Next: lower the number of factors, then train again.")
    expect_identical(line("results", "not_ready"), "Next: go to Model and train it.")
    expect_identical(line("results", "ready"),
        "Next: look at the summary box, then press Save tables and figures to the project.")
    expect_identical(line("results", "done"), "Next: open Record. Enrichment is optional.")
    expect_identical(line("results", "refused", file = "results.xlsx"), "Next: free results.xlsx, then save again.")
    expect_identical(line("enrichment", "not_ready"), "Next: go to Model.")
    expect_identical(line("enrichment", "not_ready", variant = "pathways"), "Next: download the pathway tables.")
    expect_identical(line("enrichment", "ready"), "Next: press Run the enrichment.")
    expect_identical(line("enrichment", "done"), "Next: open Record.")
    expect_identical(line("enrichment", "refused", remedy = "download them again"), "Next: download them again.")
    expect_identical(line("record", "not_ready"), "Next: go to Results and save the tables.")
    expect_identical(line("record", "ready"), "Next: press Save the record and the report.")
    expect_identical(line("import", "not_ready", variant = "one", omic_name = "Lipidomics", button = "Search again"),
        "Next: go to Lipidomics and press Save analysis settings on its Summary page. Then press Search again here.")
    expect_identical(line("alignment", "ready", variant = "mismatch"),
        "Next: correct the names below, or confirm the table if these really are different samples.")
    expect_identical(line("alignment", "ready", variant = "mismatch_none"),
        "Next: correct the names with 'Correct the match', then confirm the table.")
    expect_identical(line("results", "not_ready", variant = "stale"), "Next: go to Model and train it again.")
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

test_that("lipid, metabolite and RNA need a comparison, and the step list says Design with the line", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        tabs <- omicPageTabs(omic)
        facts <- list(tab_status = pfStatus(tabs, 5L), comparisons = 0L)
        out <- omicNextStep(omic, NULL, c(facts, list(page = "differential_analysis", state = "ready", button = "B")))
        expect_identical(out$text, "Next: go to Design, add a comparison and save.")
        expect_identical(out$button, "Go to Design")
        expect_identical(pfNow(omic, facts), "design_matrix")
        pfAgree(omic, NULL, facts, "design_matrix")
        facts$comparisons <- 1L
        pfAgree(omic, NULL, facts, "differential_analysis")
    }
    proteomics <- list(tab_status = pfStatus(omicPageTabs("proteomics"), 5L), comparisons = 0L)
    expect_identical(pfNow("proteomics", proteomics), "differential_expression")
})

test_that("import, quality control, normalisation and undo as the app writes them: line and list agree", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        config <- omicGuiConfig(omic)
        pfSession(omic, function(bus, step) {
            facts <- function() list(tab_status = shiny::isolate(bus$tab_status), comparisons = 1L)
            pfAgree(omic, NULL, facts(), "setup_import")
            step(completeOmicImport(bus, config, notify = FALSE))
            pfAgree(omic, NULL, facts(), "design_matrix")
            step(finishProtDesignPostCheckpoint(bus, NULL, "saved", NULL))
            pfAgree(omic, NULL, facts(), "quality_control")
            step(completeOmicQcTabStatus(bus, TRUE))
            pfAgree(omic, NULL, facts(), "normalization")
            step(completeOmicNormTab(bus))
            pfAgree(omic, NULL, facts(), "differential_analysis")
            step(markStepsUndone(bus, "normalized", notify = function(...) NULL, session = NULL))
            pfAgree(omic, NULL, facts(), "normalization")
            step(restartOmicAnalysis(bus, config, announce = FALSE))
            pfAgree(omic, NULL, facts(), "design_matrix")
        })
    }
})

test_that("a session loaded into a fresh app sends the user on, not back to Import", {
    pfSession("proteomics", function(bus, step) {
        # The two writes of a session load (mod_prot_da_handlers_load_session.R, "Update tab status").
        load <- function(normalization) {
            status <- bus$tab_status
            status$normalization <- normalization
            status$differential_expression <- "pending"
            bus$tab_status <- status
        }
        facts <- function() list(tab_status = shiny::isolate(bus$tab_status))
        step(load("complete"))
        pfAgree("proteomics", "DIA", facts(), "differential_expression")
        expect_identical(omicFactStates("proteomics", facts())$word[1:5], c(rep("Done", 4L), "Do this now"))
        step(load("pending"))
        pfAgree("proteomics", "DIA", facts(), "normalization")
    })
})

test_that("an opened peptide checkpoint holds the step list and the line at Quality control", {
    testthat::local_mocked_bindings(openDIAPeptideCheckpoint = function(...) "precursor_rollup",
        markSessionExported = function(...) invisible(NULL), workflowPressRefused = function(...) FALSE)
    archive <- withr::local_tempfile(fileext = ".msdia.tar")
    writeLines("x", archive)
    withr::local_options(multischolar.test_mode = TRUE)
    # A project that had got further before the checkpoint was opened.
    for (before in list(1L, 6L)) {
        bus <- shiny::isolate(pfBus("proteomics"))
        shiny::isolate(bus$tab_status <- pfStatus(omicPageTabs("proteomics"), before))
        shiny::testServer(function(input, output, session) {
            protPeptideCheckpointServer(input, output, session,
                list(workflow_data = bus, experiment_paths = list(), qc_trigger = function(...) NULL))
        }, {
            session$setInputs(peptide_checkpoint_upload = list(datapath = archive), open_peptide_checkpoint = 1L)
            facts <- list(tab_status = shiny::isolate(bus$tab_status))
            expect_identical(facts$tab_status$quality_control, "in_progress")
            pfAgree("proteomics", "DIA", facts, "quality_control")
            done <- omicNextStep("proteomics", "DIA", c(facts, list(page = "normalization", state = "done")))
            expect_identical(done$button, "Go to Quality control")
        })
    }
})

# The state manager is an environment, so a write through this reaches the bus.
pfManager <- function(bus) shiny::isolate(bus$state_manager)

# A DIA with limpa session as the bus holds it: the state owner's two fields, and the choice of RUV.
pfLimpa <- function(state, ruv = TRUE, tab = 4L) {
    manager <- new.env()
    manager$workflow_type <- "DIA_LIMPA"
    manager$current_state <- state
    bus <- shiny::isolate(pfBus("proteomics"))
    shiny::isolate({
        bus$state_manager <- manager
        bus$ruv_correction_selected <- ruv
        bus$tab_status <- pfStatus(omicPageTabs("proteomics"), tab)
    })
    bus
}

test_that("limpa with RUV: a filter refused, then step 3, then on, each sentence moving with it", {
    bus <- pfLimpa("normalized")
    facts <- function() shiny::isolate(omicSavedFacts(bus))
    line <- function(page, state, ...) {
        omicNextStep("proteomics", "DIA_LIMPA", c(facts(), list(page = page, state = state, button = "Run", ...)))
    }
    expect_true(facts()$filter_open)
    expect_false(facts()$ruv_open)
    expect_identical(line("normalization", "refused", variant = "empty", threshold = 0.95)$text,
        "Next, step 2 of 3: set the threshold to 0.95 or lower and press Apply, or press Skip.")
    expect_identical(line("enrichment_analysis", "not_ready")$text, paste("Next: go to Normalisation, apply or skip",
        "the correlation filter, then press Compute RUV-III Covariates."))
    expect_identical(line("enrichment_analysis", "not_ready")$page, "normalization")
    # Skipped: the tab completes, and RUV is still owed.
    manager <- pfManager(bus)
    manager$current_state <- "correlation_filtered"
    shiny::isolate(completeOmicNormTab(bus))
    expect_false(facts()$filter_open)
    expect_true(facts()$ruv_open)
    states <- omicFactStates("proteomics", facts())
    expect_identical(states$key[states$state == "now"], "normalization")
    expect_identical(line("normalization", "done")$text, "Next, step 3 of 3: press Compute RUV-III Covariates.")
    for (page in c("differential_expression", "enrichment_analysis")) {
        expect_identical(line(page, "not_ready")$text,
            "Next: go to Normalisation and press Compute RUV-III Covariates.")
    }
    # A failed request.
    shiny::isolate(markProtNormRuvCovariatesFailed(bus))
    expect_true(facts()$ruv_failed)
    expect_match(line("normalization", "ready")$text, "press Compute RUV-III Covariates", fixed = TRUE)
    pfAgree("proteomics", "DIA_LIMPA", facts()[c("tab_status", "ruv_open")], "normalization")
    # Computed.
    manager <- pfManager(bus)
    manager$current_state <- "ruv_covariates"
    shiny::isolate(clearProtNormRuvCovariatesFailed(bus))
    expect_false(facts()$ruv_open)
    states <- omicFactStates("proteomics", facts())
    expect_identical(states$key[states$state == "now"], "differential_expression")
    expect_identical(line("differential_expression", "ready")$text, "Next: check the settings, then press Run.")
    # Without RUV nothing is owed after the filter.
    expect_false(shiny::isolate(omicSavedFacts(pfLimpa("correlation_filtered", ruv = FALSE, tab = 5L)))$ruv_open)
})

test_that("enrichment names the correlation filter on the other routes too", {
    bus <- pfLimpa("normalized", ruv = FALSE)
    manager <- pfManager(bus)
    manager$workflow_type <- "DIA"
    out <- omicNextStep("proteomics", "DIA", c(shiny::isolate(omicSavedFacts(bus)),
        list(page = "enrichment_analysis", state = "not_ready")))
    expect_identical(out$text, "Next: go to Normalisation and apply or skip the correlation filter.")
})

test_that("the report without differential results can still be made", {
    facts <- list(tab_status = pfStatus(omicPageTabs("proteomics"), 5L), page = "session_summary", state = "ready",
        button = "Save Workflow Arguments")
    expect_identical(omicNextStep("proteomics", "DIA", facts)$button, "Go to Differential abundance")
    out <- omicNextStep("proteomics", "DIA", c(facts, list(without_da = TRUE)))
    expect_identical(out$text, "Next, step 1 of 3: press Save Workflow Arguments.")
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
    stale <- omicStepStates(tabs, status, "enrichment_analysis", outdated = "enrichment_analysis")
    expect_identical(stale$word[[6L]], "Out of date")
})

# A page with one action whose reason the test sets.
pfGate <- function(reason, calls) {
    function(input, output, session) {
        registerOmicAction(session, "run", reason, "Run differential abundance", output,
            toggle = function(id, condition) {
                calls$seen <- c(calls$seen, condition)
                calls$session <- shiny::getDefaultReactiveDomain()
            })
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
        expect_identical(calls$session$ns("x"), session$ns("x"))
        why(c("The design is not saved yet.", NA, "No comparison is set."))
        check("Run differential abundance is off. The design is not saved yet. No comparison is set.")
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

test_that("a reason that fails or is not text turns the button off and leaves the session running", {
    why <- shiny::reactiveVal(1)
    calls <- new.env()
    shiny::testServer(pfGate(function() {
        value <- why()
        if (identical(value, "fail")) stop("no {such} table")
        value
    }, calls), {
        for (bad in list(1, FALSE, "fail")) {
            why(bad)
            session$flushReact()
            expect_false(utils::tail(calls$seen, 1L))
            expect_identical(output$run_why, paste("Run differential abundance is off. It could not be checked whether",
                "this step can run. The log says why."))
        }
        why(NULL)
        session$flushReact()
        expect_true(utils::tail(calls$seen, 1L))
    })
    expect_error(omicReasonText(1), class = "omic_page_frame_input")
})

test_that("a lost Skip press leaves step 2 of 2 and a Run button that says why", {
    for (case in pfRoutes()[-7L]) {
        omic <- case[[1L]]
        tabs <- omicPageTabs(omic)
        status <- shiny::reactiveVal(pfStatus(tabs, 4L))
        calls <- new.env()
        reason <- function() {
            if (status()$normalization != "complete") protDaCorrelationPendingText()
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
            expect_identical(output$run_why, paste("Run differential abundance is off.",
                protDaCorrelationPendingText()))
            status(pfStatus(tabs, 5L))
            session$flushReact()
            expect_true(utils::tail(calls$seen, 1L))
            expect_identical(output$run_why %||% "", "")
        })
    }
})

test_that("a number box refuses only what the analysis refuses", {
    ask <- function(value) omicNumberProblem(value, at_least = 0, whole = TRUE)
    lead <- "Enter a whole number of at least 0. You entered: "
    expect_identical(ask(-1), paste0(lead, "-1."))
    expect_identical(ask(1.5), paste0(lead, "1.5."))
    expect_identical(ask(Inf), paste0(lead, "Inf."))
    for (empty in list(NULL, NA, NA_real_, "", "  ")) expect_identical(ask(empty), paste0(lead, "nothing."))
    expect_identical(ask("two"), paste0(lead, "two."))
    # Outside any usual range, but nothing the analysis refuses.
    for (good in list(0, 1, 1e12, 2L, "3")) expect_null(ask(good))
    expect_null(omicNumberProblem(NA, at_least = 0, empty_ok = TRUE))
    expect_identical(omicNumberProblem(0, above = 0, at_most = 1),
        "Enter a number above 0 and at most 1. You entered: 0.")
    expect_identical(omicNumberProblem(0, above = 0), "Enter a number above 0. You entered: 0.")
    expect_null(omicNumberProblem(1e-30, above = 0, at_most = 1))
    expect_identical(omicNumberProblem(5, at_most = 2, at_least = NA), "Enter a number of at most 2. You entered: 5.")
    expect_identical(omicNumberProblem("x"), "Enter a number. You entered: x.")
    # 0.1 * 3 is not exactly 0.3.
    expect_null(omicNumberProblem(0.1 * 3, at_most = 0.3))
    expect_null(omicNumberProblem(0.3, at_least = 0.1 * 3))
    expect_null(omicNumberHint(0.1 * 3))
    expect_identical(omicNumberHint(0.1 * 3, max = 0.3, usual = 0.1), "Usually at most 0.3. Usual value 0.1.")
    expect_identical(omicNumberHint(12, 1, 10, 2), paste("Usual range 1 to 10. Usual value 2. Your value 12 is outside",
        "the usual range; it is used as entered."))
    expect_identical(omicNumberHint(NA, usual = 5, empty_means_auto = TRUE), "Usual value 5. Empty means automatic.")
})

test_that("the frame shows where the user is, the next line and its button, with every text escaped", {
    hostile <- "a\"b' <script>alert(1)</script> & {file}"
    ns <- shiny::NS("prot")
    tabs <- omicPageTabs("proteomics")
    states <- omicStepStates(tabs, pfStatus(tabs, 2L), "enrichment_analysis")
    step <- omicNextStep("proteomics", "DIA", list(page = "setup_import", state = "done"))
    html <- as.character(omicPageFrameUi(ns, list(omic = hostile, experiment = hostile, folder = hostile), step, states))
    expect_false(grepl("<script>alert", html, fixed = TRUE))
    expect_match(html, "&lt;script&gt;", fixed = TRUE)
    expect_match(html, "id=\"prot-next_go\"", fixed = TRUE)
    expect_match(html, "Open Design", fixed = TRUE)
    expect_match(html, "Next: open Design and give every sample a group.", fixed = TRUE)
    expect_match(html, "data-steps=", fixed = TRUE)
    expect_match(html, "Do this now", fixed = TRUE)
    home <- as.character(omicPageFrameUi(ns, list(omic = "MultiScholaR"),
        omicNextStep("proteomics", NULL, list(page = "home", state = "ready"))))
    expect_false(grepl("Experiment:|Saved in:|omic-copy|data-steps", sub("(?s)<script.*</script>", "", home, perl = TRUE)))
    here <- omicNextStep("proteomics", "DIA", list(page = "setup_import", state = "ready", button = "Import data"))
    expect_false(grepl("next_go", as.character(omicPageFrameUi(ns, list(omic = "o", experiment = "e", folder = "f"),
        here, states)), fixed = TRUE))
    # A name in braces from a file is not filled in again.
    expect_identical(pfNext("proteomics", NULL, "setup_import", "refused", file = "{button}.tsv",
        button = "Import data"),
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
        "id=\"qc-apply_why\"", "id=\"qc-undo_why\"", "id=\"qc-bar_status\"", "data-omic-why=\"qc-apply\"")) {
        expect_match(html, needle, fixed = TRUE)
    }
    expect_length(gregexpr("omic-main", html, fixed = TRUE)[[1L]], 1L)
    expect_false(grepl("omic-main", as.character(omicActionBarUi(ns, button("apply"), filled = FALSE))))
    expect_false(grepl("omic-main", as.character(omicActionBarUi(ns, others = list(button("apply"), button("skip"))))))
    expect_error(omicActionBarUi(ns, button("a"), list(button("b"), button("c"), button("d"))),
        class = "omic_page_frame_input")
    expect_error(omicActionBarUi(ns, shiny::tags$button("No id")),
        class = "omic_page_frame_input")
    slot <- shiny::tagAppendAttributes(shiny::uiOutput(ns("ruv_slot")), `data-button` = ns("ruv"))
    expect_match(as.character(omicActionBarUi(ns, slot, bar = "second")), "id=\"qc-ruv_why\"", fixed = TRUE)
    expect_match(as.character(omicActionBarUi(ns, slot, bar = "second")), "id=\"qc-second_status\"", fixed = TRUE)
    expect_false(grepl("aria-live", html, fixed = TRUE))
    amber <- as.character(omicBarStatusUi("attention", "Made 10:12.", word = "Out of date"))
    expect_match(amber, "omic-tag-attention", fixed = TRUE)
    expect_match(amber, "Out of date", fixed = TRUE)
    expect_match(as.character(omicBarStatusUi("attention")), "Look at this", fixed = TRUE)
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
    expect_match(as.character(omicResultCard("attention", "Nothing was tested")), "omic-card-attention", fixed = TRUE)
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

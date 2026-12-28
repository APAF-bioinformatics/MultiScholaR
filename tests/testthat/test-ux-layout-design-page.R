# The Design page's layout (all omics) and the stand-alone design window: one reason per button, the three parts with
# their words, Save Design off with its reason, several comparisons at once, and closing the window.

design_page_runs <- c("KO_1", "KO_2", "WT_1", "WT_2")

design_page_facts <- function(group = c("KO", "KO", "WT", "WT"), contrasts = NULL, omic = "lipidomics",
                              formula_box = "~ 0 + group") {
    list(design = data.frame(Run = design_page_runs, group = group, tech_reps = NA_integer_, batch = NA_character_),
        removed = character(), factors = c("WT", "KO"), contrasts = contrasts, renames = list(),
        formula = "~ 0 + group", formula_box = formula_box, omic = omic)
}

test_that("every builder button that can lack something has one place for the answer, in every omic", {
    pages <- list(lipidomics = mod_omic_design_builder_ui("d", omicGuiConfig("lipidomics")),
        metabolomics = mod_omic_design_builder_ui("d", omicGuiConfig("metabolomics")),
        transcriptomics = mod_omic_design_builder_ui("d", omicGuiConfig("transcriptomics")),
        proteomics = mod_prot_design_builder_ui("d"))
    buttons <- c("rename_sample", "bulk_rename", "add_factor", "assign_metadata", "assign_batch", "assign_tech_reps",
        "remove_samples", "add_every_pair", "add_against_reference")
    for (omic in names(pages)) {
        html <- as.character(htmltools::renderTags(pages[[omic]])$html)
        for (button in buttons) {
            expect_identical(lengths(regmatches(html, gregexpr(sprintf("id=\"d-%s_why\"", button), html))), 1L,
                info = paste(omic, button))
        }
        # the three parts a design needs come first, under their old tab values
        at <- vapply(c("1 Group labels", "2 Assign groups", "3 Comparisons", "Rename Samples"),
            function(title) regexpr(title, html, fixed = TRUE)[[1L]], integer(1))
        expect_false(is.unsorted(at), info = omic)
        for (value in c("Factors", "Assign Metadata", "Contrasts")) {
            expect_match(html, sprintf("data-value=\"%s\"", value), fixed = TRUE, info = omic)
        }
    }
})

test_that("Save Design is off for what a save would refuse, and only for that", {
    expect_identical(omicsDesignProgress(design_page_facts(rep(NA, 4)))$blocker, "No sample has a group yet.")
    some <- omicsDesignProgress(design_page_facts(c("KO", NA, "WT", NA)))
    expect_identical(some$missing, c("KO_2", "WT_2"))
    expect_match(some$blocker, "2 samples have no group: KO_2, WT_2", fixed = TRUE)
    expect_identical(omicsDesignProgress(design_page_facts(c("KO", NA, "WT", NA), omic = "transcriptomics"))$blocker,
        some$blocker)
    expect_null(omicsDesignProgress(design_page_facts())$blocker)
    expect_match(omicsDesignProgress(design_page_facts(formula_box = " "))$blocker, "formula is empty", fixed = TRUE)
})

test_that("the list names the step to do now, with its word", {
    words <- function(facts) omicsDesignStepList(facts, omicsDesignProgress(facts))$word
    none <- design_page_facts(rep(NA, 4))
    none$factors <- character()
    expect_identical(words(none), c("Do this now", "Not done", "Not done", "Optional"))
    expect_identical(words(design_page_facts(c("KO", NA, "WT", NA))), c("Done", "Do this now", "Not done", "Optional"))
    expect_identical(words(design_page_facts()), c("Done", "Done", "Do this now", "Optional"))
    expect_identical(words(design_page_facts(omic = "proteomics")), c("Done", "Done", "Optional", "Optional"))
    one <- data.frame(contrast_name = "WT.vs.KO", numerator = "WT", denominator = "KO")
    expect_identical(words(design_page_facts(contrasts = one)), c("Done", "Done", "Done", "Optional"))
})

test_that("comparisons added at once take the earlier group as reference and are not doubled", {
    pairs <- omicsDesignPairs(c("WT", "KO", "Rescue"))
    expect_identical(pairs[, 2L], c("WT", "WT", "KO"))
    expect_identical(omicsDesignPairs(c("WT", "KO", "Rescue"), "KO")[, 1L], c("WT", "Rescue"))
    empty <- data.frame(contrast_name = character(), numerator = character(), denominator = character())
    first <- omicsDesignAddComparisons(empty, pairs)
    expect_identical(first$contrast_name, c("KO.vs.WT", "Rescue.vs.WT", "Rescue.vs.KO"))
    expect_identical(omicsDesignAddComparisons(first, omicsDesignPairs(c("KO", "WT"))), first)
    expect_identical(nrow(omicsDesignAddComparisons(empty, omicsDesignPairs("WT"))), 0L)
})

test_that("bar, list, card and the shell's page state name the same step, from not ready to saved and refused", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics", "proteomics")) {
        held <- shiny::reactiveVal(design_page_facts(rep(NA, 4), omic = omic))
        data <- shiny::reactiveVal(FALSE)
        stored <- shiny::reactiveVal(NULL)
        seen <- new.env(parent = emptyenv())
        shiny::testServer(function(input, output, session) {
            user <- session$userData
            user[[paste0("omics_design_progress_", omic)]] <- function() held()
            seen$page <- registerOmicsDesignProgress(session, output, omic, prefix = "builder-",
                hasData = function() data(), saved = function() stored(), toggle = function(...) NULL)
        }, {
            look <- function() {
                session$flushReact()
                list(state = seen$page()$state, why = output[["builder-save_results_why"]],
                    bar = as.character(output[["builder-bar_status"]]$html))
            }
            now <- look()
            expect_identical(now$state, "not_ready", info = omic)
            expect_identical(now$why, "Save Design is off. This session holds no imported data. Import the data on the Import tab first.", info = omic)

            data(TRUE)
            now <- look()
            expect_identical(now$state, "incomplete", info = omic)
            expect_match(now$why, "No sample has a group yet.", fixed = TRUE, info = omic)

            held(design_page_facts(omic = omic))
            now <- look()
            expect_identical(now$state, "ready", info = omic)
            expect_identical(now$why, "", info = omic)
            expect_match(now$bar, "Not saved yet.", fixed = TRUE, info = omic)

            omicsDesignKeepRefusal("The design was not saved. The disk is full.")
            expect_identical(look()$state, "refused", info = omic)
            expect_match(as.character(output[["builder-design_card"]]$html), "The disk is full.", fixed = TRUE)

            omicsDesignKeepRefusal(NULL)
            stored(list(design_matrix = held()$design, contrasts_tbl = NULL, file = NULL))
            now <- look()
            expect_identical(now$state, "done", info = omic)
            expect_match(now$bar, "The design is saved.", fixed = TRUE, info = omic)
            expect_match(as.character(output[["builder-design_card"]]$html),
                "Design saved: 4 samples in 2 groups (KO 2, WT 2), 0 comparisons.", fixed = TRUE, info = omic)
            expect_match(as.character(output[["builder-design_steps"]]$html), "Saved, no changes since.",
                fixed = TRUE, info = omic)
        })
    }
})

test_that("closing the design window ends R once, and asks first only where entries are not saved", {
    for (unsaved in c(FALSE, TRUE)) {
        ended <- new.env(parent = emptyenv())
        ended$count <- 0L
        shiny::testServer(function(input, output, session) {
            user <- session$userData
            user$omics_design_unsaved_proteomics <- function() unsaved
            ended$end <- registerDesignAppletWindow(input, output, session,
                page = shiny::reactive(list(state = "incomplete")),
                finish = function(value) ended$count <- ended$count + 1L)
        }, {
            session$setInputs(close_window = 1L)
            expect_identical(ended$count, if (unsaved) 0L else 1L)
            if (unsaved) session$setInputs(confirm_close = 1L)
            expect_identical(ended$count, 1L)
            ended$end(NULL)
            expect_identical(ended$count, 1L)
        })
    }
})

test_that("the window asks before replacing any of the files it writes, and its last page names the folder", {
    folder <- withr::local_tempdir()
    result <- file.path(folder, "design_matrix_results.rds")
    expect_length(designAppletExistingFiles(folder, result, NULL), 0L)
    file.create(file.path(folder, "data_cln.tab"), result)
    expect_identical(designAppletExistingFiles(folder, result, NULL), c(file.path(folder, "data_cln.tab"), result))
    html <- as.character(designAppletClosingModal("Design saved", folder))
    expect_match(html, folder, fixed = TRUE)
    expect_match(as.character(designAppletClosingModal("Closed without saving")), "No file was written.", fixed = TRUE)
})

test_that("Escape means Cancel in both save-again questions: each Cancel button carries the class it looks for", {
    asked <- new.env(parent = emptyenv())
    for (verdict in c("changed", "unchanged")) {
        session <- shiny::MockShinySession$new()
        shiny::withReactiveDomain(session, runOmicsDesignResaveGate(session, verdict, later = TRUE,
            commit = function(cut) NULL, unchanged = function() NULL,
            limited = if (verdict == "unchanged") list(formula = c(from = "~ 0 + group", to = "~ group")) else
                character(),
            showModal = function(ui) asked$html <- as.character(ui)))
        expect_match(asked$html, "id=\"[^\"]*cancel_design_resave\"[^>]*msr-cancel|msr-cancel[^>]*cancel_design_resave")
    }
})

test_that("Escape in a browser presses Cancel in the save-again question, and nothing else is pressed", {
    skip_if_not_installed("shinytest2")
    skip_if_not_installed("chromote")
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_E2E_RUV_PANEL")), "browser runs only")
    head <- appAccessibilityHead()
    app <- shiny::shinyApp(
        ui = shiny::fluidPage(head, shiny::textInput("entry", "Entry", "kept")),
        server = function(input, output, session) {
            shiny::showModal(shiny::modalDialog(title = "Save the changed design?",
                footer = shiny::tagList(shiny::actionButton("cancel_design_resave", "Cancel", class = "msr-cancel"),
                    shiny::actionButton("confirm_design_resave", "Save")), easyClose = FALSE))
            shiny::observeEvent(input$cancel_design_resave, shiny::removeModal())
            shiny::exportTestValues(cancelled = input$cancel_design_resave %||% 0L,
                confirmed = input$confirm_design_resave %||% 0L)
        }, options = list(test.mode = TRUE))
    driver <- shinytest2::AppDriver$new(app)
    on.exit(driver$stop(), add = TRUE)
    driver$wait_for_js("document.querySelector('#shiny-modal .msr-cancel') !== null")
    driver$run_js("document.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', bubbles: true}))")
    driver$wait_for_idle()
    values <- driver$get_values(export = TRUE)$export
    expect_identical(as.integer(values$cancelled), 1L)
    expect_identical(as.integer(values$confirmed), 0L)
    expect_identical(driver$get_value(input = "entry"), "kept")
})

test_that("a press that lacks something is answered beside the button, and the button stays usable", {
    held <- list(groups = shiny::reactiveVal(character()), design_matrix = shiny::reactiveVal(
        data.frame(Run = design_page_runs, group = NA_character_, replicates = NA_integer_)),
        removed_samples = shiny::reactiveVal(character()), contrasts = shiny::reactiveVal(NULL),
        factors = shiny::reactiveVal(c("WT", "KO")))
    shiny::testServer(function(input, output, session) {
        registerOmicsDesignGuidance(input, output, session, held)
    }, {
        session$setInputs(assign_metadata = 1L)
        expect_match(output$assign_metadata_why, "Nothing was assigned", fixed = TRUE)
        session$setInputs(selected_runs = "KO_1", factor1_select = "KO")
        expect_identical(output$assign_metadata_why, "")
        session$setInputs(add_every_pair = 1L)
        expect_match(output$add_every_pair_why, "at least two groups", fixed = TRUE)
    })
    html <- as.character(htmltools::renderTags(mod_prot_design_builder_ui("d"))$html)
    expect_false(grepl("data-omic-why=\"d-assign_metadata\"", html, fixed = TRUE))
})

# A page with every entry made, for the states after a save. `run` gets the look and the parts to change.
design_page_saved <- function(run, omic = "lipidomics", unsaved = function() FALSE) {
    held <- shiny::reactiveVal(design_page_facts(omic = omic))
    stored <- shiny::reactiveVal(list(design_matrix = design_page_facts()$design, contrasts_tbl = NULL, file = NULL))
    seen <- new.env(parent = emptyenv())
    shiny::testServer(function(input, output, session) {
        user <- session$userData
        user[[paste0("omics_design_progress_", omic)]] <- function() held()
        user[[paste0("omics_design_unsaved_", omic)]] <- unsaved
        seen$page <- registerOmicsDesignProgress(session, output, omic, prefix = "builder-",
            hasData = function() TRUE, saved = function() stored(), toggle = function(...) NULL)
    }, {
        look <- function() {
            session$flushReact()
            html <- function(id) paste(as.character(output[[id]]$html), collapse = "")
            list(state = seen$page()$state, bar = html("builder-bar_status"), card = html("builder-design_card"),
                steps = html("builder-design_steps"))
        }
        look()
        run(look, held, stored)
    })
}

test_that("entries changed after a save are not said to be saved", {
    design_page_saved(function(look, held, stored) {
        now <- look()
        expect_identical(now$state, "ready")
        expect_match(now$bar, "Changes since the last save are not saved.", fixed = TRUE)
        expect_match(now$steps, "Changes are not saved yet.", fixed = TRUE)
    }, unsaved = function() TRUE)
})

test_that("a changed entry answers the refusal that stood; the same entry read again does not", {
    design_page_saved(function(look, held, stored) {
        omicsDesignKeepRefusal("The design was not saved. The disk is full.")
        held(design_page_facts())
        expect_identical(look()$state, "refused")
        held(design_page_facts(c("KO", "KO", "WT", "KO")))
        expect_identical(look()$state, "done")
    })
})

test_that("a step that failed after the save is not headed as a design that was not saved", {
    design_page_saved(function(look, held, stored) {
        stored(NULL)
        suppressWarnings(omicsDesignSaveFailed("boom", stored = TRUE))
        now <- look()
        expect_match(now$card, "The design was saved; a step after saving failed", fixed = TRUE)
        expect_false(grepl("The design was not saved|Not done", paste(now$card, now$bar)))
        expect_false(grepl("Not saved yet.", now$steps, fixed = TRUE))
        omicsDesignKeepRefusal(NULL)
        omicsDesignSaveFailed("boom")
        expect_match(look()$card, "The design was not saved", fixed = TRUE)
    })
})

test_that("files left behind are never said to be saved, until a write succeeds", {
    design_page_saved(function(look, held, stored) {
        workflow <- new.env(parent = emptyenv())
        noteProtDesignFilesBehind(workflow, TRUE)
        now <- look()
        expect_identical(now$state, "refused")
        expect_match(now$bar, "could not be updated", fixed = TRUE)
        expect_match(now$card, "The design files were not updated", fixed = TRUE)
        expect_match(now$steps, "Changes are not saved yet.", fixed = TRUE)
        # an edit does not answer it: the file still holds the old comparisons
        held(design_page_facts(c("KO", "KO", "WT", "KO")))
        expect_identical(look()$state, "refused")
        noteProtDesignFilesBehind(workflow, FALSE)
        expect_identical(look()$state, "done")
    }, omic = "proteomics")
})

test_that("a save whose files cannot be written says so, in the shared commit and in proteomics'", {
    testthat::local_mocked_bindings(
        compareOmicsDesignResult = function(...) "unchanged", omicsDesignCompared = function(...) NULL,
        omicsDesignLaterStates = function(...) "later", omicsDesignFormulaChange = function(...) NULL,
        resolveWorkflowOwnedValue = function(value, ...) value, runOmicsDesignUnchangedSave = function(...) TRUE,
        runOmicsDesignResaveGate = function(session, verdict, later, commit, unchanged, ...) unchanged(),
        writeOmicsDesignArtifacts = function(...) stop("the file is open in another program"),
        persistProtDesignBuilderArtifacts = function(...) stop("the file is open in another program"))
    design_page_saved(function(look, held, stored) {
        suppressWarnings(runOmicsDesignCommit(list(data_cln = NULL), list(state_manager = NULL, column_mapping = NULL),
            list(source_dir = tempdir()), NULL, omicGuiConfig("lipidomics")))
        expect_identical(look()$state, "refused")
        omicsDesignKeepBehind(NULL)
        expect_identical(look()$state, "done")
        writeProtDesignFilesOrNote(list(), new.env(parent = emptyenv()), tempdir())
        expect_match(look()$card, "The design files were not updated", fixed = TRUE)
    })
})

test_that("what is compared with the saved design is what Save writes: types filled in, blank samples gone", {
    design <- data.frame(Run = c(design_page_runs, "blank_1", "QC_1"), group = c("KO", "KO", "WT", "WT", NA, "WT"))
    unsaved <- function(now, saved) omicsDesignUnsavedEntries(list(design_matrix = function() now,
        removed_samples = function() character(), factors = function() c("WT", "KO"), contrasts = function() NULL,
        renames = function() list(), formula = function() "~ 0 + group"), list(design_matrix = saved))
    for (answer in list(c(NA, NA, NA, NA, "blank", "qc"), c(NA, NA, NA, NA, "blank", "sample"))) {
        now <- transform(design, sample_role = answer)
        saved <- settleOmicsSampleRoles(now)$design
        expect_false(unsaved(now, saved))
    }
    now <- transform(design, sample_role = c(NA, NA, NA, NA, "blank", "qc"))
    saved <- settleOmicsSampleRoles(now)$design
    # a type changed after the save, either way, is a change
    expect_true(unsaved(transform(now, sample_role = c(NA, NA, NA, NA, "blank", "sample")), saved))
    expect_true(unsaved(transform(now, sample_role = c("qc", NA, NA, NA, "blank", "qc")), saved))
    expect_true(unsaved(design[design$Run != "blank_1", ], saved))
})

# The frame's page over a bus of its own, as the app registers it.
design_page_frame <- function(workflow, omic, run, facts = design_page_facts(omic = omic), paths = list()) {
    shiny::testServer(function(input, output, session) {
        user <- session$userData
        user[[paste0("omics_design_progress_", omic)]] <- function() facts
        registerOmicsDesignFrame(session, output, workflow, paths, omicGuiConfig(omic))
    }, {
        session$flushReact()
        run(session, output)
    })
}

test_that("an imported table is not a saved design, and a control list edited after a save is not saved", {
    workflow <- new.env(parent = emptyenv())
    workflow$data_tbl <- data.frame(x = 1)
    workflow$design_matrix <- design_page_facts()$design
    workflow$ruv_control_list <- c("L1", "L2")
    bar <- function(typed) {
        seen <- new.env(parent = emptyenv())
        design_page_frame(workflow, "lipidomics", function(session, output) {
            session$setInputs(ruv_control_list = typed)
            seen$bar <- paste(as.character(output[["builder-bar_status"]]$html), collapse = "")
        })
        seen$bar
    }
    expect_match(bar("L1\nL2"), "Not saved yet.", fixed = TRUE)
    workflow$tab_status <- list(design_matrix = "complete")
    expect_match(bar("L1\nL2"), "The design is saved.", fixed = TRUE)
    expect_match(bar("L1\nL3"), "Changes since the last save are not saved.", fixed = TRUE)
})

test_that("the note on several files names the assays the app holds by reference, and is absent with one", {
    note <- function(tables) {
        root <- withr::local_tempdir()
        workflow <- omicsTestOwner(experiment_paths = list(source_dir = root))
        session <- shiny::MockShinySession$new()
        shiny::withReactiveDomain(session, setWorkflowOmicsBusTables(workflow, "data_tbl", tables))
        expect_true(isSavedWorkflowReference(workflow$data_tbl))
        seen <- new.env(parent = emptyenv())
        design_page_frame(workflow, "lipidomics", function(session, output) {
            seen$note <- paste(as.character(output$multi_assay_note$html), collapse = "")
        })
        seen$note
    }
    assay <- data.frame(lipid_id = c("L1", "L2"), S1 = c(1, 2))
    expect_match(note(list(pos = assay, neg = assay)), "all your files: pos and neg.", fixed = TRUE)
    expect_identical(note(list(pos = assay)), "")
})

test_that("the design window asks before it replaces a file, and writes only after the answer", {
    folder <- withr::local_tempdir()
    file.create(file.path(folder, "design_matrix.tab"))
    wrote <- new.env(parent = emptyenv())
    wrote$count <- 0L
    saved <- shiny::reactiveVal(NULL)
    testthat::local_mocked_bindings(
        createDIASessionOwner = function(...) NULL, initializeDIANativeImport = function(...) NULL,
        withDIAStateScope = function(owner, fn) fn(), applyProtImportResultToWorkflow = function(...) NULL,
        registerProtDesignBuilderModule = function(...) saved, getDIAReactiveReference = function(value) value(),
        registerOmicsDesignProgress = function(...) shiny::reactive(list(state = "ready")),
        writeDesignAppletResult = function(...) wrote$count <- wrote$count + 1L,
        registerDesignAppletWindow = function(...) function(value) NULL)
    server <- designAppletServer(list(config_list = list()), folder, file.path(folder, "result.rds"), folder,
        new.env(parent = emptyenv()))
    shiny::testServer(server, {
        saved(list(contrasts_tbl = NULL))
        session$flushReact()
        expect_identical(wrote$count, 0L)
        session$setInputs(confirm_replace = 1L)
        expect_identical(wrote$count, 1L)
    })
})

test_that("a refusal that follows the files notice is what the bar and card show", {
    design_page_saved(function(look, held, stored) {
        noteProtDesignFilesBehind(new.env(parent = emptyenv()), TRUE)
        omicsDesignKeepRefusal("The design was not saved. The disk is full.")
        now <- look()
        expect_match(now$bar, "The disk is full.", fixed = TRUE)
        expect_match(now$card, "The design was not saved", fixed = TRUE)
        expect_false(grepl("could not be updated|were not updated", paste(now$bar, now$card)))
        # the files are still behind once the refusal is answered
        omicsDesignKeepRefusal(NULL)
        expect_match(look()$card, "The design files were not updated", fixed = TRUE)
    }, omic = "proteomics")
})

test_that("new data take the files notice away, in the order a real import runs", {
    workflow <- shiny::reactiveValues(data_tbl = data.frame(x = 1), design_matrix = design_page_facts()$design,
        tab_status = list(setup_import = "complete", design_matrix = "complete"))
    design_page_frame(workflow, "proteomics", function(session, output) {
        card <- function() {
            session$flushReact()
            paste(as.character(output[["builder-design_card"]]$html), collapse = "")
        }
        noteProtDesignFilesBehind(workflow, TRUE)
        expect_match(card(), "The design files were not updated", fixed = TRUE)
        # the restart clears the held design before the import says anything about it
        restartOmicAnalysis(workflow, omicGuiConfig("proteomics"))
        showOmicsDesignDataPending(workflow, notify = function(...) NULL)
        expect_false(grepl("were not updated", card(), fixed = TRUE))
    })
})

test_that("a loaded session takes the files notice away only where the files hold the loaded design", {
    folder <- withr::local_tempdir()
    design <- design_page_facts()$design
    contrasts <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT")
    write <- function(design, contrasts, formula = "~ 0 + group") {
        utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
        writeLines(contrasts, file.path(folder, "contrast_strings.tab"))
        writeLines(c("[deAnalysisParameters]", paste("formula_string =", formula)), file.path(folder, "config.ini"))
        unlink(file.path(folder, OMICS_DESIGN_CONTROL_LIST_FILE))
    }
    workflow <- shiny::reactiveValues(data_tbl = data.frame(x = 1), design_matrix = design, contrasts_tbl = contrasts,
        config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
    design_page_frame(workflow, "proteomics", paths = list(source_dir = folder), run = function(session, output) {
        card <- function() {
            session$flushReact()
            paste(as.character(output[["builder-design_card"]]$html), collapse = "")
        }
        other <- design
        other$group[[1L]] <- "WT"
        loads <- list(function() workflow$native_session_restored <- Sys.time(),
            function() workflow$design_session_loaded <- list(at = Sys.time()))
        differing <- list(design = function() write(other, contrasts$contrasts),
            comparisons = function() write(design, "groupWT-groupKO"),
            formula = function() write(design, contrasts$contrasts, "~ group"),
            controls = function() writeLines("L1", file.path(folder, OMICS_DESIGN_CONTROL_LIST_FILE)),
            missing = function() unlink(file.path(folder, "design_matrix.tab")))
        for (load in loads) {
            for (name in names(differing)) {
                write(design, contrasts$contrasts)
                differing[[name]]()
                noteProtDesignFilesBehind(workflow, TRUE)
                card()
                Sys.sleep(0.01)
                load()
                expect_match(card(), "The design files were not updated", fixed = TRUE, info = name)
            }
            write(design, contrasts$contrasts)
            Sys.sleep(0.01)
            load()
            expect_false(grepl("were not updated", card(), fixed = TRUE))
        }
    })
})

test_that("the next line does not ask for a comparison that is already there", {
    one <- data.frame(contrast_name = "WT.vs.KO", numerator = "WT", denominator = "KO")
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        for (contrasts in list(NULL, one)) {
            workflow <- new.env(parent = emptyenv())
            workflow$data_tbl <- data.frame(x = 1)
            design_page_frame(workflow, omic, function(session, output) NULL,
                facts = design_page_facts(contrasts = contrasts, omic = omic))
            facts <- workflow$page_states$design_matrix
            text <- omicNextStepTexts()[[omicNextStepKey(omic, NULL, "design_matrix", facts$state, facts)]]$text
            expect_identical(grepl("add at least one comparison", text, fixed = TRUE), is.null(contrasts), info = omic)
        }
    }
})

test_that("Assign answers with one line: how many samples and which group, for as long as that holds", {
    state <- list(groups = shiny::reactiveVal(character()), design_matrix = shiny::reactiveVal(
        data.frame(Run = design_page_runs, factor1 = NA_character_, factor2 = NA_character_, factor3 = NA_character_,
            group = NA_character_, replicates = NA_integer_)),
        removed_samples = shiny::reactiveVal(character()), contrasts = shiny::reactiveVal(NULL),
        factors = shiny::reactiveVal(c("WT", "KO")), assigned = shiny::reactiveVal(NULL),
        selected_runs_clear = shiny::reactiveVal(FALSE), factor_selects_clear = shiny::reactiveVal(FALSE))
    shiny::testServer(function(input, output, session) {
        registerOmicsDesignEdits(input, session, state, list(assign_metadata = applyOmicsDesignMetadataAssignment))
        registerOmicsDesignGuidance(input, output, session, state)
    }, {
        session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", factor2_select = "",
            factor3_select = "", assign_metadata = 1L)
        expect_identical(output$assign_metadata_done, "Assigned 2 samples to group KO.")
        session$setInputs(selected_runs = "WT_1", factor1_select = "WT", assign_metadata = 2L)
        expect_identical(output$assign_metadata_done, "Assigned 1 sample to group WT.")
        # a press that assigns nothing takes the line away
        session$setInputs(factor1_select = "", assign_metadata = 3L)
        expect_identical(output$assign_metadata_done, "")
        # a successful Assign empties both boxes: a second press must not leave both lines standing
        session$setInputs(selected_runs = "WT_2", factor1_select = "WT", assign_metadata = 4L)
        session$setInputs(selected_runs = character(), factor1_select = "")
        session$setInputs(assign_metadata = 5L)
        expect_match(output$assign_metadata_why, "Nothing was assigned", fixed = TRUE)
        expect_identical(output$assign_metadata_done, "")
        session$setInputs(selected_runs = "WT_1", factor1_select = "WT", assign_metadata = 6L)
        design <- state$design_matrix()
        design$group <- NA_character_
        state$design_matrix(design)
        session$flushReact()
        expect_identical(output$assign_metadata_done, "")
    })
    for (html in list(mod_omic_design_builder_ui("d", omicGuiConfig("lipidomics")), mod_prot_design_builder_ui("d"))) {
        expect_match(as.character(htmltools::renderTags(html)$html), "id=\"d-assign_metadata_done\"", fixed = TRUE)
    }
})

test_that("the group whose label was added first is the reference, whatever the table's order", {
    expect_identical(omicsDesignOrderGroups(c("KO", "WT"), c("WT", "KO")), c("WT", "KO"))
    expect_identical(omicsDesignPairs(c("WT", "KO")), cbind("KO", "WT"))
    expect_identical(omicsDesignOrderGroups(c("KO_drug", "WT_drug", "KO_dmso", "WT_dmso"), c("WT", "KO", "dmso", "drug")),
        c("WT_dmso", "WT_drug", "KO_dmso", "KO_drug"))
    expect_identical(omicsDesignOrderGroups(c("b", "a"), character()), c("b", "a"))
})

test_that("both builder pages say that pairs are not modelled and what entering the pair as batch costs", {
    for (html in list(mod_omic_design_builder_ui("d", omicGuiConfig("transcriptomics")), mod_prot_design_builder_ui("d"))) {
        page <- as.character(htmltools::renderTags(html)$html)
        expect_match(page, "Pairs (for example the same patient before and after) are not modelled.", fixed = TRUE)
        expect_match(page, "one residual degree of freedom for each pair after the first", fixed = TRUE)
    }
})

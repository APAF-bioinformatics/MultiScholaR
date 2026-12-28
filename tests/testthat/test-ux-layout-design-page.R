# The Design page's layout (all omics) and the stand-alone design window: one reason per button, the three parts with
# their words, Save Design off with its reason, and closing the window.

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
        "remove_samples")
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
    expect_null(omicsDesignProgress(design_page_facts(c("KO", NA, "WT", NA), omic = "transcriptomics"))$blocker)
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
    })
    html <- as.character(htmltools::renderTags(mod_prot_design_builder_ui("d"))$html)
    expect_false(grepl("data-omic-why=\"d-assign_metadata\"", html, fixed = TRUE))
})

# The frame's page over a bus of its own, as the app registers it.
design_page_frame <- function(workflow, omic, run, facts = design_page_facts(omic = omic)) {
    shiny::testServer(function(input, output, session) {
        user <- session$userData
        user[[paste0("omics_design_progress_", omic)]] <- function() facts
        registerOmicsDesignFrame(session, output, workflow, list(), omicGuiConfig(omic))
    }, {
        session$flushReact()
        run(session, output)
    })
}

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

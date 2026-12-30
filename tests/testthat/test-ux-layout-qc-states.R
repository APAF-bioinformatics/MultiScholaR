# What the Quality control page says, and which buttons it offers, in the states a user reaches: the module server on a
# reactive bus, as the app runs it.
library(testthat)

qsPlain <- function(x) {
    if (is.list(x)) x <- x$html
    trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(as.character(x), collapse = " "))))
}

# Three KO and three WT samples, two assays of seven rows; feature F stands on two rows of each.
qsObject <- function(groups = rep(c("KO", "WT"), each = 3), roles = NULL) {
    runs <- paste0("S", 1:6)
    one <- function(shift) {
        v <- rbind(A = c(100, 110, 120, 130, 140, 150), B = c(200, NA, NA, NA, NA, 210), C = c(NA, NA, NA, 300, 310, NA),
            D = c(5, 6, 5, 500, 510, 520), E = c(1, 1, 1, 1, 1, 1), F = c(400, 410, 420, 430, 440, 450),
            F2 = c(40, 41, NA, 43, 44, 45)) + shift
        t <- data.frame(lipid_id = c("A", "B", "C", "D", "E", "F", "F"), lipid = c("A", "B", "C", "D", "E", "F", "F"), v,
            check.names = FALSE, row.names = NULL)
        names(t)[3:8] <- runs
        t
    }
    design <- data.frame(Run = runs, group = groups, tech_rep_group = runs)
    design$sample_role <- roles
    createLipidomicsAssayData(lipid_data = list(Pos = one(0), Neg = one(3)), design_matrix = design,
        lipid_id_column = "lipid_id", annotation_id_column = "lipid", sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", database_identifier_type = "lipid_id", internal_standard_regex = "",
        args = list())
}

# Runs `body(page)` against the lipid page. `page` presses, undoes and reads as a user does.
qsServer <- function(object, body, running = NULL) {
    frame <- parent.frame()
    # the owner is closed at the end of the test, outside any reactive context
    withr::local_options(shiny.suppressMissingContextError = TRUE, .local_envir = frame)
    env <- do.call(shiny::reactiveValues, list(config_list = list(qc = list(mode = "x")), design_matrix = object@design_matrix,
        tab_status = list(setup_import = "complete", design_matrix = "complete", quality_control = "pending",
            normalization = "disabled")))
    shiny::isolate(omicsTestOwner(object, "lipid_raw_data_s4", workflow = env, omic_type = "lipidomics",
        env = frame))
    titles <- omicQcPageSteps(omicGuiConfig("lipidomics"))
    shiny::testServer(function(input, output, session) {
        session$userData$trigger <- shiny::reactiveVal(TRUE)
        if (!is.null(running)) {
            session$userData$workflow_steps <- list(list(label = "Intensity filter step",
                active = function() list(operation = running), queued_saves = function() FALSE))
            session$userData$workflow_steps_changed <- shiny::reactiveVal(0L)
        }
        omicGuiComponentServer("lipid_qc", "qc", list(workflow_data = env, experiment_paths = list(),
            omic_type = "lipidomics", experiment_label = "t", qc_trigger = session$userData$trigger, selected_tab = NULL))
    }, {
        session$flushReact()
        session$setInputs(`qc-intensity-min_values_per_group` = 2, `qc-intensity-min_groups` = 1,
            `qc-intensity-intensity_cutoff_percentile` = 1, `qc-intensity-proportion_below_cutoff` = 0.5)
        presses <- new.env()
        set <- function(id, value) do.call(session$setInputs, stats::setNames(list(value), paste0("qc-", id)))
        press <- function(id) {
            presses[[id]] <- (presses[[id]] %||% 0L) + 1L
            set(id, presses[[id]])
            session$elapse(1200)
        }
        read <- function(id) output[[paste0("qc-", id)]]
        body(list(env = env, set = set, press = press,
            undo = function(id) {
                press(id)
                press(paste0(id, "_confirm"))
            },
            why = function(id) {
                session$elapse(1200)
                read(paste0(id, "_why"))
            },
            card = function(tab) qsPlain(read(paste0(tab, "-card"))),
            bar = function(tab) qsPlain(read(paste0(tab, "-bar_status"))),
            open = function(tab) {
                session$elapse(1200)
                set("lipid_qc_tabs", titles$title[match(paste0("omic_qc_", tab), titles$component)])
                session$elapse(1200)
            },
            line = function() {
                session$elapse(1200)
                facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
                    normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character(),
                    page = "quality_control")
                omicNextStep("lipidomics", "LIPIDOMICS", c(facts, shiny::isolate(env$page_states$quality_control)))
            },
            steps = function() {
                session$elapse(1200)
                html <- paste(as.character(read("qc_steps")$html), collapse = "")
                json <- regmatches(html, regexpr("\\[.*\\]", html))
                jsonlite::fromJSON(gsub("&quot;", "\"", json))
            }))
    })
}

test_that("groups are counted by their declared sample type, in the sentence and for the button", {
    qsServer(qsObject(rep(c("Pool_KO", "Pool_WT"), each = 3), rep("sample", 6)), function(page) {
        expect_identical(page$why("intensity-apply_filter"), "")
    })
    qsServer(qsObject(c("KO", "KO", "WT", "WT", "QC", "QC"), rep(c("sample", "qc"), c(4, 2))), function(page) {
        page$set("intensity-min_groups", 3)
        expect_match(page$why("intensity-apply_filter"), "Groups required must be a whole number from 1 to 2", fixed = TRUE)
        expect_match(page$bar("intensity"), "^Not ready Correct the number")
    })
})

test_that("duplicates are reported on the card, the bar and the next line", {
    qsServer(qsObject(), function(page) {
        page$open("duplicates")
        expect_match(page$line()$text, "press Detect Duplicates", fixed = TRUE)
        page$press("duplicates-detect_duplicates")
        said <- "IDs occur more than once."
        expect_match(page$card("duplicates"), said, fixed = TRUE)
        expect_match(page$bar("duplicates"), paste(said, "Press Resolve Duplicates."), fixed = TRUE)
        expect_match(page$line()$text, paste(said, "Press Resolve Duplicates."), fixed = TRUE)
        page$press("duplicates-resolve_duplicates")
        expect_match(page$card("duplicates"), "the row measured in the most design samples", fixed = TRUE)
    })
})

test_that("RNA's next line drops the duplicate advice once duplicates are known", {
    facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character(), page = "quality_control")
    steps <- omicQcPageSteps(omicGuiConfig("transcriptomics"))
    line <- function(list, open, ...) {
        omicNextStep("transcriptomics", "TRANSCRIPTOMICS", c(facts, omicQcPageValue(list, open, TRUE, ...)))
    }
    history <- c("initial", "trx_raw_data_s4")
    listing <- omicQcStepList(steps, history)
    expect_match(line(listing, "Duplicate Genes")$text, "press Detect Duplicates", fixed = TRUE)
    expect_identical(listing$status[1:2], c("now", "optional"))
    expect_match(line(listing, "Expression Filter")$text, "press Detect Duplicates", fixed = TRUE)
    expect_identical(line(listing, "Expression Filter")$button, "Open step 1: Duplicate Genes")
    none <- omicQcStepList(steps, history, nothing = "omic_qc_duplicates")
    expect_identical(none$status[1:2], c("optional", "now"))
    expect_false(grepl("duplicate", line(none, "Expression Filter", none = TRUE)$text, ignore.case = TRUE))
    found <- omicQcStepList(steps, history, first = "omic_qc_duplicates")
    expect_identical(found$status[1:2], c("now", "optional"))
    told <- line(found, "Expression Filter", found = "3 IDs occur more than once.")
    expect_match(told$text, "3 IDs occur more than once. Press Resolve Duplicates.", fixed = TRUE)
    expect_identical(told$button, "Open step 1: Duplicate Genes")
    after <- omicQcStepList(steps, c(history, "trx_duplicates_resolved"))
    expect_false(grepl("duplicate", line(after, "Expression Filter")$text))
})

test_that("a tab without the button the next line names offers the way there", {
    qsServer(qsObject(), function(page) {
        page$open("samples")
        expect_match(page$line()$text, "press Apply Filter", fixed = TRUE)
        expect_identical(page$line()$button, "Open step 1: Intensity Filter")
    })
})

test_that("the finish card counts the table as it is after a later step", {
    qsServer(qsObject(), function(page) {
        page$press("intensity-apply_filter")
        page$press("s4_finalize-finalize_qc")
        expect_match(page$card("s4_finalize"), "6 samples", fixed = TRUE)
        page$press("samples-check_samples")
        page$set("samples-samples_to_remove", "S1")
        page$press("samples-remove_samples")
        expect_match(page$card("s4_finalize"), "5 samples", fixed = TRUE)
    })
})

test_that("after undoing a step made after the finish, list, next line and card all ask for Finalise", {
    qsServer(qsObject(), function(page) {
        page$press("intensity-apply_filter")
        page$press("s4_finalize-finalize_qc")
        page$press("duplicates-resolve_duplicates")
        page$undo("duplicates-revert_duplicates")
        page$open("finalize")
        steps <- page$steps()
        expect_identical(steps$state[[5L]], "now")
        expect_match(page$line()$text, "press Finalise QC", fixed = TRUE)
        expect_match(page$card("s4_finalize"), "not finished", fixed = TRUE)
        expect_match(page$card("s4_finalize"), "Press Finalise QC again", fixed = TRUE)
    })
})

test_that("the Undone card stands on the tab whose step was undone, and on no other", {
    qsServer(qsObject(), function(page) {
        page$press("intensity-apply_filter")
        page$press("duplicates-resolve_duplicates")
        page$undo("duplicates-revert_duplicates")
        expect_match(page$card("duplicates"), "^Undone")
        page$undo("duplicates-revert_duplicates")
        expect_match(page$card("intensity"), "^Undone")
        expect_false(grepl("Undone", page$card("duplicates")))
    })
})

test_that("a removal that would be refused is said before the press, and a refused one names Remove", {
    qsServer(qsObject(), function(page) {
        page$press("samples-check_samples")
        page$set("samples-samples_to_remove", c("S1", "S2", "S3"))
        expect_match(page$why("samples-remove_samples"), "no sample in the group KO", fixed = TRUE)
        page$set("samples-samples_to_remove", "S1")
        expect_identical(page$why("samples-remove_samples"), "")
        page$set("samples-samples_to_remove", c("S1", "S2", "S3"))
        page$press("samples-remove_samples")
        page$open("samples")
        expect_match(page$card("samples"), "was not done", fixed = TRUE)
        expect_match(page$line()$text, "choose other samples, then press Remove 3 samples.", fixed = TRUE)
        page$press("samples-check_samples")
        expect_false(grepl("was not done", page$card("samples")))
        expect_false(grepl("read why", page$line()$text))
    })
})

test_that("a new import forgets the failed step", {
    qsServer(qsObject(), function(page) {
        page$press("samples-check_samples")
        page$set("samples-samples_to_remove", c("S1", "S2", "S3"))
        page$press("samples-remove_samples")
        restartOmicAnalysis(page$env, omicGuiConfig("lipidomics"))
        page$env$state_manager$saveState("lipid_raw_data_s4", qsObject(), list(), "a new import")
        page$env$tab_status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "pending",
            normalization = "disabled")
        page$open("samples")
        expect_false(grepl("was not done", page$card("samples")))
        expect_false(grepl("read why", page$line()$text))
    })
})

test_that("two removals: the card names what one press of Revert brings back", {
    qsServer(qsObject(), function(page) {
        page$press("samples-check_samples")
        for (sample in c("S1", "S4")) {
            page$set("samples-samples_to_remove", sample)
            page$press("samples-remove_samples")
        }
        expect_match(page$card("samples"), "One press of Revert brings back: S1, S4.", fixed = TRUE)
        page$undo("samples-revert_samples")
        meta <- omicGuiConfig("lipidomics")$binding$read_metadata(shiny::isolate(page$env$state_manager))
        expect_identical(nrow(meta$design_matrix), 6L)
    })
})

test_that("a removal, a filter and a second removal: the card promises only what one Revert brings back", {
    qsServer(qsObject(), function(page) {
        page$press("samples-check_samples")
        page$set("samples-samples_to_remove", "S1")
        page$press("samples-remove_samples")
        page$press("intensity-apply_filter")
        page$press("samples-check_samples")
        page$set("samples-samples_to_remove", "S4")
        page$press("samples-remove_samples")
        expect_match(page$card("samples"), "One press of Revert brings back: S4.", fixed = TRUE)
        page$undo("samples-revert_samples")
        expect_match(page$card("samples"), "Undone. The table now has 5 samples.", fixed = TRUE)
    })
})

test_that("a filter that leaves nothing is not an ordinary Done", {
    qsServer(qsObject(), function(page) {
        page$set("intensity-intensity_cutoff_percentile", 100)
        page$set("intensity-proportion_below_cutoff", 0)
        page$press("intensity-apply_filter")
        expect_match(page$card("intensity"), "removed every lipid", fixed = TRUE)
        expect_match(page$bar("intensity"), "^Nothing left")
        expect_match(page$line()$text, "Press Revert (Intensity Filter)", fixed = TRUE)
        expect_match(page$why("s4_finalize-finalize_qc"), "left nothing", fixed = TRUE)
        expect_identical(page$steps()$state[[1L]], "now")
    })
})

test_that("a session finished without saying how reads Not recorded", {
    steps <- omicQcPageSteps(omicGuiConfig("lipidomics"))
    listing <- omicQcStepList(steps, c("initial", "lipid_raw_data_s4", "lipid_correlation_filtered"), finished = TRUE)
    expect_identical(listing$status[1:2], c("not_recorded", "not_recorded"))
    expect_identical(unname(omicStepWords()["not_recorded"]), "Not recorded")
})

test_that("a running step and a normalised table turn Apply Filter off with their reason", {
    qsServer(qsObject(), function(page) {
        expect_match(page$why("intensity-apply_filter"), "is still running", fixed = TRUE)
    }, running = "lipid_qc_other")
    qsServer(qsObject(), function(page) {
        page$env$state_manager$saveState("lipid_correlation_filtered", qsObject(), list(), "as a loaded session")
        page$env$state_update_trigger <- Sys.time()
        expect_match(page$why("intensity-apply_filter"), "already been normalised", fixed = TRUE)
        # the button is off: no step card says Ready or asks for the press, and the reason starts with a capital
        expect_match(page$why("intensity-apply_filter"), "^Apply Filter is off\\. Quality-control")
        expect_identical(page$bar("intensity"), "Not ready")
        expect_false(grepl("press Apply Filter", page$card("intensity"), fixed = TRUE))
        page$open("s4_finalize")
        expect_match(page$why("s4_finalize-finalize_qc"), "^Finalise QC is off\\. Quality-control")
        expect_identical(page$bar("s4_finalize"), "Not ready")
    })
})

test_that("the plot's box opens with a figure, and the filter's card names the pooled samples", {
    seen <- new.env()
    seen$conditions <- logical()
    testthat::local_mocked_bindings(toggle = function(id, condition, ...) {
        if (identical(id, "plot_box")) seen$conditions <- c(seen$conditions, condition)
    }, .package = "shinyjs")
    qsServer(qsObject(c("KO", "KO", "WT", "WT", "Pool", "Pool"), rep(c("sample", "pooled"), c(4, 2))), function(page) {
        page$press("intensity-apply_filter")
        expect_match(page$card("intensity"), "Pooled or QC samples not counted by this filter: 2 (S5, S6)", fixed = TRUE)
    })
    expect_true(any(seen$conditions))
})

test_that("Running is set from the browser for the filter, the resolution, the removal and the finish", {
    html <- as.character(omicQcTabsetUi(shiny::NS("qc"), omicGuiConfig("lipidomics"), "lipidomics"))
    for (id in c("apply_filter", "resolve_duplicates", "remove_samples", "finalize_qc")) {
        expect_match(html, sprintf("[id$=-%s].msr-pressed", id), fixed = TRUE)
    }
    expect_match(html, "finalize_without_filter", fixed = TRUE)
})

test_that("the finish's running flag draws what reads it again", {
    shiny::testServer(function(input, output, session) {}, {
        session$userData$workflow_steps <- list(list(label = "x", active = function() list(operation = "lipid_x"),
            queued_saves = function() FALSE))
        session$userData$workflow_steps_changed <- shiny::reactiveVal(0L)
        watch <- shiny::reactive(omicQcFinalising(session, "lipid"))
        expect_false(shiny::isolate(watch()))
        omicQcSetFinalising(session, "lipid", TRUE)
        session$flushReact()
        expect_true(shiny::isolate(watch()))
    })
})

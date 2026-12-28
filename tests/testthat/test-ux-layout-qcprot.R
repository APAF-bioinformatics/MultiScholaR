# The proteomics Quality control page on the shared page parts: the frame of each step, the step list, the next line,
# the buttons' state and the two lines that say what a filter will keep. Synthetic values only.
library(testthat)

qcRoutes <- c("DIA", "DIA_LIMPA", "TMT", "LFQ")

# The facts of the Quality control page beside what the page hands over.
qcNextLine <- function(route, hand, design = "complete") {
    tabs <- omicPageTabs("proteomics")
    keys <- vapply(tabs, `[[`, character(1), "status_key")
    status <- stats::setNames(as.list(c("complete", design, "pending", rep("disabled", length(keys) - 3L))), keys)
    facts <- list(tab_status = status, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    omicNextStep("proteomics", route, c(facts, list(page = "quality_control"), hand))
}

test_that("every button of every step has one sentence, one bar and a Details fold", {
    count <- function(html, pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
    for (route in qcRoutes) {
        steps <- protQcRouteSteps(route)
        html <- paste(as.character(mod_prot_qc_peptide_ui("peptide_qc", workflowType = route)),
            as.character(mod_prot_qc_protein_ui("protein_qc", workflow_type = route)), collapse = "")
        if (!any(startsWith(names(steps), "peptide_qc-"))) {
            html <- as.character(mod_prot_qc_protein_ui("protein_qc", workflow_type = route))
        }
        for (step in steps) {
            for (part in c(step$apply, step$undo)) {
                id <- paste0(step$key, "-", part)
                expect_identical(count(html, sprintf("id=\"%s\"", id)), 1L, info = paste(route, id))
                expect_identical(count(html, sprintf("data-omic-why=\"%s\"", id)), 1L, info = paste(route, id))
            }
        }
        expect_identical(count(html, "class=\"omic-bar\""), length(steps), info = route)
        expect_gte(count(html, "<summary>Details</summary>"), length(steps))
        expect_identical(count(html, "class=\"omic-substeps\""), length(unique(sub("-.*", "", names(steps)))),
            info = route)
    }
})

test_that("the step list and the next line name the same step after each step of every route", {
    for (route in qcRoutes) {
        steps <- protQcRouteSteps(route)
        saved <- vapply(steps, `[[`, "", "state")
        needed <- protQcNeededSteps(route)
        for (done in 0:length(steps)) {
            history <- c("raw_data_s4", saved[seq_len(done)])
            states <- protQcStepStates(steps, history, needed = needed)
            now <- states$value[states$state == "now"]
            expect_length(now, as.integer(done < length(steps)))
            if (done < length(steps)) {
                # the next step's tab is open: it is the one the line asks for
                hand <- protQcNextFacts(states, steps, now)
                expect_identical(hand$state, "ready", info = paste(route, done))
                expect_identical(qcNextLine(route, hand)$step, now, info = paste(route, done))
            }
            if (done > 0L) {
                # the tab of the step just done is open
                hand <- protQcNextFacts(states, steps, steps[[done]]$title)
                if (done < length(steps)) {
                    line <- qcNextLine(route, hand)
                    if (done > 1L || hand$state == "done") expect_identical(line$step, now, info = paste(route, done))
                } else {
                    expect_identical(qcNextLine(route, hand)$page, "normalization", info = route)
                }
                running <- protQcNextFacts(states, steps, now, running = TRUE)
                expect_identical(running$state, "running")
                # the shell's strict check: no state of the page leaves the line empty
                for (handed in list(hand, running)) expect_true(nzchar(qcNextLine(route, handed)$text), info = route)
            }
        }
        opened <- protQcNextFacts(protQcStepStates(steps, character(), needed = needed), steps, NULL,
            ready_to_start = FALSE)
        expect_identical(qcNextLine(route, opened, design = "pending")$page, "design_matrix", info = route)
    }
})

test_that("a step left out is not done, a skipped one says so and Undo takes the words back", {
    steps <- protQcRouteSteps("DIA")
    needed <- protQcNeededSteps("DIA")
    history <- c("raw_data_s4", "qvalue_filtered", "precursor_rollup", "imputed")
    states <- protQcStepStates(steps, history, skipped = "imputed", needed = needed)
    of <- function(table, id) table$state[match(paste0("peptide_qc-", id), table$key)]
    expect_identical(of(states, "protein_peptide_filter"), "not_done")
    expect_identical(of(states, "rollup"), "done")
    expect_identical(of(states, "imputation"), "skipped")
    expect_identical(states$state[match("protein_qc-rollup", states$key)], "now")
    expect_identical(states$state[match("protein_qc-replicate_filter", states$key)], "needed")
    back <- protQcStepStates(steps, c("raw_data_s4", "qvalue_filtered"), needed = needed)
    expect_identical(of(back, "protein_peptide_filter"), "now")
    expect_identical(of(back, "imputation"), "needed")
})

test_that("the steps the protein table cannot be made without are marked as needed", {
    expect_true(all(c("peptide_qc-imputation", "protein_qc-rollup") %in% protQcNeededSteps("DIA")))
    expect_true(all(c("peptide_qc-log2_matrix", "protein_qc-dpc_quant") %in% protQcNeededSteps("DIA_LIMPA")))
    expect_identical(protQcNeededSteps("TMT"), "protein_qc-replicate_filter")
})

test_that("the line under the protein filter keeps what the filter keeps", {
    designs <- list(
        even = data.frame(Run = paste0("s", 1:9), group = rep(c("a", "b", "c"), each = 3L)),
        uneven = data.frame(Run = paste0("s", 1:10), group = rep(c("a", "b", "c"), c(2L, 3L, 5L))))
    for (name in names(designs)) {
        design <- designs[[name]]
        sizes <- table(design$group)
        counts <- expand.grid(lapply(as.integer(sizes), \(n) 0:n))
        matrix <- t(apply(counts, 1L, function(row) {
            unlist(Map(\(k, n) c(rep(10, k), rep(NA, n - k)), as.integer(row), as.integer(sizes)))
        }))
        colnames(matrix) <- design$Run[order(design$group)]
        table <- data.frame(Protein.Ids = paste0("p", seq_len(nrow(matrix))), matrix, check.names = FALSE)
        for (reps in 1:3) for (groups in 1:3) {
            cutoffs <- missingValueCutoffs(design, reps, groups)
            kept <- removeRowsWithMissingValuesPercentHelper(table, "Protein.Ids", design, Run, Protein.Ids, group,
                cutoffs$groupwise_cutoff, cutoffs$max_groups_cutoff)$Protein.Ids
            text <- protQcProteinRuleText(design, reps, groups)
            numbers <- as.integer(regmatches(text, gregexpr("[0-9]+", text))[[1L]])
            # "... at least a of n samples (g), b of m samples (h), in at least x of y groups"
            needed <- if (grepl("(", text, fixed = TRUE)) numbers[seq(1L, 2L * length(sizes), 2L)] else
                rep(numbers[[1L]], length(sizes))
            enough <- numbers[[length(numbers) - 1L]]
            expected <- table$Protein.Ids[apply(counts, 1L, \(row) sum(row >= needed) >= enough)]
            expect_setequal(kept, expected)
        }
    }
    expect_null(protQcProteinRuleText(designs$even, NA_integer_, 2L))
    expect_null(protQcProteinRuleText(NULL, 2L, 2L))
})

test_that("the settings line quotes a delimiter", {
    step <- protQcPageSteps()[["protein_qc-cleanup"]]
    expect_identical(protQcSettingsLine(step, list(";", "mean")),
        "Settings: Protein ID Delimiter ';'; Aggregation Method mean.")
})

test_that("a group left with one sample or none is named", {
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("a", "b"), each = 3L))
    expect_null(protQcSmallGroupText(design, design$Run))
    text <- protQcSmallGroupText(design, c("s1", "s2", "s3", "s4"))
    expect_match(text, "Group b has 1 sample left.", fixed = TRUE)
    expect_match(protQcSmallGroupText(design, "s1"), "Group b has no sample left.", fixed = TRUE)
})

test_that("bar and card follow the history: ready, done, undone", {
    saved_states <- "raw_data_s4"
    manager <- list(workflow_type = "DIA", getHistory = function() as.list(saved_states))
    data <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L,
        tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL)
    text <- function(value) paste(unlist(lapply(value, as.character)), collapse = " ")
    shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
        session$flushReact()
        key <- "peptide_qc-qvalue_filter-"
        expect_match(text(output[[paste0(key, "bar_status")]]), "Ready", fixed = TRUE)
        expect_match(text(output[[paste0(key, "card_head")]]), "No result yet", fixed = TRUE)
        saved_states <<- c("raw_data_s4", "qvalue_filtered")
        data$state_update_trigger <- 1L
        session$flushReact()
        expect_match(text(output[[paste0(key, "bar_status")]]), "The result is below.", fixed = TRUE)
        expect_match(text(output[[paste0(key, "card_head")]]), "Q-Value Filter done", fixed = TRUE)
        expect_identical(data$page_states$quality_control$step, "Q-Value Filter")
        expect_match(text(output[["protein_qc-intensity_filter-route_help"]]), "On the DIA route", fixed = TRUE)
        saved_states <<- "raw_data_s4"
        data$state_update_trigger <- 2L
        session$flushReact()
        expect_match(text(output[[paste0(key, "bar_status")]]), "Undone", fixed = TRUE)
        expect_match(text(output[[paste0(key, "card_head")]]), "Undone. Press Apply Filter", fixed = TRUE)
    })
})

test_that("a refusal of a step is kept in its bar, in the message's own words, until the step is pressed again", {
    saved_states <- "raw_data_s4"
    manager <- list(workflow_type = "DIA", getHistory = function() as.list(saved_states))
    data <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L,
        tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL)
    text <- function(value) paste(unlist(lapply(value, as.character)), collapse = " ")
    shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
        session$setInputs(`peptide_qc-peptide_filter_tabs` = "Q-Value Filter")
        step <- list(ns = function(x) session$ns("peptide_qc-qvalue_filter-"), userData = session$userData)
        protQcSay("Error applying Q-value filter: no rows remain", session = step)
        session$flushReact()
        key <- "peptide_qc-qvalue_filter-"
        bar <- text(output[[paste0(key, "bar_status")]])
        expect_match(bar, "Not done", fixed = TRUE)
        expect_match(bar, "Error applying Q-value filter: no rows remain", fixed = TRUE)
        expect_identical(data$page_states$quality_control$state, "refused")
        expect_false(grepl("no rows remain", text(output[["peptide_qc-rollup-bar_status"]]), fixed = TRUE))
        session$setInputs(`peptide_qc-qvalue_filter-apply_qvalue_filter` = 1L)
        session$flushReact()
        expect_match(text(output[[paste0(key, "bar_status")]]), "Ready", fixed = TRUE)
        expect_identical(data$page_states$quality_control$state, "ready")
    })
})

test_that("a skipped step is called skipped in the line of steps, not not done", {
    line <- omicQcStepStatus(c("raw_data_s4", "imputed"), "proteomics", "DIA", "imputed")
    expect_match(line, "Skipped: Imputation. Not done: Q-Value Filter", fixed = TRUE)
    expect_false(grepl("Imputation", sub("^.*Not done: ", "", line), fixed = TRUE))
    expect_false(grepl("Skipped", omicQcStepStatus("raw_data_s4", "proteomics", "DIA"), fixed = TRUE))
})

qcprotAuditPage <- function(type, states, progress = NULL) {
    box <- new.env()
    box$states <- states
    box$data <- shiny::reactiveValues(state_manager = list(workflow_type = type, getHistory = function() as.list(box$states)),
        state_update_trigger = 0L, tab_status = list(design_matrix = "complete", quality_control = "pending"),
        filtering_progress = progress)
    box
}
qcprotText <- function(value) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(unlist(lapply(value, as.character)), collapse = " ")))
qcprotProgress <- function(steps, proteins, per_run) {
    methods::new("FilteringProgress", steps = steps, proteins = proteins, total_peptides = rep(1000, length(steps)),
        proteins_per_run = lapply(steps, \(s) data.frame(Run = c("s1", "s2"), n_proteins = 1)),
        peptides_per_protein = lapply(steps, \(s) data.frame(Protein.Ids = character(), n_peptides = integer())),
        peptides_per_run = lapply(per_run, \(n) data.frame(Run = c("s1", "s2"), n_peptides = n)))
}

test_that("the reason a button is off names the running step", {
    box <- qcprotAuditPage("DIA", "raw_data_s4")
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$userData$workflow_steps_changed <- shiny::reactiveVal(1L)
        session$userData$workflow_steps <- list(list(label = "Q-value filter",
            active = function() list(operation = "qvalue-filter")))
        box$data$state_update_trigger <- 5L
        session$flushReact()
        why <- qcprotText(output[["peptide_qc-qvalue_filter-apply_qvalue_filter_why"]])
        expect_match(why, "The Q-value filter is still running.", fixed = TRUE)
        expect_false(grepl("differential", why, fixed = TRUE))
    })
})

test_that("a card counts against the step applied before it, and the preview shows the table in use", {
    progress <- qcprotProgress(c("11_protein_intensity_filtered", "10_protein_accession_cleaned"), c(900, 890),
        list(c(1, 1), c(1, 1)))
    box <- qcprotAuditPage("TMT", c("protein_s4_initial", "protein_intensity_filtered", "protein_accession_cleaned"), progress)
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$flushReact()
        expect_match(qcprotText(output[["protein_qc-intensity_filter-card_head"]]), "900 proteins", fixed = TRUE)
        expect_match(qcprotText(output[["protein_qc-cleanup-card_head"]]), "890 of 900", fixed = TRUE)
    })
    # the progress list keeps a step where it was first applied
    steps <- c("1_Raw_Data", "2_qval_filtered", "4_precursor_rollup", "5_intensity_filtered", "3_protein_peptide_filtered")
    box <- qcprotAuditPage("DIA", c("raw_data_s4", "qvalue_filtered", "protein_peptide_filtered", "precursor_rollup",
        "intensity_filtered"), qcprotProgress(steps, rep(100, 5),
        list(c(900, 900), c(800, 800), c(600, 600), c(450, 450), c(700, 700))))
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$setInputs(`peptide_qc-sample_filter-min_peptides_per_sample` = 500)
        preview <- qcprotText(output[["peptide_qc-sample_filter-preview"]])
        expect_match(preview, "450", fixed = TRUE)
        expect_match(preview, "Below the limit", fixed = TRUE)
    })
})

test_that("the same refusal twice stays on the bar", {
    box <- qcprotAuditPage("DIA", c("raw_data_s4", "qvalue_filtered"))
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$setInputs(`peptide_qc-peptide_filter_tabs` = "Imputation")
        step <- list(ns = function(x) session$ns("peptide_qc-imputation-"), userData = session$userData)
        for (press in 1:2) {
            session$setInputs(`peptide_qc-imputation-apply_imputation` = press)
            protQcSay("Error applying imputation: the number is out of range", session = step)
            session$flushReact()
            expect_match(qcprotText(output[["peptide_qc-imputation-bar_status"]]), "Not done", fixed = TRUE)
            expect_identical(box$data$page_states$quality_control$state, "refused")
        }
    })
})

test_that("a step the app would refuse is not called ready", {
    bar <- function(states, key) {
        box <- qcprotAuditPage("DIA", states)
        out <- NULL
        shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
            session$flushReact()
            out <<- qcprotText(output[[paste0(key, "-bar_status")]])
        })
        out
    }
    after_rollup <- bar(c("raw_data_s4", "imputed", "protein_s4_created"), "peptide_qc-intensity_filter")
    expect_match(after_rollup, "Not ready", fixed = TRUE)
    expect_match(after_rollup, "belongs before IQ Protein Rollup", fixed = TRUE)
    lost <- bar(c("raw_data_s4", "imputed", "precursor_rollup"), "protein_qc-rollup")
    expect_match(lost, "Not ready", fixed = TRUE)
    expect_match(lost, "Precursor Rollup was applied after Imputation", fixed = TRUE)
    expect_match(bar(c("raw_data_s4", "precursor_rollup", "imputed"), "protein_qc-rollup"), "Ready", fixed = TRUE)
    expect_null(protQcImputationLost(c("raw_data_s4", "precursor_rollup", "imputed")))
    testthat::local_mocked_bindings(assertProtQcHeadNotNormalised = function(...) {
        rlang::abort("normalised", class = "prot_qc_input_normalised")
    })
    normalised <- bar(c("raw_data_s4", "qvalue_filtered"), "protein_qc-cleanup")
    expect_match(normalised, "has been normalised", fixed = TRUE)
})

test_that("the column lists are filled when they are drawn, before any step, and not sent back on a choice", {
    box <- qcprotAuditPage("DIA", "raw_data_s4")
    design <- data.frame(Run = c("s1", "s2"), group = c("a", "b"), batch = 1:2)
    sent <- character()
    offered <- NULL
    testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, label = NULL, choices = NULL,
        selected = NULL) {
        sent <<- c(sent, inputId)
        if (grepl("exclusion_column$", inputId)) offered <<- choices
    }, .package = "shiny")
    testthat::local_mocked_bindings(readProteinIntensityDesignMatrix = function(...) design)
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$flushReact()
        expect_length(sent, 0L)
        session$setInputs(`peptide_qc-replicate_filter-replicate_group_column` = "replicates",
            `protein_qc-replicate_filter-protein_grouping_variable` = "group",
            `peptide_qc-imputation-exclusion_column` = "")
        session$flushReact()
        expect_length(sent, 3L)
        expect_length(unique(sent), 3L)
        expect_identical(offered[1L], c(None = ""))
        expect_identical(unname(offered), c("", "Run", "group", "batch"))
        session$setInputs(`peptide_qc-imputation-exclusion_column` = "batch")
        session$setInputs(`peptide_qc-imputation-exclusion_column` = "")
        session$flushReact()
        expect_length(sent, 3L)
    })
})

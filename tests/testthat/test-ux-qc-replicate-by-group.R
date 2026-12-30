# The DIA peptide Replicate Filter groups by condition unless a project holds another column. Synthetic values only.
library(testthat)

test_that("a new project starts with 'group' in the box, the shipped configuration and the method's fallback", {
    html <- as.character(mod_prot_qc_peptide_replicate_ui("x"))
    expect_match(html, "<option value=\"group\" selected>group</option>", fixed = TRUE)
    expect_match(html, "'0 removed' is expected", fixed = TRUE)
    path <- system.file("config", "config.ini", package = "MultiScholaR")
    if (!nzchar(path)) path <- testthat::test_path("..", "..", "inst", "config", "config.ini")
    lines <- readLines(path)
    at <- which(lines == "[removePeptidesWithOnlyOneReplicate]")
    expect_identical(lines[[at + 1L]], "replicate_group_column=group")
    expect_identical(protQcReplicateColumn(NULL, NULL), "group")
})

test_that("a configuration, a saved setting and a run without a recorded value keep 'replicates'", {
    old <- list(removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates"))
    expect_identical(protQcReplicateColumn(old, NULL), "replicates")
    saved <- list(peptide_qc = list(replicate_filter = list(replicate_group_column = "replicates")))
    expect_identical(protQcReplicateColumn(NULL, saved, applied = TRUE), "replicates")
    expect_identical(protQcReplicateColumn(NULL, NULL, applied = TRUE), "replicates")
    listed <- workflowRecordReplicateColumnEarlier("replicate_filtered", list(), NULL, NULL)
    expect_identical(listed[[1L]]$name, "replicate_group_column")
    expect_identical(as.character(decodeWorkflowRecordValue(listed[[1L]]$value)), "replicates")
    given <- list(list(name = "replicate_group_column", value = "group"))
    expect_identical(workflowRecordReplicateColumnEarlier("replicate_filtered", given, NULL, NULL), given)
    expect_identical(workflowRecordReplicateColumnEarlier("imputed", list(), NULL, NULL), list())
})

test_that("with replicate numbers unique over the conditions, 'group' keeps what 'replicates' removed", {
    runs <- paste0("s", 1:12)
    design <- data.frame(Run = runs, group = rep(c("a", "b", "c", "d"), each = 3L), replicates = 1:12)
    table <- expand.grid(Run = runs, Stripped.Sequence = c("PEPA", "PEPB"), stringsAsFactors = FALSE)
    table$Protein.Ids <- "P1"
    kept <- function(column) {
        removePeptidesWithOnlyOneReplicateHelper(input_table = table, samples_id_tbl = design,
            input_table_sample_id_column = "Run", sample_id_tbl_sample_id_column = "Run",
            replicate_group_column = column, protein_id_column = "Protein.Ids",
            peptide_sequence_column = "Stripped.Sequence", core_utilisation = NA)
    }
    expect_identical(nrow(kept("replicates")), 0L)
    expect_identical(nrow(kept("group")), nrow(table))
})

test_that("the line about one condition is said when one group is enough, on DIA only", {
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("a", "b"), each = 3L))
    testthat::local_mocked_bindings(readProteinIntensityDesignMatrix = function(...) design)
    said <- function(type, groups, column = "group") {
        data <- shiny::reactiveValues(state_manager = list(workflow_type = type, getHistory = function() list("raw_data_s4")),
            state_update_trigger = 0L, tab_status = list(design_matrix = "complete"), filtering_progress = NULL)
        out <- NULL
        shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
            session$setInputs(`peptide_qc-intensity_filter-min_reps_per_group` = 2,
                `peptide_qc-intensity_filter-min_groups` = groups, `peptide_qc-intensity_filter-use_strict_mode` = FALSE,
                `peptide_qc-replicate_filter-replicate_group_column` = column)
            out <<- paste(as.character(output[["peptide_qc-intensity_filter-design_rule"]]), collapse = " ")
        })
        grepl("only one condition is kept", out, fixed = TRUE)
    }
    expect_true(said("DIA", 1))
    expect_false(said("DIA", 2))
    expect_false(said("DIA_LIMPA", 1))
    expect_false(said("DIA", 1, "replicates"))
    expect_false(said("DIA", 1, "batch"))
})

test_that("the box is set to a project's own column, and to 'replicates' after a session that ran without one", {
    sent <- function(config, history) {
        data <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA", getHistory = function() as.list(history)),
            state_update_trigger = 0L, tab_status = list(design_matrix = "complete"), filtering_progress = NULL,
            config_list = config, qc_params = list())
        seen <- list()
        testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
            if (grepl("replicate_group_column", inputId)) seen[[length(seen) + 1L]] <<- selected
        }, .package = "shiny")
        shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
            session$setInputs(`peptide_qc-replicate_filter-replicate_group_column` = "group")
        })
        utils::tail(unlist(seen), 1L)
    }
    old <- list(removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates"))
    expect_identical(sent(old, "raw_data_s4"), "replicates")
    expect_null(sent(list(), "raw_data_s4"))
    expect_identical(sent(list(), c("raw_data_s4", "replicate_filtered")), "replicates")
})

# A page on the browser, a project opened on it: what is sent to the box and said on the card.
qcrPage <- function(config = list(), states = "raw_data_s4") {
    box <- new.env()
    box$states <- states
    manager <- function() list(workflow_type = "DIA", getHistory = function() as.list(box$states))
    box$manager <- manager
    box$data <- shiny::reactiveValues(state_manager = manager(), state_update_trigger = 0L,
        tab_status = list(design_matrix = "complete"), filtering_progress = NULL, config_list = config, qc_params = list())
    box
}

test_that("a list sent again before the browser has answered keeps the project's 'replicates' (two reads, no answer)", {
    box <- qcrPage(list(removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates")))
    design <- data.frame(Run = c("s1", "s2"), group = c("a", "b"), replicates = 1:2)
    sent <- character()
    testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
        if (grepl("replicate_group_column", inputId)) sent <<- c(sent, selected)
    }, .package = "shiny")
    testthat::local_mocked_bindings(readProteinIntensityDesignMatrix = function(...) design)
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$setInputs(`peptide_qc-replicate_filter-replicate_group_column` = "group")
        for (state in c("qvalue_filtered", "precursor_rollup")) {
            box$states <- c(box$states, state)
            box$data$state_update_trigger <- box$data$state_update_trigger + 1L
            session$flushReact()
        }
        expect_identical(utils::tail(sent, 1L), "replicates")
    })
})

test_that("another project takes the 'recorded without a press' line away", {
    box <- qcrPage()
    shiny::testServer(registerProtQcPage, args = list(workflow_data = box$data, toggle = function(...) NULL), {
        session$flushReact()
        box$data$prot_qc_dedup_unpressed <- TRUE
        box$data$state_manager <- box$manager()
        box$states <- c(box$states, "protein_s4_initial")
        box$data$state_update_trigger <- box$data$state_update_trigger + 1L
        session$flushReact()
        expect_false(isTRUE(shiny::isolate(box$data$prot_qc_dedup_unpressed)))
    })
})

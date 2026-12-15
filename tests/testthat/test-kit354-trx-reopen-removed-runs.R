# KIT-354: a transcriptomics folder the design builder saved after removing a run reopens with that run excluded and the
# same group levels; a count column that is neither in the design nor removed by the builder is still refused.

kit354Events <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            seen$events <- c(seen$events, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) invisible(NULL),
        showModal = function(ui, ...) invisible(NULL),
        removeModal = function(...) invisible(NULL),
        .package = "shiny", .env = env)
    seen
}

# The builder's save of the corpus design with one run removed: the builder's payload, its level order and removed runs,
# committed as the Save button commits it.
kit354BuilderSave <- function(removed) {
    corpus <- module_ci_trx_corpus()
    fixture <- module_ci_trx_fixture_owner(parent.frame())
    module_ci_trx_import(fixture, file.path(corpus, "counts.tsv"))
    config <- omicGuiConfig("transcriptomics")
    design <- utils::read.delim(file.path(corpus, "design_matrix.tab"), stringsAsFactors = FALSE)
    workflow <- fixture$workflow
    results <- buildOmicsDesignSavePayload(design, removed, shiny::isolate(getWorkflowOmicsBusTables(workflow, "data_tbl")),
        shiny::isolate(workflow$column_mapping), NULL, shiny::isolate(workflow$config_list), "~ 0 + group",
        idKey = config$design$id_mapping_key, unmarkedWithoutColumn = FALSE)
    results$group_levels <- config$design$group_levels(results$design_matrix, character())
    results$excluded_runs <- removed
    shiny::withReactiveDomain(fixture$session, commitOmicsDesign(workflow, results, fixture$paths$source_dir, config))
    list(folder = fixture$paths$source_dir, corpus = corpus, config = config)
}

kit354Reopen <- function(saved, session) {
    again <- module_ci_trx_fixture_owner(parent.frame())
    module_ci_trx_import(again, file.path(saved$corpus, "counts.tsv"))
    shiny::withReactiveDomain(session,
        runOmicsDesignImport(again$workflow, again$paths, saved$folder, NULL, saved$config, session))
    again$workflow$state_manager
}

test_that("KIT-354: a transcriptomics save with a run removed reopens with that run excluded and the same group levels", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit354Events()
    saved <- kit354BuilderSave("RPMI_03_r2")
    expect_false("RPMI_03_r2" %in% utils::read.delim(file.path(saved$folder, "design_matrix.tab"))$Run)
    reopened <- kit354Reopen(saved, shiny::MockShinySession$new())
    expect_false(any(grepl("^error", seen$events)), info = paste(seen$events, collapse = " | "))
    expect_identical(reopened$current_state, "trx_raw_data_s4")
    object <- withWorkflowStateScope(reopened, function() readTrxWorkflowState(reopened))
    expect_s4_class(object, "TranscriptomicsAssayData")
    expect_identical(object@args$group_levels, c("RPMI", "Sera"))
    expect_false("RPMI_03_r2" %in% object@design_matrix$Run)
})

test_that("KIT-354: a count column that is neither in the design nor removed by the builder is still refused", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit354Events()
    saved <- kit354BuilderSave("RPMI_03_r2")
    # A hand edit: a run is dropped from the design file only, so its count column is still in the saved data.
    designFile <- file.path(saved$folder, "design_matrix.tab")
    edited <- utils::read.delim(designFile, stringsAsFactors = FALSE)
    utils::write.table(edited[edited$Run != "Sera_03_r2", ], designFile, sep = "\t", row.names = FALSE, quote = FALSE)
    kit354Reopen(saved, shiny::MockShinySession$new())
    expect_true(any(grepl("count column(s) not in the design: Sera_03_r2", seen$events, fixed = TRUE)),
        info = paste(seen$events, collapse = " | "))
})

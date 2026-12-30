# The counts a step's figure starts from. Synthetic values only.
library(testthat)

uxwcProgress <- function(steps) {
    methods::new("FilteringProgress", steps = steps, proteins = seq_along(steps),
        total_peptides = seq_along(steps), proteins_per_run = lapply(seq_along(steps), \(i) data.frame(Run = "s1", n_proteins = i)),
        peptides_per_protein = lapply(seq_along(steps), \(i) data.frame(Protein.Ids = "P1", n_peptides = i)),
        peptides_per_run = lapply(seq_along(steps), \(i) data.frame(Run = "s1", n_peptides = i)))
}

test_that("counts of steps no longer in the history are left out, the rest stay parallel", {
    held <- uxwcProgress(c("1_Raw_Data", "9_protein_s4_created", "10_protein_accession_cleaned",
        "11_protein_intensity_filtered"))
    kept <- trimFilteringProgress(held, c("raw_data_s4", "protein_s4_created"))
    expect_identical(kept@steps, c("1_Raw_Data", "9_protein_s4_created"))
    expect_equal(kept@proteins, c(1, 2))
    expect_length(kept@peptides_per_run, 2L)
    expect_identical(trimFilteringProgress(held, c("raw_data_s4", "protein_s4_created", "protein_accession_cleaned",
        "protein_intensity_filtered"))@steps, held@steps)
})

test_that("a product without earlier counts starts from the session's, and none are taken outside a session", {
    manager <- list()
    testthat::local_mocked_bindings(diaStateHistory = function(...) c("raw_data_s4", "protein_s4_created"),
        workflowFilteringProgressOwner = function() {
            owner <- new.env()
            owner$filtering_progress <- uxwcProgress(c("1_Raw_Data", "9_protein_s4_created"))
            owner
        })
    expect_identical(workflowPublicationPriorProgress(manager)@steps, c("1_Raw_Data", "9_protein_s4_created"))
    testthat::local_mocked_bindings(workflowFilteringProgressOwner = function() globalenv())
    expect_identical(workflowPublicationPriorProgress(manager)@steps, character())
})

uxwcOwner <- function(steps, history) {
    owner <- new.env()
    owner$filtering_progress <- uxwcProgress(steps)
    owner$state_manager <- structure(list(history = history), class = "DIAStateAdapter")
    owner
}

test_that("every reader of the session's counts leaves out undone steps, the Normalisation ones too", {
    testthat::local_mocked_bindings(diaStateHistory = function(manager) manager$history)
    steps <- c("10_protein_accession_cleaned", "12_duplicates_removed", "11_RUV_filtered", "12_correlation_filtered",
        "12_samplecorr_filtered")
    read <- function(history, ...) readWorkflowFilteringProgress(uxwcOwner(steps, history), ...)@steps
    expect_identical(read(c("raw_data_s4", "protein_accession_cleaned")), "10_protein_accession_cleaned")
    expect_identical(read(c("protein_accession_cleaned", "normalized", "ruv_corrected", "correlation_filtered")),
        steps[-2L])
    expect_identical(read(c("protein_accession_cleaned", "ruv_covariates")), steps[c(1L, 3L)])
    expect_identical(read("protein_accession_cleaned", publishing = "10_protein_accession_cleaned"), character())
    # a script's owner keeps what it holds
    script <- new.env()
    script$filtering_progress <- uxwcProgress(steps)
    expect_identical(readWorkflowFilteringProgress(script, publishing = steps[[1L]])@steps, steps)
})

test_that("a step published again starts without its own earlier counts, so its peptide total is the new one", {
    testthat::local_mocked_bindings(diaStateHistory = function(manager) manager$history)
    owner <- uxwcOwner(c("9_protein_s4_created", "11_protein_intensity_filtered", "12_duplicates_removed"),
        c("protein_s4_created", "protein_intensity_filtered"))
    summary <- structure(list(is_protein_quant = TRUE, proteins = 2L,
        proteins_per_run = data.frame(Run = "s1", n_proteins = 2L), total_peptides = NA_integer_,
        peptides_per_protein = data.frame(), peptides_per_run = data.frame()), class = "DIAFilteringSummary")
    owner$filtering_progress@total_peptides <- c(798, 761, 700)
    invisible(utils::capture.output(suppressMessages(updateProteinFiltering(summary, "11_protein_intensity_filtered",
        overwrite = TRUE, progress_owner = owner))))
    progress <- owner$filtering_progress
    expect_identical(progress@steps, c("9_protein_s4_created", "11_protein_intensity_filtered"))
    expect_equal(progress@total_peptides, c(798, 798))
})

test_that("the background worker is given no counts, however many the session holds", {
    bus <- list(qc_params = list(peptide_qc = list(a = 1)),
        filtering_progress = uxwcProgress(rep("4_precursor_rollup", 3L)))
    expect_identical(workflowCompletionContext(bus), list(peptide_qc = list(a = 1)))
})

test_that("a new import in the same window clears the counts", {
    testthat::local_mocked_bindings(restartOmicStateHistory = function(...) NULL,
        omicWorkflowInitialBus = function(...) list(state_manager = NULL, tab_status = NULL))
    bus <- new.env()
    bus$filtering_progress <- uxwcProgress("10_protein_accession_cleaned")
    bus$tab_status <- list(setup = "complete")
    restartOmicAnalysis(bus, list(shell = NULL), announce = FALSE)
    expect_null(bus$filtering_progress)
})

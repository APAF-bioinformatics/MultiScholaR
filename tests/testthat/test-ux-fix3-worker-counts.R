# The counts a step's figure starts from. Synthetic values only.
library(testthat)

uxwcProgress <- function(steps) {
    methods::new("FilteringProgress", steps = steps, proteins = seq_along(steps),
        total_peptides = seq_along(steps), proteins_per_run = lapply(seq_along(steps), \(i) data.frame(i = i)),
        peptides_per_protein = lapply(seq_along(steps), \(i) data.frame(i = i)),
        peptides_per_run = lapply(seq_along(steps), \(i) data.frame(i = i)))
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

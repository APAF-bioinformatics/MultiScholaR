# study_parameters.txt names the steps of the analysed table only.
library(testthat)

test_that("study_parameters.txt says a left-out replicate filter was not applied, and prints no settings for it", {
    sections <- list(removeProteinsWithOnlyOneReplicate = list(grouping_variable = "group"), other = list(a = 1))
    record <- function(states) list(steps = lapply(states, function(state) list(state = state, outcomes = list())))
    left <- studyParameterReplicateFilter(sections, record(c("protein_s4_initial", "normalized")), "LFQ")
    expect_identical(names(left$sections), "other")
    expect_identical(left$line, "Protein Replicate Filter: not applied in this analysis")
    kept <- studyParameterReplicateFilter(sections, record(c("protein_s4_initial", "protein_replicate_filtered")), "LFQ")
    expect_identical(kept, list(sections = sections, line = NULL))
    # nothing recorded, or a route without this step: as before
    for (same in list(studyParameterReplicateFilter(sections, NULL, "LFQ"),
        studyParameterReplicateFilter(sections, record("normalized"), "LFQ"),
        studyParameterReplicateFilter(sections, record("protein_s4_initial"), "DIA_LIMPA"),
        studyParameterReplicateFilter(sections, record("protein_s4_initial"), NA_character_))) {
        expect_identical(same, list(sections = sections, line = NULL))
    }
})

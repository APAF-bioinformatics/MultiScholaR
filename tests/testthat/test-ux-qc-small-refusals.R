# Small refusals and sentences of the Quality Control page and the LFQ import. Synthetic values only.
library(testthat)

smallTable <- function(table) {
    path <- tempfile(fileext = ".tsv")
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}
smallQuiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("the sample filter's refusal names its box", {
    expect_error(validateWorkflowSampleFilterParameters(list(peptides_per_sample_cutoff = 0, inclusion_list = NULL),
        NULL, resolved = FALSE), "Min Peptides per Sample must be a positive integer", fixed = TRUE)
})

test_that("a MaxQuant file with every row marked is refused, not imported as an empty table", {
    marked <- function(contaminant, site) smallTable(data.frame(`Protein IDs` = c("P01", "P02"),
        `LFQ intensity A1` = c(1.5, 2.5), `LFQ intensity B1` = c(2.5, 3.5), `Potential contaminant` = contaminant,
        `Only identified by site` = site, check.names = FALSE))
    expect_error(smallQuiet(importMaxQuantData(marked("+", ""))),
        "every row of this file is marked for removal. Untick 'Filter contaminants' to keep them", fixed = TRUE)
    expect_error(smallQuiet(importMaxQuantData(marked("", "+"), filter_contaminants = FALSE,
        filter_identified_by_site = TRUE)), "Untick 'Remove rows marked 'Only identified by site'' to keep them",
        fixed = TRUE)
    expect_gt(nrow(smallQuiet(importMaxQuantData(marked("+", ""), filter_contaminants = FALSE))$data), 0L)
})

test_that("the MaxQuant refusal names only the boxes that removed rows", {
    said <- function(contaminant, site) {
        path <- smallTable(data.frame(`Protein IDs` = c("P01", "P02"), `LFQ intensity A1` = c(1.5, 2.5),
            `LFQ intensity B1` = c(2.5, 3.5), `Potential contaminant` = contaminant, `Only identified by site` = site,
            check.names = FALSE))
        conditionMessage(expect_error(smallQuiet(importMaxQuantData(path, filter_identified_by_site = TRUE))))
    }
    expect_match(said("+", c("+", "")), "Untick 'Filter contaminants' to keep them", fixed = TRUE)
    expect_match(said("", "+"), "Untick 'Remove rows marked 'Only identified by site'' to keep them", fixed = TRUE)
    expect_match(said(c("+", ""), c("", "+")),
        "Untick 'Filter contaminants' or 'Remove rows marked 'Only identified by site'' to keep them", fixed = TRUE)
})

test_that("a FragPipe file with every row a contaminant is refused when the box is ticked", {
    path <- smallTable(data.frame(Protein = c("contam_sp|P01|A", "contam_sp|P02|B"), `Protein ID` = c("P01", "P02"),
        `A1 MaxLFQ Intensity` = c(1.5, 2.5), `B1 MaxLFQ Intensity` = c(2.5, 3.5), check.names = FALSE))
    expect_error(smallQuiet(importFragPipeData(path, filter_contaminants = TRUE)),
        "Untick 'Remove contaminant rows' to keep them", fixed = TRUE)
    expect_gt(nrow(smallQuiet(importFragPipeData(path))$data), 0L)
})

test_that("'0 removed' is expected is shown only while the column box holds the design's group column", {
    html <- as.character(mod_prot_qc_peptide_replicate_ui("x"))
    expect_match(html, "data-display-if=\"input.replicate_group_column == &#39;group&#39;\"[^>]*>\\s*<p>With the start")
})

test_that("the replicate filter asks for replicate numbers only when its column is not 'group'", {
    asked <- character()
    testthat::local_mocked_bindings(
        installQcQvalueQuestion = function(...) function(run) NULL,
        refuseMissingReplicateNumber = function(...) {
            asked <<- c(asked, "asked")
            TRUE
        })
    data <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA", getHistory = function() list("raw_data_s4")),
        state_update_trigger = 0L, tab_status = list(design_matrix = "complete"), config_list = list(), qc_params = list())
    shiny::testServer(mod_prot_qc_peptide_replicate_server, args = list(workflow_data = data,
        omic_type = "proteomics", experiment_label = "test"), {
        session$setInputs(replicate_group_column = "group", apply_replicate_filter = 1L)
        expect_length(asked, 0L)
        session$setInputs(replicate_group_column = "replicates", apply_replicate_filter = 2L)
        expect_length(asked, 1L)
    })
})

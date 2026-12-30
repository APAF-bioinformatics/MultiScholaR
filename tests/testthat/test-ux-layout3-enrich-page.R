# S-25 and VAL-1263 / S-13 on the Enrichment page: the cutoff starts from the differential analysis's; an empty organism box
# says the names were looked up for all species; a strain shows both numbers.
library(testthat)

test_that("VAL-1263 and S-13: the page says what an empty box means, and names both numbers of a strain", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL)
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), omicGuiConfig("proteomics")$enrichment, NULL)
  }, {
    session$setInputs(organism_taxid = "", q_cutoff = 0.05)
    session$flushReact()
    expect_null(output$organism_note)
    workflow$uniprot_dat_cln <- data.frame(Entry = "P1", Organism..ID. = 9606L)
    session$flushReact()
    expect_match(paste(output$organism_note$html, collapse = ""), "looked up for all species", fixed = TRUE)
    session$setInputs(organism_taxid = "559292")
    session$flushReact()
    expect_null(output$organism_note)
    expect_match(output$analysis_method_display, "for Saccharomyces cerevisiae (taxonomy ID 4932, used for 559292)",
      fixed = TRUE)
  })
})

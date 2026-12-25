# Throwaway: does the download work without an organism, as the code stands?
test_that("the download before a run needs no organism", {
  skip_if_not_installed("zip")
  config <- omicGuiConfig("proteomics")$enrichment
  dir <- withr::local_tempdir()
  paths <- list(source_dir = dir, pathway_dir = file.path(dir, "pathway_enrichment"))
  for (boxes in list(list(organism_taxid = "9606"), list(), list(organism_taxid = ""))) {
    shiny::testServer(function(input, output, session) {
      runOmicEnrichServer(input, output, session, "x", shiny::reactiveValues(), paths, config,
        shiny::reactiveVal("enrichment_analysis"))
    }, {
      if (length(boxes)) do.call(session$setInputs, boxes)
      out <- withr::local_tempdir()
      utils::unzip(output$download_enrichment_results, exdir = out)
      note <- paste(unlist(lapply(list.files(out, recursive = TRUE, full.names = TRUE), readLines, warn = FALSE)),
        collapse = "\n")
      cat("----", paste(names(boxes), unlist(boxes), collapse = ""), "\n", note, "\n")
      expect_no_match(note, "Error creating download", fixed = TRUE)
    })
  }
})

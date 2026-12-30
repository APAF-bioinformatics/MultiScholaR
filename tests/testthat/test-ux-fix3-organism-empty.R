# VAL-1263 (owner, 28 Dec 2026): the organism box on Import and Enrichment starts empty, Run Enrichment is off until a
# number is entered, a number read from the data or typed at import carries over, an existing project keeps its number.

test_that("VAL-1263: the Import and Enrichment pages fill in no organism", {
  importHtml <- as.character(mod_prot_import_ui("x"))
  expect_false(grepl("value=\"9606\"", importHtml, fixed = TRUE))
  expect_false(grepl("value=\"Homo sapiens\"", importHtml, fixed = TRUE))
  config <- omicGuiProteomicsEnrichment()
  expect_identical(config$taxon$default, "")
})

test_that("VAL-1263: an import that reads no organism holds none, and the summary says what that means", {
  none <- withr::local_tempfile(fileext = ".fasta")
  writeLines(">ref|WP_1| x", none)
  got <- resolveProtImportOrganism(NA_integer_, "", none)
  expect_true(protOrganismTaxonUnset(got$taxon_id))
  expect_null(protImportTaxonProblem(got$taxon_id, FALSE))
  log <- list(detected_format = "diann", data_type = "peptide", n_rows = 10, n_runs = 2, n_proteins = 3, n_peptides = 5,
    organism = "", taxon_id = NA_real_, organism_source = "default")
  html <- as.character(buildProtImportDataSummaryUi(data.frame(a = 1), log))
  expect_match(html, "Organism: no taxonomy number entered", fixed = TRUE)
})

test_that("VAL-1263: an existing project keeps its number when its folder is imported with the box empty", {
  folder <- withr::local_tempdir()
  expect_identical(protDesignFolderOrganism(folder, NA_integer_, "")$taxon_id, NA_integer_)
  jsonlite::write_json(list(organism = list(taxon_id = "10090", organism_name = "Mus musculus")),
    file.path(folder, "analysis_record.json"), auto_unbox = TRUE)
  expect_identical(protDesignFolderOrganism(folder, NA_integer_, ""),
    list(taxon_id = 10090, organism_name = "Mus musculus"))
  # a number entered in the window wins
  expect_identical(protDesignFolderOrganism(folder, 562, "Escherichia coli"),
    list(taxon_id = 562, organism_name = "Escherichia coli"))
})

test_that("VAL-1263: without a number the UniProt lookup at Save names no organism", {
  seen <- NULL
  testthat::local_mocked_bindings(
    getUniprotAnnotations = function(...) {
      seen <<- list(...)
      data.frame(Entry = "P1")
    })
  object <- methods::new("ProteinQuantitativeData")
  object@protein_quant_table <- data.frame(Protein.Ids = "P1")
  folder <- withr::local_tempdir()
  run <- function(taxon) {
    seen <<- NULL
    testthat::local_mocked_bindings(is_test_mode = function() FALSE)
    resolveProtEnrichUniprotAnnotations(new.env(), list(results_dir = folder, source_dir = folder),
      currentS4Object = object, organismTaxid = taxon, getUniprotAnnotationsFn = getUniprotAnnotations)
    seen
  }
  expect_false(run(NULL)$organism_filter)
  expect_null(run("9606")$organism_filter)
})

# KIT-390: with the reference-mapping panel not shown, the "no UniProt accession" notice must not point to it, and the
# import screen says which FASTA files give UniProt gene names. These tests fail on the base commit at their assertions.

kit390Outcome <- list(reason = "no_uniprot_accessions", requested = 1720L)

kit390First <- paste("UniProt annotation was not retrieved: none of the 1720 protein identifiers is a UniProt",
  "accession.")

test_that("KIT-390 option off: the notice is the first sentence plus the new consequence, with no pointer to the panel", {
  withr::local_options(MultiScholaR.reference_mapping = FALSE)
  notice <- uniprotAnnotationNotice(kit390Outcome)
  expect_identical(notice, paste(kit390First,
    "The analysis can continue. The results tables have no UniProt gene names, plots are labelled with your protein",
    "identifiers, and enrichment cannot be run. UniProt annotation needs UniProt accessions (for example P04637). If",
    "your proteins are in UniProt, a search against a FASTA file downloaded from UniProt reports them."))
  expect_false(grepl("reference organism", notice, fixed = TRUE))
  expect_false(grepl("import screen", notice, fixed = TRUE))
})

test_that("KIT-390 option on: the notice is today's string, byte for byte (guard; passes on base)", {
  withr::local_options(MultiScholaR.reference_mapping = TRUE)
  expect_identical(uniprotAnnotationNotice(kit390Outcome), paste(kit390First,
    "The analysis can continue. The results tables have no UniProt gene names and plots are labelled with accessions.",
    "Enrichment can still run if the proteins are mapped to a reference organism on the import screen."))
})

test_that("KIT-390 zero identifiers: the notice keeps the generic consequence, option off or on (guard; passes on base)", {
  zero <- list(reason = "no_uniprot_accessions", requested = 0L)
  for (flag in c(FALSE, TRUE)) {
    withr::local_options(MultiScholaR.reference_mapping = flag)
    notice <- uniprotAnnotationNotice(zero)
    expect_match(notice, paste("The analysis can continue. Without annotation the results tables have no gene names,",
      "plots are labelled with accessions, and enrichment cannot be run."), fixed = TRUE)
    expect_false(grepl("reference organism", notice, fixed = TRUE))
  }
})

test_that("KIT-390 the import screen has the FASTA help line once, under the FASTA heading, in test mode and app mode", {
  line <- "Use the FASTA file your search used. A FASTA file from UniProt (headers start with sp| or tr|) gives UniProt gene names and annotation."
  for (test_mode in c(TRUE, FALSE)) {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = if (test_mode) "true" else "false")
    withr::local_options(multischolar.test_mode = test_mode)
    html <- paste(as.character(protImportPanelUi(shiny::NS("p"), omicGuiConfig("proteomics"))), collapse = "\n")
    hits <- gregexpr(line, html, fixed = TRUE)[[1L]]
    expect_identical(sum(hits > 0L), 1L)
    heading <- regexpr("Step 2: Import FASTA File", html, fixed = TRUE)[[1L]]
    chooser <- regexpr("prot-import-fasta-file", html, fixed = TRUE)[[1L]]
    expect_true(heading > 0L && hits[[1L]] > heading && chooser > hits[[1L]])
  }
})

# VAL-1263 (owner, 29 Dec 2026): annotations looked up under every organism are cut to the organism entered, with the results
# of a lookup made with that number.
library(testthat)

uxoAnswer <- function() data.frame(
  Entry = c("P1", "P2", "P3"), Gene.Names = c("yfa A", "BOVA", "yfc"),
  Gene.Ontology.IDs = c("GO:0005737", "GO:0005737", "GO:0005737"),
  Organism..ID. = c(559292L, 9913L, 4932L),
  Taxonomic.lineage..Ids. = c("131567 (no rank), 4930 (genus), 4932 (species)", "9903 (genus)", "4930 (genus)"),
  stringsAsFactors = FALSE)

test_that("VAL-1263: the entries of the organism entered are kept and the others lend no gene name", {
  annotations <- uxoAnswer()
  names(annotations)[2L] <- "gene_names"
  fasta <- data.frame(database_id = c("P2", "P4"), gene_name = c("", "fastaD"), stringsAsFactors = FALSE)
  # P2 is a contaminant of another species; P4 has no UniProt entry and takes its FASTA name, as today
  annotations <- rbind(annotations, data.frame(Entry = "P4", gene_names = "fastaD", Gene.Ontology.IDs = NA,
    Organism..ID. = NA, Taxonomic.lineage..Ids. = NA))
  da <- methods::new("da_results_for_enrichment")
  table <- data.frame(Protein.Ids = c("P1", "P2-2", "P3", "P4"), gene_names = c("yfa A", "BOVA", "yfc", "fastaD"),
    gene_name = c("yfa", "BOVA", "yfc", "fastaD"), stringsAsFactors = FALSE)
  da@da_data <- list(one = table)
  cut <- protEnrichOrganismScope(annotations, da, "4932", "Protein.Ids", fasta)
  # 559292 has 4932 in its lineage; 4932 is its own taxon; 9913 is not asked for
  expect_identical(cut$annotations$Entry, c("P1", "P3", "P4"))
  expect_identical(cut$da_results@da_data$one$gene_name, c("yfa", NA, "yfc", "fastaD"))
  expect_identical(cut$da_results@da_data$one$gene_names, c("yfa A", NA, "yfc", "fastaD"))
  # a foreign entry the FASTA names keeps the FASTA's name, as a lookup with the number would give it
  fasta$gene_name[1L] <- "albFasta"
  cut <- protEnrichOrganismScope(annotations, da, "4932", "Protein.Ids", fasta)
  expect_identical(cut$da_results@da_data$one$gene_name, c("yfa", "albFasta", "yfc", "fastaD"))
  # a table from a lookup made with a number is returned as it is
  typed <- annotations[, c("Entry", "gene_names", "Gene.Ontology.IDs")]
  expect_identical(protEnrichOrganismScope(typed, da, "4932", "Protein.Ids", fasta),
    list(annotations = typed, da_results = da))
})

test_that("VAL-1263: the lookup asks for each entry's organism only when no number is entered", {
  asked <- character()
  testthat::local_mocked_bindings(req_perform = function(req, ...) {
    asked <<- c(asked, utils::URLdecode(httr2::url_parse(req$url)$query$fields))
    httr2::response(200L, headers = list(`content-type` = "text/plain"),
      body = charToRaw("Entry\tOrganism (ID)\tTaxonomic lineage (Ids)\nP04637\t9606\t9605 (genus)\n"))
  }, .package = "httr2")
  ask <- function(taxon, filter) {
    asked <<- character()
    utils::capture.output(out <- suppressMessages(directUniprotDownload(data.frame(Protein.Ids = "P04637"),
      tempfile(), taxon, api_delay = 0, organism_filter = filter)))
    list(fields = asked, table = out)
  }
  unset <- ask(NA_real_, FALSE)
  expect_match(unset$fields, "organism_id,lineage_ids$")
  expect_true(all(c("Organism..ID.", "Taxonomic.lineage..Ids.") %in% names(unset$table)))
  expect_identical(ask(9606, TRUE)$fields, UNIPROT_SEARCH_FIELDS_DEFAULT)
  # a mixed species FASTA looked up under every organism, with a number entered, asks what it asked before
  expect_identical(ask(9606, FALSE)$fields, UNIPROT_SEARCH_FIELDS_DEFAULT)
})

test_that("VAL-1263: a project looked up with an empty box gives the enrichment tables of one looked up with the number", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("clusterProfiler")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  raw <- goPropT7Raw()
  foreign <- seq(1L, nrow(raw), by = 7L)
  every <- raw
  every$Organism..ID. <- 999999L
  every$Taxonomic.lineage..Ids. <- "1 (no rank)"
  every$Organism..ID.[foreign] <- 9913L
  typed <- goPropAnnotate(raw[-foreign, ], withr::local_tempdir())
  all_species <- goPropAnnotate(every, withr::local_tempdir())
  run <- function(annotations) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    utils::capture.output(out <- suppressMessages(suppressWarnings(goPropRunProject(root, annotations))))
    goPropRunEvidence(out$state, out$paths$pathway_dir)$tables
  }
  reference <- run(typed)
  expect_identical(run(all_species), reference)
  # the control: were the other species' entries not cut, the tables would differ
  expect_false(identical(run(goPropAnnotate(raw, withr::local_tempdir())), reference))
})

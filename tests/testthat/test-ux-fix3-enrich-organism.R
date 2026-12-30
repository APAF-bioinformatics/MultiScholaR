# VAL-1263 (owner, 29 Dec 2026): annotations looked up under every organism are cut to the organism entered, with the results
# of a lookup made with that number. S-13: a yeast strain number is analysed under the species number; both are kept.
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

test_that("S-13: a strain of a species on g:Profiler's list is analysed under the species number, with both shown", {
  supported <- buildProtEnrichSupportedOrganisms()
  method <- function(taxon) resolveProtEnrichAnalysisMethod(taxon, supported)$methodInfo
  strain <- method("559292")
  expect_identical(strain[c("method", "species_id", "species_taxid", "entered_taxid")],
    list(method = "gprofiler2", species_id = "scerevisiae", species_taxid = "4932", entered_taxid = "559292"))
  expect_identical(strain$species_name, "Saccharomyces cerevisiae (taxonomy ID 4932, used for 559292)")
  expect_identical(method("4932")$species_name, "Saccharomyces cerevisiae")
  expect_null(method("4932")$species_taxid)
  expect_identical(method("999999")$method, "clusterprofiler")
  # E. coli is not on the list, so its strain keeps its number
  expect_identical(method("83333")$species_name, "Taxon ID 83333")
  withr::with_options(list(MultiScholaR.enrichment_strain_species = "strain"),
    expect_identical(method("559292")$method, "clusterprofiler"))
  expect_identical(enrichmentKernelArguments(list(taxon_id = 559292, species_taxon_id = 4932))$taxon_id, 4932)
  expect_identical(enrichmentKernelArguments(list(taxon_id = 9606))$taxon_id, 9606)
  # every species number in the shipped table is one of the thirteen, and none of the thirteen is listed as a strain
  table <- protEnrichStrainTaxa()
  expect_true(all(table$species %in% supported$taxid))
  expect_false(any(table$id %in% supported$taxid))
})

test_that("S-13: a run entered as 559292 asks g:Profiler for yeast and records both numbers", {
  skip_if_not_installed("gprofiler2")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  asked <- character()
  testthat::local_mocked_bindings(gost = function(query, organism, ...) {
    asked <<- c(asked, organism)
    NULL
  }, .package = "gprofiler2")
  annotations <- goPropAnnotate(goPropT7Raw(), withr::local_tempdir())
  root <- withr::local_tempdir()
  utils::capture.output(out <- suppressMessages(suppressWarnings(
    goPropRunProject(root, annotations, organism_taxid = "559292"))))
  expect_identical(unique(asked), "scerevisiae")
  expect_identical(c(out$provenance$values$taxon_id, out$provenance$values$species_taxon_id), c(559292, 4932))
  step <- Filter(function(s) identical(s$operation, "enrichment"),
    jsonlite::read_json(out$record)$steps)[[1L]]
  values <- stats::setNames(lapply(step$parameters, function(p) decodeWorkflowRecordValue(p$value)),
    vapply(step$parameters, `[[`, "", "name"))
  expect_identical(c(values$taxon_id, values$species_taxon_id), c(559292, 4932))
  expect_match(out$run$method$species_name, "taxonomy ID 4932, used for 559292", fixed = TRUE)
})

test_that("S-13: a run that uses no species number declares the parameters it declared before", {
  parameters <- diaEnrichmentOperation()$parameters
  expect_false("species_taxon_id" %in% diaEnrichmentDeclaredNames(parameters, list(taxon_id = 9606)))
  expect_true("species_taxon_id" %in%
    diaEnrichmentDeclaredNames(parameters, list(taxon_id = 559292, species_taxon_id = 4932)))
})

test_that("S-13: a run restored from a step without the species number is described by the method it was run with", {
  supported <- buildProtEnrichSupportedOrganisms()
  group <- list(organism = list(method = function(organismTaxid, supportedOrganisms)
    resolveProtEnrichAnalysisMethod(organismTaxid, supportedOrganisms)))
  old <- omicEnrichRestoredParameters(list(taxon_id = 559292, q_cutoff = 0.05))
  expect_identical(omicEnrichRunMethod(old, group, supported)$method, "clusterprofiler")
  # a step that recorded the species number, and this session's run, follow the rule
  new <- omicEnrichRestoredParameters(list(taxon_id = 559292, species_taxon_id = 4932, q_cutoff = 0.05))
  expect_identical(omicEnrichRunMethod(new, group, supported)$method, "gprofiler2")
  expect_identical(omicEnrichRunMethod(list(organism_taxid = "559292"), group, supported)$method, "gprofiler2")
})

test_that("VAL-1263: a number entered after the import reaches the next Save for Ensembl protein IDs only", {
  skip_if_not(workflowOwnerCapable())
  root <- withr::local_tempdir()
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "entered-number", "DIA"), WorkflowState$new(audit_enabled = FALSE))
  withr::defer(closeDIAStateAdapter(manager))
  manager$.context$reference_states <- TRUE
  # held as the running application holds it: the table is a stored reference, not a data frame
  bus <- function(ids, taxon = NA_integer_, entered = "9606") setDIAOwnedPayload(list(state_manager = manager,
    taxon_id = taxon, taxon_id_entered = entered, column_mapping = list(protein_col = "Protein.Ids")),
    "data_cln", data.frame(Protein.Ids = ids, Intensity = seq_along(ids)), manager = manager)
  ensembl <- c("ENSP00000269305;ENSP00000398846", "ENSP00000275493", "ENSP00000275493")
  workflow <- bus(ensembl)
  expect_true(isSavedWorkflowReference(workflow$data_cln))
  expect_identical(protDesignLookupTaxon(workflow), 9606L)
  # UniProt accessions are looked up under every organism and cut at the run, so nothing changes for them
  expect_identical(protDesignLookupTaxon(bus(c("P04637", "P00533"))), NA_integer_)
  expect_identical(protDesignLookupTaxon(bus(ensembl, taxon = 10090)), 10090)
  expect_identical(protDesignLookupTaxon(bus(ensembl, entered = "")), NA_integer_)
  expect_identical(protDesignLookupTaxon(bus(ensembl, entered = "96a")), NA_integer_)
  # the Save's lookup asks for the conversion under the number entered
  asked <- character()
  testthat::local_mocked_bindings(convertEnsemblToUniprot = function(ids, organism, ...) {
    asked <<- c(asked, organism)
    stop("stop here")
  }, getUniprotAnnotations = function(...) data.frame(Entry = "P04637"))
  utils::capture.output(suppressMessages(suppressWarnings(retrieveProtDesignUniprotAnnotations(manager = manager,
    dataCln = workflow$data_cln, proteinColumn = "Protein.Ids", taxonId = protDesignLookupTaxon(workflow),
    resultsDir = root))))
  expect_identical(asked, "hsapiens")
})

test_that("VAL-1263: the number typed on the Enrichment page is kept for the next Save", {
  workflow <- shiny::reactiveValues()
  testthat::local_mocked_bindings(updateTextInput = function(...) invisible(NULL), .package = "shiny")
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichBusObservers(session, workflow, list(taxon = list(prefill_from = "taxon_id")))
  }, {
    session$setInputs(organism_taxid = "")
    session$setInputs(organism_taxid = "9606")
    expect_identical(shiny::isolate(workflow$taxon_id_entered), "9606")
    expect_null(shiny::isolate(workflow$taxon_id))
  })
})

test_that("VAL-1263: a project that holds no number at all gets the same sentence for Ensembl protein IDs", {
  recorded <- character()
  testthat::local_mocked_bindings(getUniprotAnnotations = function(...) data.frame(Entry = "P1"))
  utils::capture.output(suppressMessages(withCallingHandlers(getUniprotAnnotationsFull(
    data.frame(Protein.Ids = c("ENSP00000269305", "ENSP00000275493")), "Protein.Ids",
    cache_dir = withr::local_tempdir(), taxon_id = NULL),
    warning = function(w) {
      recorded <<- c(recorded, conditionMessage(w))
      invokeRestart("muffleWarning")
    })))
  expect_match(recorded, "no organism number is entered", all = FALSE, fixed = TRUE)
})

test_that("VAL-1263: a project or an import without a number leaves the Enrichment box empty; a typed one stays", {
  shown <- list()
  testthat::local_mocked_bindings(updateTextInput = function(session, inputId, value, ...) shown <<- c(shown, value),
    .package = "shiny")
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichBusObservers(session, workflow, list(taxon = list(prefill_from = "taxon_id")))
  }, {
    session$setInputs(organism_taxid = "")
    workflow$taxon_id <- 9606
    session$flushReact()
    session$setInputs(organism_taxid = "9606")
    # a project without a number is opened: the bus holds none
    workflow$taxon_id <- NULL
    workflow$native_session_restored <- 1
    session$flushReact()
    expect_identical(shown[[length(shown)]], "")
    session$setInputs(organism_taxid = "")
    # typed for this import: other steps and another tab leave it
    session$setInputs(organism_taxid = "10090")
    count <- length(shown)
    workflow$processing_log <- list(setup_import = list(timestamp = 1))
    session$flushReact()
    session$setInputs(organism_taxid = "10090")
    expect_identical(shown[[length(shown)]], "")
    count <- length(shown)
    workflow$processing_log <- list(setup_import = list(timestamp = 1), quality_control = list(done = TRUE))
    session$flushReact()
    expect_length(shown, count)
    # the next import, again without a number
    workflow$processing_log <- list(setup_import = list(timestamp = 2))
    session$flushReact()
    expect_length(shown, count + 1L)
    expect_identical(shown[[length(shown)]], "")
  })
})

test_that("VAL-1203: a number read from an imported folder keeps the folder's source, not 'user'", {
  folder <- withr::local_tempdir()
  jsonlite::write_json(list(organism = list(taxon_id = "10090", organism_name = "Mus musculus", source = "fasta")),
    file.path(folder, "analysis_record.json"), auto_unbox = TRUE)
  got <- protDesignFolderOrganism(folder, NA_integer_, "")
  bus <- list2env(list(prot_design_folder_organism = protDesignFolderSource(folder, NA_integer_)))
  expect_identical(protDesignOrganismSource(bus, got$taxon_id, got$organism_name), "fasta")
  # typed in the window
  expect_null(protDesignFolderSource(folder, 562))
  bus$prot_design_folder_organism <- NULL
  expect_identical(protDesignOrganismSource(bus, 562, "Escherichia coli"), "user")
})

test_that("VAL-1263: the design window and the save question say what an empty organism means", {
  change <- protDesignOrganismChange(list(taxon_id = NA_integer_, organism_name = ""), 9606, "Homo sapiens")
  expect_identical(change, c(from = "none entered", to = "Homo sapiens (9606)"))
})

test_that("VAL-1263: a number none of the looked-up proteins belongs to is refused for that reason", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("clusterProfiler")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  every <- goPropT7Raw()
  every$Organism..ID. <- 9606L
  every$Taxonomic.lineage..Ids. <- "1 (no rank)"
  annotations <- goPropAnnotate(every, withr::local_tempdir())
  said <- tryCatch({
    utils::capture.output(suppressMessages(suppressWarnings(
      goPropRunProject(withr::local_tempdir(), annotations, organism_taxid = "10116"))))
    ""
  }, error = function(e) conditionMessage(e))
  expect_match(said, "for organism 10116, and none of the looked-up proteins belongs to it", fixed = TRUE)
})

test_that("VAL-1263 (N11): the Enrichment notice never advises a second Save beside the refusal; the Design step still does", {
  outcome <- list(reason = "no_uniprot_accessions", requested = 0L)
  annotations <- structure(data.frame(Entry = character()), annotation_outcome = outcome)
  shown <- workflowEnrichmentAnnotationProblem(annotations, list())$notice
  expect_match(shown, "no protein identifiers to look up.", fixed = TRUE)
  expect_false(grepl("Save the design again", shown, fixed = TRUE))
  expect_match(uniprotAnnotationNotice(outcome), "Save the design again", fixed = TRUE)
})

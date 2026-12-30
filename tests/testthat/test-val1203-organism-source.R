# VAL-1203 (4): the analysis record states where the organism came from (`user`, `fasta` or `default`), beside the organism,
# and the .xlsx and .docx record views show the organism, its taxon and that source. A record written before the source was
# kept loads, replays and shows "not recorded". No result or default changes.

library(testthat)

# Copied unchanged from tests/testthat/test-workflow-analysis-record.R at 9bc712987: lines 3-28 (`analysisRecordFixture`).
analysisRecordFixture <- function(root) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "record-test", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$setWorkflowType("DIA")
    manager$.context$reference_states <- TRUE
    peptide <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    peptide@args$filterMinNumPeptidesPerSample <- list(peptides_per_sample_cutoff = 500,
        inclusion_list = paste0("sample_", seq_len(40)))
    manager$saveState("raw_data_s4", peptide, list(), "imported")
    filtered <- peptide
    filtered@args$srlQvalueProteotypicPeptideClean <- list(qvalue_threshold = 0.05, global_qvalue_threshold = 0.01,
        global_pg_qvalue_threshold = 0.01, confidence_provenance_mode = "diann_main_report")
    entry <- workflowOperationEntry("peptide_qvalue_filter")
    setDIAStepProvenance(manager, "peptide_qvalue_filter", "whole", entry$parameters)
    manager$saveState("qvalue_filtered", filtered, list(proteotypic_only = TRUE), "q-value filter")
    fasta <- file.path(root, "proteins.fasta")
    writeLines(c(">sp|P1|ONE", "MPEPTIDE"), fasta)
    recordDIAWorkflowInputs(manager, c(fasta = fasta))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    protein@args$chooseBestProteinAccession <- list(delim = ";", aggregation_method = "mean")
    entry <- workflowOperationEntry("protein_accession_cleanup")
    setDIAStepProvenance(manager, "protein_accession_cleanup", "whole", entry$parameters)
    manager$saveState("protein_accession_cleaned", protein, list(delimiter = ";", aggregation_method = "mean",
        fasta_sha256 = digest::digest(file = fasta, algo = "sha256")), "accession cleanup")
    recordWorkflowExternalResource(manager, "string-db", "12.0", "api_version", query_summary = "fixture")
    list(manager = manager, peptide = peptide, fasta = fasta)
}

# Copied unchanged from tests/testthat/test-workflow-analysis-record.R at 9bc712987: `docxText`.
docxText <- function(path) {
    directory <- withr::local_tempdir(.local_envir = parent.frame())
    utils::unzip(path, files = "word/document.xml", exdir = directory)
    xml <- paste(readLines(file.path(directory, "word", "document.xml"), warn = FALSE), collapse = "")
    gsub("<[^>]+>", "", xml)
}

val1203Fixture <- function() {
    fixture <- analysisRecordFixture(withr::local_tempdir(.local_envir = parent.frame()))
    withr::defer(closeDIAStateAdapter(fixture$manager), envir = parent.frame())
    fixture$manager
}

val1203Organism <- function(manager) buildWorkflowAnalysisRecord(manager)$organism

test_that("VAL-1203: recordWorkflowOrganism records each source with the organism, and a value that is not a source records none", {
    manager <- val1203Fixture()
    for (source in c("user", "fasta", "default")) {
        recordWorkflowOrganism(manager, 562L, "Escherichia coli", source = source)
        expect_identical(val1203Organism(manager)$source, source)
    }
    recordWorkflowOrganism(manager, 562L, "Escherichia coli", source = "mixed")
    expect_null(val1203Organism(manager)$source)
    expect_identical(val1203Organism(manager)$taxon_id, "562")
})

test_that("VAL-1203: the import screen's organism is recorded with the source the screen resolved (FASTA, default, user)", {
    manager <- val1203Fixture()
    bus <- list2env(list(state_manager = manager))
    fasta <- withr::local_tempfile(fileext = ".fasta")
    writeLines(">sp|P1|A A OS=Escherichia coli OX=562 GN=a PE=1 SV=1", fasta)
    none <- withr::local_tempfile(fileext = ".fasta")
    writeLines(">sp|P1|A", none)
    recordProtImportOrganismSource(bus, resolveProtImportOrganism(9606, "Homo sapiens", fasta))
    expect_identical(val1203Organism(manager)[c("taxon_id", "organism_name", "source")],
        list(taxon_id = "562", organism_name = "Escherichia coli", source = "fasta"))
    recordProtImportOrganismSource(bus, resolveProtImportOrganism(9606, "Homo sapiens", none))
    expect_identical(val1203Organism(manager)[c("taxon_id", "source")], list(taxon_id = "9606", source = "default"))
    # OS-01: the untouched boxes can hold an earlier FASTA's organism; that is not the default, so no source is recorded
    recordProtImportOrganismSource(bus, resolveProtImportOrganism(562, "Escherichia coli", none))
    expect_identical(val1203Organism(manager)[c("taxon_id", "organism_name")], list(taxon_id = "562", organism_name = "Escherichia coli"))
    expect_null(val1203Organism(manager)$source)
    recordProtImportOrganismSource(bus, resolveProtImportOrganism(10090, "Mus musculus", fasta, touched = TRUE))
    expect_identical(val1203Organism(manager)[c("taxon_id", "organism_name", "source")],
        list(taxon_id = "10090", organism_name = "Mus musculus", source = "user"))
    # a mixed-species import records no source until the organism is chosen
    recordProtImportOrganismSource(bus, resolveProtImportOrganism(9606, "Homo sapiens", fasta, mixedSpecies = TRUE))
    expect_identical(val1203Organism(manager)$taxon_id, "9606")
    expect_null(val1203Organism(manager)$source)
})

test_that("VAL-1203: the organism chosen in the mixed-species dialog is recorded as chosen by the user", {
    manager <- val1203Fixture()
    recordWorkflowOrganism(manager, 9606L, "Homo sapiens")
    bus <- list2env(list(state_manager = manager, config_list = list()))
    mapping <- data.frame(uniprot_acc = c("P1", "P2"), organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), stringsAsFactors = FALSE)
    localData <- list2env(list(organism_distribution = data.frame(organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), protein_count = 1:2, percentage = 50, stringsAsFactors = FALSE),
        organism_mapping = mapping, waiting_for_organism_selection = TRUE))
    withDIAStateScope(manager, function() confirmProtImportOrganismSelection(selectedTaxon = 10090L, filterToOrganism = FALSE,
        workflowData = bus, localData = localData, session = structure(list(), class = "MockShinySession"),
        updateNumericInput = function(...) NULL, updateTextInput = function(...) NULL, showNotification = function(...) NULL,
        removeModal = function() NULL, logInfo = function(...) NULL, complete = function(notify) NULL))
    expect_identical(val1203Organism(manager)[c("taxon_id", "source")], list(taxon_id = "10090", source = "user"))
})

test_that("VAL-1203: the design window's source is read before the bus takes the organism", {
    manager <- val1203Fixture()
    bus <- list2env(list(state_manager = manager, config_list = list()))
    # a fresh session: no organism on the bus; the window's boxes start empty (VAL-1263), so an entered one is the user's
    expect_identical(protDesignOrganismSource(bus, 9606, "Homo sapiens"), "user")
    expect_null(protDesignOrganismSource(bus, NA_real_, ""))
    expect_identical(protDesignOrganismSource(bus, 10090, "Mus musculus"), "user")
    # a bus and record that agree keep the recorded source; an edited box is the user's
    recordWorkflowOrganism(manager, 562L, "Escherichia coli", source = "fasta")
    bus$taxon_id <- 562L
    bus$organism_name <- "Escherichia coli"
    expect_identical(protDesignOrganismSource(bus, 562, "Escherichia coli"), "fasta")
    expect_identical(protDesignOrganismSource(bus, 10090, "Mus musculus"), "user")
    # an organism on the bus that no record states (an older session) is not guessed
    bus$taxon_id <- 7227L
    bus$organism_name <- "Drosophila melanogaster"
    expect_null(protDesignOrganismSource(bus, 7227, "Drosophila melanogaster"))
})

test_that("VAL-1203: an organism-only Save through Import Existing Design records the user's edit as its source", {
    manager <- val1203Fixture()
    recordWorkflowOrganism(manager, 9606L, "Homo sapiens", source = "default")
    bus <- list2env(list(state_manager = manager, config_list = list(), taxon_id = 9606L, organism_name = "Homo sapiens"))
    testthat::local_mocked_bindings(invalidateProtAnnotations = function(...) NULL, setOmicsDaBack = function(...) NULL,
        removeOmicIntegrationInput = function(...) NULL)
    carryProtDesignOrganism(bus, list(), 10090L, "Mus musculus")
    expect_identical(val1203Organism(manager)[c("taxon_id", "organism_name", "source")],
        list(taxon_id = "10090", organism_name = "Mus musculus", source = "user"))
})

test_that("VAL-1203: a record without a source loads, validates, and its views say 'not recorded'", {
    manager <- val1203Fixture()
    recordWorkflowOrganism(manager, 9606L, "Homo sapiens") # as the store of the earlier release recorded it
    record <- buildWorkflowAnalysisRecord(manager)
    expect_null(record$organism$source)
    expect_true(validateWorkflowAnalysisRecord(record)$valid)
    json <- withr::local_tempfile(fileext = ".json")
    writeWorkflowAnalysisRecord(manager, json)
    back <- jsonlite::read_json(json, simplifyVector = FALSE)
    organism <- workflowAnalysisRecordTables(back)$organism
    expect_identical(organism$value, c("Homo sapiens", "9606", "not recorded"))
    # a record from before the organism was kept at all has no organism table
    back$organism <- NULL
    expect_null(workflowAnalysisRecordTables(back)$organism)
})

test_that("VAL-1203: the .xlsx and .docx views show the organism, its taxon and its source", {
    skip_if_not(rmarkdown::pandoc_available())
    skip_if(!nzchar(system.file("reports", "shared", "analysis_record_SI.rmd", package = "MultiScholaR")))
    manager <- val1203Fixture()
    recordWorkflowOrganism(manager, 562L, "Escherichia coli", source = "fasta")
    json <- withr::local_tempfile(fileext = ".json")
    writeWorkflowAnalysisRecord(manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    xlsx <- withr::local_tempfile(fileext = ".xlsx")
    writeWorkflowAnalysisRecordWorkbook(record, xlsx)
    sheet <- openxlsx::read.xlsx(xlsx, "organism")
    expect_identical(sheet$value, c("Escherichia coli", "562", "read from the FASTA file"))
    out <- withr::local_tempdir()
    docx <- renderWorkflowAnalysisRecord(json, out, "docx")
    text <- docxText(docx)
    expect_match(text, "Escherichia coli", fixed = TRUE)
    expect_match(text, "562", fixed = TRUE)
    expect_match(text, "read from the FASTA file", fixed = TRUE)
})

test_that("VAL-1203 (OS-04): a recorded FASTA source is dropped when the applied FASTA is not the recorded input", {
    fixture <- analysisRecordFixture(withr::local_tempdir())
    manager <- fixture$manager
    withr::defer(closeDIAStateAdapter(manager))
    recordWorkflowOrganism(manager, 562L, "Escherichia coli", source = "fasta")
    bus <- list2env(list(state_manager = manager, taxon_id = 562L, organism_name = "Escherichia coli"))
    other <- withr::local_tempfile(fileext = ".fasta")
    writeLines(c(">sp|P9|OTHER", "MOTHERPEPTIDE"), other)
    expect_identical(protDesignOrganismSource(bus, 562, "Escherichia coli", fixture$fasta), "fasta")
    expect_null(protDesignOrganismSource(bus, 562, "Escherichia coli", other))
    # a limited Save that changes only the FASTA drops it too
    testthat::local_mocked_bindings(recordDIAWorkflowInputs = function(...) invisible(NULL))
    hydrate <- function(workflowData, ...) workflowData$aa_seq_tbl_final <- data.frame(a = 1)
    carryProtDesignLimited(bus, list(), list(importPath = dirname(other), fastaPath = other), 562L, "Escherichia coli",
        list(fasta = list(source = "fasta_new", file = other)), hydrate, notify = function(...) invisible(NULL))
    expect_identical(val1203Organism(manager)[c("taxon_id", "organism_name")],
        list(taxon_id = "562", organism_name = "Escherichia coli"))
    expect_null(val1203Organism(manager)$source)
})

test_that("VAL-1203 (OS-02): the real folder import records the organism's source on a bus that holds none", {
    fixture <- analysisRecordFixture(withr::local_tempdir())
    manager <- fixture$manager
    withr::defer(closeDIAStateAdapter(manager))
    workflow <- list2env(list(state_manager = manager, config_list = list()))
    folder <- withr::local_tempdir()
    testthat::local_mocked_bindings(recordDIAWorkflowInputs = function(...) invisible(NULL),
        rememberOmicsDesignCommit = function(...) invisible(NULL), notifyProtDesignLog2Counts = function(...) invisible(NULL))
    run <- function(taxon, name) suppressMessages(runProtDesignImportConfirmationFlowNow(workflow, list(source_dir = folder),
        list(importPath = folder, fastaPath = NULL, designFile = file.path(folder, "design_matrix.tab")), list(), taxon, name,
        NULL, NULL, "done", "importing_design", hydrateFastaSidecar = function(...) invisible(NULL),
        hydrateUniprotSidecar = function(...) invisible(NULL),
        initializeWorkflowState = function(workflowData, taxonId, organismName, ...) {
            workflowData$taxon_id <- taxonId
            workflowData$organism_name <- organismName
            "DIA"
        }, buildStateCheckpointFn = function(...) "protein_s4_initial", completePostCheckpointFn = function(...) NULL))
    run(9606L, "Homo sapiens") # VAL-1263: the window's boxes start empty, so an entered one is the user's
    expect_identical(val1203Organism(manager)[c("taxon_id", "source")], list(taxon_id = "9606", source = "user"))
    run(10090L, "Mus musculus")
    expect_identical(val1203Organism(manager)[c("taxon_id", "source")], list(taxon_id = "10090", source = "user"))
    # unedited again: the bus and the head agree, so the recorded source is kept
    run(10090L, "Mus musculus")
    expect_identical(val1203Organism(manager)[c("taxon_id", "source")], list(taxon_id = "10090", source = "user"))
})

# Copied from tests/testthat/test-workflow-gui-memory-lifetimes.R at 9bc712987 ("DIA import persists one sanitized table
# and releases it before FASTA"), with the owner on reference states and the FASTA a real file.
val1203ImportScreen <- function(header) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    fasta <- file.path(root, "proteins.fasta")
    writeLines(c(header, "MPEPTIDEK"), fasta)
    original <- data.frame(Run = c("A B", "a-b", "A B"), Protein.Group = c("p1", NA, "p1"),
        Stripped.Sequence = factor(c("pep1", "pep2", "pep1"), levels = c("unused", "pep1", "pep2")),
        Precursor.Normalised = c(Inf, NA_real_, 0),
        Batch = factor(c("b2", "b1", "b2"), levels = c("b3", "b1", "b2")))
    imported <- list(data = original, data_type = "peptide", column_mapping = list(
        protein_col = "Protein.Group", peptide_col = "Stripped.Sequence", run_col = "Run",
        quantity_col = "Precursor.Normalised", qvalue_col = "Q.Value", pg_qvalue_col = "PG.Q.Value"))
    out <- new.env(parent = emptyenv())
    shiny::testServer(function(input, output, session) {
        workflow <- shiny::reactiveValues(state_manager = newDIAStateAdapter(
            newWorkflowEntityStore(root, "import-life", "DIA"), WorkflowState$new(audit_enabled = FALSE)),
            tab_status = list(), processing_log = list())
        manager <- workflow$state_manager
        manager$.context$reference_states <- TRUE
        attachDIAStateSession(manager, session, workflow)
        local_data <- createProtImportLocalData()
        registerProtImportObservers(input, output, session, workflow, local_data,
            list(source_dir = root), FALSE, function() "fixture.tsv", function() fasta,
            function() "diann", startProcessingFn = function(...) NULL,
            runFormatDetectionFn = function(...) NULL,
            readDataWithStatusFn = function(...) imported,
            loadConfigurationResourcesFn = function(...) NULL,
            processFastaDataFn = function(...) NULL)
    }, {
        session$setInputs(sanitize_names = TRUE, organism_name = "", taxon_id = NA, process_data = 1L) # VAL-1263: empty boxes
        out$organism <- manager$.context$snapshot$organism
    })
    out$organism
}

test_that("VAL-1203 (OS-02): the real import screen records 'fasta' for a FASTA with one OX= taxon and nothing for none", {
    skip_if_not(workflowOwnerCapable())
    fromFasta <- val1203ImportScreen(">sp|P1|A A OS=Escherichia coli OX=562 GN=a PE=1 SV=1")
    expect_identical(fromFasta[c("taxon_id", "organism_name", "source")],
        list(taxon_id = "562", organism_name = "Escherichia coli", source = "fasta"))
    unlabelled <- val1203ImportScreen(">sp|P1|A")
    expect_null(unlabelled) # VAL-1263: nothing read and nothing typed records no organism
})

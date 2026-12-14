# KIT-415: on the proteomics owner path, the mixed-species organism filter replaces the imported table; the stored import
# metadata must then name the filtered table, or the design step refuses ("saved import metadata is missing or
# mismatched", saved_entity_corrupt) and Save Design and the design-only import (KIT-350) fail. Promoted from the
# reproduction test-d3-organism-filter-save-design.R (branch d3-repro, 9a4a3920); a refusal is a failure here.

kit415Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

kit415Mapping <- function(ids, human) {
    data.frame(uniprot_acc = ids, organism_name = ifelse(ids %in% human, "Homo sapiens", "Mus musculus"),
        taxon_id = ifelse(ids %in% human, 9606L, 10090L), stringsAsFactors = FALSE)
}

# The user confirms the human organism with "filter to this organism" ticked (the real confirm function).
kit415Confirm <- function(manager, workflow, mapping, filter = TRUE) {
    localData <- list2env(list(organism_distribution = data.frame(organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), protein_count = as.integer(table(mapping$taxon_id)), percentage = 50,
        stringsAsFactors = FALSE), organism_mapping = mapping, waiting_for_organism_selection = TRUE))
    withDIAStateScope(manager, function() confirmProtImportOrganismSelection(selectedTaxon = 9606L,
        filterToOrganism = filter, workflowData = workflow, localData = localData,
        session = structure(list(), class = "MockShinySession"), updateNumericInput = function(...) NULL,
        updateTextInput = function(...) NULL, showNotification = function(...) NULL, removeModal = function() NULL,
        logInfo = function(...) NULL, complete = function(notify) NULL,
        normalizeUniprot = function(x, remove_isoform = TRUE) x, cleanAcc = identity))
}

kit415Workflow <- function(root, format, type, env = parent.frame()) {
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = type))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, kit415Session(), format, "iq", data_type = "protein")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    list(workflow = workflow, manager = manager, paths = paths)
}

# A Spectronaut report of 8 proteins and 6 runs, imported as the module does.
kit415SpectronautRoute <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    ids <- sprintf("P%05d", 1:8)
    values <- matrix(round(2^(10 + seq_len(length(ids) * length(runs)) / 10), 1), length(ids), length(runs),
        dimnames = list(ids, runs))
    report <- file.path(root, "spectronaut.tsv")
    utils::write.table(data.frame(PG.ProteinGroups = rep(ids, length(runs)), R.FileName = rep(runs, each = length(ids)),
        PG.Quantity = as.vector(values), PG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    route <- kit415Workflow(root, "spectronaut", "LFQ", env)
    withDIAStateScope(route$manager, function() {
        registerDIAInputFiles(route$manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report))
        applyProtImportResultToWorkflow(route$workflow, imported, "spectronaut", fasta, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
        completeDIAInputFiles(route$manager)
    })
    c(route, list(runs = runs, ids = ids, mapping = kit415Mapping(ids, ids[1:4])))
}

kit415Design <- function(route) {
    withDIAStateScope(route$manager, function() {
        buildDIAReferenceDesignState(route$manager, getDIAReactiveReference(function() route$workflow$data_tbl),
            route$workflow$config_list, route$workflow$column_mapping)
    })
}

test_that("KIT-415 check 3: after the filter the stored import metadata names the filtered table", {
    skip_if_not(workflowOwnerCapable())
    route <- kit415SpectronautRoute()
    before <- getDIAImportMetadata(route$manager)
    expect_true(kit415Confirm(route$manager, route$workflow, route$mapping))
    metadata <- getDIAImportMetadata(route$manager)
    expect_identical(metadata$reference_id, route$workflow$data_tbl$entity_id)
    expect_setequal(metadata$protein_ids, route$ids[1:4])
    expect_identical(metadata$column_mapping, before$column_mapping)
    expect_identical(metadata$import_summary$n_proteins, 4L)
})

test_that("KIT-415 check 1: the design step builds after the filter; the unfiltered route is unchanged", {
    skip_if_not(workflowOwnerCapable())
    route <- kit415SpectronautRoute()
    expect_true(kit415Confirm(route$manager, route$workflow, route$mapping))
    filtered <- withDIAStateScope(route$manager, function() resolveDIAOwnedValue(route$workflow$data_tbl, route$manager))
    expect_setequal(unique(filtered$PG.ProteinGroups), route$ids[1:4])
    initial <- kit415Design(route)
    expect_setequal(as.character(initial$design_matrix$Run), route$runs)

    plain <- kit415SpectronautRoute()
    expect_true(kit415Confirm(plain$manager, plain$workflow, plain$mapping, filter = FALSE))
    expect_setequal(as.character(kit415Design(plain)$design_matrix$Run), plain$runs)
})

test_that("KIT-415 check 2: Save Design succeeds after the filter and saves the filtered proteins and all runs", {
    skip_if_not(workflowOwnerCapable())
    route <- kit415SpectronautRoute()
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    expect_true(kit415Confirm(route$manager, route$workflow, route$mapping))
    initial <- kit415Design(route)
    design <- as.data.frame(initial$design_matrix, stringsAsFactors = FALSE)
    design$group <- sub("_[0-9]+$", "", design$Run)
    design$replicates <- as.integer(sub("^.*_", "", design$Run))
    route$workflow$design_matrix <- design
    saved <- withDIAStateScope(route$manager, function() suppressMessages(runProtDesignBuilderSaveFlow(
        list(design_matrix = design, contrasts_tbl = NULL, config_list = list()), route$workflow, route$paths, session = NULL)))
    expect_true(saved)
    object <- route$manager$getState("protein_s4_initial")
    expect_setequal(as.character(object@design_matrix[[object@sample_id]]), route$runs)
    expect_setequal(unique(object@protein_quant_table[[object@protein_id_column]]), route$ids[1:4])
})

test_that("KIT-415 (KIT-350 route): the design-only import's session data builds after the filter", {
    skip_if_not(workflowOwnerCapable())
    route <- kit415SpectronautRoute()
    expect_true(kit415Confirm(route$manager, route$workflow, route$mapping))
    session <- protDesignSessionData(route$workflow)
    expect_setequal(session$runs, route$runs)
})

test_that("KIT-415 check 4: a PSM import keeps its roll-up fact through the filter, with the new reference", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    imported <- suppressMessages(suppressWarnings(importProteomeDiscovererTMTData(
        kit302WritePsm(kit302PlantedPsms(), tempfile(fileext = ".txt")),
        psm_rollup = list(q_threshold = 0.01, interference_cut = NULL, mapping = NULL))))
    route <- kit415Workflow(root, "pd_tmt", "TMT")
    withDIAStateScope(route$manager, function() {
        applyProtImportResultToWorkflow(route$workflow, imported, "pd_tmt", NULL, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
    })
    rollup <- getDIAImportMetadata(route$manager)$import_summary$psm_rollup
    expect_false(is.null(rollup))
    proteins <- getDIAImportMetadata(route$manager)$protein_ids
    mapping <- kit415Mapping(unique(proteins), proteins[1])
    expect_true(kit415Confirm(route$manager, route$workflow, mapping))
    metadata <- getDIAImportMetadata(route$manager)
    expect_identical(metadata$reference_id, route$workflow$data_tbl$entity_id)
    expect_identical(metadata$import_summary$psm_rollup, rollup)
    record <- withDIAStateScope(route$manager, function() buildWorkflowAnalysisRecord(route$manager))
    expect_identical(record$psm_rollup$counts, rollup$counts)
})

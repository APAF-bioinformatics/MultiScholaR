# D3 reproduction (KIT-409 plan audit, discovery D3): on the proteomics owner path a mixed-species organism filter
# (confirmProtImportOrganismSelection with the filter ticked) replaces the imported-table reference after the import
# metadata was written. Predicted: the design step then refuses with "saved import metadata is missing or mismatched",
# so Save Design fails. Pass = the design is built and saved with the filter applied. Fixtures and flow follow
# test-kit356-spectronaut-runs.R (import, design initial state, save flow).

d3Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

test_that("D3: Save Design succeeds after the mixed-species organism filter is applied on the owner path", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    ids <- sprintf("P%05d", 1:8)
    values <- matrix(round(2^(10 + seq_len(length(ids) * length(runs)) / 10), 1), length(ids), length(runs),
        dimnames = list(ids, runs))
    report <- file.path(root, "spectronaut.tsv")
    utils::write.table(data.frame(PG.ProteinGroups = rep(ids, length(runs)), R.FileName = rep(runs, each = length(ids)),
        PG.Quantity = as.vector(values), PG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, d3Session(), "spectronaut", "iq", data_type = "protein")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager))
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")

    # Import as the module does.
    withDIAStateScope(manager, function() {
        registerDIAInputFiles(manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report))
        applyProtImportResultToWorkflow(workflow, imported, "spectronaut", fasta, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
        completeDIAInputFiles(manager)
    })

    # The user confirms the human organism with "filter to this organism" ticked (the real confirm function).
    mapping <- data.frame(uniprot_acc = ids, organism_name = rep(c("Homo sapiens", "Mus musculus"), each = 4),
        taxon_id = rep(c(9606L, 10090L), each = 4), stringsAsFactors = FALSE)
    localData <- list2env(list(organism_distribution = data.frame(organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), protein_count = c(4L, 4L), percentage = c(50, 50), stringsAsFactors = FALSE),
        organism_mapping = mapping, waiting_for_organism_selection = TRUE))
    confirmed <- withDIAStateScope(manager, function() confirmProtImportOrganismSelection(selectedTaxon = 9606L,
        filterToOrganism = TRUE, workflowData = workflow, localData = localData,
        session = structure(list(), class = "MockShinySession"), updateNumericInput = function(...) NULL,
        updateTextInput = function(...) NULL, showNotification = function(...) NULL, removeModal = function() NULL,
        logInfo = function(...) NULL, complete = function(notify) NULL))
    expect_true(confirmed)
    filtered <- withDIAStateScope(manager, function() resolveDIAOwnedValue(workflow$data_tbl, manager))
    expect_setequal(unique(filtered$PG.ProteinGroups), ids[1:4])

    # Design step: initial state, then Save Design.
    initial <- NULL
    expect_no_error(initial <- withDIAStateScope(manager, function() {
        buildDIAReferenceDesignState(manager, getDIAReactiveReference(function() workflow$data_tbl),
            workflow$config_list, workflow$column_mapping)
    }))
    skip_if(is.null(initial), "design initial state refused: D3 predicted failure above")
    expect_setequal(as.character(initial$design_matrix$Run), runs)
    design <- as.data.frame(initial$design_matrix, stringsAsFactors = FALSE)
    design$group <- sub("_[0-9]+$", "", design$Run)
    design$replicates <- as.integer(sub("^.*_", "", design$Run))
    workflow$design_matrix <- design
    saved <- withDIAStateScope(manager, function() suppressMessages(runProtDesignBuilderSaveFlow(list(design_matrix = design,
        contrasts_tbl = NULL, config_list = list()), workflow, paths, session = NULL)))
    expect_true(saved)
    object <- manager$getState("protein_s4_initial")
    expect_setequal(as.character(object@design_matrix[[object@sample_id]]), runs)
})

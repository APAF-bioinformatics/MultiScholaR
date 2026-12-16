# KIT-415 landing note: a MaxQuant owner import with one box off keeps its recorded import_options through the
# mixed-species organism filter (R/func_prot_import_organisms.R, the re-record after the data_tbl save).
# The route is the one of test-kit415-organism-filter-save-design.R (owner bound by initializeDIANativeImport, import
# applied by applyProtImportResultToWorkflow, real confirmProtImportOrganismSelection); helpers are repeated because
# test files do not share them.

test_that("KIT-415: a MaxQuant import with the LFQ box off keeps import_options through the organism filter", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    ids <- sprintf("P%05d", 1:8)
    human <- ids[1:4]
    runs <- c("WT_1", "WT_2", "KO_1", "KO_2")
    table <- data.frame(Protein.IDs = ids, Potential.contaminant = "", Reverse = "", check.names = FALSE)
    for (run in runs) {
        table[[paste0("LFQ.intensity.", run)]] <- round(2^(10 + seq_along(ids) / 3), 1)
        table[[paste0("Intensity.", run)]] <- round(2^(11 + seq_along(ids) / 3), 1)
    }
    input_path <- file.path(root, "proteinGroups.txt")
    utils::write.table(table, input_path, sep = "\t", row.names = FALSE, quote = FALSE)
    imported <- suppressWarnings(suppressMessages(importMaxQuantData(input_path, use_lfq = FALSE)))
    expect_false(imported$import_options$use_lfq)

    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"),
        peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, session, "maxquant", "iq", data_type = "protein")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager))
    withDIAStateScope(manager, function() {
        applyProtImportResultToWorkflow(workflow, imported, "maxquant", NULL, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
    })

    before <- getDIAImportMetadata(manager)$import_summary$import_options
    expect_false(is.null(before))
    expect_false(before$use_lfq)
    expect_identical(before$quantity_used, "intensity")

    mapping <- data.frame(uniprot_acc = ids, organism_name = ifelse(ids %in% human, "Homo sapiens", "Mus musculus"),
        taxon_id = ifelse(ids %in% human, 9606L, 10090L), stringsAsFactors = FALSE)
    localData <- list2env(list(organism_distribution = data.frame(organism_name = c("Homo sapiens", "Mus musculus"),
        taxon_id = c(9606L, 10090L), protein_count = as.integer(table(mapping$taxon_id)), percentage = 50,
        stringsAsFactors = FALSE), organism_mapping = mapping, waiting_for_organism_selection = TRUE))
    confirmed <- withDIAStateScope(manager, function() confirmProtImportOrganismSelection(selectedTaxon = 9606L,
        filterToOrganism = TRUE, workflowData = workflow, localData = localData,
        session = structure(list(), class = "MockShinySession"), updateNumericInput = function(...) NULL,
        updateTextInput = function(...) NULL, showNotification = function(...) NULL, removeModal = function() NULL,
        logInfo = function(...) NULL, complete = function(notify) NULL,
        normalizeUniprot = function(x, remove_isoform = TRUE) x, cleanAcc = identity))
    expect_true(confirmed)

    metadata <- getDIAImportMetadata(manager)
    expect_identical(metadata$reference_id, workflow$data_tbl$entity_id)
    expect_identical(metadata$import_summary$import_options, before)
    record <- withDIAStateScope(manager, function() buildWorkflowAnalysisRecord(manager))
    expect_false(is.null(record$import_options))
    expect_identical(record$import_options$quantity_used, "intensity")
})

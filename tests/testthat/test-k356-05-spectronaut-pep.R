# K356-05: the Spectronaut PEP.Quantity option (quantity_type = "pep") reaches the design save. The test asserts the
# correct behaviour: the save succeeds and the saved protein table holds one numeric row per protein, with the file's
# runs. It follows test-kit356-spectronaut-runs.R, with the peptide option the UI offers.

k35605Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

# Three peptides per protein and run, as a Spectronaut peptide-level report has.
k35605Report <- function(root, runs, ids) {
    grid <- expand.grid(pep = 1:3, id = ids, run = runs, stringsAsFactors = FALSE)
    report <- file.path(root, "spectronaut_pep.tsv")
    utils::write.table(data.frame(PG.ProteinGroups = grid$id, EG.ModifiedSequence = paste0("_PEP", grid$pep, "K_"),
        R.FileName = grid$run, PEP.Quantity = round(2^(10 + seq_len(nrow(grid)) / 50), 1), PG.Qvalue = 0.001,
        EG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
    report
}

test_that("K356-05: a Spectronaut PEP.Quantity import is saved as one numeric row per protein with the file's runs", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    ids <- sprintf("P%05d", 1:8)
    report <- k35605Report(root, runs, ids)
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    # The GUI passes data_type "peptide" for the PEP.Quantity option (R/mod_prot_import_server_helpers.R).
    initializeDIANativeImport(workflow, paths, k35605Session(), "spectronaut", "iq", data_type = "peptide")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager))
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    initial <- withDIAStateScope(manager, function() {
        registerDIAInputFiles(manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report, quantity_type = "pep"))
        applyProtImportResultToWorkflow(workflow, imported, "spectronaut", fasta, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
        completeDIAInputFiles(manager)
        buildDIAReferenceDesignState(manager, getDIAReactiveReference(function() workflow$data_tbl),
            workflow$config_list, workflow$column_mapping)
    })
    expect_setequal(as.character(initial$design_matrix$Run), runs)
    design <- as.data.frame(initial$design_matrix, stringsAsFactors = FALSE)
    design$group <- sub("_[0-9]+$", "", design$Run)
    design$replicates <- as.integer(sub("^.*_", "", design$Run))
    workflow$design_matrix <- design
    saved <- withDIAStateScope(manager, function() suppressMessages(runProtDesignBuilderSaveFlow(list(design_matrix = design,
        contrasts_tbl = NULL, config_list = list()), workflow, paths, session = NULL)))
    expect_true(saved)
    object <- manager$getState("protein_s4_initial")
    quant <- as.data.frame(object@protein_quant_table)
    expect_equal(nrow(quant), length(ids))
    expect_true(all(runs %in% names(quant)))
    expect_true(all(vapply(quant[runs], is.numeric, logical(1))))
})

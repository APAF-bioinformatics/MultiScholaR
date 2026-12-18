# KIT-356: a Spectronaut report reaches the proteomics design step with its runs. The design step reads the run
# identifier from a column named `Run`; the Spectronaut reader kept `R.FileName`, so the step found no runs. The reader
# now gives the run column the name the other formats' readers give it (`Run`).

kit356Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

kit356Report <- function(root, runs, ids) {
    values <- matrix(round(2^(10 + seq_len(length(ids) * length(runs)) / 10), 1), length(ids), length(runs),
        dimnames = list(ids, runs))
    report <- file.path(root, "spectronaut.tsv")
    utils::write.table(data.frame(PG.ProteinGroups = rep(ids, length(runs)), R.FileName = rep(runs, each = length(ids)),
        PG.Quantity = as.vector(values), PG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
    report
}

test_that("KIT-356: the Spectronaut reader names its run column Run, with the runs of the file", {
    root <- withr::local_tempdir()
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    imported <- suppressMessages(importSpectronautData(kit356Report(root, runs, sprintf("P%05d", 1:8))))
    expect_identical(imported$column_mapping$run_col, "Run")
    expect_true("Run" %in% names(imported$data))
    expect_false("R.FileName" %in% names(imported$data))
    expect_setequal(imported$data$Run, runs)
})

test_that("KIT-356: a Spectronaut report is imported, its design built from the file's runs and saved", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
    ids <- sprintf("P%05d", 1:8)
    report <- kit356Report(root, runs, ids)
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, kit356Session(), "spectronaut", "iq", data_type = "protein")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager))
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    # Import, then the design step's initial state: its runs are the file's runs.
    initial <- withDIAStateScope(manager, function() {
        registerDIAInputFiles(manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report))
        applyProtImportResultToWorkflow(workflow, imported, "spectronaut", fasta, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
        completeDIAInputFiles(manager)
        buildDIAReferenceDesignState(manager, getDIAReactiveReference(function() workflow$data_tbl),
            workflow$config_list, workflow$column_mapping)
    })
    expect_setequal(as.character(initial$design_matrix$Run), runs)
    # Group the runs as the builder does, then save.
    design <- as.data.frame(initial$design_matrix, stringsAsFactors = FALSE)
    design$group <- sub("_[0-9]+$", "", design$Run)
    design$replicates <- as.integer(sub("^.*_", "", design$Run))
    workflow$design_matrix <- design
    saved <- withDIAStateScope(manager, function() suppressMessages(runProtDesignBuilderSaveFlow(list(design_matrix = design,
        contrasts_tbl = NULL, config_list = list()), workflow, paths, session = NULL)))
    expect_true(saved)
    object <- manager$getState("protein_s4_initial")
    expect_setequal(as.character(object@design_matrix[[object@sample_id]]), runs)
    expect_true(all(runs %in% names(as.data.frame(object@protein_quant_table))))
})

test_that("VAL-1184 D1: an all-digit R.FileName stays text, and a round name is not shown as 1e+05", {
    root <- withr::local_tempdir()
    runs <- c("50590", "100000", "50591")
    imported <- suppressMessages(importSpectronautData(kit356Report(root, runs, sprintf("P%05d", 1:4))))
    expect_type(imported$data$Run, "character")
    expect_setequal(imported$data$Run, runs)
    expect_false("1e+05" %in% imported$data$Run)
})

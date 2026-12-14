# Reproduction: Spectronaut protein-level import (PG.Quantity) from a report with one row per precursor, each row
# repeating the protein group's PG.Quantity. Expected: one row per protein group and run, value = PG.Quantity once
# (not summed, not duplicated), no list columns, and the design save succeeds.

pgqSession <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

pgqRuns <- c("WT_1", "WT_2", "KO_1", "KO_2")
pgqIds <- c("P00001", "P00002")
pgqPrecursors <- 3L

# The protein group's PG.Quantity per (group, run), repeated on every precursor row.
pgqTruth <- function() {
    truth <- matrix(c(1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000), length(pgqIds), length(pgqRuns),
        dimnames = list(pgqIds, pgqRuns))
    truth
}

pgqReport <- function(root) {
    truth <- pgqTruth()
    grid <- expand.grid(prec = seq_len(pgqPrecursors), id = pgqIds, run = pgqRuns, stringsAsFactors = FALSE)
    report <- file.path(root, "spectronaut.tsv")
    utils::write.table(data.frame(
        PG.ProteinGroups = grid$id,
        R.FileName = grid$run,
        EG.PrecursorId = paste0(grid$id, "_pep", grid$prec, ".2"),
        EG.ModifiedSequence = paste0("_PEP", grid$prec, "K_"),
        PG.Quantity = truth[cbind(grid$id, grid$run)],
        PG.Qvalue = 0.001,
        EG.Qvalue = 0.001 * grid$prec,
        stringsAsFactors = FALSE
    ), report, sep = "\t", quote = FALSE, row.names = FALSE)
    report
}

# Drive the GUI's protein-level path to the design save; each stage records an error instead of aborting.
pgqRun <- function(root) {
    out <- list(errors = list())
    stage <- function(name, expr) tryCatch(expr, error = function(e) {
        out$errors[[name]] <<- conditionMessage(e)
        NULL
    })
    report <- pgqReport(root)
    out$report <- report
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", pgqIds, "|PROT", seq_along(pgqIds), "\nMPEPTIDEK"), fasta)
    out$imported <- stage("import", suppressMessages(importSpectronautData(report)))
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = "LFQ"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, pgqSession(), "spectronaut", "iq", data_type = "protein")
    manager <- workflow$state_manager
    out$manager <- manager
    initial <- stage("design_initial", withDIAStateScope(manager, function() {
        registerDIAInputFiles(manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report))
        applyProtImportResultToWorkflow(workflow, imported, "spectronaut", fasta, logInfo = function(...) NULL,
            showNotification = function(...) NULL)
        completeDIAInputFiles(manager)
        buildDIAReferenceDesignState(manager, getDIAReactiveReference(function() workflow$data_tbl),
            workflow$config_list, workflow$column_mapping)
    }))
    out$initial <- initial
    if (!is.null(initial)) {
        design <- as.data.frame(initial$design_matrix, stringsAsFactors = FALSE)
        design$group <- sub("_[0-9]+$", "", design$Run)
        design$replicates <- as.integer(sub("^.*_", "", design$Run))
        workflow$design_matrix <- design
        out$saved <- stage("save", withDIAStateScope(manager, function() suppressMessages(runProtDesignBuilderSaveFlow(
            list(design_matrix = design, contrasts_tbl = NULL, config_list = list()), workflow, paths, session = NULL))))
        out$object <- stage("state", manager$getState("protein_s4_initial"))
    }
    out
}

test_that("PGQ: the reader keeps the report as read; one row per group and run, or the repeated rows are visible", {
    root <- withr::local_tempdir()
    imported <- suppressMessages(importSpectronautData(pgqReport(root)))
    data <- as.data.frame(imported$data)
    key <- paste(data$PG.ProteinGroups, data$Run)
    expect_false(any(vapply(data, is.list, logical(1))), info = "no list columns in the imported data")
    # Reported either way; the assertion is the expected correct behaviour: one row per protein group and run.
    expect_identical(anyDuplicated(key), 0L,
        info = sprintf("imported data has %d rows for %d group-run pairs", nrow(data), length(unique(key))))
    expect_true(all(data$PG.Quantity == pgqTruth()[cbind(data$PG.ProteinGroups, data$Run)]))
})

test_that("PGQ: the design step and save succeed on the repeated PG.Quantity rows", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    out <- pgqRun(root)
    withr::defer(if (!is.null(out$manager)) closeDIAStateAdapter(out$manager))
    expect_identical(out$errors, list(), info = paste(names(out$errors), unlist(out$errors), collapse = " | "))
    expect_true(isTRUE(out$saved))
    expect_setequal(as.character(out$initial$design_matrix$Run), pgqRuns)
})

test_that("PGQ: the protein table has one row per group, each value is PG.Quantity once, no list columns", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    out <- pgqRun(root)
    withr::defer(if (!is.null(out$manager)) closeDIAStateAdapter(out$manager))
    skip_if(is.null(out$object), paste("no saved protein object; errors:", paste(names(out$errors), unlist(out$errors), collapse = " | ")))
    quant <- as.data.frame(out$object@protein_quant_table)
    expect_false(any(vapply(quant, is.list, logical(1))), info = "no list columns in the protein table")
    expect_identical(nrow(quant), length(pgqIds), info = sprintf("protein table has %d rows for %d protein groups", nrow(quant), length(pgqIds)))
    id_col <- out$object@protein_id_column
    expect_false(anyDuplicated(quant[[id_col]]) > 0, info = "one row per protein group")
    truth <- pgqTruth()
    for (id in pgqIds) for (run in pgqRuns) {
        cell <- quant[quant[[id_col]] == id, run]
        expect_length(cell, 1L)
        v <- truth[id, run]
        # the value is PG.Quantity once (raw or its log2), never the sum of the three rows or a repeat
        expect_true(isTRUE(any(abs(unlist(cell) - c(v, log2(v), log2(v + 1))) < 1e-6)),
            info = sprintf("%s %s: got %s, PG.Quantity %s", id, run, paste(unlist(cell), collapse = ","), v))
    }
})

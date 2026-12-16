# KIT-402 Outcome 0 (interim guard): a Spectronaut peptide-level (PEP.Quantity) import is refused in plain words,
# before the file is read and before any import state is written, instead of falling back to the LFQ workflow type and
# failing later at Save Design (the K356-05 reproduction). These tests belong to Outcome 0 only: when Outcome 1 (the
# DIA route) removes the reader guard, the reader-guard tests below are replaced (KIT-402, audit R402-09).

kit402PeptideReport <- function(root) {
    # The K356-05 shape: PEP.Quantity repeated on every precursor row of a peptide, several rows per protein and run.
    report <- file.path(root, "spectronaut_peptide.tsv")
    utils::write.table(data.frame(
        PG.ProteinGroups = rep(c("P1", "P1", "P2"), 2L), R.FileName = rep(c("run_a", "run_b"), each = 3L),
        EG.ModifiedSequence = rep(c("PEPA", "PEPB", "PEPC"), 2L), PEP.Quantity = c(10, 20, 30, 11, 21, 31),
        PG.Qvalue = 0.001, EG.Qvalue = 0.001),
        report, sep = "\t", quote = FALSE, row.names = FALSE)
    report
}

kit402ApplyState <- function() {
    stateManager <- new.env(parent = emptyenv())
    stateManager$workflow_type <- NULL
    stateManager$calls <- 0L
    stateManager$setWorkflowType <- function(type) {
        stateManager$calls <- stateManager$calls + 1L
        stateManager$workflow_type <- type
    }
    workflowData <- list2env(list(data_tbl = NULL, data_format = NULL, data_type = NULL, column_mapping = NULL,
        data_cln = NULL, fasta_file_path = NULL, state_manager = stateManager))
    list(workflowData = workflowData, stateManager = stateManager)
}

kit402Apply <- function(state, result, format) {
    applyProtImportResultToWorkflow(workflowData = state$workflowData, dataImportResult = result, format = format,
        fastaPath = "/tmp/proteins.fasta", sanitizeNames = FALSE, logInfo = function(...) NULL,
        showNotification = function(...) NULL, sanitizeRunNames = function(...) NULL)
}

test_that("KIT-402 O0: a Spectronaut PEP.Quantity read is refused by class and in words, before the file is read", {
    # The file does not exist: the refusal is the first statement, before the read.
    condition <- tryCatch(importSpectronautData("/nonexistent/report.tsv", quantity_type = "pep"), error = identity)
    expect_s3_class(condition, "prot_import_spectronaut_peptide_unsupported")
    expect_match(conditionMessage(condition), "peptide-level quantities from Spectronaut (PEP.Quantity)", fixed = TRUE)
    expect_match(conditionMessage(condition), "Please export protein quantities (PG.Quantity)", fixed = TRUE)
    expect_false(grepl("list", conditionMessage(condition), ignore.case = TRUE))
    # Before the PEP.Quantity text check: a text PEP.Quantity gets this refusal, not the P-05 one.
    report <- tibble::tibble(R.FileName = c("a", "b"), PG.ProteinGroups = c("P1", "P2"), PG.Qvalue = 0.001,
        EG.ModifiedSequence = c("PEP", "TIDE"), PEP.Quantity = c("abc", "1"), EG.Qvalue = 0.001)
    expect_error(
        testthat::with_mocked_bindings(importSpectronautData("report.tsv", quantity_type = "pep"),
            vroom = function(...) report, .package = "vroom"),
        class = "prot_import_spectronaut_peptide_unsupported")
})

test_that("KIT-402 O0: the K356-05 reproduction (a real PEP.Quantity file) is refused in words through the import entry point", {
    root <- withr::local_tempdir()
    report <- kit402PeptideReport(root)
    condition <- tryCatch(importProteomicsData("spectronaut", report, list(quantity_type = "pep"),
        logError = function(...) NULL), error = identity)
    # The class survives the entry point's "Failed to import data: " prefix (stopProtImport keeps it).
    expect_s3_class(condition, "prot_import_spectronaut_peptide_unsupported")
    expect_match(conditionMessage(condition), "Failed to import data: This file has peptide-level quantities", fixed = TRUE)
    # The protein-level read of the same file is unchanged.
    protein <- tibble::tibble(R.FileName = "a", PG.ProteinGroups = "P1", PG.Quantity = 1, PG.Qvalue = 0.001)
    result <- testthat::with_mocked_bindings(importSpectronautData("report.tsv", quantity_type = "pg"),
        vroom = function(...) protein, .package = "vroom")
    expect_identical(result$data_type, "protein")
})

test_that("KIT-402 O0: a Spectronaut peptide-level table is no longer typed LFQ, and nothing is written before the refusal", {
    expect_true(is.na(workflowTypeForImportFormat("spectronaut", "peptide")))
    state <- kit402ApplyState()
    result <- list(data = data.frame(Run = c("a", "b"), PG.ProteinGroups = c("P1", "P2"), PEP.Quantity = c(1, 2)),
        data_type = "peptide", column_mapping = list(run_col = "Run", protein_col = "PG.ProteinGroups"))
    condition <- tryCatch(kit402Apply(state, result, "spectronaut"), error = identity)
    expect_s3_class(condition, "prot_import_peptide_table_unsupported")
    expect_match(conditionMessage(condition), "cannot analyse", fixed = TRUE)
    # Refused at the function's entry: no import state was written, and the workflow type was never set.
    expect_null(state$workflowData$data_tbl)
    expect_null(state$workflowData$data_format)
    expect_null(state$workflowData$data_type)
    expect_null(state$workflowData$column_mapping)
    expect_null(state$workflowData$data_cln)
    expect_identical(state$stateManager$calls, 0L)
    expect_null(state$stateManager$workflow_type)
})

test_that("KIT-402 O0: regression guards: DIA-NN peptide and the protein-level formats are typed as before", {
    peptide <- list(data = data.frame(Run = c("a", "b"), value = c(1, 2)), data_type = "peptide",
        column_mapping = list(run_col = "Run"))
    state <- kit402ApplyState()
    expect_identical(kit402Apply(state, peptide, "diann"), "DIA")
    expect_identical(state$stateManager$workflow_type, "DIA")
    for (format in c("spectronaut", "fragpipe", "maxquant")) {
        protein <- peptide
        protein$data_type <- "protein"
        state <- kit402ApplyState()
        expect_identical(kit402Apply(state, protein, format), "LFQ", info = format)
    }
    # A result that does not state its data type is typed by its format, as before.
    untyped <- peptide
    untyped$data_type <- NULL
    state <- kit402ApplyState()
    expect_identical(kit402Apply(state, untyped, "spectronaut"), "LFQ")
})

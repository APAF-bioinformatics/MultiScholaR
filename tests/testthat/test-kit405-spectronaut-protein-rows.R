# KIT-405 (promoted from the pgq-repro reproduction, run 49199623893): Spectronaut protein-level import (PG.Quantity) from a report with one row per precursor, each row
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

pgqReport <- function(root, edit = NULL) {
    truth <- pgqTruth()
    grid <- expand.grid(prec = seq_len(pgqPrecursors), id = pgqIds, run = pgqRuns, stringsAsFactors = FALSE)
    report <- file.path(root, "spectronaut.tsv")
    df <- data.frame(
        PG.ProteinGroups = grid$id,
        R.FileName = grid$run,
        EG.PrecursorId = paste0(grid$id, "_pep", grid$prec, ".2"),
        EG.ModifiedSequence = paste0("_PEP", grid$prec, "K_"),
        PG.Quantity = truth[cbind(grid$id, grid$run)],
        PG.Qvalue = 0.001,
        EG.Qvalue = 0.001 * grid$prec,
        stringsAsFactors = FALSE
    )
    if (!is.null(edit)) df <- edit(df)
    utils::write.table(df, report, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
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


pgqStubNotes <- function(env = parent.frame()) {
    notes <- new.env(parent = emptyenv())
    notes$list <- list()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
        notes$list[[length(notes$list) + 1L]] <- list(text = as.character(ui), type = type)
        invisible(NULL)
    }, removeModal = function(...) invisible(NULL), .package = "shiny", .env = env)
    notes
}

test_that("KIT-405 checks 1, 2, 4: one row per group and run, value once, per-precursor columns absent", {
    root <- withr::local_tempdir()
    imported <- suppressMessages(importSpectronautData(pgqReport(root)))
    data <- as.data.frame(imported$data)
    key <- paste(data$PG.ProteinGroups, data$Run)
    expect_false(any(vapply(data, is.list, logical(1))))
    expect_identical(anyDuplicated(key), 0L, info = sprintf("%d rows for %d pairs", nrow(data), length(unique(key))))
    expect_identical(nrow(data), length(pgqIds) * length(pgqRuns))
    truth <- pgqTruth()[cbind(data$PG.ProteinGroups, data$Run)]
    expect_equal(data$PG.Quantity, unname(truth))
    expect_false(any(data$PG.Quantity == 3 * truth))
    expect_true(all(c("PG.Quantity", "PG.Qvalue", "Run", "PG.ProteinGroups") %in% names(data)))
    expect_false("EG.Qvalue" %in% names(data))
    expect_false("EG.ModifiedSequence" %in% names(data))
    expect_identical(imported$column_mapping$qvalue_col, "PG.Qvalue")
})

test_that("KIT-405 check 3: repeats that disagree are refused, also through importProteomicsData", {
    root <- withr::local_tempdir()
    disagree <- pgqReport(root, function(df) {
        df$PG.Quantity[df$PG.ProteinGroups == "P00001" & df$R.FileName == "WT_1"] <- c(1000, 1000, 1500)
        df
    })
    err <- expect_error(suppressMessages(importSpectronautData(disagree)), class = "prot_import_spectronaut_pgq_conflict")
    expect_match(conditionMessage(err), "P00001", fixed = TRUE)
    expect_match(conditionMessage(err), "WT_1", fixed = TRUE)
    expect_match(conditionMessage(err), "1 case;", fixed = TRUE)
    expect_error(suppressMessages(importProteomicsData("spectronaut", disagree, options = list(quantity_type = "pg"))),
        class = "prot_import_spectronaut_pgq_conflict")
    missingCell <- pgqReport(withr::local_tempdir(), function(df) {
        df$PG.Quantity[df$PG.ProteinGroups == "P00002" & df$R.FileName == "KO_2"][2L] <- NA
        df
    })
    expect_error(suppressMessages(importSpectronautData(missingCell)), class = "prot_import_spectronaut_pgq_conflict")
    expect_error(suppressMessages(importProteomicsData("spectronaut", missingCell, options = list(quantity_type = "pg"))),
        class = "prot_import_spectronaut_pgq_conflict")
})

test_that("KIT-405 I405-01: repeats that are all missing agree and import (plural of the refusal count)", {
    root <- withr::local_tempdir()
    allMissing <- pgqReport(root, function(df) {
        df$PG.Quantity <- as.character(df$PG.Quantity)
        df$PG.Quantity[df$PG.ProteinGroups == "P00001" & df$R.FileName == "WT_1"] <- "Filtered"
        df
    })
    imported <- suppressMessages(importSpectronautData(allMissing))
    data <- as.data.frame(imported$data)
    expect_identical(nrow(data), length(pgqIds) * length(pgqRuns))
    expect_true(is.na(data$PG.Quantity[data$PG.ProteinGroups == "P00001" & data$Run == "WT_1"]))
    expect_false(anyNA(data$PG.Quantity[!(data$PG.ProteinGroups == "P00001" & data$Run == "WT_1")]))
    twoCases <- pgqReport(withr::local_tempdir(), function(df) {
        df$PG.Quantity[df$PG.ProteinGroups == "P00001" & df$R.FileName %in% c("WT_1", "WT_2")][c(1L, 4L)] <- 1L
        df
    })
    err <- expect_error(suppressMessages(importSpectronautData(twoCases)), class = "prot_import_spectronaut_pgq_conflict")
    expect_match(conditionMessage(err), "2 cases;", fixed = TRUE)
})

test_that("KIT-405 I405-02: a report without PG.ProteinGroups is returned as read by the collapse", {
    data <- tibble::tibble(Run = c("a", "a"), PG.Quantity = c(1, 2))
    expect_identical(collapseSpectronautProteinRows(data), data)
})

test_that("KIT-405 check 7: a report with one row per group and run is returned as read", {
    root <- withr::local_tempdir()
    one <- pgqReport(root, function(df) df[df$EG.PrecursorId == paste0(df$PG.ProteinGroups, "_pep1.2"), ])
    imported <- suppressMessages(importSpectronautData(one))
    raw <- dplyr::rename(vroom::vroom(one, show_col_types = FALSE), Run = "R.FileName")
    expect_identical(as.data.frame(imported$data), as.data.frame(raw))
    expect_true("EG.Qvalue" %in% names(imported$data))
})

test_that("KIT-405 checks 5, 6: design step and save succeed; the protein table holds log2 of PG.Quantity once", {
    skip_if_not(workflowOwnerCapable())
    notes <- pgqStubNotes()
    root <- withr::local_tempdir()
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    out <- pgqRun(root)
    withr::defer(if (!is.null(out$manager)) closeDIAStateAdapter(out$manager))
    expect_identical(out$errors, list(), info = paste(names(out$errors), unlist(out$errors), collapse = " | "))
    expect_true(isTRUE(out$saved))
    expect_setequal(as.character(out$initial$design_matrix$Run), pgqRuns)
    expect_false(any(vapply(notes$list, function(n) identical(n$type, "error"), logical(1))),
        info = paste(vapply(notes$list, `[[`, "", "text"), collapse = " | "))
    expect_false(is.null(out$object), info = "no saved protein object")
    if (is.null(out$object)) return(invisible(NULL))
    quant <- as.data.frame(out$object@protein_quant_table)
    expect_false(any(vapply(quant, is.list, logical(1))))
    expect_identical(nrow(quant), length(pgqIds))
    id_col <- out$object@protein_id_column
    expect_false(anyDuplicated(quant[[id_col]]) > 0)
    truth <- pgqTruth()
    for (id in pgqIds) for (run in pgqRuns) {
        cell <- quant[quant[[id_col]] == id, run]
        expect_length(cell, 1L)
        expect_equal(unlist(cell), log2(truth[id, run]), tolerance = 1e-9, ignore_attr = TRUE)
    }
})

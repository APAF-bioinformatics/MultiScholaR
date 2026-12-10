# KIT-350: "Import Existing Design" accepts a design file alone, applied to the data already imported in the session.
# Function level: the proteomics import shell with its real resolve and load steps (only the commit is a stand-in), and
# the shared wide-omics reader with the session's assay tables.

kit350Folder <- function(design, withDataCln = FALSE, contrasts = NULL) {
    folder <- tempfile("kit350-import-")
    dir.create(folder)
    utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    if (withDataCln) {
        utils::write.table(data.frame(Protein.Ids = "P1", Run = design$Run, Abundance = 1),
            file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    }
    if (!is.null(contrasts)) writeLines(contrasts, file.path(folder, "contrast_strings.tab"))
    folder
}

kit350Session <- function(runs) {
    sourceDir <- tempfile("kit350-source-")
    dir.create(sourceDir)
    writeLines(c("[globalParameters]", "workflow_type=DIA"), file.path(sourceDir, "config.ini"))
    workflow <- new.env(parent = emptyenv())
    workflow$config_list <- list()
    workflow$column_mapping <- list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance")
    if (!is.null(runs)) {
        workflow$data_tbl <- data.frame(Protein.Ids = "P1", Run = runs, Abundance = seq_along(runs), stringsAsFactors = FALSE)
    }
    list(workflow = workflow, paths = list(source_dir = sourceDir, results_dir = sourceDir))
}

kit350Import <- function(folder, session) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    result <- runProtDesignImportObserverShell(workflowData = session$workflow, experimentPaths = session$paths,
        importPath = folder, taxonId = 9606L, organismName = "Homo sapiens", session = NULL,
        runImportConfirmationFlow = function(workflowData, experimentPaths, importArtifacts, importedArtifacts, ...) {
            seen$artifacts <- importedArtifacts
            seen$importArtifacts <- importArtifacts
            list(stateName = "raw_data_s4")
        },
        showNotification = function(message, ...) seen$notes <- c(seen$notes, message),
        removeNotification = function(...) invisible(NULL))
    list(result = result, seen = seen)
}

test_that("KIT-350: a design file alone is applied to the data imported in the session", {
    design <- data.frame(Run = c("S1", "S2"), group = c("A", "B"), replicates = 1:2)
    folder <- kit350Folder(design, contrasts = "groupA-groupB")
    session <- kit350Session(c("S1", "S2"))
    out <- kit350Import(folder, session)
    expect_true(out$result$ok)
    expect_length(out$seen$notes, 1L)
    expect_identical(out$seen$artifacts$importedDesign$Run, c("S1", "S2"))
    expect_identical(sort(unique(out$seen$artifacts$importedDataCln$Run)), c("S1", "S2"))
    expect_identical(out$seen$artifacts$importedContrasts$contrasts, "groupA-groupB")
})

test_that("KIT-350: runs that differ from the data are refused with the names on both sides", {
    design <- data.frame(Run = c("S1", "S2", "X9"), group = c("A", "B", "B"), replicates = 1:3)
    session <- kit350Session(c("S1", "S2", "S3"))
    out <- kit350Import(kit350Folder(design), session)
    expect_false(out$result$ok)
    expect_null(out$seen$artifacts)
    expect_match(out$result$errorMessage, "not in your data (1): X9", fixed = TRUE)
    expect_match(out$result$errorMessage, "not in the design file (1): S3", fixed = TRUE)
})

test_that("KIT-350: the names listed are capped at ten with the full count", {
    runs <- sprintf("R%02d", 1:15)
    message <- omicsDesignRunMismatch("only_in_design", runs)
    expect_match(message, "(15): R01, R02, R03, R04, R05, R06, R07, R08, R09, R10, and 5 more", fixed = TRUE)
    expect_null(omicsDesignRunMismatch(runs, rev(runs)))
})

test_that("KIT-350: design names written as in the file match data whose names the import cleaned (make_clean_names)", {
    design <- data.frame(Run = c("A_1_FlowCellA", "T2024-A5"), group = c("A", "B"), replicates = 1:2)
    out <- kit350Import(kit350Folder(design), kit350Session(c("a_1_flow_cell_a", "t2024_a5")))
    expect_true(out$result$ok)
    expect_identical(out$seen$artifacts$importedDesign$Run, c("a_1_flow_cell_a", "t2024_a5"))
    # Names that clean to something the data does not have stay refused.
    aligned <- omicsDesignAlignRuns(c("S 1", "s_1"), c("s_1", "other"))
    expect_false(is.null(aligned$refusal))
})

test_that("KIT-350: no imported data and no saved analysis data is refused with an import-first message", {
    design <- data.frame(Run = "S1", group = "A", replicates = 1L)
    session <- kit350Session(NULL)
    out <- kit350Import(kit350Folder(design), session)
    expect_false(out$result$ok)
    expect_match(out$result$errorMessage, "Import your data first", fixed = TRUE)
    expect_false(grepl("data_cln", out$result$errorMessage, fixed = TRUE))
})

test_that("KIT-350: a folder with its saved analysis data keeps the resume behaviour", {
    design <- data.frame(Run = c("S1", "S2"), group = c("A", "B"), replicates = 1:2)
    folder <- kit350Folder(design, withDataCln = TRUE)
    # The session holds other runs: the saved data decides, and is not compared with the session's.
    out <- kit350Import(folder, kit350Session(c("Z1", "Z2")))
    expect_true(out$result$ok)
    expect_identical(out$seen$importArtifacts$dataClnFile, file.path(folder, "data_cln.tab"))
    expect_identical(out$seen$artifacts$importedDataCln$Run, c("S1", "S2"))
    expect_null(out$seen$artifacts$sessionWorkflowType)
})

test_that("KIT-350: a folder without a design file is refused in plain words", {
    folder <- tempfile("kit350-empty-")
    dir.create(folder)
    out <- kit350Import(folder, kit350Session(c("S1")))
    expect_false(out$result$ok)
    expect_match(out$result$errorMessage, "no design file", fixed = TRUE)
})

test_that("KIT-350 parity: the shared wide-omics reader applies a design file to the session's assays", {
    config <- omicGuiConfig("metabolomics")
    assays <- list(LC = tibble::tibble(Feature.Name = c("f1", "f2"), S1 = c(1, 2), S2 = c(3, 4)))
    mapping <- list(metabolite_id_col = "Feature.Name", sample_columns = c("S1", "S2"))
    folder <- kit350Folder(data.frame(Run = c("S1", "S2"), group = c("A", "B"), replicates = 1:2))
    expect_true(omicsDesignImportIsDesignOnly(folder))
    imported <- readOmicsDesignImport(folder, config, sourceDir = tempdir(),
        sessionData = list(assay_list = assays, column_mapping = mapping))
    expect_identical(imported$design_matrix$Run, c("S1", "S2"))
    expect_identical(imported$assay_list, assays)
    expect_identical(imported$column_mapping, mapping)
    wrong <- kit350Folder(data.frame(Run = c("S1", "S3"), group = c("A", "B"), replicates = 1:2))
    expect_error(readOmicsDesignImport(wrong, config, sourceDir = tempdir(),
        sessionData = list(assay_list = assays, column_mapping = mapping)), "not in your data (1): S3", fixed = TRUE)
})

# A contrast_strings.tab with `name=expression` lines (and the old `contrasts` first line), as older versions of the app
# wrote it: the expressions are used, the app names them, and a different name in the file is said on the import.

writeLinesFile <- function(lines) {
    file <- tempfile(fileext = ".tab")
    writeLines(lines, file)
    file
}

bare <- c("groupKO-groupWT", "groupWT-groupKO")
readers <- list(prot = function(...) readProtDesignImportedContrasts(...),
    omics = function(...) readOmicsDesignImportContrasts(...))

test_that("a file as the old applet wrote it reads as the bare file does, saying nothing where the names agree", {
    old <- c("contrasts", "KO_vs_WT=groupKO-groupWT", "WT_vs_KO = groupWT-groupKO")
    for (read in readers) {
        expected <- read(writeLinesFile(bare))
        expect_null(attr(expected, "import_note"))
        expect_identical(read(writeLinesFile(old), c("KO", "WT")), expected)
    }
})

test_that("a name other than the app's is dropped and said, with the direction", {
    for (read in readers) {
        result <- read(writeLinesFile(c("contrasts", "WT_vs_KO=groupKO-groupWT")), c("KO", "WT"))
        expect_identical(result$contrasts, "groupKO-groupWT")
        expect_identical(result$friendly_names, "KO_vs_WT")
        expect_identical(result$full_format, "KO_vs_WT=groupKO-groupWT")
        expect_identical(attr(result, "import_note"),
            "The file names this comparison 'WT_vs_KO'. The app calls it 'KO_vs_WT' (KO compared with WT).")
    }
})

test_that("two lines giving one expression are one comparison, said in the note", {
    for (read in readers) {
        result <- read(writeLinesFile(c("KO_vs_WT=groupKO-groupWT", "groupKO-groupWT")))
        expect_identical(result$contrasts, "groupKO-groupWT")
        expect_match(attr(result, "import_note"), "groupKO-groupWT more than once", fixed = TRUE)
    }
})

test_that("a named line whose expression cannot be read is refused with the line quoted", {
    lines <- c("a=b=groupKO-groupWT", "=groupKO-groupWT", "KO_vs_WT=", "x=groupKO-groupMISSING",
        "A_B.minus.C_D=A_B-C_D", "KO_vs_WT=groupKO-")
    for (read in readers) {
        for (line in lines) {
            expect_error(read(writeLinesFile(c("contrasts", line)), c("KO", "WT")),
                paste0("the line '", line, "'"), fixed = TRUE, class = "omics_design_refused")
        }
    }
})

test_that("a bare file is read as before, and the app's writer writes bare expressions", {
    for (read in readers) {
        result <- read(writeLinesFile(bare), c("KO", "WT"))
        expect_identical(result$contrasts, bare)
        expect_null(attr(result, "import_note"))
    }
})

test_that("blank lines are dropped, and spaces around the minus give one name", {
    for (read in readers) {
        result <- read(writeLinesFile(c("", "contrasts", "  ", "WT_vs_KO = groupKO - groupWT", "")), c("KO", "WT"))
        expect_identical(result$contrasts, "groupKO-groupWT")
        expect_identical(result$friendly_names, "KO_vs_WT")
        expect_match(attr(result, "import_note"), "The app calls it 'KO_vs_WT'", fixed = TRUE)
    }
})

# The routes of an import whose design and data are unchanged: the comparisons are taken, so the names are said.
unchangedRoute <- function() {
    said <- new.env()
    testthat::local_mocked_bindings(compareOmicsDesignResult = function(...) "unchanged",
        omicsDesignCompared = function(...) NULL, omicsDesignLaterStates = function(...) "normalised",
        omicsDesignFormulaChange = function(...) NULL,
        showOmicsImportedComparisonNote = function(note) said$note <- note, .env = parent.frame(),
        .package = "MultiScholaR")
    said
}

test_that("an unchanged omic import of a design file says the names (lipids, metabolites, RNA)", {
    said <- unchangedRoute()
    testthat::local_mocked_bindings(resolveWorkflowOwnedValue = function(x, ...) x,
        writeOmicsDesignArtifacts = function(...) NULL, runOmicsDesignUnchangedSave = function(...) TRUE)
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        said$note <- NULL
        runOmicsDesignCommit(list(design_matrix = NULL, comparison_note = omic), list(state_manager = 1),
            list(source_dir = tempdir()), NULL, list(design = list(state_name = "s"), shell = list(omic_type = omic)),
            session = NULL)
        expect_identical(said$note, omic)
    }
})

test_that("an unchanged omic folder import says the names", {
    said <- unchangedRoute()
    testthat::local_mocked_bindings(checkOmicsDesignImportFiles = function(...) list(ok = TRUE),
        omicsDesignFolderOmicCheck = function(...) list(), keepOmicsDesignFormula = function(imported, ...) imported,
        runOmicsDesignUnchangedSave = function(...) FALSE)
    testthat::local_mocked_bindings(removeModal = function(...) NULL, showNotification = function(...) NULL,
        removeNotification = function(...) NULL, .package = "shiny")
    config <- list(design = list(state_name = "s", design_import = list(reader = function(...) {
        list(design_matrix = NULL, comparison_note = "folder")
    })), shell = list(omic_type = "lipidomics"))
    runOmicsDesignImport(list(state_manager = 1), list(source_dir = tempdir()), tempdir(), NULL, config, session = NULL)
    expect_identical(said$note, "folder")
})

test_that("an unchanged proteomics folder import says the names", {
    said <- unchangedRoute()
    testthat::local_mocked_bindings(protDesignStateName = function(...) "s",
        protDesignLimitedChanges = function(...) list(), applyOmicsDesignUnchanged = function(...) NULL,
        adoptProtDesignUnchangedFolder = function(...) NULL, writeProtImportedDesignFiles = function(...) NULL)
    testthat::local_mocked_bindings(removeNotification = function(...) NULL, .package = "shiny")
    workflowData <- new.env()
    workflowData$state_manager <- structure(list(workflow_type = "DIA"), class = "DIAStateAdapter")
    runProtDesignImportConfirmationFlow(workflowData, list(), list(), list(comparisonNote = "prot folder"), 9606,
        "Homo sapiens", session = NULL)
    expect_identical(said$note, "prot folder")
})

test_that("an unchanged proteomics design-file import says the names", {
    said <- unchangedRoute()
    testthat::local_mocked_bindings(protDesignStateName = function(...) "s",
        applyOmicsDesignUnchanged = function(...) NULL, omicsDesignRenameRecord = function(...) NULL,
        writeProtDesignFilesOrNote = function(...) NULL)
    workflowData <- new.env()
    workflowData$state_manager <- structure(list(workflow_type = "DIA"), class = "DIAStateAdapter")
    runProtDesignBuilderObserverShell(list(comparison_note = "prot file"), workflowData, list(), session = NULL)
    expect_identical(said$note, "prot file")
})

test_that("the project's own old-form file is written bare, unless a saved session in the folder records it", {
    said <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, ui), .package = "shiny")
    old <- c("contrasts", "WT_vs_KO=groupKO-groupWT")
    contrasts <- data.frame(contrasts = "groupKO-groupWT")
    folder <- tempfile("own-")
    dir.create(folder)
    file <- file.path(folder, "contrast_strings.tab")
    writeLines(old, file)
    updateOmicsOwnDesignFolder(folder, NULL, contrasts)
    expect_identical(readLines(file), "groupKO-groupWT")
    expect_length(said, 0L)
    writeLines(old, file)
    file.create(file.path(folder, "filtered_session_data_latest.rds"))
    updateOmicsOwnDesignFolder(folder, NULL, contrasts)
    expect_identical(readLines(file), old)
    expect_match(said, "kept as it was written", fixed = TRUE)
    # a session file saved under the user's own name, with a prefix, keeps the file too
    unlink(file.path(folder, "filtered_session_data_latest.rds"))
    file.create(file.path(folder, "run1_filtered_session_data_20260101_000000.rds"))
    updateOmicsOwnDesignFolder(folder, NULL, contrasts)
    expect_identical(readLines(file), old)
})

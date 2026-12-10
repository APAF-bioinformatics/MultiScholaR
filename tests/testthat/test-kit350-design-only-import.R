# KIT-350: "Import Existing Design" accepts a design file alone, applied to the data already imported in the session, for
# every omic. The design-only import builds the design builder's own save result and commits it through the builder's
# commit (`runOmicsDesignOnlyImport`); these tests check the committed state, the project files and the refusals.

kit350Folder <- function(design, name = "design_matrix.tab", contrasts = NULL, extra = character()) {
    folder <- tempfile("kit350-import-")
    dir.create(folder)
    utils::write.table(design, file.path(folder, name), sep = "\t", row.names = FALSE, quote = FALSE)
    for (other in extra) utils::write.table(design, file.path(folder, other), sep = "\t", row.names = FALSE, quote = FALSE)
    if (!is.null(contrasts)) writeLines(contrasts, file.path(folder, "contrast_strings.tab"))
    folder
}

kit350Events <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    seen$modals <- 0L
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            seen$events <- c(seen$events, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) invisible(NULL),
        showModal = function(ui, ...) seen$modals <- seen$modals + 1L,
        removeModal = function(...) invisible(NULL),
        .package = "shiny", .env = env)
    seen
}

kit350Session <- function() {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$ns <- function(id) id
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    session
}

# --- the names ------------------------------------------------------------------------------------------------------

test_that("KIT-350: design names written as in the file match the import's cleaned names; typos list the real difference", {
    expect_identical(omicsDesignAlignRuns(c("A_1_FlowCellA", "T2024-A5"), c("a_1_flow_cell_a", "t2024_a5"))$runs,
        c("a_1_flow_cell_a", "t2024_a5"))
    expect_identical(omicsDesignAlignRuns(c("S1", "S2"), c("S2", "S1"))$runs, c("S1", "S2"))
    aligned <- omicsDesignAlignRuns(c("S 1", "s_2"), c("s_1", "other"))
    expect_match(aligned$refusal, "not in your data (1)", fixed = TRUE)
    # With the import's cleaning on, the one real typo is what is listed, not every name.
    typo <- omicsDesignAlignRuns(c("Sample_A", "Sample_B", "Sample_C"), c("sample_a", "sample_b", "sample_cc"))
    expect_match(typo$refusal, "not in your data (1): sample_c.", fixed = TRUE)
    expect_match(typo$refusal, "not in the design file (1): sample_cc.", fixed = TRUE)
})

test_that("KIT-350: names that clean to the same name are never swapped silently (S1/s1)", {
    # The import cleans the data's names as one vector: "S1", "s1" become "s1", "s1_2". A design listing the original
    # names in the other order must not be matched by cleaning each name.
    importOrder <- janitor::make_clean_names(c("S1", "s1"))
    expect_identical(importOrder, c("s1", "s1_2"))
    swapped <- omicsDesignAlignRuns(c("s1", "S1"), importOrder)
    expect_false(is.null(swapped$refusal))
    expect_match(swapped$refusal, "become the same", fixed = TRUE)
    expect_identical(swapped$runs, c("s1", "S1"))
})

test_that("KIT-350: the names listed are capped at ten with the full count", {
    runs <- sprintf("R%02d", 1:15)
    message <- omicsDesignRunMismatch("only_in_design", runs)
    expect_match(message, "(15): R01, R02, R03, R04, R05, R06, R07, R08, R09, R10, and 5 more", fixed = TRUE)
    expect_null(omicsDesignRunMismatch(runs, rev(runs)))
})

# --- the files ------------------------------------------------------------------------------------------------------

test_that("KIT-350: the design file is design_matrix.tab when it is alone, else the user chooses; never a guess", {
    only <- kit350Folder(data.frame(Run = "S1", group = "A"))
    expect_identical(basename(omicsDesignImportPickFile(only)$file), "design_matrix.tab")
    several <- kit350Folder(data.frame(Run = "S1", group = "A"), extra = "design_matrix_with_batch.tab")
    picked <- omicsDesignImportPickFile(several)
    expect_true(picked$needs_choice)
    expect_identical(picked$candidates, c("design_matrix.tab", "design_matrix_with_batch.tab"))
    expect_identical(basename(omicsDesignImportPickFile(several, "design_matrix_with_batch.tab")$file),
        "design_matrix_with_batch.tab")
    renamed <- kit350Folder(data.frame(Run = "S1", group = "A"), name = "design_A_matrix.tab")
    expect_true(omicsDesignImportPickFile(renamed)$needs_choice)
    expect_false(omicsDesignImportPickFile(renamed, "other.tab")$ok)
    empty <- tempfile("kit350-empty-"); dir.create(empty)
    expect_false(omicsDesignImportPickFile(empty)$ok)
    expect_match(omicsDesignImportPickFile(empty)$message, "has no design file", fixed = TRUE)
    expect_match(checkOmicsDesignImportFiles(empty)$message, "has no design file", fixed = TRUE)
    check <- checkOmicsDesignImportFiles(several)
    expect_true(check$design_only)
    expect_match(check$message, "Import your data first (Setup & Import tab)", fixed = TRUE)
})

test_that("KIT-350: the proteomics folder check routes a folder without data_cln.tab to the design-only import", {
    folder <- kit350Folder(data.frame(Run = "S1", group = "A"), name = "design_A_matrix.tab")
    resolved <- resolveProtDesignImportArtifacts(folder)
    expect_false(resolved$ok)
    expect_true(resolved$designOnly)
    empty <- tempfile("kit350-empty-"); dir.create(empty)
    expect_match(resolveProtDesignImportArtifacts(empty)$errorMessage, "has no design file", fixed = TRUE)
    expect_null(resolveProtDesignImportArtifacts(empty)$designOnly)
    # A saved folder (data_cln.tab) is the resume, as before.
    saved <- kit350Folder(data.frame(Run = "S1", group = "A"))
    writeLines("x", file.path(saved, "data_cln.tab"))
    expect_true(resolveProtDesignImportArtifacts(saved)$ok)
})

# --- the wide omics: committed state ---------------------------------------------------------------------------------

kit350MetabSetup <- function(design = NULL, contrasts = "groupWT-groupKO") {
    payload <- module_ci_metab_design_payload(layout = "lc_pair")
    folder <- kit350Folder(design %||% payload$design_matrix, contrasts = contrasts)
    workflow <- module_ci_metab_design_workflow(payload)
    paths <- module_ci_metab_design_paths()
    paths$source_dir <- tempfile("kit350-source-")
    dir.create(paths$source_dir)
    list(payload = payload, folder = folder, workflow = workflow, paths = paths)
}

test_that("KIT-350: a metabolomics design file alone is committed as a hand-built design is, with the project files", {
    seen <- kit350Events()
    s <- kit350MetabSetup()
    config <- omicGuiConfig("metabolomics")
    session <- shiny::MockShinySession$new()
    result <- shiny::withReactiveDomain(session,
        runOmicsDesignOnlyImport(s$workflow, s$paths, s$folder, NULL, config, session))
    expect_true(result$ok)
    expect_identical(as.character(s$workflow$design_matrix$Run), as.character(s$payload$design_matrix$Run))
    expect_identical(as.character(s$workflow$design_matrix$group), as.character(s$payload$design_matrix$group))
    expect_false(is.null(s$workflow$state_manager$getState(config$design$state_name)))
    expect_true(all(c("design_matrix.tab", "assay_manifest.txt", "manifest.json", "config.ini", "contrast_strings.tab") %in%
        list.files(s$paths$source_dir)))
    expect_true(any(grepl("saved successfully", seen$events)))
    # The data held is trimmed to the id, annotation and design samples, as the builder trims it.
    held <- resolveWorkflowOwnedValue(s$workflow$data_cln, s$workflow$state_manager)[[1L]]
    expect_setequal(setdiff(names(held), c(s$workflow$column_mapping$metabolite_id_col, s$workflow$column_mapping$annotation_col)),
        s$payload$design_matrix$Run)
})

test_that("KIT-350: a wide-omics design that does not match the data is refused with the names, and nothing changes", {
    kit350Events()
    payload <- module_ci_metab_design_payload(layout = "lc_pair")
    design <- payload$design_matrix
    design$Run[1L] <- "NOT_A_SAMPLE"
    s <- kit350MetabSetup(design)
    config <- omicGuiConfig("metabolomics")
    before <- s$workflow$config_list
    result <- runOmicsDesignOnlyImport(s$workflow, s$paths, s$folder, NULL, config, omicsOwnerSession())
    expect_false(result$ok)
    expect_match(result$errorMessage, "In the design file but not in your data (1): NOT_A_SAMPLE.", fixed = TRUE)
    expect_null(s$workflow$design_matrix)
    expect_identical(s$workflow$config_list, before)
    expect_length(list.files(s$paths$source_dir), 0L)
})

test_that("KIT-350: duplicate runs, blank groups and missing replicates are refused in plain words (wide omics)", {
    kit350Events()
    payload <- module_ci_metab_design_payload(layout = "lc_pair")
    config <- omicGuiConfig("metabolomics")
    refusal <- function(design) {
        s <- kit350MetabSetup(design)
        runOmicsDesignOnlyImport(s$workflow, s$paths, s$folder, NULL, config, omicsOwnerSession())$errorMessage
    }
    duplicated <- rbind(payload$design_matrix, payload$design_matrix[1L, ])
    expect_match(refusal(duplicated), "duplicate sample rows", fixed = TRUE)
    blank <- payload$design_matrix
    blank$group[2L] <- ""
    expect_match(refusal(blank), "blank assignments", fixed = TRUE)
    noReps <- payload$design_matrix
    noReps$replicates <- NULL
    expect_match(refusal(noReps), "'replicates' column", fixed = TRUE)
})

test_that("KIT-350: with no data imported the import asks for the data first; several design files ask which", {
    seen <- kit350Events()
    s <- kit350MetabSetup()
    s$workflow$data_tbl <- NULL
    config <- omicGuiConfig("metabolomics")
    none <- runOmicsDesignOnlyImport(s$workflow, s$paths, s$folder, NULL, config, omicsOwnerSession())
    expect_identical(none$stage, "data")
    expect_match(none$errorMessage, "Import your data first (Setup & Import tab)", fixed = TRUE)
    expect_false(grepl("data_cln|assay_manifest", none$errorMessage))
    s2 <- kit350MetabSetup()
    folder <- kit350Folder(s2$payload$design_matrix, name = "design_A_matrix.tab", extra = "design_B_matrix.tab")
    asked <- runOmicsDesignOnlyImport(s2$workflow, s2$paths, folder, NULL, config, omicsOwnerSession())
    expect_identical(asked$stage, "choose")
    expect_identical(asked$candidates, c("design_A_matrix.tab", "design_B_matrix.tab"))
    expect_identical(seen$modals, 1L)
    expect_null(s2$workflow$design_matrix)
    session <- shiny::MockShinySession$new()
    chosen <- shiny::withReactiveDomain(session, runOmicsDesignOnlyImport(s2$workflow, s2$paths, folder, NULL, config,
        session, designFileName = "design_B_matrix.tab"))
    expect_true(chosen$ok)
    expect_identical(basename(chosen$design_file), "design_B_matrix.tab")
})

test_that("KIT-350: transcriptomics has Import Existing Design, on the same shared path", {
    config <- omicGuiConfig("transcriptomics")
    expect_false(is.null(config$design$design_import))
    expect_identical(omicsDesignImportPluginServer(config), registerOmicsDesignFeatureImport)
})

# --- proteomics: the DIA state-manager path --------------------------------------------------------------------------

test_that("KIT-350: a proteomics design file alone commits the builder's state: design, trimmed data, files, session organism and configuration", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit350Events()
    testthat::local_mocked_bindings(completeProtDesignPostCheckpoint = function(...) invisible(NULL), .package = "MultiScholaR")
    root <- withr::local_tempdir()
    runs <- c("WT-1", "WT-2", "WT-3", "KO-1", "KO-2", "KO-3")
    ids <- sprintf("P%05d", 1:8)
    values <- matrix(round(2^(10 + seq_len(48) / 10), 1), 8, 6, dimnames = list(ids, runs))
    report <- file.path(root, "spectronaut.tsv")
    utils::write.table(data.frame(PG.ProteinGroups = rep(ids, 6L), R.FileName = rep(runs, each = 8L),
        PG.Quantity = as.vector(values), PG.Qvalue = 0.001), report, sep = "\t", quote = FALSE, row.names = FALSE)
    fasta <- file.path(root, "proteins.fasta")
    writeLines(paste0(">sp|", ids, "|PROT", seq_along(ids), "\nMPEPTIDEK"), fasta)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$config_list <- list(globalParameters = list(workflow_type = ""), qcParameters = list(marker = 42),
        deAnalysisParameters = list(formula_string = "~ 0 + group"))
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), peptide_qc_dir = file.path(root, "peq"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    initializeDIANativeImport(workflow, paths, kit350Session(), "spectronaut", "iq", data_type = "protein")
    manager <- workflow$state_manager
    withr::defer(closeDIAStateAdapter(manager))
    withDIAStateScope(manager, function() {
        registerDIAInputFiles(manager, c(spectronaut_report = report, fasta = fasta))
        imported <- suppressMessages(importSpectronautData(report))
        # The design builder works on a "Run" column (as the DIA-NN, FragPipe and TMT imports name it).
        names(imported$data)[names(imported$data) == "R.FileName"] <- "Run"
        imported$column_mapping$run_col <- "Run"
        applyProtImportResultToWorkflow(workflow, imported, "spectronaut", fasta, sanitizeNames = TRUE,
            logInfo = function(...) NULL, showNotification = function(...) NULL)
        completeDIAInputFiles(manager)
    })
    workflow$taxon_id <- 10090L
    workflow$organism_name <- "Mus musculus"
    design <- data.frame(Run = runs, group = rep(c("WT", "KO"), each = 3L), factor1 = rep(c("WT", "KO"), each = 3L),
        batch = c("b1", "b1", "b2", "b1", "b2", "b2"), replicates = rep(1:3, 2L), tech_reps = NA_integer_,
        stringsAsFactors = FALSE)
    folder <- kit350Folder(design, contrasts = "groupWT-groupKO")
    config <- omicGuiConfig("proteomics")
    configBefore <- workflow$config_list
    # A mismatch is refused before anything is touched.
    bad <- design
    bad$Run[1L] <- "WT-9"
    refused <- withDIAStateScope(manager, function() {
        runOmicsDesignOnlyImport(workflow, paths, kit350Folder(bad, contrasts = "groupWT-groupKO"), NULL, config, NULL)
    })
    expect_false(refused$ok)
    expect_match(refused$errorMessage, "wt_9", fixed = TRUE)
    expect_identical(workflow$config_list, configBefore)
    expect_null(workflow$design_matrix)
    # The accepted design.
    result <- withDIAStateScope(manager, function() {
        suppressMessages(runOmicsDesignOnlyImport(workflow, paths, folder, NULL, config, NULL))
    })
    expect_true(result$ok)
    committed <- withDIAStateScope(manager, function() manager$getState("protein_s4_initial"))
    cleaned <- janitor::make_clean_names(runs)
    at <- match(cleaned, committed@design_matrix$Run)
    expect_false(anyNA(at))
    expect_identical(as.character(committed@design_matrix$group[at]), design$group)
    expect_identical(as.character(committed@design_matrix$batch[at]), design$batch)
    expect_true("tech_rep_group" %in% names(committed@design_matrix))
    expect_identical(workflow$taxon_id, 10090L)
    expect_identical(workflow$organism_name, "Mus musculus")
    expect_identical(workflow$config_list$qcParameters, list(marker = 42))
    expect_identical(workflow$config_list$globalParameters$workflow_type, manager$workflow_type)
    expect_true(all(c("design_matrix.tab", "data_cln.tab", "contrast_strings.tab", "manifest.json", "config.ini") %in%
        list.files(paths$source_dir)))
    expect_false(any(grepl("No UniProt annotations", seen$events)))
})

# --- transcriptomics: both routes commit the object (R1-01) ----------------------------------------------------------

kit350TrxObject <- function(owner) withWorkflowStateScope(owner, function() readTrxWorkflowState(owner))

test_that("KIT-350: transcriptomics commits a design file alone, and the saved folder reopens (group levels set on both routes)", {
    skip_if_not(workflowOwnerCapable())
    seen <- kit350Events()
    corpus <- module_ci_trx_corpus()
    fixture <- module_ci_trx_fixture_owner()
    module_ci_trx_import(fixture, file.path(corpus, "counts.tsv"))
    design <- utils::read.delim(file.path(corpus, "design_matrix.tab"), stringsAsFactors = FALSE)
    folder <- kit350Folder(design)
    file.copy(file.path(corpus, "contrast_strings.tab"), file.path(folder, "contrast_strings.tab"))
    config <- omicGuiConfig("transcriptomics")
    session <- shiny::MockShinySession$new()
    # The design-only route.
    result <- shiny::withReactiveDomain(session,
        runOmicsDesignOnlyImport(fixture$workflow, fixture$paths, folder, NULL, config, session))
    expect_true(result$ok)
    owner <- fixture$workflow$state_manager
    expect_identical(owner$current_state, "trx_raw_data_s4")
    object <- kit350TrxObject(owner)
    expect_s4_class(object, "TranscriptomicsAssayData")
    expect_identical(object@args$group_levels, c("RPMI", "Sera"))
    # Technical replicates declared by a shared replicate number are summed (the owner's OD-2), as on resume.
    expect_identical(ncol(trxAssayInputs(object)$counts), length(unique(paste(design$group, design$replicates, sep = "_"))))
    expect_true(all(c("design_matrix.tab", "assay_manifest.txt") %in% list.files(fixture$paths$source_dir)))
    # The folder this saved is a saved design: the resume route reopens it with the same group levels.
    again <- module_ci_trx_fixture_owner()
    module_ci_trx_import(again, file.path(corpus, "counts.tsv"))
    shiny::withReactiveDomain(session,
        runOmicsDesignImport(again$workflow, again$paths, fixture$paths$source_dir, NULL, config, session))
    reopened <- again$workflow$state_manager
    expect_identical(reopened$current_state, "trx_raw_data_s4")
    expect_identical(kit350TrxObject(reopened)@args$group_levels, c("RPMI", "Sera"))
})

# --- the wide omics follow the owner's OD-2 on a design file; errors before the commit are shown (R1-02, R1-03) ------

test_that("KIT-350: a wide-omics design file with shared replicate numbers and no tech_reps column is accepted, as on resume", {
    kit350Events()
    s <- kit350MetabSetup()
    design <- s$payload$design_matrix
    design$replicates <- 1L
    design[intersect(c("tech_reps", "tech_rep_group"), names(design))] <- NULL  # no tech_reps column: the number declares them
    folder <- kit350Folder(design, contrasts = "groupWT-groupKO")
    config <- omicGuiConfig("metabolomics")
    session <- shiny::MockShinySession$new()
    result <- shiny::withReactiveDomain(session,
        runOmicsDesignOnlyImport(s$workflow, s$paths, folder, NULL, config, session))
    expect_true(result$ok)
    expect_identical(as.character(s$workflow$design_matrix$tech_rep_group), paste(s$workflow$design_matrix$group, 1L, sep = "_"))
})

test_that("KIT-350: an error before the commit is shown and changes nothing; the import does not leave the observer", {
    seen <- kit350Events()
    s <- kit350MetabSetup()
    testthat::local_mocked_bindings(buildOmicsDesignOnlyResults = function(...) stop("unreadable file"),
        .package = "MultiScholaR")
    result <- runOmicsDesignOnlyImport(s$workflow, s$paths, s$folder, NULL, omicGuiConfig("metabolomics"), kit350Session())
    expect_false(result$ok)
    expect_identical(result$stage, "refused")
    expect_match(result$errorMessage, "Error during import: unreadable file", fixed = TRUE)
    expect_true(any(grepl("Error during import: unreadable file", seen$events, fixed = TRUE)))
    expect_null(s$workflow$design_matrix)
})

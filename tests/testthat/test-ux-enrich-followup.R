# Follow-up to the session and Copy repairs: no workbook without a differential analysis, no search table of an earlier
# covariates run, the no-record sentence after a skipped filter, and the session archive's own checks. Made-up data. The
# fixtures are those of the session, export and RUV delivery tests.
for (file in c("test-ux-fix-export.R", "test-ux-fix-report-enrichment.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-kit273-limpa-ruv-delivery.R", "test-ux-session-covariates-files.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

# A workbook with tables is asserted by test-general-filemgmt-report-helpers-shared.R; here there is no analysis.
test_that("Copy writes no differential results workbook before a differential analysis", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    copy <- uxaCopy(fixture, dirs)
    expect_null(copy$error)
    delivered <- list.files(dirs$proteomics$results_summary_dir, recursive = TRUE)
    expect_true("Study_report/study_parameters.txt" %in% delivered, info = copy$notes)
    expect_identical(grep("DA_results_", delivered, value = TRUE), character(), info = copy$notes)
    expect_no_match(copy$notes, "DA_results", fixed = TRUE)
})

test_that("a covariates run without a search table leaves none of an earlier run's, and no other file goes", {
    k273Need()
    project <- k273Project("in process", "covariates")
    k273ExpectSetup(project, "sweep")
    fixture <- project$fixture
    qc <- fixture$paths$protein_qc_dir
    table <- file.path(qc, "ruv_covariates_optimization.tsv")
    expect_true(file.exists(table))
    other <- file.path(qc, "another_table.tsv")
    writeLines("not the step's", other)
    before <- list.files(qc)
    settings <- list(ruv_mode = "covariates", ruv_control_rule = "all_features", ruv_k_rule = "user", ruv_k = 1L,
        color_variable = "group", shape_variable = NULL)
    error <- protNormCoreQuiet(tryCatch({
        runDIAReferenceRuvCovariates(settings, fixture$workflow, project$norm, fixture$paths, "proteomics", "core",
            function(...) invisible(NULL), function() "group")
        NA_character_
    }, error = function(e) conditionMessage(e)))
    expect_identical(error, NA_character_)
    expect_false(file.exists(table))
    expect_true(all(file.exists(file.path(qc, c("another_table.tsv", "ruv_covariates_design.tsv",
        "ruv_adjusted_protein_matrix.tsv")))))
    # besides the table, only the figure of the sweep's correlations goes (removed before such a run already)
    expect_true(all(setdiff(before, list.files(qc)) %in% c("ruv_covariates_optimization.tsv", "ruv_covariates_cancor.png",
        "ruv_factors_design.png", grep("[.]placeholder$", before, value = TRUE))), info = toString(setdiff(before, list.files(qc))))
})

test_that("a skipped filter without the figure's note is answered as an applied one", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    uxfSkipCorrelation(fixture, norm)
    unlink(file.path(fixture$paths$protein_qc_dir, ".correlation_figure.json"))
    paths <- fixture$paths
    paths$time_dir <- file.path(paths$time_dir, "20260101_000000")
    run <- file.path(dirname(paths$time_dir), "20250101_000000")
    dir.create(run, recursive = TRUE)
    writeLines("figure", file.path(run, protCorrelationFigureName("DIA")))
    found <- protCorrelationFigureUnrecorded(fixture$manager, paths)
    expect_identical(basename(as.character(found)), "20250101_000000")
})

# A saved analysis with the covariates step's files, keeping the tab's state so that a loaded window can save again.
uxeSaved <- function(envir = parent.frame()) {
    fixture <- uxfOwner(envir)
    fixture$norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, fixture$norm, "quantile")
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    uxcWrite(fixture$paths)
    uxaExport(fixture, fixture$norm)
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(fixture$archive) == 1L)
    fixture
}

uxeRepack <- function(unpacked, members, name, envir = parent.frame()) {
    archive <- file.path(withr::local_tempdir(.local_envir = envir), name)
    withr::with_dir(unpacked, utils::tar(archive, members, tar = "internal"))
    archive
}

test_that("a session archive with one of its declared files left out is refused", {
    uxfShiny()
    fixture <- uxeSaved()
    unpacked <- withr::local_tempdir()
    utils::untar(fixture$archive, exdir = unpacked, tar = "internal")
    members <- list.files(unpacked, recursive = TRUE, all.files = TRUE)
    # members are found by content: the covariates design's own bytes
    design <- unname(tools::md5sum(file.path(fixture$paths$protein_qc_dir, uxcNames[[1L]])))
    left <- members[unname(tools::md5sum(file.path(unpacked, members))) == design]
    expect_length(left, 1L)
    # repacked whole it loads: the refusal below is for the file left out
    whole <- uxpOpen(uxcEmptyPaths(fixture$paths), uxeRepack(unpacked, members, basename(fixture$archive)))
    expect_identical(whole$status, "loaded", info = whole$message)
    empty <- uxcEmptyPaths(fixture$paths)
    refused <- uxpOpen(empty, uxeRepack(unpacked, setdiff(members, left), basename(fixture$archive)))
    expect_identical(refused$status, "refused", info = refused$message)
    expect_match(refused$message, "native session manifest is invalid", fixed = TRUE)
    expect_length(list.files(empty$protein_qc_dir), 0L)
})

# Load a session file into an empty project and give back the window's bus.
uxeLoaded <- function(archive, paths, envir = parent.frame()) {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
    protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    workflow
}

test_that("the covariates step's four files survive a second round: load, save, load", {
    uxfShiny()
    fixture <- uxeSaved()
    drawn <- unname(tools::md5sum(file.path(fixture$paths$protein_qc_dir, uxcNames)))
    second <- uxcEmptyPaths(fixture$paths)
    workflow <- uxeLoaded(uxpHeld(fixture), second)
    # what the Differential analysis page's load puts on the window's bus beside the adopted owner
    for (field in c("design_matrix", "contrasts_tbl", "config_list")) workflow[[field]] <- fixture$workflow[[field]]
    # saved again as the Export button saves it, in the loaded window
    held <- list.files(second$source_dir, pattern = "[.]msdia[.]tar$")
    uxaExport(list(manager = workflow$state_manager, workflow = workflow, paths = second), fixture$norm)
    archive <- setdiff(list.files(second$source_dir, pattern = "[.]msdia[.]tar$"), held)
    expect_length(archive, 1L)
    third <- uxcEmptyPaths(fixture$paths)
    loaded <- uxpOpen(third, file.path(second$source_dir, archive))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(unname(tools::md5sum(file.path(third$protein_qc_dir, uxcNames))), drawn)
})

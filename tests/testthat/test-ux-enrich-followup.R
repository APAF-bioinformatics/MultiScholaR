# Follow-up to the session and Copy repairs: no workbook without a differential analysis, no search table of an earlier
# covariates run, the no-record sentence after a skipped filter, and the session archive's own checks. Made-up data. The
# fixtures are those of the session, export and RUV delivery tests.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
    "test-kit273-limpa-ruv-delivery.R", "test-ux-session-covariates-files.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

test_that("Copy writes the differential results workbook only when a differential analysis made tables", {
    uxfShiny()
    fixture <- uxcSaved(before = FALSE)
    dirs <- list(proteomics = fixture$paths)
    workbooks <- function() list.files(fixture$paths$results_summary_dir, "^DA_results_.*[.]xlsx$", recursive = TRUE)
    before <- uxaCopy(fixture, dirs)
    expect_null(before$error)
    expect_identical(workbooks(), character(), info = before$notes)
    expect_no_match(before$notes, "DA_results", fixed = TRUE)
    dir.create(fixture$paths$da_output_dir, showWarnings = FALSE, recursive = TRUE)
    openxlsx::write.xlsx(data.frame(protein = "P1", log2FC = 1), file.path(fixture$paths$da_output_dir, "da_a_long_annot.xlsx"))
    after <- uxaCopy(fixture, dirs)
    expect_identical(workbooks(), "Publication_tables/DA_results_proteomics.xlsx", info = after$notes)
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

uxeArchive <- function(fixture) {
    unpacked <- withr::local_tempdir(.local_envir = parent.frame())
    utils::untar(fixture$archive, exdir = unpacked, tar = "internal")
    unpacked
}

uxeRepack <- function(unpacked, members, name, envir = parent.frame()) {
    archive <- file.path(withr::local_tempdir(.local_envir = envir), name)
    withr::with_dir(unpacked, utils::tar(archive, members, tar = "internal"))
    archive
}

test_that("a session archive with one of its declared files left out is refused", {
    uxfShiny()
    fixture <- uxcSaved(before = TRUE)
    unpacked <- uxeArchive(fixture)
    members <- list.files(unpacked, recursive = TRUE, all.files = TRUE)
    left <- grep("ruv_covariates_design[.]tsv$", members, value = TRUE)
    expect_length(left, 1L)
    # repacked whole it loads: the refusal below is for the file left out
    whole <- uxpOpen(uxcEmptyPaths(fixture$paths), uxeRepack(unpacked, members, basename(fixture$archive)))
    expect_identical(whole$status, "loaded", info = whole$message)
    empty <- uxcEmptyPaths(fixture$paths)
    refused <- uxpOpen(empty, uxeRepack(unpacked, setdiff(members, left), basename(fixture$archive)))
    expect_identical(refused$status, "refused", info = refused$message)
    expect_length(list.files(empty$protein_qc_dir), 0L)
})

# Load a session file into an empty project and give back the window's bus, which can save the session again.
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
    fixture <- uxcSaved(before = TRUE)
    drawn <- unname(tools::md5sum(file.path(fixture$paths$protein_qc_dir, uxcNames)))
    second <- uxcEmptyPaths(fixture$paths)
    workflow <- uxeLoaded(uxpHeld(fixture), second)
    protNormCoreQuiet(protSummaryRefreshArchive(workflow, second$source_dir, force = TRUE))
    archive <- jsonlite::read_json(file.path(second$source_dir, "filtered_session_latest.json"))$archive
    expect_false(identical(basename(archive), basename(fixture$archive)))
    third <- uxcEmptyPaths(fixture$paths)
    loaded <- uxpOpen(third, file.path(second$source_dir, archive))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(unname(tools::md5sum(file.path(third$protein_qc_dir, uxcNames))), drawn)
})

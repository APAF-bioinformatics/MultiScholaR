# DIA with limpa: the files of the RUV covariates step belong to the session, so that loading a project's own session
# asks nothing and moves nothing. The fixtures are those of the session and export repairs' tests.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

uxcNames <- c("ruv_covariates_design.tsv", "ruv_adjusted_protein_matrix.tsv", "ruv_covariates_optimization.tsv",
    "ruv_covariates_cancor.png")

uxcWrite <- function(paths, names = uxcNames, at = NULL) {
    files <- file.path(paths$protein_qc_dir, names)
    for (file in files) {
        writeLines(paste("covariates step", basename(file)), file)
        if (!is.null(at)) Sys.setFileTime(file, at)
    }
    files
}

# A project whose analysis was saved; `before` = TRUE writes the step's files before the session file.
uxcSaved <- function(before, envir = parent.frame()) {
    fixture <- uxfOwner(envir)
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    if (before) uxcWrite(fixture$paths)
    uxaExport(fixture, norm)
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(fixture$archive) == 1L)
    fixture$paths$results_summary_dir <- file.path(fixture$root, "results_summary", "proteomics")
    dir.create(fixture$paths$results_summary_dir, recursive = TRUE, showWarnings = FALSE)
    fixture$report <- file.path(fixture$paths$results_summary_dir, "report.docx")
    writeLines("a report made after the session was saved", fixture$report)
    fixture
}

uxcEmptyPaths <- function(paths, envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = envir)
    for (field in grep("_dir$", names(paths), value = TRUE)) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    paths
}

uxcRecords <- function(computed, envir = parent.frame()) {
    if (!exists("protSessionRuvCovariatesComputed", asNamespace("MultiScholaR"))) return(invisible())
    testthat::local_mocked_bindings(protSessionRuvCovariatesComputed = function(manager) computed, .env = envir)
}

uxcKept <- function(fixture, loaded) {
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_true(file.exists(fixture$report))
    expect_length(list.files(fixture$paths$source_dir, "^replaced_by_session_load"), 0L)
}

test_that("a session holds the covariates step's files, asks nothing and restores them into an empty project", {
    uxfShiny()
    fixture <- uxcSaved(before = TRUE)
    written <- file.path(fixture$paths$protein_qc_dir, uxcNames)
    empty <- uxcEmptyPaths(fixture$paths)
    again <- uxpOpen(empty, uxpHeld(fixture))
    expect_identical(again$status, "loaded", info = again$message)
    restored <- file.path(empty$protein_qc_dir, uxcNames)
    expect_true(all(file.exists(restored)))
    expect_identical(unname(tools::md5sum(restored)), unname(tools::md5sum(written)))
    uxcKept(fixture, uxpOpen(fixture$paths, uxpHeld(fixture)))
    expect_true(all(file.exists(written)))
})

test_that("a session without the covariates step's files restores none and asks nothing where there are none", {
    uxfShiny()
    fixture <- uxcSaved(before = FALSE)
    empty <- uxcEmptyPaths(fixture$paths)
    loaded <- uxpOpen(empty, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_false(any(file.exists(file.path(empty$protein_qc_dir, uxcNames))))
    uxcKept(fixture, uxpOpen(fixture$paths, uxpHeld(fixture)))
})

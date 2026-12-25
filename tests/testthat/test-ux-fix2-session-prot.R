# VAL-1254, proteomics: a saved session is loaded into an empty project or into its own analysis, after asking where files
# differ; another analysis is refused with nothing changed. The fixtures are those of the export repairs' tests.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

uxpExported <- function(envir = parent.frame(), method = "quantile") {
    fixture <- uxfOwner(envir)
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, method)
    writeLines("Study Parameters", file.path(fixture$paths$source_dir, "study_parameters.txt"))
    uxaExport(fixture, norm)
    fixture$norm <- norm
    fixture$archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(fixture$archive) == 1L)
    fixture
}

# Load a session file into the project of `paths`; `held` is the owner of the analysis that is open there.
uxpOpen <- function(paths, archive, replace = FALSE, held = WorkflowState$new(audit_enabled = FALSE), envir = parent.frame()) {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- held
    out <- list(status = "loaded", message = NULL)
    tryCatch({
        imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
        arguments <- list(imported, workflow, session, paths$source_dir, paths)
        if (replace) arguments$replace <- TRUE
        out$view <- protNormCoreQuiet(do.call(adoptDIANativeSession, arguments))
        withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    }, prot_session_confirm = function(condition) {
        out$status <<- "asked"
        out$message <<- conditionMessage(condition)
    }, error = function(error) {
        out$status <<- "refused"
        out$message <<- cli::ansi_strip(conditionMessage(error))
    })
    out
}

uxpTree <- function(paths) {
    folders <- unique(unlist(paths[c("source_dir", "protein_qc_dir")]))
    files <- unlist(lapply(folders, list.files, recursive = TRUE, all.files = TRUE, full.names = TRUE))
    files <- files[!grepl("[.]dia-native|[.]workflow", files)]
    stats::setNames(unname(tools::md5sum(files)), files)
}

uxpHeld <- function(fixture) {
    copy <- file.path(withr::local_tempdir(.local_envir = parent.frame()), basename(fixture$archive))
    file.copy(fixture$archive, copy)
    copy
}

test_that("a project reopens its own session after it has normalised again, asking first", {
    uxfShiny()
    fixture <- uxpExported()
    table <- list.files(fixture$paths$protein_qc_dir, "normalised_results.*[.]tsv$", full.names = TRUE)[[1L]]
    saved <- unname(tools::md5sum(table))
    archive <- uxpHeld(fixture)
    uxaNormaliseWith(fixture, fixture$norm, "cyclicloess")
    later <- unname(tools::md5sum(table))
    expect_false(identical(later, saved))
    before <- uxpTree(fixture$paths)
    asked <- uxpOpen(fixture$paths, archive)
    expect_identical(asked$status, "asked")
    expect_match(asked$message, "moves those files into a folder named replaced_by_session_load", fixed = TRUE)
    expect_identical(uxpTree(fixture$paths), before)
    loaded <- uxpOpen(fixture$paths, archive, replace = TRUE)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(unname(tools::md5sum(table)), saved)
    aside <- list.files(fixture$paths$source_dir, "^replaced_by_session_load_", full.names = TRUE)
    expect_length(aside, 1L)
    expect_true(later %in% unname(tools::md5sum(list.files(aside, recursive = TRUE, full.names = TRUE))))
    expect_match(loaded$view$moved_aside_note, "were moved aside into", fixed = TRUE)
})

test_that("a session file without an identity is its project's own by its result tables", {
    uxfShiny()
    testthat::local_mocked_bindings(ensureTrxSessionProject = function(source_dir) NULL)
    fixture <- uxpExported()
    figure <- file.path(fixture$paths$protein_qc_dir, "proteomics_composite_QC_figure.png")
    writeLines("a figure made after the export", figure)
    Sys.setFileTime(figure, Sys.time() + 3600)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
})

test_that("a session loads into an empty project, which then holds its identity", {
    uxfShiny()
    fixture <- uxpExported()
    paths <- fixture$paths
    root <- withr::local_tempdir()
    for (field in c("source_dir", "protein_qc_dir")) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    loaded <- uxpOpen(paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_identical(list.files(paths$source_dir, "^replaced_by_session_load_"), character())
    expect_identical(readLines(file.path(paths$source_dir, "session_project_id.txt"), n = 1L),
        readLines(file.path(fixture$paths$source_dir, "session_project_id.txt"), n = 1L))
})

test_that("a project with another analysis and an extra figure refuses the session and changes nothing", {
    uxfShiny()
    fixture <- uxpExported()
    archive <- uxpHeld(fixture)
    paths <- fixture$paths
    root <- withr::local_tempdir()
    for (field in c("source_dir", "protein_qc_dir")) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    writeLines(strrep("b", 64L), file.path(paths$source_dir, "session_project_id.txt"))
    writeLines("another project's figure", file.path(paths$protein_qc_dir, "another_analysis.png"))
    before <- uxpTree(paths)
    refused <- uxpOpen(paths, archive)
    expect_identical(refused$status, "refused")
    expect_match(refused$message, "holds a different analysis", fixed = TRUE)
    expect_match(refused$message, "another_analysis.png", fixed = TRUE)
    expect_match(refused$message, "Start another project", fixed = TRUE)
    expect_identical(uxpTree(paths), before)
    expect_identical(uxpOpen(paths, archive, replace = TRUE)$status, "refused")
    expect_identical(uxpTree(paths), before)
})

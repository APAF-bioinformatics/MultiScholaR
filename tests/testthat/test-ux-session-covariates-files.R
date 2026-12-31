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

# Sessions saved before they listed these files: the step's files are the session's own only where the session records
# that the step ran and they are not newer than its save.
uxcSavedAt <- function(fixture) file.mtime(fixture$archive)

test_that("a session without the covariates step's files restores none and asks nothing where there are none", {
    uxfShiny()
    fixture <- uxcSaved(before = FALSE)
    empty <- uxcEmptyPaths(fixture$paths)
    loaded <- uxpOpen(empty, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_false(any(file.exists(file.path(empty$protein_qc_dir, uxcNames))))
    uxcKept(fixture, uxpOpen(fixture$paths, uxpHeld(fixture)))
})

test_that("an earlier session takes the step's files as its own where it records the step and they are not newer", {
    uxfShiny()
    fixture <- uxcSaved(before = FALSE)
    written <- uxcWrite(fixture$paths, at = uxcSavedAt(fixture) - 60)
    before <- uxpTree(fixture$paths)
    uxcRecords(TRUE)
    uxcKept(fixture, uxpOpen(fixture$paths, uxpHeld(fixture)))
    expect_identical(uxpTree(fixture$paths)[written], before[written])
})

test_that("an earlier session asks where it does not record the covariates step", {
    uxfShiny()
    fixture <- uxcSaved(before = FALSE)
    uxcWrite(fixture$paths, at = uxcSavedAt(fixture) - 60)
    uxcRecords(FALSE)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
})

test_that("an earlier session asks about tables a later RUV run wrote again, and about any file newer than it", {
    uxfShiny()
    uxcRecords(TRUE)
    for (name in uxcNames[1:3]) {
        fixture <- uxcSaved(before = FALSE)
        uxcWrite(fixture$paths, at = uxcSavedAt(fixture) - 60)
        later <- uxcWrite(fixture$paths, name, at = uxcSavedAt(fixture) + 5)
        asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
        expect_identical(asked$status, "asked", info = paste(name, asked$message))
        expect_true(all(file.exists(c(later, fixture$report))))
    }
})

test_that("an earlier session asks about any other table it does not hold", {
    uxfShiny()
    uxcRecords(TRUE)
    fixture <- uxcSaved(before = FALSE)
    uxcWrite(fixture$paths, c(uxcNames, "another_table.tsv"), at = uxcSavedAt(fixture) - 60)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
})

# The record read is a real one: the covariates step run on the limpa fixture of the RUV delivery tests.
for (e in parse(testthat::test_path("test-kit273-limpa-ruv-delivery.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

test_that("the session's record says whether the RUV covariates step ran, in both its modes", {
    k273Need()
    for (mode in list("covariates", "correction", NULL)) {
        project <- k273Project("in process", mode)
        k273ExpectSetup(project, mode %||% "no RUV")
        if (!exists("protSessionRuvCovariatesComputed", asNamespace("MultiScholaR"))) {
            fail("there is no reading of the record")
        } else expect_identical(protSessionRuvCovariatesComputed(project$fixture$manager), !is.null(mode),
            info = mode %||% "no RUV")
    }
})

# The session file holds the step's files where the steps of the saved table include the step: run on the limpa fixture of
# the RUV delivery tests, exported as the tab exports, as the superseded-RUV tests do.
for (e in parse(testthat::test_path("test-kit276-ruv-superseded.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

uxcStep <- function(envir = parent.frame()) {
    k273Need()
    # the import names the limpa store DIA_LIMPA (the RUV delivery fixture names it DIA): a loaded session takes the store's
    # name, and its next export reads the covariates step by it
    original <- get("newWorkflowEntityStore", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(newWorkflowEntityStore = function(directory, project_id, workflow_id, ...) {
        original(directory, project_id, if (identical(project_id, "k273-limpa")) "DIA_LIMPA" else workflow_id, ...)
    }, .env = envir)
    project <- k273Project("in process", "covariates", envir = envir)
    k273ExpectSetup(project, "covariates step")
    fixture <- project$fixture
    fixture$norm <- project$norm
    # the design import writes the design to the workflow data, and the page's export saves it from there
    fixture$workflow$design_matrix <- k273Quantified()@design_matrix
    fixture
}

uxcStepExport <- function(fixture) {
    held <- list.files(fixture$paths$source_dir, "[.]msdia[.]tar$")
    k276Export(fixture, fixture$norm, uxfSettings)
    fixture$archive <- file.path(fixture$paths$source_dir,
        setdiff(list.files(fixture$paths$source_dir, "[.]msdia[.]tar$"), held))
    stopifnot(length(fixture$archive) == 1L)
    fixture
}

uxcThere <- function(paths) uxcNames[file.exists(file.path(paths$protein_qc_dir, uxcNames))]

uxcSums <- function(paths, names) unname(tools::md5sum(file.path(paths$protein_qc_dir, names)))

# loading the project's own session asks nothing, moves nothing and leaves every step file as it was
uxcOwnLoad <- function(fixture) {
    names <- uxcThere(fixture$paths)
    before <- uxcSums(fixture$paths, names)
    loaded <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(loaded$status, "loaded", info = loaded$message)
    expect_length(list.files(fixture$paths$source_dir, "^replaced_by_session_load"), 0L)
    expect_identical(uxcSums(fixture$paths, names), before)
}

uxcIntoNew <- function(fixture, envir = parent.frame()) {
    empty <- uxcEmptyPaths(fixture$paths, envir)
    loaded <- uxpOpen(empty, uxpHeld(fixture), envir = envir)
    expect_identical(loaded$status, "loaded", info = loaded$message)
    empty
}

uxcCopied <- function(fixture, tag) basename(list.files(k273Copy(fixture, tag)$summary, recursive = TRUE, all.files = TRUE))

test_that("a session holds the covariates step's files, asks nothing and restores them into an empty project", {
    uxfShiny()
    fixture <- uxcStepExport(uxcStep())
    names <- uxcThere(fixture$paths)
    # the fixture's step draws all four files
    expect_identical(names, uxcNames)
    empty <- uxcIntoNew(fixture)
    expect_identical(uxcThere(empty), names)
    expect_identical(uxcSums(empty, names), uxcSums(fixture$paths, names))
    uxcOwnLoad(fixture)
    # a changed one is asked about, also with a time from before the save
    changed <- file.path(fixture$paths$protein_qc_dir, uxcNames[[2L]])
    write("another run", changed, append = TRUE)
    Sys.setFileTime(changed, file.mtime(fixture$archive) - 60)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
})

test_that("after Skip RUV the session takes none of the step's files, which stay in the project", {
    uxfShiny()
    fixture <- uxcStep()
    names <- uxcThere(fixture$paths)
    k276RuvSkip(fixture, fixture$norm)
    expect_identical(fixture$manager$current_state, "correlation_filtered")
    expect_identical(uxcThere(fixture$paths), names)
    fixture <- uxcStepExport(fixture)
    expect_identical(uxcThere(uxcIntoNew(fixture)), character())
    uxcOwnLoad(fixture)
    expect_identical(intersect(uxcNames, uxcCopied(fixture, "skip")), character())
    expect_identical(uxcThere(fixture$paths), names)
    # one the session left in the project is judged as any other table it does not hold: asked about only where it changed
    # and its time is more than a minute after the save; otherwise it stays where it is, as it is
    changed <- file.path(fixture$paths$protein_qc_dir, uxcNames[[2L]])
    Sys.setFileTime(changed, file.mtime(fixture$archive) + 120)
    uxcOwnLoad(fixture)
    write("another run", changed, append = TRUE)
    written <- tools::md5sum(changed)
    within <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(within$status, "loaded", info = within$message)
    expect_identical(tools::md5sum(changed), written)
    Sys.setFileTime(changed, file.mtime(fixture$archive) + 120)
    asked <- uxpOpen(fixture$paths, uxpHeld(fixture))
    expect_identical(asked$status, "asked", info = asked$message)
    expect_identical(tools::md5sum(changed), written)
})

test_that("an earlier run's search table that cannot be removed is named, the step is done and nothing takes it", {
    seen <- uxfShiny()
    fixture <- uxcStep()
    table <- file.path(fixture$paths$protein_qc_dir, "ruv_covariates_optimization.tsv")
    expect_true(file.exists(table))
    original <- get("removeWorkflowOwnFiles", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(removeWorkflowOwnFiles = function(files, message) {
        if (any(basename(files) == basename(table))) {
            rlang::abort(sprintf(message, paste(files, collapse = ", ")), class = "workflow_figure_unwritten")
        }
        original(files, message)
    })
    fixture$norm$ruv_covariates_complete <- FALSE
    settings <- list(ruv_mode = "covariates", ruv_control_rule = "all_features", ruv_k_rule = "user", ruv_k = 1L,
        color_variable = "group", shape_variable = NULL)
    error <- k273Error(runDIAReferenceRuvCovariates(settings, fixture$workflow, fixture$norm, fixture$paths,
        "proteomics", "core", function(...) invisible(NULL), function() "group"))
    expect_identical(error, NA_character_)
    expect_true(isTRUE(fixture$norm$ruv_covariates_complete))
    said <- paste(seen$notes, collapse = " | ")
    expect_match(said, "ruv_covariates_optimization.tsv in ", fixed = TRUE)
    expect_match(said, fixture$paths$protein_qc_dir, fixed = TRUE)
    expect_match(said, "then delete it", fixed = TRUE)
    expect_no_match(said, "was not run", fixed = TRUE)
    expect_true(file.exists(table))
    fixture <- uxcStepExport(fixture)
    empty <- uxcIntoNew(fixture)
    expect_false(basename(table) %in% uxcThere(empty))
    expect_true(all(uxcNames[1:2] %in% uxcThere(empty)))
    uxcOwnLoad(fixture)
    expect_false(basename(table) %in% uxcCopied(fixture, "left"))
})

test_that("steps that cannot be read are not taken as no covariates step: the export fails", {
    unreadable <- list(getHistory = function() stop("the steps could not be read"))
    expect_error(protSessionRuvStepInTable(unreadable), "the steps could not be read", fixed = TRUE)
    expect_error(protSessionRuvFilesHeld(unreadable, list()), "the steps could not be read", fixed = TRUE)
    expect_true(protSessionRuvStepInTable(list(getHistory = function() list("normalized", "ruv_covariates"))))
    expect_false(protSessionRuvStepInTable(list(getHistory = function() list("normalized", "correlation_filtered"))))
})

library(testthat)

# The Summary's session file follows the saved comparisons: Copy remakes it when only they changed. Made-up data only.

test_that("Copy remakes the session file when only the saved comparisons changed", {
    context <- new.env()
    context$owned_export <- list(metadata_reference = "held", generation = "head")
    manager <- structure(list(.context = context), class = "DIAStateAdapter")
    made <- 0L
    testthat::local_mocked_bindings(
        isDIANativeSession = function(...) TRUE, isDIASessionOwnerPending = function(...) FALSE,
        diaNativeSessionFileState = function(...) "current",
        resolveDIAStateValue = function(...) list(contrasts_tbl = data.frame(contrasts = "groupb-groupa")),
        protSummaryRefreshArchive = function(...) made <<- made + 1L)
    folder <- withr::local_tempdir()
    copy <- function(contrasts) protSummaryEnsureSessionFile(list(state_manager = manager,
        contrasts_tbl = if (length(contrasts)) data.frame(contrasts = contrasts)), folder)
    copy("groupb-groupa")
    expect_identical(made, 0L)
    copy("groupa-groupb")
    expect_identical(made, 1L)
    copy(character())
    expect_identical(made, 2L)
})

test_that("the refusal over the comparisons says which the session opens with", {
    advice <- diaComparisonsRefusalAdvice(FALSE, FALSE)
    expect_match(advice, "It opens there with the comparisons it was saved with", fixed = TRUE)
    expect_match(advice, "choose any later ones again on that project's Design page", fixed = TRUE)
    expect_false(grepl("It opens there", diaComparisonsRefusalAdvice(TRUE, FALSE), fixed = TRUE))
})

test_that("the session file records the project's own list, unless a save could not write it", {
    folder <- withr::local_tempdir()
    # an imported list, edited by hand, names a pooled group the window does not hold
    writeLines(c("groupb-groupa", "grouppool-groupa"), file.path(folder, "contrast_strings.tab"))
    window <- data.frame(contrasts = "groupb-groupa")
    context <- new.env()
    manager <- structure(list(.context = context), class = "DIAStateAdapter")
    view <- list(design_matrix = data.frame(Run = "r1", group = "a"), contrasts_tbl = window,
        project_inputs = list(contrasts = diaRecordedComparisons(context, window$contrasts, folder),
            project = normalizePath(folder, winslash = "/")))
    expect_true(assertDIASessionDesignCurrent(view, folder))
    # a save that could not write the files: the window moved on, the project did not
    testthat::local_mocked_bindings(
        persistProtDesignBuilderArtifacts = function(...) stop("read-only"),
        notifyOmicsDesignNotWritten = function(...) invisible(NULL))
    writeProtDesignFilesOrNote(list(), list(state_manager = manager), folder)
    view$contrasts_tbl <- data.frame(contrasts = "groupa-groupb")
    view$project_inputs$contrasts <- diaRecordedComparisons(context, view$contrasts_tbl$contrasts, folder)
    expect_error(assertDIASessionDesignCurrent(view, folder), class = "saved_entity_conflict")
    # the next save that writes them ends that
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL))
    writeProtDesignFilesOrNote(list(), list(state_manager = manager), folder)
    expect_false(isTRUE(context$design_files_behind))
})

test_that("after a load Copy remakes the session file when only the comparisons changed", {
    context <- new.env()
    context$native_metadata_reference <- "loaded"
    manager <- structure(list(.context = context), class = "DIAStateAdapter")
    made <- 0L
    testthat::local_mocked_bindings(
        isDIANativeSession = function(...) TRUE, isDIASessionOwnerPending = function(...) FALSE,
        diaNativeSessionFileState = function(...) "current",
        resolveDIAStateValue = function(...) list(contrasts_tbl = data.frame(contrasts = "groupb-groupa")),
        protSummaryRefreshArchive = function(...) stop("no export of this window"))
    folder <- withr::local_tempdir()
    protSummaryEnsureSessionFile(list(state_manager = manager,
        contrasts_tbl = data.frame(contrasts = "groupa-groupb"),
        export_session_for_copy = function() made <<- made + 1L), folder)
    expect_identical(made, 1L)
})

test_that("a session file that stays out of date is said in one sentence", {
    manager <- structure(list(.context = new.env()), class = "DIAStateAdapter")
    state <- "older"
    testthat::local_mocked_bindings(
        isDIANativeSession = function(...) TRUE, isDIASessionOwnerPending = function(...) FALSE,
        diaNativeSessionFileState = function(...) state, diaSessionComparisonsMoved = function(...) FALSE,
        protSummaryRefreshArchive = function(...) stop("cannot"))
    ensure <- function(...) protSummaryEnsureSessionFile(list(state_manager = manager), withr::local_tempdir(), ...)
    expect_match(ensure(), "The session file could not be brought up to date", fixed = TRUE)
    expect_match(ensure(renew = TRUE), "may still hold the moved files", fixed = TRUE)
    state <- "current"
    expect_null(ensure())
    expect_match(ensure(renew = TRUE), "may still hold the moved files", fixed = TRUE)
    state <- "missing"
    expect_null(ensure())
    expect_null(ensure(renew = TRUE))
})

test_that("after an export of a session file a chosen .rds is another file, not an error", {
    context <- new.env()
    context$store <- list(identity = "open")
    context$head <- list(entity_id = "head")
    context$owned_export <- list(identity = "open", generation = "head", format = "native_v1")
    manager <- structure(list(.context = context), class = "DIAStateAdapter")
    testthat::local_mocked_bindings(checkWorkflowEntityStore = function(...) invisible(NULL),
        assertDIAExportReady = function(...) invisible(NULL))
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(list(), path)
    expect_null(resolveDIAOwnedExport(manager, path))
})

test_that("Design entries that are not saved are told from the saved design", {
    state <- function(group, contrasts, saved_formula = "~ 0 + group") list(
        design_matrix = function() data.frame(Run = c("r1", "r2"), group = group, replicates = c(1L, 1L)),
        removed_samples = function() character(), factors = function() character(),
        contrasts = function() contrasts, renames = function() character(), formula = function() saved_formula)
    saved <- list(design_matrix = data.frame(Run = c("r1", "r2"), group = c("a", "b"), replicates = c(1, 1)),
        contrasts_tbl = data.frame(contrasts = "groupb-groupa"),
        config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
    listed <- buildOmicsDesignContrastState(saved$contrasts_tbl, saved$design_matrix$group)
    other <- buildOmicsDesignContrastState(data.frame(contrasts = "groupa-groupb"), saved$design_matrix$group)
    none <- buildOmicsDesignContrastState(NULL)
    expect_false(omicsDesignUnsavedEntries(state(c("a", "b"), listed), saved))
    expect_true(omicsDesignUnsavedEntries(state(c("a", "b"), other), saved))
    expect_true(omicsDesignUnsavedEntries(state(c("a", "a"), listed), saved))
    expect_false(omicsDesignUnsavedEntries(state(c(NA, NA), none), NULL))
    expect_true(omicsDesignUnsavedEntries(state(c("a", NA), none), NULL))
})

test_that("a window with an analysis and no results has something a load would replace, and says so plainly", {
    manager <- structure(list(getHistory = function() list("initial", "protein_s4")), class = "DIAStateAdapter")
    session <- list(userData = new.env())
    bus <- list(state_manager = manager)
    expect_true(daSessionWindowHoldsWork(session, bus, NULL, "lipidomics"))
    bus$state_manager <- structure(list(getHistory = function() list("initial")), class = "DIAStateAdapter")
    expect_false(daSessionWindowHoldsWork(session, bus, NULL, "lipidomics"))
    expect_null(daSessionUnsavedText(session, "lipidomics"))
    session$userData$omics_design_unsaved_lipidomics <- function() TRUE
    expect_true(daSessionWindowHoldsWork(session, bus, NULL, "lipidomics"))
    expect_match(daSessionUnsavedText(session, "lipidomics"), "will be lost", fixed = TRUE)
    expect_false(grepl("differential results", daSessionReplaceText(FALSE), fixed = TRUE))
})

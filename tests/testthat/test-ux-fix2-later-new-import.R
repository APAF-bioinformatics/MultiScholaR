# G1-41: after "Use Existing Project" the app holds no analysis, but the project folder holds results that an import
# and its later steps replace. Made-up folders only.
laterImportGuard <- function(results_dir, env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$asked <- list()
    handler <- NULL
    guard <- installReimportGuard(list(), list(ns = identity),
        list2env(list(state_manager = NULL, design_matrix = NULL), parent = emptyenv()), omicGuiConfig("proteomics"),
        observeEventFn = function(event, expr) {
            body <- substitute(expr)
            caller <- parent.frame()
            handler <<- function() eval(body, caller)
        },
        showModal = function(ui) seen$asked <- c(seen$asked, list(paste(as.character(ui), collapse = ""))),
        removeModal = function() NULL, resultsDir = results_dir)
    seen$ran <- 0L
    seen$press <- function() guard(function(restart) {
        seen$ran <- seen$ran + 1L
        restart()
    })
    seen$confirm <- function() handler()
    seen
}

test_that("G1-41: a project that holds results is asked before an import replaces them", {
    results <- withr::local_tempdir()
    dir.create(file.path(results, "da_proteins"))
    writeLines("x", file.path(results, "da_proteins", "results.tab"))
    guard <- laterImportGuard(results)
    guard$press()
    expect_identical(c(length(guard$asked), guard$ran), c(1L, 0L))
    expect_match(guard$asked[[1L]], "This project already holds results", fixed = TRUE)
    expect_match(guard$asked[[1L]], results, fixed = TRUE)
    expect_match(guard$asked[[1L]], "Cancel", fixed = TRUE)
    expect_identical(readLines(file.path(results, "da_proteins", "results.tab")), "x")
    guard$confirm()
    expect_identical(c(length(guard$asked), guard$ran), c(1L, 1L)) # one question for one import
})

test_that("G1-41: a project without results is not asked", {
    results <- withr::local_tempdir()
    dir.create(file.path(results, "da_proteins"))
    dir.create(file.path(results, "cache", "uniprot_annotations"), recursive = TRUE)
    writeLines("x", file.path(results, "cache", "uniprot_annotations", "uniprot_annotations.RDS"))
    for (dir in list(results, file.path(results, "not_there"), NULL)) {
        guard <- laterImportGuard(dir)
        guard$press()
        expect_identical(c(length(guard$asked), guard$ran), c(0L, 1L))
    }
})

test_that("G1-41: a saved design folder of another project is asked about when this project holds results", {
    root <- withr::local_tempdir()
    paths <- list(source_dir = file.path(root, "open", "scripts", "proteomics"),
        results_dir = file.path(root, "open", "results", "proteomics"))
    other <- file.path(root, "other", "scripts", "proteomics")
    for (dir in c(paths$source_dir, paths$results_dir, other)) dir.create(dir, recursive = TRUE)
    writeLines("x", file.path(other, "data_cln.tab"))
    bus <- shiny::reactiveValues(data_tbl = NULL, state_manager = NULL, design_matrix = NULL)
    expect_false(omicDesignFolderIsForeign(bus, paths, other))
    writeLines("x", file.path(paths$results_dir, "results.tab"))
    expect_true(omicDesignFolderIsForeign(bus, paths, other))
})

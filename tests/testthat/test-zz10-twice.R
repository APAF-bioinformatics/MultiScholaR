# Audit probe: the archive a project was filled from is loaded there again after a combined figure of this window's run
# folder was written. The question is answered with yes.
for (e in parse(testthat::test_path("test-ux-fix2-session-prot.R"))) {
    if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for")))) eval(e, environment())
}

zz10 <- function(figure, envir = parent.frame()) {
    fixture <- uxpDesigned(envir)
    paths <- fixture$paths
    root <- withr::local_tempdir(.local_envir = envir)
    for (field in grep("_dir$", names(paths), value = TRUE)) {
        paths[[field]] <- file.path(root, field)
        dir.create(paths[[field]])
    }
    paths$publication_graphs_dir <- file.path(root, "publication_graphs")
    paths$time_dir <- file.path(paths$publication_graphs_dir, "filtering_qc", "20261226_080000")
    dir.create(paths$time_dir, recursive = TRUE)
    first <- uxpOpen(paths, uxpHeld(fixture), envir = envir)
    cat("\nfirst load:", first$status, first$message, "\n")
    table <- list.files(paths$protein_qc_dir, "normalised_results.*[.]tsv$", full.names = TRUE)[[1L]]
    write("another run", table, append = TRUE)
    if (!is.null(figure)) {
        path <- file.path(paths$time_dir, figure)
        writeLines("a figure of the new run", path)
        Sys.setFileTime(path, Sys.time() + 3600)
    }
    asked <- uxpOpen(paths, uxpHeld(fixture), envir = envir)
    again <- uxpOpen(paths, uxpHeld(fixture), replace = TRUE, envir = envir)
    aside <- list.files(list.files(paths$source_dir, "^replaced_by_session_load_", full.names = TRUE), recursive = TRUE)
    cat("without an answer:", asked$status, "| answered yes:", again$status, again$message, "\nset aside:",
        paste(aside, collapse = " | "), "\n")
    again
}

test_that("ZZ10 no figure", {
    uxfShiny()
    cat("\n## no figure\n")
    expect_identical(zz10(NULL)$status, "loaded")
})

test_that("ZZ10 another figure of the run folder", {
    uxfShiny()
    cat("\n## another figure of the run folder\n")
    expect_identical(zz10("12_correlation_filtered_proteins_total.png")$status, "loaded")
})

test_that("ZZ10 a combined figure of the run folder", {
    uxfShiny()
    cat("\n## a combined figure of the run folder\n")
    expect_identical(zz10("12_correlation_filtered_combined_plots.png")$status, "loaded")
})

test_that("ZZ10 a combined figure, listed once", {
    uxfShiny()
    cat("\n## a combined figure, listed once\n")
    testthat::local_mocked_bindings(omicsSessionOutsideFiles = function(...) character())
    expect_identical(zz10("12_correlation_filtered_combined_plots.png")$status, "loaded")
})

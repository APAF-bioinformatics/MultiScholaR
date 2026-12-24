# Saved integration tables on synthetic data, for a base/head comparison (run on a runner).
suppressMessages({library(testthat); library(MultiScholaR)})
e <- new.env(parent = asNamespace("MultiScholaR"))
for (h in list.files("tests/testthat", "^helper.*\\.R$", full.names = TRUE)) try(sys.source(h, e), silent = TRUE)
s <- readLines("tests/testthat/test-integration-record.R")
p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e)
e$intRecData <- function() normalizePath("tests/testdata/integration")
out <- "ux-out/saved"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
run <- function(pairs, name) {
    local({
        project <- e$intRecProject(pairs = pairs)
        e$intRecJourney(project)
        dir <- project$paths$results_dir
        files <- list.files(dir, "\\.(tsv|csv)$", recursive = TRUE)
        for (f in files) {
            to <- file.path(out, name, f); dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
            file.copy(file.path(dir, f), to)
        }
        cat(sprintf("%s\t%s\t%s\n", name, files, vapply(file.path(dir, files), function(f) digest::digest(file = f, algo = "sha256"), "")),
            sep = "", file = file.path(out, "hashes.tsv"), append = TRUE)
    })
}
run(FALSE, "plain"); run(TRUE, "pairs")

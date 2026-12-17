# KIT-167 range-mode fold-ins: show that the new tests fail on the audited base (a874382ca) and, for the
# tests that pin behaviour the base already has, on mutants of the base. Runs val-tests.R on a worktree of
# the base with the fold-in helper and test file copied in, one configuration per mutant.
# Usage: Rscript split-range-fold.R <out dir> <base commit>
a <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(a[[1L]], mustWork = FALSE)
base <- a[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
harness <- "docs/qa/workflow-execution/kit/kit-159/harness"
tests <- file.path(harness, "msrval/tests/testthat")
inputs <- file.path(harness, "msrval/R/inputs.R")
mutants <- list(
    base = NULL,
    m1_member_span_short = list("+ en$compressed_bytes\n", "+ en$compressed_bytes - 2\n"),
    m2_member_read_removed = list(
        "put(en$local_offset, fetch$get(url, en$local_offset, en$local_offset + total - 1))",
        "NULL"),
    m3_member_hash_check_removed = list("valVerifyFile(res$paths, mm$bytes, mm$sha256, r$role)", "NULL"))
for (nm in names(mutants)) {
    wt <- file.path(tempdir(), paste0("base-", nm))
    system2("git", c("worktree", "add", "--detach", wt, base), stdout = FALSE, stderr = FALSE)
    file.copy(file.path(tests, c("helper-range.R", "test-range-fold.R")),
              file.path(wt, tests), overwrite = TRUE)
    mu <- mutants[[nm]]
    if (!is.null(mu)) {
        f <- file.path(wt, inputs)
        txt <- paste0(paste(readLines(f), collapse = "\n"), "\n")
        new <- sub(mu[[1L]], mu[[2L]], txt, fixed = TRUE)
        if (identical(new, txt)) stop("mutant ", nm, " did not change the base code")
        writeLines(new, f, sep = "")
    }
    log <- file.path(out, paste0(nm, ".log"))
    st <- system2("Rscript", c(file.path(wt, harness, "val-tests.R"), file.path(out, nm),
                               "--files", "range-fold"), stdout = log, stderr = log)
    cat(sprintf("KIT167-SPLIT %s exit=%s\n", nm, st))
}

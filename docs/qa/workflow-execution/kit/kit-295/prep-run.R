# KIT-295 step P: one preparation on a runner. Fetch the ticket's inputs by accession (resume,
# MANIFEST SHA-256 checked by msrval::valFetchInputs), run the ticket tests of prepare.R, run
# prepareInputs, record counts and the SHA-256 of every prepared file. Prepared files stay in
# RUNNER_TEMP (feature-level tables of non-redistributable inputs never leave the job).
# Usage: Rscript prep-run.R <ticket number> <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[[1L]])
out <- args[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
kit <- sprintf("%s/kit-%d", K295_KIT, n)
t0 <- Sys.time()
status <- data.frame(item = character(), result = character(), seconds = numeric(),
                     detail = character(), stringsAsFactors = FALSE)
note <- function(item, result, t, detail = "") {
    status[nrow(status) + 1L, ] <<- list(item, result, as.numeric(difftime(Sys.time(), t, units = "secs")),
                                         substr(gsub("[\r\n\t]+", " ", detail), 1L, 300L))
    k295Write(status, file.path(out, sprintf("p-%d-status.tsv", n)))
}

# 1. the ticket tests (synthetic fixtures; first run of code written blind)
t1 <- Sys.time()
res <- tryCatch({
    rep <- testthat::test_file(file.path(kit, "tests", "test-prepare.R"), reporter = "silent",
                               stop_on_failure = FALSE)
    df <- as.data.frame(rep)
    k295Write(df[, intersect(c("test", "nb", "failed", "skipped", "error", "warning"), names(df))],
              file.path(out, sprintf("p-%d-tests.tsv", n)))
    bad <- unlist(lapply(rep, function(tt) lapply(tt$results, function(r) {
        if (inherits(r, c("expectation_failure", "expectation_error"))) {
            sprintf("%s | %s | %s", tt$test, class(r)[[1L]], substr(gsub("[\r\n]+", " ", conditionMessage(r)), 1L, 500L))
        }
    })), use.names = FALSE)
    writeLines(as.character(bad), file.path(out, sprintf("p-%d-test-failures.txt", n)))
    sprintf("tests=%d failed=%d errors=%d skipped=%d", nrow(df), sum(df$failed), sum(df$error),
            sum(df$skipped))
}, error = function(e) paste("test runner error:", class(e)[[1L]], conditionMessage(e)))
note("ticket_tests", if (grepl("failed=0 errors=0", res)) "pass" else "not_pass", t1, res)

if (identical(args[3], "tests")) quit(status = 0L)   # tests-only: the failure messages of the ticket tests

# 2. fetch
t2 <- Sys.time()
dest <- file.path(k295Tmp(), "val-data", n)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
m <- utils::read.delim(file.path(kit, "inputs.tsv"), colClasses = "character", na.strings = character(),
                       quote = "")
roles <- m$role
if (n == 161L) roles <- setdiff(roles, "ionstar_zip") # fetched by range below (3.2 item 2)
members_dir <- kit
man <- m[m$role %in% roles, ]
for (i in seq_len(nrow(man))) {                         # a members file not yet recorded: blank it (airway)
    if (nzchar(man$members[[i]]) && !file.exists(file.path(members_dir, man$members[[i]]))) man$members[[i]] <- ""
}
options(k295.expected = stats::setNames(man$sha256, man$url))
fetched <- tryCatch(msrval::valFetchInputs(man, dest, members_dir = members_dir, download = k295Download),
                    error = function(e) e)
if (inherits(fetched, "error")) {
    note("fetch", "failed", t2, paste(class(fetched)[[1L]], conditionMessage(fetched)))
    if (file.exists(file.path(k295Tmp(), "dl.log"))) file.copy(file.path(k295Tmp(), "dl.log"), file.path(out, sprintf("p-%d-download.log", n)))
    quit(status = 1L)
}
k295Write(fetched[, intersect(c("role", "member", "status"), names(fetched))],
          file.path(out, sprintf("p-%d-fetch.tsv", n)))
if (n == 161L) {
    z <- m[m$role == "ionstar_zip", ]
    got <- tryCatch(k295FetchZipMembers(z$url, as.numeric(z$bytes), file.path(kit, "members-ionstar_zip.tsv"),
                                        file.path(dest, "pxd057758", "ionstar_zip-members")),
                    error = function(e) data.frame(member = NA, status = paste("error:", class(e)[[1L]]),
                                                   bytes = NA, sha_ok = FALSE))
    k295Write(got, file.path(out, "p-161-fetch-range.tsv"))
    if (!all(got$status == "verified")) {
        note("fetch_ionstar_range", "failed", t2, "gate F-R path failed")
        quit(status = 1L)
    }
}
if (file.exists(file.path(k295Tmp(), "dl.log"))) file.copy(file.path(k295Tmp(), "dl.log"), file.path(out, sprintf("p-%d-download.log", n)))
note("fetch", "verified", t2, sprintf("%d rows", nrow(fetched)))

# 3. the preparation
t3 <- Sys.time()
work <- file.path(k295Tmp(), "val-private", sprintf("prep-%d", n))
dir.create(work, recursive = TRUE, showWarnings = FALSE)
env <- msrval::valTicketEnv(file.path(kit, "prepare.R"))
extra <- switch(as.character(n), "160" = list(datasets = "p15"), list())
prep <- tryCatch({
    utils::capture.output(p <- do.call(env$prepareInputs, c(list(dest, work), extra)))
    p
}, error = function(e) e)
if (inherits(prep, "error")) {
    note("prepareInputs", "failed", t3, paste(class(prep)[[1L]], digest::digest(conditionMessage(prep), algo = "sha256", serialize = FALSE)))
    # the masked message class only; the text may name identifiers of non-redistributable inputs
    writeLines(paste(class(prep), collapse = " "), file.path(out, sprintf("p-%d-error-class.txt", n)))
    quit(status = 1L)
}
files <- list.files(work, recursive = TRUE, full.names = TRUE)
k295Write(data.frame(file = sub(paste0(work, "/"), "", files, fixed = TRUE), bytes = file.size(files),
                    sha256 = vapply(files, k295Sha256, "")),
          file.path(out, sprintf("p-%d-prepared-files.tsv", n)))
counts <- list.files(work, "^prepare-counts[.]tsv$", recursive = TRUE, full.names = TRUE)
for (cf in counts) file.copy(cf, file.path(out, sprintf("p-%d-%s", n, basename(cf))), overwrite = TRUE)
units <- if (is.list(prep$units)) names(prep$units) else character()
k295Write(data.frame(unit = units), file.path(out, sprintf("p-%d-units.tsv", n)))
tr <- tryCatch(env$buildTruth(dest), error = function(e) e)
k295Write(data.frame(truth_table = if (inherits(tr, "error")) paste("error:", class(tr)[[1L]]) else names(tr),
                     rows = if (inherits(tr, "error")) NA_integer_ else vapply(tr, nrow, 1L)),
          file.path(out, sprintf("p-%d-truth-tables.tsv", n)))
note("prepareInputs", "completed", t3, sprintf("%d units; %d prepared files", length(units), length(files)))
note("total", "done", t0)

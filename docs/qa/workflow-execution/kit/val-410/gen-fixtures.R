# VAL-410 R-A2/R-B: the KIT-073 and KIT-094 fixture snapshots, by the targeted mechanical edit the audit rules (section 4).
# - KIT-094: new snapshot = kit095WithoutTranscriptomics(current, old) (the test's own function, read from the test file).
# - KIT-073: new snapshot = the test's own normalisation (its lines, evaluated from the test file's parse) applied to the
#   current dump; entries of operations the old snapshot lacks are first added to a patched copy of `frozen` in their
#   normalised form (section NULL, handler NULL) so the test's lines do not blank them; da$results$contrasts_results (not
#   compared by the test) is kept from the old snapshot.
# Applies nothing to the tree's tests: candidates go to <out>; then each candidate is copied over the fixture in THIS
# working tree (a disposable runner checkout) and its test file is run in a fresh process (counts in the tests table).
# Also writes a leaf-level diff (old against new): path, kind, detail (names inside a NULL-to-list leaf; the maximum
# relative numeric difference for numeric leaves).
# Usage (package root): Rscript gen-fixtures.R <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 1L)
out <- arguments[[1L]]; dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
library(testthat)
meta <- character(); note <- function(...) { meta <<- c(meta, paste0(...)); cat(paste0(...), "\n") }
note(R.version.string, "; BLAS ", extSoftVersion()[["BLAS"]])

sha <- function(x) digest::digest(serialize(x, NULL, version = 3L), algo = "sha256", serialize = FALSE)
leafDiff <- function(old, new, path = "") {
    row <- function(kind, detail = "") list(data.frame(path = if (nzchar(path)) path else "/", kind = kind, detail = detail, stringsAsFactors = FALSE))
    if (identical(old, new)) return(list())
    if (is.null(old) && !is.null(new)) return(row(if (is.list(new)) "NULL-to-list" else "added",
        if (is.list(new)) paste(utils::head(names(new), 60L), collapse = ",") else paste(class(new), length(new))))
    if (!is.null(old) && is.null(new)) return(row(if (is.list(old)) "list-to-NULL" else "removed", if (is.list(old)) paste(utils::head(names(old), 60L), collapse = ",") else ""))
    if (isS4(old) && isS4(new) && identical(class(old), class(new))) {
        rows <- list()
        for (slot in methods::slotNames(old)) rows <- c(rows, leafDiff(methods::slot(old, slot), methods::slot(new, slot), paste0(path, "@", slot)))
        if (!length(rows)) rows <- row("differs-opaque", paste(sha(old), sha(new)))
        return(rows)
    }
    if (isS4(old) || isS4(new) || is.environment(old) || is.function(old))
        return(row("differs-opaque", paste(sha(old), sha(new))))
    if (is.list(old) && is.list(new)) {
        on <- names(old); nn <- names(new); rows <- list()
        if (!is.null(on) && !is.null(nn)) {
            for (name in union(on, nn)) {
                rows <- c(rows, leafDiff(if (name %in% on) old[[name]] else NULL, if (name %in% nn) new[[name]] else NULL,
                    paste(path, name, sep = "/")))
            }
        } else for (i in seq_len(max(length(old), length(new)))) {
            rows <- c(rows, leafDiff(if (i <= length(old)) old[[i]] else NULL, if (i <= length(new)) new[[i]] else NULL, paste0(path, "[[", i, "]]")))
        }
        if (!length(rows)) rows <- row("attributes", paste(setdiff(union(names(attributes(old)), names(attributes(new))), "names"), collapse = ","))
        return(rows)
    }
    if (is.numeric(old) && is.numeric(new) && length(old) == length(new)) {
        both <- is.finite(old) & is.finite(new)
        rel <- if (any(both)) max(abs(old[both] - new[both]) / pmax(abs(old[both]), abs(new[both]), .Machine$double.xmin)) else NA_real_
        return(row("numeric", sprintf("n=%d maxrel=%.3g na_or_nonfinite_changed=%s", length(old), rel, !identical(is.finite(old), is.finite(new)))))
    }
    if (is.atomic(old) && is.atomic(new)) return(row("value", sprintf("%s[%d] -> %s[%d]; %s -> %s", class(old)[[1L]], length(old), class(new)[[1L]], length(new),
        substr(paste(utils::head(as.character(old), 2L), collapse = "|"), 1L, 80L), substr(paste(utils::head(as.character(new), 2L), collapse = "|"), 1L, 80L))))
    row("differs", paste(sha(old), sha(new)))
}
writeDiff <- function(diff, file) {
    table <- if (length(diff)) do.call(rbind, diff) else data.frame(path = character(), kind = character(), detail = character())
    utils::write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE)
    table
}
runTestFile <- function(file, tag) {
    system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "docs/qa/workflow-execution/kit/val-410/dump-run.R", file.path(out, paste0("selfcheck-", tag)), file),
        stdout = file.path(out, paste0("selfcheck-", tag, ".txt")), stderr = file.path(out, paste0("selfcheck-", tag, ".txt")))
}

# ---- KIT-094 -------------------------------------------------------------------------------------------------------
test094 <- "tests/testthat/test-workflow-omics-binding-steps.R"
fixture094 <- "tests/testthat/fixtures/kit094-characterisation.rds"
definitions <- new.env(parent = asNamespace("MultiScholaR"))
for (expression in parse(test094, keep.source = FALSE)) if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, definitions)
old094 <- readRDS(fixture094)
current094 <- suppressWarnings(suppressMessages(definitions$kit094Characterisation(tempfile("kit094-"))))
new094 <- definitions$kit095WithoutTranscriptomics(current094, old094)
d <- writeDiff(leafDiff(old094, new094), file.path(out, "kit094-leafdiff.tsv"))
note("KIT-094: parts ", paste(names(new094), collapse = ","), "; leaves differing ", nrow(d))
saveRDS(new094, file.path(out, "kit094-characterisation.rds"))
note("KIT-094 candidate sha256 ", digest::digest(file = file.path(out, "kit094-characterisation.rds"), algo = "sha256"))

# ---- KIT-073 -------------------------------------------------------------------------------------------------------
test073 <- "tests/testthat/test-workflow-omics-declarations.R"
fixture073 <- "tests/testthat/fixtures/kit073-omics-declarations-frozen.rds"
old073 <- readRDS(fixture073)
first <- NULL
for (expression in parse(test073, keep.source = FALSE)) if (is.call(expression) && identical(expression[[1L]], as.name("test_that"))) { first <- expression; break }
body <- as.list(first[[3L]])[-1L]
at <- which(vapply(body, function(e) is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name("current")), logical(1L)))
loop <- which(vapply(body, function(e) is.call(e) && identical(e[[1L]], as.name("for")), logical(1L)))[[1L]]
stopifnot(length(at) == 1L, loop > at)
dump073 <- suppressWarnings(suppressMessages(omicsDeclarationsDump(tempfile("kit073-"))))
patched <- old073
for (omic in c("lipidomics", "metabolomics")) for (name in setdiff(names(dump073$registry[[omic]]), names(old073$registry[[omic]]))) {
    element <- dump073$registry[[omic]][[name]]
    if (identical(element$entry$compute, "omics")) { element$entry$section <- NULL; element$entry["handler"] <- list(NULL) }
    patched$registry[[omic]][[name]] <- element
}
env <- new.env(parent = globalenv()); env$frozen <- patched; env$current <- dump073; env$root <- tempfile()
for (e in body[(at + 1L):loop]) eval(e, env)
new073 <- env$current
# The test compares only da$results[products]; every other part of `da` (the manifest, contrasts_results) stays the old snapshot's.
for (omic in c("lipidomics", "metabolomics")) {
    products <- setdiff(names(old073[[omic]]$da$results), "contrasts_results")
    kept <- old073[[omic]]$da
    kept$results[products] <- new073[[omic]]$da$results[products]
    new073[[omic]]$da <- kept
}
# the names the patched frozen added are only those absent from the old snapshot; report them
added <- unlist(lapply(c("lipidomics", "metabolomics"), function(o) paste(o, setdiff(names(patched$registry[[o]]), names(old073$registry[[o]])), sep = ":")))
note("KIT-073: registry entries absent from the old snapshot (added in normalised form): ", paste(added, collapse = ", "))
d <- writeDiff(leafDiff(old073, new073), file.path(out, "kit073-leafdiff.tsv"))
note("KIT-073: leaves differing ", nrow(d))
saveRDS(new073, file.path(out, "kit073-omics-declarations-frozen.rds"))
note("KIT-073 candidate sha256 ", digest::digest(file = file.path(out, "kit073-omics-declarations-frozen.rds"), algo = "sha256"))

# ---- self-check: each candidate over its fixture in this disposable checkout, the test file in a fresh process --------
file.copy(file.path(out, "kit094-characterisation.rds"), fixture094, overwrite = TRUE)
file.copy(file.path(out, "kit073-omics-declarations-frozen.rds"), fixture073, overwrite = TRUE)
runTestFile("test-workflow-omics-binding-steps.R", "kit094")
runTestFile("test-workflow-omics-declarations.R", "kit073")
for (tag in c("kit094", "kit073")) {
    tsv <- list.files(file.path(out, paste0("selfcheck-", tag)), pattern = "tests\\.tsv$", full.names = TRUE)
    if (length(tsv)) note("self-check ", tag, ": ", paste(readLines(tsv)[2L])) else note("self-check ", tag, ": no table")
}
writeLines(meta, file.path(out, "meta.txt"))

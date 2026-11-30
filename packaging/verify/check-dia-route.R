# KIT-285 step 5 (K285I-02): the real DIA routes on a tiny synthetic store, each in a CHILD R (the plain launcher's route), from the moved
# bundle's R: the native precursor rollup (backend P14, the provider and the query library) against the R reference rollup (backend
# legacy, R's own sum() on the main thread), whose output pages must be identical; the sample filter's physical mode (the fast writer)
# against its legacy mode; and a scan that no temporary file (*.tmp-*) is left after the commits. Synthetic data only. Build-time check.
# The stores come from the step-8 generator (packaging/verify/k285-memory/gen-store.R: S1 = 8 samples x 140 proteins x 4 peptides x 2 forms
# = 8,960 rows); the measuring process is the step-8 measure.R. Both need the package root as the working directory.
route_run <- function(root, work) {
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    lines <- character()
    ok <- c()
    add <- function(...) lines <<- c(lines, sprintf(...))
    verdict <- function(name, value) ok[[name]] <<- isTRUE(value)
    run <- function(args) processx::run(rscript, c("--vanilla", args), wd = root, error_on_status = FALSE, stderr = "2>&1", timeout = 900)
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    generate <- function(id, stage) {
        out <- file.path(work, id)
        result <- run(c("packaging/verify/k285-memory/gen-store.R", paste0("out=", out), "samples=8", "proteins=140", "peptides=4",
            "order=run", "style=plain", paste0("stage=", stage)))
        receipt <- if (file.exists(paste0(out, ".gen.json"))) jsonlite::read_json(paste0(out, ".gen.json"), simplifyVector = TRUE) else list()
        add("D2 store %s (%s): exit %s, rows %s, input_sha256 %s", id, stage, result$status, receipt$rows %||% "NA", receipt$input_sha256 %||% "NA")
        verdict(paste0("store_", id), identical(result$status, 0L) && dir.exists(out))
        out
    }
    measure <- function(store, op, option, tag) {
        copy <- file.path(work, paste0("run-", tag))
        parent <- paste0(copy, "-parent")
        dir.create(parent)
        file.copy(store, parent, recursive = TRUE)
        file.rename(file.path(parent, basename(store)), copy)
        unlink(parent, recursive = TRUE)
        json <- paste0(copy, ".json")
        result <- run(c("packaging/verify/k285-memory/measure.R", paste0("op=", op), paste0("store=", copy), paste0("out=", json), option))
        record <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
        left <- list.files(copy, pattern = "[.]tmp-", recursive = TRUE, all.files = TRUE, include.dirs = TRUE)
        hash <- if (!is.null(record$page_hashes)) digest::digest(record$page_hashes, algo = "sha256") else NA_character_
        add("D2 child %s: exit %s, status %s, pages %s, rows out %s, page hashes %s, writer %s, temporary files left %d", tag, result$status,
            record$status %||% "NA", record$pages %||% "NA", record$rows_out %||% "NA", substr(hash, 1L, 16L),
            paste(unlist(record$execution), collapse = "/"), length(left))
        if (!identical(result$status, 0L) || !identical(record$status, "completed")) add("D2 child %s output, last lines: %s", tag,
            paste(substr(utils::tail(strsplit(gsub("\r", "", result$stdout), "\n")[[1L]], 8L), 1L, 200L), collapse = " | "))
        verdict(paste0(tag, "_completed"), identical(result$status, 0L) && identical(record$status, "completed"))
        verdict(paste0(tag, "_no_tmp"), length(left) == 0L)
        list(hash = hash, record = record)
    }
    input <- generate("S1", "input")
    rolled <- generate("F1", "rolled")
    native <- measure(input, "rollup", "backend=P14", "rollup-native")
    reference <- measure(input, "rollup", "backend=legacy", "rollup-reference")
    verdict("rollup_native_writer", identical(native$record$execution$writer_backend, "fast_r"))
    verdict("rollup_identical", !is.na(native$hash) && identical(native$hash, reference$hash))
    add("D2 the native rollup's output pages are %s the R reference rollup's (R's sum() on the main thread)",
        if (isTRUE(ok[["rollup_identical"]])) "IDENTICAL to" else "DIFFERENT from")
    physical <- measure(rolled, "filter", "mode=physical", "filter-physical")
    legacy <- measure(rolled, "filter", "mode=legacy", "filter-legacy")
    verdict("filter_writer", identical(physical$record$execution$writer_backend, "fast_r"))
    verdict("filter_identical", !is.na(physical$hash) && identical(physical$hash, legacy$hash))
    add("D2 the physical sample filter's output pages are %s the legacy mode's", if (isTRUE(ok[["filter_identical"]])) "IDENTICAL to" else "DIFFERENT from")
    altered <- if (!is.na(native$hash)) paste0(if (substr(native$hash, 1L, 1L) == "0") "1" else "0", substring(native$hash, 2L)) else "x"
    verdict("comparison_can_fail", !identical(altered, reference$hash))
    unlink(work, recursive = TRUE)
    list(lines = lines, ok = ok)
}
`%||%` <- function(x, y) if (is.null(x) || !length(x) || (length(x) == 1L && is.na(x))) y else x

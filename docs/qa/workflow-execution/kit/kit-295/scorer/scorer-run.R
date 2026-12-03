# KIT-295 scorer, command line (the in-job caller uses the functions directly: see plan-format.md).
#   Rscript scorer-run.R schema-check --records <dir> [--cells <dir>] [--plan <plan.tsv>] [--keyfn <file.R>]
#                                     [--truth <f1,f2>] [--design <f1,f2>] --out <dir> [--strict]
#     Reads a real run's outputs and checks columns and types only. `schema-check.tsv` holds, per check, the scope, run,
#     file, column, expected type, a status (ok or fail: ...), the row count and the count of cells that do not parse.
#     With --plan it adds the plan checks: matrix against matrix_pre_ruv by table hash and option class, design samples
#     against the matrix columns (exact or lowercased), truth-key coverage (counts) and the contrast-label mapping.
#     No value of any table is written or printed. Exit 0 unless --strict and a check failed.
#   Rscript scorer-run.R score --plan <plan.tsv> --records <dir> --cells <dir> --out <dir> [--keyfn <file.R>]
#     Scores every run of the plan on the private tables and writes `metrics.tsv` and the set-level files. A key
#     function file defines `scKeyFn(feature_id, arm)` (the preparation's featureKey) for the adapter featureKey.
# The scorer files are read from the folder of this script.

script_dir <- function() {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) dirname(normalizePath(sub("^--file=", "", a[[1L]]))) else
        file.path(Sys.getenv("K295_ROOT", "."), "docs/qa/workflow-execution/kit/kit-295/scorer")
}
sc_dir <- script_dir()
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))
source(file.path(sc_dir, "scorer-set.R"))

scArgs <- function(x) {
    out <- list()
    i <- 1L
    while (i <= length(x)) {
        if (startsWith(x[[i]], "--")) {
            key <- sub("^--", "", x[[i]])
            if (i == length(x) || startsWith(x[[i + 1L]], "--")) {
                out[[key]] <- TRUE
                i <- i + 1L
            } else {
                out[[key]] <- x[[i + 1L]]
                i <- i + 2L
            }
        } else i <- i + 1L
    }
    out
}

scKeyFnFromFile <- function(path) {
    if (is.null(path) || isTRUE(path)) return(NULL)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env$scKeyFn
}

scMain <- function(argv) {
    mode <- argv[[1L]]
    a <- scArgs(argv[-1L])
    out <- a$out %||% stop("--out is required", call. = FALSE)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    key_fn <- scKeyFnFromFile(a$keyfn)
    if (identical(mode, "schema-check")) {
        res <- scSchemaCheck(a$records, a$cells, scSplit(a$truth), scSplit(a$design))
        if (!is.null(a$plan) && !isTRUE(a$plan)) res <- rbind(res, scPlanChecks(a$plan, a$records, a$cells, key_fn))
        scWriteTsv(res, file.path(out, "schema-check.tsv"))
        n_fail <- sum(!res$status %in% "ok")
        cat(sprintf("schema-check: %d checks, %d not ok\n", nrow(res), n_fail))
        if (isTRUE(a$strict) && n_fail > 0L) quit(status = 1L)
        return(invisible(res))
    }
    if (identical(mode, "score")) {
        scScoreRuns(a$plan, a$records, a$cells, out, key_fn = key_fn)
        return(invisible(NULL))
    }
    stop("unknown mode: ", mode, call. = FALSE)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE))) scMain(commandArgs(trailingOnly = TRUE))

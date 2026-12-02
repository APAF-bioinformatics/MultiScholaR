# KIT-295 scorer, command line.
#   Rscript scorer-run.R schema-check --records <dir> [--cells <dir>] [--truth <f1,f2>] [--design <f1,f2>] --out <dir> [--strict]
#     Reads a real run's outputs and checks columns and types only. The output `schema-check.tsv` holds, per check,
#     the scope, run, file, column, expected type, a status (ok or fail: ...), the row count and the count of cells
#     that do not parse. No value of any table is written or printed. Exit 0 unless --strict and a check failed.
#   Rscript scorer-run.R score --plan <plan.tsv> --records <dir> --cells <dir> --out <dir>
#     Scores every run of the plan (one row per run): run, baseline_run, design_file, truth (a file, or a folder of
#     `<contrast>.tsv`), primary ("g1,g2"), key_mode, nuisance_type, batch_col, rep_col, rank_col, treat_lfc,
#     bootstrap, seed, sens_exact, assays. Writes `<out>/<run>/metrics.tsv` and the combined `metrics.tsv`.
# The scorer files are read from the folder of this script.

script_dir <- function() {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) dirname(normalizePath(sub("^--file=", "", a[[1L]]))) else
        file.path(Sys.getenv("K295_ROOT", "."), "docs/qa/workflow-execution/kit/kit-295/scorer")
}
sc_dir <- script_dir()
source(file.path(sc_dir, "scorer-lib.R"))
source(file.path(sc_dir, "scorer-cell.R"))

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

scSplit <- function(x) if (is.null(x) || isTRUE(x)) character() else strsplit(x, ",", fixed = TRUE)[[1L]]

scReadTruthSource <- function(path) {
    if (is.na(path) || !nzchar(path)) return(NULL)
    if (dir.exists(path)) {
        f <- list.files(path, "[.]tsv$", full.names = TRUE)
        return(stats::setNames(lapply(f, scReadTsv, id_cols = "key"), sub("[.]tsv$", "", basename(f))))
    }
    scReadTsv(path, id_cols = "key")
}

scMain <- function(argv) {
    mode <- argv[[1L]]
    a <- scArgs(argv[-1L])
    out <- a$out %||% stop("--out is required", call. = FALSE)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (identical(mode, "schema-check")) {
        res <- scSchemaCheck(a$records, a$cells, scSplit(a$truth), scSplit(a$design))
        utils::write.table(res, file.path(out, "schema-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        n_fail <- sum(!res$status %in% "ok")
        cat(sprintf("schema-check: %d checks, %d not ok\n", nrow(res), n_fail))
        if (isTRUE(a$strict) && n_fail > 0L) quit(status = 1L)
        return(invisible(res))
    }
    if (identical(mode, "score")) {
        plan <- utils::read.delim(a$plan, colClasses = "character", na.strings = character(), quote = "")
        all <- list()
        for (i in seq_len(nrow(plan))) {
            p <- plan[i, ]
            design <- scReadTsv(p$design_file, id_cols = c("sample", "group"))
            samples <- data.frame(sample = design$sample, group = design$group, stringsAsFactors = FALSE)
            if (nzchar(p$batch_col)) samples$batch <- design[[p$batch_col]]
            if (nzchar(p$rep_col)) samples$replicate_group <- design[[p$rep_col]]
            if (nzchar(p$rank_col)) samples$run_rank <- design[[p$rank_col]]
            cfg <- list(primary = scSplit(p$primary), key_mode = p$key_mode, nuisance_type = p$nuisance_type,
                        treat_lfc = as.numeric(p$treat_lfc), bootstrap = identical(p$bootstrap, "TRUE"),
                        seed = as.integer(p$seed), sens_exact = identical(p$sens_exact, "TRUE"),
                        assays = if (nzchar(p$assays)) scSplit(p$assays))
            cell <- file.path(a$cells, p$run)
            base <- if (nzchar(p$baseline_run) && !identical(p$baseline_run, p$run)) file.path(a$cells, p$baseline_run)
            m <- scScoreCell(file.path(a$records, p$run), cell, cfg, samples, base, scReadTruthSource(p$truth))
            m <- cbind(data.frame(run = p$run, stringsAsFactors = FALSE), m)
            dir.create(file.path(out, p$run), showWarnings = FALSE)
            utils::write.table(m, file.path(out, p$run, "metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            all[[i]] <- m
        }
        utils::write.table(do.call(rbind, all), file.path(out, "metrics.tsv"), sep = "\t", quote = FALSE,
                           row.names = FALSE, na = "NA")
        return(invisible(NULL))
    }
    stop("unknown mode: ", mode, call. = FALSE)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE))) scMain(commandArgs(trailingOnly = TRUE))

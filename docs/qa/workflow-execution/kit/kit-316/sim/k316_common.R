# KIT-316 section 5 validation harness: what the run copies k316_s1.R to k316_s4.R share. Evidence tooling only; nothing
# under R/ changes. The KIT-313 run copies (s1_classic.R, s2_limpa.R, s3_trx.R, s4_lipid_metab.R, k313_common.R) and the
# KIT-314 run copies (k314_common.R, k314_s1.R, k314_s2.R, k314_s3.R) are read at the commits and sha256 pinned below and are
# never edited: a k316 run copy reads the KIT-313 script, applies the KIT-314 run copy's anchored edits (where one exists),
# then its own anchored edits (an anchor that is not found exactly once stops the run), and evaluates the result.
# K316_DRYRUN=1 applies the edits and parses the result without running it.
#
# New arms (outside every stream table of the base scripts, 1-43, and of KIT-314, 51 and 52; stream = seed * 100 + arm):
#   61  the before diagnostics of the generated data: buildRuvDiagnosticsProduct("before", ...), both parts, on what
#       ruvDiagnosticsObjectInputs reads of the script's own object, with the oracle controls as the control list; the
#       cell's declared batch where it has one; on C0, C3 and CR again with KIT-314's decoy layout as the declared batch
#       (keys "decoy."); the cheap part again with the degraded list (keys "degraded.") where the cell has one
#   62  the after diagnostics of arm 7's factors (all features, k = E): the cheap part of the after stage (D2, D5, D6, D7)
#   63  the after diagnostics of arm 8's factors (oracle controls, k = E) with D8 (computeRuvDiagnosticsOfRun), and of
#       arm 9's (the degraded list; keys "degraded.")
#   64  the after diagnostics of arm 31's factors (first pass, share 0.75), on H65, where arm 31 runs as its reference arm
#   65  the after diagnostics of arms 51 and 52 (the declared batch options)    needs KIT-314 Part B's package functions
# Each of these arms writes one row (subset `full`) whose measures are arm 1's and are not read; its own values are the
# columns K316_COLUMNS: `dg` (key=value pairs separated by ";", a vector's values by "|"), `dg_n` (the number of those
# pairs), `dg_status` (the keys ending in ".status"), `dg_time` (seconds per request) and `dg_mem` (peak MB of the arm), `dg_direct` (K316_LIFECYCLE only: the
# largest absolute difference between the product's numbers and the statistics called directly), and on every row `gen`
# (the generator's realised settings).
#
# New cells and seed indexes (the same in every script; beyond KIT-314's 30 to 42): T025 43, T05 44, T1 45 (the centre
# with factor strength 0.25, 0.5, 1), CR 46 (the centre with the factor scores drawn without the orthogonalisation),
# R6N12 47 (rho 0.6 at 12 per group). BN (37) and BA (38) are KIT-314's indexes: here they are C0's generator with the
# nested and the aliased layout declared, and run arms 1 and 61 only.
#
# Environment: K124_ARMS (the arms to run, arm 1 among them); K316_REDACT=1 (no diagnostic value and no measure leaves the
# run: `dg`, `k`, the measures and the KIT-313 and KIT-314 statistics are blank; statuses, seconds and `gen` stay);
# K316_LIFECYCLE=1 (the direct calls of `dg_direct`); K316_FORCE_FEW=<run> (that run's arm 61 reads the first 15 features);
# K316_FORCE_FAIL=<arm>:<run> (that arm stops with an error that is no designed refusal); K316_DEADLINE=<seconds> (the
# automatic shuffle request's time limit, options(MultiScholaR.ruv_diagnostics_deadline)).
K316_PINS <- list(
    list(commit = "4c4a3c107aa82ffb2a9fdd66a3a520174068d2fb", dir = "docs/qa/workflow-execution/kit/kit-313/sim", files = c(
        k313_common.R = "80f76cadd541fd2954240ad1f7a5d93657bff5e3970fb31018899e59fdc78c38",
        s1_classic.R = "88091b4a2eca1c0d94a13a4a2a942db60d3ac7b1b04bf10a88ae53d93e9fa237",
        s2_limpa.R = "5c9da751afd0a8ad2af3ce97a1593927a8f6bd7205e7ecfca477167ec4400169",
        s3_trx.R = "718a46449fd2a1ea08b17355f86ac63aa60ec4bd3d58f6db0a98b90a0d09da45",
        s4_lipid_metab.R = "5463f8d6e3b525f0fefa726bf3e6254d1a6980c6155281f395cdf847319470ff")),
    # KIT-314 as landed on v0.9-staging (merge 9c44a281, 2026-12-05); the five files are byte-identical to 001e3a5ec's
    list(commit = "9c44a2811c871daba7f01d19420922bdf1acd552", dir = "docs/qa/workflow-execution/kit/kit-314/sim", files = c(
        k314_common.R = "38c9c11884761c977f759759d55327a9c5be369eb78c7848bc1014ba7a809bfb",
        k314_s1.R = "46946d6b4ff3505567550d50a47b8f4dd1d7c5064ff7fa0711a9803881f9f0d0",
        k314_s2.R = "6066b0b2b79bfcef6b75f7e4c2ec10978ebc59fce7da68882d40e413166d9145",
        k314_s3.R = "03bb91e1b38836c9b4cf367197dfd41d369581f0962f1eb2791af102c50c2f15",
        k314_s4.R = "658c92dd19196f74199e196aa06038fbccd5d53fa20a5e43623fab28a42f1ae9")))
K316_CELL_INDEX <- c(T025 = 43L, T05 = 44L, T1 = 45L, CR = 46L, R6N12 = 47L)
K316_RULE_CELLS <- c("BN", "BA")
K316_DECOY_CELLS <- c("C0", "C3", "CR")
K316_ARMS <- 61:65
K316_COLUMNS <- c("dg", "dg_n", "dg_status", "dg_time", "dg_mem", "dg_direct", "gen")
K316_MAX_VECTOR <- 16L
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- the pinned base files ------------------------------------------------------------------------------------------
# Each pinned file is written to one directory: from the work tree when the file is there with the pinned sha256 (after
# the merges), otherwise from its pinned commit (`git show`; the request fetches the branches). A file whose sha256 is not
# the pinned one stops the run.
k316Materialise <- function() {
    target <- Sys.getenv("K316_BASE_DIR", "")
    if (!nzchar(target)) target <- file.path(tempdir(), "k316-base")
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    sha <- function(path) digest::digest(file = path, algo = "sha256")
    for (pin in K316_PINS) for (name in names(pin$files)) {
        out <- file.path(target, name)
        if (file.exists(out) && identical(sha(out), pin$files[[name]])) next
        tree <- file.path(pin$dir, name)
        if (file.exists(tree) && identical(sha(tree), pin$files[[name]])) {
            file.copy(tree, out, overwrite = TRUE)
        } else {
            status <- suppressWarnings(system2("git", c("show", paste0(pin$commit, ":", pin$dir, "/", name)), stdout = out, stderr = FALSE))
            if (!identical(as.integer(status), 0L)) stop(sprintf("k316: cannot read %s at %s (fetch the branch)", name, substr(pin$commit, 1L, 9L)), call. = FALSE)
        }
        if (!identical(sha(out), pin$files[[name]])) stop(sprintf("k316: %s is not the pinned file (sha256 %s)", name, sha(out)), call. = FALSE)
    }
    target
}

# The `edits` list of a KIT-314 run copy, without running it: the file from its line `edit <- function(` to the line before
# its closing call of k314Run.
k316WrapperEdits <- function(path) {
    lines <- readLines(path, warn = FALSE)
    from <- which(startsWith(lines, "edit <- function("))
    to <- which(startsWith(lines, "k314Run("))
    if (length(from) != 1L || length(to) != 1L || to != max(which(nzchar(trimws(lines)))) || from >= to) {
        stop("k316: the KIT-314 run copy does not have the expected shape: ", basename(path), call. = FALSE)
    }
    scope <- new.env(parent = globalenv())
    eval(parse(text = lines[seq(from, to - 1L)], keep.source = FALSE), envir = scope)
    if (!is.list(scope$edits) || !length(scope$edits)) stop("k316: no edits in ", basename(path), call. = FALSE)
    # what else the run copy defines there is called by its patched text (k314_s4.R: k314S4Cells)
    for (name in setdiff(ls(scope), c("edit", "edits"))) assign(name, get(name, envir = scope), envir = globalenv())
    scope$edits
}

# Reads the base script, applies the KIT-314 run copy's edits and then `edits`, parses, and (unless K316_DRYRUN) evaluates
# it in the global environment with this command line. `wrapper` is the KIT-314 run copy's file name (every script has
# one since KIT-314's k314_s4.R), or NULL for a script without one: its run copy then lists every edit itself, the first
# three of a k314 run copy (K314_ARGS, the KIT-313 common file from K314_BASE_DIR, k314OverrideComplete) among them.
k316Run <- function(simulator, base_script, wrapper, edits, command_args) {
    base_dir <- k316Materialise()
    Sys.setenv(K314_BASE_DIR = base_dir)
    source(file.path(base_dir, "k314_common.R"), local = globalenv())
    all_edits <- c(if (!is.null(wrapper)) k316WrapperEdits(file.path(base_dir, wrapper)), edits)
    text <- paste(readLines(file.path(base_dir, base_script), warn = FALSE), collapse = "\n")
    for (edit in all_edits) text <- k314Splice(text, edit$from, edit$to, isTRUE(edit$all))
    parse(text = text, keep.source = FALSE)
    if (nzchar(Sys.getenv("K316_DRYRUN"))) {
        cat(sprintf("k316 dry run %s: %d edits applied to %s, patched text parses (%d characters)\n", simulator, length(all_edits), base_script, nchar(text)))
        return(invisible(TRUE))
    }
    if (length(command_args) < 5L) stop("usage: Rscript k316_<s>.R <out dir> <runs per core cell> <runs per stress cell> <cores> <cells> [first run = 1]")
    deadline <- Sys.getenv("K316_DEADLINE", "")
    if (nzchar(deadline)) options(MultiScholaR.ruv_diagnostics_deadline = as.numeric(deadline))
    dir.create(command_args[[1L]], recursive = TRUE, showWarnings = FALSE)
    assign("K314_ARGS", command_args, envir = globalenv())
    if (length(command_args) >= 6L) Sys.setenv(K124_FIRST_RUN = as.character(command_args[[6L]]))   # as k314Run (KIT-314 audit F2)
    base::eval(parse(text = text, keep.source = FALSE), envir = globalenv())
    invisible(TRUE)
}

# ---- arms and cells --------------------------------------------------------------------------------------------------
# The arms of a cell: `base` are the base script's (or KIT-314's) for it. BN and BA run arms 1 and 61. Arm 62 follows
# arm 7 wherever the cell has it; arm 63 follows arm 8 (the base cells); arm 64 follows arm 31, which this ticket runs on
# H65 only (the base scripts offer it on every cell); arm 65 follows arms 51 and 52 (KIT-314's cells). `labels` TRUE for a script whose arms are character labels; `declared` whether the cell
# is one of KIT-314's declaration cells in this script (a script without them passes FALSE).
k316Arms <- function(cell, base, wanted, labels = FALSE, declared = cell %in% names(K314_SPEC)) {
    own <- if (cell %in% K316_RULE_CELLS) 61L else c(61L, 62L, if (!declared) 63L, if (identical(cell, "H65")) 64L, if (declared) 65L)
    if (cell %in% K316_RULE_CELLS) base <- base[as.integer(base) == 1L]
    if (!identical(cell, "H65")) base <- base[as.character(base) != "31"]
    if (!is.null(wanted)) own <- own[own %in% as.integer(wanted)]
    c(base, if (labels) as.character(own) else own)
}

# A design with KIT-314's decoy layout as the declared batch (each group split in two halves).
k316DecoyDesign <- function(design, group_column = "group") {
    design$batch <- k314DeclaredLabels("decoy", design[[group_column]], NULL, 0L, 0)
    design
}

k316ForceFail <- function(arm, run) {
    forced <- Sys.getenv("K316_FORCE_FAIL", "")
    if (nzchar(forced) && identical(forced, paste0(arm, ":", run))) stop("forced failure (lifecycle)", call. = FALSE)
    invisible(FALSE)
}

# The lifecycle's forced "not computable": that run's arm 61 reads the first 15 features of the matrix.
k316ForcedRows <- function(values, run) {
    forced <- Sys.getenv("K316_FORCE_FEW", "")
    if (nzchar(forced) && identical(forced, as.character(run))) values[seq_len(min(15L, nrow(values))), , drop = FALSE] else values
}

# ---- the values of a product -----------------------------------------------------------------------------------------
# Every atomic leaf of a diagnostics value up to K316_MAX_VECTOR long, named by its path (a data frame by its columns);
# longer vectors and matrices are plot values and are left out.
k316Leaves <- function(x, prefix) {
    out <- list()
    add <- function(key, value) {
        if (is.null(value) || !length(value)) return(invisible(NULL))
        if (is.data.frame(value)) {
            for (column in names(value)) add(paste0(key, ".", column), value[[column]])
        } else if (is.list(value)) {
            names_of <- names(value) %||% as.character(seq_along(value))
            for (i in seq_along(value)) add(paste0(key, ".", names_of[[i]]), value[[i]])
        } else if (!is.matrix(value) && length(value) <= K316_MAX_VECTOR) {
            out[[key]] <<- if (is.factor(value)) as.character(value) else unname(value)
        }
        invisible(NULL)
    }
    add(prefix, x)
    out
}

# The largest absolute difference between the numbers of two sets of leaves; Inf when their keys or their texts differ.
k316Diff <- function(a, b) {
    if (!setequal(names(a), names(b))) return(Inf)
    worst <- 0
    for (key in names(a)) {
        one <- a[[key]]; two <- b[[key]]
        if (length(one) != length(two) || !identical(is.numeric(one), is.numeric(two))) return(Inf)
        if (is.numeric(one)) {
            if (!identical(is.na(one), is.na(two))) return(Inf)
            gap <- abs(one - two)
            gap[is.na(gap) | (is.infinite(one) & one == two)] <- 0
            worst <- max(worst, gap)
        } else if (!identical(as.character(one), as.character(two))) {
            return(Inf)
        }
    }
    worst
}

# One before-stage request of the package per part on `inputs` (the value of ruvDiagnosticsObjectInputs), as the tab
# makes it (automatic: the size limit and the deadline apply). Returns the leaves and the seconds per part.
k316Before <- function(inputs, control_ids, label = "", parts = c("cheap", "shuffle")) {
    leaves <- list(); seconds <- numeric()
    for (part in parts) {
        started <- proc.time()[[3L]]
        product <- buildRuvDiagnosticsProduct("before", part, inputs, control_ids = control_ids)
        seconds[[paste0(label, "before.", part)]] <- proc.time()[[3L]] - started
        for (assay in names(product$assays)) leaves <- c(leaves, k316Leaves(product$assays[[assay]], paste0(label, assay)))
    }
    list(leaves = leaves, seconds = seconds)
}

# The after stage of a run: the cheap part of the after-stage product (D2, D5, D6, D7) and, with `d8`, D8 through
# computeRuvDiagnosticsOfRun. `inputs` holds, per assay, `values` (the matrix that entered RUV), `design` and `run`
# (legacy, terms, test_values, all_features, estimate, supplied, k, ruv_values, kernel).
k316After <- function(inputs, control_ids, label = "", d8 = FALSE) {
    leaves <- list(); seconds <- numeric()
    started <- proc.time()[[3L]]
    product <- buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = control_ids)
    seconds[[paste0(label, "after.cheap")]] <- proc.time()[[3L]] - started
    for (assay in names(product$assays)) leaves <- c(leaves, k316Leaves(product$assays[[assay]], paste0(label, assay)))
    if (d8) {
        started <- proc.time()[[3L]]
        for (assay in names(inputs$assays)) {
            entry <- inputs$assays[[assay]]
            value <- computeRuvDiagnosticsOfRun("shuffle", entry$run, entry$design, inputs$group_column, control_ids, entry$units)
            leaves <- c(leaves, k316Leaves(value, paste0(label, assay)))
        }
        seconds[[paste0(label, "after.d8")]] <- proc.time()[[3L]] - started
    }
    list(leaves = leaves, seconds = seconds)
}

# The run of an arm as the after stage reads it (one assay): the factors in the order of the matrix's samples.
k316RunOf <- function(values, W, k, all_features, supplied = FALSE, kernel = NULL, test_values = values) {
    terms <- if (!is.null(W) && NCOL(W) > 0L) as.matrix(W)[colnames(values), , drop = FALSE]
    list(legacy = FALSE, terms = terms, test_values = test_values, all_features = all_features, estimate = NULL,
        supplied = supplied, k = as.integer(k), ruv_values = values, kernel = kernel)
}

# The columns of an arm's row from the pieces it computed (each a value of k316Before or k316After).
k316Pack <- function(pieces, direct = NULL, peak_mb = NA_real_) {
    leaves <- do.call(c, lapply(pieces, `[[`, "leaves"))
    seconds <- do.call(c, lapply(pieces, `[[`, "seconds"))
    text <- vapply(leaves, function(value) {
        paste(if (is.numeric(value)) formatC(value, digits = 15L, format = "g") else gsub("[;=|\t\r\n\"'#]+", " ", as.character(value)), collapse = "|")
    }, character(1L))
    status <- grepl("[.]status$", names(text))
    join <- function(values) if (length(values)) paste(paste0(names(values), "=", values), collapse = ";") else NA_character_
    list(dg = join(text[!status]), dg_n = sum(!status), dg_status = join(text[status]), dg_time = join(formatC(seconds, digits = 4L, format = "g")),
        dg_mem = formatC(peak_mb, digits = 5L, format = "g"), dg_direct = if (is.null(direct)) NA_character_ else formatC(direct, digits = 6L, format = "g"))
}

# Peak memory of an arm in MB: reset before, read after.
k316PeakReset <- function() invisible(gc(reset = TRUE, full = TRUE))
k316PeakMb <- function() { used <- gc(full = FALSE); sum(used[, ncol(used)]) }

# The before-stage statistics called directly on a matrix already on the diagnostic scale (the lifecycle's comparison):
# D2 and D5 with the design's own declaration, as the product's cheap part computes them.
k316DirectBefore <- function(scaled, design, control_ids, prefix, group_column = "group") {
    group <- trimws(as.character(design[[group_column]]))
    batch <- if ("batch" %in% names(design)) trimws(as.character(design$batch))
    declaration <- omicBatchDeclaration(design, group_column)
    c(k316Leaves(list(d2 = ruvDiagD2(scaled, group, batch, declaration)), prefix),
        k316Leaves(list(d5 = ruvDiagD5(scaled, group, control_ids)), prefix))
}
k316DirectAfter <- function(test_values, design, W, prefix, group_column = "group") {
    group <- trimws(as.character(design[[group_column]]))
    batch <- if ("batch" %in% names(design)) trimws(as.character(design$batch))
    terms <- as.matrix(W)[colnames(test_values), , drop = FALSE]
    c(k316Leaves(list(d6 = ruvDiagD6(terms, group, batch, omicBatchDeclaration(design, group_column))), prefix),
        k316Leaves(list(d7 = ruvDiagD7(test_values, group, terms, noise_shuffled = NA_real_)), prefix))
}
# The largest difference between the product's leaves of the named diagnostics of one assay and a direct call's.
k316Same <- function(leaves, direct, prefix, diagnostics) {
    mine <- Reduce(`|`, lapply(diagnostics, function(d) startsWith(names(leaves), paste0(prefix, ".", d, "."))))
    k316Diff(leaves[mine], direct)
}

# ---- the rows ---------------------------------------------------------------------------------------------------------
# Wraps k313Complete (already wrapped by KIT-314) so that every row carries the k316 columns: an arm's own on its rows
# (entry "k316:<arm>" of the arm statistics), `gen` on every row (entry "k316:gen"). Under K316_REDACT the values are blank.
k316OverrideComplete <- function(measures) {   # `measures`: the script's measure columns, blank under K316_REDACT
    base <- get("k313Complete", envir = globalenv())
    redact <- nzchar(Sys.getenv("K316_REDACT"))
    wrapped <- function(rows, stats = list(), info = list()) {
        if (is.null(rows)) return(rows)
        own <- grep("^k316:", names(stats), value = TRUE)
        extra <- stats[own]
        stats[own] <- NULL
        rows <- base(rows, stats, info)
        for (column in K316_COLUMNS) rows[[column]] <- NA_character_
        for (name in own) {
            if (identical(name, "k316:gen")) {
                rows$gen <- as.character(extra[[name]])
            } else {
                at <- as.character(rows$arm) == sub("^k316:", "", name)
                for (field in intersect(names(extra[[name]]), K316_COLUMNS)) rows[[field]][at] <- as.character(extra[[name]][[field]])
            }
        }
        if (redact) {
            rows$dg <- NA_character_
            for (column in intersect(c("k", measures, setdiff(c(K313_COLUMNS, K314_COLUMNS), c("fingerprint", "decl_class", "decl_levels", "decl_residual_df", "mislabelled", "k_limit"))), names(rows))) {
                rows[[column]] <- NA
            }
            if (!nzchar(Sys.getenv("K316_LIFECYCLE"))) rows$dg_status <- NA_character_
        }
        rows
    }
    assign("k313Complete", wrapped, envir = globalenv())
    invisible(TRUE)
}

# The generator's realised settings of a run as one text: named numbers.
k316Gen <- function(...) {
    values <- list(...)
    paste(paste0(names(values), "=", vapply(values, function(value) formatC(as.numeric(value), digits = 8L, format = "g"), "")), collapse = ";")
}

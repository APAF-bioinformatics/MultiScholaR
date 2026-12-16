# KIT-440 (VAL-1014), build time only: the timing check of the reference BLAS and LAPACK against OpenBLAS, for the build
# step `timing` of packaging/linux/build.sh (dispatch input k440_blas_timing of the distributable workflow). Not package code.
#
# Usage (R of the build prefix, the library installed, one arm selected by the driver):
#   Rscript --vanilla blas-timing.R run <R|O1|O4> <repeat> <tiny|full|forcefail>
#   Rscript --vanilla blas-timing.R lifecycle <log>   (the lifecycle dispatch: every tiny row ok, the forced row a timeout)
#   Rscript --vanilla blas-timing.R verdict <log>     (the counted run: the fixed thresholds of ticket KIT-440, rev 2.1)
# Arms: R = reference BLAS and LAPACK; O1 = OpenBLAS with one thread (the application worker's condition, the comparator that
# decides); O4 = OpenBLAS with its default threads (reported only). The driver selects the libraries (update-alternatives) and
# the three thread variables; this process checks both before timing anything. A process whose libraries or variables are not
# the intended ones stops with a non-zero exit: an instrument defect, never a result.
# Workloads (fixed in the ticket): W1 the RUV diagnostics request of KIT-316 at 17,361 features by 24 samples; W2 the package's
# NIPALS imputation, a seeded 300 x 8,000 matrix with 15 percent missing, 5 components; W3 the package's DA call
# (limma lmFit, contrasts.fit, eBayes, topTable, qvalue) on a seeded 10,000 x 40 matrix; W4 base kernels (reported only).
# Inputs are made with elementwise arithmetic and random draws only, so every arm gets the same bits. Only the workload call
# is timed (after loading, data generation, one untimed tiny call and gc()). A line K440 RESULT <tab> arm, repeat, mode,
# workload, seconds per call, calls, status, note is printed per block; status is ok, timeout or error (a result, never
# dropped). Top-level definitions below use base R only (tests/testthat/test-kit440-blas-timing.R extracts them by name; the
# script itself is never sourced).

# The results of a log: the K440 RESULT lines as a data frame.
k440ReadResults <- function(lines) {
    hit <- grep("^K440 RESULT\t", lines, value = TRUE)
    rows <- strsplit(sub("^K440 RESULT\t", "", hit), "\t", fixed = TRUE)
    field <- function(i) vapply(rows, function(row) if (length(row) >= i) row[[i]] else "", "")
    data.frame(arm = field(1L), repeat_no = as.integer(field(2L)), mode = field(3L), workload = field(4L),
        seconds = as.numeric(field(5L)), calls = as.integer(field(6L)), status = field(7L), note = field(8L),
        stringsAsFactors = FALSE)
}

# The verdict of the counted run (mode "full" rows). PASS: for W1, W2 and W3 the median of R is at most `ratio_limit` times the
# median of O1; W1 on R has a median and every repeat at most `deadline` seconds; no timeout and no error in any arm. FAIL:
# any of these not met by a valid run (a timeout or an error row ends the sequence, so its rows are incomplete: FAIL). INCOMPLETE:
# rows missing with no timeout or error row (an instrument problem, not a result). W4 and the O4 arm are reported only.
k440Verdict <- function(results, ratio_limit = 1.5, deadline = 270, repeats = 3L) {
    results <- results[results$mode == "full", , drop = FALSE]
    arms <- c("R", "O1", "O4")
    workloads <- c("W1", "W2", "W3", "W4_crossprod", "W4_solve", "W4_svd")
    reasons <- character()
    bad <- results[results$status != "ok", , drop = FALSE]
    for (i in seq_len(nrow(bad))) {
        reasons <- c(reasons, sprintf("(iii) arm %s workload %s repeat %d: %s (%s)", bad$arm[[i]], bad$workload[[i]],
            bad$repeat_no[[i]], bad$status[[i]], bad$note[[i]]))
    }
    good <- results[results$status == "ok", , drop = FALSE]
    middle <- function(arm, workload) {
        seconds <- good$seconds[good$arm == arm & good$workload == workload]
        if (length(seconds)) stats::median(seconds) else NA_real_
    }
    counts <- vapply(workloads, function(w) vapply(arms, function(a) sum(good$arm == a & good$workload == w), 0L), integer(length(arms)))
    complete <- all(counts == repeats)
    summary <- data.frame(workload = workloads, R = vapply(workloads, function(w) middle("R", w), 0),
        O1 = vapply(workloads, function(w) middle("O1", w), 0), O4 = vapply(workloads, function(w) middle("O4", w), 0),
        stringsAsFactors = FALSE, row.names = NULL)
    summary$ratio_R_O1 <- summary$R / summary$O1
    summary$ratio_R_O4 <- summary$R / summary$O4
    summary$decides <- summary$workload %in% c("W1", "W2", "W3")
    for (w in c("W1", "W2", "W3")) {
        ratio <- summary$ratio_R_O1[summary$workload == w]
        if (is.finite(ratio) && ratio > ratio_limit) {
            reasons <- c(reasons, sprintf("(i) %s: median R %.2f s is %.3f times median O1 %.2f s (limit %.2f)", w,
                summary$R[summary$workload == w], ratio, summary$O1[summary$workload == w], ratio_limit))
        }
    }
    r_w1 <- good$seconds[good$arm == "R" & good$workload == "W1"]
    if (length(r_w1) && (stats::median(r_w1) > deadline || any(r_w1 > deadline))) {
        reasons <- c(reasons, sprintf("(ii) W1 on R: median %.1f s, longest repeat %.1f s (limit %.0f s)", stats::median(r_w1), max(r_w1), deadline))
    }
    verdict <- if (length(reasons)) "FAIL" else if (!complete) "INCOMPLETE" else "PASS"
    if (verdict == "INCOMPLETE") {
        reasons <- c(reasons, sprintf("rows missing with no timeout or error row: ok repeats per arm and workload %s",
            paste(sprintf("%s/%s=%d", rep(workloads, each = length(arms)), rep(arms, length(workloads)), as.vector(counts)), collapse = " ")))
    }
    list(verdict = verdict, reasons = reasons, summary = summary, r_w1 = r_w1, complete = complete)
}

# The lifecycle dispatch's check (rows of the modes tiny and forcefail): each arm has every workload recorded ok once at tiny
# size, and the forced time limit is recorded as a timeout of W3 on arm R. Returns TRUE or a message.
k440Lifecycle <- function(results) {
    arms <- c("R", "O1", "O4")
    workloads <- c("W1", "W2", "W3", "W4_crossprod", "W4_solve", "W4_svd")
    tiny <- results[results$mode == "tiny", , drop = FALSE]
    for (arm in arms) {
        for (w in workloads) {
            n <- sum(tiny$arm == arm & tiny$workload == w & tiny$status == "ok")
            if (n != 1L) return(sprintf("arm %s workload %s: %d ok rows at tiny size, wanted 1", arm, w, n))
        }
    }
    if (any(tiny$status != "ok")) return("a tiny row is not ok")
    forced <- results[results$mode == "forcefail", , drop = FALSE]
    if (nrow(forced) != 1L || forced$workload[[1L]] != "W3" || forced$status[[1L]] != "timeout") {
        return(sprintf("the forced time limit was recorded as %s", if (nrow(forced)) paste(forced$workload, forced$status, collapse = ",") else "nothing"))
    }
    TRUE
}

arguments <- commandArgs(trailingOnly = TRUE)
if (!length(arguments) || !arguments[[1L]] %in% c("run", "lifecycle", "verdict")) {
    stop("usage: Rscript --vanilla blas-timing.R run <R|O1|O4> <repeat> <tiny|full|forcefail> | lifecycle <log> | verdict <log>")
}
command <- arguments[[1L]]

if (command == "lifecycle") {
    results <- k440ReadResults(readLines(arguments[[2L]], warn = FALSE))
    outcome <- k440Lifecycle(results)
    if (isTRUE(outcome)) {
        cat(sprintf("K440 LIFECYCLE passed: %d rows; every workload ran to completion on every arm and the forced time limit was recorded as a timeout\n", nrow(results)))
        quit(save = "no", status = 0L)
    }
    cat(sprintf("K440 LIFECYCLE FAILED (an instrument defect, no result): %s\n", outcome))
    quit(save = "no", status = 1L)
}

if (command == "verdict") {
    results <- k440ReadResults(readLines(arguments[[2L]], warn = FALSE))
    outcome <- k440Verdict(results)
    shown <- outcome$summary
    cat("| workload | R median s | O1 median s | O4 median s | R / O1 | R / O4 | decides |\n| --- | --- | --- | --- | --- | --- | --- |\n")
    for (i in seq_len(nrow(shown))) {
        cat(sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %.3f | %s |\n", shown$workload[[i]], shown$R[[i]], shown$O1[[i]], shown$O4[[i]],
            shown$ratio_R_O1[[i]], shown$ratio_R_O4[[i]], if (shown$decides[[i]]) "yes" else "reported"))
    }
    cat(sprintf("W1 on R, every repeat (s): %s; the KIT-316 reference-BLAS runner value was 212 s (CP-T, run 47525383089)\n",
        paste(sprintf("%.1f", outcome$r_w1), collapse = ", ")))
    for (reason in outcome$reasons) cat(sprintf("K440 REASON %s\n", reason))
    cat(sprintf("K440 VERDICT %s%s\n", outcome$verdict, switch(outcome$verdict,
        PASS = ": every threshold met by a valid run",
        FAIL = " (a valid unfavourable result, not an instrument failure: report the figures, no fallback)",
        INCOMPLETE = " (rows missing without a timeout or error row: an instrument problem, no result)")))
    quit(save = "no", status = switch(outcome$verdict, PASS = 0L, FAIL = 1L, 2L))
}

# ------------------------------------------------------------------------------------------------ command run
arm <- arguments[[2L]]
repeat_no <- as.integer(arguments[[3L]])
mode <- arguments[[4L]]
stopifnot(arm %in% c("R", "O1", "O4"), !is.na(repeat_no), mode %in% c("tiny", "full", "forcefail"))
instrument <- function(...) {
    cat("K440 INSTRUMENT FAILURE (no result): ", paste0(...), "\n", sep = "")
    quit(save = "no", status = 3L)
}

# Before anything is timed: the libraries and the thread variables are the arm's.
invisible(solve(matrix(c(2, 1, 1, 3), 2))) # loads the LAPACK module
blas <- normalizePath(extSoftVersion()[["BLAS"]], mustWork = FALSE)
lapack <- normalizePath(La_library(), mustWork = FALSE)
mapped <- unique(sub("^\\S+ +\\S+ +\\S+ +\\S+ +\\S+ +", "", grep(" /.*\\.so[.0-9]*$", readLines("/proc/self/maps"), value = TRUE)))
openblas_in_use <- any(grepl("openblas", c(blas, lapack), ignore.case = TRUE))
openblas_mapped <- any(grepl("openblas", mapped, ignore.case = TRUE))
threads <- Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"), unset = NA_character_)
cpu <- tryCatch(sub("^[^:]*:[ \t]*", "", grep("^model name", readLines("/proc/cpuinfo", warn = FALSE), value = TRUE)[[1L]]), error = function(e) "unknown")
cat(sprintf("K440 LIBS arm=%s repeat=%d mode=%s BLAS=%s LAPACK=%s openblas_mapped=%s threads=%s cpu=%s cores=%d\n", arm, repeat_no, mode,
    blas, lapack, openblas_mapped, paste(names(threads), ifelse(is.na(threads), "unset", threads), sep = "=", collapse = ","), cpu,
    parallel::detectCores()))
if (arm == "R" && (openblas_in_use || openblas_mapped)) instrument("arm R, but OpenBLAS is in use or mapped")
if (arm != "R" && !(openblas_in_use && openblas_mapped)) instrument("arm ", arm, ", but OpenBLAS is not the library in use")
if (arm == "O4" && !all(is.na(threads))) instrument("arm O4 must run with the three thread variables unset")
if (arm != "O4" && !all(threads %in% "1")) instrument("arm ", arm, " must run with the three thread variables 1")

for (package in c("MultiScholaR", "sva", "limma", "digest", "logger")) {
    if (!requireNamespace(package, quietly = TRUE)) instrument("the package ", package, " does not load")
}
logger::log_threshold(logger::FATAL)
internal <- function(name) get(name, envir = asNamespace("MultiScholaR"))
`%||%` <- function(a, b) if (is.null(a)) b else a

# Inputs. W1 is the generator of docs/qa/workflow-execution/kit/kit-316/sim/k316_timing.R with the projection of the factor
# written as elementwise arithmetic (the design is balanced), so that no BLAS call enters the data.
generateW1 <- function(features, samples) {
    set.seed(20261205L + features + samples)
    n <- samples
    m <- features
    group <- rep(c("A", "B"), each = n / 2L)
    batch <- rep(rep(c("d1", "d2"), each = n / 4L), 2L)
    scale1 <- function(v) {
        v <- v - mean(v)
        v / stats::sd(v)
    }
    draw <- stats::rnorm(n)
    factor_scores <- scale1(draw - stats::ave(draw, group) - stats::ave(draw, batch) + mean(draw))
    variance <- 4 * 0.25^2 / stats::rchisq(m, 4)
    tau <- sqrt(3 * 4 * 0.25^2 / stats::qchisq(0.5, 4))
    effect <- numeric(m)
    effect[sample.int(m, round(0.2 * m))] <- 1
    values <- matrix(stats::rnorm(m, 22, 2), m, n) + outer(effect, as.numeric(group == "B")) + outer(stats::rnorm(m, 0, tau), factor_scores) +
        outer(stats::rnorm(m, 0, tau), scale1(batch == "d2")) + matrix(stats::rnorm(m * n), m, n) * sqrt(variance)
    dimnames(values) <- list(sprintf("f%05d", seq_len(m)), sprintf("run_%03d", seq_len(n)))
    design <- data.frame(Run = colnames(values), group = group, batch = batch, stringsAsFactors = FALSE)
    list(inputs = list(scale = "log2_median", group_column = "group",
        assays = list(proteins = list(values = values, design = design, units = NULL, offset = 0))),
        controls = sample(rownames(values)[effect == 0], 50L))
}
generateW2 <- function(samples, features) {
    set.seed(440201L)
    x <- matrix(stats::rnorm(samples * features, sd = 0.5), samples, features)
    for (k in 1:5) x <- x + outer(stats::rnorm(samples), stats::rnorm(features))
    x[sample.int(samples * features, round(0.15 * samples * features))] <- NA_real_
    if (any(colSums(!is.na(x)) == 0L) || any(rowSums(!is.na(x)) == 0L)) instrument("W2 input has an empty row or column")
    x
}
generateW3 <- function(features, samples) {
    set.seed(440301L)
    group <- rep(c("A", "B"), each = samples / 2L)
    effect <- numeric(features)
    effect[sample.int(features, round(0.1 * features))] <- 1
    values <- matrix(stats::rnorm(features * samples, 20, 2), features, samples) + outer(effect, as.numeric(group == "B"))
    dimnames(values) <- list(sprintf("f%05d", seq_len(features)), sprintf("run_%03d", seq_len(samples)))
    list(values = values, design = data.frame(Run = colnames(values), group = group, stringsAsFactors = FALSE))
}
generateSquare <- function(size, shift = 0) {
    set.seed(440401L + size)
    x <- matrix(stats::rnorm(size * size), size)
    diag(x) <- diag(x) + shift
    x
}

# Each workload: a function of the size that makes the inputs and returns the call to time, and a check of the call's value
# (NULL when fine, else the message of an error result).
workloads <- list(
    W1 = list(prepare = function(size) {
        d <- generateW1(size[[1L]], size[[2L]])
        function() internal("buildRuvDiagnosticsProduct")("before", "shuffle", d$inputs, control_ids = d$controls, requested = TRUE)
    }, check = function(value) {
        entries <- value$assays$proteins[c("d3", "d3_batch", "d4")]
        status <- vapply(entries, function(x) as.character(x$status %||% "absent"), "")
        if (all(status == "ok")) NULL else paste("statuses", paste(status, collapse = ","))
    }, limit = 540, seconds = 0, calls = 1L),
    W2 = list(prepare = function(size) {
        x <- generateW2(size[[1L]], size[[2L]])
        function() internal("imputeNipalsMatrix")(x, ncomp = 5L)
    }, check = function(value) if (is.matrix(value) && !anyNA(value)) NULL else "the imputed matrix still has missing values",
    limit = 300, seconds = 0, calls = 1L),
    W3 = list(prepare = function(size) {
        d <- generateW3(size[[1L]], size[[2L]])
        function() MultiScholaR::runTestsContrastsMetabDA(data = d$values, contrast_strings = "groupB-groupA", design_matrix = d$design,
            formula_string = "~ 0 + group", sample_id_col = "Run", treat_lfc_cutoff = NA)
    }, check = function(value) if (is.list(value) && length(value$results) == 1L && nrow(value$results[[1L]]) > 0L) NULL else "no DA table",
    limit = 120, seconds = 10, calls = 1L),
    W4_crossprod = list(prepare = function(size) {
        x <- generateSquare(size[[1L]])
        function() crossprod(x)
    }, check = function(value) NULL, limit = 120, seconds = 10, calls = 2L),
    W4_solve = list(prepare = function(size) {
        x <- generateSquare(size[[2L]], shift = 50)
        function() solve(x)
    }, check = function(value) NULL, limit = 120, seconds = 10, calls = 2L),
    W4_svd = list(prepare = function(size) {
        x <- generateSquare(size[[3L]])
        function() svd(x)
    }, check = function(value) NULL, limit = 120, seconds = 10, calls = 2L))
sizes <- list(
    full = list(W1 = c(17361L, 24L), W2 = c(300L, 8000L), W3 = c(10000L, 40L), W4 = c(2000L, 1500L, 1000L)),
    tiny = list(W1 = c(1000L, 12L), W2 = c(60L, 400L), W3 = c(500L, 12L), W4 = c(200L, 150L, 100L)))
sizeOf <- function(workload, which) sizes[[which]][[sub("_.*$", "", workload)]]

# One block, timed: the call (repeated until `seconds` have passed and at least `calls` were made) under the time limit.
# A timeout or an error inside the call is a recorded result.
timeBlock <- function(workload, call, check, limit, seconds, calls) {
    invisible(gc(full = TRUE))
    made <- 0L
    started <- proc.time()[["elapsed"]]
    value <- tryCatch({
        setTimeLimit(elapsed = limit, transient = TRUE)
        repeat {
            result <- call()
            made <- made + 1L
            if (made >= calls && proc.time()[["elapsed"]] - started >= seconds) break
        }
        result
    }, error = function(e) e)
    elapsed <- proc.time()[["elapsed"]] - started
    setTimeLimit(elapsed = Inf, transient = FALSE)
    if (inherits(value, "error")) {
        status <- if (grepl("time limit", conditionMessage(value), fixed = TRUE)) "timeout" else "error"
        note <- conditionMessage(value)
    } else {
        problem <- check(value)
        status <- if (is.null(problem)) "ok" else "error"
        note <- if (is.null(problem)) {
            if (workload == "W2") paste0("sha256:", digest::digest(value, algo = "sha256")) else ""
        } else problem
    }
    cat(sprintf("K440 RESULT\t%s\t%d\t%s\t%s\t%.3f\t%d\t%s\t%s\n", arm, repeat_no, mode, workload,
        elapsed / max(made, 1L), made, status, gsub("[\t\r\n]+", " ", substr(note, 1L, 300L))))
    flush(stdout())
    invisible(status)
}

run <- if (mode == "forcefail") "W3" else names(workloads)
for (workload in run) {
    spec <- workloads[[workload]]
    # an untimed tiny call of the same workload, then the inputs of the timed size (outside the timed region)
    invisible(spec$prepare(sizeOf(workload, "tiny"))())
    call <- spec$prepare(sizeOf(workload, if (mode == "full") "full" else "tiny"))
    timeBlock(workload, call, spec$check, if (mode == "forcefail") 0.001 else spec$limit,
        if (mode == "tiny") 0 else spec$seconds, if (mode == "tiny") 1L else spec$calls)
}
cat(sprintf("K440 DONE arm=%s repeat=%d mode=%s\n", arm, repeat_no, mode))

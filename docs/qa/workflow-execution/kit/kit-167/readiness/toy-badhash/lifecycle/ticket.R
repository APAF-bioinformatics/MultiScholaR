# KIT-167 readiness toy ticket (VAL-1063 (ii), K167P-03): a route "none" data set with one permitted
# and one not-permitted input (the sentinel), arms of kind custom and kernel, and induced failures
# that need no workflow route. Synthetic: no real data.

UNITS <- sprintf("u%02d", 1:12)
KEYS <- sprintf("k%02d", 1:20)
ERROR_UNIT <- "u02"
OVER_LIMIT_UNIT <- "u05"
KILL_UNIT <- "u08"

prepareInputs <- function(data_dir, work_dir) {
    files <- list(open = msrval::valInputPath("open"), private = msrval::valInputPath("private"))
    out <- lapply(UNITS, function(u) list(files = files, contrasts = c("B-A" = "B-A")))
    list(units = stats::setNames(out, UNITS),
         features = data.frame(assay = "all", feature_id = KEYS, stringsAsFactors = FALSE))
}

# Planted truth: 5 changed and 15 unchanged features.
buildTruth <- function(data_dir) {
    list(primary = data.frame(key = KEYS, class = rep(c("changed", "null"), c(5, 15)),
                              expected = rep(c(1, 0), c(5, 15)), truth_status = "scored",
                              stringsAsFactors = FALSE))
}

featureKey <- function(feature_id, arm) {
    data.frame(key = feature_id, status = "ok", reason = NA_character_, stringsAsFactors = FALSE)
}

# A deterministic table of a unit (no random numbers, so a cell's table is the same alone, third
# in a chunk or beside busy chunks).
toyRows <- function(unit, shift = 0) {
    i <- match(unit, UNITS)
    truth <- rep(c(1, 0), c(5, 15))
    j <- seq_along(KEYS)
    data.frame(feature_id = KEYS, assay = "all", contrast = "B-A",
               log2fc = truth + shift + 0.01 * i * (j %% 3),
               p = ifelse(truth > 0, 0.001, 0.2 + 0.03 * (j %% 20)),
               s_own = ifelse(truth > 0, 0.01, 0.6), call_statistic = "none",
               called_own = truth > 0, mean_expression = 20, stringsAsFactors = FALSE)
}

# Keep the process busy for `seconds` (a deterministic result, only the clock is used).
toySpin <- function(seconds) {
    t0 <- Sys.time()
    while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < seconds) {
        sqrt(abs(sin(seq_len(2000))))
    }
    invisible(NULL)
}

# The not-permitted input's text through four channels: cat, message, system2 and a write to
# descriptor 2 of a child process (A7).
toyEmitSentinel <- function(inputs) {
    s <- readLines(inputs$files$private, warn = FALSE)[[1L]]
    cat(s, "\n")
    message(s)
    system2("echo", shQuote(s))
    system2("sh", c("-c", shQuote(paste("echo", shQuote(s), ">&2"))))
    invisible(NULL)
}

refArm <- function(unit, inputs) {
    toyEmitSentinel(inputs)
    toySpin(1)
    toyRows(unit)
}

# Identical to refArm: the identity gate passes.
kernArm <- function(unit, inputs) {
    toyEmitSentinel(inputs)
    toySpin(1)
    toyRows(unit)
}

# Deliberately different (1e-6 beyond the gate's 1e-12): every cell of this kernel is refused.
kernBadArm <- function(unit, inputs) toyRows(unit, shift = 1e-6)

# Induced failures (custom kind: no identity gate): an erroring cell, a cell over the 1-minute
# limit, a cell that kills its chunk's process.
faultyArm <- function(unit, inputs) {
    if (identical(unit, ERROR_UNIT)) stop("toy erroring cell")
    if (identical(unit, OVER_LIMIT_UNIT)) {
        toySpin(1e6)
    }
    if (identical(unit, KILL_UNIT)) tools::pskill(Sys.getpid(), tools::SIGKILL)
    toySpin(0.5)
    toyRows(unit, shift = 0.02)
}

# Shared fixtures of the KIT-167 validation tests (run by `val-tests.R --ticket <kit-167 folder>`).
# val-tests.R sets VAL_HARNESS_DIR to the harness folder, two levels below the kit folder.

k167Dir <- function() {
    harness <- Sys.getenv("VAL_HARNESS_DIR")
    normalizePath(file.path(harness, "..", "..", "kit-167"), mustWork = FALSE)
}

# Source one of the ticket's scripts into its own environment (the script names its functions
# k167*). A missing script is an error, so a test on a base without the scripts fails.
k167Source <- function(file) {
    path <- file.path(k167Dir(), file)
    if (!file.exists(path)) stop(sprintf("%s does not exist", path), call. = FALSE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
}

AA20 <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1L]]

# A synthetic reference of `n` random proteins (lengths 20 to 400, so some are under 30
# residues), one identical pair and one contained protein (the group members).
toyReference <- function(n = 600L, seed = 11L) {
    set.seed(seed)
    len <- sample(c(20:29, 100:400), n, replace = TRUE, prob = c(rep(0.002, 10), rep(0.998 / 301, 301)))
    len[1:2] <- 150L
    seqs <- vapply(len, function(l) paste(sample(AA20, l, replace = TRUE), collapse = ""), "")
    seqs[[2L]] <- seqs[[1L]]
    big <- which(len >= 200L)[[1L]]
    seqs[[big + 1L]] <- substr(seqs[[big]], 2L, nchar(seqs[[big]]) - 3L)
    data.frame(accession = sprintf("P%05d", seq_len(n)), sequence = seqs, stringsAsFactors = FALSE)
}

hamming <- function(a, b) sum(strsplit(a, "")[[1L]] != strsplit(b, "")[[1L]])

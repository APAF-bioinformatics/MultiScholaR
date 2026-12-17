# KIT-443 P2 driver: the pure check and refusal helpers (no package, no data), sourced by p2-driver.R and exercised on their own by
# p2-refusal-check.R (each helper is shown to refuse or fail on a bad input, and to pass on a good one).

P2_BATCH_LABELS <- paste0("day", 1:6)
P2_KEYS <- list(
    rna = c(paste0("RPMI_", 1:6), paste0("Sera_", c(1, 2, 3, 5, 6))),
    metab = c(paste0("RPMI_", 1:6), paste0("Sera_", 1:6)))
P2_MEDIA <- c(`Pooled sera` = "Sera", RPMI = "RPMI")
P2_DEFAULTS <- list(mode = "fixture", omics = "rna,metab", batch = "day", negative_control = FALSE, expected_df_rna = "4",
    design_table = NA_character_, is_list = NA_character_, type_rna = "transcriptomics-hiseq", type_gc = "metabolomics-gcms",
    type_lc = "metabolomics-lcms", strain = "BPH2900")
# the keys that real mode holds at their defaults (the frozen design)
P2_REAL_LOCKED <- c("batch", "negative_control", "expected_df_rna", "type_rna", "type_gc", "type_lc", "strain")

# the command line: a flag that is not in P2_DEFAULTS is refused (a typo must not leave a default in place silently)
p2_parse_flags <- function(flags, defaults = P2_DEFAULTS) {
    opt <- defaults
    i <- 1L
    while (i <= length(flags)) {
        flag <- flags[[i]]
        key <- gsub("-", "_", sub("^--", "", flag))
        if (!grepl("^--", flag) || !key %in% names(defaults)) stop("unknown flag ", flag, call. = FALSE)
        if (identical(key, "negative_control")) { opt[[key]] <- TRUE; i <- i + 1L; next }
        if (i == length(flags)) stop("the flag ", flag, " has no value", call. = FALSE)
        opt[[key]] <- flags[[i + 1L]]
        i <- i + 2L
    }
    if (!opt$mode %in% c("fixture", "real")) stop("--mode must be fixture or real", call. = FALSE)
    if (!opt$batch %in% c("day", "numeric")) stop("--batch must be day or numeric", call. = FALSE)
    opt
}
# real mode: the frozen design only (no numeric batch, no negative control, df 4, the three types and the strain as frozen)
p2_real_lock <- function(opt, defaults = P2_DEFAULTS) {
    if (!identical(opt$mode, "real")) return(invisible(TRUE))
    for (key in P2_REAL_LOCKED) {
        if (!identical(opt[[key]], defaults[[key]])) stop("real mode refuses --", gsub("_", "-", key), " other than its frozen value (", defaults[[key]], ")", call. = FALSE)
    }
    invisible(TRUE)
}
# a pinned input file: it must exist and hash to the pin
p2_pinned_file <- function(path, sha256, what) {
    if (is.na(path) || !file.exists(path)) stop(what, " is missing: ", path, call. = FALSE)
    got <- digest::digest(file = path, algo = "sha256")
    if (!identical(got, sha256)) stop(what, " sha256 ", got, " differs from the pin ", sha256, call. = FALSE)
    invisible(got)
}
p2_medium_of <- function(x) {
    out <- unname(P2_MEDIA[x])
    if (anyNA(out)) stop("unknown growth_media: ", paste(unique(x[is.na(out)]), collapse = " | "), call. = FALSE)
    out
}
# replicate numbers: whole numbers 1 to 6, none missing
p2_replicates <- function(replicate) {
    n <- suppressWarnings(as.integer(replicate))
    bad <- is.na(n) | n < 1L | n > 6L | as.character(n) != trimws(as.character(replicate))
    if (any(bad)) stop("missing or out-of-range replicate number(s): ", paste(unique(replicate[bad]), collapse = " | "), call. = FALSE)
    n
}
p2_keyset <- function(keys, expected) {
    ok <- length(keys) == length(expected) && !anyDuplicated(keys) && setequal(keys, expected)
    list(ok = ok, detail = sprintf("%d keys: %s (expected %d)", length(keys), paste(keys, collapse = ","), length(expected)))
}
p2_batch_labels <- function(labels, n) {
    ok <- length(labels) == n && !anyNA(labels) && all(labels %in% P2_BATCH_LABELS)
    list(ok = ok, detail = sprintf("%d runs: %s", length(labels), paste(sort(unique(labels)), collapse = ",")))
}
# K443D-18: the RNA features that joined the GFF gene table have a map_status; none at all means the count-table ids do not match the
# GFF locus tags (an instrument defect). The floor is an instrument floor, not a result: below it the join is treated as broken.
P2_GENE_JOIN_FLOOR <- 0.5
p2_gene_join <- function(map_status, floor = P2_GENE_JOIN_FLOOR) {
    n <- length(map_status)
    matched <- sum(!is.na(map_status))
    share <- if (n) matched / n else 0
    counts <- table(map_status, useNA = "ifany")
    list(ok = n > 0L && matched > 0L && share >= floor,
        detail = sprintf("%d of %d features have a map_status (%.3f; floor %.2f); table(useNA): %s", matched, n, share, floor,
            paste(names(counts), counts, sep = "=", collapse = " ")))
}
p2_norm <- function(x) gsub("\\s+", "", paste(unlist(x), collapse = ""))
# the manifest's differential_analysis block (KIT-436): current, the stated formula, one comparison, Sera minus RPMI
p2_da_block <- function(block, formula) {
    if (is.null(block)) return(list(ok = FALSE, detail = "the manifest holds no differential_analysis block"))
    status <- block$status %||% "<none>"
    f <- block$model$formula %||% NA_character_
    comps <- block$comparisons
    expr <- if (length(comps) == 1L) gsub("group|\\s", "", as.character(comps[[1L]]$expression %||% comps[[1L]]$name %||% "")) else NA_character_
    ok <- identical(status, "current") && identical(p2_norm(f), p2_norm(formula)) && length(comps) == 1L && identical(expr, "Sera-RPMI")
    list(ok = ok, detail = sprintf("status %s; formula %s; %d comparison(s); expression %s", status, paste(f, collapse = " "), length(comps), expr))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

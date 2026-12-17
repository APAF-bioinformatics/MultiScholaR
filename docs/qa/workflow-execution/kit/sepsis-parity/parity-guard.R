# Sepsis parity (post hoc, descriptive): the output guard (plan 8.3). Aggregates only.
#   one writer (pg_write), a fixed column list, a fixed vocabulary for every non-numeric cell, an identifier scan against the
#   in-memory identifier sets, a minimum feature count, and a re-read after writing. Base R plus digest (hash of the output).
# Needs parity-handler.R (ph_stop) sourced first.

PG_COLUMNS <- c("omic", "source", "row_id", "measure_id", "group_id", "n", "k", "estimate", "interval_low", "interval_high", "label", "hash_value")
PG_NUMERIC <- c("n", "k", "estimate", "interval_low", "interval_high")
PG_MIN_FEATURES <- 3L

PG_SIDES <- c("ours", "theirs")
PG_HASH_NAMES <- c("workbook", "sd7", "sd9", "sd10", "geo_counts", "geo_gff", "maf_gc", "maf_lc", "design", "go", "mapping",
    "p3_da", "da_proteins", "da_rna", "da_gc", "da_lc", "script_parity", "script_handler", "script_guard", "script_measures", "script_rows", "script_selftest",
    "script_declaration", "script_runner", "script_p2gate", "script_dryrun", "p3_record", "plan")
PG_HASH_MEASURES <- paste0("hash_", PG_HASH_NAMES)

# measures that summarise no feature count (n may be missing); every other measure needs n of at least 3
PG_NOFEAT <- c(PG_HASH_MEASURES, "omic_status", "design_label", "earlier_look", "suppressed_rows", "app_formula_ok", "app_residual_df",
    "app_contrast_ok", "app_status_current", "app_hash_ok", "orient_status", "o_e_status", "regen_equal", "adj1_method", "sig_status",
    "crit_status", "family_theirs", "g_verdict_ours", "g_verdict_theirs", "g_reason", "match_flag", "samples_n", "samples_theirs", "fc_dropped")

PG_MEASURES <- c(PG_NOFEAT,
    "spearman_rho", "shift_median", "shift_mad_abs", "slope", "sign_all_share", "sign_both_share",
    paste0("calls_up_", PG_SIDES), paste0("calls_down_", PG_SIDES),
    "cell_both_same", "cell_both_opposite", "cell_ours_only", "cell_theirs_only", "cell_neither",
    "recovery_theirs_by_ours", "chance_theirs_by_ours", "recovery_ours_by_theirs", "chance_ours_by_theirs", "jaccard",
    "family_ours", "app_adj_calls", "theirs_given_calls",
    "cat_value", "cat_chance", paste0("tied_share_", PG_SIDES),
    "match_exact_n", "match_second_n", "match_excluded_ours", "match_excluded_theirs", "match_share_theirs", "match_share_ours",
    "orient_n", "orient_share", "orient_slope",
    "adj1_share_bh", "adj1_share_bonferroni", "adj1_missing_n", "adj1_missing_p_also", "adj2_within_n", "adj2_spearman", "adj3_equal_n",
    "sig_recomputed", "sig_given", "crit_n",
    paste0("g_in_group_", PG_SIDES), paste0("g_quantified_", PG_SIDES), paste0("g_up_", PG_SIDES), paste0("g_down_", PG_SIDES),
    paste0("g_sig_", PG_SIDES))

PG_LABELS <- c("high", "moderate", "low", "no_band", "flagged", "ok",
    "pass", "fail", "stop", "not_run", "recorded", "reversed", "scale", "few", "suppressed", "not_known",
    "agree", "disagree", "mixed", "not_testable", "none", "view_stopped", "few_members",
    "bh", "bonferroni", "neither",
    "exact", "second_key", "same_direction_over_union",
    "D-PROT", "D-RNA", "D-METAB", "L-PROT", "L-RNA", "L-METAB",
    paste0("E0", 1:9), "E99")

PG_VOCAB <- list(
    omic = c("proteins", "rna", "metabolomics", "metabolomics_gc", "metabolomics_lc", "run"),
    source = c("workbook", "sd9", "sd7", "sd10", "app", "public", "regen", "selftest"),
    row_id = c("E", "W-i", "W-ii", "S-i", "S-ii", "R-i", "R-ii", "M-i", "M-ii",
        "I-self", "I-hash", "I-app", "I-adj-1", "I-adj-2", "I-adj-3", "I-sig", "I-crit", "I-match", "I-n", "I-regen",
        "O-a", "O-b", "O-c", "O-d", "O-e", "NAMED"),
    measure_id = PG_MEASURES,
    group_id = c("a", "b", "c", "d"),
    label = PG_LABELS)

# ---- identifier sets (in memory, this session only) ----------------------------------------------------------------------
pg_env <- new.env()
pg_env$universe <- character()
pg_env$selftest_passed <- FALSE
pg_env$last_problems <- character()

PG_PATTERNS <- c(
    wp = "WP_[0-9]{3,}",
    locus = "EW029_RS[0-9]+",
    hmdb = "HMDB[0-9]+",
    metab = "METAB_",
    run = "(^|[^0-9A-Za-z])S-[0-9]{5}([^0-9]|$)",
    biosample = "(^|[^A-Za-z])(Sera|RPMI)_[0-9]+",
    uniprot = "(^|[^A-Za-z0-9_])([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})([^A-Za-z0-9_]|$)")

pg_vocab_words <- function() tolower(unique(c(unlist(PG_VOCAB), PG_COLUMNS)))

#' Register identifiers (locus tags, WP_ accessions, gene symbols, molecule names, HMDB ids, sample ids) of both sides. A word that is
#' in the fixed vocabulary is not registered: such a word can only appear where the vocabulary allows it.
pg_register <- function(x) {
    x <- tolower(trimws(as.character(x)))
    x <- unique(x[!is.na(x) & nchar(x) >= 2L])
    x <- setdiff(x, pg_vocab_words())
    pg_env$universe <- unique(c(pg_env$universe, x))
    invisible(length(x))
}
pg_reset_universe <- function() { pg_env$universe <- character(); invisible(NULL) }

#' TRUE for each cell that matches an identifier pattern or equals (case ignored) a registered identifier.
pg_scan <- function(x) {
    x <- as.character(x)
    bad <- rep(FALSE, length(x))
    for (p in PG_PATTERNS) bad <- bad | (!is.na(x) & grepl(p, x))
    bad | (!is.na(x) & tolower(trimws(x)) %in% pg_env$universe)
}

pg_text_na <- function(v) { v <- as.character(v); v[v %in% c("", "NA")] <- NA_character_; v }

#' Problems of a table as short fixed category words (never a value). character(0) means the table may be written.
pg_check <- function(df) {
    if (!is.data.frame(df)) return("not_a_table")
    if (!identical(names(df), PG_COLUMNS)) return("columns")
    if (!nrow(df)) return("empty")
    problems <- character()
    num <- list()
    for (cn in PG_NUMERIC) {
        v <- df[[cn]]
        if (is.factor(v)) v <- as.character(v)
        if (is.character(v)) v <- suppressWarnings(as.numeric(pg_text_na(v)))
        if (is.logical(v) && all(is.na(v))) v <- as.numeric(v)
        if (!is.numeric(v)) { problems <- c(problems, paste0("numeric:", cn)); next }
        v[is.nan(v)] <- NA_real_
        if (any(is.infinite(v))) problems <- c(problems, paste0("nonfinite:", cn))
        txt <- pg_text_na(df[[cn]])
        if (is.character(df[[cn]]) && any(!is.na(txt) & is.na(v))) problems <- c(problems, paste0("numeric:", cn))
        num[[cn]] <- v
    }
    txt <- lapply(df[c("omic", "source", "row_id", "measure_id", "group_id", "label", "hash_value")], pg_text_na)
    for (cn in c("omic", "source", "row_id", "measure_id")) {
        if (anyNA(txt[[cn]])) problems <- c(problems, paste0("missing:", cn))
        if (any(!is.na(txt[[cn]]) & !txt[[cn]] %in% PG_VOCAB[[cn]])) problems <- c(problems, paste0("vocab:", cn))
    }
    for (cn in c("group_id", "label")) {
        if (any(!is.na(txt[[cn]]) & !txt[[cn]] %in% PG_VOCAB[[cn]])) problems <- c(problems, paste0("vocab:", cn))
    }
    # hash_value: a 64-character hex string, only on a hash measure
    hv <- txt$hash_value; is_hash <- !is.na(txt$measure_id) & txt$measure_id %in% PG_HASH_MEASURES
    if (any(!is.na(hv) & !grepl("^[0-9a-f]{64}$", hv))) problems <- c(problems, "hash_form")
    if (any(!is.na(hv) & !is_hash)) problems <- c(problems, "hash_on_other_measure")
    if (any(is_hash & is.na(hv))) problems <- c(problems, "hash_missing")
    # identifier scan over every text column except the hash
    for (cn in c("omic", "source", "row_id", "measure_id", "group_id", "label")) {
        if (any(pg_scan(txt[[cn]]))) problems <- c(problems, "scan")
    }
    # minimum number of features: n, when given, is at least 3; n may be missing only for a measure that summarises no feature count
    n <- num$n
    if (!is.null(n)) {
        if (any(!is.na(n) & n < PG_MIN_FEATURES)) problems <- c(problems, "min_features")
        if (any(is.na(n) & !(!is.na(txt$measure_id) & txt$measure_id %in% PG_NOFEAT))) problems <- c(problems, "min_features")
    }
    # a group row never carries a per-feature count below the minimum either
    if (any(!is.na(txt$group_id) & !is.na(txt$measure_id) & !txt$measure_id %in% c("g_verdict_ours", "g_verdict_theirs", "g_reason") & is.na(n))) problems <- c(problems, "min_features")
    unique(problems)
}

#' The text form of a table, every cell a string (a missing cell is "NA"); what is written and what is compared after the re-read.
pg_format <- function(df) {
    out <- lapply(names(df), function(cn) {
        v <- df[[cn]]
        if (cn %in% PG_NUMERIC) {
            v <- as.numeric(v)
            vapply(v, function(z) if (is.na(z)) "NA" else format(z, digits = 15, scientific = FALSE, trim = TRUE), "")
        } else {
            v <- as.character(v); v[is.na(v) | v == ""] <- "NA"; v
        }
    })
    out <- as.data.frame(out, stringsAsFactors = FALSE)
    names(out) <- names(df)
    out
}

pg_sha256 <- function(path) digest::digest(file = path, algo = "sha256")

#' Read the file back as text and apply the same checks; compare with what was meant to be written.
pg_reread <- function(path, formatted) {
    back <- tryCatch(utils::read.delim(path, header = TRUE, sep = "\t", quote = "", colClasses = "character", na.strings = character(),
        check.names = FALSE, stringsAsFactors = FALSE, comment.char = ""), error = function(e) NULL)
    if (is.null(back)) return("unreadable")
    problems <- character()
    if (!identical(names(back), names(formatted)) || nrow(back) != nrow(formatted)) return("reread_shape")
    if (!identical(as.matrix(back), as.matrix(formatted))) problems <- c(problems, "reread_differs")
    c(problems, pg_check(back))
}

#' The only writer of a data file. Refuses unless the self-test passed in this process, the table passes the checks, and the file
#' passes them again after it was written; a failed re-read deletes the file. Returns the sha256 of the file.
pg_write <- function(df, path) {
    if (!isTRUE(pg_env$selftest_passed)) ph_stop("E01")
    problems <- pg_check(df)
    if (length(problems)) { pg_env$last_problems <- problems; ph_stop("E02") }
    formatted <- pg_format(df)
    utils::write.table(formatted, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    after <- pg_reread(path, formatted)
    if (length(after)) { pg_env$last_problems <- after; unlink(path); ph_stop("E07") }
    invisible(pg_sha256(path))
}

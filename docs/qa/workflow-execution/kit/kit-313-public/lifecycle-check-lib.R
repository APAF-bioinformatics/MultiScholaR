# KIT-313 5.1 one-unit public lifecycle: the reading checks of the request, written once (coordinator, 2026-12-05).
# Inputs: the counted script's output folder (`<out>/<unit>/records/<run>/record.json`, `scorer-pins.tsv`), the score job's output
# folder (`metrics.tsv`, `scorer-pins.tsv`) and the 0.9.1 counted reference (`reference-091/`). Counts, hashes and verdicts only.

K313_LC_SHARES <- c(first_pass_nulls_s075 = 0.75, first_pass_nulls_s050 = 0.50, first_pass_nulls_s025 = 0.25, first_pass_nulls_s010 = 0.10)
K313_LC_OPTIONS <- c(names(K313_LC_SHARES), "first_pass_nulls_legacy", "none")

k313LcRunName <- function(unit, option) gsub("[^A-Za-z0-9_.-]", "_", paste0(unit, "@", option))

#' The expected number of controls of a share on `n` tested genes: the package's own transcriptomics rounding.
k313LcKeep <- function(n, share) utils::getFromNamespace("ruvFirstPassKeepCount", "MultiScholaR")(as.integer(n), share, 0L, "complement")

k313LcRecord <- function(count_dir, unit, option) {
    p <- file.path(count_dir, unit, "records", k313LcRunName(unit, option), "record.json")
    if (file.exists(p)) jsonlite::read_json(p, simplifyVector = FALSE)
}

k313LcIsNa <- function(x) is.null(x) || !length(x) || all(is.na(unlist(x)) | unlist(x) %in% c("NA", ""))

#' Rows of `tables` (a list of lists, as the record holds it) for one table name: the number of rows.
k313LcTableRows <- function(rec, table) {
    for (t in rec$tables) if (identical(t$table, table)) return(as.integer(t$rows))
    NA_integer_
}

#' Exact equality of the legacy cell's metrics with the reference's first-pass rows, per metric (the time `seconds` is a measurement
#' of the runner, not a result, and is left out). Returns one row per metric key: `equal`, the two values and statuses.
k313LcMetricsEqual <- function(new_metrics, ref_metrics, new_run, ref_run) {
    read <- function(x) if (is.data.frame(x)) x else utils::read.delim(x, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE)
    n <- read(new_metrics); r <- read(ref_metrics)
    n <- n[n$run == new_run & n$measure != "seconds", , drop = FALSE]
    r <- r[r$run == ref_run & r$measure != "seconds", , drop = FALSE]
    key <- function(d) paste(d$level, d$variant, d$design, d$measure, d$assay, d$contrast, d$detail, sep = "\r")
    keys <- union(key(r), key(n))
    out <- do.call(rbind, lapply(keys, function(k) {
        i <- which(key(n) == k); j <- which(key(r) == k)
        data.frame(key = gsub("\r", "|", k), n_new = length(i), n_ref = length(j),
                   equal = length(i) == 1L && length(j) == 1L && identical(n$value[[i]], r$value[[j]]) && identical(n$status[[i]], r$status[[j]]),
                   value_new = if (length(i) == 1L) n$value[[i]] else NA_character_, value_ref = if (length(j) == 1L) r$value[[j]] else NA_character_,
                   stringsAsFactors = FALSE)
    }))
    if (is.null(out)) out <- data.frame(key = character(), n_new = integer(), n_ref = integer(), equal = logical(), value_new = character(), value_ref = character())
    out
}

#' The lifecycle checks. `keep_fn(n, share)` gives the expected control count (default: the package's). Returns a table with
#' `check`, `item`, `verdict` (PASS or FAIL) and `detail`, plus the per-metric tables of the legacy and the `none` comparisons as attributes `metrics` and `metrics_none`.
k313LifecycleCheck <- function(count_dir, score_dir, reference_dir, unit = "qbatch-R_ILM_L1_B1", keep_fn = k313LcKeep) {
    rows <- list()
    add <- function(check, item, pass, detail = "") rows[[length(rows) + 1L]] <<- data.frame(check = check, item = item,
        verdict = if (isTRUE(pass)) "PASS" else "FAIL", detail = detail, stringsAsFactors = FALSE)
    recs <- stats::setNames(lapply(K313_LC_OPTIONS, function(o) k313LcRecord(count_dir, unit, o)), K313_LC_OPTIONS)
    for (o in K313_LC_OPTIONS) add("cell_present", o, !is.null(recs[[o]]))
    # (a) the recorded control count equals the share's expected count on the tested genes (rows of matrix_pre_ruv.tsv)
    for (o in names(K313_LC_SHARES)) {
        rec <- recs[[o]]; if (is.null(rec)) next
        got <- suppressWarnings(as.integer(unlist(rec$ruv_record$k_trx$ruv_control_count)[1L]))
        n <- k313LcTableRows(rec, "matrix_pre_ruv.tsv")
        want <- if (is.na(n)) NA_integer_ else keep_fn(n, K313_LC_SHARES[[o]])
        add("control_count_equals_expected", o, !is.na(got) && !is.na(want) && got == want, sprintf("share=%s tested=%s recorded=%s expected=%s", K313_LC_SHARES[[o]], n, got, want))
    }
    # (b) the check fields are present in the four share cells (and the sidecar); the earlier rule records none
    for (o in names(K313_LC_SHARES)) {
        rec <- recs[[o]]; if (is.null(rec)) next
        ck <- rec$ruv_record$k_trx$ruv_check
        # the joint-check statistic must be there (a cell that estimated no factor has none), and k is reported (audit P-07)
        add("check_fields_present", o, !is.null(ck) && !k313LcIsNa(ck$ruv_design_correlation_outcome) && !k313LcIsNa(ck$ruv_design_correlation) &&
                identical(ck$ruv_first_pass_control_share, format(K313_LC_SHARES[[o]])),
            sprintf("outcome=%s statistic=%s share=%s k=%s applied=%s", paste(unlist(ck$ruv_design_correlation_outcome), collapse = ","),
                    paste(unlist(ck$ruv_design_correlation), collapse = ","), paste(unlist(ck$ruv_first_pass_control_share), collapse = ","),
                    paste(unlist(rec$ruv_record$k_trx$k), collapse = ","), paste(unlist(rec$ruv_record$k_trx$ruv_applied), collapse = ",")))
        sc <- file.path(count_dir, unit, "records", k313LcRunName(unit, o), "ruv-check.json")
        add("sidecar_present", o, file.exists(sc) && file.size(sc) <= 2048L)
    }
    if (!is.null(recs$first_pass_nulls_legacy)) add("check_fields_absent_earlier_rule", "first_pass_nulls_legacy", is.null(recs$first_pass_nulls_legacy$ruv_record$k_trx$ruv_check))
    # (c) no refusal in any cell
    for (o in K313_LC_OPTIONS) {
        rec <- recs[[o]]; if (is.null(rec)) next
        add("no_refusal", o, identical(rec$outcome, "completed") && k313LcIsNa(rec$refusal_class), sprintf("outcome=%s refusal_class=%s", rec$outcome, paste(unlist(rec$refusal_class), collapse = ",")))
    }
    # (d) the legacy cell's metrics equal the counted unit's first-pass rows exactly, per metric
    ref_m <- file.path(reference_dir, sprintf("metrics-%s.tsv", unit))
    new_m <- file.path(score_dir, "metrics.tsv")
    metrics <- NULL
    if (file.exists(new_m) && file.exists(ref_m)) {
        metrics <- k313LcMetricsEqual(new_m, ref_m, k313LcRunName(unit, "first_pass_nulls_legacy"), k313LcRunName(unit, "first_pass_nulls"))
        add("legacy_metrics_exact", "all", nrow(metrics) > 0L && all(metrics$equal), sprintf("metrics=%d equal=%d different=%d", nrow(metrics), sum(metrics$equal), sum(!metrics$equal)))
        none <- k313LcMetricsEqual(new_m, ref_m, k313LcRunName(unit, "none"), k313LcRunName(unit, "none"))
        add("none_metrics_exact", "none", nrow(none) > 0L && all(none$equal), sprintf("metrics=%d equal=%d different=%d; the reused reference cell (5.1 item 6)", nrow(none), sum(none$equal), sum(!none$equal)))
        attr(metrics, "none") <- none
    } else add("legacy_metrics_exact", "all", FALSE, "the score job's metrics.tsv or the reference is absent")
    # (e) the pre-RUV state of every cell equals the counted unit's (5.1 item 6 (i))
    ref_s <- file.path(reference_dir, sprintf("records-summary-%s.tsv", unit))
    if (file.exists(ref_s)) {
        rs <- utils::read.delim(ref_s, colClasses = "character", na.strings = character(), quote = "")
        want <- rs[rs$option == "first_pass_nulls", , drop = FALSE]
        for (o in K313_LC_OPTIONS) {
            rec <- recs[[o]]; if (is.null(rec) || nrow(want) != 1L) next
            add("pre_ruv_equals_counted", o, identical(unlist(rec$matrix_pre_ruv_sha256)[1L], want$matrix_pre_sha256) && identical(unlist(rec$pre_ruv$sha256)[1L], want$pre_sha256),
                sprintf("matrix_pre=%s pre=%s", substr(unlist(rec$matrix_pre_ruv_sha256)[1L], 1L, 12L), substr(unlist(rec$pre_ruv$sha256)[1L], 1L, 12L)))
        }
    } else add("pre_ruv_equals_counted", "all", FALSE, "the reference records summary is absent")
    # (f) the scorer files equal the pins in both scripts
    for (d in c(count_dir, score_dir)) {
        p <- file.path(d, "scorer-pins.tsv")
        add("scorer_pins_ok", basename(d), file.exists(p) && all(utils::read.delim(p, colClasses = "character")$status == "ok"))
    }
    # (g) the reference copies are the files whose hashes are recorded
    src <- file.path(reference_dir, "reference-sources.tsv")
    if (file.exists(src)) {
        s <- utils::read.delim(src, colClasses = "character", quote = "")
        for (i in seq_len(nrow(s))) {
            h <- tryCatch(digest::digest(file = file.path(reference_dir, s$file[[i]]), algo = "sha256"), error = function(e) NA_character_)
            add("reference_hash", s$file[[i]], identical(h, s$copy_sha256[[i]]), sprintf("copy=%s source_file_sha256=%s", h, s$source_sha256[[i]]))
        }
    } else add("reference_hash", "all", FALSE, "reference-sources.tsv absent")
    out <- do.call(rbind, rows)
    attr(out, "metrics") <- metrics
    attr(out, "metrics_none") <- attr(metrics, "none")
    out
}

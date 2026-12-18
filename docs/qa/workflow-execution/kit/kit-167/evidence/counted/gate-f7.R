# KIT-167 B6: gate F7 (section 11, 6.5 "The per-seed rule without a harness change"). Read-only: the
# lifecycle's metrics.tsv must hold a per-unit row of E8a, E8c and E8b for the lifecycle seed's unit,
# each with its call and event counts in `status`. Exit non-zero names the missing row: an
# instrumentation fault that stops the ticket for the owner, not a result.
#
#   Rscript gate-f7.R <metrics.tsv> <lifecycle unit>

K167_F7_FIELDS <- list(e8a = c("calls", "wrong", "events"), e8c = c("n", "right"), e8b = c("n", "called"))

#' @return list(pass, missing, rows): `missing` names each metric without a row or without its counts
k167F7 <- function(path, lifecycle_unit, metrics = names(K167_F7_FIELDS)) {
    m <- if (file.exists(path)) {
        utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "",
                          stringsAsFactors = FALSE)
    } else {
        NULL
    }
    missing <- character()
    for (id in metrics) {
        r <- if (is.null(m)) NULL else m[m$metric == id & m$unit == lifecycle_unit, , drop = FALSE]
        ok <- !is.null(r) && nrow(r) >= 1L && any(vapply(r$status, function(s) {
            parts <- strsplit(strsplit(s, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
            got <- vapply(parts, function(p) if (length(p) == 2L && grepl("^[0-9]+$", p[[2L]])) p[[1L]] else NA_character_, "")
            all(K167_F7_FIELDS[[id]] %in% got)
        }, logical(1)))
        if (!ok) missing <- c(missing, id)
    }
    list(pass = length(missing) == 0L, missing = missing)
}

# ---- E8a, E8c, E8b decided here (VAL-1097; section 6.5) ----
# The exact Clopper-Pearson interval over the pooled per-seed key counts, scope `within_run`, computed with
# the harness's valInterval so the interval code is shared. The harness's metric pipeline computes the
# interval only over per-unit 0/1 values, so the key-pooled interval is a ticket-side step. Rules as frozen:
# E8a upper limit < 0.005 and no seed above 0.01; E8c lower limit > 0.95 and no seed's recall below 0.90;
# E8b upper limit <= 0.05 and no seed above 0.10. Both parts must hold for the claim (per-seed rule).
K167_E8_RULE <- list(
    e8a = list(x = "wrong", n = "calls", side = "upper", margin = 0.005, seed_limit = 0.01),
    e8c = list(x = "right", n = "n", side = "lower", margin = 0.95, seed_limit = 0.90),
    e8b = list(x = "called", n = "n", side = "upper", margin = 0.05, seed_limit = 0.10))

k167E8ParseStatus <- function(status) {
    parts <- strsplit(strsplit(status, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
    stats::setNames(vapply(parts, function(p) as.numeric(p[[2L]]), 1), vapply(parts, `[`, "", 1L))
}

#' @param status the per-seed `status` strings of one metric (`calls=..;wrong=..;events=..`, `n=..;right=..`,
#'   `n=..;called=..`); seeds without calls (n = 0) are left out
#' @return list(metric, x, n, estimate, ci_low, ci_high, method, scope, interval_pass, per_seed (rate per seed),
#'   per_seed_ok, pass)
k167E8Interval <- function(status, metric = c("e8a", "e8c", "e8b"), conf = 0.95, units = NULL) {
    metric <- match.arg(metric)
    rule <- K167_E8_RULE[[metric]]
    counts <- lapply(status, k167E8ParseStatus)
    x <- vapply(counts, function(v) v[[rule$x]], 1)
    n <- vapply(counts, function(v) v[[rule$n]], 1)
    keep <- n > 0
    x <- x[keep]
    n <- n[keep]
    seed_unit <- if (is.null(units)) rep(NA_character_, length(x)) else units[keep]
    ci <- msrval::valInterval(as.integer(sum(x)), "clopper_pearson", conf = conf, n = as.integer(sum(n)),
                              scope = "within_run")
    rate <- x / n
    # D2 (K167M-09): the harness classifier is called on the interval, oriented so that "better" means the
    # rule's side of the margin (margin 0, fixed = the criterion). Its answer is kept beside the decision;
    # a refusal (no coverage regime for this method at this n) is kept as its message, never read as a pass.
    classify <- tryCatch(msrval::valClassify(ci, margin = 0, higher_is_better = rule$side == "lower",
                                             fixed = rule$margin, feature_interval_decides = TRUE),
                         error = function(e) conditionMessage(e))
    interval_pass <- if (rule$side == "upper") {
        if (metric == "e8a") ci$ci_high < rule$margin else ci$ci_high <= rule$margin
    } else {
        ci$ci_low > rule$margin
    }
    per_seed_ok <- if (rule$side == "upper") all(rate <= rule$seed_limit) else all(rate >= rule$seed_limit)
    list(metric = metric, x = as.integer(sum(x)), n = as.integer(sum(n)), estimate = ci$estimate,
         ci_low = ci$ci_low, ci_high = ci$ci_high, method = ci$method, scope = ci$scope,
         interval_pass = interval_pass, per_seed = data.frame(unit = seed_unit, x = x, n = n, rate = rate, stringsAsFactors = FALSE), per_seed_ok = per_seed_ok, classify = classify,
         pass = interval_pass && per_seed_ok)
}

#' E8a, E8c and E8b for the per-seed rows of `metrics.tsv` whose unit is in `units` (counted seeds). `units` is
#' the unit ids or the path of the counted units table (column `unit`; seed 0 is not in it, K167M-10).
k167E8Decide <- function(path, units) {
    if (length(units) == 1L && grepl("\\.tsv$", units) && file.exists(units)) {
        units <- utils::read.delim(units, colClasses = "character", quote = "")$unit
    }
    m <- utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "",
                           stringsAsFactors = FALSE)
    if (anyDuplicated(units) || length(units) == 0L) stop("k167E8Decide: the counted units are empty or repeated")
    stats::setNames(lapply(names(K167_E8_RULE), function(id) {
        rows <- m[m$metric == id & m$unit %in% units, , drop = FALSE]
        # K167C-03: fail closed. Exactly one well-formed row per counted unit and metric; anything else is no result.
        n_rows <- table(factor(rows$unit, levels = units))
        if (any(n_rows != 1L)) {
            stop(sprintf("k167E8Decide: %s has %d units without a row and %d with repeated rows; no result", id,
                         sum(n_rows == 0L), sum(n_rows > 1L)), call. = FALSE)
        }
        rule <- K167_E8_RULE[[id]]
        ok <- vapply(rows$status, function(s) {
            parts <- strsplit(strsplit(s, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
            got <- vapply(parts, function(p) if (length(p) == 2L && grepl("^[0-9]+$", p[[2L]])) p[[1L]] else NA_character_, "")
            all(c(rule$x, rule$n) %in% got)
        }, logical(1))
        if (!all(ok)) stop(sprintf("k167E8Decide: %s has %d rows without its counts; no result", id, sum(!ok)), call. = FALSE)
        k167E8Interval(rows$status, id, units = rows$unit)
    }), names(K167_E8_RULE))
}

#' K167S-11: the lines the counted results note carries beside the E8 verdicts. The decision is the exact key-level
#' limit computed here; the harness's own run-level row (`paired_t` over the per-unit rates, in comparisons.tsv and
#' results.md) is informational and never the E8 interval.
#' @param decided the value of `k167E8Decide`
k167E8Note <- function(decided, reference = NULL) {
    side <- function(id) K167_E8_RULE[[id]]$side
    c(vapply(names(decided), function(id) {
        d <- decided[[id]]
        sprintf("%s%s: exact Clopper-Pearson limit over %d pooled keys (gate-f7.R k167E8Interval, scope within_run): %s limit %.6f against %s; per-seed rule %s; claim %s",
                if (is.null(reference)) "" else paste0(reference, " "), toupper(id), d$n, side(id), if (side(id) == "upper") d$ci_high else d$ci_low,
                format(K167_E8_RULE[[id]]$margin), if (d$per_seed_ok) "holds" else "fails", if (d$pass) "holds" else "fails")
    }, ""),
      "The harness's comparisons.tsv and results.md carry a run-level paired_t row over the per-unit rates for each of these metrics: it is informational, it is not the E8 interval, and it decides nothing.")
}

#' 6.5 (ii) and (iii): each seed's observed rate and counts beside each metric's verdict, and the frozen sentence
#' "per-seed rule failed: no claim" whenever a seed is beyond its limit (the class in comparisons.tsv is the harness's)
#' @param decided one reference's value of `k167E8Decide`
k167E8PerSeedLines <- function(decided, reference) {
    unlist(lapply(names(decided), function(id) {
        d <- decided[[id]]
        rule <- K167_E8_RULE[[id]]
        seeds <- sprintf("%s: %s %d/%d = %.6f", reference, d$per_seed$unit, as.integer(d$per_seed$x), as.integer(d$per_seed$n),
                         d$per_seed$rate)
        verdict <- if (!d$per_seed_ok) "per-seed rule failed: no claim" else if (d$pass) "claim holds" else "interval limit not met: no claim"
        c(sprintf("%s %s per-seed rate limit %s:", reference, toupper(id), format(rule$seed_limit)),
          paste0("  ", seeds), sprintf("%s %s: %s", reference, toupper(id), verdict))
    }), use.names = FALSE)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) >= 2L) {
    a <- commandArgs(trailingOnly = TRUE)
    r <- k167F7(a[[1L]], a[[2L]])
    if (r$pass) {
        cat("F7 pass: E8a, E8c and E8b rows with counts for unit", a[[2L]], "\n")
    } else {
        cat("F7 FAIL: missing", paste(r$missing, collapse = ", "), "for unit", a[[2L]], "\n")
    }
    quit(status = if (r$pass) 0L else 1L)
}

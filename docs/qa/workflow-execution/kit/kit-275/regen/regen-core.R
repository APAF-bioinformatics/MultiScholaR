# KIT-275 revision 2.2 (R3, VAL-406): the pure functions of the regeneration: the pair of two journeys over the features tested in both (S), the sums the
# readings B, B' and pi need, the identity gate, and the three readings' cells. Base R and stats only (no package, no simulation): sourced by regen-k275.R (the
# runner), score-regen.R (the scorer) and the self-test. Evidence code under docs/qa: no package code. The functions marked COPY are byte-for-byte copies of
# score-k275.R (r2.1, SHA-256 ee99cbb40e5c621d); e0-r3.py checks that they are identical to the lines of that file, so that the readings' intervals, levels and
# labels are r2.1's own. Nothing here changes what a journey computes.

# ---- COPY of score-k275.R's constants and helpers (R3.4: levels, margins, labels, bootstrap streams, as r2.1 declared them) -----------------------------
M_RHO <- 0.95
M_MATCH <- 0.03
TOL <- 1e-12
DESIGNS <- c("D3", "D4", "D6")
PER <- c(D3 = 3, D4 = 4, D6 = 6)
CIDX <- c(D3 = 1L, D4 = 2L, D6 = 3L)
TIER_T <- c(D = 1L, K = 2L, F = 3L, S = 4L, V = 5L, M = 6L, T = 7L, E = 8L)  # the bootstrap stream t of each tier (5.3); ID has none (E8 only); G1 uses 10 (R-4)
BOOT_B <- as.integer(Sys.getenv("K275_BOOT_B", "10000"))
le <- function(a, b) is.finite(a) && is.finite(b) && a <= b + TOL
gt <- function(a, b) is.finite(a) && is.finite(b) && a > b + TOL
ge <- function(a, b) is.finite(a) && is.finite(b) && a >= b - TOL
lt <- function(a, b) is.finite(a) && is.finite(b) && a < b - TOL
num <- function(x) suppressWarnings(as.numeric(x))
covered <- function(n_valid, R) n_valid >= 0.90 * R
labelB <- function(lo, hi, n, R) if (!covered(n, R)) "not determined (coverage)" else if (lt(hi, M_RHO)) "understated" else if (ge(lo, M_RHO)) "not understated" else "not determined"
labelBp <- function(lo, hi, n, R, derived, est) if (!covered(n, R)) "not determined (coverage)" else if (ge(lo, derived - M_MATCH) && le(hi, derived + M_MATCH)) "as derived" else
    sprintf("differs from derived (%s)", format(round(est, 4)))
labelPi <- function(lo, hi, n = NA, R = NA) if (is.finite(R) && R > 0 && !covered(n, R)) "not determined (coverage)" else if (gt(lo, 0.5)) "imprint retained" else if (lt(hi, 0.5)) "imprint removed" else "not determined"
bootIndex <- function(design, tier, R) {
    set.seed(277000000 + 100 * CIDX[[design]] + TIER_T[[tier]], kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    matrix(sample.int(R, R * BOOT_B, replace = TRUE), nrow = R)
}
idx_cache <- list()
indexOf <- function(design, tier, R) {
    key <- paste(design, tier, R)
    if (is.null(idx_cache[[key]])) idx_cache[[key]] <<- bootIndex(design, tier, R)
    idx_cache[[key]]
}
quant <- function(x, p) stats::quantile(x[is.finite(x)], probs = p, type = 7, names = FALSE)
ratioStat <- function(numerator, denominator, idx, alpha, transform = identity) {
    ok <- is.finite(numerator) & is.finite(denominator)
    n0 <- ifelse(ok, numerator, 0)
    d0 <- ifelse(ok, denominator, 0)
    est <- sum(n0) / sum(d0)
    boot <- colSums(matrix(n0[idx], nrow(idx))) / colSums(matrix(d0[idx], nrow(idx)))
    jack <- vapply(which(ok), function(i) (sum(n0) - n0[[i]]) / (sum(d0) - d0[[i]]), numeric(1L))
    se <- if (length(jack) > 1L) sqrt((length(jack) - 1) / length(jack) * sum((jack - mean(jack))^2)) else NA_real_
    z <- stats::qnorm(1 - alpha)
    list(est = transform(est), lo = transform(quant(boot, alpha)), hi = transform(quant(boot, 1 - alpha)), jk_lo = transform(est - z * se),
        jk_hi = transform(est + z * se), n = sum(ok))
}
# ---- end of the COPY ------------------------------------------------------------------------------------------------------------------------------

#' R3.4 (undefined jackknife limit): the same statistic as ratioStat (est, lo, hi, n are identical), with the jackknife limits returned beside their inner values
#' (before the transform); a limit whose inner value is negative under sqrt is `NA` (printed as undefined), never `NaN` and never a label's basis.
ratioStatR3 <- function(numerator, denominator, idx, alpha, transform = identity) {
    st <- suppressWarnings(ratioStat(numerator, denominator, idx, alpha, transform))
    ok <- is.finite(numerator) & is.finite(denominator)
    n0 <- ifelse(ok, numerator, 0)
    d0 <- ifelse(ok, denominator, 0)
    est <- sum(n0) / sum(d0)
    jack <- vapply(which(ok), function(i) (sum(n0) - n0[[i]]) / (sum(d0) - d0[[i]]), numeric(1L))
    se <- if (length(jack) > 1L) sqrt((length(jack) - 1) / length(jack) * sum((jack - mean(jack))^2)) else NA_real_
    z <- stats::qnorm(1 - alpha)
    inner_lo <- est - z * se
    inner_hi <- est + z * se
    undefined <- function(inner) identical(transform, sqrt) && is.finite(inner) && inner < 0
    st$jk_lo <- if (undefined(inner_lo)) NA_real_ else transform(inner_lo)
    st$jk_hi <- if (undefined(inner_hi)) NA_real_ else transform(inner_hi)
    st$inner_lo <- inner_lo
    st$inner_hi <- inner_hi
    st$jk_undefined <- undefined(inner_lo) || undefined(inner_hi)
    st
}

# ---- the pair (R3.2) --------------------------------------------------------------------------------------------------------------------------------
featIndex <- function(feature) as.integer(sub("^F", "", feature))
#' The signature of a set of features as the journeys' rows write it (daNumbers): "<count>_<sum of the numbers>_<sum of their squares>".
setSig <- function(features) {
    i <- featIndex(features)
    sprintf("%d_%.0f_%.0f", length(i), sum(i), sum(i^2))
}
#' The sums a journey alone gives (the tie-in of the gate, Q3-2): tested count and signature over the finite raw p, the moderated SE sum over finite nonzero t (all
#' features, daNumbers' rule), the unmoderated sum over the finite per-feature variances. `tbl`: feature, logFC, t, p; `v`: the per-feature unmoderated variances.
journeyTotals <- function(tbl, v) {
    tested <- tbl$feature[is.finite(tbl$p)]
    se <- abs(tbl$logFC / tbl$t)
    use_se <- is.finite(se) & is.finite(tbl$t) & tbl$t != 0
    list(n_tested = length(tested), sig = setSig(tested), se2 = sum(se[use_se]^2), n_se = sum(use_se), unmod = sum(v, na.rm = TRUE), n_unmod = sum(is.finite(v)))
}
PAIR_FIELDS <- c("valid", "reason", "status_p", "status_q", "nT_P", "nT_Q", "nS", "nSse", "nSu", "sigT_P", "sigT_Q", "sigS", "N_P", "N_Q", "U_P", "U_Q", "dot", "x2_S", "x2_250", "dlogfc_mean")
#' The pair row of two journeys of one data set. P: the V1a-side journey, Q: its VD twin; each a list(table, v, status): `table` (feature, logFC, t, p; the Y assay's 250
#' "F" features), `v` (the per-feature unmoderated variances, named by feature), `status` (the journey's row status). `x`: the anomaly's share per feature
#' (planted_delta / n; named over Y's 250 features). S = the features with a finite raw p in both; every sum runs over S (restricted, for N and U, to the features
#' where the statistic exists in both). A pair is valid when both journeys are `ok` with a table and S is non-empty (R3.2, O3: no other floor).
formPair <- function(P, Q, x) {
    row <- stats::setNames(rep(list(NA), length(PAIR_FIELDS)), PAIR_FIELDS)
    row$valid <- FALSE
    row$status_p <- as.character(P$status)
    row$status_q <- as.character(Q$status)
    row$x2_250 <- sum(x^2)
    if (is.null(P$table) || is.null(Q$table)) { row$reason <- "no_DA_table"; return(row) }
    tp <- P$table
    tq <- Q$table
    Tp <- tp$feature[is.finite(tp$p)]
    Tq <- tq$feature[is.finite(tq$p)]
    S <- intersect(Tp, Tq)
    S <- S[order(featIndex(S))]
    row$nT_P <- length(Tp)
    row$nT_Q <- length(Tq)
    row$nS <- length(S)
    row$sigT_P <- setSig(Tp)
    row$sigT_Q <- setSig(Tq)
    row$sigS <- setSig(S)
    if (!identical(row$status_p, "ok") || !identical(row$status_q, "ok")) { row$reason <- "journey_not_ok"; return(row) }
    if (!length(S)) { row$reason <- "S_empty"; return(row) }
    ip <- match(S, tp$feature)
    iq <- match(S, tq$feature)
    if (!all(is.finite(tp$logFC[ip])) || !all(is.finite(tq$logFC[iq]))) { row$reason <- "nonfinite_logFC_in_S"; return(row) }
    se_p <- abs(tp$logFC[ip] / tp$t[ip])
    se_q <- abs(tq$logFC[iq] / tq$t[iq])
    use <- is.finite(se_p) & is.finite(se_q) & is.finite(tp$t[ip]) & is.finite(tq$t[iq]) & tp$t[ip] != 0 & tq$t[iq] != 0
    row$nSse <- sum(use)
    row$N_P <- sum(se_p[use]^2)
    row$N_Q <- sum(se_q[use]^2)
    vp <- P$v[S]
    vq <- Q$v[S]
    useu <- is.finite(vp) & is.finite(vq)
    row$nSu <- sum(useu)
    row$U_P <- sum(vp[useu])
    row$U_Q <- sum(vq[useu])
    d <- tp$logFC[ip] - tq$logFC[iq]
    row$dot <- sum(x[S] * d)
    row$x2_S <- sum(x[S]^2)
    row$dlogfc_mean <- mean(d)
    row$valid <- TRUE
    row$reason <- "valid"
    row
}

# ---- the identity gate (R3.3) -------------------------------------------------------------------------------------------------------------------------
GATE_SKIP <- c("seconds", "warnings")
ROW_KEY <- c("tier", "design", "r", "version", "arm")
#' Compare regenerated journey rows with r2.1's committed rows. Both: data frames read as TEXT with the same columns. Every column except `seconds` and `warnings`
#' must be equal as written; a regenerated row with no committed row, or a committed row (of the given keys) with none regenerated, is "missing". Returns one row per
#' key: status ("equal", "differs", "missing"), the differing columns, and the two `warnings` values (printed, not gated).
gateCompare <- function(new, old, skip = GATE_SKIP) {
    key <- function(x) do.call(paste, c(lapply(ROW_KEY, function(k) as.character(x[[k]])), sep = "|"))
    kn <- key(new)
    ko <- key(old)
    keys <- unique(c(kn, ko))
    cols <- setdiff(intersect(names(new), names(old)), skip)
    cols_only <- c(setdiff(names(new), names(old)), setdiff(names(old), names(new)))
    out <- lapply(keys, function(k) {
        i <- match(k, kn)
        j <- match(k, ko)
        if (is.na(i) || is.na(j)) return(data.frame(key = k, status = "missing", differing = if (is.na(i)) "no regenerated row" else "no committed row", warn_new = NA_character_, warn_old = NA_character_, stringsAsFactors = FALSE))
        diff <- cols[!vapply(cols, function(cn) identical(as.character(new[[cn]][[i]]), as.character(old[[cn]][[j]])), logical(1L))]
        diff <- c(diff, cols_only)
        data.frame(key = k, status = if (length(diff)) "differs" else "equal", differing = paste(diff, collapse = ","), warn_new = as.character(new[["warnings"]][[i]]),
            warn_old = as.character(old[["warnings"]][[j]]), stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}
gatePasses <- function(g) nrow(g) > 0L && all(g$status == "equal")

# ---- the three readings' cells (R3.4) -------------------------------------------------------------------------------------------------------------------
PAIR_NUMERIC <- c("N_P", "N_Q", "U_P", "U_Q", "dot", "x2_S", "x2_250")
#' The vector of one pair-column over data sets 1..R (NA where the pair is missing or not valid). `pairs`: the pair rows read as text, with `r` already the data set
#' index (r minus 2000); `valid` the text "TRUE".
pairVec <- function(pairs, tier, design, pair, column, R) {
    x <- rep(NA_real_, R)
    s <- pairs[pairs$tier == tier & pairs$design == design & pairs$pair == pair & pairs$valid == "TRUE", , drop = FALSE]
    r <- as.integer(s$r)
    keep <- is.finite(r) & r >= 1L & r <= R
    x[r[keep]] <- num(s[[column]][keep])
    x
}
cellRow <- function(id, tier, design, pair, estimand, st, R, level, sided, label = NA_character_, note = "") {
    data.frame(id = id, tier = tier, design = design, pair = pair, estimand = estimand, n_valid = st$n, R = R, estimate = st$est, lo = st$lo, hi = st$hi, level = level,
        sided = sided, label = label, jk_lo = st$jk_lo, jk_hi = st$jk_hi, jk_inner_lo = st$inner_lo, jk_inner_hi = st$inner_hi, jk_undefined = st$jk_undefined, note = note,
        stringsAsFactors = FALSE)
}
#' B, B' and pi (and the reported rho cells) from the pair rows. Returns NULL (no cell at all) unless `gate_ok` is TRUE. Data set resampling by r2.1's index streams.
regenCells <- function(pairs, gate_ok, R_of = c(D = 200L, K = 100L)) {
    if (!isTRUE(gate_ok)) return(NULL)
    cells <- list()
    add <- function(x) cells[[length(cells) + 1L]] <<- x
    for (design in DESIGNS) {
        derived <- sqrt((2 * PER[[design]] - 3) / (2 * PER[[design]] - 1))
        R <- R_of[["D"]]
        idx <- indexOf(design, "D", R)
        for (pair in c("LM2", "GK2")) {
            ref <- if (identical(pair, "LM2")) "LM1" else "GK1"
            st <- ratioStatR3(pairVec(pairs, "D", design, pair, "N_P", R), pairVec(pairs, "D", design, pair, "N_Q", R), idx, 0.025 / 6, sqrt)
            add(cellRow("B", "D", design, pair, sprintf("rho_mod against VD %s, over the features tested in both", ref), st, R, 0.025 / 6, "one", label = labelB(st$lo, st$hi, st$n, R)))
            st <- ratioStatR3(pairVec(pairs, "D", design, pair, "U_P", R), pairVec(pairs, "D", design, pair, "U_Q", R), idx, 0.025, sqrt)
            add(cellRow("rho_unmod", "D", design, pair, sprintf("rho_unmod against VD %s, over the features tested in both (reported)", ref), st, R, 0.05, "two"))
        }
        st <- ratioStatR3(pairVec(pairs, "D", design, "LX", "U_P", R), pairVec(pairs, "D", design, "LX", "U_Q", R), idx, 0.05 / 3 / 2, sqrt)
        add(cellRow("B'", "D", design, "LX", sprintf("rho_unmod of LX against the derived %s", format(round(derived, 4))), st, R, 0.05 / 3, "two",
            label = labelBp(st$lo, st$hi, st$n, R, derived, st$est)))
        for (pair in c("LM2", "GK2", "LX")) {
            dot <- pairVec(pairs, "D", design, pair, "dot", R)
            xs <- pairVec(pairs, "D", design, pair, "x2_S", R)
            x250 <- pairVec(pairs, "D", design, pair, "x2_250", R)
            st <- ratioStatR3(dot, xs, idx, 0.025)
            add(cellRow("pi", "D", design, pair, "pi, the imprint retained (A7), denominator over S", st, R, 0.05, "two", label = labelPi(st$lo, st$hi, st$n, R)))
            sb <- ratioStatR3(dot, x250, idx, 0.025)
            phi <- sum(xs[is.finite(dot) & is.finite(xs)]) / sum(x250[is.finite(dot) & is.finite(x250)])
            add(cellRow("pi_b", "D", design, pair, "pi with the denominator over all 250 features (printed beside, never labelled)", sb, R, 0.05, "two", note = sprintf("phi = %s", format(phi))))
        }
        Rk <- R_of[["K"]]
        idk <- indexOf(design, "K", Rk)
        dot <- pairVec(pairs, "K", design, "LG2", "dot", Rk)
        xs <- pairVec(pairs, "K", design, "LG2", "x2_S", Rk)
        x250 <- pairVec(pairs, "K", design, "LG2", "x2_250", Rk)
        st <- ratioStatR3(dot, xs, idk, 0.025)
        add(cellRow("pi", "K", design, "LG2", "pi, the imprint retained (A7), denominator over S", st, Rk, 0.05, "two", label = labelPi(st$lo, st$hi, st$n, Rk)))
        sb <- ratioStatR3(dot, x250, idk, 0.025)
        phi <- sum(xs[is.finite(dot) & is.finite(xs)]) / sum(x250[is.finite(dot) & is.finite(x250)])
        add(cellRow("pi_b", "K", design, "LG2", "pi with the denominator over all 250 features (printed beside, never labelled)", sb, Rk, 0.05, "two", note = sprintf("phi = %s", format(phi))))
        st <- ratioStatR3(pairVec(pairs, "K", design, "LG2", "N_P", Rk), pairVec(pairs, "K", design, "LG2", "N_Q", Rk), idk, 0.025, sqrt)
        add(cellRow("rho_mod", "K", design, "LG2", "rho_mod LG2 against VD LG1, over the features tested in both (reported)", st, Rk, 0.05, "two"))
        st <- ratioStatR3(pairVec(pairs, "K", design, "LG2", "U_P", Rk), pairVec(pairs, "K", design, "LG2", "U_Q", Rk), idk, 0.025, sqrt)
        add(cellRow("rho_unmod", "K", design, "LG2", "rho_unmod LG2 against VD LG1, over the features tested in both (reported)", st, Rk, 0.05, "two"))
    }
    do.call(rbind, cells)
}

#' A named stop of the scorer (audit item 1): the keys that appear more than once. `x`: a data frame read as text; `cols`: the columns that make the key (journey rows: tier,
#' design, r, version, arm; pair rows: tier, design, r, pair). Returns the duplicated keys (character(0) when none); the scorer refuses any (a second copy of a data set from
#' another job would otherwise be scored: the gate takes the first match and `pairVec` the last).
duplicateKeys <- function(x, cols) {
    if (is.null(x) || !nrow(x)) return(character())
    key <- do.call(paste, c(lapply(cols, function(k) as.character(x[[k]])), sep = "|"))
    unique(key[duplicated(key)])
}

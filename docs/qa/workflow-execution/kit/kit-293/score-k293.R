# KIT-293 (VAL-457 (3), VAL-459, VAL-464): the scoring, run once on a runner over the committed rows (sections 6, 7 and 8 of the ticket, r1.2). DERIVED from
# score-k292.R (itself from score-k188.R): its estimands (S1 = null p < 0.05, S3 = the false discovery proportion pooled over the data set's families,
# power), `limitsOf` and `classAgainst` are used as they are; the rules of 6.4 to 6.7 are new. Evidence code under docs/qa: no package code. A defect found
# after scoring is fixed once, in a dated section, and all rows re-scored once (ticket 9.7).
#
# Usage:
#   Rscript score-k293.R selftest <out dir>                                       X6: the rules on constructed values (one case per class of 6.4 to 6.7) and
#                                                                                 the whole pipeline on a constructed pool
#   Rscript score-k293.R reader <KIT-292 rows dir> <KIT-188 rows dir> <out dir>        the reader check (R.3 to four decimals; exit 1 on a mismatch)
#   Rscript score-k293.R x1 <rows dir> <KIT-292 rows dir> <out dir>                    X1 of a counted request (L64 A0 against KIT-292's A0)
#   Rscript score-k293.R <rows dir> <KIT-188 rows dir> <KIT-292 rows dir> <out dir>   the scoring (KIT-292's rows are the reused rows of the two bases)
# Writes: checks-scoring.tsv, journeys.tsv, x1.tsv, dataset.tsv, ordering-<regime>.tsv, pairs-<regime>.tsv, s1.tsv, scaling.tsv, sweeps.tsv, q2.tsv, d7.tsv,
# vd.tsv, power.tsv, outcome-lines.txt.
#
# Rules (fixed before any counted run; ticket 6.4 to 6.7). Critical values are one-sided normal quantiles, z(m) = qnorm(1 - 0.025 / m), m the family:
#   ordering     26 all-pairs comparisons (L 10, M0 6, M1 10), BONFERRONI (one critical value, z = 3.102; Holm's step-down is not used)
#   admissibility 19 S1 classes (L 5 methods x 2 N0 conditions, M0 4 x 2, M1 IT 1), KIT-188's rule (Bonferroni lower limit of S1 at or above 0.075), t-based as KIT-292;
#                 and the power rule: mean power over the scored E0 conditions more than 0.05 below the oracle's
#   scaling      family 9 (z 2.773); Q2 family 18 (z 2.991 for IT against cyclic loess; the excess class as KIT-292: t, Bonferroni, family 18); D7 family 8
#                 (z 2.734); L-vd20 family 3 (z 2.394)
#   Q2 verdicts  robust = meets and IT ahead; degraded = does not meet (fails or not determined) and IT ahead; breaks = IT worse than cyclic loess;
#                 "advantage not shown" = IT neither resolvably ahead nor resolvably worse (post-B0 ruling: not robust, toward the degradation point only)
options(warnPartialMatchDollar = TRUE)
globalCallingHandlers(warning = function(w) {
    if (grepl("partial match of", tolower(conditionMessage(w)), fixed = TRUE)) stop(paste("partial-match guard:", conditionMessage(w)), call. = FALSE)
})
args <- commandArgs(TRUE)

EDGE_FDP <- 0.025
EDGE_S1 <- 0.075
EDGE_POWER <- 0.05
FAM_ADMIT <- 19
FAM_Q2 <- 18
FAM_SCALE <- 9
FAM_D7 <- 8
FAM_VD <- 3
Z <- function(m) stats::qnorm(1 - 0.025 / m)
num <- function(x) suppressWarnings(as.numeric(x))
# the app's current order for tied methods (6.4): the selector lists Cyclic Loess, Quantile, Scale, None; None with the ITSD checkbox ticked is IT, unticked Nn
TIE_ORDER <- c("CL", "Qn", "Sc", "IT", "Nn")
REGIMES <- list(
    L = list(methods = c("IT", "CL", "Qn", "Sc", "Nn"), conds = c("L-base", "L-n6", "L-n12", "L-n64", "L-sh5", "L-sh40", "L-f100", "L-f400"),
        n0 = c("L-base", "L-n6")),
    M0 = list(methods = c("CL", "Qn", "Sc", "Nn"), conds = c("M-base", "M-n6", "M-n20"), n0 = c("M-base", "M-n6")),
    M1 = list(methods = c("IT", "CL", "Qn", "Sc", "Nn"), conds = c("M-base", "M-n6"), n0 = c("M-base", "M-n6")))
Q2_ORDER <- c("Q-k2", "Q-k1", "Q-n2", "Q-d1", "Q-k2d1") # mildest to most severe, the dimensions other than the common drift
Q2_DRIFT <- c("Q-dall-025", "Q-dall-05", "Q-dall-10", "Q-dall-25")

# ---- the classification rules (used by the counted scoring and by X6) ------------------------------------------------------------
#' One-sided limits of the mean of `v` (t-based, as KIT-292): the 97.5 % upper limit (meets) and the Bonferroni lower limit at the family's level (fails).
limitsOf <- function(v, family) {
    v <- v[is.finite(v)]
    n <- length(v)
    if (n < 2L) return(list(n = n, mean = if (n) mean(v) else NA_real_, se = NA_real_, upper = NA_real_, lower_bonf = NA_real_))
    se <- stats::sd(v) / sqrt(n)
    list(n = n, mean = mean(v), se = se, upper = mean(v) + stats::qt(0.975, n - 1L) * se,
        lower_bonf = mean(v) - stats::qt(1 - 0.025 / family, n - 1L) * se)
}
classAgainst <- function(v, edge, family) {
    l <- limitsOf(v, family)
    if (!is.finite(l$upper)) return("not determined")
    if (l$upper < edge) "meets" else if (l$lower_bonf >= edge) "fails" else "not determined"
}
#' A paired difference v = arm - reference of a per-data-set quantity (a lower FDP is better): "ahead" (upper limit below 0), "worse" (lower limit above 0),
#' "not resolved"; the limits use the normal critical value of the family.
aheadClass <- function(v, family) {
    v <- v[is.finite(v)]
    if (length(v) < 2L) return("not resolved")
    se <- stats::sd(v) / sqrt(length(v))
    if (mean(v) + Z(family) * se < 0) "ahead" else if (mean(v) - Z(family) * se > 0) "worse" else "not resolved"
}
#' 6.5: the difference of two means (big design minus small design), unpaired between the designs: rises, falls, not resolved.
scaleClass <- function(big, small, family) {
    big <- big[is.finite(big)]
    small <- small[is.finite(small)]
    if (length(big) < 2L || length(small) < 2L) return(list(diff = NA_real_, se = NA_real_, class = "not resolved"))
    diff <- mean(big) - mean(small)
    se <- sqrt(stats::var(big) / length(big) + stats::var(small) / length(small))
    list(diff = diff, se = se, class = if (diff - Z(family) * se > 0) "rises" else if (diff + Z(family) * se < 0) "falls" else "not resolved")
}
#' 6.6: the verdict of a Q2 variant from its excess class and its class against cyclic loess. Post-B0 (2026-12-01, coordinator): a variant whose IT is neither
#' resolvably ahead of nor resolvably worse than cyclic loess is "advantage not shown": reported, never robust, counted toward the degradation point (the mildest
#' not-robust variant) and not toward the break point (IT worse).
q2Verdict <- function(excess_class, against) {
    if (identical(against, "worse")) "breaks"
    else if (!identical(against, "ahead")) "advantage not shown"
    else if (identical(excess_class, "meets")) "robust"
    else "degraded"
}

#' 6.4 step 2 and 3. `ex`: a list over the regime's scored E0 conditions, each a data frame (method, rep, excess = FDP(method) - FDP(OR) on the same data set).
#' `inadm`: a named character vector (method -> reason, "" when admissible). Returns the score table, the pairs and the display order.
orderRegime <- function(ex, methods, inadm) {
    K <- length(ex)
    z <- Z(26) # the ordering family: 26 all-pairs comparisons over the three regimes, Bonferroni
    one <- function(x, m) x[x$method == m, c("rep", "excess"), drop = FALSE]
    score <- do.call(rbind, lapply(methods, function(m) {
        means <- vapply(ex, function(x) mean(one(x, m)$excess), 0)
        ses <- vapply(ex, function(x) {
            v <- one(x, m)$excess
            stats::sd(v) / sqrt(length(v))
        }, 0)
        data.frame(method = m, score = mean(means), se = sqrt(sum(ses^2)) / K, worst = max(means), inadmissible = !identical(unname(inadm[m]), ""),
            reason = unname(inadm[m]), stringsAsFactors = FALSE)
    }))
    score <- score[order(score$inadmissible, score$score), , drop = FALSE]
    pair <- function(a, b) { # earlier a, later b: the difference b - a
        per <- lapply(ex, function(x) {
            m <- merge(one(x, a), one(x, b), by = "rep", suffixes = c("_a", "_b"))
            d <- m$excess_b - m$excess_a
            c(mean = mean(d), se = stats::sd(d) / sqrt(length(d)))
        })
        means <- vapply(per, `[[`, 0, "mean")
        ses <- vapply(per, `[[`, 0, "se")
        pooled <- mean(means)
        se <- sqrt(sum(ses^2)) / K
        reversed <- means + z * ses < 0
        label <- if (!(pooled - z * se > 0)) "tied" else if (any(reversed)) "order depends on the design" else "holds"
        data.frame(earlier = a, later = b, diff = pooled, se = se, lower = pooled - z * se, label = label,
            pattern = paste(ifelse(means + z * ses < 0, "-!", ifelse(means - z * ses > 0, "+!", ifelse(means < 0, "-", "+"))), collapse = " "),
            reversed_in = paste(names(ex)[reversed], collapse = ","), stringsAsFactors = FALSE)
    }
    pairs <- list()
    for (i in seq_along(score$method)) for (j in seq_along(score$method)) if (i < j) pairs[[length(pairs) + 1L]] <- pair(score$method[[i]], score$method[[j]])
    pairs <- do.call(rbind, pairs)
    pairs$demoted <- score$inadmissible[match(pairs$later, score$method)] & !score$inadmissible[match(pairs$earlier, score$method)]
    # tie groups: methods linked by tied pairs within the same admissibility class
    group <- stats::setNames(seq_along(score$method), score$method)
    repeat {
        before <- group
        for (k in seq_len(nrow(pairs))) {
            if (identical(pairs$label[[k]], "tied") && !pairs$demoted[[k]] &&
                score$inadmissible[match(pairs$earlier[[k]], score$method)] == score$inadmissible[match(pairs$later[[k]], score$method)]) {
                g <- min(group[[pairs$earlier[[k]]]], group[[pairs$later[[k]]]])
                group[[pairs$earlier[[k]]]] <- g
                group[[pairs$later[[k]]]] <- g
            }
        }
        if (identical(before, group)) break
    }
    score$tie_group <- unname(group[score$method])
    # display: admissible first; tie groups by their best score, members in the app's current order (no data used)
    first <- stats::ave(seq_len(nrow(score)), score$tie_group, FUN = min)
    display <- score[order(score$inadmissible, first, match(score$method, TIE_ORDER)), , drop = FALSE]
    display$separated <- stats::ave(display$tie_group, display$tie_group, FUN = length) == 1L
    list(score = display, pairs = pairs, order = display$method)
}

#' Admissibility (6.4 step 1): `s1` a data frame (method, cond, S1 vector in a list column is avoided: one row per data set: method, cond, S1);
#' `gap` the mean power gap (method power minus oracle power, averaged over the scored E0 conditions) by method.
admissibility <- function(s1, gap, methods) {
    vapply(methods, function(m) {
        reasons <- character()
        x <- s1[s1$method == m, , drop = FALSE]
        for (cn in unique(x$cond)) {
            cls <- classAgainst(x$S1[x$cond == cn], EDGE_S1, FAM_ADMIT)
            if (identical(cls, "fails")) reasons <- c(reasons, sprintf("S1 fails at N0 %s", cn))
        }
        if (is.finite(gap[[m]]) && gap[[m]] < -EDGE_POWER) reasons <- c(reasons, sprintf("mean power %.3f below the oracle's", -gap[[m]]))
        paste(reasons, collapse = "; ")
    }, "")
}

# ---- X6: the scorer on constructed values, one case per class of 6.4 to 6.7, and the pipeline on a constructed pool -------------------------------------
#' centre +- half alternating over the data sets; `phase` 1 flips the alternation, so that two methods differ by a non-constant series
alt <- function(centre, half, n, phase = 0L) centre + rep(c(-half, half), length.out = n) * (if (phase %% 2L == 0L) 1 else -1)
syntheticEx <- function(means, n = 40L, half = 0.002) {
    # one condition: a data frame (method, rep, excess) with the given mean excess per method
    do.call(rbind, lapply(seq_along(means), function(k) data.frame(method = names(means)[[k]], rep = seq_len(n),
        excess = alt(means[[k]], half, n, k), stringsAsFactors = FALSE)))
}
runSelftest <- function(out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    cases <- list()
    add <- function(case, expected, got) cases[[length(cases) + 1L]] <<- data.frame(case = case, expected = as.character(expected), got = as.character(got),
        pass = identical(as.character(expected), as.character(got)), stringsAsFactors = FALSE)
    # critical values
    add("z(26) = 3.102", "3.102", format(round(Z(26), 3)))
    add("z(9) = 2.773", "2.773", format(round(Z(9), 3)))
    add("z(18) = 2.991", "2.991", format(round(Z(18), 3)))
    add("z(8) = 2.734", "2.734", format(round(Z(8), 3)))
    add("z(3) = 2.394", "2.394", format(round(Z(3), 3)))
    # 6.4 admissibility: S1 classes (KIT-188's rule, family 19)
    add("S1 meets (0.05 +- 0.005, n 25)", "meets", classAgainst(alt(0.05, 0.005, 25), EDGE_S1, FAM_ADMIT))
    add("S1 fails (0.12 +- 0.005, n 25)", "fails", classAgainst(alt(0.12, 0.005, 25), EDGE_S1, FAM_ADMIT))
    add("S1 not determined (0.075 +- 0.01, n 25)", "not determined", classAgainst(alt(0.075, 0.01, 25), EDGE_S1, FAM_ADMIT))
    s1 <- rbind(data.frame(method = "Sc", cond = "L-base", S1 = alt(0.12, 0.005, 25)), data.frame(method = "Qn", cond = "L-base", S1 = alt(0.05, 0.005, 25)))
    adm <- admissibility(s1, c(Sc = 0, Qn = -0.06), c("Sc", "Qn"))
    add("inadmissible by S1", "S1 fails at N0 L-base", adm[["Sc"]])
    add("inadmissible by power (gap -0.06)", "mean power 0.060 below the oracle's", adm[["Qn"]])
    add("admissible", "", admissibility(s1, c(Sc = 0, Qn = 0, X = 0), "X")[["X"]])
    # 6.4 steps: two conditions, methods with clearly separated, tied and crossing scores
    two <- function(a, b) stats::setNames(list(syntheticEx(a), syntheticEx(b)), c("c1", "c2"))
    clear <- orderRegime(two(c(IT = 0.00, CL = 0.05, Qn = 0.03), c(IT = 0.00, CL = 0.05, Qn = 0.03)), c("IT", "CL", "Qn"), c(IT = "", CL = "", Qn = ""))
    add("order: IT, Qn, CL when separated", "IT,Qn,CL", paste(clear$order, collapse = ","))
    add("step holds (IT ahead of Qn)", "holds", clear$pairs$label[clear$pairs$earlier == "IT" & clear$pairs$later == "Qn"])
    tied <- orderRegime(two(c(IT = 0.000, CL = 0.0005), c(IT = 0.000, CL = 0.0005)), c("IT", "CL"), c(IT = "", CL = ""))
    add("step tied (0.0005 apart, half-width 0.002)", "tied", tied$pairs$label[[1L]])
    add("tied methods shown in the app's current order (CL before IT)", "CL,IT", paste(tied$order, collapse = ","))
    add("tied methods are not separated", "FALSE,FALSE", paste(tied$score$separated, collapse = ","))
    cross <- orderRegime(two(c(A = 0.00, B = 0.02), c(A = 0.00, B = -0.04)), c("A", "B"), c(A = "", B = ""))
    add("order depends on the design (B ahead in c2, behind in c1, pooled A ahead? pooled B is lower)", "B,A", paste(cross$order, collapse = ","))
    add("pair label of the crossing", "order depends on the design", cross$pairs$label[[1L]])
    add("sign pattern of the crossing (c1 A ahead, c2 B ahead, both resolved)", "-! +!", cross$pairs$pattern[[1L]])
    inad <- orderRegime(two(c(A = 0.00, B = 0.02), c(A = 0.00, B = 0.02)), c("A", "B"), c(A = "S1 fails at N0 c1", B = ""))
    add("inadmissible placed after the admissible", "B,A", paste(inad$order, collapse = ","))
    # 6.5 scaling classes
    add("scaling rises (0.07 +- 0.01 against 0.01 +- 0.01, n 40)", "rises", scaleClass(alt(0.07, 0.01, 40), alt(0.01, 0.01, 40), FAM_SCALE)$class)
    add("scaling falls", "falls", scaleClass(alt(0.01, 0.01, 40), alt(0.07, 0.01, 40), FAM_SCALE)$class)
    add("scaling not resolved", "not resolved", scaleClass(alt(0.03, 0.05, 40), alt(0.02, 0.05, 40), FAM_SCALE)$class)
    # 6.6 Q2 classes and verdicts
    add("Q2 IT ahead", "ahead", aheadClass(alt(-0.05, 0.01, 40), FAM_Q2))
    add("Q2 IT worse", "worse", aheadClass(alt(0.05, 0.01, 40), FAM_Q2))
    add("Q2 not resolved", "not resolved", aheadClass(alt(0.00, 0.03, 40), FAM_Q2))
    add("Q2 excess meets", "meets", classAgainst(alt(0.003, 0.002, 40), EDGE_FDP, FAM_Q2))
    add("Q2 excess fails", "fails", classAgainst(alt(0.06, 0.01, 40), EDGE_FDP, FAM_Q2))
    add("verdict robust", "robust", q2Verdict("meets", "ahead"))
    add("verdict degraded", "degraded", q2Verdict("fails", "ahead"))
    add("verdict degraded (not determined)", "degraded", q2Verdict("not determined", "ahead"))
    add("verdict breaks", "breaks", q2Verdict("meets", "worse"))
    add("verdict advantage not shown (meets, not resolved)", "advantage not shown", q2Verdict("meets", "not resolved"))
    add("verdict advantage not shown (fails, not resolved)", "advantage not shown", q2Verdict("fails", "not resolved"))
    add("verdict advantage not shown (not determined, not resolved)", "advantage not shown", q2Verdict("not determined", "not resolved"))
    # 6.7 D7 and L-vd20 classes
    add("D7 IT ahead of A0 (family 8)", "ahead", aheadClass(alt(-0.04, 0.01, 40), FAM_D7))
    add("D7 IT worse than A0 (family 8)", "worse", aheadClass(alt(0.04, 0.01, 40), FAM_D7))
    add("D7 not resolved (family 8)", "not resolved", aheadClass(alt(0.00, 0.04, 40), FAM_D7))
    add("vd20 IT ahead of A0 (family 3)", "ahead", aheadClass(alt(-0.03, 0.01, 40), FAM_VD))
    add("vd20 not resolved (family 3)", "not resolved", aheadClass(alt(-0.005, 0.03, 40), FAM_VD))
    # the pipeline on a constructed pool
    pool <- constructedPool()
    res <- scoreAll(pool)
    add("pipeline: L order starts with IT (constructed: IT 0, Sc 0.017, Qn 0.05, CL 0.07)", "IT", res$orders$L$order[[1L]])
    add("pipeline: L has no inadmissible method", "0", sum(res$orders$L$score$inadmissible))
    add("pipeline: M0 methods tied (constructed: CL, Qn, Sc, Nn within 0.001)", "CL,Qn,Sc,Nn", paste(res$orders$M0$order, collapse = ","))
    add("pipeline: Q2 verdict of Q-dall-25 (constructed: IT worse)", "breaks", res$q2$verdict[res$q2$variant == "Q-dall-25"])
    add("pipeline: Q2 verdict of Q-k1 (constructed: meets and ahead)", "robust", res$q2$verdict[res$q2$variant == "Q-k1"])
    add("pipeline: break-even drift", "Q-dall-25", res$q2_summary$break_even)
    add("pipeline: scaling of CL rises", "rises", res$scaling$class[res$scaling$regime == "L" & res$scaling$method == "CL"])
    out <- do.call(rbind, cases)
    utils::write.table(out, file.path(out_dir, "x6.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("KIT-293 X6: %d of %d cases pass\n", sum(out$pass), nrow(out)))
    if (!all(out$pass)) {
        print(out[!out$pass, ])
        quit(save = "no", status = 1L)
    }
    quit(save = "no", status = 0L)
}

#' The per-data-set pool the pipeline reads: cond, scenario, mask, method, rep, S1, S3, power (S3 = FDP). `constructedPool` is the X6 fixture: every
#' condition of the regimes, with means chosen so that the expected classes are known.
constructedPool <- function() {
    rows <- list()
    put <- function(cond, scenario, method, rep, S1, S3, power, mask = "none") rows[[length(rows) + 1L]] <<- data.frame(cond = cond, scenario = scenario,
        mask = mask, method = method, rep = rep, S1 = S1, S3 = S3, power = power, stringsAsFactors = FALSE)
    n <- 40L
    l_means <- c(OR = 0.05, IT = 0.05, Sc = 0.067, Qn = 0.10, CL = 0.12, Nn = 0.052)
    m_means <- c(OR = 0.05, CL = 0.05, Qn = 0.0505, Sc = 0.0495, Nn = 0.0502, IT = 0.0501)
    for (cn in c(REGIMES$L$conds, "L-sh40up")) {
        scale <- if (cn == "L-n6") 0.2 else if (cn == "L-n64") 1.2 else 1
        for (m in names(l_means)) {
            excess <- if (m == "OR") 0 else (l_means[[m]] - 0.05) * scale
            put(cn, "E0", m, seq_len(n), 0.05, alt(0.05 + excess, 0.001, n, match(m, names(l_means))), alt(0.99, 0.001, n))
        }
    }
    for (cn in REGIMES$M0$conds) for (m in names(m_means)) {
        put(cn, "E0", m, seq_len(n), 0.05, alt(m_means[[m]], 0.02, n, match(m, names(m_means))), alt(0.99, 0.001, n))
    }
    for (cn in c("L-base", "L-n6")) for (m in c("IT", "CL", "Qn", "Sc", "Nn")) put(cn, "N0", m, seq_len(25L), alt(0.05, 0.004, 25L), 0, 0)
    for (cn in c("M-base", "M-n6")) for (m in c("IT", "CL", "Qn", "Sc", "Nn")) put(cn, "N0", m, seq_len(25L), alt(0.05, 0.004, 25L), 0, 0)
    # Q2: L-base E0, data sets 1-40: OR, A0 (CL) and the nine variants; IT worse than A0 at the largest drift, ahead and meeting elsewhere
    put("Q2", "E0", "OR", seq_len(n), 0.05, alt(0.05, 0.002, n), alt(0.99, 0.001, n))
    put("Q2", "E0", "CL", seq_len(n), 0.05, alt(0.12, 0.002, n), alt(0.99, 0.001, n))
    for (v in c(names(K293_Q2_FIXTURE))) put("Q2", "E0", v, seq_len(n), 0.05, alt(K293_Q2_FIXTURE[[v]], 0.002, n), alt(0.99, 0.001, n))
    # D7 and vd20: constructed so that IT is ahead of A0 at sigma 0.25 and not resolved at 0.1; vd20 not resolved
    put("D7", "E0", "OR", seq_len(n), 0.05, alt(0.05, 0.002, n), alt(0.99, 0.001, n))
    for (m in c("A0d10", "ITd10", "Qnd10", "Scd10")) put("D7", "E0", m, seq_len(n), 0.05, alt(0.06, 0.04, n), alt(0.99, 0.001, n))
    for (m in c("A0d25", "ITd25", "Qnd25", "Scd25")) put("D7", "E0", m, seq_len(n), 0.05, alt(if (m == "ITd25") 0.05 else 0.12, 0.002, n), alt(0.99, 0.001, n))
    put("VD", "E0", "OR", seq_len(n), 0.05, alt(0.05, 0.002, n), alt(0.99, 0.001, n), mask = "vd20")
    put("VD", "E0", "A0", seq_len(n), 0.05, alt(0.08, 0.04, n), alt(0.99, 0.001, n), mask = "vd20")
    put("VD", "E0", "IT", seq_len(n), 0.05, alt(0.07, 0.04, n, 1L), alt(0.99, 0.001, n), mask = "vd20")
    do.call(rbind, rows)
}
K293_Q2_FIXTURE <- c("Q-k1" = 0.051, "Q-k2" = 0.051, "Q-n2" = 0.055, "Q-d1" = 0.052, "Q-k2d1" = 0.053, "Q-dall-025" = 0.052, "Q-dall-05" = 0.06, "Q-dall-10" = 0.09,
    "Q-dall-25" = 0.18)

#' The whole decision pipeline on the pool (6.4 to 6.7); every table the outcome needs.
scoreAll <- function(pool) {
    pick <- function(cond, scenario, mask = "none") pool[pool$cond == cond & pool$scenario == scenario & pool$mask == mask, , drop = FALSE]
    withOR <- function(cond, scenario = "E0", mask = "none", or = "OR") {
        x <- pick(cond, scenario, mask)
        o <- x[x$method == or, c("rep", "S3", "power")]
        x <- x[x$method != or, , drop = FALSE]
        m <- merge(x, o, by = "rep", suffixes = c("", "_or"))
        m$excess <- m$S3 - m$S3_or
        m$gap <- m$power - m$power_or
        m
    }
    orders <- list()
    adm_all <- list()
    for (rg in names(REGIMES)) {
        R <- REGIMES[[rg]]
        ex <- lapply(stats::setNames(R$conds, R$conds), function(cn) withOR(cn)[c("method", "rep", "excess")])
        ex <- lapply(ex, function(x) x[x$method %in% R$methods, , drop = FALSE])
        gap <- vapply(R$methods, function(m) mean(vapply(R$conds, function(cn) {
            x <- withOR(cn)
            mean(x$gap[x$method == m])
        }, 0)), 0)
        s1 <- do.call(rbind, lapply(R$n0, function(cn) {
            x <- pick(cn, "N0")
            x <- x[x$method %in% R$methods, , drop = FALSE]
            data.frame(method = x$method, cond = cn, S1 = x$S1, stringsAsFactors = FALSE)
        }))
        inadm <- admissibility(s1, gap, R$methods)
        orders[[rg]] <- orderRegime(ex, R$methods, inadm)
        adm_all[[rg]] <- data.frame(regime = rg, method = R$methods, gap = unname(gap), reason = unname(inadm), stringsAsFactors = FALSE)
    }
    # scaling (6.5): the largest design against the smallest, per method of L and M0
    scaling <- list()
    for (spec in list(list(rg = "L", big = "L-n64", small = "L-n6"), list(rg = "M0", big = "M-n20", small = "M-n6"))) {
        b <- withOR(spec$big)
        s <- withOR(spec$small)
        for (m in REGIMES[[spec$rg]]$methods) {
            r <- scaleClass(b$excess[b$method == m], s$excess[s$method == m], FAM_SCALE)
            scaling[[length(scaling) + 1L]] <- data.frame(regime = spec$rg, method = m, diff = r$diff, se = r$se, class = r$class, stringsAsFactors = FALSE)
        }
    }
    scaling <- do.call(rbind, scaling)
    # sweeps (reported): the mean excess difference against the base, per method
    sweep <- list()
    pairs_sw <- list(c("L-sh5", "L-base"), c("L-sh40", "L-base"), c("L-sh40up", "L-sh40"), c("L-f100", "L-base"), c("L-f400", "L-base"), c("L-n12", "L-n6"))
    for (pr in pairs_sw) {
        a <- withOR(pr[[1L]])
        b <- withOR(pr[[2L]])
        for (m in REGIMES$L$methods) {
            r <- scaleClass(a$excess[a$method == m], b$excess[b$method == m], FAM_SCALE)
            sweep[[length(sweep) + 1L]] <- data.frame(condition = pr[[1L]], against = pr[[2L]], method = m, diff = r$diff, se = r$se, stringsAsFactors = FALSE)
        }
    }
    sweeps <- do.call(rbind, sweep)
    # Q2 (6.6)
    q <- withOR("Q2")
    a0 <- q[q$method == "CL", c("rep", "S3")]
    variants <- c(Q2_ORDER, Q2_DRIFT)
    q2 <- do.call(rbind, lapply(variants, function(v) {
        x <- q[q$method == v, , drop = FALSE]
        m <- merge(x[c("rep", "S3", "excess", "gap")], a0, by = "rep", suffixes = c("", "_a0"))
        ec <- classAgainst(x$excess, EDGE_FDP, FAM_Q2)
        ag <- aheadClass(m$S3 - m$S3_a0, FAM_Q2)
        data.frame(variant = v, excess = mean(x$excess), excess_class = ec, against_a0 = ag, verdict = q2Verdict(ec, ag), power_gap = mean(x$gap),
            stringsAsFactors = FALSE)
    }))
    breaks <- q2$variant[q2$verdict == "breaks"]
    drift_breaks <- Q2_DRIFT[Q2_DRIFT %in% breaks]
    break_even <- if (length(drift_breaks)) drift_breaks[[1L]] else NA_character_
    bracket <- if (!is.na(break_even) && match(break_even, Q2_DRIFT) > 1L) Q2_DRIFT[[match(break_even, Q2_DRIFT) - 1L]] else NA_character_
    other_breaks <- Q2_ORDER[Q2_ORDER %in% breaks]
    other_not_robust <- Q2_ORDER[Q2_ORDER %in% q2$variant[q2$verdict != "robust"]]
    q2_summary <- data.frame(break_even = break_even, bracket = bracket, break_point_other = if (length(other_breaks)) other_breaks[[1L]] else NA_character_,
        degradation_point_other = if (length(other_not_robust)) other_not_robust[[1L]] else NA_character_, stringsAsFactors = FALSE)
    # D7 (6.7): per sigma, IT, Qn and Sc against A0, and the excess class of IT (family 8)
    d <- withOR("D7")
    d7 <- list()
    for (s in c("d10", "d25")) {
        a <- d[d$method == paste0("A0", s), c("rep", "S3")]
        for (m in c("IT", "Qn", "Sc")) {
            x <- d[d$method == paste0(m, s), , drop = FALSE]
            mm <- merge(x[c("rep", "S3", "excess")], a, by = "rep", suffixes = c("", "_a0"))
            d7[[length(d7) + 1L]] <- data.frame(sigma = s, method = m, against_a0 = aheadClass(mm$S3 - mm$S3_a0, FAM_D7), diff = mean(mm$S3 - mm$S3_a0),
                excess = mean(x$excess), excess_class = if (m == "IT") classAgainst(x$excess, EDGE_FDP, FAM_D7) else NA_character_, stringsAsFactors = FALSE)
        }
    }
    d7 <- do.call(rbind, d7)
    # L-vd20 (6.7): IT against A0 and the excess classes (family 3)
    v <- withOR("VD", mask = "vd20")
    va <- v[v$method == "A0", c("rep", "S3")]
    vi <- v[v$method == "IT", , drop = FALSE]
    mm <- merge(vi[c("rep", "S3")], va, by = "rep", suffixes = c("", "_a0"))
    vd <- data.frame(against_a0 = aheadClass(mm$S3 - mm$S3_a0, FAM_VD), diff = mean(mm$S3 - mm$S3_a0), excess_a0 = mean(v$excess[v$method == "A0"]),
        class_a0 = classAgainst(v$excess[v$method == "A0"], EDGE_FDP, FAM_VD), excess_it = mean(vi$excess), class_it = classAgainst(vi$excess, EDGE_FDP, FAM_VD),
        stringsAsFactors = FALSE)
    list(orders = orders, admissibility = do.call(rbind, adm_all), scaling = scaling, sweeps = sweeps, q2 = q2, q2_summary = q2_summary, d7 = d7, vd = vd)
}
readTable <- function(f) utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")
readDir <- function(dir) {
    files <- list.files(dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
    files <- files[!startsWith(basename(files), "mech-")]
    stopifnot(length(files) > 0L)
    do.call(rbind, lapply(files, readTable))
}
numeric_columns <- c("rep", "n_T", "n_tested", "lost", "n_null", "null_p05", "null_p01", "calls", "false_calls", "true_calls", "n_planted", "samples_removed")
perDataSet <- function(x) {
    pooled <- function(a, b) if (sum(b, na.rm = TRUE) > 0) sum(a, na.rm = TRUE) / sum(b, na.rm = TRUE) else NA_real_
    key <- c("cell", "job", "scenario", "mask", "rep", "arm")
    do.call(rbind, lapply(split(x, x[key], drop = TRUE), function(g) data.frame(g[1L, key],
        S1 = pooled(g$null_p05 * g$n_null, g$n_null), S3 = if (sum(g$calls, na.rm = TRUE) > 0) sum(g$false_calls, na.rm = TRUE) / sum(g$calls, na.rm = TRUE) else 0,
        power = pooled(g$true_calls, g$n_planted), has_da = !any(g$status %in% c("crashed", "refused", "no_da", "not_run")), stringsAsFactors = FALSE)))
}
read188 <- function(cell, rows188_dir) {
    all <- list.files(rows188_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
    all <- all[grepl("deciding", all, fixed = TRUE) & grepl(sprintf("(^|/)(l|part)-%s-", cell), all)]
    x <- do.call(rbind, lapply(all, function(f) {
        t <- readTable(f)
        t[t$job %in% "deciding" & t$cell == cell & t$scoreset %in% "T" & t$arm %in% "OR", , drop = FALSE]
    }))
    for (column in numeric_columns) x[[column]] <- num(x[[column]])
    x
}

# ---- the reader check (post-B0, coordinator 2026-12-01): the row reading and pairing code on KIT-292's B3 rows and KIT-188's oracle rows must reproduce
# RESULT-KIT-292 R.3 to four decimals (FDP excess over OR at E0 none, data sets 1-100; S1 at N0 none, data sets 1-25; mean power of the arm and of OR). A mismatch
# exits 1 before the simulation script of the same request.
READER_EXPECTED <- data.frame(
    cell = c("L64", "L64", "L64", "M168", "M168", "M168"), arm = c("Qn", "Sc", "IT", "Qn", "Sc", "MC"),
    excess = c(0.0531, 0.0173, 0.0012, 0.0590, 0.0969, 0.0562), s1 = c(0.0491, 0.0481, 0.0468, 0.0521, 0.0526, 0.0534),
    power = c(0.9965, 0.9984, 0.9982, 0.9964, 0.9911, 0.9989), power_or = c(0.9983, 0.9983, 0.9983, 0.9993, 0.9993, 0.9993), stringsAsFactors = FALSE)
runReader <- function(rows292_dir, rows188_dir, out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    r292 <- readDir(rows292_dir)
    for (column in numeric_columns) r292[[column]] <- num(r292[[column]])
    r292 <- r292[r292$scoreset %in% "T" & r292$arm %in% c("A0", "Qn", "Sc", "IT", "MC") & r292$job %in% c("b13", "b3e", "b3n"), , drop = FALSE]
    k292 <- perDataSet(r292)
    k188 <- do.call(rbind, lapply(c("L64", "M168"), function(cell) perDataSet(read188(cell, rows188_dir))))
    out <- do.call(rbind, lapply(seq_len(nrow(READER_EXPECTED)), function(i) {
        x <- READER_EXPECTED[i, ]
        e0 <- k292[k292$cell == x$cell & k292$arm == x$arm & k292$scenario == "E0" & k292$mask == "none" & k292$has_da, , drop = FALSE]
        n0 <- k292[k292$cell == x$cell & k292$arm == x$arm & k292$scenario == "N0" & k292$mask == "none" & k292$has_da, , drop = FALSE]
        o <- k188[k188$cell == x$cell & k188$arm == "OR" & k188$scenario == "E0" & k188$mask == "none", , drop = FALSE]
        d <- merge(e0[c("rep", "S3", "power")], o[c("rep", "S3", "power")], by = "rep", suffixes = c("", "_or"))
        got <- c(excess = mean(d$S3 - d$S3_or), s1 = mean(n0$S1), power = mean(d$power), power_or = mean(d$power_or))
        want <- c(excess = x$excess, s1 = x$s1, power = x$power, power_or = x$power_or)
        data.frame(cell = x$cell, arm = x$arm, n_e0 = nrow(d), n_n0 = nrow(n0), metric = names(got), got = round(unname(got), 4), expected = unname(want),
            pass = abs(round(unname(got), 4) - unname(want)) < 1e-9 & nrow(d) == 100L & nrow(n0) == 25L, stringsAsFactors = FALSE)
    }))
    utils::write.table(out, file.path(out_dir, "reader-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("KIT-293 reader check: %d of %d values reproduce RESULT-KIT-292 R.3 to four decimals\n", sum(out$pass), nrow(out)))
    if (!all(out$pass)) {
        print(out[!out$pass, ])
        quit(save = "no", status = 1L)
    }
    quit(save = "no", status = 0L)
}
#' X1 on a counted request (read on the first counted job): the L64 A0 rows of the request equal KIT-292's A0 rows on the written columns (0 differing columns).
runX1 <- function(rows_dir, rows292_dir, out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    a <- readDir(rows_dir)
    b <- readDir(rows292_dir)
    a <- a[a$cell == "L64" & a$arm == "A0" & a$job == "e0" & a$scoreset %in% "T" & a$scenario == "E0" & a$mask == "none", , drop = FALSE]
    b <- b[b$cell == "L64" & b$arm == "A0" & b$scoreset %in% "T" & b$scenario == "E0" & b$mask == "none" & b$job %in% c("b13", "b3e"), , drop = FALSE]
    drop <- c("job", "seconds", "warnings", "warning_classes", "smoke", "arm", "n_common", "s5", "gross1_common", "or_gross1_common", "mamp_sigma_min", "mamp_e_max",
        "mamp_planted_share", "mamp_slope", "mamp_cf_n", "mamp_cf_singular", "mamp_cf_log10kappa", "mdf_null05", "mdf_null05_reduced", "mdf_df_le_k", "mdf_tested", "cell")
    key <- c("scenario", "mask", "rep", "assay", "contrast")
    ka <- do.call(paste, a[key])
    kb <- do.call(paste, b[key])
    b <- b[kb %in% ka, , drop = FALSE]
    a <- a[ka %in% do.call(paste, b[key]), , drop = FALSE]
    a <- a[do.call(order, a[key]), , drop = FALSE]
    b <- b[do.call(order, b[key]), , drop = FALSE]
    columns <- setdiff(intersect(names(a), names(b)), drop)
    differ <- vapply(columns, function(cn) {
        x <- as.character(a[[cn]])
        y <- as.character(b[[cn]])
        sum(is.na(x) != is.na(y) | (!is.na(x) & !is.na(y) & x != y))
    }, 0L)
    out <- data.frame(rows_compared = nrow(a), columns = length(columns), columns_differ = sum(differ > 0L), differ = paste(columns[differ > 0L], collapse = ","),
        pass = nrow(a) > 0L && !any(differ > 0L), stringsAsFactors = FALSE)
    utils::write.table(out, file.path(out_dir, "x1-request.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("KIT-293 X1: %d rows compared, %d columns, %d differ: %s\n", out$rows_compared, out$columns, out$columns_differ, if (out$pass) "pass" else "FAIL"))
    quit(save = "no", status = if (out$pass) 0L else 1L)
}
if (length(args) >= 4L && identical(args[[1L]], "reader")) runReader(args[[2L]], args[[3L]], args[[4L]])
if (length(args) >= 4L && identical(args[[1L]], "x1")) runX1(args[[2L]], args[[3L]], args[[4L]])

if (length(args) >= 1L && identical(args[[1L]], "selftest")) {
    stopifnot(length(args) >= 2L)
    runSelftest(args[[2L]])
}

# ---- the counted scoring ---------------------------------------------------------------------------------------------------------
stopifnot(length(args) >= 4L)
rows_dir <- args[[1L]]
rows188_dir <- args[[2L]]
rows292_dir <- args[[3L]]
out_dir <- args[[4L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
rows <- readDir(rows_dir)
if ("smoke" %in% names(rows) && any(rows$smoke %in% "1")) stop("KIT-293 scoring refuses: an input carries the smoke flag")
if (any(grepl("partial-match guard", rows$class, fixed = TRUE))) stop("KIT-293 scoring stops: a partial-match guard stop (an instrument defect, VAL-54)")
for (column in numeric_columns) rows[[column]] <- num(rows[[column]])
instrument <- rows$status %in% "instrument" | as.character(rows$itsd_ok) %in% "FALSE" | as.character(rows$norm_ok) %in% "FALSE"
if (any(instrument)) stop(sprintf("KIT-293 scoring stops: %d row(s) are instrument failures; first %s", sum(instrument),
    paste(utils::head(unique(paste(rows$job, rows$cell, rows$rep, rows$arm, rows$class)[instrument]), 3L), collapse = " | ")))
if (any(rows$arm %in% "unit")) stop(sprintf("KIT-293 scoring stops: %d unit row(s) (a unit ended without rows: re-sent under VAL-54, not scored around)", sum(rows$arm %in% "unit")))
dup_key <- do.call(paste, rows[c("cell", "job", "scenario", "mask", "rep", "arm", "assay", "contrast", "scoreset")])
if (anyDuplicated(dup_key)) stop(sprintf("KIT-293 scoring stops: %d duplicate row(s), first %s: a data set was run in two jobs", sum(duplicated(dup_key)),
    dup_key[duplicated(dup_key)][[1L]]))
rows <- rows[rows$scoreset %in% "T", , drop = FALSE]

# X3 and X4 on every run data set
checks <- list()
journey_key <- c("job", "cell", "scenario", "mask", "rep", "arm")
x34 <- do.call(rbind, lapply(split(rows, rows[journey_key], drop = TRUE), function(x) data.frame(x[1L, journey_key],
    samples_removed = max(x$samples_removed, na.rm = TRUE), one_assay = any(nzchar(ifelse(is.na(x$corr_removed_one_assay), "", x$corr_removed_one_assay))),
    lost = sum(x$lost, na.rm = TRUE), status = paste(sort(unique(x$status)), collapse = "+"), seconds = num(x$seconds[[1L]]), stringsAsFactors = FALSE)))
X3_STOP <- c("A0", "A0u", "I", "X", "OR", "Nn")
x3_stop <- x34$arm %in% X3_STOP
checks$X3 <- data.frame(check = "X3", journeys = sum(x3_stop), failing = sum((x34$samples_removed != 0 | x34$one_assay)[x3_stop]), reported = FALSE, stringsAsFactors = FALSE)
checks$X3_alt <- data.frame(check = "X3_alternatives (reported)", journeys = sum(!x3_stop), failing = sum((x34$samples_removed != 0 | x34$one_assay)[!x3_stop]), reported = TRUE,
    stringsAsFactors = FALSE)
fam_key <- c("job", "cell", "scenario", "mask", "rep", "assay", "contrast")
ref_arm <- ifelse(rows$job == "d7", "A0u", "A0")
ref_lost <- rows[rows$arm == ref_arm, c(fam_key, "lost")]
names(ref_lost)[names(ref_lost) == "lost"] <- "lost_ref"
x4 <- merge(rows[c(fam_key, "arm", "lost", "status")], ref_lost, by = fam_key)
checks$X4 <- data.frame(check = "X4", journeys = nrow(x4), failing = sum(x4$lost != x4$lost_ref | x4$status != "ok"), reported = FALSE, stringsAsFactors = FALSE)
checks <- do.call(rbind, checks)
checks$pass <- checks$failing == 0L
utils::write.table(checks, file.path(out_dir, "checks-scoring.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(x34, file.path(out_dir, "journeys.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
if (any(!checks$pass & !checks$reported)) stop(sprintf("KIT-293 scoring stops: %s failed (an instrument failure: nothing is scored around it)", paste(checks$check[!checks$pass & !checks$reported], collapse = ", ")))

mine <- perDataSet(rows)
rownames(mine) <- NULL
utils::write.table(mine, file.path(out_dir, "dataset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# the reused rows: KIT-292's (the bases: A0, Qn, Sc, IT at L64; A0, Qn, Sc at M168) and KIT-188's oracle rows
rows292 <- readDir(rows292_dir)
for (column in numeric_columns) rows292[[column]] <- num(rows292[[column]])
rows292 <- rows292[rows292$scoreset %in% "T" & rows292$arm %in% c("A0", "Qn", "Sc", "IT") & rows292$job %in% c("b1", "b13", "b3e", "b3n"), , drop = FALSE]
k292 <- perDataSet(rows292)
rownames(k292) <- NULL
k188 <- do.call(rbind, lapply(c("L64", "M168"), function(cell) perDataSet(read188(cell, rows188_dir))))
rownames(k188) <- NULL

# X1 (8): the replay of KIT-292's rows (A0 at both bases, IT at L64 as S0, A0 as A0u in the d7 job) on the written columns except those E5_DROP names
DROP <- c("job", "seconds", "warnings", "warning_classes", "smoke", "arm", "n_common", "s5", "gross1_common", "or_gross1_common", "mamp_sigma_min", "mamp_e_max",
    "mamp_planted_share", "mamp_slope", "mamp_cf_n", "mamp_cf_singular", "mamp_cf_log10kappa", "mdf_null05", "mdf_null05_reduced", "mdf_df_le_k", "mdf_tested", "cell")
x1 <- list()
x1Compare <- function(label, a, b) {
    key <- c("scenario", "mask", "rep", "assay", "contrast")
    ka <- do.call(paste, a[key])
    kb <- do.call(paste, b[key])
    b <- b[kb %in% ka, , drop = FALSE]
    a <- a[ka %in% do.call(paste, b[key]), , drop = FALSE]
    a <- a[do.call(order, a[key]), , drop = FALSE]
    b <- b[do.call(order, b[key]), , drop = FALSE]
    columns <- setdiff(intersect(names(a), names(b)), DROP)
    differ <- vapply(columns, function(cn) {
        x <- as.character(a[[cn]])
        y <- as.character(b[[cn]])
        sum(is.na(x) != is.na(y) | (!is.na(x) & !is.na(y) & x != y))
    }, 0L)
    data.frame(label = label, rows_compared = nrow(a), columns = length(columns), columns_differ = sum(differ > 0L), differ = paste(columns[differ > 0L], collapse = ","),
        pass = nrow(a) > 0L && !any(differ > 0L), stringsAsFactors = FALSE)
}
for (spec in list(list("A0 L64 against KIT-292 A0", "L64", "e0", "A0", "L64", "A0"), list("A0 M168s against KIT-292 A0 (M168)", "M168s", "e0", "A0", "M168", "A0"),
    list("S0 L64 against KIT-292 IT", "L64", "q2", "S0", "L64", "IT"), list("A0u L64 (d7) against KIT-292 A0", "L64", "d7", "A0u", "L64", "A0"),
    list("A0 L64 (q2) against KIT-292 A0", "L64", "q2", "A0", "L64", "A0"))) {
    a <- rows[rows$cell == spec[[2L]] & rows$job == spec[[3L]] & rows$arm == spec[[4L]] & rows$scenario == "E0" & rows$mask == "none", , drop = FALSE]
    b <- rows292[rows292$cell == spec[[5L]] & rows292$arm == spec[[6L]] & rows292$scenario == "E0" & rows292$mask == "none", , drop = FALSE]
    if (nrow(a)) x1[[length(x1) + 1L]] <- x1Compare(spec[[1L]], a, b)
}
if (length(x1)) {
    x1 <- do.call(rbind, x1)
    utils::write.table(x1, file.path(out_dir, "x1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    if (any(!x1$pass)) stop("KIT-293 scoring stops: X1 failed (the replay differs from KIT-292's rows: returned to the owner, nothing is scored around it)")
}

# ---- the pool: condition x scenario x method x data set ------------------------------------------------------------------------------
OWN_CELL <- c("L-base" = "L64", "L-n6" = "Ln6", "L-n12" = "Ln12", "L-n64" = "Ln64", "L-sh5" = "Lsh5", "L-sh40" = "Lsh40", "L-sh40up" = "Lsh40up", "L-f100" = "Lf100",
    "L-f400" = "Lf400", "M-base" = "M168s", "M-n6" = "Mn6", "M-n20" = "Mn20")
OWN_ARM <- c(A0 = "CL", IT = "IT", Qn = "Qn", Sc = "Sc", Nn = "Nn", OR = "OR")
pool <- list()
add_pool <- function(x, cond, method) if (nrow(x)) pool[[length(pool) + 1L]] <<- data.frame(cond = cond, scenario = x$scenario, mask = x$mask, method = method, rep = x$rep,
    S1 = x$S1, S3 = x$S3, power = x$power, stringsAsFactors = FALSE)
for (cond in names(OWN_CELL)) {
    cell <- OWN_CELL[[cond]]
    base <- cond %in% c("L-base", "M-base")
    for (arm in names(OWN_ARM)) {
        # at the bases CL, Qn, Sc (and IT at L64) are KIT-292's rows on data sets 1 to 100 and OR is KIT-188's; the bases' own IT (M1) and Nn are read here
        if (base && (arm %in% c("A0", "Qn", "Sc", "OR") || (identical(arm, "IT") && identical(cond, "L-base")))) next
        x <- mine[mine$cell == cell & mine$job %in% c("e0", "n0") & mine$arm == arm & mine$has_da & mine$scenario %in% c("E0", "N0") & mine$mask == "none", , drop = FALSE]
        add_pool(x, cond, OWN_ARM[[arm]])
    }
    if (base) {
        kcell <- if (identical(cond, "L-base")) "L64" else "M168"
        for (arm in c("A0", "Qn", "Sc", if (identical(cond, "L-base")) "IT")) {
            add_pool(k292[k292$cell == kcell & k292$arm == arm & k292$has_da & k292$mask == "none", , drop = FALSE], cond, OWN_ARM[[arm]])
        }
        add_pool(k188[k188$cell == kcell & k188$arm == "OR" & k188$scenario == "E0" & k188$mask == "none", , drop = FALSE], cond, "OR")
    }
}
# Q2: L64 q2 job; the oracle from KIT-188's rows on the same data sets; D7 and vd20
q2rows <- mine[mine$cell == "L64" & mine$job == "q2" & mine$arm %in% c("A0", names(K293_Q2_FIXTURE)) & mine$has_da & mine$scenario == "E0" & mine$mask == "none", , drop = FALSE]
for (m in unique(q2rows$arm)) add_pool(q2rows[q2rows$arm == m, , drop = FALSE], "Q2", if (identical(m, "A0")) "CL" else m)
or_l64 <- k188[k188$cell == "L64" & k188$arm == "OR" & k188$scenario == "E0" & k188$mask == "none", , drop = FALSE]
add_pool(or_l64[or_l64$rep %in% q2rows$rep, , drop = FALSE], "Q2", "OR")
d7rows <- mine[mine$cell == "L64" & mine$job == "d7" & grepl("d[0-9]+$", mine$arm) & mine$has_da & mine$scenario == "E0" & mine$mask == "none", , drop = FALSE]
for (m in unique(d7rows$arm)) add_pool(d7rows[d7rows$arm == m, , drop = FALSE], "D7", m)
add_pool(or_l64[or_l64$rep %in% d7rows$rep, , drop = FALSE], "D7", "OR")
vdrows <- mine[mine$cell == "L64" & mine$job == "vd" & mine$arm %in% c("A0", "IT") & mine$has_da & mine$scenario == "E0" & mine$mask == "vd20", , drop = FALSE]
for (m in unique(vdrows$arm)) add_pool(vdrows[vdrows$arm == m, , drop = FALSE], "VD", m)
or_vd <- k188[k188$cell == "L64" & k188$arm == "OR" & k188$scenario == "E0" & k188$mask == "vd20", , drop = FALSE]
add_pool(or_vd[or_vd$rep %in% vdrows$rep, , drop = FALSE], "VD", "OR")
pool <- do.call(rbind, pool)
if (anyDuplicated(pool[c("cond", "scenario", "mask", "method", "rep")])) stop("KIT-293 scoring stops: a duplicate (condition, method, data set) in the pool")
# Nn's base condition has 40 data sets: pairs that involve Nn are formed on the common data sets by `merge` in orderRegime; Nn's own score is its mean on its 40
res <- scoreAll(pool)
for (rg in names(res$orders)) {
    utils::write.table(res$orders[[rg]]$score, file.path(out_dir, sprintf("ordering-%s.tsv", rg)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    utils::write.table(res$orders[[rg]]$pairs, file.path(out_dir, sprintf("pairs-%s.tsv", rg)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
for (nm in c("admissibility", "scaling", "sweeps", "q2", "q2_summary", "d7", "vd")) {
    utils::write.table(res[[nm]], file.path(out_dir, sprintf("%s.tsv", nm)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
utils::write.table(pool, file.path(out_dir, "pool.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("KIT-293 scoring: %d rows, %d data-set values, pool %d, orders %s\n", nrow(rows), nrow(mine), nrow(pool),
    paste(vapply(names(res$orders), function(rg) paste0(rg, ": ", paste(res$orders[[rg]]$order, collapse = ">")), ""), collapse = "; ")))

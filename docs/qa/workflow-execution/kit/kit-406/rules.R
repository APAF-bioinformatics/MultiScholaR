# KIT-406 pure helpers: seeds, share groups, the three-outcome reading, the paired bootstrap, binomial thinning, the yeast
# replicate match and the part C flag. Base R and stats only, so the self-test also runs before the package library exists.
# Nothing here is part of the package. The numbers and rules are those of tickets/kit/KIT-406.md (fixed before any run).

# --- seeds -------------------------------------------------------------------------------------------------------------------
# seed = 406000000 + 1000000 * kind + 1000 * n + i, with n < 1000 and 1 <= i < 1000 for every kind, so no two kinds, sizes or
# indices can meet (the sum of the three parts is unique). k347_unit_seed accepts only KIT-347's own kinds (lib.R:116-118).
#   kind 1 permutation (part A; n = 0; i = 1..200; part B at 50 per group re-uses i = 1..100 of these)
#   kind 2 group-size draw (n = 6, 10, 20; i = 1..100)                  -> which patients
#   kind 3 thinning (n = 6, 10, 20, 50; i of the unit it thins)         -> which genes, which direction, which fold change, the binomial draws
#   kind 4 yeast split (n = 21; i = 1..100)                             -> 21 against 21 of the 42 replicates
#   kind 5 yeast small draw (n = 6, 10; i = 1..100)                     -> which 2n replicates
#   kind 6 bootstrap (n = 0; i = the rule's number, one seed per rule; the 2,000 resamples are drawn in sequence from that one seed,
#          no resample is indexed by i)
#   kind 7 permutation of a drawn unit (n = 6, 10, 20; i = 1..100)      -> R1: not the draw's seed
#   kind 8 permutation of a drawn yeast unit (n = 6, 10; i = 1..100)    -> R1: not the draw's seed
K406_KINDS <- c(permutation = 1L, draw = 2L, thinning = 3L, yeast_split = 4L, yeast_draw = 5L, bootstrap = 6L, draw_perm = 7L, yeast_draw_perm = 8L)

k406_seed <- function(kind, n, i) {
    if (length(kind) != 1L || !kind %in% names(K406_KINDS)) stop("unknown KIT-406 seed kind ", kind)
    n <- as.numeric(n); i <- as.numeric(i)
    if (any(n < 0 | n >= 1000) || any(i < 1 | i >= 1000)) stop("KIT-406 seeds need 0 <= n < 1000 and 1 <= i < 1000")
    as.integer(406000000 + 1000000 * K406_KINDS[[kind]] + 1000 * n + i)
}

#' Every seed the counted run can use (the whole layout), one row each: kind, n, i, seed.
k406_all_seeds <- function() {
    one <- function(kind, ns, is) {
        g <- expand.grid(n = ns, i = is, KEEP.OUT.ATTRS = FALSE)
        data.frame(kind = kind, n = g$n, i = g$i, seed = vapply(seq_len(nrow(g)), function(k) k406_seed(kind, g$n[k], g$i[k]), 1L))
    }
    rbind(one("permutation", 0L, 1:200), one("draw", c(6L, 10L, 20L), 1:100), one("thinning", c(6L, 10L, 20L, 50L), 1:100),
        one("yeast_split", 21L, 1:100), one("yeast_draw", c(6L, 10L), 1:100), one("bootstrap", 0L, 1:12),
        one("draw_perm", c(6L, 10L, 20L), 1:100), one("yeast_draw_perm", c(6L, 10L), 1:100))
}

# --- share groups, the part C flag ------------------------------------------------------------------------------------------------
K406_SHARE_BREAKS <- c(0, 0.03, 0.05, 0.1, 0.2, 1)
#' The five share groups, right-closed: (0, 0.03], (0.03, 0.05], (0.05, 0.1], (0.1, 0.2], (0.2, 1].
k406_share_group <- function(share) as.integer(cut(share, K406_SHARE_BREAKS))

#' The part C flag: the gene's largest value is more than 10 times the mean of the others (strictly), on a genes x samples matrix.
k406_flag <- function(cp) {
    mx <- apply(cp, 1L, max)
    others <- (rowSums(cp) - mx) / (ncol(cp) - 1L)
    mx > 10 * others & mx > 0
}

#' Genes at BH < 0.05 of a table with gene and p (non-finite p are not tested).
k406_calls <- function(d, alpha = 0.05) {
    ok <- is.finite(d$p)
    d$gene[ok][stats::p.adjust(d$p[ok], "BH") < alpha]
}

# --- the three-outcome reading (Yardstick) ----------------------------------------------------------------------------------------
#' A threshold rule: met when the estimate meets the threshold and the interval lies wholly on that side; not met when the
#' estimate and the whole interval lie on the other side; not decided otherwise. side = "ge" (at least) or "le" (at most).
k406_outcome <- function(est, lo, hi, thr, side = "ge") {
    if (side == "ge") {
        if (est >= thr && lo >= thr) "met" else if (est < thr && hi < thr) "not met" else "not decided"
    } else {
        if (est <= thr && hi <= thr) "met" else if (est > thr && lo > thr) "not met" else "not decided"
    }
}
#' One step of "increases": met when the interval lies above 0, not met when it lies at or below 0, otherwise not decided.
k406_step_outcome <- function(lo, hi) if (lo > 0) "met" else if (hi <= 0) "not met" else "not decided"
#' "Within delta": met when the interval lies inside -delta to delta, not met when it lies wholly outside, otherwise not decided.
k406_within_outcome <- function(lo, hi, delta) if (lo >= -delta && hi <= delta) "met" else if (lo > delta || hi < -delta) "not met" else "not decided"
#' A rule with several clauses: met when every clause is met, not met when any clause is not met, otherwise not decided.
k406_combine <- function(outcomes) if (any(outcomes == "not met")) "not met" else if (all(outcomes == "met")) "met" else "not decided"

#' Percentile bootstrap over units. `stat(idx)` returns the statistic of the units idx (a paired statistic reads both tests at the
#' same idx). B = 2,000 resamples drawn in sequence from one seed.
k406_boot <- function(n_units, stat, seed, B = 2000L) {
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    est <- stat(seq_len(n_units))
    draws <- vapply(seq_len(B), function(b) stat(sample.int(n_units, n_units, replace = TRUE)), 0)
    q <- stats::quantile(draws, c(0.025, 0.975), names = FALSE)
    list(est = est, lo = q[[1L]], hi = q[[2L]])
}
#' Exact binomial interval of a count (A3, D1 and the B null limits at 50) and the limit qbinom(0.99, n, 0.05).
k406_binom_ci <- function(x, n) as.numeric(stats::binom.test(x, n)$conf.int)
k406_limit <- function(n) as.integer(stats::qbinom(0.99, n, 0.05))

# --- binomial thinning (Gerard 2020) ----------------------------------------------------------------------------------------------
#' Adds a known difference to a random 10% of the eligible genes of one unit: half up, half down, fold changes 1.25, 1.5 and 2 in
#' equal thirds. For an up gene the group not in `in_icu` is thinned, for a down gene the `in_icu` group; each count is kept with
#' probability 1 / FC. `counts` is the unit's whole genes x samples matrix (whole numbers), `eligible` the genes that pass the filter in
#' the unthinned unit. Returns the thinned matrix and one row per changed gene with the realised fold change (before / after, summed
#' over the thinned samples).
k406_thin <- function(counts, eligible, in_icu, seed, frac = 0.10, fcs = c(1.25, 1.5, 2)) {
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    m <- as.integer(round(frac * length(eligible)))
    genes <- eligible[sample.int(length(eligible), m)]
    dir <- sample(rep_len(c("up", "down"), m))
    fc <- sample(rep_len(fcs, m))
    out <- counts
    before <- after <- numeric(m)
    for (k in seq_len(m)) {
        j <- which(if (dir[k] == "up") !in_icu else in_icu)
        out[genes[k], j] <- stats::rbinom(length(j), size = counts[genes[k], j], prob = 1 / fc[k])
        before[k] <- sum(counts[genes[k], j]); after[k] <- sum(out[genes[k], j])
    }
    list(counts = out, changed = data.frame(gene = genes, dir = dir, fc = fc, before = before, after = after,
        realised_fc = ifelse(after > 0, before / after, NA_real_), stringsAsFactors = FALSE))
}

# --- the yeast replicates ---------------------------------------------------------------------------------------------------------
#' The archive's wild-type members left after the exclusion list, matched on `WT_repNN` (the list names end `.bam` or `.gbgout`, the
#' archive's members `.bam.gbgout`, so a file-name filter would silently exclude nothing). Stops unless exactly `expected` remain.
k406_yeast_members <- function(members, exclude_lines, expected = 42L) {
    key <- function(x) sub("^(WT_rep[0-9]+)_.*$", "\\1", x)
    wt <- grep("^WT_rep[0-9]+_", members, value = TRUE)
    excl <- unique(key(grep("^WT_rep[0-9]+_", exclude_lines, value = TRUE)))
    kept <- wt[!key(wt) %in% excl]
    if (length(kept) != expected) stop("KIT-406 STOP: ", length(kept), " wild-type replicates remain, expected ", expected)
    kept
}

# --- the self-test (fixed tables with known answers) -----------------------------------------------------------------------------
#' Returns a data.frame(check, ok, detail). `k347_seeds` / `k362_seeds` are the seed sets of the earlier runs (integer vectors) for the
#' non-overlap check; NULL skips that check.
k406_selftest <- function(k347_seeds = NULL, k362_seeds = NULL) {
    res <- list()
    add <- function(name, ok, detail = "") res[[length(res) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail), stringsAsFactors = FALSE)
    # three outcomes
    add("outcome: met", k406_outcome(0.2, 0.1, 0.3, 0.04) == "met")
    add("outcome: not met", k406_outcome(0.01, -0.01, 0.03, 0.04) == "not met")
    add("outcome: not decided (estimate meets, interval crosses)", k406_outcome(0.05, 0.0, 0.1, 0.04) == "not decided")
    add("outcome: not decided (estimate misses, interval crosses)", k406_outcome(0.03, 0.0, 0.1, 0.04) == "not decided")
    add("outcome: at most", k406_outcome(2, 1, 3, 5, "le") == "met" && k406_outcome(9, 7, 11, 5, "le") == "not met" && k406_outcome(5, 3, 8, 5, "le") == "not decided")
    add("step: above 0 met, at or below 0 not met, else not decided", k406_step_outcome(0.01, 0.2) == "met" && k406_step_outcome(-0.2, 0) == "not met" && k406_step_outcome(-0.1, 0.1) == "not decided")
    add("within: inside met, wholly outside not met, else not decided", k406_within_outcome(-0.01, 0.01, 0.02) == "met" && k406_within_outcome(0.03, 0.05, 0.02) == "not met" &&
        k406_within_outcome(-0.01, 0.03, 0.02) == "not decided")
    add("several clauses: all met -> met; any not met -> not met; else not decided",
        k406_combine(c("met", "met")) == "met" && k406_combine(c("met", "not decided", "not met")) == "not met" && k406_combine(c("met", "not decided")) == "not decided")
    # paired bootstrap on known tables
    d_met <- rep(0.1, 50); d_not <- rep(0, 50); d_mix <- c(rep(0.1, 25), rep(0, 25))
    bm <- k406_boot(50L, function(ix) mean(d_met[ix]), 1L); bn <- k406_boot(50L, function(ix) mean(d_not[ix]), 1L); bx <- k406_boot(50L, function(ix) mean(d_mix[ix]), 1L)
    add("bootstrap: a known met case", k406_outcome(bm$est, bm$lo, bm$hi, 0.04) == "met", sprintf("%.3f [%.3f, %.3f]", bm$est, bm$lo, bm$hi))
    add("bootstrap: a known not met case", k406_outcome(bn$est, bn$lo, bn$hi, 0.04) == "not met", sprintf("%.3f [%.3f, %.3f]", bn$est, bn$lo, bn$hi))
    add("bootstrap: a known not decided case", k406_outcome(bx$est, bx$lo, bx$hi, 0.05) == "not decided", sprintf("%.3f [%.3f, %.3f]", bx$est, bx$lo, bx$hi))
    d2 <- rep(c(2, 0), 50); b2 <- k406_boot(100L, function(ix) mean(d2[ix]), 7L); b2b <- k406_boot(100L, function(ix) mean(d2[ix]), 7L)
    add("bootstrap: mean of 100 values of 0 and 2 has an interval near 1 +/- 0.2 and the same seed gives the same interval",
        b2$est == 1 && b2$lo > 0.75 && b2$lo < 0.88 && b2$hi > 1.12 && b2$hi < 1.25 && identical(unlist(b2), unlist(b2b)), sprintf("[%.3f, %.3f]", b2$lo, b2$hi))
    # exact binomial and the limits
    add("limits: 11 of 100, 18 of 200, qbinom(0.99, n, 0.05)", k406_limit(100) == 11L && k406_limit(200) == 18L && k406_limit(300) == 24L)
    ci <- k406_binom_ci(2, 100)
    add("exact interval of 2 of 100 is 0.2% to 7.0%", abs(ci[1] - 0.0024) < 0.0005 && abs(ci[2] - 0.0704) < 0.0005, sprintf("%.4f to %.4f", ci[1], ci[2]))
    # share groups from stored shares (right-closed)
    sh <- c(0.0299, 0.03, 0.0300001, 0.05, 0.0500001, 0.1, 0.2, 0.2000001, 1)
    add("share groups are right-closed (0.03 in group 1, 0.05 in 2, 0.1 in 3, 0.2 in 4, 1 in 5)", identical(k406_share_group(sh), c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 5L, 5L)))
    # the flag
    cp <- rbind(c(100, 1, 1, 1), c(5, 5, 5, 5), c(10, 1, 1, 1), c(1, 0, 0, 0), c(0, 0, 0, 0))
    add("flag: largest over the mean of the others strictly above 10", identical(k406_flag(cp), c(TRUE, FALSE, FALSE, TRUE, FALSE)))
    # thinning on a toy matrix
    set.seed(1)
    toy <- matrix(stats::rpois(300 * 10, 50), nrow = 300, dimnames = list(paste0("g", 1:300), paste0("s", 1:10)))
    storage.mode(toy) <- "double"
    elig <- paste0("g", 1:250); icu <- rep(c(TRUE, FALSE), each = 5)
    th <- k406_thin(toy, elig, icu, 123L); th2 <- k406_thin(toy, elig, icu, 123L)
    ch <- th$changed
    others_same <- all(th$counts[setdiff(rownames(toy), ch$gene), ] == toy[setdiff(rownames(toy), ch$gene), ])
    thinned_ok <- all(vapply(seq_len(nrow(ch)), function(k) { j <- if (ch$dir[k] == "up") !icu else icu
        all(th$counts[ch$gene[k], !j] == toy[ch$gene[k], !j]) && all(th$counts[ch$gene[k], j] <= toy[ch$gene[k], j]) }, NA))
    add("thinning: counts stay whole and non-negative, never rise", all(th$counts == round(th$counts)) && all(th$counts >= 0) && all(th$counts <= toy))
    add("thinning: 10% of the eligible genes change, half up and half down, fold changes in equal thirds",
        nrow(ch) == 25L && sum(ch$dir == "up") == 13L && sum(ch$dir == "down") == 12L && diff(range(table(ch$fc))) <= 1L && all(ch$gene %in% elig) && !anyDuplicated(ch$gene),
        paste(table(ch$fc), collapse = "/"))
    add("thinning: only the thinned group of a changed gene changes; other genes are untouched; the same seed gives the same table", others_same && thinned_ok && identical(th$counts, th2$counts))
    add("thinning: the realised fold change is near the declared one", is.finite(mean(ch$realised_fc, na.rm = TRUE)) && all(abs(ch$realised_fc / ch$fc - 1) < 0.35, na.rm = TRUE),
        sprintf("median realised/declared %.3f", stats::median(ch$realised_fc / ch$fc, na.rm = TRUE)))
    # the yeast match
    mem <- sprintf("WT_rep%02d_MID%d_allLanes_tophat2.0.5.bam.gbgout", 1:48, 1:48)
    ex <- c(sprintf("WT_rep%02d_MID%d_allLanes_tophat2.0.5.bam", c(21, 22, 25, 28, 34, 36), c(21, 22, 25, 28, 34, 36)),
        sprintf("WT_rep%02d_MID%d_allLanes_tophat2.0.5.gbgout", c(21, 22, 25, 28, 34, 36), c(21, 22, 25, 28, 34, 36)), "Snf2_rep06_MID80_allLanes_tophat2.0.5.bam")
    kept <- tryCatch(k406_yeast_members(mem, ex), error = function(e) character())
    add("yeast: matching on WT_repNN leaves 42 of 48, and a file-name filter would have removed none", length(kept) == 42L && !any(c(21, 22, 25, 28, 34, 36) %in% as.integer(sub("^WT_rep([0-9]+)_.*$", "\\1", kept))) && sum(mem %in% ex) == 0L)
    add("yeast: a count other than 42 stops", inherits(tryCatch(k406_yeast_members(mem[1:40], ex), error = function(e) e), "error"))
    # seeds
    sd <- k406_all_seeds()
    add("seeds: all distinct, all below 2^31 - 1, every n < 1000 and i < 1000", !anyDuplicated(sd$seed) && all(sd$seed < 2147483647) && all(sd$seed >= 407000000) && all(sd$n < 1000) && all(sd$i < 1000),
        paste(nrow(sd), "seeds,", min(sd$seed), "to", max(sd$seed)))
    add("seeds: the draw and its permutation (R1) and the draw and its thinning use different seeds", !any(sd$seed[sd$kind == "draw"] %in% sd$seed[sd$kind %in% c("draw_perm", "thinning")]) &&
        !any(sd$seed[sd$kind == "yeast_draw"] %in% sd$seed[sd$kind == "yeast_draw_perm"]))
    add("seeds: the bootstrap seeds are one per rule and no resample is indexed by i (12 seeds, n = 0)", sum(sd$kind == "bootstrap") == 12L && all(sd$n[sd$kind == "bootstrap"] == 0L))
    if (!is.null(k347_seeds)) add("seeds: none inside KIT-347's seeds (every kind, n 0..50, index 1..999)", !any(sd$seed %in% k347_seeds), paste(length(k347_seeds), "KIT-347 seeds checked"))
    if (!is.null(k362_seeds)) add("seeds: none inside KIT-362's seeds (every kind, n 0..50, index 1..999)", !any(sd$seed %in% k362_seeds), paste(length(k362_seeds), "KIT-362 seeds checked"))
    do.call(rbind, res)
}

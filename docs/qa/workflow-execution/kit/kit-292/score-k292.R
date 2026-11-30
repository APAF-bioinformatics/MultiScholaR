# KIT-292 (VAL-450, VAL-453): the scoring, run once on a runner over the committed rows (sections 6, 7 and 8 of the ticket). DERIVED from
# score-k188.R (sections 5.5 to 5.7 and 38.2): its estimands (S1 = null p < 0.05, S3 = the false discovery proportion pooled over the data set's
# families, power) and its classification words are used as they are; everything else is new, because KIT-292 has its own jobs and arms.
# Evidence code under docs/qa: no package code. A defect found after scoring is fixed once, in a dated section, and all rows re-scored once (11.6).
#
# Usage:
#   Rscript score-k292.R selftest <out dir>                          X6: the scorer on constructed values, one case per class of 6.3 and 6.5
#   Rscript score-k292.R <rows dir> <KIT-188 rows dir> <out dir>      the scoring: the rows of B1, B2 and B3 (jobs b1, b13, b2, b3e, b3n; the
#                                                                     mechanism tables mech-*.tsv.gz are read from the same directory)
# Writes: x1.tsv (the replay of KIT-188's NO and OR rows), checks-scoring.tsv (X3, X4), b2.tsv, b3.tsv, observables.tsv, dataset.tsv.
#
# Rules (fixed before any counted run; ticket 6.3, 6.5):
#   family       13 = 1 (B2) + 6 (B3, FDP excess over the oracle) + 6 (B3, S1 at N0); level 0.025 / 13 one-sided
#   B2           per data set w = FDP(I) - 0.5 FDP(A0) - 0.5 FDP(OR); t interval on mean(w); "less than half" when the lower limit is above 0,
#                "at least half" when the upper limit is below 0, else "not resolved"; rho = (A0 - I) / (A0 - OR) with its Fieller interval
#   B3 (i)       the paired FDP excess over OR at E0 none: meets = the one-sided 97.5 % upper limit below 0.025; fails = the Bonferroni lower limit
#                at or above 0.025; else not determined
#   B3 (ii)      S1 at N0 none (KIT-188's rule, edge 0.075): the same words, on the arm's own S1
#   an arm       "avoids the excess" when (i) and (ii) both meet; "a trade" when (i) meets and (ii) fails; "does not avoid the excess" when (i) fails;
#                otherwise "not determined"
options(warnPartialMatchDollar = TRUE)
globalCallingHandlers(warning = function(w) {
    if (grepl("partial match of", tolower(conditionMessage(w)), fixed = TRUE)) stop(paste("partial-match guard:", conditionMessage(w)), call. = FALSE)
})
args <- commandArgs(TRUE)

FAMILY <- 13
EDGE_FDP <- 0.025
EDGE_S1 <- 0.075
num <- function(x) suppressWarnings(as.numeric(x))

# ---- the classification rules (used by the counted scoring and by X6) ------------------------------------------------------------
#' One-sided limits of the mean of `v`: the 97.5 % upper limit (meets) and the Bonferroni lower limit at the family's level (fails).
limitsOf <- function(v, family = FAMILY) {
    v <- v[is.finite(v)]
    n <- length(v)
    if (n < 2L) return(list(n = n, mean = if (n) mean(v) else NA_real_, se = NA_real_, upper = NA_real_, lower_bonf = NA_real_))
    se <- stats::sd(v) / sqrt(n)
    list(n = n, mean = mean(v), se = se, upper = mean(v) + stats::qt(0.975, n - 1L) * se,
        lower_bonf = mean(v) - stats::qt(1 - 0.025 / family, n - 1L) * se)
}
classAgainst <- function(v, edge, family = FAMILY) {
    l <- limitsOf(v, family)
    if (!is.finite(l$upper)) return("not determined")
    if (l$upper < edge) "meets" else if (l$lower_bonf >= edge) "fails" else "not determined"
}
armWord <- function(fdp_class, s1_class) {
    if (identical(fdp_class, "meets") && identical(s1_class, "meets")) "avoids the excess"
    else if (identical(fdp_class, "meets") && identical(s1_class, "fails")) "a trade"
    else if (identical(fdp_class, "fails")) "does not avoid the excess"
    else "not determined"
}
#' B2 (6.3): `a0`, `i` and `o` are the per-data-set FDPs of A0, I and the oracle, on the same data sets.
classB2 <- function(a0, i, o, family = FAMILY) {
    ok <- is.finite(a0) & is.finite(i) & is.finite(o)
    a0 <- a0[ok]
    i <- i[ok]
    o <- o[ok]
    n <- length(a0)
    w <- i - 0.5 * a0 - 0.5 * o
    tc <- stats::qt(1 - 0.025 / family, n - 1L)
    se <- stats::sd(w) / sqrt(n)
    lower <- mean(w) - tc * se
    upper <- mean(w) + tc * se
    class <- if (lower > 0) "less than half" else if (upper < 0) "at least half" else "not resolved"
    # rho = (A0 - I) / (A0 - OR), the drop-one share with loess on; its Fieller interval at the same critical value
    a <- a0 - i
    b <- a0 - o
    ma <- mean(a)
    mb <- mean(b)
    va <- stats::var(a)
    vb <- stats::var(b)
    cab <- stats::cov(a, b)
    qa <- mb^2 - tc^2 * vb / n
    qb <- -2 * (ma * mb - tc^2 * cab / n)
    qc <- ma^2 - tc^2 * va / n
    disc <- qb^2 - 4 * qa * qc
    fieller <- if (qa > 0 && disc >= 0) c((-qb - sqrt(disc)) / (2 * qa), (-qb + sqrt(disc)) / (2 * qa)) else c(NA_real_, NA_real_)
    list(n = n, mean_a0 = mean(a0), mean_i = mean(i), mean_or = mean(o), D = mean(a0) - mean(o), mean_w = mean(w), se_w = se, t_crit = tc,
        lower = lower, upper = upper, class = class, rho = ma / mb, fieller_lower = fieller[[1L]], fieller_upper = fieller[[2L]])
}

# ---- X6: the scorer on constructed values, one case per class of 6.3 and 6.5 ----------------------------------------------------------
runSelftest <- function(out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    cases <- list()
    add <- function(case, expected, got) cases[[length(cases) + 1L]] <<- data.frame(case = case, expected = expected, got = got, pass = identical(expected, got),
        stringsAsFactors = FALSE)
    alt <- function(centre, half, n) centre + rep(c(-half, half), length.out = n)
    # B2: n = 100 data sets; A0 0.10, OR 0.05 (D = 0.05), I the share of the excess left
    a0 <- alt(0.10, 0.01, 100)
    o <- alt(0.05, 0.01, 100)
    add("B2 less than half (I = 0.09: w = 0.015 throughout)", "less than half", classB2(a0, alt(0.09, 0.01, 100), o)$class)
    add("B2 at least half (I = 0.055: w = -0.02 throughout)", "at least half", classB2(a0, alt(0.055, 0.01, 100), o)$class)
    add("B2 not resolved (I = 0.075, rho = 0.5, noisy)", "not resolved", classB2(a0, alt(0.075, 0.05, 100), o)$class)
    r <- classB2(a0, 0.075 + rep(c(-0.01, 0.01, 0.02, -0.02), length.out = 100), o)
    add("B2 rho point (0.5)", "TRUE", as.character(abs(r$rho - 0.5) < 1e-9))
    add("B2 Fieller interval contains rho", "TRUE", as.character(is.finite(r$fieller_lower) && r$fieller_lower <= r$rho && r$rho <= r$fieller_upper))
    # B3 (i): the paired excess over OR, edge 0.025, n = 100
    add("B3 FDP excess meets (0.005 +- 0.001)", "meets", classAgainst(alt(0.005, 0.001, 100), EDGE_FDP))
    add("B3 FDP excess fails (0.06 +- 0.01)", "fails", classAgainst(alt(0.06, 0.01, 100), EDGE_FDP))
    add("B3 FDP excess not determined (0.025 +- 0.02)", "not determined", classAgainst(alt(0.025, 0.02, 100), EDGE_FDP))
    # B3 (ii): S1 at N0, edge 0.075, n = 25
    add("B3 S1 meets (0.05 +- 0.005)", "meets", classAgainst(alt(0.05, 0.005, 25), EDGE_S1))
    add("B3 S1 fails (0.12 +- 0.005)", "fails", classAgainst(alt(0.12, 0.005, 25), EDGE_S1))
    add("B3 S1 not determined (0.075 +- 0.01)", "not determined", classAgainst(alt(0.075, 0.01, 25), EDGE_S1))
    # the arm's word
    add("arm avoids the excess", "avoids the excess", armWord("meets", "meets"))
    add("arm a trade", "a trade", armWord("meets", "fails"))
    add("arm does not avoid the excess", "does not avoid the excess", armWord("fails", "meets"))
    add("arm not determined (FDP meets, S1 not determined)", "not determined", armWord("meets", "not determined"))
    add("arm not determined (FDP not determined)", "not determined", armWord("not determined", "meets"))
    out <- do.call(rbind, cases)
    utils::write.table(out, file.path(out_dir, "x6.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("KIT-292 X6: %d of %d cases pass\n", sum(out$pass), nrow(out)))
    if (!all(out$pass)) {
        print(out[!out$pass, ])
        quit(save = "no", status = 1L)
    }
    quit(save = "no", status = 0L)
}
if (length(args) >= 1L && identical(args[[1L]], "selftest")) {
    stopifnot(length(args) >= 2L)
    runSelftest(args[[2L]])
}

# ---- the counted scoring ---------------------------------------------------------------------------------------------------------
stopifnot(length(args) >= 3L)
rows_dir <- args[[1L]]
rows188_dir <- args[[2L]]
out_dir <- args[[3L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
readTable <- function(f) utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")
files <- list.files(rows_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
files <- files[!startsWith(basename(files), "mech-")]
stopifnot(length(files) > 0L)
rows <- do.call(rbind, lapply(files, readTable))
if ("smoke" %in% names(rows) && any(rows$smoke %in% "1")) stop("KIT-292 scoring refuses: an input carries the smoke flag")
if (any(grepl("partial-match guard", rows$class, fixed = TRUE))) stop("KIT-292 scoring stops: a partial-match guard stop (an instrument defect, VAL-54)")
numeric_columns <- c("rep", "n_T", "n_tested", "lost", "n_null", "null_p05", "null_p01", "calls", "false_calls", "true_calls", "n_planted", "samples_removed")
for (column in numeric_columns) rows[[column]] <- num(rows[[column]])
instrument <- rows$status %in% "instrument" | as.character(rows$itsd_ok) %in% "FALSE" | as.character(rows$norm_ok) %in% "FALSE"
if (any(instrument)) stop(sprintf("KIT-292 scoring stops: %d row(s) are instrument failures (status instrument, itsd_ok or norm_ok FALSE); first %s", sum(instrument),
    paste(utils::head(unique(paste(rows$job, rows$cell, rows$rep, rows$arm, rows$class)[instrument]), 3L), collapse = " | ")))
if (any(rows$arm %in% "unit")) stop(sprintf("KIT-292 scoring stops: %d unit row(s) (a unit ended without rows: re-sent under VAL-54, not scored around)", sum(rows$arm %in% "unit")))
# BR1-02 (dated 2026-12-01, declared scorer diff, no rule change): a data set run in two jobs would be pooled silently by perDataSet, which keys on
# (cell, scenario, mask, rep, arm) and not on the job; any duplicate row stops scoring (request ranges are exact)
dup_key <- do.call(paste, rows[c("cell", "scenario", "mask", "rep", "arm", "assay", "contrast", "scoreset")])
if (anyDuplicated(dup_key)) stop(sprintf("KIT-292 scoring stops: %d duplicate (cell, scenario, mask, rep, arm, assay, contrast, scoreset) row(s), first %s: a data set was run in two jobs",
    sum(duplicated(dup_key)), dup_key[duplicated(dup_key)][[1L]]))
rows <- rows[rows$scoreset %in% "T", , drop = FALSE]

# X3 and X4 on every run data set (8): no sample removed, nothing lost, every journey reached the DA
checks <- list()
journey_key <- c("job", "cell", "scenario", "mask", "rep", "arm")
x34 <- do.call(rbind, lapply(split(rows, rows[journey_key], drop = TRUE), function(x) data.frame(x[1L, journey_key],
    samples_removed = max(x$samples_removed, na.rm = TRUE), one_assay = any(nzchar(ifelse(is.na(x$corr_removed_one_assay), "", x$corr_removed_one_assay))),
    lost = sum(x$lost, na.rm = TRUE), status = paste(sort(unique(x$status)), collapse = "+"), seconds = num(x$seconds[[1L]]), stringsAsFactors = FALSE)))
B3_ARMS <- c("Qn", "Sc", "IT", "MC")
# X3: a stop for every arm except B3's, which are reported (IR1-03: a sample removed under an alternative normalisation is part of that alternative)
x3_stop <- !x34$arm %in% B3_ARMS
checks$X3 <- data.frame(check = "X3", journeys = sum(x3_stop), failing = sum((x34$samples_removed != 0 | x34$one_assay)[x3_stop]), reported = FALSE, stringsAsFactors = FALSE)
checks$X3_B3 <- data.frame(check = "X3_B3 (reported)", journeys = sum(!x3_stop), failing = sum((x34$samples_removed != 0 | x34$one_assay)[!x3_stop]), reported = TRUE,
    stringsAsFactors = FALSE)
# X4 (set form, Amendment 1): the tested sets are compared in the sim (checks-*.tsv); here every arm's per-family `lost` equals A0's of the unit and every journey is ok
fam_key <- c("job", "cell", "scenario", "mask", "rep", "assay", "contrast")
a0_lost <- rows[rows$arm == "A0", c(fam_key, "lost")]
names(a0_lost)[names(a0_lost) == "lost"] <- "lost_a0"
x4 <- merge(rows[c(fam_key, "arm", "lost", "status")], a0_lost, by = fam_key)
checks$X4 <- data.frame(check = "X4", journeys = nrow(x4), failing = sum(x4$lost != x4$lost_a0 | x4$status != "ok"), reported = FALSE, stringsAsFactors = FALSE)
checks <- do.call(rbind, checks)
checks$pass <- checks$failing == 0L
utils::write.table(checks, file.path(out_dir, "checks-scoring.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(x34, file.path(out_dir, "journeys.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
if (any(!checks$pass & !checks$reported)) stop(sprintf("KIT-292 scoring stops: %s failed (an instrument failure: reported, nothing is scored around it)", paste(checks$check[!checks$pass & !checks$reported], collapse = ", ")))

#' Per data set, arm, scenario and mask: S1 (pooled), S3 = the false discovery proportion (pooled over the families), power.
perDataSet <- function(x) {
    pooled <- function(a, b) if (sum(b, na.rm = TRUE) > 0) sum(a, na.rm = TRUE) / sum(b, na.rm = TRUE) else NA_real_
    key <- c("cell", "scenario", "mask", "rep", "arm")
    do.call(rbind, lapply(split(x, x[key], drop = TRUE), function(g) data.frame(g[1L, key],
        S1 = pooled(g$null_p05 * g$n_null, g$n_null), S3 = if (sum(g$calls, na.rm = TRUE) > 0) sum(g$false_calls, na.rm = TRUE) / sum(g$calls, na.rm = TRUE) else 0,
        power = pooled(g$true_calls, g$n_planted), has_da = !any(g$status %in% c("crashed", "refused", "no_da", "not_run")), stringsAsFactors = FALSE)))
}
mine <- perDataSet(rows)
rownames(mine) <- NULL
utils::write.table(mine, file.path(out_dir, "dataset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# KIT-188's deciding rows of the two cells at the data sets read here: the oracle's (B2, B3) and the NO rows (X1)
read188 <- function(cell) {
    all <- list.files(rows188_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
    all <- all[grepl("deciding", all, fixed = TRUE) & grepl(sprintf("(^|/)(l|part)-%s-", cell), all)]
    x <- do.call(rbind, lapply(all, function(f) {
        t <- readTable(f)
        t[t$job %in% "deciding" & t$cell == cell & t$scoreset %in% "T" & t$arm %in% c("NO", "OR"), , drop = FALSE]
    }))
    for (column in numeric_columns) x[[column]] <- num(x[[column]])
    x
}
k188 <- lapply(stats::setNames(unique(rows$cell), unique(rows$cell)), read188)
k188_ds <- do.call(rbind, lapply(k188, perDataSet))
rownames(k188_ds) <- NULL
or188 <- k188_ds[k188_ds$arm == "OR", , drop = FALSE]
# X4 in B2: OR comes from KIT-188's rows (counts only): its per-family `lost` equals A0's of the same family
if ("L64" %in% names(k188)) {
    o <- k188[["L64"]]
    o <- o[o$arm == "OR" & o$scenario == "E0" & o$mask == "vd20", c("rep", "assay", "contrast", "lost")]
    names(o)[names(o) == "lost"] <- "lost_or"
    a <- rows[rows$arm == "A0" & rows$job == "b2" & rows$cell == "L64", c("rep", "assay", "contrast", "lost")]
    if (nrow(a)) {
        m <- merge(a, o, by = c("rep", "assay", "contrast"))
        pass <- nrow(m) == nrow(a) && all(m$lost == m$lost_or)
        utils::write.table(data.frame(check = "X4_B2_OR", families = nrow(a), compared = nrow(m), failing = sum(m$lost != m$lost_or), pass = pass),
            file.path(out_dir, "x4-b2-or.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        if (!pass) stop("KIT-292 scoring stops: X4 in B2 failed (OR's per-family lost differs from A0's: an instrument failure)")
    }
}

# X1 (8): A0 against KIT-188's NO rows and, where the arm was run, OR against KIT-188's OR rows, on the written columns except those
# E5_DROP names (score-k188.R:88-89), the arm name and the job
DROP <- c("job", "seconds", "warnings", "warning_classes", "smoke", "arm", "n_common", "s5", "gross1_common", "or_gross1_common", "mamp_sigma_min", "mamp_e_max",
    "mamp_planted_share", "mamp_slope", "mamp_cf_n", "mamp_cf_singular", "mamp_cf_log10kappa", "mdf_null05", "mdf_null05_reduced", "mdf_df_le_k", "mdf_tested")
x1 <- list()
for (cell in names(k188)) for (pair in list(c("A0", "NO"), c("OR", "OR"))) {
    a <- rows[rows$cell == cell & rows$arm == pair[[1L]] & rows$job %in% c("b1", "b13", "b2") & rows$scenario == "E0", , drop = FALSE]
    b <- k188[[cell]][k188[[cell]]$arm == pair[[2L]] & k188[[cell]]$scenario == "E0", , drop = FALSE]
    if (!nrow(a)) next
    key <- c("scenario", "mask", "rep", "assay", "contrast")
    ka <- do.call(paste, a[key])
    kb <- do.call(paste, b[key])
    b <- b[kb %in% ka, , drop = FALSE]
    a <- a[ka %in% do.call(paste, b[key]), , drop = FALSE]
    a <- a[do.call(order, a[key]), , drop = FALSE]
    b <- b[do.call(order, b[key]), , drop = FALSE]
    columns <- setdiff(intersect(names(a), names(b)), DROP)
    cols_a <- lapply(columns, function(cn) as.character(a[[cn]]))
    cols_b <- lapply(columns, function(cn) as.character(b[[cn]]))
    differ <- vapply(seq_along(columns), function(i) sum(is.na(cols_a[[i]]) != is.na(cols_b[[i]]) | (!is.na(cols_a[[i]]) & !is.na(cols_b[[i]]) & cols_a[[i]] != cols_b[[i]])), 0L)
    x1[[length(x1) + 1L]] <- data.frame(cell = cell, arm = pair[[1L]], against = paste("KIT-188", pair[[2L]]), rows_compared = nrow(a), rows_k188 = sum(kb %in% ka),
        columns = length(columns), columns_differ = sum(differ > 0L), differ = paste(columns[differ > 0L], collapse = ","), pass = nrow(a) > 0L && !any(differ > 0L),
        stringsAsFactors = FALSE)
}
if (length(x1)) {
    x1 <- do.call(rbind, x1)
    utils::write.table(x1, file.path(out_dir, "x1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    if (any(!x1$pass)) stop("KIT-292 scoring stops: X1 failed (the replay differs from KIT-188's rows: returned to the owner, nothing is scored around it)")
}

# ---- B2 (6.3): L64, E0, VD 20 %, data sets 1 to 100 -------------------------------------------------------------------------------
b2_a0 <- mine[mine$cell == "L64" & mine$arm == "A0" & mine$mask == "vd20" & mine$scenario == "E0", ]
b2_i <- mine[mine$cell == "L64" & mine$arm == "I" & mine$mask == "vd20" & mine$scenario == "E0", ]
b2_or <- or188[or188$cell == "L64" & or188$mask == "vd20" & or188$scenario == "E0", ]
if (nrow(b2_a0)) {
    reps <- Reduce(intersect, list(b2_a0$rep, b2_i$rep, b2_or$rep))
    pick <- function(x) x$S3[match(reps, x$rep)]
    r <- classB2(pick(b2_a0), pick(b2_i), pick(b2_or))
    utils::write.table(data.frame(r), file.path(out_dir, "b2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---- B3 (6.5): per cell and arm -----------------------------------------------------------------------------------------------------
b3 <- list()
for (cell in names(k188)) for (arm in c("Qn", "Sc", "IT", "MC")) {
    e0 <- mine[mine$cell == cell & mine$arm == arm & mine$scenario == "E0" & mine$mask == "none", ]
    n0 <- mine[mine$cell == cell & mine$arm == arm & mine$scenario == "N0" & mine$mask == "none", ]
    if (!nrow(e0) && !nrow(n0)) next
    o <- or188[or188$cell == cell & or188$scenario == "E0" & or188$mask == "none", ]
    d <- merge(e0[e0$has_da, c("rep", "S3", "power")], o[c("rep", "S3", "power")], by = "rep", suffixes = c("", "_or"))
    fdp_class <- classAgainst(d$S3 - d$S3_or, EDGE_FDP)
    s1_class <- classAgainst(n0$S1[n0$has_da], EDGE_S1)
    lf <- limitsOf(d$S3 - d$S3_or)
    ls <- limitsOf(n0$S1[n0$has_da])
    b3[[length(b3) + 1L]] <- data.frame(cell = cell, arm = arm, n_fdp = lf$n, fdp_excess = lf$mean, fdp_upper = lf$upper, fdp_lower_bonf = lf$lower_bonf,
        fdp_class = fdp_class, n_s1 = ls$n, s1 = ls$mean, s1_upper = ls$upper, s1_lower_bonf = ls$lower_bonf, s1_class = s1_class,
        power = mean(d$power), power_or = mean(d$power_or), word = armWord(fdp_class, s1_class), stringsAsFactors = FALSE)
}
if (length(b3)) utils::write.table(do.call(rbind, b3), file.path(out_dir, "b3.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- the mechanism observables (section 4; reported, never deciding): the mechanism tables of B1, data sets 1 to 20, E0 none --------------------
mech_files <- list.files(rows_dir, pattern = "^mech-.*\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
if (length(mech_files)) {
    mech <- do.call(rbind, lapply(mech_files, readTable))
    for (column in c("rep", "logFC", "t", "p", "theta", "mean_log2", "sigma2_true")) mech[[column]] <- num(mech[[column]])
    mech <- mech[mech$scenario == "E0" & mech$mask == "none", , drop = FALSE]
    # the unscaled variance of a two-group contrast at mask none: 1 / n_group + 1 / n_A (L64 32 per group, M168 42 per group, contrast against group A)
    per_group <- c(L64 = 32, M168 = 42)
    window <- function(x, i, span = 0.7) {
        d <- abs(x - x[[i]])
        h <- sort(d)[ceiling(span * length(x))]
        w <- ifelse(d < h, (1 - (d / h)^3)^3, 0)
        w
    }
    obs <- do.call(rbind, lapply(split(mech, mech[c("cell", "rep", "arm", "assay", "contrast")], drop = TRUE), function(g) {
        g <- g[is.finite(g$logFC) & is.finite(g$mean_log2), , drop = FALSE]
        null <- g$theta == 0
        if (sum(null) < 10L) return(NULL)
        weights <- vapply(which(null), function(i) {
            w <- window(g$mean_log2, i)
            sum(w * g$theta) / sum(w)
        }, 0)
        v <- 2 / per_group[[g$cell[[1L]]]]
        nul <- g[null, , drop = FALSE]
        ordered <- nul[order(nul$mean_log2), ]
        data.frame(g[1L, c("cell", "rep", "arm", "assay", "contrast")], n_null = nrow(nul),
            slope_on_mean = unname(stats::coef(stats::lm(logFC ~ mean_log2, data = nul))[[2L]]),
            slope_on_neighbour_effects = unname(stats::coef(stats::lm(nul$logFC ~ weights))[[2L]]),
            s2_over_true = mean(((nul$logFC / nul$t)^2 / v) / nul$sigma2_true, na.rm = TRUE),
            t_mean = mean(nul$t), t_sd = stats::sd(nul$t), t_lag1 = if (nrow(ordered) > 3L) stats::cor(utils::head(ordered$t, -1L), utils::tail(ordered$t, -1L)) else NA_real_,
            stringsAsFactors = FALSE)
    }))
    if (!is.null(obs)) {
        utils::write.table(obs, file.path(out_dir, "observables-by-dataset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        cols <- c("slope_on_mean", "slope_on_neighbour_effects", "s2_over_true", "t_mean", "t_sd", "t_lag1")
        summary <- do.call(rbind, lapply(split(obs, obs[c("cell", "arm")], drop = TRUE), function(g) {
            data.frame(g[1L, c("cell", "arm")], families = nrow(g), as.list(stats::setNames(vapply(cols, function(cn) mean(g[[cn]], na.rm = TRUE), 0), cols)),
                stringsAsFactors = FALSE)
        }))
        utils::write.table(summary, file.path(out_dir, "observables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    }
}
cat(sprintf("KIT-292 scoring: %d rows, %d data-set values, B2 %s, B3 %d arm(s)\n", nrow(rows), nrow(mine), if (nrow(b2_a0)) "scored" else "not run", length(b3)))

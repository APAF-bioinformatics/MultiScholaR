#!/usr/bin/env Rscript
# KIT-303 stage 3: the scorer. Reads the counted rows (rows303-*.tsv.gz, priors303-*.tsv.gz of sim-k303.R; runs303-*, proteins303-* of
# sim-k303-limpa.R) and writes the per-cell decision table (the input of the owner's choice Q3) and the judgement of the committed
# predictions. Evidence code under docs/qa: no package code. Reading rules are KIT-185 5.7 as KIT-303 7.2 fixes them (the owner's D1 bands):
# contrast = arm minus oracle (corr O, test T0) on the same cell, replicate and mask, larger = worse; FDP and null rate: material +0.010,
# serious +0.025; power as a loss (oracle minus arm): material 0.02, serious 0.10; "no material effect" when the one-sided 95 % upper limit is
# below the material edge; "serious" when the Bonferroni lower limit (family 180) is at or above the serious edge; "material" when at or
# above the material edge and not serious; otherwise "not determined". FDP is "not determinable" where 1.645 sd / sqrt(R) exceeds 0.010.
# Usage: Rscript score-k303.R <rows dir> <out dir>      Rscript score-k303.R --selftest <out dir>
args <- commandArgs(TRUE)
FAMILY <- 180L
DECIDING_CELLS <- c("P0", "P1", "P2", "P3", "L2", "M2")
BANDS <- list(fdp = c(0.010, 0.025), null_rate = c(0.010, 0.025), power_loss = c(0.02, 0.10))
summ <- function(x) {
    x <- unname(x[is.finite(x)])   # unnamed: a named single value gave 'mean.<name>' and broke d[["mean"]] (the proof's first send)
    n <- length(x)
    if (n < 2L) return(c(n = n, mean = if (n) x else NA_real_, sd = NA_real_, mcse = NA_real_, upper95 = NA_real_, lower_bonf = NA_real_))
    m <- mean(x); s <- stats::sd(x); se <- s / sqrt(n)
    c(n = n, mean = m, sd = s, mcse = se, upper95 = m + stats::qt(0.95, n - 1L) * se, lower_bonf = m - stats::qt(1 - 0.05 / FAMILY, n - 1L) * se)
}
classify <- function(s, band, determinable = TRUE) {
    if (!determinable) return("not determinable")
    if (is.na(s[["upper95"]])) return("no data")
    if (s[["upper95"]] < band[[1L]]) return("no material effect")
    if (s[["lower_bonf"]] >= band[[2L]]) return("serious")
    if (s[["lower_bonf"]] >= band[[1L]]) return("material")
    "not determined"
}
readGz <- function(files) do.call(rbind, lapply(files, function(f) utils::read.delim(gzfile(f), stringsAsFactors = FALSE, na.strings = "NA")))

# ---- the decision table from the rows of sim-k303.R ------------------------------------------------------------------
scoreRows <- function(rows, out) {
    rows <- rows[rows$stratum == "filt" | rows$stratum %in% c("rd_gt", "rd_eq", "rd_lt"), , drop = FALSE]
    key <- function(x) paste(x$cell, x$rep, x$mask, x$stratum)
    oracle <- rows[rows$corr == "O" & rows$test == "T0", , drop = FALSE]
    ref <- list(fdp = stats::setNames(oracle$fdp, key(oracle)), null_rate = stats::setNames(oracle$null_rate, key(oracle)),
        power = stats::setNames(oracle$power, key(oracle)))
    rows$arm <- paste(rows$corr, rows$test, sep = ":")
    rows$key <- key(rows)
    split_id <- paste(rows$cell, rows$mask, rows$arm, rows$stratum, sep = "|")
    groups <- split(seq_len(nrow(rows)), split_id)
    table <- do.call(rbind, lapply(names(groups), function(id) {
        x <- rows[groups[[id]], , drop = FALSE]
        f <- strsplit(id, "|", fixed = TRUE)[[1L]]
        o_fdp <- ref$fdp[x$key]; o_null <- ref$null_rate[x$key]; o_pow <- ref$power[x$key]
        d_fdp <- summ(x$fdp - o_fdp); d_null <- summ(x$null_rate - o_null); d_pow <- summ(o_pow - x$power)
        precision_ok <- is.finite(d_fdp[["sd"]]) && 1.645 * d_fdp[["sd"]] / sqrt(d_fdp[["n"]]) <= 0.010
        deciding <- f[[1L]] %in% DECIDING_CELLS && f[[4L]] == "filt" &&
            f[[3L]] %in% c("C7:T0", "C7:Ta1", "N:Tb")
        data.frame(cell = f[[1L]], mask = f[[2L]], arm = f[[3L]], stratum = f[[4L]], deciding = deciding, reps = d_fdp[["n"]],
            null05 = mean(x$null_rate, na.rm = TRUE), null01 = mean(x$null01_rate, na.rm = TRUE), fdp = mean(x$fdp, na.rm = TRUE),
            power = mean(x$power, na.rm = TRUE), n_tested = mean(x$n_tested, na.rm = TRUE), n_untested = mean(x$n_untested, na.rm = TRUE),
            d_fdp = d_fdp[["mean"]], d_fdp_mcse = d_fdp[["mcse"]], d_null05 = d_null[["mean"]], d_null05_mcse = d_null[["mcse"]],
            power_loss = d_pow[["mean"]], power_loss_mcse = d_pow[["mcse"]],
            class_fdp = classify(d_fdp, BANDS$fdp, precision_ok), class_null05 = classify(d_null, BANDS$null_rate),
            class_power = classify(d_pow, BANDS$power_loss), stringsAsFactors = FALSE)
    }))
    table$calibrated <- table$class_fdp %in% c("no material effect") & table$class_null05 == "no material effect"
    table$calibrated_null05_only <- table$class_null05 == "no material effect"
    utils::write.table(table, file.path(out, "cells303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    # the decision table: per deciding cell and mask, T0 (C7), Ta1, Td, Tb side by side on the filt stratum
    f <- table[table$stratum == "filt", , drop = FALSE]
    wide <- function(arm, label) {
        x <- f[f$arm == arm, c("cell", "mask", "null05", "null01", "fdp", "power", "n_untested", "class_fdp", "class_null05", "class_power", "calibrated")]
        names(x)[-(1:2)] <- paste0(label, "_", names(x)[-(1:2)])
        x
    }
    dec <- Reduce(function(a, b) merge(a, b, by = c("cell", "mask"), all = TRUE),
        list(wide("O:T0", "oracle"), wide("C7:T0", "T0"), wide("C7:Ta1", "Ta1"), wide("C7:Td", "Td"), wide("N:Tb", "Tb"), wide("C7:Tc", "Tc")))
    utils::write.table(dec, file.path(out, "decision-table303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(list(table = table, decision = dec))
}

# ---- the committed predictions, judged ------------------------------------------------------------------------------------
judge <- function(table, priors, out) {
    get <- function(cell, mask, arm, stratum = "filt", col) {
        x <- table[table$cell == cell & table$mask == mask & table$arm == arm & table$stratum == stratum, col]
        if (length(x)) x[[1L]] else NA_real_
    }
    res <- list()
    add <- function(id, what, value, expected, rule, pass) res[[length(res) + 1L]] <<- data.frame(prediction = id, what = what,
        observed = as.character(signif(value, 5L)), expected = expected, rule = rule, verdict = if (is.na(pass)) "not judged" else if (pass) "pass" else "FAIL", stringsAsFactors = FALSE)
    # P-4: Td exceeds Ta1 by >= 0.010 on null05 at none in P0, P1, P2
    for (cell in c("P0", "P1", "P2")) {
        d <- get(cell, "none", "C7:Td", col = "null05") - get(cell, "none", "C7:Ta1", col = "null05")
        add("P-4", paste(cell, "Td - Ta1 null05 at none"), d, ">= 0.010", "Td exceeds Ta1 by at least 0.010", d >= 0.010)
    }
    # P-5: Ta1 calibrated against the oracle (null05 and FDP) in the deciding cells where precision allows
    for (cell in DECIDING_CELLS) for (mask in c("none", "mcar2", "mcar10", "vd10", "vd25")) {
        cls <- c(get_chr(table, cell, mask, "C7:Ta1", "class_null05"), get_chr(table, cell, mask, "C7:Ta1", "class_fdp"))
        add("P-5", paste(cell, mask, "Ta1 class null05 / fdp"), NA_real_, "no material effect", paste(cls, collapse = " / "),
            if (all(cls %in% c("no material effect", "not determinable"))) TRUE else FALSE)
    }
    # P-6: Ta1 loses power against T0 in every cell (reported size)
    for (cell in DECIDING_CELLS) {
        d <- get(cell, "none", "C7:T0", col = "power") - get(cell, "none", "C7:Ta1", col = "power")
        add("P-6", paste(cell, "T0 - Ta1 power at none"), d, "> 0", "Ta1 loses power", d > 0)
    }
    # P-7: Tb on none within +0.010 of the oracle's null05 in P0, P1, P2, P3, L2, M2
    for (cell in DECIDING_CELLS) {
        d <- get(cell, "none", "N:Tb", col = "d_null05")
        add("P-7", paste(cell, "Tb null05 contrast at none"), d, "<= 0.010", "Tb within +0.010 of the oracle", d <= 0.010)
    }
    # P-8: reported null01 (moderated values), judged within 0.010
    p8 <- c(P0 = 0.021, P1 = 0.036, P2 = 0.077, L2 = 0.021, M2 = 0.025, P3 = 0.017)
    for (cell in names(p8)) {
        v <- get(cell, "none", "S:T0", col = "null01")
        add("P-8", paste(cell, "S T0 null01 at none"), v, as.character(p8[[cell]]), "within 0.010 (reported)", abs(v - p8[[cell]]) <= 0.010)
    }
    # P-3 at `none` (one bin): T0 on C7 and on O against the quadrature with the recorded fitted prior
    # L1 and M1 reported cells (predictions made after the stage 1 read, labelled so)
    p_l <- list(L1 = list(ta1 = c(0.064, 0.006), t0n = 0.054), M1 = list(ta1 = c(0.082, 0.010), t0n = 0.051))
    for (cell in names(p_l)) {
        a <- get(cell, "none", "C7:Ta1", col = "null05")
        add("L1M1", paste(cell, "Ta1 all-feature controls null05 at none"), a, paste(p_l[[cell]]$ta1, collapse = " +- "), "within the stated band", abs(a - p_l[[cell]]$ta1[[1L]]) <= p_l[[cell]]$ta1[[2L]])
        tb <- get(cell, "none", "N:Tb", col = "null05")
        add("L1M1", paste(cell, "Tb null05 at none (Tb = Ta1 to 1e-8 predicted; judged on the null rates here, the p-level L-8 failed in the lifecycle)"), tb - a, "0", "equal to Ta1", abs(tb - a) < 1e-8)
        t0n <- get(cell, "none", "C7n:T0", col = "null05")
        add("L1M1", paste(cell, "T0 null controls null05 at none"), t0n, as.character(p_l[[cell]]$t0n), "within +- 0.005", abs(t0n - p_l[[cell]]$t0n) <= 0.005)
        for (mask in c("none", "vd10")) {
            d <- get(cell, mask, "C7n:Ta1", col = "d_null05")
            add("L1M1", paste(cell, mask, "Ta1 null controls null05 contrast"), d, "<= 0.005", "within +0.005 of the oracle", d <= 0.005)
        }
    }
    out_table <- do.call(rbind, res)
    utils::write.table(out_table, file.path(out, "predictions-judged303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(out_table)
}
get_chr <- function(table, cell, mask, arm, col) {
    x <- table[table$cell == cell & table$mask == mask & table$arm == arm & table$stratum == "filt", col]
    if (length(x)) as.character(x[[1L]]) else NA_character_
}

# ---- the limpa table (P-L and P-L2) -------------------------------------------------------------------------------------
scoreLimpa <- function(runs, proteins, out) {
    runs <- runs[runs$status == "ok", , drop = FALSE]
    agg <- stats::aggregate(cbind(null_p05, null_p01, fdp, power) ~ cell + arm, data = runs, FUN = mean)
    wide <- stats::reshape(agg[, c("cell", "arm", "null_p05")], idvar = "cell", timevar = "arm", direction = "wide")
    pl <- c(C0 = 0.014, C2 = 0.014, C4 = 0.014, C1 = 0.006, C7 = 0.009, S1 = 0.046, S4 = 0.055)
    wide$T0_minus_Ta1 <- wide$null_p05.T0 - wide$null_p05.Ta1
    wide$predicted_PL <- pl[wide$cell]
    wide$PL_verdict <- ifelse(abs(wide$T0_minus_Ta1 - wide$predicted_PL) <= 0.010, "pass", "FAIL")
    wide$Ta1_minus_ceiling <- wide$null_p05.Ta1 - wide$null_p05.A2
    wide$Ta1_vs_ceiling_verdict <- ifelse(abs(wide$Ta1_minus_ceiling) <= 0.010, "pass", "FAIL")
    utils::write.table(wide, file.path(out, "limpa-PL303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    rate <- function(d, k) ifelse(d - k >= 1, 2 * stats::pt(-stats::qt(0.975, d) * sqrt((d - k) / d), d - k), NA_real_)
    kk <- c(C0 = 1, C1 = 1, C2 = 1, C4 = 1, C7 = 1, S1 = 1, S4 = 3)
    nulls <- proteins[proteins$is_null %in% c(TRUE, "TRUE"), , drop = FALSE]
    nulls$pred <- rate(nulls$df_nominal, kk[nulls$cell])
    split_by <- function(sel, label) {
        x <- nulls[sel, , drop = FALSE]
        stats::aggregate(cbind(predicted_T0 = pred, obs_T0 = p_T0 < 0.05, obs_Ta1 = p_Ta1 < 0.05, obs_Td = p_Td < 0.05) ~ cell, data = x, FUN = mean)
    }
    all_nulls <- split_by(rep(TRUE, nrow(nulls)))
    imp_yes <- split_by(nulls$imputed_any %in% c(TRUE, "TRUE")); imp_no <- split_by(!(nulls$imputed_any %in% c(TRUE, "TRUE")))
    all_nulls$subset <- "all"; imp_yes$subset <- "imputed_any"; imp_no$subset <- "no_imputed"
    both <- rbind(all_nulls, imp_yes, imp_no)
    both$PL2_diff <- both$obs_T0 - both$predicted_T0
    both$PL2_verdict <- ifelse(abs(both$PL2_diff) <= 0.010, "pass", "FAIL")
    utils::write.table(both, file.path(out, "limpa-PL2-303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(list(pl = wide, pl2 = both))
}

# ---- the self-test (the scorer's proof on planted data) ---------------------------------------------------------------------
selftest <- function(out) {
    set.seed(303L)
    make <- function(cell, mask, test, corr, fdp_shift, null_shift, power_shift, reps = 200L) {
        data.frame(cell = cell, rep = seq_len(reps), mask = mask, corr = corr, test = test, stratum = "filt",
            fdp = 0.05 + fdp_shift + stats::rnorm(reps, 0, 0.03), null_rate = 0.05 + null_shift + stats::rnorm(reps, 0, 0.005),
            null01_rate = 0.01, power = 0.8 + power_shift + stats::rnorm(reps, 0, 0.02), n_tested = 100, n_untested = 0, stringsAsFactors = FALSE)
    }
    oracle <- do.call(rbind, lapply(c("none", "vd10"), function(m) make("P0", m, "T0", "O", 0, 0, 0)))
    oracle$fdp[] <- 0.05; oracle$null_rate[] <- 0.05; oracle$power[] <- 0.8                       # the oracle is exact: contrasts are the shifts
    mk <- function(m, test, corr, f, n, p) { x <- make("P0", m, test, corr, f, n, p); x$fdp <- 0.05 + f + stats::rnorm(nrow(x), 0, 0.03); x }
    rows <- rbind(oracle,
        mk("none", "T0", "C7", 0.00, 0.000, 0.0), mk("none", "Ta1", "C7", 0.001, 0.001, -0.03), mk("vd10", "T0", "C7", 0.08, 0.04, 0.0),
        mk("vd10", "Ta1", "C7", 0.005, 0.003, -0.15), mk("none", "Tb", "N", 0.0, 0.0, 0.0), mk("vd10", "Tb", "N", 0.02, 0.012, -0.01))
    res <- scoreRows(rows, out)
    t <- res$table
    pick <- function(mask, arm, col) t[t$mask == mask & t$arm == arm & t$stratum == "filt", col]
    checks <- data.frame(check = c("S-1 oracle pairing: null contrast of a 0.04 shift is serious", "S-2 a 0.001 shift is no material effect",
        "S-3 a 0.012 null shift is material", "S-4 power loss 0.15 is serious", "S-5 power loss 0.03 is material", "S-6 FDP precision rule: sd 0.03 at R = 200 gives margin 0.0035 (determinable)"),
        observed = c(pick("vd10", "C7:T0", "class_null05"), pick("none", "C7:Ta1", "class_null05"), pick("vd10", "N:Tb", "class_null05"),
            pick("vd10", "C7:Ta1", "class_power"), pick("none", "C7:Ta1", "class_power"), pick("none", "C7:T0", "class_fdp")),
        expected = c("serious", "no material effect", "material", "serious", "material", "no material effect"), stringsAsFactors = FALSE)
    checks$pass <- checks$observed == checks$expected
    utils::write.table(checks, file.path(out, "selftest303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    print(checks)
    if (!all(checks$pass)) quit(status = 1L)
}

if (identical(args[[1L]], "--selftest")) {
    out <- args[[2L]]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
    selftest(out)
} else {
    rows_dir <- args[[1L]]; out <- args[[2L]]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
    rows <- readGz(list.files(rows_dir, pattern = "^rows303-.*\\.tsv\\.gz$", full.names = TRUE))
    res <- scoreRows(rows, out)
    priors_files <- list.files(rows_dir, pattern = "^priors303-.*\\.tsv\\.gz$", full.names = TRUE)
    priors <- if (length(priors_files)) readGz(priors_files) else NULL
    Sys.setenv(K303_QUAD_NO_MAIN = "1")
    quad <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))), "quad-k303.R")
    source(quad)
    judged <- judge(res$table, priors, out)
    # P-3 at none: T0 on C7 and on O against the quadrature with the recorded fitted prior (one d' bin at none)
    if (!is.null(priors)) {
        dk <- data.frame(cell = c("P0", "P1", "P2", "P3", "L2", "M2"), D = c(10, 6, 4, 15, 10, 8), omic = c("prot", "prot", "prot", "prot", "lipid", "metab"))
        p3 <- do.call(rbind, lapply(seq_len(nrow(dk)), function(i) {
            do.call(rbind, lapply(c("C7", "O"), function(corr) {
                x <- priors[priors$cell == dk$cell[[i]] & priors$mask == "none" & priors$corr == corr & priors$test == "T0", , drop = FALSE]
                if (!nrow(x)) return(NULL)
                kk <- if (corr == "O") 0 else 2
                pop <- population303(dk$omic[[i]])
                pr <- list(d0 = mean(x$df_prior_mean), s2 = mean(x$s2_prior_mean))
                pred <- modrate303(dk$D[[i]], dk$D[[i]] - kk, pop$d0, pop$s0, prior = pr)
                obs <- res$table$null05[res$table$cell == dk$cell[[i]] & res$table$mask == "none" & res$table$arm == paste0(corr, ":T0") & res$table$stratum == "filt"]
                data.frame(cell = dk$cell[[i]], corr = corr, recorded_d0 = pr$d0, recorded_s2 = pr$s2, predicted = pred, observed = obs, diff = obs - pred,
                    verdict = ifelse(abs(obs - pred) <= 0.03, "pass", "FAIL"), stringsAsFactors = FALSE)
            }))
        }))
        utils::write.table(p3, file.path(out, "P3-at-none303.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    limpa_runs <- list.files(rows_dir, pattern = "^runs303-.*\\.tsv$", full.names = TRUE)
    limpa_prot <- list.files(rows_dir, pattern = "^proteins303-.*\\.tsv\\.gz$", full.names = TRUE)
    if (length(limpa_runs) && length(limpa_prot)) {
        scoreLimpa(do.call(rbind, lapply(limpa_runs, utils::read.delim, stringsAsFactors = FALSE)), readGz(limpa_prot), out)
    }
    cat(sprintf("KIT-303 scorer: %d cells x masks x arms rows, %d predictions judged\n", nrow(res$table), nrow(judged)))
}

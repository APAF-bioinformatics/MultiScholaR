#!/usr/bin/env Rscript
# KIT-303 (VAL-488, VAL-489, VAL-490, VAL-492): the legacy differential-abundance test on RUV-III-C-corrected values,
# four test variants measured on KIT-210's generator. Evidence code under docs/qa: no package code. Runs on a GitHub-hosted
# runner with MultiScholaR installed from the bound commit 772ef79b8 (run-tests `scripts`).
#
# Reuse by evaluation, not by copy: this script reads the UNMODIFIED KIT-210 script (`../kit-210/sim-k210.R`, SHA-256 in
# input-hashes.tsv) up to its "one replicate" section and evaluates that prefix: the generator (generateReplicate),
# the filter and arm construction (buildArm), the shipped correction S (fitShipped), the C7 reference (fitCandidate),
# the package's DA call (daTable) and its metrics (daMetrics), the cells and seeds. The only text change is the path of
# ruviiic-ref210.R (it lives in the kit-210 folder). Everything below the prefix is this ticket's.
#
# Usage (from the package root):
#   Rscript docs/qa/workflow-execution/kit/kit-303/sim-k303.R A <cells> <first> <last> <out dir>
#   (the same five arguments as sim-k210.R; the part is always A)
# Environment: K210_WORKERS (default 4: four parallel workers on the 4-vCPU runner), K210_SEED_BASE (default 210000000: the
#   seeds of KIT-210's counted rows), K303_JOB (job name), K303_CHECKS=1 (lifecycle checks L-1 to L-6 and L-8, which
#   need KIT-210's committed rows in the checkout), K303_L8_CELLS (comma list, default P0,P2,L2,M2).
#
# Arms (KIT-303 7.2). Corrections: S (shipped), C7 (the remedy of record), O (oracle), N (no correction).
#   T0  the legacy test as shipped, on S, C7, O, N (N not at `none`)
#   Ta1 df and variance adjusted by k (df.residual - k, sigma x sqrt(d/(d-k))) on C7; features with d - k < 1 are not tested
#   Td  df only (df.residual - k, sigma unchanged) on C7, every feature tested
#   Tc  Ta1 with a floor: features with d - k < 3 are not tested (reported)
#   Tb  the declared test: the uncorrected values with W (groups_all_features, the true k) in the model
# The adjustments are applied by wrapping limma::lmFit (qualified calls in the package's DA code reach the wrapper); the
# fitted prior of every limma::treat / limma::eBayes call is recorded by bins of d' = d - k (priors303 table).

args <- commandArgs(TRUE)
if (length(args) != 5L || !identical(args[[1L]], "A")) stop("usage: Rscript sim-k303.R A <cells> <first> <last> <out dir>")
script_file303 <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
here303 <- dirname(script_file303)
k210_dir <- file.path(dirname(here303), "kit-210")
src210 <- readLines(file.path(k210_dir, "sim-k210.R"))
cut210 <- grep("^checks_env <- new.env\\(\\)", src210)[[1L]]
prefix210 <- src210[seq_len(cut210 - 1L)]
prefix210 <- sub('source(file.path(here, "ruviiic-ref210.R"))', 'source(file.path(k210_dir, "ruviiic-ref210.R"))', prefix210, fixed = TRUE)
stopifnot(any(grepl("k210_dir", prefix210, fixed = TRUE)))
eval(parse(text = prefix210), envir = globalenv())

checks_on <- identical(Sys.getenv("K303_CHECKS"), "1")
job303 <- Sys.getenv("K303_JOB", sprintf("%s-%d-%d", paste(cells_wanted, collapse = "_"), first_rep, last_rep))
l8_cells <- strsplit(Sys.getenv("K303_L8_CELLS", "P0,P2,L2,M2"), ",", fixed = TRUE)[[1L]]
MASKS303 <- c("none", "mcar2", "mcar10", "vd10", "vd25")
# L1 and M1: REPORTED cells (coordinator's ruling after the stage 1 read): masks none and vd10, R = 400, and one more arm pair, the
# controls restricted to the planted nulls (Sn: the shipped correction; C7n: C7), each with T0 and Ta1 (the leak hypothesis's test)
REPORTED303 <- c("L1", "M1")
masks303 <- function(cellname) if (cellname %in% REPORTED303) c("none", "vd10") else MASKS303

# ---- the limma hooks (the tests T0, Ta1, Td, Tc) -------------------------------------------------------------------
K303 <- new.env()
K303$mode <- "off"      # off, T0 (record only), Ta1, Td
K303$k <- 0L            # k removed (Ta1, Td adjustments; the bins of d' = d - k)
K303$d0 <- NULL         # nominal residual df of the last fit, by feature
K303$label <- NULL      # list(cell, rep, mask, corr, test) while a DA call runs
K303$priors <- list()
K303$guard <- 0L        # features the adjustment found with d - k < 1 (they are filtered before the call; expected 0)
K303$orig <- list()

bin303 <- function(dprime) {
    as.character(cut(dprime, c(-Inf, 0, 1, 2, 5, 12, Inf), labels = c("le0", "1", "2", "3-5", "6-12", "gt12")))
}
adjustFit303 <- function(fit) {
    d <- fit$df.residual
    K303$d0 <- stats::setNames(d, rownames(fit$coefficients))
    kk <- K303$k
    if (identical(K303$mode, "Ta1") && kk > 0L) {
        bad <- !is.finite(d) | d - kk < 1
        K303$guard <- K303$guard + sum(bad)
        ok <- !bad
        fit$sigma[ok] <- fit$sigma[ok] * sqrt(d[ok] / (d[ok] - kk))
        fit$df.residual[ok] <- d[ok] - kk
        fit$sigma[bad] <- NaN
        fit$df.residual[bad] <- 0
    } else if (identical(K303$mode, "Td") && kk > 0L) {
        fit$df.residual <- pmax(d - kk, 0)
    }
    fit
}
capturePriors303 <- function(out) {
    if (is.null(K303$label) || is.null(K303$d0) || !is.list(out) || is.null(out$coefficients)) return(invisible(NULL))
    ids <- rownames(out$coefficients)
    d <- K303$d0[ids]
    bins <- bin303(d - K303$label$kbin)
    dfp <- rep_len(as.numeric(out$df.prior), length(ids))
    s2p <- rep_len(as.numeric(out$s2.prior), length(ids))
    for (b in unique(bins)) {
        ix <- which(bins == b)
        K303$priors[[length(K303$priors) + 1L]] <- data.frame(cell = K303$label$cell, rep = K303$label$rep, mask = K303$label$mask,
            corr = K303$label$corr, test = K303$label$test, bin = b, n = length(ix), df_prior_mean = mean(dfp[ix]),
            df_prior_median = stats::median(dfp[ix]), s2_prior_mean = mean(s2p[ix]), s2_prior_median = stats::median(s2p[ix]),
            stringsAsFactors = FALSE)
    }
    invisible(NULL)
}
installHooks303 <- function() {
    ns <- asNamespace("limma")
    K303$orig <- list(lmFit = get("lmFit", ns), treat = get("treat", ns), eBayes = get("eBayes", ns))
    hook <- function(name, f) {
        unlockBinding(name, ns)
        assign(name, f, envir = ns)
        lockBinding(name, ns)
    }
    hook("lmFit", function(...) {
        fit <- K303$orig$lmFit(...)
        if (!identical(K303$mode, "off") && inherits(fit, "MArrayLM") && !is.null(fit$df.residual)) fit <- adjustFit303(fit)
        fit
    })
    hook("treat", function(...) {
        out <- K303$orig$treat(...)
        capturePriors303(out)
        out
    })
    hook("eBayes", function(...) {
        out <- K303$orig$eBayes(...)
        capturePriors303(out)
        out
    })
    invisible(NULL)
}
installHooks303()

# one DA call under a mode; `kbin` is the k the bins subtract (0 for O and N)
daTest303 <- function(sim, mat = NULL, object = NULL, ruv_factors = NULL, mode = "T0", k = 0L, label = NULL) {
    K303$mode <- mode
    K303$k <- as.integer(k)
    K303$label <- label
    K303$d0 <- NULL
    on.exit({
        K303$mode <- "off"
        K303$label <- NULL
    }, add = TRUE)
    daTable(sim, mat = mat, object = object, ruv_factors = ruv_factors)
}

# ---- the rows ------------------------------------------------------------------------------------------------------
metrics303 <- function(tab, set, beta) {
    empty <- c(n_tested = NA, n_true = NA, n_called = NA, fdp = NA, power = NA, null_rate = NA)
    if (is.null(tab) || !length(set)) return(c(as.list(empty), list(null01_rate = NA_real_, n_untested = NA_integer_)))
    m <- daMetrics(tab, set, beta)
    idx <- match(set, tab$id)
    pv <- tab$p[idx]
    nulls <- beta[set] == 0 & is.finite(pv)
    c(as.list(m), list(null01_rate = if (any(nulls)) mean(pv[nulls] < 0.01) else NA_real_, n_untested = sum(!is.finite(pv))))
}
rows303 <- function(tab, arm, k, beta, common, corr, test, error = NA_character_) {
    ids <- arm$ids
    rd <- arm$rd[ids]
    sets <- list(filt = ids, rd_lt = ids[rd < k], rd_eq = ids[rd == k], rd_gt = ids[rd > k])
    lapply(names(sets), function(s) {
        c(common, list(corr = corr, test = test, stratum = s, n_set = length(sets[[s]]), qmethod = attr(tab, "qmethod") %||% NA,
            da_warn = attr(tab, "warnings") %||% NA, error = error), metrics303(tab, sets[[s]], beta))
    })
}

# ---- the checks of the lifecycle (KIT-303 7.3) ----------------------------------------------------------------------
checks303 <- new.env()
checks303$rows <- list()
addCheck303 <- function(check, cell, rep, mask, value, threshold, pass, note = "") {
    checks303$rows[[length(checks303$rows) + 1L]] <- data.frame(check = check, cell = cell, rep = rep, mask = mask,
        value = as.character(value), threshold = threshold, pass = isTRUE(pass), note = note, stringsAsFactors = FALSE)
}
committed_cache <- new.env()
committedRows <- function(cell, rep) {
    files <- list.files(file.path(k210_dir, "rows"), pattern = sprintf("^a-%s-[0-9]+-[0-9]+\\.tsv\\.gz$", cell), full.names = TRUE)
    for (f in files) {
        range <- as.integer(strsplit(sub("^a-[A-Za-z0-9]+-([0-9]+)-([0-9]+)\\.tsv\\.gz$", "\\1 \\2", basename(f)), " ")[[1L]])
        if (rep >= range[[1L]] && rep <= range[[2L]]) {
            if (is.null(committed_cache[[f]])) {
                x <- utils::read.delim(gzfile(f), stringsAsFactors = FALSE, colClasses = "character", na.strings = "NA")
                committed_cache[[f]] <- x[x$variant == "base" & x$part == "A" & x$fset %in% "C3" & x$stratum == "filt",
                    c("rep", "mask", "corr", "n_tested", "n_called", "fdp", "null_rate"), drop = FALSE]
            }
            return(committed_cache[[f]][committed_cache[[f]]$rep == as.character(rep), , drop = FALSE])
        }
    }
    NULL
}
checkL2 <- function() {
    # a planted fit: adjustFit303 equals the closed form (the arm's own recorded prior; and the unmoderated statistic)
    set.seed(303L)
    n <- 12L
    g <- factor(rep(c("a", "b"), each = 6L))
    X <- stats::model.matrix(~ 0 + g)
    Y <- matrix(stats::rnorm(200L * n), 200L, dimnames = list(sprintf("f%03d", 1:200), sprintf("s%02d", 1:n)))
    Y <- Y * exp(stats::rnorm(200L, 0, 0.5))   # per-feature scales: a finite eBayes prior (the first send had df.prior = Inf and p = NaN)
    fit0 <- K303$orig$lmFit(Y, X)
    K303$mode <- "Ta1"; K303$k <- 2L
    fit <- adjustFit303(fit0)
    K303$mode <- "off"; K303$k <- 0L
    d <- fit0$df.residual
    cf <- limma::makeContrasts(contrasts = "gb-ga", levels = colnames(X))
    cfit <- limma::contrasts.fit(fit, cf)
    eb <- K303$orig$eBayes(cfit, trend = FALSE, robust = FALSE)
    s2 <- fit$sigma^2
    post <- (eb$df.prior * eb$s2.prior + fit$df.residual * s2) / (eb$df.prior + fit$df.residual)
    t_hand <- cfit$coefficients[, 1L] / (sqrt(post) * cfit$stdev.unscaled[, 1L])
    p_hand <- 2 * stats::pt(-abs(t_hand), eb$df.prior + fit$df.residual)
    moderated <- max(abs(p_hand - eb$p.value[, 1L]))
    # unmoderated: sigma_adj^2 = RSS/(d - k), df d - k
    rss <- fit0$sigma^2 * d
    unmod <- max(abs(fit$sigma^2 - rss / (d - 2L)))
    addCheck303("L-2", "constructed", 0L, "constructed", moderated, "1e-10 (moderated, recorded prior)", moderated < 1e-10)
    addCheck303("L-2u", "constructed", 0L, "constructed", unmod, "1e-12 (sigma^2 = RSS/(d - k))", unmod < 1e-12)
}
if (checks_on) checkL2()
parent_checks <- if (length(checks303$rows)) do.call(rbind, checks303$rows) else NULL

# ---- one replicate -----------------------------------------------------------------------------------------------
unit303 <- function(cellname, r) {
    t_unit <- proc.time()[[3L]]
    warning_count$n <- 0L
    checks303$rows <- list()
    K303$priors <- list()
    K303$guard <- 0L
    p <- CELLS[[cellname]]
    k <- p$k
    sim <- generateReplicate(cellname, r, 1.5)
    sets <- replicateSets(sim)
    beta <- sim$beta
    prot <- identical(p$omic, "prot")
    rows <- list()
    errors <- character()
    da <- list()   # tables kept for the checks
    for (mask in masks303(cellname)) {
        arm <- buildArm(sim, mask, "none", FALSE, sets)
        common <- list(cell = cellname, rep = r, mask = mask, k = k, n_filt = length(arm$ids), miss_share = arm$miss_share, w_cols = NA,
            n_rd_lt = sum(arm$rd < k), n_rd_eq = sum(arm$rd == k), n_rd_gt = sum(arm$rd > k))
        O <- arm$Y - sim$unwanted[arm$ids, sim$runs, drop = FALSE]
        S <- attempt(fitShipped(sim, arm, k))
        C7 <- attempt(quiet(fitCandidate(sim, arm, "C7", k, sets)))
        mats <- list(S = S$value, C7 = C7$value, O = O, N = arm$Y)
        if (cellname %in% REPORTED303) {
            null_ids <- arm$ids[beta[arm$ids] == 0]
            Sn <- attempt(fitShipped(sim, arm, k, ctrl = if (prot) stats::setNames(arm$ids %in% null_ids, arm$ids) else null_ids))
            C7n <- attempt(quiet(fitCandidate(sim, arm, "C7", k, sets, controls = null_ids)))
            mats$Sn <- Sn$value
            mats$C7n <- C7n$value
        }
        run <- function(corr, test, mode, kmode, floor = 0L, kbin = k) {
            mat <- mats[[corr]]
            if (is.null(mat)) return(NULL)
            use <- rownames(mat)[rowSums(is.finite(mat)) > 0]
            if (floor > 0L) use <- use[arm$rd[use] - k >= floor]
            err <- NA_character_
            tab <- if (!length(use)) NULL else tryCatch(
                daTest303(sim, mat = mat[use, sim$runs, drop = FALSE], mode = mode, k = kmode,
                    label = list(cell = cellname, rep = r, mask = mask, corr = corr, test = test, kbin = kbin)),
                error = function(e) {
                    err <<- substr(gsub("[\r\n\t]+", " ", conditionMessage(e)), 1L, 200L)
                    errors <<- c(errors, paste(mask, corr, test, err))
                    NULL
                })
            rows <<- c(rows, rows303(tab, arm, k, beta, common, corr, test, err))
            da[[paste(mask, corr, test, sep = "|")]] <<- tab
            tab
        }
        run("S", "T0", "T0", 0L)
        run("C7", "T0", "T0", 0L)
        run("O", "T0", "T0", 0L, kbin = 0L)
        if (!identical(mask, "none")) run("N", "T0", "T0", 0L, kbin = 0L)
        run("C7", "Ta1", "Ta1", k, floor = 1L)
        run("C7", "Td", "Td", k, floor = 0L)
        run("C7", "Tc", "Ta1", k, floor = 3L)
        if (cellname %in% REPORTED303) {
            run("Sn", "T0", "T0", 0L)
            run("Sn", "Ta1", "Ta1", k, floor = 1L)
            run("C7n", "T0", "T0", 0L)
            run("C7n", "Ta1", "Ta1", k, floor = 1L)
        }
        # Tb: the declared test on the uncorrected values with W (the true k, groups_all_features)
        err <- NA_character_
        tb <- tryCatch({
            if (prot) {
                fac <- computeProtRuvModelFactors(arm$object, ruv_k = k, ruv_k_rule = "user", ruv_grouping_variable = "group",
                    ruv_design = "groups_all_features")
                state <- attachProtRuvModelFactors(arm$object, arm$object, fac)
                list(tab = daTest303(sim, object = state, mode = "off", label = NULL), w = fac$k)
            } else {
                rf <- runOmicsRuvFactors(arm$object, ruv_design = "groups_all_features", ruv_k = k, ruv_k_rule = "user",
                    ruv_grouping_variable = "group")
                list(tab = daTest303(sim, object = arm$object, ruv_factors = rf$factors, mode = "off", label = NULL),
                    w = sum(vapply(rf$factors, function(f) as.integer(f$k %||% NA), integer(1L)), na.rm = TRUE))
            }
        }, error = function(e) {
            err <<- substr(gsub("[\r\n\t]+", " ", conditionMessage(e)), 1L, 200L)
            errors <<- c(errors, paste(mask, "N", "Tb", err))
            NULL
        })
        common_tb <- common
        common_tb$w_cols <- tb$w %||% NA
        rows <- c(rows, rows303(tb$tab, arm, k, beta, common_tb, "N", "Tb", err))
        da[[paste(mask, "N", "Tb", sep = "|")]] <- tb$tab
        if (checks_on) {
            # L-1: T0 on S, O, N reproduces KIT-210's committed rows (n_tested, n_called, fdp, null_rate) exactly
            if (mask %in% c("none", "vd10") && r <= 3L) {
                ref <- committedRows(cellname, r)
                for (corr in c("S", "O", "N")) {
                    if (identical(mask, "none") && identical(corr, "N")) next
                    mine <- Filter(function(x) identical(x$corr, corr) && identical(x$test, "T0") && identical(x$stratum, "filt"), rows)
                    mine <- mine[vapply(mine, function(x) identical(x$mask, mask), logical(1L))]
                    cm <- if (is.null(ref)) NULL else ref[ref$mask == mask & ref$corr == corr, , drop = FALSE]
                    pass <- length(mine) == 1L && !is.null(cm) && nrow(cm) == 1L &&
                        isTRUE(all.equal(c(mine[[1L]]$n_tested, mine[[1L]]$n_called), as.numeric(c(cm$n_tested, cm$n_called)), tolerance = 0)) &&
                        isTRUE(all.equal(c(signif(mine[[1L]]$fdp, 7L), signif(mine[[1L]]$null_rate, 7L)),
                            as.numeric(c(cm$fdp, cm$null_rate)), tolerance = 1e-6))
                    addCheck303("L-1", cellname, r, mask, corr, "identical to KIT-210's committed row", pass,
                        if (is.null(cm)) "committed row not found" else "")
                }
            }
            # L-3: Ta1 with k = 0 equals T0; Ta1 with k = 4 differs (the instrument sees the change)
            if (identical(mask, "none") && !is.null(mats$C7)) {
                use <- rownames(mats$C7)[rowSums(is.finite(mats$C7)) > 0]
                m <- mats$C7[use, sim$runs, drop = FALSE]
                a <- tryCatch(daTest303(sim, mat = m, mode = "T0", k = 0L), error = function(e) NULL)
                b <- tryCatch(daTest303(sim, mat = m, mode = "Ta1", k = 0L), error = function(e) NULL)
                kw <- if (k >= 2L) k - 1L else k + 1L   # a wrong k that leaves df (the first send used k + 2 = 4 = d in P2: nothing testable)
                c4 <- tryCatch(daTest303(sim, mat = m, mode = "Ta1", k = kw), error = function(e) NULL)
                same <- !is.null(a) && !is.null(b) && identical(a$p, b$p[match(a$id, b$id)])
                differs <- !is.null(a) && !is.null(c4) && any(abs(a$p - c4$p[match(a$id, c4$id)]) > 1e-12, na.rm = TRUE)
                addCheck303("L-3", cellname, r, mask, same, "Ta1 at k = 0 identical to T0", same)
                addCheck303("L-3b", cellname, r, mask, differs, "Ta1 at a wrong k differs from T0", differs)
            }
            # L-4: a feature with d - k < 1 is not tested by Ta1 (absent from its table), tested by Td
            if (identical(mask, "vd25")) {
                lt1 <- rownames(mats$C7)[rowSums(is.finite(mats$C7)) > 0]
                lt1 <- lt1[arm$rd[lt1] - k < 1]
                ta <- da[[paste(mask, "C7", "Ta1", sep = "|")]]
                td <- da[[paste(mask, "C7", "Td", sep = "|")]]
                pass <- length(lt1) > 0L && !is.null(ta) && !is.null(td) && !any(lt1 %in% ta$id) && any(lt1 %in% td$id)
                addCheck303("L-4", cellname, r, mask, length(lt1), "Ta1 omits, Td tests (needs at least one d - k < 1 feature)", pass,
                    if (!length(lt1)) "not exercised: no such feature in this replicate" else "")
            }
            # L-6: Tb reached the declared test with the W columns in the model
            addCheck303("L-6", cellname, r, mask, tb$w %||% NA, "Tb ran with W", !is.null(tb$tab) && isTRUE((tb$w %||% 0) >= 1L), err)
            # L-8 (R1-09): on complete data Ta1 on S equals Tb on N, to 1e-8 (ordinary least-squares cells only)
            if (identical(mask, "none") && cellname %in% l8_cells && !is.null(S$value)) {
                useS <- rownames(S$value)[rowSums(is.finite(S$value)) > 0]
                ta <- tryCatch(daTest303(sim, mat = S$value[useS, sim$runs, drop = FALSE], mode = "Ta1", k = k), error = function(e) NULL)
                if (!is.null(ta) && !is.null(tb$tab)) {
                    common_ids <- intersect(ta$id, tb$tab$id)
                    dmax <- max(abs(ta$p[match(common_ids, ta$id)] - tb$tab$p[match(common_ids, tb$tab$id)]), na.rm = TRUE)
                    addCheck303("L-8", cellname, r, mask, signif(dmax, 3L), "max |p(Ta1 on S) - p(Tb on N)| <= 1e-8", is.finite(dmax) && dmax <= 1e-8,
                        sprintf("%d features compared", length(common_ids)))
                } else addCheck303("L-8", cellname, r, mask, NA, "max |p| difference <= 1e-8", FALSE, "a table is missing")
            }
        }
    }
    if (checks_on) {
        # L-5: the strata sum to the tested total; the prior columns exist
        df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
        agg <- stats::aggregate(n_tested ~ mask + corr + test + stratum, data = df[!is.na(df$n_tested), ], FUN = sum)
        tot <- agg[agg$stratum == "filt", ]
        parts <- stats::aggregate(n_tested ~ mask + corr + test, data = agg[agg$stratum != "filt", ], FUN = sum)
        merged <- merge(tot, parts, by = c("mask", "corr", "test"), suffixes = c("_filt", "_parts"))
        addCheck303("L-5", cellname, r, "all", nrow(merged), "strata sum to n_tested for every arm", nrow(merged) > 0L &&
            all(merged$n_tested_filt == merged$n_tested_parts) && length(K303$priors) > 0L)
    }
    priors <- if (length(K303$priors)) do.call(rbind, K303$priors) else NULL
    df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
    list(rows = df, priors = priors, errors = errors, guard = K303$guard,
        checks = if (length(checks303$rows)) do.call(rbind, checks303$rows) else NULL,
        timing = data.frame(cell = cellname, rep = r, seconds = proc.time()[[3L]] - t_unit, warnings = warning_count$n,
            da_errors = length(errors), guard = K303$guard, first_error = if (length(errors)) errors[[1L]] else NA_character_,
            stringsAsFactors = FALSE))
}

# ---- run ------------------------------------------------------------------------------------------------------------
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
units303 <- expand.grid(rep = seq(first_rep, last_rep), cell = cells_wanted, stringsAsFactors = FALSE)
cat(sprintf("KIT-303 %s: %d units, %d workers, checks %s\n", job303, nrow(units303), workers, checks_on))
runUnit303 <- function(i) {
    u <- units303[i, ]
    tryCatch(unit303(u$cell, u$rep), error = function(e) list(rows = NULL, priors = NULL, errors = conditionMessage(e), guard = NA, checks = NULL,
        timing = data.frame(cell = u$cell, rep = u$rep, seconds = NA, warnings = NA, da_errors = NA, guard = NA,
            first_error = substr(gsub("[\r\n\t]+", " ", paste("UNIT CRASHED:", conditionMessage(e))), 1L, 200L), stringsAsFactors = FALSE)))
}
results <- parallel::mclapply(seq_len(nrow(units303)), runUnit303, mc.cores = workers, mc.preschedule = FALSE)
bad <- !vapply(results, is.list, logical(1L))
for (i in which(bad)) results[[i]] <- list(rows = NULL, priors = NULL, errors = "worker failed", guard = NA, checks = NULL,
    timing = data.frame(cell = units303$cell[[i]], rep = units303$rep[[i]], seconds = NA, warnings = NA, da_errors = NA, guard = NA,
        first_error = "worker failed", stringsAsFactors = FALSE))
rows_all <- do.call(rbind, lapply(results, `[[`, "rows"))
if (!is.null(rows_all)) {
    num <- vapply(rows_all, is.numeric, logical(1L))
    rows_all[num] <- lapply(rows_all[num], signif, 7L)
}
priors_all <- do.call(rbind, lapply(results, `[[`, "priors"))
timing_all <- do.call(rbind, lapply(results, `[[`, "timing"))
writeGz303 <- function(x, name) {
    if (is.null(x)) return(invisible(NULL))
    con <- gzfile(file.path(out_dir, name), "w")
    utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    close(con)
}
writeGz303(rows_all, sprintf("rows303-%s.tsv.gz", job303))
writeGz303(priors_all, sprintf("priors303-%s.tsv.gz", job303))
utils::write.table(timing_all, file.path(out_dir, sprintf("timing303-%s.tsv", job303)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
if (checks_on) {
    unit_checks <- do.call(rbind, c(list(parent_checks), lapply(results, `[[`, "checks")))
    utils::write.table(unit_checks, file.path(out_dir, sprintf("checks303-%s.tsv", job303)), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
sha303 <- function(f) strsplit(system2("sha256sum", f, stdout = TRUE), " ")[[1L]][[1L]]
library_table <- utils::installed.packages()[, c("Package", "Version")]
key_packages <- c("MultiScholaR", "RUVIIIC", "ruv", "limma", "qvalue", "sva")
jsonlite::write_json(list(job = job303, cells = cells_wanted, replicates = c(first_rep, last_rep), checks = checks_on, workers = workers,
    commit = tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE), error = function(e) NA), r_version = R.version.string,
    blas = extSoftVersion()[["BLAS"]], omp_threads = Sys.getenv("OMP_NUM_THREADS"),
    runner_image = paste(Sys.getenv("ImageOS"), Sys.getenv("ImageVersion")),
    processor = tryCatch(sub("^model name\\s*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[[1L]]), error = function(e) NA),
    key_packages = as.list(stats::setNames(library_table[match(key_packages, library_table[, "Package"]), "Version"], key_packages)),
    script_sha256 = c(sim303 = sha303(script_file303), sim210 = sha303(file.path(k210_dir, "sim-k210.R")), ref = sha303(file.path(k210_dir, "ruviiic-ref210.R"))),
    units = nrow(units303), units_crashed = sum(is.na(timing_all$seconds)), seed_base = SEED_BASE,
    started = format(started_at, "%Y-%m-%dT%H:%M:%S%z"), finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    file.path(out_dir, sprintf("provenance303-%s.json", job303)), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("KIT-303 %s finished: %d units, wall %.1f s\n", job303, nrow(units303), as.numeric(difftime(Sys.time(), started_at, units = "secs"))))

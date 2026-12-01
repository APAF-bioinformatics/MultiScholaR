#!/usr/bin/env Rscript
# KIT-303 limpa UNIT-WEIGHTS CHECK (result audit section 5; predictions-limpa-uw.md): THIS FILE IS sim-k303-limpa.R WITH ONE MARKED CHANGE:
# routeTest303 fits `limma::lmFit(E, design)` (unit weights) where the route fits `limpa::dpcDE` (DPC precision weights and the trend). Lifecycle checks L-L1..L-L4 are not applicable.
# KIT-303 7.5 (VAL-489 (3)): the limpa correction mode, measured on KIT-124's S2 instrument, without the route's sweep and with
# the TRUE k and the oracle controls (KIT-124's arms 8 and 10 use the ESTIMATED k, so these are not "as arms 8 and 10"): the arms
# differ only in the test. Evidence code under docs/qa: no package code.
#
# Reuse by evaluation: this script reads the UNMODIFIED KIT-124 script (`../kit-124/sim/s2_limpa.R`) up to its `runOne` function
# and evaluates that prefix (the data generator, DPC quantification, the route's test `routeTest`, `measure`, the cells and
# seeds: seed = 100000 + 10000 * cell index + run). Everything below is this ticket's.
#
# Usage (from the package root): Rscript docs/qa/workflow-execution/kit/kit-303/sim-k303-limpa.R <out dir> <runs per core cell>
#   <runs per stress cell> <cores> [cells]          (the same arguments as s2_limpa.R; four cores)
# Environment: K303_JOB (job name), K303_CHECKS=1 (lifecycle checks L-L1 to L-L4).
#
# Arms per run (every arm tests the same quantified EList; k = the cell's planted factors, controls = 50 true nulls):
#   A1   no RUV (the route's test)             A2   the true factor scores in the model (the ceiling, KIT-124 arm 2)
#   T0   the corrected EList (E := Y - W alpha), no W in the design: today's `correction` mode (the route's test)
#   Ta1  T0's corrected EList with df.residual - k and sigma x sqrt(d / (d - k)) applied to the dpcDE fit before eBayes
#   Td   the same with df only
#   Tb   the uncorrected EList with W in the model (`covariates` mode)
# Per protein (T0 and Ta1): the nominal residual df that dpcDE returned, whether the protein has an imputed observation
# (a sample with no observed precursor), whether it is a planted null, and the raw p of T0 and Ta1 (P-L2).

args303 <- commandArgs(TRUE)
script_file303 <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
here303 <- dirname(script_file303)
k124_script <- file.path(dirname(here303), "kit-124", "sim", "s2_limpa.R")
src124 <- readLines(k124_script)
cut124 <- grep("^runOne <- function", src124)[[1L]]
eval(parse(text = src124[seq_len(cut124 - 1L)]), envir = globalenv())   # defines args, out_dir, runs_core, cores, cells_wanted, ...

checks_on <- identical(Sys.getenv("K303_CHECKS"), "1")
job303 <- Sys.getenv("K303_JOB", "limpa-uw")
K303L <- new.env()
K303L$label <- NULL
K303L$priors <- list()
local({
    ns <- asNamespace("limma")
    orig <- get("eBayes", ns)
    unlockBinding("eBayes", ns)
    assign("eBayes", function(...) {
        out <- orig(...)
        if (!is.null(K303L$label) && is.list(out) && !is.null(out$df.prior)) {
            K303L$priors[[length(K303L$priors) + 1L]] <- data.frame(cell = K303L$label$cell, run = K303L$label$run, test = K303L$label$test,
                df_prior_mean = mean(as.numeric(out$df.prior)), s2_prior_mean = mean(as.numeric(out$s2.prior)), stringsAsFactors = FALSE)
        }
        out
    }, envir = ns)
    lockBinding("eBayes", ns)
})

# the adjustment between dpcDE and eBayes (the place the read found: moderateDpcDaContrastFit / convertDpcDAToStandardFormat)
adjustLimpa303 <- function(fit, mode, k) {
    d <- fit$df.residual
    if (identical(mode, "Ta1") && k > 0L) {
        bad <- !is.finite(d) | d - k < 1
        ok <- !bad
        fit$sigma[ok] <- fit$sigma[ok] * sqrt(d[ok] / (d[ok] - k))
        fit$df.residual[ok] <- d[ok] - k
        fit$sigma[bad] <- NaN
        fit$df.residual[bad] <- 0
    } else if (identical(mode, "Td") && k > 0L) {
        fit$df.residual <- pmax(d - k, 0)
    }
    fit
}
# routeTest of s2_limpa.R with the adjustment; also returns the nominal df of each protein
routeTest303 <- function(elist, design, covariates = NULL, mode = "T0", k = 0L, label = NULL) {
    formula_used <- FORMULA
    if (!is.null(covariates)) {
        design <- cbind(design[setdiff(names(design), colnames(covariates))],
            as.data.frame(covariates)[rownames(design), , drop = FALSE])
        formula_used <- paste(FORMULA, "+", paste(colnames(covariates), collapse = " + "))
    }
    model <- stats::model.matrix(stats::as.formula(formula_used), design)
    samples <- rownames(model)
    replicate <- resolveProtTechnicalReplicateBlock(design[samples, , drop = FALSE], "group", "tech_rep_group")
    block <- if (isTRUE(replicate$technical)) replicate$block else NULL
    fit <- NULL
    result <- NULL
    quietly(fit <- limma::lmFit(elist[, samples]$E, model))   # MARKED CHANGE (unit weights): the unweighted fit replaces the weighted dpcDE fit
    nominal <- fit$df.residual
    fit <- adjustLimpa303(fit, mode, k)
    K303L$label <- label
    on.exit(K303L$label <- NULL, add = TRUE)
    quietly(result <- convertDpcDAToStandardFormat(dpc_fit = fit, contrast_strings = CONTRAST, design_matrix = model,
        eBayes_trend = TRUE, eBayes_robust = TRUE))
    table <- result$results[[1L]]
    out <- data.frame(id = rownames(table), logFC = table$logFC, p = table$raw_pvalue, q = table$fdr_qvalue, stringsAsFactors = FALSE)
    attr(out, "df_nominal") <- stats::setNames(nominal, rownames(fit$coefficients))
    out
}

writeTsv <- function(table, path) {
    if (is.null(table)) return(invisible(NULL))
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

checks303 <- list()
addCheck303 <- function(check, cell, run, value, threshold, pass, note = "") {
    checks303[[length(checks303) + 1L]] <<- data.frame(check = check, cell = cell, run = run, value = as.character(value),
        threshold = threshold, pass = isTRUE(pass), note = note, stringsAsFactors = FALSE)
}

runOne303 <- function(cell, run) {
    seed <- 100000L + 10000L * cell$index + run
    k <- as.integer(cell$factors)
    started <- clock()
    prepared <- tryCatch({
        sim <- simulateData(cell, seed)
        quantified <- quantify(sim)
        elist <- quantified@args$limpa_dpc_quant_results$quantified_elist
        stopifnot(!anyNA(elist$E), identical(colnames(elist$E), sim$design$Run))
        TRUE
    }, error = \(e) e)
    if (inherits(prepared, "condition")) {
        return(list(rows = NULL, proteins = NULL, priors = NULL, checks = NULL,
            error = data.frame(cell = cell$cell, run = run, message = gsub("[\t\r\n]+", " ", conditionMessage(prepared)))))
    }
    design <- sim$design
    rownames(design) <- design$Run
    true_terms <- sim$scores
    ids <- rownames(elist$E)
    truth <- sim$truth
    null_ids <- ids[truth[ids] == 0]
    set.seed(100L * seed + 8L)
    oracle <- ids %in% sample(null_ids, 50L)
    imputed_any <- stats::setNames(rowSums(!elist$other$n.observations) > 0, ids)
    factors <- NULL
    quietly(factors <- computeRuvCovariates(quantified, k, oracle, RUV_PARAMETERS$ruv_grouping_variable))
    corrected <- elist
    corrected$E <- factors$adjusted[rownames(elist$E), colnames(elist$E), drop = FALSE]
    lab <- function(test) list(cell = cell$cell, run = run, test = test)
    arms <- list(
        A1 = \() routeTest303(elist, design),
        A2 = \() if (ncol(true_terms)) routeTest303(elist, design, true_terms) else routeTest303(elist, design),
        T0 = \() routeTest303(corrected, design, mode = "T0", k = k, label = lab("T0")),
        Ta1 = \() routeTest303(corrected, design, mode = "Ta1", k = k, label = lab("Ta1")),
        Td = \() routeTest303(corrected, design, mode = "Td", k = k, label = lab("Td")),
        Tb = \() routeTest303(elist, design, factors$W, label = lab("Tb")))
    tables <- list()
    rows <- list()
    errors <- NULL
    for (arm in names(arms)) {
        mark <- clock()
        set.seed(100L * seed + match(arm, names(arms)))
        outcome <- tryCatch(arms[[arm]](), error = \(e) e)
        if (inherits(outcome, "condition")) {
            errors <- rbind(errors, data.frame(cell = cell$cell, run = run, message = paste(arm, gsub("[\t\r\n]+", " ", conditionMessage(outcome)))))
            rows[[length(rows) + 1L]] <- runRow(cell, run, seed, arm, "crashed", NA, NULL, clock() - mark)
            next
        }
        tables[[arm]] <- outcome
        rows[[length(rows) + 1L]] <- runRow(cell, run, seed, arm, "ok", k, measure(outcome, truth), clock() - mark)
    }
    # P-L2: per protein, the nominal df, the imputation flag, the planted-null flag, the raw p of T0 and Ta1
    proteins <- NULL
    if (!is.null(tables$T0) && !is.null(tables$Ta1)) {
        d <- attr(tables$T0, "df_nominal")
        id <- tables$T0$id
        proteins <- data.frame(cell = cell$cell, run = run, df_nominal = unname(d[id]), imputed_any = unname(imputed_any[id]),
            is_null = unname(truth[id] == 0), p_T0 = tables$T0$p, p_Ta1 = tables$Ta1$p[match(id, tables$Ta1$id)],
            p_Td = if (!is.null(tables$Td)) tables$Td$p[match(id, tables$Td$id)] else NA_real_, stringsAsFactors = FALSE)
    }
    chk <- NULL
    if (checks_on && run == 1L) {
        # L-L3: Ta1 at k = 0 equals T0
        a <- routeTest303(corrected, design, mode = "T0", k = 0L)
        b <- routeTest303(corrected, design, mode = "Ta1", k = 0L)
        addCheck303("L-L3", cell$cell, run, identical(a$p, b$p), "Ta1 at k = 0 identical to T0", identical(a$p, b$p))
        # L-L2: the adjustment equals the closed form on a planted fit (an ordinary limma fit; limpa's dpcDE fit has the same slots)
        set.seed(3303L)
        Y <- matrix(stats::rnorm(100L * 12L), 100L, dimnames = list(sprintf("f%03d", 1:100), sprintf("s%02d", 1:12)))
        X <- stats::model.matrix(~ 0 + factor(rep(c("a", "b"), each = 6L)))
        f0 <- limma::lmFit(Y, X)
        f1 <- adjustLimpa303(f0, "Ta1", 2L)
        okL2 <- max(abs(f1$sigma^2 - f0$sigma^2 * f0$df.residual / (f0$df.residual - 2L))) < 1e-12 && all(f1$df.residual == f0$df.residual - 2L)
        addCheck303("L-L2", cell$cell, run, okL2, "sigma^2 = RSS/(d - k), df d - k", okL2)
        # L-L4: a planted case below the df floor is not tested (sigma NaN, df 0)
        f2 <- f0
        f2$df.residual[1L] <- 1L
        f3 <- adjustLimpa303(f2, "Ta1", 2L)
        addCheck303("L-L4", cell$cell, run, f3$df.residual[[1L]], "d - k < 1 gives df 0 and sigma NaN", f3$df.residual[[1L]] == 0 && is.nan(f3$sigma[[1L]]))
        # L-L1: T0 (with the sweep's own k and controls) equals the package's own correction-mode call, driven through the store
        L1 <- tryCatch({
            params <- resolveDIARuvCovariatesParameters(list(), grouping = "group", ruv_mode = "correction")
            saved <- list()
            store <- list(checkpoint = function(value, label, from = NULL) {
                saved[[label]] <<- value
                label
            })
            set.seed(100L * seed + 3L)
            value <- NULL
            quietly(value <- diaRuvCovariatesOperation("legacy")$kernel(quantified, params, store))
            state <- saved[[value$final]]
            pk <- NULL
            quietly(pk <- differentialAbundanceAnalysis(state, contrasts_tbl = data.frame(contrasts = CONTRAST, stringsAsFactors = FALSE),
                formula_string = FORMULA, da_q_val_thresh = Q_CUT, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
                args_row_id = "Protein.Ids", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
            tab_pkg <- pk$contrasts_results$results[[1L]]
            f_sweep <- NULL
            quietly(f_sweep <- computeRuvCovariates(quantified, value$best_k, value$controls, RUV_PARAMETERS$ruv_grouping_variable))
            corr_sweep <- elist
            corr_sweep$E <- f_sweep$adjusted[rownames(elist$E), colnames(elist$E), drop = FALSE]
            mine <- routeTest303(corr_sweep, design, mode = "T0")
            dmax <- max(abs(mine$p - tab_pkg$raw_pvalue[match(mine$id, rownames(tab_pkg))]))
            list(dmax = dmax, k = value$best_k)
        }, error = \(e) list(dmax = NA_real_, k = NA, err = conditionMessage(e)))
        addCheck303("L-L1", cell$cell, run, signif(L1$dmax, 3L), "max |p(T0-limpa) - p(package correction-mode call)| <= 1e-8 (driven through the store)",
            isTRUE(L1$dmax <= 1e-8), paste0("sweep k ", L1$k, if (!is.null(L1$err)) paste0("; ", substr(L1$err, 1L, 160L)) else ""))
        chk <- do.call(rbind, checks303)
    }
    list(rows = do.call(rbind, rows), proteins = proteins, priors = if (length(K303L$priors)) do.call(rbind, K303L$priors) else NULL,
        checks = chk, error = errors, seconds = clock() - started)
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cells <- cellTable()
if (!is.null(cells_wanted)) cells <- cells[cells_wanted]
all_results <- list()
for (cell in cells) {
    count <- if (cell$class == "core") runs_core else runs_stress
    if (count < 1L) next
    runs <- first_run + seq_len(count) - 1L
    mark <- clock()
    res <- parallel::mclapply(runs, \(run) tryCatch({ K303L$priors <- list(); runOne303(cell, run) },
        error = \(e) list(rows = NULL, proteins = NULL, priors = NULL, checks = NULL, seconds = NA,
            error = data.frame(cell = cell$cell, run = run, message = paste("UNIT CRASHED", gsub("[\t\r\n]+", " ", conditionMessage(e)))))),
        mc.cores = cores, mc.preschedule = FALSE)
    all_results[[cell$cell]] <- res
    message(sprintf("%s: %d runs in %.0f s", cell$cell, count, clock() - mark))
}
flat <- unlist(all_results, recursive = FALSE)
pull <- function(name) do.call(rbind, lapply(flat, function(x) if (is.list(x)) x[[name]] else NULL))
writeGz303 <- function(x, name) {
    if (is.null(x)) return(invisible(NULL))
    con <- gzfile(file.path(out_dir, name), "w")
    utils::write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    close(con)
}
writeTsv(pull("rows"), file.path(out_dir, sprintf("runs303-%s.tsv", job303)))
writeGz303(pull("proteins"), sprintf("proteins303-%s.tsv.gz", job303))
writeTsv(pull("priors"), file.path(out_dir, sprintf("priors303-%s.tsv", job303)))
if (!is.null(pull("error"))) writeTsv(pull("error"), file.path(out_dir, sprintf("errors303-%s.tsv", job303)))
if (checks_on && !is.null(pull("checks"))) writeTsv(pull("checks"), file.path(out_dir, sprintf("checks303-%s.tsv", job303)))
secs <- vapply(flat, function(x) if (is.list(x) && !is.null(x$seconds)) as.numeric(x$seconds) else NA_real_, numeric(1L))
writeTsv(data.frame(job = job303, runs = length(flat), seconds_mean = mean(secs, na.rm = TRUE), seconds_total = sum(secs, na.rm = TRUE),
    runs_crashed = sum(is.na(secs))), file.path(out_dir, sprintf("timing303-%s.tsv", job303)))
cat(sprintf("KIT-303 limpa %s finished: %d runs\n", job303, length(flat)))

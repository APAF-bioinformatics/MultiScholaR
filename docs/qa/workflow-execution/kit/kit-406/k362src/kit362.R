# KIT-362 runs: instrument checks + smoke + reproduction (--mode check), Stage 1 (--mode stage1), Stage 2 arms (--mode stage2).
# Rscript kit362.R --mode check|stage1|stage2 --work <dir with derived/samples.tsv, derived/rna.tsv> --out <dir>
#                  --stored <stored-summary.tsv> --pkg-root <checkout> [--arms A1,A2,...] [--t3b true]
# The test is the package's own: trxExpressionFilter, then trxDaFit and trxDaApply (the kernels the app's DA step runs; no GUI).
# The harness is KIT-347's lib.R (sourced unchanged) and da_summary of KIT-347's run-job.R (evaluated from the file unchanged).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "common.R"))
a <- k347_args()
mode <- a$mode
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
wr <- function(x, name) k347_write_tsv(x, file.path(a$out, name))
suppressPackageStartupMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
for (pkg in c("edgeR", "limma", "data.table")) if (!requireNamespace(pkg, quietly = TRUE)) stop362(pkg, " is not installed")

# da_summary exactly as KIT-347's run-job.R defines it (that file is a driver: it is parsed, only this assignment is evaluated)
for (e in parse(file.path(here, "k347", "run-job.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name("da_summary"))) eval(e, globalenv())
}
if (!is.function(da_summary)) stop362("da_summary was not found in KIT-347's run-job.R")
if (k347_gate_max(100L) != GATE_MAX) stop362("gate G is not 11 of 100")

stored <- read_stored(a$stored)
A_SET <- derive_A(stored)
samples <- k347_read_tsv(file.path(a$work, "derived", "samples.tsv"))
rna <- data.table::fread(file.path(a$work, "derived", "rna.tsv"), sep = "\t", data.table = FALSE, check.names = FALSE)
counts <- as.matrix(rna[, setdiff(names(rna), c("GeneID", "GeneName")), drop = FALSE])
rownames(counts) <- rna$GeneID
storage.mode(counts) <- "double"
rm(rna)
if (!setequal(colnames(counts), samples$patient) || anyDuplicated(rownames(counts))) stop362("the count table does not match the sample key")
cat("KIT-362", mode, "| genes", nrow(counts), "| patients", ncol(counts), "| A genes", length(A_SET), "\n")

# --- labels --------------------------------------------------------------------------------------------------------------
labels_for <- function(kind, i, n = NA_integer_) {
    s <- samples
    if (kind == "perm") {
        s$icu <- k347_permute_labels(s, k347_unit_seed("perm", 0L, i))
    } else if (kind == "wrongseed") {   # the deliberately wrong seed of the smoke: the seed of permutation i + 1
        s$icu <- k347_permute_labels(s, k347_unit_seed("perm", 0L, i + 1L))
    } else if (kind == "unstrat") {
        set.seed(k362_seed("unstrat", 0L, i), kind = "Mersenne-Twister", sample.kind = "Rejection")
        s$icu <- s$icu[sample.int(nrow(s))]
    } else if (kind == "sub") {
        keep <- k347_draw(s, n, k362_seed("sub_draw", n, i))
        s <- s[s$patient %in% keep, , drop = FALSE]
        s$icu <- k347_permute_labels(s, k362_seed("sub_perm", n, i))
    } else stop362("unknown label kind ", kind)
    s[order(s$patient), , drop = FALSE]
}

# --- the tests -----------------------------------------------------------------------------------------------------------
#' Wilcoxon rank-sum, two-sided, normal approximation with the tie and continuity corrections (wilcox.test's own formulas), per row.
wilcox_rows <- function(x, in_icu) {
    n1 <- sum(in_icu); n2 <- sum(!in_icu); N <- n1 + n2
    st <- t(apply(x, 1L, function(v) {
        r <- rank(v)
        tt <- tabulate(match(r, unique(r)))
        c(sum(r[in_icu]), sum(tt^3 - tt))
    }))
    z <- st[, 1L] - n1 * (n1 + 1) / 2 - n1 * n2 / 2
    sigma <- sqrt((n1 * n2 / 12) * ((N + 1) - st[, 2L] / (N * (N - 1))))
    z <- (z - sign(z) * 0.5) / sigma
    pmin(1, 2 * pmin(stats::pnorm(z), stats::pnorm(z, lower.tail = FALSE)))
}

A2_AVAILABLE <- tryCatch(any(vapply(c("DGEList", "default"), function(cl) "legacy" %in% names(formals(utils::getS3method("glmQLFit", cl, envir = asNamespace("edgeR")))), NA)),
    error = function(e) FALSE)
A3_AVAILABLE <- exists("estimateGLMRobustDisp", envir = asNamespace("edgeR"), inherits = FALSE)

#' One arm's test on the filtered counts: data.frame(gene, p, logFC) (any row order).
arm_fit <- function(fit_id, fc, group) {
    pdata <- data.frame(Run = colnames(fc), group = group, row.names = colnames(fc), stringsAsFactors = FALSE)
    if (fit_id == "shipped") {
        fit <- ns$trxDaFit(fc, pdata, FORMULA)
        tt <- ns$trxDaApply(fit, CONTRAST_ENTRY)$results[[1L]]$top_table
        out <- data.frame(gene = rownames(tt), p = tt$PValue, logFC = tt$logFC, stringsAsFactors = FALSE)
        attr(out, "df_prior") <- fit$df.prior
        return(out)
    }
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = fc, group = pdata$group), method = "TMM")
    if (fit_id == "wilcoxon") {
        cp <- edgeR::cpm(dge)   # TMM-normalised CPM
        return(data.frame(gene = rownames(cp), p = wilcox_rows(cp, group == "ICU"), logFC = NA_real_, stringsAsFactors = FALSE))
    }
    design <- ns$trxDaModelMatrix(pdata, FORMULA)
    cm <- ns$trxContrastMatrix(ns$trxParseContrastEntry(CONTRAST_ENTRY), design)
    if (fit_id %in% c("A1", "A2", "A3")) {
        dge <- edgeR::estimateDisp(dge, design, robust = fit_id != "A1")
        if (fit_id == "A3") {
            dge <- edgeR::estimateGLMRobustDisp(dge, design)
            if (is.null(dge$weights)) stop("A3: estimateGLMRobustDisp returned no weights")
        }
        fit <- switch(fit_id,
            A1 = edgeR::glmQLFit(dge, design, robust = FALSE),
            A2 = edgeR::glmQLFit(dge, design, robust = TRUE, legacy = TRUE),
            A3 = edgeR::glmQLFit(dge, design, robust = TRUE))
        lrt <- edgeR::glmQLFTest(fit, contrast = cm[, 1L])
        tt <- edgeR::topTags(lrt, n = Inf, sort.by = "PValue")$table
        return(data.frame(gene = rownames(tt), p = tt$PValue, logFC = tt$logFC, stringsAsFactors = FALSE))
    }
    if (fit_id %in% c("A4a", "A4b")) {
        v <- if (fit_id == "A4a") limma::voom(dge, design) else limma::voomWithQualityWeights(dge, design)
        f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), cm))
        tt <- limma::topTable(f, coef = 1L, number = Inf, sort.by = "none")
        return(data.frame(gene = rownames(tt), p = tt$P.Value, logFC = tt$logFC, stringsAsFactors = FALSE))
    }
    stop362("unknown test ", fit_id)
}

# --- one arm over permutations -------------------------------------------------------------------------------------------
tmp_root <- file.path(tempdir(), "k362-da")
dir.create(file.path(tmp_root, "tables"), recursive = TRUE, showWarnings = FALSE)

#' Run one arm. Returns list(perm, gene, calls, p). `extras(i, res, d, ok, bh, gi)` is called after each good permutation.
run_arm <- function(arm_id, perms, write = TRUE, keep_p = FALSE, extras = NULL) {
    spec <- ARMS[[arm_id]]
    genes_all <- rownames(counts)
    z <- setNames(integer(length(genes_all)), genes_all)
    tested <- r05 <- r001 <- tested_read <- r05_read <- r001_read <- bhc <- bhc_read <- z
    perm_rows <- list(); call_rows <- list(); p_list <- list()
    for (i in perms) {
        t0 <- proc.time()[["elapsed"]]
        row <- list(arm = arm_id, perm = i, status = "ok", n_tested = NA_integer_, n_bh_sig = NA_integer_, share_p05 = NA_real_,
            top20 = NA_character_, share05_nonA = NA_real_, nA_calls = NA_integer_, nonA_calls = NA_integer_, secs = NA_real_)
        res <- tryCatch({
            s <- labels_for(spec$labels, i, if (is.null(spec$n)) NA_integer_ else spec$n)
            group <- ifelse(s$icu == 1L, "ICU", "nonICU")
            fc <- ns$trxExpressionFilter(counts[, s$patient, drop = FALSE], group)$filtered_counts
            list(s = s, group = group, fc = fc, fit = arm_fit(spec$fit, fc, group))
        }, error = function(e) e)
        if (inherits(res, "error")) {
            row$status <- paste0("error: ", k347_clean_message(conditionMessage(res)))
            row$secs <- round(proc.time()[["elapsed"]] - t0, 2)
            perm_rows[[length(perm_rows) + 1L]] <- as.data.frame(row, stringsAsFactors = FALSE)
            next
        }
        d <- res$fit[order(res$fit$p), , drop = FALSE]
        ok <- is.finite(d$p)
        utils::write.table(data.frame(feature_id = d$gene, contrast = "ICU_vs_nonICU", assay = "transcriptomics", p = d$p, s_own = NA_real_),
            file.path(tmp_root, "tables", "da.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        sm <- da_summary(list(exit = "completed", wd = tmp_root), "transcriptomics", sprintf("null-transcriptomics-%03d", i))
        gi <- d$gene[ok]; p_ok <- d$p[ok]
        bh <- stats::p.adjust(p_ok, "BH")
        sig <- bh < K347$alpha
        isA <- gi %in% names(A_SET)
        row$n_tested <- as.integer(sm$n_tested); row$n_bh_sig <- as.integer(sm$n_bh_sig); row$share_p05 <- sm$share_p05; row$top20 <- sm$top20
        row$share05_nonA <- mean(p_ok[!isA] < K347$alpha)
        row$nA_calls <- sum(sig & isA); row$nonA_calls <- sum(sig & !isA)
        tested[gi] <- tested[gi] + 1L
        r05[gi] <- r05[gi] + (p_ok < 0.05); r001[gi] <- r001[gi] + (p_ok < 0.001)
        bhc[gi[sig]] <- bhc[gi[sig]] + 1L
        if (i %in% READ_PERMS) {
            tested_read[gi] <- tested_read[gi] + 1L
            r05_read[gi] <- r05_read[gi] + (p_ok < 0.05); r001_read[gi] <- r001_read[gi] + (p_ok < 0.001)
            bhc_read[gi[sig]] <- bhc_read[gi[sig]] + 1L
        }
        if (any(sig)) call_rows[[length(call_rows) + 1L]] <- data.frame(arm = arm_id, perm = i, gene = gi[sig], p = p_ok[sig], bh = bh[sig],
            logFC = d$logFC[ok][sig], stringsAsFactors = FALSE)
        if (keep_p) p_list[[as.character(i)]] <- setNames(d$p, d$gene)
        if (!is.null(extras)) extras(i, res, d, ok, bh, gi)
        row$secs <- round(proc.time()[["elapsed"]] - t0, 2)
        perm_rows[[length(perm_rows) + 1L]] <- as.data.frame(row, stringsAsFactors = FALSE)
        if (i %% 10L == 0L) cat(arm_id, "permutation", i, "done,", row$secs, "s\n")
    }
    perm_df <- do.call(rbind, perm_rows)
    keep <- tested > 0L
    gene_df <- data.frame(arm = arm_id, gene = names(tested)[keep], n_tested = tested[keep], rej05_all = r05[keep], rej001_all = r001[keep],
        n_tested_read = tested_read[keep], rej05_read = r05_read[keep], rej001_read = r001_read[keep], bhcalls_all = bhc[keep],
        bhcalls_read = bhc_read[keep], row.names = NULL, stringsAsFactors = FALSE)
    calls_df <- if (length(call_rows)) do.call(rbind, call_rows) else
        data.frame(arm = character(), perm = integer(), gene = character(), p = numeric(), bh = numeric(), logFC = numeric())
    if (write) {
        wr(perm_df, paste0("arm-", arm_id, "-perm.tsv")); wr(gene_df, paste0("arm-", arm_id, "-gene.tsv")); wr(calls_df, paste0("arm-", arm_id, "-calls.tsv"))
    }
    list(perm = perm_df, gene = gene_df, calls = calls_df, p = p_list)
}

#' The stored KIT-347 row against an arm's permutation rows (the shipped arm on the frozen seeds must reproduce it exactly).
compare_stored <- function(perm_df) {
    do.call(rbind, lapply(seq_len(nrow(perm_df)), function(k) {
        r <- perm_df[k, ]; s <- stored[stored$perm == r$perm, ]
        e <- r$status == "ok"
        same <- c(n_tested = e && isTRUE(r$n_tested == s$n_tested), n_bh_sig = e && isTRUE(r$n_bh_sig == s$n_bh_sig),
            share_p05 = e && isTRUE(abs(r$share_p05 - s$share_p05) < 1e-9), top20 = e && isTRUE(identical(r$top20, s$top20)))
        data.frame(perm = r$perm, stored_n_bh_sig = s$n_bh_sig, n_bh_sig = r$n_bh_sig, t(same), all_equal = all(same), row.names = NULL)
    }))
}

versions_table <- function() data.frame(item = c("R", "platform", "edgeR", "limma", "MultiScholaR", "lockfile_sha256", "cores", "A2_legacy_argument", "A3_estimateGLMRobustDisp"),
    value = c(R.version.string, R.version$platform, as.character(utils::packageVersion("edgeR")), as.character(utils::packageVersion("limma")),
        as.character(utils::packageVersion("MultiScholaR")), k347_sha256(file.path(a[["pkg-root"]], "packaging", "multischolar.lock.json")),
        as.character(parallel::detectCores()), as.character(A2_AVAILABLE), as.character(A3_AVAILABLE)))

# =============================================================================================================================
if (mode == "check") {
    wr(versions_table(), "versions.tsv")
    checks <- list()
    add <- function(name, ok, detail = "") { checks[[length(checks) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail)); cat("check", name, if (isTRUE(ok)) "ok" else "FAILED", detail, "\n") }
    # the sample key: 100 patients, ICU 50 / 50, sex strata as in KIT-347's analysis-set-counts
    tab <- table(icu = samples$icu, sex = samples$sex)
    add("sample key: 100 patients, ICU 50/50, strata F 21/17 and M 29/33", nrow(samples) == 100L && sum(samples$icu == 1L) == 50L &&
        identical(as.integer(tab["0", "female"]), 21L) && identical(as.integer(tab["1", "female"]), 17L) &&
        identical(as.integer(tab["0", "male"]), 29L) && identical(as.integer(tab["1", "male"]), 33L), paste(c(tab), collapse = "/"))
    add("component A reproduced from the stored top-20 lists (16 genes, the listed counts)",
        identical(A_SET[sort(names(A_SET))], A_EXPECTED[sort(names(A_EXPECTED))]), paste(names(A_SET), A_SET, collapse = " "))
    # the rank test against wilcox.test
    s1 <- labels_for("perm", 1L)
    g1 <- ifelse(s1$icu == 1L, "ICU", "nonICU")
    fc1 <- ns$trxExpressionFilter(counts[, s1$patient, drop = FALSE], g1)$filtered_counts
    cp1 <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(fc1, group = g1), method = "TMM"))
    mine <- wilcox_rows(cp1[1:200, ], g1 == "ICU")
    base <- vapply(1:200, function(k) suppressWarnings(stats::wilcox.test(cp1[k, g1 == "ICU"], cp1[k, g1 != "ICU"], exact = FALSE, correct = TRUE)$p.value), 0)
    add("Wilcoxon rows agree with wilcox.test (200 genes, tolerance 1e-10)", isTRUE(all.equal(mine, base, tolerance = 1e-10)), format(max(abs(mine - base)), digits = 3))
    # the smoke: every arm on permutations 1 and 2 (A6: draws 1 and 2); the shipped arm against the stored rows; the wrong seed must mismatch
    smoke_perms <- 1:2
    sm <- list(); P <- list()
    for (id in c("shipped", "shipped_wrongseed", "wilcoxon", "A1", "A2", "A3", "A4a", "A4b", "A5", "A6n6")) {
        if (id == "A2" && !A2_AVAILABLE) { sm[[id]] <- data.frame(arm = id, perm = NA, status = "unavailable: glmQLFit has no legacy argument", secs = NA, n_bh_sig = NA, differs_from_shipped = NA); next }
        if (id == "A3" && !A3_AVAILABLE) { sm[[id]] <- data.frame(arm = id, perm = NA, status = "unavailable: estimateGLMRobustDisp missing", secs = NA, n_bh_sig = NA, differs_from_shipped = NA); next }
        P[[id]] <- run_arm(id, if (id == "shipped_wrongseed") 1L else smoke_perms, write = FALSE, keep_p = TRUE)
        pr <- P[[id]]$perm
        differs <- vapply(seq_len(nrow(pr)), function(k) {
            ref <- P[["shipped"]]$p[[as.character(pr$perm[k])]]; mine <- P[[id]]$p[[as.character(pr$perm[k])]]
            if (is.null(ref) || is.null(mine) || id %in% c("shipped", "A5", "A6n6", "shipped_wrongseed")) return(NA)
            m <- intersect(names(ref), names(mine)); any(abs(ref[m] - mine[m]) > 1e-12, na.rm = TRUE)
        }, NA)
        sm[[id]] <- data.frame(arm = id, perm = pr$perm, status = pr$status, secs = pr$secs, n_bh_sig = pr$n_bh_sig, differs_from_shipped = differs)
    }
    smoke <- do.call(rbind, sm)
    wr(smoke, "smoke.tsv")
    cs <- compare_stored(P[["shipped"]]$perm)
    add("smoke: the shipped arm reproduces the stored rows of permutations 1 and 2", all(cs$all_equal), paste(cs$n_bh_sig, "vs stored", cs$stored_n_bh_sig, collapse = "; "))
    cw <- compare_stored(P[["shipped_wrongseed"]]$perm)
    add("smoke: a deliberately wrong seed is reported as a mismatch (failure path)", !all(cw$all_equal), paste("wrong-seed", cw$n_bh_sig, "vs stored", cw$stored_n_bh_sig))
    for (id in c("wilcoxon", "A1", "A4a", "A4b", "A5", "A6n6")) add(paste("smoke:", id, "runs on both permutations"), all(smoke$status[smoke$arm == id] == "ok"), paste(smoke$status[smoke$arm == id], collapse = " | "))
    if (A2_AVAILABLE) add("smoke: A2 runs (the legacy argument exists)", all(smoke$status[smoke$arm == "A2"] == "ok"), paste(smoke$status[smoke$arm == "A2"], collapse = " | "))
    a3 <- smoke[smoke$arm == "A3", ]
    a3_ok <- A3_AVAILABLE && all(a3$status == "ok") && all(a3$differs_from_shipped %in% TRUE)
    wr(data.frame(arm = c("A2", "A3"), available = c(A2_AVAILABLE, a3_ok),
        reason = c(if (A2_AVAILABLE) "legacy argument present" else "no legacy argument in glmQLFit",
            if (a3_ok) "weights change the p-values" else paste("A3 unavailable or inert:", paste(a3$status, a3$differs_from_shipped, collapse = " | ")))), "availability.tsv")
    # Stage 2 projection from the smoke timings (100 permutations per arm; A6 at 3 sizes, priced at the 6-per-group time x 3)
    secs <- tapply(smoke$secs, smoke$arm, mean, na.rm = TRUE)
    arm_secs <- c(A1 = secs[["A1"]], A2 = if (A2_AVAILABLE) secs[["A2"]] else 0, A3 = if (a3_ok) secs[["A3"]] else 0, A4a = secs[["A4a"]], A4b = secs[["A4b"]], A5 = secs[["A5"]], A6 = 3 * secs[["A6n6"]])
    proj <- data.frame(arm = names(arm_secs), secs_per_permutation = round(arm_secs, 2), hours_100 = round(arm_secs * 100 / 3600, 2))
    wr(rbind(proj, data.frame(arm = "TOTAL_compute_hours", secs_per_permutation = NA, hours_100 = round(sum(proj$hours_100), 2))), "projection.tsv")
    checks_df <- do.call(rbind, checks)
    wr(checks_df, "check-instrument.tsv")
    if (!all(checks_df$ok)) { cat("INSTRUMENT CHECKS FAILED: the reproduction is not run\n"); quit(status = 1L) }
    # the reproduction (the shipped arm on the 100 frozen seeds) and the negative control (the rank test on the same permutations)
    rep <- run_arm("shipped", 1:100)
    cmp <- compare_stored(rep$perm)
    wr(cmp, "reproduction.tsv")
    wil <- run_arm("wilcoxon", 1:100)
    res <- data.frame(item = c("reproduced_all_100", "n_rows_equal", "permutations_with_discovery_shipped", "permutations_with_discovery_stored", "wilcoxon_permutations_ok",
        "wilcoxon_permutations_with_discovery", "wilcoxon_passes_gate_G"),
        value = c(all(cmp$all_equal), sum(cmp$all_equal), sum(rep$perm$n_bh_sig > 0, na.rm = TRUE), sum(stored$n_bh_sig > 0),
            sum(wil$perm$status == "ok"), sum(wil$perm$n_bh_sig > 0, na.rm = TRUE), sum(wil$perm$n_bh_sig > 0, na.rm = TRUE) <= GATE_MAX && all(wil$perm$status == "ok")))
    wr(res, "check-result.tsv")
    print(res)
    if (!all(cmp$all_equal)) quit(status = 2L)   # an instrument defect (VAL-54), not a result
}

# =============================================================================================================================
if (mode == "stage1") {
    wr(versions_table(), "versions.tsv")
    real <- samples[order(samples$patient), , drop = FALSE]
    grp_real <- ifelse(real$icu == 1L, "ICU", "nonICU")
    fc0 <- ns$trxExpressionFilter(counts[, real$patient, drop = FALSE], grp_real)$filtered_counts
    dge0 <- edgeR::calcNormFactors(edgeR::DGEList(fc0, group = grp_real), method = "TMM")
    cp <- edgeR::cpm(dge0)
    mlc <- rowMeans(edgeR::cpm(dge0, log = TRUE))
    dec <- ceiling(10 * rank(mlc, ties.method = "first") / length(mlc))
    share <- cp / rowSums(cp)
    srt <- t(apply(share, 1L, sort, decreasing = TRUE))
    maxj <- max.col(cp, ties.method = "first")
    p99med <- apply(cp, 1L, function(v) stats::quantile(v, 0.99, names = FALSE) / stats::median(v))
    static <- data.frame(gene = rownames(fc0), mean_logcpm = mlc, decile = dec, max_share = srt[, 1L], share2 = srt[, 2L], share3 = srt[, 3L],
        p99_over_median = p99med, isA = rownames(fc0) %in% names(A_SET), row.names = NULL, stringsAsFactors = FALSE)
    wr(static, "stage1-gene-static.tsv")
    wr(data.frame(set = c(rep("A", length(A_SET)), rep("C", length(C_PERMS)), rep("READ", length(READ_PERMS)), rep("SEL", length(SEL_PERMS))),
        member = c(names(A_SET), C_PERMS, READ_PERMS, SEL_PERMS), appearances = c(as.integer(A_SET), rep(NA, length(C_PERMS) + length(READ_PERMS) + length(SEL_PERMS)))), "stage1-components.tsv")
    # the same sample holding the largest share of several recurrent genes? (anonymised: counts only)
    set.seed(362L)
    mj_A <- maxj[match(names(A_SET), rownames(fc0))]
    mult <- sort(as.integer(table(mj_A)), decreasing = TRUE)
    pool <- split(which(!static$isA), static$decile[!static$isA])
    base_distinct <- replicate(2000L, length(unique(maxj[vapply(static$decile[match(names(A_SET), static$gene)], function(dc) { cand <- pool[[as.character(dc)]]; cand[sample.int(length(cand), 1L)] }, 1L)])))
    wr(data.frame(item = c("A genes", "distinct samples holding the largest share", "multiplicity of those samples (descending)", "same statistic, decile-matched non-A genes: median",
        "same, 2.5th percentile", "same, 97.5th percentile", "share of 2000 random sets with at most as many distinct samples"),
        value = c(length(mj_A), length(unique(mj_A)), paste(mult, collapse = ","), stats::median(base_distinct), stats::quantile(base_distinct, 0.025, names = FALSE),
            stats::quantile(base_distinct, 0.975, names = FALSE), mean(base_distinct <= length(unique(mj_A))))), "stage1-cooccurrence.tsv")
    # H6 from the seeds, the sample key and the stored n_bh_sig (no fit)
    h6 <- do.call(rbind, lapply(1:100, function(i) { lab <- k347_permute_labels(samples, k347_unit_seed("perm", 0L, i))
        agree <- sum(lab == samples$icu)
        data.frame(perm = i, agree = agree, departure = abs(agree - 50L), n_bh_sig_stored = stored$n_bh_sig[stored$perm == i], in_C = i %in% C_PERMS) }))
    wr(h6, "stage1-h6.tsv")
    # the shipped arm with the extras: dispersion (genewise against trended), the robust prior df, the A-gene calls against the largest sample
    lr_sum <- dfp_sum <- dfp_inf <- dfp_n <- setNames(numeric(nrow(fc0)), rownames(fc0))
    uni <- list(); h1ii <- list()
    extras <- function(i, res, d, ok, bh, gi) {
        uni[[length(uni) + 1L]] <<- data.frame(perm = i, same_gene_set = setequal(rownames(res$fc), rownames(fc0)), n_genes = nrow(res$fc))
        pdata <- data.frame(Run = colnames(res$fc), group = res$group, row.names = colnames(res$fc), stringsAsFactors = FALSE)
        dge <- edgeR::estimateDisp(edgeR::calcNormFactors(edgeR::DGEList(res$fc, group = res$group), method = "TMM"), ns$trxDaModelMatrix(pdata, FORMULA), robust = TRUE)
        g <- rownames(res$fc); g0 <- g[g %in% names(lr_sum)]
        lr <- setNames(log2(dge$tagwise.dispersion / dge$trended.dispersion), g)
        lr_sum[g0] <<- lr_sum[g0] + lr[g0]
        dfp <- attr(res$fit, "df_prior"); if (length(dfp) == 1L) dfp <- rep(dfp, length(g)); dfp <- setNames(as.numeric(dfp), g)
        dfp_sum[g0] <<- dfp_sum[g0] + pmin(dfp[g0], 1000); dfp_inf[g0] <<- dfp_inf[g0] + is.infinite(dfp[g0]); dfp_n[g0] <<- dfp_n[g0] + 1
        sig <- bh < K347$alpha
        ga <- gi[sig & gi %in% names(A_SET)]
        if (length(ga)) {
            j <- maxj[match(ga, rownames(fc0))]
            lfc <- d$logFC[ok][match(ga, gi)]
            grp <- res$s$icu[match(real$patient[j], res$s$patient)]
            h1ii[[length(h1ii) + 1L]] <<- data.frame(perm = i, gene = ga, logFC = lfc, largest_sample_group = ifelse(grp == 1L, "ICU", "nonICU"),
                follows = (lfc > 0) == (grp == 1L), stringsAsFactors = FALSE)
        }
    }
    sh <- run_arm("shipped", 1:100, extras = extras)
    cmp <- compare_stored(sh$perm)
    wr(cmp, "reproduction.tsv")
    wr(do.call(rbind, uni), "stage1-universe.tsv")
    wr(if (length(h1ii)) do.call(rbind, h1ii) else data.frame(perm = integer(), gene = character(), logFC = numeric(), largest_sample_group = character(), follows = logical()), "stage1-h1ii.tsv")
    wr(data.frame(gene = names(lr_sum), mean_log2_tagwise_over_trended = lr_sum / dfp_n, mean_df_prior_capped1000 = dfp_sum / dfp_n, share_df_prior_inf = dfp_inf / dfp_n,
        row.names = NULL, stringsAsFactors = FALSE), "stage1-dispersion-gene.tsv")
    cat("stage 1: reproduced", sum(cmp$all_equal), "of 100\n")
    if (!all(cmp$all_equal)) quit(status = 2L)
}

# =============================================================================================================================
if (mode == "stage2") {
    wr(versions_table(), "versions.tsv")
    arms <- strsplit(a$arms, ",", fixed = TRUE)[[1L]]
    if (identical(a$t3b, "true")) arms <- union(arms, "wilcoxon_unstrat")
    status <- list()
    for (id in arms) {
        if (!id %in% names(ARMS) || id %in% c("shipped_wrongseed")) stop362("unknown arm ", id)
        if ((id == "A2" && !A2_AVAILABLE) || (id == "A3" && !A3_AVAILABLE)) {
            status[[id]] <- data.frame(arm = id, status = "unavailable", secs = NA); next
        }
        t0 <- proc.time()[["elapsed"]]
        r <- run_arm(id, 1:100)
        status[[id]] <- data.frame(arm = id, status = paste0(sum(r$perm$status == "ok"), " of 100 ok"), secs = round(proc.time()[["elapsed"]] - t0, 1))
    }
    wr(do.call(rbind, status), "stage2-status.tsv")
}

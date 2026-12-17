# KIT-450 arm M (median centring done in the harness; addendum rev 3, sha256 in the ledger row VAL-1138). Not an app option; nothing in R/ is
# changed. Needs lib447.R, omic.R (constants), lib450.R and runs.R sourced first. Per-feature data stay on the runner.

# C's none aggregates the anchors come from (R2 and artifact k450-c): the package BH row, and the protein T3 higher-in-ICU counts
# (found_by_ours = 71 / 94). The none unit of this job must reproduce them exactly (K450M-06).
K450M_NONE <- data.frame(omic = c("protein", "lipid", "metabolite"), tested = c(737L, 641L, 111L), called = c(148L, 240L, 30L),
    higher = c(105L, 139L, 24L), lower = c(43L, 101L, 6L), stringsAsFactors = FALSE)
K450M_PROTEIN_T3 <- c(ours_called = 76L, theirs_called = 94L, both = 71L)
K450M_ORDER <- c("protein", "lipid", "metabolite")

#' The centring vector (M2.2): s_j = the median, over the features observed in sample j, of (N_ij - a_i), a_i = the mean of feature i over the
#' samples in which it is observed. Missing cells do not enter. A sample with no observed cell stops.
k450_centre <- function(N) {
    a <- rowMeans(N, na.rm = TRUE)
    a[is.nan(a)] <- NA_real_
    R <- N - a
    s <- vapply(seq_len(ncol(N)), function(j) { v <- R[, j]; v <- v[is.finite(v)]; if (length(v)) stats::median(v) else NA_real_ }, numeric(1))
    names(s) <- colnames(N)
    if (anyNA(s)) stop("a sample has no observed value")
    s
}

#' The app's DA model refitted on a matrix (M2.4; constants from the package at 4b3aeb60f, see the addendum): `~ 0 + group`, unweighted and
#' unblocked lmFit, features with no value dropped, contrasts.fit, eBayes(trend, robust), proteins: treat(lfc = 0, trend, robust).
k450_refit_da <- function(M, design, protein = FALSE) {
    dm <- as.data.frame(design, stringsAsFactors = FALSE); dm$Run <- as.character(dm$Run); rownames(dm) <- dm$Run
    dm$group <- factor(as.character(dm$group))
    if (!setequal(levels(dm$group), c("ICU", "nonICU"))) stop("the design groups are not ICU and nonICU")
    X <- stats::model.matrix(~ 0 + group, stats::model.frame(~ 0 + group, dm))
    M <- M[, rownames(X), drop = FALSE]
    M <- M[rowSums(!is.na(M)) > 0L, , drop = FALSE]
    fit <- limma::lmFit(M, X)
    cm <- limma::makeContrasts(contrasts = "groupICU - groupnonICU", levels = colnames(X))
    eb <- limma::eBayes(limma::contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
    res <- if (protein) limma::treat(eb, lfc = 0, trend = TRUE, robust = TRUE) else eb
    data.frame(feature_id = rownames(M), log2fc = unname(res$coefficients[, 1L]), p = unname(res$p.value[, 1L]), stringsAsFactors = FALSE)
}

#' M2.5(a): the refit on D against the none unit's DA table. Same tested features; log2fc, -log10 p and the BH p within the one contrast and
#' assay differ by at most tol; the same called, higher, lower counts. Its own comparison (not k450_control, which needs called_own).
k450_refit_control <- function(unit_tbl, refit, tol = 1e-6) {
    fin <- function(d) d[is.finite(d$p) & is.finite(d$log2fc), , drop = FALSE]
    a <- fin(unit_tbl); b <- fin(refit)
    out <- function(same, d = rep(NA_real_, 3), ce = NA) data.frame(rows_unit = nrow(a), rows_refit = nrow(b), same_features = same, max_diff_log2fc = d[[1L]],
        max_diff_neglog10p = d[[2L]], max_diff_padj = d[[3L]], counts_equal = ce, pass = isTRUE(same) && all(!is.na(d)) && all(d <= tol) && isTRUE(ce), stringsAsFactors = FALSE)
    if (anyDuplicated(a$feature_id) || anyDuplicated(b$feature_id) || !setequal(a$feature_id, b$feature_id)) return(out(FALSE))
    b <- b[match(a$feature_id, b$feature_id), , drop = FALSE]
    nl <- function(p) -log10(pmax(p, .Machine$double.xmin)); adj <- function(p) stats::p.adjust(p, "BH")
    d <- c(max(abs(a$log2fc - b$log2fc)), max(abs(nl(a$p) - nl(b$p))), max(abs(adj(a$p) - adj(b$p))))
    cnt <- function(x, p) { q <- adj(p); c(sum(q < K450$alpha), sum(q < K450$alpha & x > 0), sum(q < K450$alpha & x < 0)) }
    out(TRUE, d, identical(cnt(a$log2fc, a$p), cnt(b$log2fc, b$p)))
}

k450_read_matrix <- function(f) {
    x <- k450_fread(f); m <- as.matrix(x[, -1L, drop = FALSE]); storage.mode(m) <- "double"; rownames(m) <- as.character(x[[1L]]); m
}

#' D equals N where both exist: same samples, the features of D a subset of N, the same missing cells, maximum difference at most 1e-12.
k450_d_equals_n <- function(D, N) {
    if (!all(rownames(D) %in% rownames(N)) || !setequal(colnames(D), colnames(N))) return(list(ok = FALSE, max_diff = NA_real_))
    Nn <- N[rownames(D), colnames(D), drop = FALSE]
    if (!identical(is.na(D), is.na(Nn))) return(list(ok = FALSE, max_diff = NA_real_))
    d <- if (all(is.na(D))) 0 else max(abs(D - Nn), na.rm = TRUE)
    list(ok = d <= 1e-12, max_diff = d)
}

#' Per-sample summary (M4): group means of s_j and of the missing share, the difference of the group means, and Spearman(s_j, missing share).
k450_sample_summary <- function(o, s, miss, grp, n_features) {
    one <- function(g, sel) data.frame(omic = o, group = g, n_samples = sum(sel), n_features = n_features, mean_s = mean(s[sel]), delta_s = NA_real_,
        mean_missing_share = mean(miss[sel]), spearman_s_missing = NA_real_, s_min = NA_real_, s_median = NA_real_, s_max = NA_real_, stringsAsFactors = FALSE)
    all <- one("all", rep(TRUE, length(s))); icu <- one("ICU", grp == "ICU"); non <- one("nonICU", grp == "nonICU")
    all$delta_s <- icu$mean_s - non$mean_s; all$spearman_s_missing <- k447_spearman(s, miss)[["rho"]]
    all$s_min <- min(s); all$s_median <- stats::median(s); all$s_max <- max(s)
    rbind(all, icu, non)
}

k450_shift_profile <- function(o, a, b, axis, profile) {
    x <- k450_shift(o, a, b, axis); x$profile <- profile; x[, c("omic", "profile", "decile", "n", "median_shift")]
}

#' arm `median` has no app call: its `app_call` rows are not written (K450M-08).
k450_drop_median_app_call <- function(tabs) {
    if (!is.null(tabs$b_calls)) tabs$b_calls <- tabs$b_calls[!(tabs$b_calls$arm == "median" & tabs$b_calls$call_rule == "app_call"), , drop = FALSE]
    if (!is.null(tabs$b_overlap)) tabs$b_overlap <- tabs$b_overlap[!(tabs$b_overlap$arm == "median" & tabs$b_overlap$our_call == "app_call"), , drop = FALSE]
    tabs
}

k450_run_m <- function(cfg) {
    tabs <- list(); S <- NULL; halt <- FALSE
    files <- vapply(names(K450_SHA), function(o) k450_counted_path(cfg$da_dir, o), character(1))
    k447_stage("inputs", function() {
        if (!isTRUE(cfg$skip_pins)) {
            for (o in names(K450_UNITS)) if (!identical(k347_sha256(files[[o]]), K450_SHA[[o]])) stop("a counted DA table does not have its pinned sha256")
            k447_note("counted DA tables", "sha256 equal to the pins (protein, lipid, metabolite)", "PASS")
        }
        S <<- k450_load_inputs(cfg, files[names(K450_UNITS)])
    })
    if (is.null(S)) stop("the inputs were not loaded")
    pth <- function(prefix, o) file.path(cfg$private, paste0(prefix, "-c-none-", K450_UNITS[[o]], ".tsv"))
    for (o in K450M_ORDER) k447_stage(paste0("omic:", o), function() {
        if (halt) { k447_note(paste0("omic not run (", o, ")"), "the protein control failed first", "INFO"); return(invisible(NULL)) }
        stopo <- function(why) { k447_note(paste0("omic stopped (", o, ")"), why, "FAIL"); if (identical(o, "protein")) halt <<- TRUE; invisible(NULL) }
        fn <- file.path(cfg$private, paste0("da-c-none-", K450_UNITS[[o]], ".tsv"))
        need <- c(fn, pth("matN", o), pth("matD", o), pth("design", o), pth("ann", o))
        if (!all(file.exists(need))) return(stopo("a file of the none unit is missing"))
        # (b) this job's none unit reproduces C's none aggregates
        src <- k450_sources(S, o)
        pc <- k450_pkg(files[[o]], o); pn <- k450_pkg(fn, o)
        none_tabs <- k450_measure(o, pn, src, "none", S)
        cl <- none_tabs$b_calls[none_tabs$b_calls$source == "pkg" & none_tabs$b_calls$call_rule == "bh", , drop = FALSE]
        ref <- K450M_NONE[K450M_NONE$omic == o, ]
        okb <- cl$tested == ref$tested && cl$called == ref$called && cl$higher == ref$higher && cl$lower == ref$lower
        if (identical(o, "protein")) {
            dr <- none_tabs$b_direction[none_tabs$b_direction$comparison == "T3" & none_tabs$b_direction$stratum == "all" & none_tabs$b_direction$direction == "higher", , drop = FALSE]
            okb <- okb && identical(c(dr$ours_called, dr$theirs_called, dr$both), unname(K450M_PROTEIN_T3))
        }
        k447_check(paste0("the none unit reproduces C's none aggregates (", o, ")"), okb, sprintf("%d tested, %d called, %d higher, %d lower", cl$tested, cl$called, cl$higher, cl$lower))
        if (!okb) return(stopo("not like for like with C's none arm"))
        # (a) the refit on D reproduces the none unit's DA table; the D-equals-N check
        N <- k450_read_matrix(pth("matN", o)); D <- k450_read_matrix(pth("matD", o))
        design <- k450_fread(pth("design", o)); ann <- k450_fread(pth("ann", o))
        unit_tbl <- k450_fread(fn)
        if (length(unique(unit_tbl$assay)) != 1L || length(unique(unit_tbl$contrast)) != 1L) return(stopo("more than one assay or contrast in the unit's DA table"))
        de <- k450_d_equals_n(D, N)
        k447_check(paste0("the DA-input matrix equals the normalisation-step matrix (", o, ")"), isTRUE(de[["ok"]]), sprintf("max abs difference %.3g", de[["max_diff"]]))
        if (!isTRUE(de[["ok"]])) return(stopo("D differs from N"))
        protein <- identical(o, "protein")
        ctl <- NULL; relabel <- NULL
        for (key in c("id", "annotation")) {
            rf <- k450_refit_da(D, design, protein)
            if (identical(key, "annotation")) rf$feature_id <- ann$annotation[match(rf$feature_id, ann$id)]
            ctl <- k450_refit_control(unit_tbl, rf, 1e-6)
            if (isTRUE(ctl$same_features)) { relabel <- key; break }
        }
        k447_check(paste0("the refit on the DA-input matrix reproduces the none unit's table (", o, ")"), isTRUE(ctl$pass),
            sprintf("feature key %s; max |log2fc| %.2g, |-log10 p| %.2g, |padj| %.2g; counts equal %s", if (is.null(relabel)) "none matched" else relabel, ctl$max_diff_log2fc, ctl$max_diff_neglog10p, ctl$max_diff_padj, ctl$counts_equal))
        if (!isTRUE(ctl$pass)) return(stopo("the control failed"))
        # only now: the centring, its refit and the measures of arm M
        grp <- design$group[match(colnames(N), as.character(design$Run))]
        s <- k450_centre(N)
        Dc <- sweep(D, 2L, s[colnames(D)], "-")
        rm <- k450_refit_da(Dc, design, protein)
        if (identical(relabel, "annotation")) rm$feature_id <- ann$annotation[match(rm$feature_id, ann$id)]
        rm$assay <- unit_tbl$assay[[1L]]; rm$contrast <- unit_tbl$contrast[[1L]]
        pm <- k450_pkg_from(rm, protein)
        tabs <<- k450_bind(tabs, k450_measure(o, pc, src, "counted", S))
        tabs <<- k450_bind(tabs, none_tabs)
        tabs <<- k450_bind(tabs, k450_measure(o, pm, src, "median", S))
        ax <- src$ref$axis
        sh <- rbind(k450_shift_profile(o, pc$da, pn$da, ax, "counted_minus_none"), k450_shift_profile(o, pc$da, pm$da, ax, "counted_minus_median"),
            k450_shift_profile(o, pm$da, pn$da, ax, "median_minus_none"))
        tabs <<- k450_bind(tabs, list(m_shift = sh))
        miss <- colMeans(is.na(N))
        tabs <<- k450_bind(tabs, list(m_sample_summary = k450_sample_summary(o, s, miss[names(s)], grp, nrow(N))))
        p3 <- sh$median_shift[sh$profile == "median_minus_none" & !is.na(sh$median_shift)]
        k447_note(paste0("range of P3 over the deciles (", o, ")"), sprintf("%.4f", if (length(p3)) diff(range(p3)) else NA_real_), "INFO", "reported; above 0.05 the reading sentence carries 'not constant across abundance'")
    })
    tabs <- k450_drop_median_app_call(tabs)
    k447_stage("settings", function() {
        crf <- file.path(cfg$da_dir, "design-record.tsv"); up <- file.path(cfg$da_dir, "uniprot-cache.tsv")
        rec <- if (file.exists(crf)) k347_read_tsv(crf) else NULL
        unp <- if (file.exists(up)) k347_read_tsv(up) else NULL
        tabs[["instrument_m_settings"]] <<- k450_settings_table(cfg$private, rec, unp)
    })
    tabs
}

#' A package-style table (feature_id, assay, contrast, log2fc, p) to the structure the measures read (as k450_pkg, from a data frame).
k450_pkg_from <- function(d, protein) k447_pkg_da(d, protein = protein)

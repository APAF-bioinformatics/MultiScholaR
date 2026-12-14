# KIT-295 scorer, pure measures (sections 6, 6.1 to 6.4 and 9 of tickets/kit/KIT-295.md, r1.9).
# Every function takes plain matrices and data frames and returns a list or a data frame; nothing reads a file.
# Base R and stats only, except qvalue (pi0est, 6.4.5) and lme4 (PVCA, 6.3), both in the lockfile.
# Rules kept everywhere: a measure that cannot be computed returns a `status` that starts "not computed" or
# "not applicable" with its reason, never a zero; an untested row (NA p) is not a call and not scored.
# Matrices are features x samples with the row name scKey(assay, feature_id).

`%||%` <- function(a, b) if (is.null(a)) b else a

scNC <- function(reason) paste0("not computed: ", reason)
scNotApplicable <- function(reason) paste0("not applicable: ", reason)
scRefusedText <- function(step, class) sprintf("not computed: refused at %s, %s", step, class)
scIsOk <- function(status) identical(status, "computed")

scKey <- function(assay, feature_id) paste(assay, feature_id, sep = "\r")

#' A harness matrix table (`feature_id, assay[, label], <samples>`) as a features x samples matrix
scMatrix <- function(df) {
    meta <- intersect(c("feature_id", "assay", "label"), names(df))
    samples <- setdiff(names(df), meta)
    m <- suppressWarnings(as.matrix(df[, samples, drop = FALSE]))
    storage.mode(m) <- "double"
    rownames(m) <- scKey(df$assay, df$feature_id)
    m
}

#' The samples of an option and the features finite in every one of them (in both matrices when `b` is given)
scCommon <- function(a, b = NULL) {
    cols <- if (is.null(b)) colnames(a) else intersect(colnames(a), colnames(b))
    rows <- if (is.null(b)) rownames(a) else intersect(rownames(a), rownames(b))
    a2 <- a[rows, cols, drop = FALSE]
    ok <- rowSums(!is.finite(a2)) == 0L
    b2 <- NULL
    if (!is.null(b)) {
        b2 <- b[rows, cols, drop = FALSE]
        ok <- ok & rowSums(!is.finite(b2)) == 0L
    }
    list(a = a2[ok, , drop = FALSE], b = if (!is.null(b)) b2[ok, , drop = FALSE],
         n_features = sum(ok), samples = cols)
}

# ---- 6.2 PCA separation ---------------------------------------------------------------------------------------

#' PCA by SVD of the feature-centred (not scaled) matrix; scores = U D (units of the data)
scPcaScores <- function(X) {
    Xc <- X - rowMeans(X)
    s <- svd(t(Xc))
    scores <- sweep(s$u, 2L, s$d, "*")
    rownames(scores) <- colnames(X)
    list(scores = scores, d = s$d, share = s$d^2 / sum(s$d^2), Xc = Xc)
}

scCentroids <- function(M, group) {
    rs <- rowsum(M, group)
    rs / as.vector(table(factor(group, levels = rownames(rs))))
}

scCentroidDist <- function(cm, g1, g2) sqrt(sum((cm[g1, ] - cm[g2, ])^2))

#' D_w, D_b (primary and mean), S, S_mean in the first m = min(3, n - 1) PCs, and the companion
#' D_w,df, D_b,full, S_df in the full feature space (6.2 items 1 to 7).
#' @param X Complete features x samples matrix (the common features, the retained samples).
#' @param group Group of each column of X.
#' @param primary The two groups of the primary contrast.
#' @param k The factors the option removes or models (0 for `none` and a refused assay).
scPcaSeparation <- function(X, group, primary, k = 0L, min_features = 50L) {
    group <- as.character(group)
    stopifnot(length(group) == ncol(X))
    n <- ncol(X)
    counts <- table(group)
    G <- length(counts)
    out <- list(n = n, G = G, n_features = nrow(X), k = k, status = "computed", status_df = "computed")
    notComputed <- function(why) utils::modifyList(out, list(status = why, status_df = why))
    if (G < 2L) return(notComputed(scNC("one group")))
    if (any(counts < 2L)) return(notComputed(scNC("a group has one sample")))
    if (nrow(X) < min_features) return(notComputed(scNC(sprintf("too few common features (%d)", nrow(X)))))
    m <- min(3L, n - 1L)
    pc <- scPcaScores(X)
    sc <- pc$scores[, seq_len(m), drop = FALSE]
    cm <- scCentroids(sc, group)
    ssw <- sum((sc - cm[group, , drop = FALSE])^2)
    d_w <- sqrt(ssw / (n - G))
    have_primary <- all(primary %in% rownames(cm))
    d_b <- if (have_primary) scCentroidDist(cm, primary[[1L]], primary[[2L]]) else NA_real_
    d_b_mean <- mean(stats::dist(cm))
    out <- c(out, list(m = m, pc_share = pc$share, D_w = d_w, D_b_primary = d_b, D_b_mean = d_b_mean,
                       S = d_b / d_w, S_mean = d_b_mean / d_w, primary_present = have_primary))
    # (names are new here, so c() does not duplicate `status`)
    # the declared companion in the full space of the common features
    xt <- t(pc$Xc)
    cf <- scCentroids(xt, group)
    ssw_full <- sum((xt - cf[group, , drop = FALSE])^2)
    df <- n - G - k
    if (is.na(k)) {
        out$status_df <- scNC("k not in the record")
        out <- c(out, list(D_w_df = NA_real_, D_b_full = NA_real_, S_df = NA_real_))
    } else if (df < 1) {
        out$status_df <- scNC(sprintf("S_df not computable: n - G - k = %d", as.integer(df)))
        out <- c(out, list(D_w_df = NA_real_, D_b_full = NA_real_, S_df = NA_real_))
    } else {
        d_w_df <- sqrt(ssw_full / df)
        d_b_full <- if (have_primary) scCentroidDist(cf, primary[[1L]], primary[[2L]]) else NA_real_
        out <- c(out, list(D_w_df = d_w_df, D_b_full = d_b_full, S_df = d_b_full / d_w_df))
    }
    out
}

#' The option and its baseline on the same samples and features, with the ratios of 6.2 item 5
scPcaOptionVsBaseline <- function(option_mat, baseline_mat, group, primary, k = 0L, min_features = 50L) {
    cm <- scCommon(option_mat, baseline_mat)
    g <- group[match(cm$samples, names(group))]
    if (anyNA(g)) stop("a sample of the matrix has no group", call. = FALSE)
    opt <- scPcaSeparation(cm$a, g, primary, k = k, min_features = min_features)
    # the baseline removes nothing: k = 0 for the baseline's own S_df
    base <- scPcaSeparation(cm$b, g, primary, k = 0L, min_features = min_features)
    list(option = opt, baseline = base, ratios = scPcaRatios(opt, base), n_features = cm$n_features,
         samples = cm$samples)
}

scPcaRatios <- function(opt, base) {
    r <- function(a, b) if (is.null(a) || is.null(b) || !is.finite(a) || !is.finite(b)) NA_real_ else a / b
    out <- list(D_w = r(opt$D_w, base$D_w), D_b_primary = r(opt$D_b_primary, base$D_b_primary),
                S = r(opt$S, base$S), S_df = r(opt$S_df, base$S_df))
    out$words <- c(
        D_w = if (is.finite(out$D_w)) (if (out$D_w < 1) "tighter" else "not tighter") else NA_character_,
        D_b = if (is.finite(out$D_b_primary)) (if (out$D_b_primary > 1) "further apart" else "not further apart") else NA_character_,
        S = if (is.finite(out$S)) (if (out$S > 1) "more separated" else "not more separated") else NA_character_)
    out
}

#' Each component flipped so the first group of the primary contrast has a non-negative centroid (9.3 item 9)
scFlipSigns <- function(scores, group, primary) {
    cm <- scCentroids(scores, as.character(group))
    flip <- ifelse(cm[primary[[1L]], ] < 0, -1, 1)
    sweep(scores, 2L, flip, "*")
}

#' KIT-295 restart rule R1: the sample scores of one cell's PCA as a sample-level table (the first two components of the
#' scorer's own `scPcaScores` on the retained samples and the common features, in the units of the data), each component flipped
#' by `scFlipSigns` so the file is reproducible (the SVD's sign is arbitrary; 9.3 item 9 applies the same rule when drawing).
#' @param X Complete features x samples matrix (the common features, the retained samples).
#' @param group Group of each column of X. @param primary The two groups of the primary contrast.
#' @return A data frame: sample, group, PC1, PC2, var_share_PC1, var_share_PC2, n_samples_retained, n_common_features.
scPcaExportRows <- function(X, group, primary) {
    group <- as.character(group)
    pc <- scPcaScores(X)
    sc <- pc$scores[, seq_len(min(2L, ncol(pc$scores))), drop = FALSE]
    if (all(primary %in% group)) sc <- scFlipSigns(sc, group, primary)
    at <- function(v, i) if (length(v) >= i) v[[i]] else NA_real_
    data.frame(sample = colnames(X), group = group, PC1 = sc[, 1L], PC2 = if (ncol(sc) >= 2L) sc[, 2L] else rep(NA_real_, nrow(sc)),
               var_share_PC1 = at(pc$share, 1L), var_share_PC2 = at(pc$share, 2L),
               n_samples_retained = ncol(X), n_common_features = nrow(X), stringsAsFactors = FALSE, row.names = NULL)
}

#' Shared PCA panel limits: 1.05 x the largest absolute PC1 or PC2 score of any panel (9.3 item 9)
scPcaHalfRange <- function(score_list) {
    1.05 * max(vapply(score_list, function(s) max(abs(s[, seq_len(min(2L, ncol(s))), drop = FALSE])), numeric(1)))
}

# ---- 6.3 companions -------------------------------------------------------------------------------------------

#' Silhouette width (Euclidean, mean over samples); a singleton cluster gives 0
scSilhouette <- function(scores, labels) {
    labels <- as.character(labels)
    n <- nrow(scores)
    lv <- unique(labels)
    if (length(lv) < 2L) return(list(status = scNC("one level"), mean = NA_real_))
    D <- as.matrix(stats::dist(scores))
    s <- vapply(seq_len(n), function(i) {
        same <- which(labels == labels[i] & seq_len(n) != i)
        if (!length(same)) return(0)
        a <- mean(D[i, same])
        b <- min(vapply(setdiff(lv, labels[i]), function(l) mean(D[i, labels == l]), numeric(1)))
        den <- max(a, b)
        if (den == 0) 0 else (b - a) / den
    }, numeric(1))
    list(status = "computed", mean = mean(s), per_sample = s)
}

#' Whether a nuisance factor can be used as a batch (6.3: categorical, at least two samples per level, not
#' aliased with the group). `type` is "batch", "order" or "none".
scBatchEligibility <- function(group, batch = NULL, type = "batch") {
    if (identical(type, "order")) return(scNC("the nuisance is an order"))
    if (identical(type, "none") || is.null(batch)) return("no batch")
    batch <- as.character(batch)
    group <- as.character(group)
    if (length(unique(batch)) < 2L) return("no nuisance factor within a unit (one batch)")
    if (any(table(batch) < 2L)) return(scNC("a batch level has fewer than two samples"))
    pairs <- nrow(unique(cbind(group, batch)))
    if (pairs == length(unique(batch)) || pairs == length(unique(group))) {
        return("not computable: batch aliased with group")
    }
    "computed"
}

#' The chance level of a partial R^2: median of Beta(q / 2, nu / 2) (9.4 item 15)
scChanceLevel <- function(q, nu) stats::qbeta(0.5, q / 2, nu / 2)

#' Median partial R^2 of the nuisance factor and of the group, from the model the option's test fits (6.3)
#' @param Y Complete features x samples matrix (the values the test uses).
#' @param group Group per column.
#' @param nuisance Factor (or numeric) per column, or NULL: then only the group R^2 is returned.
#' @param W Samples x k matrix of unwanted-variation factors in the test model, or NULL.
#' @param nuisance_reason The reason text when `nuisance` is NULL.
scPartialR2 <- function(Y, group, nuisance = NULL, W = NULL, min_df = 2L, nuisance_reason = "no recorded nuisance factor") {
    n <- ncol(Y)
    ok <- rowSums(!is.finite(Y)) == 0L
    Y <- Y[ok, , drop = FALSE]
    xg <- stats::model.matrix(~ g, data.frame(g = factor(as.character(group))))
    xw <- if (!is.null(W)) as.matrix(W)
    xn <- scNuisanceMatrix(nuisance)
    constant_nuisance <- !is.null(nuisance) && is.null(xn)
    rss <- function(X) {
        q <- qr(X)
        res <- qr.resid(q, t(Y))
        list(rss = colSums(res^2), rank = q$rank)
    }
    icpt <- matrix(1, n, 1L)
    m_w <- rss(cbind(icpt, xw))
    m_gw <- rss(cbind(xg, xw))
    out <- list(n_features = nrow(Y), df_resid_group_model = n - m_gw$rank)
    if (nrow(Y) == 0L) {
        return(c(out, list(status = scNC("no complete feature"), group_median = NA_real_, nuisance_median = NA_real_,
                           nuisance_status = scNC("no complete feature"))))
    }
    if (n - m_gw$rank < min_df) {
        why <- "not computable: no residual degrees of freedom"
        return(c(out, list(status = why, group_median = NA_real_, nuisance_median = NA_real_, nuisance_status = why)))
    }
    pr <- function(red, full) ifelse(red > 0, (red - full) / red, NA_real_)
    out$status <- "computed"
    out$group_median <- stats::median(pr(m_w$rss, m_gw$rss), na.rm = TRUE)
    out$group_rank <- m_gw$rank - m_w$rank
    if (is.null(xn)) {
        return(c(out, list(nuisance_status = if (constant_nuisance) "no nuisance factor within a unit (one batch)" else nuisance_reason,
                           nuisance_median = NA_real_)))
    }
    if (qr(cbind(xg, xn))$rank == qr(xg)$rank) {
        return(c(out, list(nuisance_status = "aliased with the group: not computable", nuisance_median = NA_real_)))
    }
    m_full <- rss(cbind(xg, xw, xn))
    out$df_resid <- n - m_full$rank
    out$q <- m_full$rank - m_gw$rank
    if (out$df_resid < min_df) {
        return(c(out, list(nuisance_status = "not computable: no residual degrees of freedom", nuisance_median = NA_real_)))
    }
    out$nuisance_status <- "computed"
    out$nuisance_median <- stats::median(pr(m_gw$rss, m_full$rss), na.rm = TRUE)
    out$chance <- if (out$q > 0) scChanceLevel(out$q, out$df_resid) else NA_real_
    out
}

#' The columns of a nuisance specification (a vector, or a data frame of several columns: a numeric column is a
#' covariate, anything else a factor) as one model matrix without the intercept; NULL for none
scNuisanceMatrix <- function(nuisance) {
    if (is.null(nuisance)) return(NULL)
    if (!is.data.frame(nuisance)) nuisance <- data.frame(nuisance = nuisance)
    cols <- lapply(seq_along(nuisance), function(i) {
        v <- nuisance[[i]]
        if (is.numeric(v)) { if (length(unique(v)) < 2L) NULL else matrix(v, ncol = 1L) } else {
            if (length(unique(v)) < 2L) NULL else
                stats::model.matrix(~ nu, data.frame(nu = factor(as.character(v))))[, -1L, drop = FALSE]
        }
    })
    cols <- Filter(Negate(is.null), cols)
    if (!length(cols)) return(NULL)
    do.call(cbind, cols)
}

#' Rank of each run within its group (the run-rank nuisance of PXD055981 and IonStar)
scRunRank <- function(order, group) {
    as.integer(stats::ave(as.numeric(order), as.character(group), FUN = function(x) rank(x, ties.method = "first")))
}

#' The design samples matched to the matrix columns: exactly, else after lowercasing (the harness lowercases the
#' sample names). Returns the matrix columns' design rows by position and the method.
scMatchSamples <- function(design_samples, matrix_cols) {
    design_samples <- as.character(design_samples)
    at <- match(matrix_cols, design_samples)
    method <- "exact"
    if (anyNA(at)) {
        at2 <- match(matrix_cols, tolower(design_samples))
        if (sum(is.na(at2)) < sum(is.na(at))) {
            at <- at2
            method <- "lowercased"
        }
    }
    list(at = at, method = method, n_unmatched = sum(is.na(at)), n_matrix = length(matrix_cols))
}

#' The sensitivity representation: the uncorrected values minus the fitted contribution of W from the test's own
#' model `~ group + W` with the group term kept (6.1). Exact for unweighted least squares.
scSensitivity <- function(Y, group, W) {
    W <- as.matrix(W)
    xg <- stats::model.matrix(~ g, data.frame(g = factor(as.character(group))))
    ok <- rowSums(!is.finite(Y)) == 0L
    out <- Y
    if (!any(ok)) return(out)
    q <- qr(cbind(xg, W))
    cf <- qr.coef(q, t(Y[ok, , drop = FALSE]))
    bw <- cf[ncol(xg) + seq_len(ncol(W)), , drop = FALSE]
    bw[is.na(bw)] <- 0
    out[ok, ] <- Y[ok, , drop = FALSE] - t(W %*% bw)
    out
}

#' W (samples x factors) of one assay from the long `ruv.tsv` rows
scWFromRuv <- function(ruv, assay, samples) {
    r <- ruv[ruv$assay %in% c(assay, "all") & is.finite(suppressWarnings(as.numeric(ruv$w))), , drop = FALSE]
    if (!nrow(r)) return(NULL)
    w <- tapply(as.numeric(r$w), list(r$sample, r$factor), mean)
    w <- w[intersect(samples, rownames(w)), , drop = FALSE]
    if (nrow(w) != length(samples)) return(NULL)
    w[samples, , drop = FALSE]
}

#' PVCA (6.3): only where n >= 24, at least three batch levels, batch not aliased with group; the PCs holding at
#' least 60 % of the variance; `~ (1|group) + (1|batch)` per PC; the weighted mean of the variance fractions
scPvcaCombine <- function(fractions, weights) {
    colSums(fractions * weights) / sum(weights)
}

scPvca <- function(X, group, batch, min_n = 24L, threshold = 0.6) {
    n <- ncol(X)
    if (n < min_n) return(list(status = scNC(sprintf("n = %d is below %d", n, min_n))))
    if (length(unique(batch)) < 3L) return(list(status = scNC("the batch has fewer than three levels")))
    elig <- scBatchEligibility(group, batch)
    if (!identical(elig, "computed")) return(list(status = elig))
    if (!requireNamespace("lme4", quietly = TRUE)) return(list(status = scNC("lme4 is not installed")))
    pc <- scPcaScores(X)
    npc <- which(cumsum(pc$share) >= threshold)[[1L]]
    d <- data.frame(grp = factor(as.character(group)), bat = factor(as.character(batch)))
    fr <- matrix(NA_real_, npc, 3L, dimnames = list(NULL, c("group", "batch", "residual")))
    for (j in seq_len(npc)) {
        d$y <- pc$scores[, j]
        fit <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(y ~ (1 | grp) + (1 | bat), data = d))),
                        error = function(e) NULL)
        if (is.null(fit)) next
        vc <- as.data.frame(lme4::VarCorr(fit))
        v <- c(group = vc$vcov[vc$grp == "grp"], batch = vc$vcov[vc$grp == "bat"],
               residual = vc$vcov[vc$grp == "Residual"])
        fr[j, ] <- v / sum(v)
    }
    keep <- stats::complete.cases(fr)
    if (!any(keep)) return(list(status = scNC("the mixed model failed on every PC")))
    list(status = "computed", n_pc = npc, n_pc_fitted = sum(keep),
         fractions = scPvcaCombine(fr[keep, , drop = FALSE], pc$share[seq_len(npc)][keep]))
}

# ---- 6.3 agreement and 6.4.2 / 6.4.3 reproducibility -----------------------------------------------------------

#' Signed call set: "<key>+" or "<key>-" for each call with a finite fold change
scSignedCalls <- function(key, log2fc, called) {
    ok <- called %in% TRUE & is.finite(log2fc)
    unique(paste0(key[ok], ifelse(log2fc[ok] > 0, "+", "-")))
}

scJaccard <- function(a, b) {
    u <- length(union(a, b))
    if (u == 0L) return(NA_real_)
    length(intersect(a, b)) / u
}

#' Lin's concordance correlation coefficient (variances with divisor n)
scLinCcc <- function(x, y) {
    mx <- mean(x)
    my <- mean(y)
    sxx <- mean((x - mx)^2)
    syy <- mean((y - my)^2)
    sxy <- mean((x - mx) * (y - my))
    2 * sxy / (sxx + syy + (mx - my)^2)
}

#' Pearson, Spearman and Lin's CCC of two named log2 fold-change vectors over the features both tested
scConcordance <- function(a, b) {
    keys <- intersect(names(a)[is.finite(a)], names(b)[is.finite(b)])
    out <- list(n = length(keys))
    if (length(keys) < 3L) return(c(out, list(status = scNC("fewer than 3 features tested in both"))))
    x <- a[keys]
    y <- b[keys]
    c(out, list(status = "computed", pearson = stats::cor(x, y), spearman = stats::cor(x, y, method = "spearman"),
                ccc = scLinCcc(x, y)))
}

#' Concordance over all pairs of units; `shared` is a logical units x units matrix of "the pair shares a batch, run
#' or library" (6.4.2). Rows: every pair, with `shares_nothing`.
scPairConcordance <- function(lfc_by_unit, shared = NULL) {
    u <- names(lfc_by_unit)
    pairs <- utils::combn(u, 2L)
    do.call(rbind, lapply(seq_len(ncol(pairs)), function(i) {
        a <- pairs[1L, i]
        b <- pairs[2L, i]
        r <- scConcordance(lfc_by_unit[[a]], lfc_by_unit[[b]])
        data.frame(unit_a = a, unit_b = b, n = r$n, status = r$status, pearson = r$pearson %||% NA_real_,
                   spearman = r$spearman %||% NA_real_, ccc = r$ccc %||% NA_real_,
                   shares_nothing = if (is.null(shared)) NA else !isTRUE(shared[a, b]),
                   stringsAsFactors = FALSE)
    }))
}

#' Interval across units (common rule (i), RC2-01, RC2-10): the 2.5th to 97.5th percentile (type 7) from 10 units,
#' otherwise the minimum to maximum
scAcrossUnits <- function(values) {
    v <- values[is.finite(values)]
    n <- length(v)
    if (n == 0L) return(list(status = scNC("no unit"), n = 0L))
    if (n == 1L) return(list(status = "single run: no interval defined", n = 1L, value = v))
    if (n >= 10L) {
        q <- stats::quantile(v, c(0.025, 0.975), type = 7, names = FALSE)
        return(list(status = "computed", n = n, basis = "p2.5-p97.5", lower = q[[1L]], upper = q[[2L]],
                    median = stats::median(v), min = min(v), max = max(v)))
    }
    list(status = "computed", n = n, basis = "min-max", lower = min(v), upper = max(v), median = stats::median(v),
         min = min(v), max = max(v))
}

#' Subsample reproducibility of one draw against the same option's full-design calls (6.4.3)
scSubsample <- function(draw, full) {
    hit <- length(intersect(draw, full))
    jac <- if (length(draw) == 0L && length(full) > 0L) 0 else scJaccard(draw, full)
    list(jaccard = jac, precision = if (length(draw)) hit / length(draw) else NA_real_,
         recall = if (length(full)) (if (length(draw)) hit / length(full) else 0) else NA_real_,
         n_draw = length(draw), n_full = length(full), precision_undefined = length(draw) == 0L)
}

# ---- 6.4.4 technical-replicate agreement -----------------------------------------------------------------------

#' (a) median over replicate groups and features of the within-group SD of log2 values; (b) median over replicate
#' groups of the mean pairwise Pearson of the replicates on feature-centred values
scTechRep <- function(X, rep_group) {
    rep_group <- as.character(rep_group)
    groups <- names(which(table(rep_group) >= 2L))
    if (!length(groups)) return(list(status = scNC("no replicate group with two samples")))
    Xc <- X - rowMeans(X)
    sds <- unlist(lapply(groups, function(g) apply(X[, rep_group == g, drop = FALSE], 1L, stats::sd)))
    cors <- vapply(groups, function(g) {
        cols <- which(rep_group == g)
        pr <- utils::combn(cols, 2L)
        mean(apply(pr, 2L, function(p) stats::cor(Xc[, p[[1L]]], Xc[, p[[2L]]])))
    }, numeric(1))
    list(status = "computed", n_groups = length(groups), median_sd = stats::median(sds),
         median_pairwise_pearson = stats::median(cors))
}

# ---- 6.4.5 p-value calibration ---------------------------------------------------------------------------------

#' Counts of the raw p-values in 20 bins of width 0.05 (a p of exactly 1 falls in the last bin)
scPHist <- function(p) {
    p <- p[is.finite(p)]
    bin <- pmin(floor(p * 20 + 1e-12) + 1L, 20L)
    tabulate(bin, nbins = 20L)
}

#' pi0 by `qvalue::pi0est` with its defaults (smoother, lambda = seq(0.05, 0.95, 0.05)); not computed with fewer
#' than 100 tested features or if the estimator fails (the class is recorded)
scPi0 <- function(p, min_tested = 100L) {
    p <- p[is.finite(p)]
    if (length(p) < min_tested) return(list(status = scNC(sprintf("fewer than %d tested features", min_tested)), n = length(p)))
    if (!requireNamespace("qvalue", quietly = TRUE)) return(list(status = scNC("qvalue is not installed"), n = length(p)))
    r <- tryCatch(qvalue::pi0est(p), error = function(e) e)
    if (inherits(r, "error")) {
        return(list(status = scNC(sprintf("pi0 estimator failed (%s)", class(r)[[1L]])), n = length(p)))
    }
    list(status = "computed", n = length(p), pi0 = r$pi0)
}

#' Kolmogorov-Smirnov distance of a p-value vector to the uniform
scKs <- function(p) {
    p <- sort(p[is.finite(p)])
    n <- length(p)
    if (n == 0L) return(NA_real_)
    i <- seq_len(n)
    max(i / n - p, p - (i - 1) / n)
}

#' The same distance for the mean empirical distribution function over several units
scKsMean <- function(p_list) {
    p_list <- lapply(p_list, function(p) sort(p[is.finite(p)]))
    p_list <- p_list[lengths(p_list) > 0L]
    if (!length(p_list)) return(NA_real_)
    pts <- sort(unique(unlist(p_list)))
    ecdf_at <- function(left_open) {
        m <- vapply(p_list, function(p) findInterval(pts, p, left.open = left_open) / length(p), numeric(length(pts)))
        rowMeans(matrix(m, nrow = length(pts)))
    }
    right <- ecdf_at(FALSE)
    left <- ecdf_at(TRUE)
    max(abs(right - pts), abs(left - pts))
}

scNullRate <- function(p, threshold) {
    p <- p[is.finite(p)]
    if (!length(p)) return(NA_real_)
    mean(p < threshold)
}

#' Calls among control features (6.4.5 (c)); `tested` has `key` and `called`
scControlCalls <- function(tested, control_keys, untested_by_design = FALSE) {
    if (untested_by_design) return(list(status = "not tested: the option leaves them out"))
    if (!length(control_keys)) return(list(status = "no control features"))
    d <- tested[tested$key %in% control_keys, , drop = FALSE]
    list(status = "computed", n_controls_tested = nrow(d), n_calls = sum(d$called %in% TRUE),
         share = if (nrow(d)) mean(d$called %in% TRUE) else NA_real_)
}

# ---- 6.4.6 RLE and LISI ----------------------------------------------------------------------------------------

#' Leave-one-out RLE: each sample minus the per-feature median of the other samples of its group
scRle <- function(X, group) {
    group <- as.character(group)
    n <- ncol(X)
    per <- t(vapply(seq_len(n), function(j) {
        others <- which(group == group[[j]] & seq_len(n) != j)
        if (!length(others)) return(c(NA_real_, NA_real_))
        ref <- if (length(others) == 1L) X[, others] else apply(X[, others, drop = FALSE], 1L, stats::median)
        d <- X[, j] - ref
        c(stats::median(d), stats::IQR(d))
    }, numeric(2)))
    per <- data.frame(sample = colnames(X), median = per[, 1L], iqr = per[, 2L], stringsAsFactors = FALSE)
    if (all(is.na(per$median))) return(list(status = scNC("no group has two samples"), per_sample = per))
    list(status = "computed", per_sample = per, abs_median = stats::median(abs(per$median), na.rm = TRUE),
         iqr = stats::median(per$iqr, na.rm = TRUE))
}

scInvSimpson <- function(p) 1 / sum(p^2)

#' Gaussian neighbour weights exp(-d^2 / (2 sigma^2)), normalised, with sigma found by bisection so that the
#' weights' perplexity equals `perplexity` (Korsunsky et al. 2019)
scLisiWeights <- function(d, perplexity, tol = 1e-8, max_iter = 200L) {
    kk <- length(d)
    uniform <- rep(1 / kk, kk)
    if (all(d == 0) || perplexity >= kk) return(uniform)
    d2 <- d^2 - min(d^2)
    f <- function(beta) {
        w <- exp(-d2 * beta)
        p <- w / sum(w)
        list(p = p, perp = exp(-sum(ifelse(p > 0, p * log(p), 0))))
    }
    lo <- 0
    hi <- Inf
    beta <- 1
    r <- f(beta)
    for (i in seq_len(max_iter)) {
        if (abs(r$perp - perplexity) < tol) break
        if (r$perp > perplexity) {
            lo <- beta
            beta <- if (is.finite(hi)) (lo + hi) / 2 else beta * 2
        } else {
            hi <- beta
            beta <- (lo + hi) / 2
        }
        r <- f(beta)
    }
    r$p
}

#' LISI by label, median over samples; computed only where n >= 12. k = 3 P neighbours (excluding the sample),
#' P = min(30, floor((n - 1) / 3)).
scLisi <- function(scores, labels, min_n = 12L) {
    n <- nrow(scores)
    if (n < min_n) return(list(status = scNC("too few samples"), n = n))
    P <- min(30L, floor((n - 1) / 3))
    k <- min(3L * P, n - 1L)
    labels <- as.character(labels)
    D <- as.matrix(stats::dist(scores))
    vals <- vapply(seq_len(n), function(i) {
        others <- seq_len(n)[-i]
        d <- D[i, others]
        ord <- order(d)[seq_len(k)]
        nb <- others[ord]
        p <- scLisiWeights(d[ord], P)
        pc <- tapply(p, factor(labels[nb]), sum)
        scInvSimpson(pc[!is.na(pc)])
    }, numeric(1))
    list(status = "computed", n = n, perplexity = P, k = k, median = stats::median(vals), per_sample = vals)
}

#' The perfect-mixing value of a batch LISI: the inverse Simpson index of the batch proportions
scPerfectMixing <- function(batch) scInvSimpson(as.numeric(table(batch)) / length(batch))

# ---- 6.4.1 truth accuracy --------------------------------------------------------------------------------------

#' The cited ticket's truth table with a role per key. Classes follow the preparations: `changed` and `reference` are
#' positives; `null`, `spike`, `endogenous` and `unannotated` nulls; any other scored class (`reference_negative`,
#' `near_equal`, `other`) is "other"; a row whose `truth_status` is not `scored` (excluded, grey, ambiguous) is
#' "excluded". A positive has a sign from its `expected` (theta) or, where the reference gives only a direction
#' (Schurch), from `direction` ("up", "down"); a positive with neither has no sign.
scTruthPrep <- function(truth, positive_classes = c("changed", "reference"),
                        null_classes = c("null", "spike", "endogenous", "unannotated")) {
    cl <- as.character(truth$class)
    status <- as.character(truth$truth_status)
    role <- ifelse(!(status %in% "scored"), "excluded",
                   ifelse(cl %in% positive_classes, "positive", ifelse(cl %in% null_classes, "null", "other")))
    theta <- suppressWarnings(as.numeric(truth$expected))
    theta[role == "null" & !is.finite(theta)] <- 0
    dir <- if ("direction" %in% names(truth)) tolower(as.character(truth$direction)) else rep(NA_character_, nrow(truth))
    sgn <- ifelse(is.finite(theta) & theta != 0, sign(theta), ifelse(dir %in% "up", 1, ifelse(dir %in% "down", -1, NA_real_)))
    species <- if ("species" %in% names(truth)) as.character(truth$species) else rep(NA_character_, nrow(truth))
    list(table = data.frame(key = as.character(truth$key), role = role, theta = theta, sgn = sgn, species = species,
                            stringsAsFactors = FALSE),
         n_not_scored = sum(role == "excluded"))
}

#' Truth keys of the DA features (6.4.1: the cited ticket's key space). `adapter`: "identity" (the feature id),
#' "assay_feature" (`<assay>:<feature_id>`, KIT-165) or "featureKey" (the preparation's `featureKey(feature_id, arm)`,
#' passed as `key_fn`; a feature whose status is not `ok` has no key and is counted).
scTruthKeys <- function(feature_id, assay, adapter = "identity", key_fn = NULL) {
    feature_id <- as.character(feature_id)
    switch(adapter,
        identity = list(key = feature_id, n_unmapped = 0L),
        assay_feature = list(key = paste(assay, feature_id, sep = ":"), n_unmapped = 0L),
        featureKey = {
            if (is.null(key_fn)) stop("the key adapter featureKey needs key_fn", call. = FALSE)
            u <- unique(feature_id)
            km <- key_fn(u, "workflow")
            ok <- if ("status" %in% names(km)) km$status %in% "ok" else rep(TRUE, nrow(km))
            map <- ifelse(ok, as.character(km$key), NA_character_)
            key <- map[match(feature_id, u)]
            list(key = key, n_unmapped = sum(is.na(key)))
        },
        stop("unknown key adapter: ", adapter, call. = FALSE))
}

#' Truth accuracy of one option on one contrast and one truth table (6.4.1).
#' @param da Data frame `key, log2fc, p, called` for the option's rows of the contrast (NA p = untested; NA key =
#'   unmapped, not scored).
#' @param truth The truth table (`key, class, expected, truth_status[, direction][, species]`).
#' @param base_tested_keys Keys the baseline `none` of the same design and variant tested (the TPR universe);
#'   NULL for the baseline itself.
#' @param frame_rule "uncentred", "species:<name>" (centred on the tested keys of that species, KIT-317 SC-6), or "ecoli" (the E. coli-centred frame of KIT-160 S12: the option's median error over
#'   the E. coli keys it tested, computed here per option and contrast; needs a `species` column in the truth).
scTruthAccuracy <- function(da, truth, base_tested_keys = NULL, frame_rule = "uncentred",
                            positive_classes = c("changed", "reference"),
                            null_classes = c("null", "spike", "endogenous", "unannotated")) {
    tp <- scTruthPrep(truth, positive_classes, null_classes)
    n_unmapped <- sum(is.na(da$key) & is.finite(da$p)) + sum(startsWith(da$key[!is.na(da$key)], "unmapped:") & is.finite(da$p[!is.na(da$key)]))   # P2-15: runner-marked keys count too
    d <- da[is.finite(da$p) & !is.na(da$key), , drop = FALSE]
    dup <- sum(duplicated(d$key))
    d <- d[!duplicated(d$key), , drop = FALSE]
    m <- match(d$key, tp$table$key)
    role <- ifelse(is.na(m), "absent", tp$table$role[m])
    theta <- tp$table$theta[m]
    sg <- tp$table$sgn[m]
    sp <- tp$table$species[m]
    called <- (d$called %in% TRUE) & is.finite(d$log2fc)
    pos <- role == "positive" & !is.na(sg)
    nul <- role == "null"
    scored <- pos | nul
    true_call <- called & pos & sign(d$log2fc) == sg
    wrong <- called & pos & !true_call
    null_call <- called & nul
    n_calls <- sum(called & scored)
    n_false <- sum(null_call) + sum(wrong)
    base_pos <- tp$table$key[tp$table$role == "positive" & !is.na(tp$table$sgn)]
    base_tested <- if (is.null(base_tested_keys)) d$key else base_tested_keys
    den_keys <- intersect(base_pos, base_tested)
    in_den <- d$key %in% den_keys
    true_in <- true_call & in_den
    denom <- length(den_keys)
    # frames: constants computed here, per option and contrast
    has_theta <- is.finite(theta)
    offsets <- data.frame(frame = "uncentred", offset = 0, status = "computed", stringsAsFactors = FALSE)
    # KIT-317 SC-6: "species:<name>" centres on the tested keys of that species (the secondary Cox reading, species:human);
    # "ecoli" is unchanged
    cen_species <- if (identical(frame_rule, "ecoli")) "ecoli" else if (startsWith(frame_rule, "species:")) sub("^species:", "", frame_rule)
    if (!is.null(cen_species)) {
        cen_frame <- paste0(cen_species, "_centred")
        cen_label <- if (identical(cen_species, "ecoli")) "E. coli" else cen_species
        if (!any(!is.na(tp$table$species))) {
            offsets <- rbind(offsets, data.frame(frame = cen_frame, offset = NA_real_,
                                                 status = scNC("species not supplied"), stringsAsFactors = FALSE))
        } else {
            e <- !is.na(sp) & sp == cen_species & has_theta & is.finite(d$log2fc)
            offsets <- rbind(offsets, data.frame(
                frame = cen_frame,
                offset = if (any(e)) stats::median(d$log2fc[e] - theta[e]) else NA_real_,
                status = if (any(e)) "computed" else scNC(sprintf("no %s key tested", cen_label)), stringsAsFactors = FALSE))
        }
    }
    err <- do.call(rbind, lapply(seq_len(nrow(offsets)), function(i) {
        do.call(rbind, lapply(c("positive", "null"), function(cl) {
            sel <- (if (cl == "positive") pos else nul) & is.finite(d$log2fc) & has_theta
            e <- d$log2fc[sel] - offsets$offset[[i]] - theta[sel]
            data.frame(frame = offsets$frame[[i]], class = cl, n = sum(sel),
                       bias = if (length(e)) mean(e) else NA_real_,
                       rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
                       status = offsets$status[[i]], stringsAsFactors = FALSE)
        }))
    }))
    err[err$status != "computed", c("bias", "rmse")] <- NA_real_
    # KIT-317 SC-4: the absolute fold-change error of every tested truth-null feature, per frame (read only by scNullErrorSummary)
    null_abs_error <- stats::setNames(lapply(seq_len(nrow(offsets)), function(i) {
        if (offsets$status[[i]] != "computed") return(NULL)
        sel <- nul & is.finite(d$log2fc) & has_theta
        abs(d$log2fc[sel] - offsets$offset[[i]] - theta[sel])
    }), offsets$frame)
    rows <- data.frame(key = d$key[scored], called = called[scored], true_call = true_in[scored],
                       false_call = (null_call | wrong)[scored], is_pos_base = (pos & in_den)[scored],
                       stringsAsFactors = FALSE)
    extra <- setdiff(den_keys, d$key[pos])
    if (length(extra)) {
        rows <- rbind(rows, data.frame(key = extra, called = FALSE, true_call = FALSE, false_call = FALSE,
                                       is_pos_base = TRUE, stringsAsFactors = FALSE))
    }
    recall_rows <- data.frame(key = d$key[scored], p = d$p[scored], log2fc = d$log2fc[scored], changed = (role == "positive")[scored], stringsAsFactors = FALSE)   # VAL-545
    list(recall_rows = recall_rows, n_tested = nrow(d), n_scored = sum(scored), n_positives_tested = sum(pos), n_nulls_tested = sum(nul),
         n_tested_not_scored = sum(!scored), n_truth_not_scored = tp$n_not_scored,
         n_positive_no_sign = sum(role == "positive" & is.na(sg)), n_positive_direction_only = sum(pos & !has_theta),
         n_unmapped = n_unmapped, n_duplicate_keys = dup,
         n_calls = n_calls, n_true_calls = sum(true_call), n_true_calls_in_denominator = sum(true_in),
         n_false_calls = n_false, n_wrong_sign_calls = sum(wrong), n_null_calls = sum(null_call),
         fdp = if (n_calls == 0L) 0 else n_false / n_calls,
         tpr_denominator = denom, tpr = if (denom == 0L) NA_real_ else sum(true_in) / denom,
         tpr_status = if (denom == 0L) scNotApplicable("no positives tested by the baseline") else "computed",
         n_true_calls_outside_denominator = sum(true_call & !in_den),
         calls_outside_reference = sum(called & role %in% c("null", "other", "absent")),
         calls_on_excluded_reference = sum(called & role == "excluded"),
         null_call_rate = if (sum(nul)) sum(null_call) / sum(nul) else NA_real_,
         null_class_complete = !any(role %in% c("other", "excluded", "absent")),
         frame_offsets = offsets, error = err, rows = rows, null_abs_error = null_abs_error,
         n_truth_null_keys = sum(tp$table$role == "null"), null_abs_error_status = stats::setNames(offsets$status, offsets$frame))
}

#' qPCR reference (SEQC): fold-change error only. Over the genes the option tested that carry a qPCR value:
#' the uncentred bias and RMSE of (theta_hat - t), and KIT-163's S-rmsd, sqrt(mean(((theta_hat - med theta_hat) -
#' (t - med t))^2)), with the centring offset med theta_hat - med t reported.
scQpcrError <- function(da, truth) {
    d <- da[is.finite(da$p) & !is.na(da$key), , drop = FALSE]
    d <- d[!duplicated(d$key), , drop = FALSE]
    m <- match(d$key, as.character(truth$key))
    t <- suppressWarnings(as.numeric(truth$expected))[m]
    amb <- (as.character(truth$truth_status) %in% "ambiguous")[m]
    ok <- !is.na(m) & is.finite(t) & is.finite(d$log2fc) & !(amb %in% TRUE)
    th <- d$log2fc[ok]
    t <- t[ok]
    n <- length(th)
    if (n < 3L) return(list(status = scNC("fewer than 3 genes with a qPCR value"), n = n))
    ce <- (th - stats::median(th)) - (t - stats::median(t))
    # KIT-295 restart rule R5: the centred bias and the centred RMSE are computed here from the feature errors (the frame of KIT-163: each
    # side centred on its own median, the offset reported); `rmse_centred` is `rmsd_centred` under the name the rule uses. The uncentred measures are unchanged.
    list(status = "computed", n = n, offset = stats::median(th) - stats::median(t), rmsd_centred = sqrt(mean(ce^2)),
         bias_centred = mean(ce), rmse_centred = sqrt(mean(ce^2)),
         bias_uncentred = mean(th - t), rmse_uncentred = sqrt(mean((th - t)^2)))
}

#' Truth accuracy under the per-set rule of the cited ticket (KIT-295 6.4.1 table). `mode`: "standard" (FDP, TPR,
#' fold-change error), "quartet_rna" (no FDP: the reference defines no confirmed nulls), "tl4" (no FDP: counts of false
#' calls among the controls and wrong-sign calls among the reference entries), "all_null" (every call false: count and
#' rate, no TPR), "qpcr" (fold-change error only), "none" (no reference).
scTruthScore <- function(da, truth, base_tested_keys = NULL, mode = "standard", frame_rule = "uncentred") {
    if (identical(mode, "none")) return(list(mode = mode, status = scNotApplicable("no reference")))
    if (identical(mode, "qpcr")) {
        return(list(mode = mode, status = "computed", qpcr = scQpcrError(da, truth),
                    fdp_status = scNotApplicable("qPCR gives fold-change error only"),
                    tpr_status = scNotApplicable("qPCR gives fold-change error only")))
    }
    acc <- scTruthAccuracy(da, truth, base_tested_keys, frame_rule = frame_rule)
    acc$mode <- mode
    acc$status <- "computed"
    acc$fdp_status <- switch(mode,
        standard = "computed",
        quartet_rna = scNotApplicable("the reference defines no confirmed nulls"),
        tl4 = scNotApplicable("most metabolites are in neither class"),
        all_null = scNotApplicable("every call is false by construction"),
        stop("unknown truth mode: ", mode, call. = FALSE))
    if (identical(mode, "all_null")) acc$tpr_status <- scNotApplicable("no positives exist")
    acc
}

#' Feature-resampling interval (B = 2,000, percentile 95 %, one seed) for FDP and TPR (6.4 intervals (ii)); not
#' computed with fewer than 10 positives (TPR) or 10 calls (FDP). Reported in the supplementary table only.
scTruthBootstrap <- function(acc, B = 2000L, seed = 1L) {
    r <- acc$rows
    N <- nrow(r)
    res <- list(fdp = list(status = scNC("fewer than 10 calls")), tpr = list(status = scNC("fewer than 10 positives")))
    if (N == 0L) return(res)
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
    on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
    f <- numeric(B)
    t <- numeric(B)
    for (b in seq_len(B)) {
        i <- sample.int(N, N, replace = TRUE)
        calls <- sum(r$called[i])
        f[b] <- if (calls == 0L) 0 else sum(r$false_call[i]) / calls
        den <- sum(r$is_pos_base[i])
        t[b] <- if (den == 0L) NA_real_ else sum(r$true_call[i]) / den
    }
    q <- function(v) stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE, type = 7)
    if (sum(r$called) >= 10L) res$fdp <- list(status = "computed", lower = q(f)[[1L]], upper = q(f)[[2L]], B = B)
    if (sum(r$is_pos_base) >= 10L) res$tpr <- list(status = "computed", lower = q(t)[[1L]], upper = q(t)[[2L]], B = B)
    res
}

#' Counts of calls of a DA table (M1): tested (finite p), calls, up, down, call rate
scCalls <- function(da) {
    tested <- is.finite(da$p)
    called <- (da$called %in% TRUE) & tested
    list(tested = sum(tested), calls = sum(called), up = sum(called & da$log2fc > 0, na.rm = TRUE),
         down = sum(called & da$log2fc < 0, na.rm = TRUE), call_rate = if (sum(tested)) sum(called) / sum(tested) else NA_real_)
}

#' Agreement of two options on one contrast (M4): Jaccard of the signed call sets and the fold-change correlations
#' over the features both tested
scAgreement <- function(a, b) {
    ta <- a[is.finite(a$p), , drop = FALSE]
    tb <- b[is.finite(b$p), , drop = FALSE]
    conc <- scConcordance(stats::setNames(ta$log2fc, ta$key), stats::setNames(tb$log2fc, tb$key))
    list(jaccard = scJaccard(scSignedCalls(ta$key, ta$log2fc, ta$called), scSignedCalls(tb$key, tb$log2fc, tb$called)),
         n_both_tested = conc$n, pearson = conc$pearson %||% NA_real_, spearman = conc$spearman %||% NA_real_)
}

# ---- 9 figure rules that are computations ---------------------------------------------------------------------

#' Exemplar of an omic or sub-band (9.2 item 4). `sets` has `set`, `n_samples`, `options` (a list of character
#' vectors, the declared list per set); `full` is the full option list.
scExemplar <- function(sets, full, candidates = sets$set) {
    s <- sets[sets$set %in% candidates, , drop = FALSE]
    full_run <- vapply(s$options, function(o) all(full %in% o), logical(1))
    pick <- function(d) d$set[order(-d$n_samples, d$set, method = "radix")[[1L]]]
    if (any(full_run)) return(list(set = pick(s[full_run, , drop = FALSE]), rule = "full option list"))
    n_opts <- vapply(s$options, function(o) length(intersect(full, o)), integer(1))
    list(set = pick(s[n_opts == max(n_opts), , drop = FALSE]), rule = "fallback: most options")
}

#' Smallest value of a ladder that contains every mark; `NA` when none does (the mark is pinned and flagged)
scAxisLimit <- function(values, ladder) {
    m <- max(abs(values[is.finite(values)]), 0)
    ok <- ladder[ladder >= m]
    if (length(ok)) ok[[1L]] else NA_real_
}

scAxisLadders <- list(c = c(1, 2, 3, 4), d = c(0.1, 0.25, 0.5, 1), e_proportion = c(0.05, 0.1, 0.25, 0.5, 1))

#' The next value on a 1-2-5 ladder at or above `x` (counts, column e)
scNextOneTwoFive <- function(x) {
    if (x <= 1) return(1)
    e <- 10^floor(log10(x))
    for (s in c(1, 2, 5, 10)) if (s * e >= x - 1e-12) return(s * e)
}

#' A mark beyond a limit is pinned at it and flagged (the "//" glyph)
scPin <- function(value, limit) {
    list(value = max(min(value, limit), -limit), off_scale = is.finite(value) && abs(value) > limit)
}

#' The cell status text: completed, or the refusal text, never a zero
scCellStatus <- function(outcome, step = NULL, class = NULL, exit = NULL) {
    miss <- function(x) is.null(x) || length(x) == 0L || is.na(x[[1L]]) || identical(x[[1L]], "NA") || !nzchar(x[[1L]])
    if (identical(outcome, "completed")) return("completed")
    if (identical(outcome, "refused")) {
        return(scRefusedText(if (miss(step)) "unknown" else step, if (miss(class)) "unclassed" else class))
    }
    sprintf("not computed: failed at %s, %s", if (miss(step)) "unknown" else step, if (miss(class)) "unclassed" else class)
}

# ---- k of a cell, from its record (6.2 item 7: "the record's k") ------------------------------------------------------

scKNumbers <- function(x) {
    v <- suppressWarnings(as.numeric(trimws(strsplit(paste(unlist(x), collapse = ","), ",", fixed = TRUE)[[1L]])))
    v[!is.na(v)]
}

scAllFalse <- function(x) {
    if (is.null(x) || !length(x)) return(FALSE)
    all(trimws(strsplit(paste(unlist(x), collapse = ","), ",", fixed = TRUE)[[1L]]) == "FALSE")
}

#' The factors k per assay from a cell's record (`ruv_record`): proteomics `k_proteomics$best_k`, transcriptomics
#' `k_trx$k`, lipidomics and metabolomics `k_omics` (the factors per assay where recorded, else the k string: one value
#' for all assays or one per assay in assay order, as the legacy "2,2"). 0 for `none`, for RUV recorded as not applied
#' and for an assay the kernel refused (no factors recorded for it); NA with a note when no k is recorded.
#' @return list(k = named numeric by assay, notes = named character).
scKFromRecord <- function(record, assays, option, ruv = NULL) {
    k <- stats::setNames(rep(NA_real_, length(assays)), assays)
    notes <- stats::setNames(rep("", length(assays)), assays)
    refused_note <- "refused assay: kept without RUV, scored with k = 0"
    # KIT-317 SC-7 (I-09): a batch_in_model cell applies no RUV, so k = 0 whatever the record holds
    if (option %in% c("none", "batch_in_model")) return(list(k = replace(k, TRUE, 0), notes = notes))
    rr <- record$ruv_record
    kp <- rr$k_proteomics
    kt <- rr$k_trx
    ko <- rr$k_omics
    if (!is.null(kp) && is.null(kp$note) && is.null(kp$error)) {
        v <- scKNumbers(kp$best_k)
        if (length(v)) return(list(k = replace(k, TRUE, v[[1L]]), notes = notes))
        if (scAllFalse(kp$ruv_applied)) return(list(k = replace(k, TRUE, 0), notes = notes))
    }
    if (!is.null(kt) && is.null(kt$note) && is.null(kt$error)) {
        v <- scKNumbers(kt$k)
        if (length(v)) return(list(k = replace(k, TRUE, v[[1L]]), notes = notes))
        if (scAllFalse(kt$applied)) return(list(k = replace(k, TRUE, 0), notes = notes))
    }
    if (!is.null(ko) && is.null(ko$note) && is.null(ko$error)) {
        fa <- ko$factors
        if (is.list(fa) && length(fa)) {
            for (a in assays) {
                if (a %in% names(fa)) {
                    v <- scKNumbers(fa[[a]]$k)
                    if (length(v)) k[[a]] <- v[[1L]]
                } else {
                    k[[a]] <- 0
                    notes[[a]] <- refused_note
                }
            }
            if (!anyNA(k)) return(list(k = k, notes = notes))
        }
        v <- scKNumbers(ko$k)
        if (length(v) == 1L) return(list(k = replace(k, TRUE, v[[1L]]), notes = notes))
        if (length(v) == length(assays)) return(list(k = stats::setNames(v, assays), notes = notes))
        if (scAllFalse(ko$applied)) return(list(k = replace(k, TRUE, 0), notes = notes))
    }
    # the cell's own ruv.tsv k per assay (the factors the kernel kept), when the record holds none
    if (!is.null(ruv) && nrow(ruv) && "k" %in% names(ruv)) {
        for (a in assays) {
            v <- suppressWarnings(as.numeric(ruv$k[ruv$assay %in% c(a, "all")]))
            v <- v[is.finite(v)]
            if (length(v)) k[[a]] <- v[[1L]]
        }
        if (!anyNA(k)) return(list(k = k, notes = notes))
    }
    if (isTRUE(rr$assay_without_factors)) return(list(k = replace(k, TRUE, 0), notes = replace(notes, TRUE, refused_note)))
    list(k = k, notes = replace(notes, TRUE, "k not in the record"))
}

# ---- declared levels, replicate groups, contrast orientation (Declaration read 3) ---------------------------------------

SC_LEVEL_RULES <- c("^(lipid_s[0-9])" = "\\1", "^(lipid_full)" = "\\1", "^(tl4_c0)" = "\\1", "^(tl4_c2)" = "\\1",
                    "^(tl4_h)" = "\\1", "^(seqc)" = "\\1", "^(quartet_pairs)" = "\\1", "^(quartet_batch)" = "\\1",
                    "^(schurch_n6)" = "\\1")

#' The declared level of a multi-unit set (KIT-295 6.4 (i); the units of a level re-allocate or re-draw the same data):
#' lipid_s0..s3, lipid_full, the T-L4 C and H sets, the SEQC sites, the Quartet pairs and batch units, the Schurch draws.
#' "" for every single-unit set.
scDeclaredLevel <- function(id) {
    id <- tolower(as.character(id))
    vapply(id, function(x) {
        for (r in names(SC_LEVEL_RULES)) if (grepl(r, x)) return(sub(paste0(r, ".*$"), SC_LEVEL_RULES[[r]], x))
        ""
    }, character(1), USE.NAMES = FALSE)
}

#' Replicate groups from the sample sheet: "col1,col2" pastes the columns with "_"; "regex:<re>" pastes the capture
#' groups of the regex applied to `sample` (T-L4: `<batch>_<material>`).
scReplicateGroups <- function(design, rep_from) {
    if (startsWith(rep_from, "regex:")) {
        re <- sub("^regex:", "", rep_from)
        m <- regmatches(as.character(design$sample), regexec(re, as.character(design$sample)))
        return(vapply(m, function(x) if (length(x) > 1L) paste(x[-1L], collapse = "_") else NA_character_, character(1)))
    }
    cols <- trimws(strsplit(rep_from, ",", fixed = TRUE)[[1L]])
    do.call(paste, c(lapply(cols, function(cn) as.character(design[[cn]])), sep = "_"))
}

#' Orientation of an app contrast label against the cited ticket's contrast name, given the group names (which may
#' contain hyphens): 1 same, -1 reversed, NA not the same two groups
scContrastOrientation <- function(app, truth, groups) {
    split2 <- function(lab) {
        pos <- gregexpr("-", lab, fixed = TRUE)[[1L]]
        if (pos[[1L]] < 0L) return(NULL)
        for (p in pos) {
            a <- substr(lab, 1L, p - 1L)
            b <- substr(lab, p + 1L, nchar(lab))
            if (a %in% groups && b %in% groups) return(c(a, b))
        }
        NULL
    }
    if (identical(app, truth)) return(1L)
    a <- split2(app)
    t <- split2(truth)
    if (is.null(a) || is.null(t)) return(NA_integer_)
    if (identical(a, t)) return(1L)
    if (identical(a, rev(t))) return(-1L)
    NA_integer_
}

#' primary.txt (the first scripted contrast) against the declared primary `g1,g2`
scCheckPrimary <- function(label, primary, groups) {
    o <- scContrastOrientation(label, paste(primary, collapse = "-"), groups)
    if (is.na(o)) return("fail: not the declared primary")
    if (o < 0) return("fail: primary contrast reversed")
    "ok"
}


#' Recall at a fixed precision (VAL-545, owner request after the KIT-311 audit): the features are ranked by raw p ascending, ties by |log2FC| descending, then
#' by key; at each cut precision = changed among called / called; the value is the largest recall (changed called / all changed tested) among cuts whose
#' precision is at least `target`. `rows` has `key, p, log2fc, changed` (the tested features with an ok truth key and a changed or null class).
#' @return list(status, recall, n_called, p).
scRecallAtPrecision <- function(rows, target) {
    if (is.null(rows) || !nrow(rows) || !any(rows$changed) || all(rows$changed)) {
        return(list(status = scNC("no changed feature or no unchanged feature tested"), recall = NA_real_, n_called = NA_real_, p = NA_real_))
    }
    o <- order(rows$p, -abs(rows$log2fc), rows$key)
    r <- rows[o, , drop = FALSE]
    called <- seq_len(nrow(r)); tp <- cumsum(r$changed)
    prec <- tp / called; rec <- tp / sum(r$changed)
    ok <- which(prec >= target)
    if (!length(ok)) return(list(status = "not reached", recall = NA_real_, n_called = NA_real_, p = NA_real_))
    # among cuts that reach the target the largest recall; the largest such cut when recall is equal
    i <- max(ok[rec[ok] == max(rec[ok])])
    list(status = "computed", recall = rec[[i]], n_called = i, p = r$p[[i]])
}

# ---- KIT-317 additions (scorer re-cut; every function below is reached only by a plan that asks for it, so a carried
# cell scores byte-identically to the KIT-295 scorer) -----------------------------------------------------------------

#' SC-1, the reading of the null-class measures of a supplied-controls cell. Q1 is answered (owner, ledger VAL-586,
#' 2026-12-05): reading (a). Where every truth-null key of the truth set is in the cell's control list the null measures are
#' "not computable (VAL-553)"; where only some are, they are computed on the nulls left and labelled. This one constant is
#' the switch: a different owner answer is a change of this line (and of scSuppliedNullClass), nothing else reads it.
SC_SUPPLIED_NULL_READING <- "a"

SC_VAL553_STATUS <- "not computable: the null class was the control list, removed from the test (VAL-553)"
# I-03: the truth has nulls outside the list but the supplied cell tested none of them
SC_VAL553_NONE_TESTED <- "not computable: no truth-null feature was tested in a cell that took the controls out (VAL-553)"

#' SC-1, per (cell, truth set): is the null class of the truth the supplied list?
#' @param truth The truth table of the truth set and contrast.
#' @param control_keys The keys of the controls the cell took out of the test (the supplied list, in the truth key space).
#' @return list(kind = "no_null_class" | "all_controls" | "partly_controls" | "no_controls_among_nulls", n_null_truth,
#'   n_null_controls, n_null_left, label)
scSuppliedNullClass <- function(truth, control_keys, positive_classes = c("changed", "reference"),
                                null_classes = c("null", "spike", "endogenous", "unannotated")) {
    if (!identical(SC_SUPPLIED_NULL_READING, "a")) stop("only reading (a) of owner question Q1 is implemented", call. = FALSE)
    tp <- scTruthPrep(truth, positive_classes, null_classes)$table
    nulls <- tp[tp$role == "null", , drop = FALSE]
    n_null <- nrow(nulls)
    in_ctl <- nulls$key %in% control_keys
    left <- nulls[!in_ctl, , drop = FALSE]
    out <- list(n_null_truth = n_null, n_null_controls = sum(in_ctl), n_null_left = nrow(left))
    if (n_null == 0L) return(c(list(kind = "no_null_class", label = ""), out))
    if (nrow(left) == 0L) return(c(list(kind = "all_controls", label = SC_VAL553_STATUS), out))
    if (!any(in_ctl)) return(c(list(kind = "no_controls_among_nulls", label = ""), out))
    sp <- unique(left$species[!is.na(left$species)])
    csp <- unique(nulls$species[in_ctl & !is.na(nulls$species)])
    label <- if (length(sp) == 1L && !anyNA(left$species)) {
        sprintf("nulls = %s only%s; %d of %d truth nulls are outside the control list, the other %d are controls, untested", sp,
                if (length(csp)) paste0(" (controls = ", paste(csp, collapse = ", "), ")") else "", nrow(left), n_null, sum(in_ctl))
    } else sprintf("nulls = the %d truth nulls outside the control list; the other %d are controls, untested", nrow(left), sum(in_ctl))
    c(list(kind = "partly_controls", label = label), out)
}

#' SC-4 (VAL-560 H; Q2 confirmed by the owner): the bounds of the null fold-change error summary, in log2 units.
SC_NULL_ERROR_BOUNDS <- c(0.5, 1.0)

#' SC-4: median, 95th and 99th percentile (type 7) of the absolute fold-change error of the tested truth-null features, and
#' the count and share above each bound
scNullErrorSummary <- function(abs_err, bounds = SC_NULL_ERROR_BOUNDS) {
    v <- abs_err[is.finite(abs_err)]
    n <- length(v)
    if (n == 0L) return(list(status = scNC("no truth-null feature tested"), n = 0L))
    q <- stats::quantile(v, c(0.95, 0.99), type = 7, names = FALSE)
    list(status = "computed", n = n, median = stats::median(v), p95 = q[[1L]], p99 = q[[2L]],
         exceed = lapply(stats::setNames(bounds, vapply(bounds, format, "")), function(b) list(count = sum(v > b), share = mean(v > b))))
}

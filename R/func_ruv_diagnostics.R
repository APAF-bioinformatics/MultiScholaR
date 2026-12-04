# KIT-316 (VAL-559 item 3, VAL-562): the diagnostics shown beside the RUV choice. This file holds the statistics only:
# pure functions of a feature-by-sample matrix and the design's columns, no Shiny and no workflow state. Every
# diagnostic reports, for one term of the test's linear model, how much sample-to-sample variation the term accounts
# for or how much it overlaps with a group comparison, beside a chance level where a valid one exists; with a control
# list, whether the controls differ between the groups. Nothing here is read by a pre-selection, an availability rule,
# a warning or a refusal (ticket section 1, "no hidden rule").
#   D1 groups and batches (layout only)            ruvDiagD1
#   D2 variation the declared batch explains       ruvDiagD2
#   D3 patterns left after the groups              ruvDiagD3
#   D4 what the patterns go with                   ruvDiagD4
#   D5 the control features between the groups     ruvDiagD5
# Rule L (one rule for every level drawn by rearranging labels) is `ruvDiagLabelLevel`.

#' The schema of the diagnostics product and the version of the diagnostic scale; both are recorded with every value.
#' @noRd
RUV_DIAGNOSTICS_SCHEMA <- "ruv_diagnostics/1"

#' @noRd
RUV_DIAGNOSTICS_SCALE_VERSION <- "1"

#' The seed of every level drawn by rearranging labels (rule L, case iv) and of the split of the controls (D8).
#' @noRd
RUV_DIAGNOSTICS_LABEL_SEED <- 20261205L

#' Rule L: below this number of distinct arrangements no level is shown; up to `RUV_DIAGNOSTICS_ENUMERATED` labelled
#' arrangements all are enumerated; above it `RUV_DIAGNOSTICS_DRAWS` arrangements are drawn.
#' @noRd
RUV_DIAGNOSTICS_MIN_ARRANGEMENTS <- 20L

#' @noRd
RUV_DIAGNOSTICS_ENUMERATED <- 999L

#' @noRd
RUV_DIAGNOSTICS_DRAWS <- 999L

#' D3 is computed without a request only up to this size (features measured in every sample times samples squared;
#' ticket 3.7: 20,000 features by 100 samples), and the automatic request stops after this many seconds.
#' @noRd
RUV_DIAGNOSTICS_AUTO_SIZE <- 2e8

#' @noRd
RUV_DIAGNOSTICS_AUTO_DEADLINE <- 300

#' The design columns D4 reads beside the technical-replicate unit.
#' @noRd
RUV_DIAGNOSTICS_COLUMNS <- c("batch", "factor1", "factor2", "factor3")

#' The seconds after which the automatic shuffle request stops (`options(MultiScholaR.ruv_diagnostics_deadline)`, which
#' the lifecycle and the tests set to force a timeout; default `RUV_DIAGNOSTICS_AUTO_DEADLINE`).
#' @noRd
ruvDiagnosticsDeadline <- function() {
    seconds <- getOption("MultiScholaR.ruv_diagnostics_deadline", RUV_DIAGNOSTICS_AUTO_DEADLINE)
    checkmate::assert_number(seconds, lower = 0, finite = TRUE)
    seconds
}

#' One number as every sentence, caption and alternative text prints it (ticket 3.3): percentages to one decimal,
#' ratios to two, correlations to three, counts with thousands separators, seeds as they are.
#' @param value One number.
#' @param type `percent` (a share between 0 and 1), `ratio`, `correlation`, `count` or `seed`.
#' @return One string.
#' @noRd
formatRuvDiagnosticNumber <- function(value, type = c("percent", "ratio", "correlation", "count", "seed")) {
    type <- match.arg(type)
    checkmate::assert_number(value, na.ok = FALSE)
    switch(type,
        percent = formatC(100 * value, format = "f", digits = 1),
        ratio = formatC(value, format = "f", digits = 2),
        correlation = formatC(value, format = "f", digits = 3),
        count = format(round(value), big.mark = ",", scientific = FALSE, trim = TRUE),
        seed = format(round(value), scientific = FALSE, trim = TRUE))
}

# ------------------------------------------------------------------------------------------------------------------
# The diagnostic scale (ticket 3.2).
# ------------------------------------------------------------------------------------------------------------------

#' A feature-by-sample matrix on the diagnostic scale.
#'
#' `log2_median` (proteomics: values already log2): each sample's median is subtracted. `raw_log2_median` (lipidomics,
#' metabolomics: raw intensities): the log2 step of the panel (`omicsLog2SampleColumns`: at offset 0 a value of 0 or
#' below becomes missing; above 0 a negative value is set to 0 and the offset added), then each sample's median is
#' subtracted. `tmm_log_cpm` (transcriptomics): the matrix is the package's TMM log-CPM and is returned as it is.
#' @param values Numeric feature-by-sample matrix.
#' @param scale One of the three scales.
#' @param offset The log2 offset of `raw_log2_median`.
#' @return `list(values, scale, version, offset)`.
#' @noRd
ruvDiagnosticScale <- function(values, scale = c("log2_median", "raw_log2_median", "tmm_log_cpm"), offset = 0) {
    scale <- match.arg(scale)
    checkmate::assert_matrix(values, mode = "numeric")
    checkmate::assert_number(offset, lower = 0, finite = TRUE)
    if (identical(scale, "raw_log2_median")) {
        if (offset > 0) {
            values[!is.na(values) & values < 0] <- 0
            values <- log2(values + offset)
        } else {
            values[!is.na(values) & values <= 0] <- NA_real_
            values <- log2(values)
        }
    }
    values[!is.finite(values)] <- NA_real_
    if (!identical(scale, "tmm_log_cpm")) {
        values <- sweep(values, 2L, apply(values, 2L, stats::median, na.rm = TRUE))
    }
    list(values = values, scale = scale, version = RUV_DIAGNOSTICS_SCALE_VERSION,
        offset = if (identical(scale, "raw_log2_median")) offset else NA_real_)
}

# ------------------------------------------------------------------------------------------------------------------
# Linear-model helpers.
# ------------------------------------------------------------------------------------------------------------------

#' The indicator matrix of a label vector, one column per level, levels sorted.
#' @noRd
ruvDiagIndicators <- function(labels) {
    labels <- as.character(labels)
    levels <- sort(unique(labels))
    matrix(as.numeric(outer(labels, levels, "==")), nrow = length(labels), dimnames = list(NULL, levels))
}

#' Orthonormal bases of a model and of what further columns add to it. The rank is read from one QR decomposition of
#' the two together (columns of `base` first), never from columns already residualised, whose rounding noise a rank
#' rule would count.
#' @param base Model matrix (samples by columns).
#' @param extra Further columns, or NULL.
#' @return `list(base, added, rank0, rank1)`: orthonormal bases of `base` and of the part of `extra` outside it.
#' @noRd
ruvDiagModelBases <- function(base, extra = NULL) {
    decomposition0 <- qr(base)
    rank0 <- decomposition0$rank
    base <- base[, decomposition0$pivot[seq_len(rank0)], drop = FALSE]
    full <- if (is.null(extra)) base else cbind(base, extra)
    decomposition <- qr(full)
    q <- qr.Q(decomposition)
    list(base = q[, seq_len(rank0), drop = FALSE],
        added = q[, rank0 + seq_len(decomposition$rank - rank0), drop = FALSE],
        rank0 = rank0, rank1 = decomposition$rank)
}

#' The residual sum of squares of each row of `y` after an orthonormal basis is removed.
#' @noRd
ruvDiagResidualSs <- function(y, basis) {
    if (ncol(basis) == 0L) return(rowSums(y^2))
    rowSums((y - (y %*% basis) %*% t(basis))^2)
}

#' The unscaled variance of an estimable contrast, c'(X'X)^- c, or NA when the contrast is not estimable.
#' @param x Model matrix (may be rank deficient).
#' @param contrast One weight per column of `x`.
#' @noRd
ruvDiagContrastVariance <- function(x, contrast) {
    decomposition <- svd(x)
    keep <- decomposition$d > 1e-8 * max(decomposition$d, 1)
    v <- decomposition$v[, keep, drop = FALSE]
    coordinates <- drop(crossprod(v, contrast))
    outside <- sqrt(sum((contrast - drop(v %*% coordinates))^2))
    if (outside > 1e-6 * sqrt(sum(contrast^2))) return(NA_real_)
    sum((coordinates / decomposition$d[keep])^2)
}

#' The group pairs of a design: every pair of the sorted groups, named "b - a" (the order `omicBatchDeclaration` uses).
#' @return A data frame `group_a`, `group_b`, `label`.
#' @noRd
ruvDiagGroupPairs <- function(group) {
    groups <- sort(unique(as.character(group)))
    if (length(groups) < 2L) {
        return(data.frame(group_a = character(0), group_b = character(0), label = character(0)))
    }
    pairs <- utils::combn(groups, 2L)
    data.frame(group_a = pairs[1L, ], group_b = pairs[2L, ], label = paste(pairs[2L, ], "-", pairs[1L, ]))
}

#' The overlap term of ticket 3.1 for each group pair: the factor by which the unscaled standard error of the pair
#' grows when `terms` join the model of the groups, on the samples given. NA for a pair that cannot be estimated.
#' @param group The group of each sample.
#' @param terms Matrix of further model columns (samples by columns).
#' @return A numeric vector over `ruvDiagGroupPairs(group)`.
#' @noRd
ruvDiagPairOverlap <- function(group, terms) {
    x0 <- ruvDiagIndicators(group)
    x1 <- cbind(x0, terms)
    pairs <- ruvDiagGroupPairs(group)
    sizes <- colSums(x0)
    vapply(seq_len(nrow(pairs)), function(row) {
        contrast <- numeric(ncol(x1))
        contrast[match(pairs$group_b[[row]], colnames(x0))] <- 1
        contrast[match(pairs$group_a[[row]], colnames(x0))] <- -1
        variance0 <- 1 / sizes[[pairs$group_a[[row]]]] + 1 / sizes[[pairs$group_b[[row]]]]
        sqrt(ruvDiagContrastVariance(x1, contrast) / variance0)
    }, numeric(1))
}

# ------------------------------------------------------------------------------------------------------------------
# Rule L: one rule for every level drawn by rearranging labels (ticket 3.3; K-06, K-37).
# ------------------------------------------------------------------------------------------------------------------

#' The number of labelled arrangements of `labels` within `strata`, and the number of distinct ones when two
#' arrangements that differ only by renaming the labels are the same. A renaming maps the set of arrangements onto
#' itself only when it exchanges labels with the same counts in every stratum, and no arrangement is its own image, so
#' the distinct number is the labelled number divided by the number of such renamings.
#' @return `list(labelled, distinct)` (doubles; exact while they are small).
#' @noRd
ruvDiagArrangementCounts <- function(labels, strata) {
    counts <- unclass(table(as.character(strata), as.character(labels)))
    log_labelled <- sum(lfactorial(rowSums(counts))) - sum(lfactorial(counts))
    profiles <- apply(counts, 2L, paste, collapse = ",")
    log_renamings <- sum(lfactorial(as.vector(table(profiles))))
    list(labelled = round(exp(log_labelled)), distinct = round(exp(log_labelled - log_renamings)))
}

#' Every distinct ordering of a multiset of labels, one per row.
#' @noRd
ruvDiagMultisetOrderings <- function(labels) {
    counts <- table(labels)
    orderings <- matrix(NA_character_, nrow = 1L, ncol = length(labels))
    for (value in names(counts)) {
        size <- counts[[value]]
        orderings <- do.call(rbind, lapply(seq_len(nrow(orderings)), function(row) {
            free <- which(is.na(orderings[row, ]))
            places <- if (length(free) == size) matrix(free, ncol = 1L) else utils::combn(free, size)
            filled <- matrix(orderings[row, ], nrow = ncol(places), ncol = length(labels), byrow = TRUE)
            filled[cbind(rep(seq_len(ncol(places)), each = nrow(places)), as.vector(places))] <- value
            filled
        }))
    }
    orderings
}

#' Every labelled arrangement of `labels` within `strata`, one per row (the labels of a stratum stay in it).
#' @noRd
ruvDiagEnumerateArrangements <- function(labels, strata) {
    members <- unname(split(seq_along(labels), strata))
    orderings <- lapply(members, function(index) ruvDiagMultisetOrderings(labels[index]))
    grid <- expand.grid(lapply(orderings, function(ordering) seq_len(nrow(ordering))), KEEP.OUT.ATTRS = FALSE)
    arrangements <- matrix(NA_character_, nrow = nrow(grid), ncol = length(labels))
    for (stratum in seq_along(members)) {
        arrangements[, members[[stratum]]] <- orderings[[stratum]][grid[[stratum]], , drop = FALSE]
    }
    arrangements
}

#' The smallest value that at least 95 % of the arrangements do not exceed (K-37): never an interpolated quantile.
#' @param values One value per distinct arrangement.
#' @param weights The number of labelled arrangements each stands for.
#' @noRd
ruvDiagUpperLevel <- function(values, weights) {
    keep <- !is.na(values)
    values <- values[keep]
    weights <- weights[keep]
    if (!length(values)) return(NA_real_)
    ordered <- order(values)
    needed <- (95 * sum(weights) + 99) %/% 100
    values[ordered][[which(cumsum(weights[ordered]) >= needed)[[1L]]]]
}

#' Rule L: the chance level of a statistic when labels are rearranged among the samples.
#'
#' (i) The distinct arrangements are counted up to renaming of the labels. (ii) Fewer than 20: no level. (iii) At most
#' 999 labelled arrangements: all are enumerated, the observed one among them. (iv) Otherwise 999 arrangements are drawn
#' under the recorded seed and fixed RNG kind and the observed one is counted with them. The level is the smallest
#' value that at least 95 % of the arrangements do not exceed. Under declared technical replicates no level is drawn.
#' The caller's random stream is left as it was.
#' @param labels The labels rearranged, one per sample.
#' @param strata The stratum of each sample (labels stay inside their stratum), or NULL for all samples together.
#' @param statistic Function of a label vector returning a named numeric vector.
#' @param seed The seed of case (iv).
#' @param technical_replicates Whether the design declares technical replicates.
#' @return `list(status, case, distinct, labelled, level, mean, seed, draws)`; `status` is `ok`,
#'   `too_few_arrangements` or `technical_replicates`; `case` is `enumerated`, `drawn` or `none`; `level` and `mean`
#'   are named like the statistic (NULL without a level).
#' @noRd
ruvDiagLabelLevel <- function(labels, strata = NULL, statistic, seed = RUV_DIAGNOSTICS_LABEL_SEED,
    technical_replicates = FALSE) {
    labels <- as.character(labels)
    strata <- if (is.null(strata)) rep("all", length(labels)) else as.character(strata)
    counts <- ruvDiagArrangementCounts(labels, strata)
    result <- function(status, case, level = NULL, mean = NULL, draws = NA_integer_) {
        list(status = status, case = case, distinct = counts$distinct, labelled = counts$labelled, level = level,
            mean = mean, seed = if (identical(case, "drawn")) as.integer(seed) else NA_integer_, draws = draws)
    }
    if (isTRUE(technical_replicates)) return(result("technical_replicates", "none"))
    if (counts$distinct < RUV_DIAGNOSTICS_MIN_ARRANGEMENTS) return(result("too_few_arrangements", "none"))
    if (counts$labelled <= RUV_DIAGNOSTICS_ENUMERATED) {
        arrangements <- ruvDiagEnumerateArrangements(labels, strata)
        keys <- apply(arrangements, 1L, function(x) paste(match(x, unique(x)), collapse = "."))
        first <- !duplicated(keys)
        weights <- as.vector(table(factor(keys, levels = keys[first])))
        arrangements <- arrangements[first, , drop = FALSE]
        case <- "enumerated"
        draws <- NA_integer_
    } else {
        arrangements <- withr::with_seed(seed, {
            drawn <- t(vapply(seq_len(RUV_DIAGNOSTICS_DRAWS), function(i) {
                rearranged <- labels
                for (index in split(seq_along(labels), strata)) rearranged[index] <- labels[index][sample.int(length(index))]
                rearranged
            }, character(length(labels))))
            rbind(labels, drawn, deparse.level = 0L)
        }, .rng_kind = RUV_FACTOR_COUNT_RNG[["kind"]], .rng_normal_kind = RUV_FACTOR_COUNT_RNG[["normal_kind"]],
            .rng_sample_kind = RUV_FACTOR_COUNT_RNG[["sample_kind"]])
        weights <- rep(1L, nrow(arrangements))
        case <- "drawn"
        draws <- RUV_DIAGNOSTICS_DRAWS
    }
    values <- do.call(rbind, lapply(seq_len(nrow(arrangements)), function(row) statistic(arrangements[row, ])))
    level <- apply(values, 2L, ruvDiagUpperLevel, weights = weights)
    average <- apply(values, 2L, function(column) {
        keep <- !is.na(column)
        if (any(keep)) sum(column[keep] * weights[keep]) / sum(weights[keep]) else NA_real_
    })
    result("ok", case, level = level, mean = average, draws = draws)
}

# ------------------------------------------------------------------------------------------------------------------
# D1: groups and batches (the layout alone).
# ------------------------------------------------------------------------------------------------------------------

#' D1. The helper's six fields are read as `omicBatchDeclaration` returns them and never recomputed; the own
#' arithmetic is the table of counts, the residual degrees of freedom without the batch, and per separable group pair
#' the overlap term of the batch on all samples.
#' @param group,batch The group and the batch of each sample (samples without a group already left out).
#' @param declaration The value of `omicBatchDeclaration` for the same design.
#' @return A list with `status` `ok` or `not_declared`.
#' @noRd
ruvDiagD1 <- function(group, batch, declaration) {
    if (!isTRUE(declaration$declared)) {
        return(list(status = "not_declared", n_levels = as.integer(declaration$n_levels)))
    }
    group <- as.character(group)
    batch <- as.character(batch)
    pairs <- ruvDiagGroupPairs(group)
    inestimable <- paste(declaration$inestimable_pairs$group_a, declaration$inestimable_pairs$group_b, sep = "\r")
    pairs$separable <- !paste(pairs$group_a, pairs$group_b, sep = "\r") %in% inestimable
    pairs$overlap <- ruvDiagPairOverlap(group, ruvDiagIndicators(batch))
    pairs$overlap[!pairs$separable] <- NA_real_
    counts <- unclass(table(group, batch))
    list(status = "ok", class = declaration$class, n_levels = declaration$n_levels,
        group_df_added = declaration$group_df_added, residual_df = declaration$residual_df,
        residual_df_without_batch = length(group) - length(unique(group)), groups = length(unique(group)),
        samples = length(group), counts = matrix(as.integer(counts), nrow = nrow(counts), dimnames = dimnames(counts)),
        pairs = pairs)
}

# ------------------------------------------------------------------------------------------------------------------
# D2: variation the declared batch explains.
# ------------------------------------------------------------------------------------------------------------------

#' The partial R2 of a term after the groups, per feature on the samples where the feature was measured: q (the rank
#' the term adds), the residual degrees of freedom without and with the term, and the two residual sums of squares.
#' @param values Feature-by-sample matrix, missing values allowed.
#' @param group,term The group and the term's label of each sample.
#' @return A data frame over the features: `q`, `nu0`, `nu1`, `rss0`, `rss1`, `share` (NA where q is 0, nu1 is below
#'   2 or the feature does not vary after the groups), `complete`.
#' @noRd
ruvDiagTermShare <- function(values, group, term) {
    observed <- !is.na(values)
    key <- apply(observed, 1L, function(row) paste(which(row), collapse = ","))
    out <- data.frame(q = rep(NA_integer_, nrow(values)), nu0 = NA_integer_, nu1 = NA_integer_, rss0 = NA_real_,
        rss1 = NA_real_, share = NA_real_, complete = unname(rowSums(observed) == ncol(values)))
    for (rows in split(seq_len(nrow(values)), key)) {
        index <- which(observed[rows[[1L]], ])
        if (length(index) < 2L) next
        bases <- ruvDiagModelBases(ruvDiagIndicators(group[index]), ruvDiagIndicators(term[index]))
        y <- values[rows, index, drop = FALSE]
        out$q[rows] <- bases$rank1 - bases$rank0
        out$nu0[rows] <- length(index) - bases$rank0
        out$nu1[rows] <- length(index) - bases$rank1
        out$rss0[rows] <- ruvDiagResidualSs(y, bases$base)
        out$rss1[rows] <- ruvDiagResidualSs(y, cbind(bases$base, bases$added))
    }
    eligible <- !is.na(out$q) & out$q >= 1L & out$nu1 >= 2L & out$rss0 > 0
    out$share[eligible] <- 1 - out$rss1[eligible] / out$rss0[eligible]
    out
}

#' The counts of a histogram of values between 0 and 1 in 20 equal bins (the product keeps bin counts, never a
#' per-feature value).
#' @noRd
ruvDiagUnitBins <- function(values) {
    values <- values[!is.na(values)]
    tabulate(pmax(pmin(floor(values * 20) + 1L, 20L), 1L), nbins = 20L)
}

#' D2. Per feature the share of the variation left after the groups that the batch explains, against the chance law
#' of one feature, Beta(q/2, nu1/2); and two numbers of the set, the median and the share of features above their own
#' 95 % point, against rule L with the batch labels rearranged within the groups. The set level is drawn on the
#' features measured in every sample (ticket 3.7), so the record holds the share on those features beside it.
#' @param values Feature-by-sample matrix on the stage's scale.
#' @param group,batch The group and batch of each sample.
#' @param declaration The value of `omicBatchDeclaration`.
#' @param technical_replicates Whether the design declares technical replicates (values, no level and no curve).
#' @param seed The seed of rule L.
#' @return A list with `status` `ok`, `not_declared` or `not_computable` (`reason_code` `one_level`,
#'   `same_as_groups`, `too_few_df` or `no_feature`).
#' @noRd
ruvDiagD2 <- function(values, group, batch, declaration, technical_replicates = FALSE,
    seed = RUV_DIAGNOSTICS_LABEL_SEED) {
    notComputable <- function(code) list(status = "not_computable", reason_code = code)
    if (!isTRUE(declaration$declared)) {
        if (identical(as.integer(declaration$n_levels), 1L)) return(notComputable("one_level"))
        return(list(status = "not_declared"))
    }
    group <- as.character(group)
    batch <- as.character(batch)
    layout <- ruvDiagModelBases(ruvDiagIndicators(group), ruvDiagIndicators(batch))
    q <- layout$rank1 - layout$rank0
    nu1 <- length(group) - layout$rank1
    if (q < 1L) return(notComputable("same_as_groups"))
    if (nu1 < 2L) return(notComputable("too_few_df"))
    per_feature <- ruvDiagTermShare(values, group, batch)
    eligible <- !is.na(per_feature$share)
    if (!any(eligible)) return(notComputable("no_feature"))
    point <- stats::qbeta(0.95, per_feature$q[eligible] / 2, per_feature$nu1[eligible] / 2)
    complete <- values[per_feature$complete & eligible, , drop = FALSE]
    residuals0 <- complete - (complete %*% layout$base) %*% t(layout$base)
    rss0 <- rowSums(residuals0^2)
    setNumbers <- function(labels) {
        added <- ruvDiagModelBases(layout$base, ruvDiagIndicators(labels))$added
        share <- rowSums((residuals0 %*% added)^2) / rss0
        above <- share > stats::qbeta(0.95, ncol(added) / 2, (length(labels) - layout$rank0 - ncol(added)) / 2)
        c(median = stats::median(share), share_above = mean(above))
    }
    observed <- if (nrow(complete)) setNumbers(batch) else c(median = NA_real_, share_above = NA_real_)
    level <- if (nrow(complete)) {
        ruvDiagLabelLevel(batch, group, setNumbers, seed = seed, technical_replicates = technical_replicates)
    } else {
        list(status = "no_complete_feature", case = "none")
    }
    list(status = "ok", q = as.integer(q), nu1 = as.integer(nu1), features = sum(eligible),
        features_complete = nrow(complete), median = observed[["median"]],
        share_above = mean(per_feature$share[eligible] > point),
        share_above_complete = observed[["share_above"]],
        chance_median = stats::qbeta(0.5, q / 2, nu1 / 2), chance_point = stats::qbeta(0.95, q / 2, nu1 / 2),
        nested = all(vapply(split(group, batch), function(g) length(unique(g)) == 1L, logical(1))),
        bins = ruvDiagUnitBins(per_feature$share[eligible]), level = level)
}

# ------------------------------------------------------------------------------------------------------------------
# D3: patterns left after the groups; D4: what the patterns go with.
# ------------------------------------------------------------------------------------------------------------------

#' D3. The run's own count of patterns (`estimateRuvFactorCount`, unchanged in value) with, per shown pattern, its
#' share, the mean share in the shuffles and in how many shuffles the pattern in the same place was at least as large;
#' and from one own decomposition of the same residual matrix: the median noise term if the counted patterns joined
#' the model, the value the same number of patterns gives in the shuffled data, and per group pair the overlap term
#' those patterns would have as factors of the option that uses all features as controls (ticket 3.1 derivation).
#' @param values Feature-by-sample matrix on the stage's scale.
#' @param group The group of each sample.
#' @param units The biological unit of each sample under declared technical replicates, or NULL.
#' @param additional_term A further term removed with the groups (the declared batch), or NULL.
#' @param estimate A saved value of `estimateRuvFactorCount` for the same matrix, or NULL to compute it.
#' @return A list with `status` `ok` or `not_computable` (`reason_code` the refusal's class, `reason` its text). With
#'   `ok`, `share_difference` is the largest difference between the own decomposition's shares and the estimate's, and
#'   the element `internal` holds the sample patterns and the removed model for D4; it is not saved.
#' @noRd
ruvDiagD3 <- function(values, group, units = NULL, additional_term = NULL, estimate = NULL) {
    group <- if (is.factor(group)) droplevels(group) else as.character(group)
    dat <- unname(values[rowSums(!is.finite(values)) == 0L, , drop = FALSE])
    saved <- is.list(estimate) && identical(as.integer(estimate$features_used), nrow(dat)) &&
        identical(as.integer(estimate$samples), ncol(dat))
    if (!saved) {
        estimate <- tryCatch(estimateRuvFactorCount(values, group, technical_replicates = !is.null(units), units = units,
            additional_term = additional_term), ruv_factor_count_unavailable = function(e) e)
    }
    if (inherits(estimate, "condition")) {
        return(list(status = "not_computable", reason_code = class(estimate)[[1L]], reason = conditionMessage(estimate)))
    }
    mod <- ruvFactorCountModel(group, units, additional_term)
    basis <- qr.Q(qr(mod))
    residuals <- dat - (dat %*% basis) %*% t(basis)
    decomposition <- svd(residuals)
    components <- seq_len(nrow(estimate$components))
    d <- decomposition$d[components]
    shares <- d^2 / sum(d^2)
    if (saved && !isTRUE(all.equal(shares, estimate$components$observed_share, tolerance = 1e-8))) {
        return(ruvDiagD3(values, group, units = units, additional_term = additional_term))
    }
    k <- as.integer(estimate$k)
    shown <- seq_len(min(5L, max(k, 1L), length(components)))
    patterns <- data.frame(pattern = shown, share = estimate$components$observed_share[shown],
        shuffled_mean = estimate$components$null_mean[shown],
        reached = as.integer(round(estimate$components$p_value[shown] * estimate$permutations)),
        counted = estimate$components$counted[shown])
    nu0 <- ncol(dat) - ncol(mod)
    nu1 <- nu0 - k
    noise <- NA_real_
    noise_shuffled <- NA_real_
    pairs <- NULL
    if (k >= 1L && nu1 >= 1L) {
        leading <- seq_len(k)
        explained <- rowSums((residuals %*% decomposition$v[, leading, drop = FALSE])^2) / rowSums(residuals^2)
        noise <- stats::median(sqrt(pmax(1 - explained, 0) * nu0 / nu1), na.rm = TRUE)
        noise_shuffled <- sqrt((1 - mean(rowSums(estimate$null_shares[, leading, drop = FALSE]))) * nu0 / nu1)
        if (is.null(units) && is.null(additional_term)) {
            factors <- sweep(crossprod(dat, decomposition$u[, leading, drop = FALSE]), 2L, d[leading], "/")
            pairs <- ruvDiagGroupPairs(group)
            pairs$overlap <- ruvDiagPairOverlap(group, factors)
        }
    }
    scored <- seq_len(min(5L, max(k, 2L), length(components)))
    list(status = "ok", k = k, rule_threshold = as.integer(round(estimate$p_threshold * estimate$permutations)),
        permutations = as.integer(estimate$permutations), seed = as.integer(estimate$seed),
        features_used = nrow(dat), features_total = nrow(values), samples = ncol(dat), removed = estimate$removed,
        rng_kind = estimate$rng_kind, sva_version = estimate$sva_version, saved_estimate = saved,
        share_difference = max(abs(shares - estimate$components$observed_share)),
        patterns = patterns, nu0 = as.integer(nu0), nu1 = as.integer(nu1), noise = noise, noise_shuffled = noise_shuffled,
        pairs = pairs, estimate = estimate,
        internal = list(scores = decomposition$v[, scored, drop = FALSE], model = mod))
}

#' D4. For each design column that varies within a group, the share of each shown pattern the column explains after
#' the removed model, and one level per column: rule L with the column's labels rearranged within the groups, on the
#' largest share over the shown patterns.
#' @param d3 The value of `ruvDiagD3` (status `ok`).
#' @param group The group of each sample.
#' @param columns Named list of label vectors, one per design column.
#' @param samples The sample names (kept with the scores of patterns 1 and 2 for the scatter plot).
#' @param technical_replicates Whether the design declares technical replicates.
#' @param seed The seed of rule L.
#' @return `list(status, patterns, samples, scores, columns)`; `columns` is a named list, each with `status` `ok` or
#'   `not_computable`.
#' @noRd
ruvDiagD4 <- function(d3, group, columns, samples, technical_replicates = FALSE, seed = RUV_DIAGNOSTICS_LABEL_SEED) {
    scores <- d3$internal$scores
    model <- d3$internal$model
    group <- as.character(group)
    perColumn <- lapply(columns, function(labels) {
        labels <- trimws(as.character(labels))
        if (anyNA(labels) || any(!nzchar(labels))) return(list(status = "not_computable", reason_code = "missing_values"))
        shares <- function(arranged) {
            added <- ruvDiagModelBases(model, ruvDiagIndicators(arranged))$added
            if (ncol(added) == 0L) return(rep(NA_real_, ncol(scores)))
            colSums(crossprod(added, scores)^2)
        }
        observed <- shares(labels)
        if (anyNA(observed)) return(list(status = "not_computable", reason_code = "constant_within_groups"))
        level <- ruvDiagLabelLevel(labels, group, function(arranged) c(largest = max(shares(arranged))), seed = seed,
            technical_replicates = technical_replicates)
        list(status = "ok", shares = observed, largest = max(observed), level = level)
    })
    list(status = "ok", patterns = ncol(scores), samples = as.character(samples),
        scores = unname(scores[, seq_len(min(2L, ncol(scores))), drop = FALSE]), columns = perColumn)
}

# ------------------------------------------------------------------------------------------------------------------
# D5: the control features between the groups.
# ------------------------------------------------------------------------------------------------------------------

#' The F test of the groups for each feature on the samples where it was measured (one-way analysis of variance).
#' A feature is usable when every group is observed and at least 2 residual degrees of freedom are left.
#' @param values Feature-by-sample matrix, missing values allowed.
#' @param group The group of each sample.
#' @return `list(p, usable, means)`: the p-value per feature (NA when not usable), and the feature-by-group means.
#' @noRd
ruvDiagGroupF <- function(values, group) {
    indicators <- ruvDiagIndicators(group)
    observed <- !is.na(values)
    filled <- values
    filled[!observed] <- 0
    n_group <- (observed * 1) %*% indicators
    n <- rowSums(n_group)
    centre <- rowSums(filled) / n
    centred <- (filled - centre) * observed
    sums <- centred %*% indicators
    terms <- sums^2 / n_group
    terms[n_group == 0] <- 0
    between <- rowSums(terms)
    within <- pmax(rowSums(centred^2) - between, 0)
    df1 <- ncol(indicators) - 1L
    df2 <- n - ncol(indicators)
    usable <- rowSums(n_group > 0) == ncol(indicators) & df2 >= 2
    p <- rep(NA_real_, nrow(values))
    p[usable] <- stats::pf((between[usable] / df1) / (within[usable] / df2[usable]), df1, df2[usable], lower.tail = FALSE)
    means <- sums / n_group + centre
    means[n_group == 0] <- NA_real_
    list(p = p, usable = usable, means = means)
}

#' D5. Per usable control the F test of the groups; the number and share with p < 0.05; per group pair the median
#' difference of the controls; and for the set, rule L with the group labels rearranged among the samples.
#' @param values Feature-by-sample matrix on the stage's scale, rows named by feature id.
#' @param group The group of each sample.
#' @param control_ids The control list of the design, or NULL.
#' @param technical_replicates Whether the design declares technical replicates.
#' @param seed The seed of rule L.
#' @return A list with `status` `ok`, `no_list` or `no_control_in_data`.
#' @noRd
ruvDiagD5 <- function(values, group, control_ids = NULL, technical_replicates = FALSE,
    seed = RUV_DIAGNOSTICS_LABEL_SEED) {
    if (!length(control_ids)) return(list(status = "no_list"))
    group <- as.character(group)
    found <- rownames(values) %in% as.character(control_ids)
    if (!any(found)) return(list(status = "no_control_in_data", listed = length(control_ids), found = 0L))
    controls <- values[found, , drop = FALSE]
    tested <- ruvDiagGroupF(controls, group)
    usable <- sum(tested$usable)
    below <- sum(tested$p[tested$usable] < 0.05)
    pairs <- ruvDiagGroupPairs(group)
    pairs$median_difference <- vapply(seq_len(nrow(pairs)), function(row) {
        stats::median(tested$means[tested$usable, pairs$group_b[[row]]] - tested$means[tested$usable, pairs$group_a[[row]]])
    }, numeric(1))
    shareBelow <- function(labels) {
        arranged <- ruvDiagGroupF(controls, labels)
        c(share = if (any(arranged$usable)) mean(arranged$p[arranged$usable] < 0.05) else NA_real_)
    }
    level <- if (usable > 0L) {
        ruvDiagLabelLevel(group, NULL, shareBelow, seed = seed, technical_replicates = technical_replicates)
    } else {
        list(status = "no_usable_control", case = "none")
    }
    list(status = "ok", listed = length(control_ids), found = sum(found), usable = usable, below = below,
        share = if (usable > 0L) below / usable else NA_real_, pairs = pairs,
        bins = if (usable >= 20L) ruvDiagUnitBins(tested$p[tested$usable]) else NULL, level = level)
}

# ------------------------------------------------------------------------------------------------------------------
# One assay, one stage: the cheap part (D1, D2, D5) and the shuffle part (D3, D4).
# ------------------------------------------------------------------------------------------------------------------

#' Run a computation under a time limit: its value, or an object of class `ruv_diagnostics_timeout`.
#' @param compute A function without arguments.
#' @param seconds The limit in seconds; NULL or 0 is no limit.
#' @noRd
ruvDiagWithDeadline <- function(compute, seconds = NULL) {
    if (is.null(seconds) || !is.finite(seconds) || seconds <= 0) return(compute())
    started <- proc.time()[["elapsed"]]
    on.exit(setTimeLimit(elapsed = Inf, transient = FALSE), add = TRUE)
    tryCatch({
        setTimeLimit(elapsed = seconds, transient = TRUE)
        compute()
    }, error = function(e) {
        if (!grepl("time limit", conditionMessage(e), fixed = TRUE) && proc.time()[["elapsed"]] - started < seconds) stop(e)
        structure(list(seconds = seconds), class = "ruv_diagnostics_timeout")
    })
}

#' The design columns a diagnostics call reads, aligned with the columns of the matrix: the samples without a group
#' are left out, as `omicBatchDeclaration` leaves them out.
#' @param design The design table, one row per column of the matrix, in its order.
#' @param group_column The design's group slot.
#' @param units The biological unit of each sample under declared technical replicates, or NULL.
#' @return `list(keep, group, batch, declaration, units, columns)`.
#' @noRd
ruvDiagDesign <- function(design, group_column, units = NULL) {
    checkmate::assert_data_frame(design)
    checkmate::assert_choice(group_column, names(design))
    group <- trimws(as.character(design[[group_column]]))
    keep <- !is.na(group) & nzchar(group)
    declaration <- omicBatchDeclaration(design, group_column)
    columns <- lapply(stats::setNames(nm = intersect(RUV_DIAGNOSTICS_COLUMNS, names(design))), function(name) {
        labels <- trimws(as.character(design[[name]][keep]))
        if (all(is.na(labels) | !nzchar(labels))) NULL else labels
    })
    columns <- columns[!vapply(columns, is.null, logical(1))]
    if (!is.null(units)) columns$technical_replicate_unit <- as.character(units)[keep]
    list(keep = keep, group = group[keep], batch = if ("batch" %in% names(design)) trimws(as.character(design$batch[keep])),
        declaration = declaration, units = if (!is.null(units)) as.character(units)[keep], columns = columns)
}

#' The diagnostics of one assay at one stage, in two parts so that the cheap ones are shown first.
#'
#' `cheap`: D1 (the layout), D2 and D5. `shuffle`: D3, D3 with the declared batch also removed, and D4. The shuffle
#' part is computed without a request only up to `RUV_DIAGNOSTICS_AUTO_SIZE` and stops after `deadline` seconds; either
#' limit gives a status, never an error. With a saved estimate of the same matrix no shuffle is repeated for D3.
#' @param values Feature-by-sample matrix on the stage's scale, rows named by feature id.
#' @param design The design table, one row per column of `values`, in its order.
#' @param group_column The design's group slot.
#' @param part `cheap` or `shuffle`.
#' @param control_ids The design's control list, or NULL.
#' @param units The biological unit of each sample under declared technical replicates, or NULL.
#' @param estimate A saved value of `estimateRuvFactorCount` for `values`, or NULL.
#' @param requested Whether the analyst asked for the shuffle part (no size limit).
#' @param deadline Seconds after which the shuffle part stops; NULL is no limit.
#' @return A named list of diagnostics, each a list with a `status`.
#' @noRd
computeRuvDiagnostics <- function(values, design, group_column, part = c("cheap", "shuffle"), control_ids = NULL,
    units = NULL, estimate = NULL, requested = FALSE, deadline = ruvDiagnosticsDeadline()) {
    part <- match.arg(part)
    checkmate::assert_matrix(values, mode = "numeric", ncols = nrow(design))
    read <- ruvDiagDesign(design, group_column, units)
    values <- values[, read$keep, drop = FALSE]
    technical <- !is.null(read$units)
    if (identical(part, "cheap")) {
        return(list(
            d1 = ruvDiagD1(read$group, read$batch, read$declaration),
            d2 = ruvDiagD2(values, read$group, read$batch, read$declaration, technical_replicates = technical),
            d5 = ruvDiagD5(values, read$group, control_ids, technical_replicates = technical)))
    }
    complete <- sum(rowSums(!is.finite(values)) == 0L)
    saved <- is.list(estimate) && identical(as.integer(estimate$features_used), complete) &&
        identical(as.integer(estimate$samples), ncol(values))
    batch_variant <- isTRUE(read$declaration$declared)
    oversize <- !requested && complete * ncol(values)^2 > RUV_DIAGNOSTICS_AUTO_SIZE
    size_status <- list(status = "not_computed_size", features_complete = complete, samples = ncol(values))
    if (oversize && !saved) return(list(d3 = size_status, d3_batch = if (batch_variant) size_status, d4 = size_status))
    computed <- ruvDiagWithDeadline(function() {
        d3 <- ruvDiagD3(values, read$group, units = read$units, estimate = if (saved) estimate)
        d3_batch <- if (!batch_variant) {
            NULL
        } else if (oversize) {
            size_status
        } else {
            ruvDiagD3(values, read$group, units = read$units, additional_term = read$batch)
        }
        d4 <- if (identical(d3$status, "ok")) {
            ruvDiagD4(d3, read$group, read$columns, colnames(values), technical_replicates = technical)
        } else {
            list(status = "not_computable", reason_code = "d3")
        }
        list(d3 = d3, d3_batch = d3_batch, d4 = d4)
    }, if (requested) NULL else deadline)
    if (inherits(computed, "ruv_diagnostics_timeout")) {
        status <- list(status = "timed_out", seconds = computed$seconds)
        return(list(d3 = status, d3_batch = if (batch_variant) status, d4 = status))
    }
    computed$d3$internal <- NULL
    if (!is.null(computed$d3_batch)) computed$d3_batch$internal <- NULL
    computed
}

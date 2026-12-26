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
#   D6 the estimated factors                       ruvDiagD6
#   D7 the effect on each comparison               ruvDiagD7
#   D8 held-out controls, before and after         ruvDiagD8
# Rule L (one rule for every level drawn by rearranging labels) is `ruvDiagLabelLevel`.

#' The schema of the diagnostics product and the version of the diagnostic scale; both are recorded with every value.
#' @noRd
RUV_DIAGNOSTICS_SCHEMA <- "ruv_diagnostics/1"

#' @noRd
RUV_DIAGNOSTICS_SCALE_VERSION <- "1"

#' The seed of every level drawn by rearranging labels (rule L, case iv) and of the split of the controls (D8).
#' @noRd
RUV_DIAGNOSTICS_LABEL_SEED <- 20261205L

#' The seed of the 2,000 random factor sets D7's overlap is read against (the number KIT-313's reference uses).
#' @noRd
RUV_DIAGNOSTICS_REFERENCE_SEED <- 20261204L

#' @noRd
RUV_DIAGNOSTICS_REFERENCE_DRAWS <- 2000L

#' The fold-change difference between the two fits that D7 counts, in log2 units (draft: the amount is the owner's).
#' @noRd
RUV_DIAGNOSTICS_FOLD_CHANGE <- 1

#' D8 is computed only at the size it is validated at: at least this many controls usable for the estimate (25 per
#' half) and at most this many factors (VAL-562 item 8).
#' @noRd
RUV_DIAGNOSTICS_D8_CONTROLS <- 50L

#' @noRd
RUV_DIAGNOSTICS_D8_MAX_K <- 5L

#' Rule L: below this number of distinct arrangements no level is shown; up to `RUV_DIAGNOSTICS_ENUMERATED` labelled
#' arrangements all are enumerated; above it `RUV_DIAGNOSTICS_DRAWS` arrangements are drawn.
#' @noRd
RUV_DIAGNOSTICS_MIN_ARRANGEMENTS <- 20L

#' @noRd
RUV_DIAGNOSTICS_ENUMERATED <- 999L

#' @noRd
RUV_DIAGNOSTICS_DRAWS <- 999L

#' D3 is computed without a request only up to this size (features measured in every sample times samples squared:
#' 17,361 features by 24 samples, 4,340 by 48, 1,000 by 100), and the automatic request stops after this many seconds,
#' per assay. The size is the ticket's 2e8 lowered by the measured timing (ticket 3.7; KIT-316 audit I-05, ledger
#' VAL-637). Basis: the request of a design with a declared batch, which holds two count estimates, on one core with the
#' reference BLAS (`docs/qa/workflow-execution/kit/kit-316/pilot/k316-timing-grid.tsv`): at 1e7 it took 212 s, 76 s and
#' 43 s at 24, 48 and 100 samples, inside 270 s (the 300 s less a tenth for a slower machine) on all three; at 2e7 it
#' took 434 s at 24 samples. The time follows the number of features more than this size (the estimate shuffles every
#' row): below the size, 60,000 features by 12 samples took 694 s, so such a request still ends `timed_out`. Above the
#' size the entry has the size status and the "Compute" control.
#' @noRd
RUV_DIAGNOSTICS_AUTO_SIZE <- 1e7

#' @noRd
RUV_DIAGNOSTICS_AUTO_DEADLINE <- 300

#' D3's count on data simulated with no hidden pattern: the percentage of runs in which it counted at least one, by the
#' route's label (`ruvDiagnosticsRouteLabel`): transcriptomics 41, DIA with limpa 12, against about 5 expected (ledger
#' VAL-668, owner ruling 2026-12-06, from the counted runs of KIT-316 scored under VAL-666: 40.6 % and 11.6 %). The
#' caution sentence `diag_d3_count_caution` is shown on these two routes only; classic proteomics, lipidomics and
#' metabolomics have no entry here (4.7 %, 6.1 % and 7.0 %) and never show it.
#' @noRd
RUV_DIAGNOSTICS_D3_NULL_RATE <- c(counts_model = 41, unweighted = 12)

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

#' The decomposition `ruvDiagContrastVariance` reads: the right singular vectors and singular values of a model matrix
#' that carry its rank.
#' @noRd
ruvDiagRowSpace <- function(x) {
    decomposition <- svd(x)
    keep <- decomposition$d > 1e-8 * max(decomposition$d, 1)
    list(v = decomposition$v[, keep, drop = FALSE], d = decomposition$d[keep])
}

#' The unscaled variance of an estimable contrast, c'(X'X)^- c, or NA when the contrast is not estimable.
#' @param space The value of `ruvDiagRowSpace` for the model matrix (may be rank deficient).
#' @param contrast One weight per column of the model matrix.
#' @noRd
ruvDiagContrastVariance <- function(space, contrast) {
    coordinates <- drop(crossprod(space$v, contrast))
    outside <- sqrt(sum((contrast - drop(space$v %*% coordinates))^2))
    if (outside > 1e-6 * sqrt(sum(contrast^2))) return(NA_real_)
    sum((coordinates / space$d)^2)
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
    space0 <- ruvDiagRowSpace(x0)
    space1 <- ruvDiagRowSpace(x1)
    vapply(seq_len(nrow(pairs)), function(row) {
        contrast <- ruvDiagPairContrast(colnames(x0), pairs$group_a[[row]], pairs$group_b[[row]], ncol(x1))
        sqrt(ruvDiagContrastVariance(space1, contrast) / ruvDiagContrastVariance(space0, contrast[seq_len(ncol(x0))]))
    }, numeric(1))
}

#' The weights of the comparison "b - a" over the columns of a model whose first columns are the group indicators.
#' NA weights when a group has no column (it is not observed).
#' @noRd
ruvDiagPairContrast <- function(groups, group_a, group_b, columns) {
    contrast <- numeric(columns)
    if (!all(c(group_a, group_b) %in% groups)) return(rep(NA_real_, columns))
    contrast[match(group_b, groups)] <- 1
    contrast[match(group_a, groups)] <- -1
    contrast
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
    # KIT-314 implementation audit IA-07: for a design of one group the helper's class is `estimable`, of no comparison.
    # D1 makes no statement there: a status, without the class.
    if (length(unique(group)) < 2L) {
        return(list(status = "no_group_contrast", n_levels = as.integer(declaration$n_levels), groups = length(unique(group))))
    }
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
#' @return `list(status, patterns, samples, scores, group, labels, columns)`; `samples`, `scores` (patterns 1 and 2),
#'   `group` and `labels` are what the scatter plot draws; `columns` is a named list, each with `status` `ok` or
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
        scores = unname(scores[, seq_len(min(2L, ncol(scores))), drop = FALSE]), group = group,
        labels = lapply(columns, function(labels) trimws(as.character(labels))), columns = perColumn)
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
#' @param match_ids The ids matched to the rows (KIT-322: the control rows of a table whose keys the accession clean-up
#'   rewrote); the control list itself by default. `control_ids` stays the list that is counted and identified.
#' @return A list with `status` `ok`, `no_list` or `no_control_in_data`.
#' @noRd
ruvDiagD5 <- function(values, group, control_ids = NULL, technical_replicates = FALSE,
    seed = RUV_DIAGNOSTICS_LABEL_SEED, match_ids = control_ids) {
    if (!length(control_ids)) return(list(status = "no_list"))
    group <- as.character(group)
    found <- rownames(values) %in% as.character(match_ids)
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
# D7: the effect of the option's terms on each comparison (after the run).
# ------------------------------------------------------------------------------------------------------------------

#' `limma::lmFit` without the warning it gives when a term cannot be estimated on a feature's own samples (D7 counts
#' those features itself, `ruvDiagEstimable`).
#' @noRd
ruvDiagLmFit <- function(values, design) {
    withCallingHandlers(limma::lmFit(values, design), warning = function(w) {
        if (grepl("Partial NA coefficients", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    })
}

#' Whether each comparison can be estimated in a model on each feature's own samples: one check per pattern of
#' measured samples. limma keeps a comparison when a further term is aliased with it on a feature's samples (it drops
#' the term from that feature's fit and reports the comparison of the groups alone), so this is not read from the fit.
#' @param observed Logical feature-by-sample matrix.
#' @param design The model matrix on all samples.
#' @param contrasts Weights over the columns of `design`, one column per comparison.
#' @return Logical feature-by-comparison matrix.
#' @noRd
ruvDiagEstimable <- function(observed, design, contrasts) {
    keys <- if (all(observed)) rep("", nrow(observed)) else apply(observed, 1L, function(row) paste(which(!row), collapse = "."))
    first <- which(!duplicated(keys))
    by_pattern <- vapply(first, function(feature) {
        rows <- observed[feature, ]
        if (!any(rows)) return(rep(FALSE, ncol(contrasts)))
        space <- ruvDiagRowSpace(design[rows, , drop = FALSE])
        apply(contrasts, 2L, function(contrast) !is.na(ruvDiagContrastVariance(space, contrast)))
    }, logical(ncol(contrasts)))
    t(matrix(by_pattern, nrow = ncol(contrasts)))[match(keys, keys[first]), , drop = FALSE]
}

#' The two fits of D7, per feature on its observed samples: the groups alone (`~ 0 + groups`, comparisons by
#' `limma::contrasts.fit`, exact for that design) and the groups with the terms, each comparison by
#' `ruvExactContrastsFit` (decision M29). Unweighted ordinary least squares in both. Columns of `terms` that add nothing
#' to the groups on all samples (one indicator of a batch, a term equal to the groups) are left out.
#' @param values Feature-by-sample matrix the test uses (missing values as NA).
#' @param group The group of each sample.
#' @param terms Sample-by-term matrix of the option's further model columns.
#' @return `list(q, pairs)` and, when `q` is at least 1 and there is a pair: `noise` (per feature, the ratio of the
#'   residual standard deviations), and feature-by-pair matrices `overlap` (the ratio of the unscaled standard errors),
#'   `product`, `difference` (fold change with the terms minus without), `tested0`, `tested1` and `both`. A feature is
#'   tested for a pair in a fit when the pair can be estimated on its samples and a residual degree of freedom is left.
#' @noRd
ruvDiagD7Fits <- function(values, group, terms) {
    group <- as.character(group)
    x0 <- ruvDiagIndicators(group)
    full <- cbind(x0, unname(as.matrix(terms)))
    decomposition <- qr(full)
    design1 <- full[, sort(decomposition$pivot[seq_len(decomposition$rank)]), drop = FALSE]
    q <- ncol(design1) - ncol(x0)
    pairs <- ruvDiagGroupPairs(group)
    if (q < 1L || nrow(pairs) < 1L) return(list(q = q, pairs = pairs))
    colnames(design1) <- c(colnames(x0), paste0("term", seq_len(q)))
    contrasts1 <- vapply(seq_len(nrow(pairs)), function(row) {
        ruvDiagPairContrast(colnames(x0), pairs$group_a[[row]], pairs$group_b[[row]], ncol(design1))
    }, numeric(ncol(design1)))
    dimnames(contrasts1) <- list(colnames(design1), pairs$label)
    fit0 <- ruvDiagLmFit(values, x0)
    fit1 <- ruvDiagLmFit(values, design1)
    compared0 <- limma::contrasts.fit(fit0, contrasts1[seq_len(ncol(x0)), , drop = FALSE])
    compared1 <- ruvExactContrastsFit(fit1, contrasts1, design1, function(design) ruvDiagLmFit(values, design))
    tested0 <- is.finite(compared0$coefficients) & is.finite(fit0$sigma) & fit0$sigma > 0
    tested1 <- ruvDiagEstimable(!is.na(values), design1, contrasts1) & is.finite(compared1$coefficients) &
        is.finite(fit1$sigma)
    both <- unname(tested0 & tested1)
    noise <- unname(fit1$sigma / fit0$sigma)
    overlap <- unname(compared1$stdev.unscaled / compared0$stdev.unscaled)
    overlap[!both] <- NA_real_
    difference <- unname(compared1$coefficients - compared0$coefficients)
    difference[!both] <- NA_real_
    list(q = q, pairs = pairs, noise = noise, overlap = overlap, product = overlap * noise, difference = difference,
        tested0 = unname(tested0), tested1 = unname(tested1), both = both)
}

#' The 95th percentile, per group pair, of the overlap term on all samples for random factor sets of the same size:
#' a sample-level reference for D7's overlap. The draws are those of KIT-313's reference (the same seed, RNG kinds and
#' order: `draws` matrices of `length(group) * q` standard normal numbers); the caller's random stream is untouched.
#' @return One number per pair of `ruvDiagGroupPairs(group)`; NA when the factors would leave no residual degree of
#'   freedom.
#' @noRd
ruvDiagOverlapReference <- function(group, q, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS, level = 0.95,
    seed = RUV_DIAGNOSTICS_REFERENCE_SEED) {
    group <- as.character(group)
    n <- length(group)
    pairs <- nrow(ruvDiagGroupPairs(group))
    if (n - length(unique(group)) - q < 1L) return(rep(NA_real_, pairs))
    drawn <- withr::with_seed(seed, vapply(seq_len(draws), function(draw) {
        ruvDiagPairOverlap(group, matrix(stats::rnorm(n * q), n, q))
    }, numeric(pairs)), .rng_kind = RUV_FACTOR_COUNT_RNG[["kind"]], .rng_normal_kind = RUV_FACTOR_COUNT_RNG[["normal_kind"]],
        .rng_sample_kind = RUV_FACTOR_COUNT_RNG[["sample_kind"]])
    apply(matrix(drawn, nrow = pairs), 1L, function(values) unname(stats::quantile(values, level, type = 7)))
}

#' D7. From the two fits of `ruvDiagD7Fits`: the median noise term over the features tested in both fits; per group
#' pair the median overlap term and the median product over the features tested for the pair in both fits, the number
#' of those features whose own overlap term exceeds 2, 5 and 10, the number tested without the terms and not with them
#' (`lost`), and the number whose fold change differs between the fits by more than `amount`. The product is the ratio
#' of the two fits' standard errors before any variance moderation (ticket 3.1). For the frozen reading P-R13 the
#' features with a missing value are also counted per pair, in any sample (`with_missing`) and in the pair's own
#' samples (`pair_missing`), each with its number above an overlap of 5.
#' @param values Feature-by-sample matrix the test uses.
#' @param group The group of each sample.
#' @param terms Sample-by-term matrix of the option's further model columns (the factors, or the batch indicators).
#' @param legacy Whether the option tests corrected values (no model terms to describe).
#' @param technical_replicates Whether the design declares technical replicates.
#' @param noise_shuffled D3's shuffled-data value of the noise term, for the options whose factors are the leading
#'   patterns of all features; NA otherwise.
#' @param amount The fold-change difference counted, in log2 units.
#' @param random_reference Whether the terms are estimated factors, read against random factor sets.
#' @return A list with `status` `ok`, `legacy_option`, `technical_replicates`, `no_terms` or `not_computable`.
#' @noRd
ruvDiagD7 <- function(values, group, terms, legacy = FALSE, technical_replicates = FALSE, noise_shuffled = NA_real_,
    amount = RUV_DIAGNOSTICS_FOLD_CHANGE, random_reference = TRUE) {
    if (isTRUE(legacy)) return(list(status = "legacy_option"))
    if (isTRUE(technical_replicates)) return(list(status = "technical_replicates"))
    if (is.null(terms) || NCOL(terms) == 0L) return(list(status = "no_terms"))
    group <- as.character(group)
    values[!is.finite(values)] <- NA_real_
    fits <- ruvDiagD7Fits(values, group, terms)
    if (nrow(fits$pairs) < 1L) return(list(status = "not_computable", reason_code = "one_group"))
    if (fits$q < 1L) return(list(status = "not_computable", reason_code = "terms_add_nothing"))
    missing <- is.na(values)
    incomplete <- rowSums(missing) > 0L
    pairs <- fits$pairs
    counted <- lapply(seq_len(nrow(pairs)), function(pair) {
        both <- fits$both[, pair]
        overlap <- fits$overlap[, pair]
        in_pair <- rowSums(missing[, group %in% c(pairs$group_a[[pair]], pairs$group_b[[pair]]), drop = FALSE]) > 0L
        data.frame(features = sum(both), overlap = stats::median(overlap[both]),
            product = stats::median(fits$product[both, pair]), above_2 = sum(overlap[both] > 2),
            above_5 = sum(overlap[both] > 5), above_10 = sum(overlap[both] > 10),
            lost = sum(fits$tested0[, pair] & !fits$tested1[, pair]),
            moved = sum(abs(fits$difference[both, pair]) > amount),
            with_missing = sum(both & incomplete), with_missing_above_5 = sum(overlap[both & incomplete] > 5),
            pair_missing = sum(both & in_pair), pair_missing_above_5 = sum(overlap[both & in_pair] > 5))
    })
    pairs <- cbind(pairs, do.call(rbind, counted))
    pairs$reference <- if (isTRUE(random_reference)) ruvDiagOverlapReference(group, fits$q) else NA_real_
    tested <- rowSums(fits$both) > 0L
    list(status = "ok", q = as.integer(fits$q), amount = amount, features = sum(tested),
        noise = stats::median(fits$noise[tested]), noise_shuffled = as.numeric(noise_shuffled), pairs = pairs,
        reference = if (isTRUE(random_reference)) {
            list(seed = RUV_DIAGNOSTICS_REFERENCE_SEED, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS, level = 0.95)
        })
}

# ------------------------------------------------------------------------------------------------------------------
# D6: the estimated factors (after a run of a new design that estimated at least one factor).
# ------------------------------------------------------------------------------------------------------------------

#' D6. The run's estimated factors against the groups and, when a batch is declared, against the batch. Per factor
#' the multiple correlation with the groups (UVR-070's statistic): the values the step recorded where its product
#' keeps one per factor (`recorded`), else UVR-070's own function on the same factors (`ruvFactorGroupAssociations`);
#' the same statistic with the batch. All factors jointly with the groups: KIT-313's `ruvFactorDesignCorrelation`,
#' over all group dimensions. The references are KIT-313's `ruvDesignCorrelationReference` (2,000 random factor sets,
#' seed 20261204): k = 1 beside each single factor, the run's k beside the joint value, and k = 1 on the batch column
#' beside the batch values (plan audit K-13). The sample values are kept for the plot.
#' @param terms Sample-by-factor matrix of the run's estimated factors (rows named by sample), or NULL.
#' @param group The group of each sample.
#' @param batch The batch of each sample, or NULL.
#' @param declaration The value of `omicBatchDeclaration` for the same design, or NULL.
#' @param recorded The per-factor values the step recorded for UVR-070, or NULL.
#' @param first_pass_check Whether the step ran KIT-313's joint check, whose own text then reads the joint value.
#' @param legacy Whether the option tests corrected values (no model terms to describe).
#' @param columns KIT-327: the value of `ruvDiagDesignColumns` for the same samples, or NULL (no `design`).
#' @param association KIT-327: the check the step recorded (`ruvGroupAssociationCheck`'s value), or NULL where the
#'   route records none.
#' @param setting KIT-327: `list(omic, ruv_design, ruv_k_rule, earlier_approach)`, the ids of the run's declared
#'   setting (NA where the route has none) and whether the run has no declared design.
#' @return A list with `status` `ok`, `legacy_option`, `no_terms` or `not_computable`. KIT-327 adds to an `ok` value
#'   `design` and `design_values` (with `columns`; `ruvDiagD6Design`) and `limit` (`ruvDiagD6Limit`).
#' @noRd
ruvDiagD6 <- function(terms, group, batch = NULL, declaration = NULL, recorded = NULL, first_pass_check = FALSE,
    legacy = FALSE, columns = NULL, association = NULL, setting = NULL) {
    if (isTRUE(legacy)) return(list(status = "legacy_option"))
    if (is.null(terms) || NCOL(terms) == 0L) return(list(status = "no_terms"))
    terms <- as.matrix(terms)
    group <- as.character(group)
    if (length(unique(group)) < 2L) return(list(status = "not_computable", reason_code = "one_group"))
    k <- ncol(terms)
    from_record <- is.numeric(recorded) && length(recorded) == k && !anyNA(recorded)
    declared <- isTRUE(declaration$declared)
    batch <- if (declared) as.character(batch)
    reference <- function(labels, factors) {
        ruvDesignCorrelationReference(labels, factors, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS, level = 0.95)
    }
    factors <- data.frame(factor = seq_len(k),
        group = if (from_record) as.numeric(recorded) else ruvFactorGroupAssociations(terms, group),
        group_reference = reference(group, 1L),
        batch = if (declared) ruvFactorGroupAssociations(terms, batch) else NA_real_,
        batch_reference = if (declared) reference(batch, 1L) else NA_real_)
    d6 <- list(status = "ok", k = k, groups = length(unique(group)), association_source = if (from_record) "recorded" else "computed",
        batch_declared = declared, factors = factors, joint = ruvFactorDesignCorrelation(terms, group),
        joint_reference = reference(group, k), first_pass_check = isTRUE(first_pass_check),
        reference = list(seed = RUV_DESIGN_REFERENCE_SEED, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS, level = 0.95),
        samples = as.character(rownames(terms) %||% seq_len(nrow(terms))), scores = unname(terms), group = group,
        labels = if (declared) list(batch = batch) else list())
    # KIT-327: the factors against every design column, and the recorded limit (additive; nothing above changes)
    if (!is.null(columns)) d6 <- c(d6, ruvDiagD6Design(terms, group, columns, factors$group))
    d6$limit <- ruvDiagD6Limit(association, setting)
    d6
}

#' KIT-327 (3.1): the design columns D6 reads the factors against, for the samples with a group, in a fixed order: the
#' group slot, `batch`, `replicates`, the technical-replicate column, `factor1` to `factor3`, then every other column
#' in the table's order. Left out: the sample column, `tech_reps`, and the run's own factors (a column named as a
#' column of the factor matrix, or matching `^W_?[0-9]+$`: the classic `W1..Wk`, the transcriptomics `W_1..W_k` and a
#' factor column an earlier run left behind). A column that is absent or empty for every sample is not listed. D4's
#' column set (`RUV_DIAGNOSTICS_COLUMNS`) is its own and is not read here.
#' @param design The design table, one row per sample.
#' @param group_column The design's group slot.
#' @param keep The rows read (`ruvDiagDesign`'s `keep`).
#' @param sample_column,technical_column The names of the sample and technical-replicate columns, or NULL.
#' @param factor_names The column names of the run's factor matrix, or NULL.
#' @param technical_replicates Whether the design declares technical replicates.
#' @return `list(group_column, technical_replicates, labels_only, values)`: `labels_only` names the fixed columns,
#'   always read as labels; `values` is a named list of trimmed character vectors, an empty value NA.
#' @noRd
ruvDiagDesignColumns <- function(design, group_column, keep = rep(TRUE, nrow(design)), sample_column = NULL,
    technical_column = NULL, factor_names = NULL, technical_replicates = FALSE) {
    checkmate::assert_data_frame(design)
    checkmate::assert_choice(group_column, names(design))
    fixed <- c(group_column, "batch", "replicates", technical_column, "factor1", "factor2", "factor3")
    left_out <- c(sample_column, "tech_reps", OMICS_SAMPLE_ROLE_COLUMN, factor_names, grep("^W_?[0-9]+$", names(design), value = TRUE))
    ordered <- setdiff(unique(c(intersect(fixed, names(design)), names(design))), left_out)
    values <- lapply(stats::setNames(nm = ordered), function(name) {
        labels <- trimws(as.character(design[[name]][keep]))
        labels[!is.na(labels) & !nzchar(labels)] <- NA_character_
        if (all(is.na(labels))) NULL else labels
    })
    list(group_column = group_column, technical_replicates = isTRUE(technical_replicates),
        labels_only = setdiff(fixed, group_column), values = values[!vapply(values, is.null, logical(1))])
}

#' KIT-327 (3.1, 3.2): the association of each factor with each design column, one statistic family. A column of
#' labels: the square root of R squared of the factor on the column's indicators (`ruvFactorGroupAssociations`, which
#' for the groups is UVR-070's value and for `batch` D6's batch value). A column of numbers: the absolute Pearson
#' correlation. Both are marginal (the groups are not removed first; ledger VAL-770 (1)). A column outside the fixed
#' ones is read as numbers when every value is a finite number and more than half of the samples' values are distinct
#' (VAL-770 (3)). Not computable, with a reason code and no number: `missing_values` (some samples have no value),
#' `one_value`, `too_many_values` (labels with fewer than 2 residual degrees of freedom).
#'
#' The reference of a column other than the groups is the value a factor unrelated to the column stays below 95 times
#' in 100, for a factor that is a random direction: labels by `ruvDesignCorrelationReference(labels, 1)`, numbers
#' exactly, sqrt(qbeta(0.95, 1/2, (n - 2)/2)). The groups have none here (they are read against the calibrated limit
#' only), and under declared technical replicates only the batch keeps its reference (D6's own).
#' @param terms Sample-by-factor matrix.
#' @param group The group of each sample.
#' @param columns The value of `ruvDiagDesignColumns` for the same samples.
#' @param group_values D6's per-factor group values (`factors$group`), which the group row repeats.
#' @return `list(design, design_values)`: a data frame with one row per column (`column`, `kind`, `levels` (the count
#'   of distinct values, never the values), `residual_df`, `within_group`, `status`, `reason_code`, `reference`) and
#'   the factor-by-column matrix (NA for a column that is not computable).
#' @noRd
ruvDiagD6Design <- function(terms, group, columns, group_values) {
    n <- nrow(terms)
    k <- ncol(terms)
    rows <- lapply(names(columns$values), function(name) {
        labels <- columns$values[[name]]
        is_group <- identical(name, columns$group_column)
        numbers <- suppressWarnings(as.numeric(labels))
        levels <- length(unique(labels[!is.na(labels)]))
        as_numbers <- !is_group && !name %in% columns$labels_only && !anyNA(labels) && all(is.finite(numbers)) && levels > n / 2
        residual_df <- if (as_numbers) n - 2L else n - levels
        # the group row repeats D6's own values, whatever its residual degrees of freedom
        reason <- if (is_group) {
            NA_character_
        } else if (anyNA(labels)) {
            "missing_values"
        } else if (levels < 2L) {
            "one_value"
        } else if (!as_numbers && residual_df < 2L) {
            "too_many_values"
        } else {
            NA_character_
        }
        ok <- is.na(reason)
        values <- if (!ok) {
            rep(NA_real_, k)
        } else if (is_group) {
            as.numeric(group_values)
        } else if (as_numbers) {
            vapply(seq_len(k), function(j) abs(stats::cor(terms[, j], numbers)), numeric(1L))
        } else {
            ruvFactorGroupAssociations(terms, labels)
        }
        shown <- ok && !is_group && (!columns$technical_replicates || identical(name, "batch"))
        reference <- if (!shown) {
            NA_real_
        } else if (as_numbers) {
            sqrt(stats::qbeta(0.95, 1 / 2, (n - 2) / 2))
        } else {
            ruvDesignCorrelationReference(labels, 1L, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS, level = 0.95)
        }
        list(row = data.frame(column = name, kind = if (as_numbers) "numbers" else "labels", levels = as.integer(levels),
            residual_df = as.integer(residual_df),
            within_group = ok && !is_group && !as_numbers && all(tapply(group, labels, function(g) length(unique(g))) == 1L),
            status = if (ok) "ok" else "not_computable", reason_code = reason, reference = reference, stringsAsFactors = FALSE),
            values = values)
    })
    design_values <- matrix(unlist(lapply(rows, `[[`, "values")), nrow = k, ncol = length(rows),
        dimnames = list(as.character(seq_len(k)), names(columns$values)))
    list(design = do.call(rbind, lapply(rows, `[[`, "row")), design_values = design_values)
}

#' KIT-327 (3.2): the detection limit of the groups as the step recorded it, copied and never recomputed. `threshold`
#' is NA unless the outcome is `detectable` or `not_detectable`. Without a recorded check the outcome is
#' `not_recorded`; the check's own `no_limit`, `not_computed` and `no_factors` are copied as they are.
#' @param association The recorded check, or NULL.
#' @param setting `list(omic, ruv_design, ruv_k_rule, earlier_approach)`, or NULL.
#' @return `list(threshold, outcome, basis, source, earlier_approach, setting)`.
#' @noRd
ruvDiagD6Limit <- function(association, setting = NULL) {
    one <- function(x, missing) {
        x <- unlist(x, use.names = FALSE)
        if (length(x) == 1L && !is.na(x)) x else missing
    }
    outcome <- one(association[["ruv_group_association_outcome"]], "not_recorded")
    list(threshold = if (outcome %in% c("detectable", "not_detectable")) {
            as.numeric(one(association[["ruv_group_association_threshold"]], NA_real_))
        } else {
            NA_real_
        },
        outcome = as.character(outcome), basis = as.character(one(association[["ruv_group_association_basis"]], NA_character_)),
        source = as.character(one(association[["ruv_group_association_source"]], NA_character_)),
        earlier_approach = isTRUE(setting$earlier_approach),
        setting = list(omic = as.character(one(setting$omic, NA_character_)),
            ruv_design = as.character(one(setting$ruv_design, NA_character_)),
            ruv_k_rule = as.character(one(setting$ruv_k_rule, NA_character_))))
}

# ------------------------------------------------------------------------------------------------------------------
# D8: the controls not used for the estimate, before and after (after a run with a supplied control list).
# ------------------------------------------------------------------------------------------------------------------

#' The F test of the groups for each feature measured in every sample, with further terms in the model.
#' @param values Feature-by-sample matrix without missing values.
#' @param group The group of each sample.
#' @param terms Sample-by-term matrix.
#' @return `list(p, coefficients)`: the p-value per feature and the feature-by-group coefficients of the groups.
#' @noRd
ruvDiagGroupFGiven <- function(values, group, terms) {
    indicators <- ruvDiagIndicators(group)
    bases <- ruvDiagModelBases(cbind(1, terms), indicators)
    rss0 <- ruvDiagResidualSs(values, bases$base)
    rss1 <- ruvDiagResidualSs(values, cbind(bases$base, bases$added))
    df1 <- bases$rank1 - bases$rank0
    df2 <- ncol(values) - bases$rank1
    coefficients <- t(qr.coef(qr(cbind(indicators, terms)), t(values)))[, seq_len(ncol(indicators)), drop = FALSE]
    colnames(coefficients) <- colnames(indicators)
    list(p = stats::pf(((rss0 - rss1) / df1) / (rss1 / df2), df1, df2, lower.tail = FALSE), coefficients = coefficients)
}

#' The factor estimate D8 repeats for lipidomics and metabolomics: the route's kernel (`computeOmicsRuvAssayFactors`)
#' with the same k and replicate sets, as a function of the controls to estimate from and the features to leave out of
#' the matrix altogether (RUV-III reads every feature of the matrix it is given, so the held-out controls are removed
#' from it, not only from the control list).
#' @return A function `(control_ids, excluded_ids)` returning `list(status, reason, W)`.
#' @noRd
ruvDiagD8Kernel <- function(values, replicate_matrix, k, units = NULL, groups = ncol(replicate_matrix), left_out = 0L) {
    function(control_ids, excluded_ids) {
        computeOmicsRuvAssayFactors(values[!rownames(values) %in% excluded_ids, , drop = FALSE], replicate_matrix, k,
            control_ids = control_ids, units = units, groups = groups, left_out = left_out)
    }
}

#' D8. The controls measured in every sample are split in two halves under the seed; the factors are estimated twice
#' with the run's kernel, each time from one half, and the other half is tested with those factors in the model.
#' Pooled over the two halves: the number and share of held-out controls with p < 0.05 for the groups and, per group
#' pair, the median absolute group difference, before (no factors) and after. The level of "before" is D5's (rule L);
#' "after" has none: about 5 % is expected when the removal leaves the held-out controls with no group difference.
#' Computed only at the size it is validated at (VAL-562 item 8).
#' @param values Feature-by-sample matrix the RUV step read, rows named by feature id.
#' @param group The group of each sample.
#' @param control_ids The control list.
#' @param k The number of factors of the run.
#' @param kernel A function `(control_ids, excluded_ids)` returning `list(status, reason, W)`: the run's factor
#'   estimate from the named controls on the matrix without the excluded features.
#' @param technical_replicates Whether the design declares technical replicates.
#' @param seed The seed of the split and of rule L.
#' @return A list with `status` `ok`, `no_list`, `no_factor`, `outside_validated_size` (`reason_code`
#'   `too_few_controls` or `k_above_limit`) or `not_computable`.
#' @noRd
ruvDiagD8 <- function(values, group, control_ids, k, kernel, technical_replicates = FALSE,
    seed = RUV_DIAGNOSTICS_LABEL_SEED, match_ids = control_ids) {
    if (!length(control_ids)) return(list(status = "no_list"))
    group <- as.character(group)
    k <- as.integer(k)
    ids <- sort(unique(rownames(values)[rownames(values) %in% as.character(match_ids) & rowSums(!is.finite(values)) == 0L]))
    usable <- length(ids)
    if (is.na(k) || k < 1L) return(list(status = "no_factor", usable = usable))
    if (usable < RUV_DIAGNOSTICS_D8_CONTROLS || k > RUV_DIAGNOSTICS_D8_MAX_K) {
        return(list(status = "outside_validated_size", usable = usable, k = k,
            reason_code = if (usable < RUV_DIAGNOSTICS_D8_CONTROLS) "too_few_controls" else "k_above_limit"))
    }
    first <- withr::with_seed(seed, sample.int(usable, usable %/% 2L), .rng_kind = RUV_FACTOR_COUNT_RNG[["kind"]],
        .rng_normal_kind = RUV_FACTOR_COUNT_RNG[["normal_kind"]], .rng_sample_kind = RUV_FACTOR_COUNT_RNG[["sample_kind"]])
    halves <- list(ids[sort(first)], ids[-first])
    held_out <- lapply(1:2, function(half) {
        estimated <- kernel(halves[[half]], halves[[3L - half]])
        if (!identical(estimated$status, "ok")) return(list(status = "not_computable", reason = estimated$reason))
        factors <- if (is.null(rownames(estimated$W))) estimated$W else estimated$W[colnames(values), , drop = FALSE]
        c(list(status = "ok"), ruvDiagGroupFGiven(values[halves[[3L - half]], , drop = FALSE], group, factors))
    })
    refused <- vapply(held_out, function(half) !identical(half$status, "ok"), logical(1))
    if (any(refused)) {
        return(list(status = "not_computable", usable = usable, k = k, reason_code = "estimate_refused",
            reason = held_out[[which(refused)[[1L]]]]$reason))
    }
    before <- ruvDiagD5(values[ids, , drop = FALSE], group, ids, technical_replicates = technical_replicates, seed = seed)
    means <- ruvDiagGroupF(values[ids, , drop = FALSE], group)$means
    p_after <- c(held_out[[1L]]$p, held_out[[2L]]$p)
    adjusted <- rbind(held_out[[1L]]$coefficients, held_out[[2L]]$coefficients)
    pairs <- ruvDiagGroupPairs(group)
    pairs$before_median_abs <- vapply(seq_len(nrow(pairs)), function(row) {
        stats::median(abs(means[, pairs$group_b[[row]]] - means[, pairs$group_a[[row]]]))
    }, numeric(1))
    pairs$after_median_abs <- vapply(seq_len(nrow(pairs)), function(row) {
        stats::median(abs(adjusted[, pairs$group_b[[row]]] - adjusted[, pairs$group_a[[row]]]))
    }, numeric(1))
    list(status = "ok", k = k, usable = usable, halves = lengths(halves), seed = as.integer(seed),
        before = before[c("below", "share", "bins", "level")],
        after = list(below = sum(p_after < 0.05), share = mean(p_after < 0.05), bins = ruvDiagUnitBins(p_after),
            expected_share = 0.05),
        pairs = pairs)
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
#' @param recorded_timeout The seconds of a timeout an analysis record holds for this part, or NULL: the replay of the
#'   record keeps that status and computes nothing in its place (ticket section 7).
#' @return A named list of diagnostics, each a list with a `status`.
#' @noRd
computeRuvDiagnostics <- function(values, design, group_column, part = c("cheap", "shuffle"), control_ids = NULL,
    units = NULL, estimate = NULL, requested = FALSE, deadline = ruvDiagnosticsDeadline(), recorded_timeout = NULL,
    match_ids = control_ids) {
    part <- match.arg(part)
    checkmate::assert_matrix(values, mode = "numeric", ncols = nrow(design))
    read <- ruvDiagDesign(design, group_column, units)
    values <- values[, read$keep, drop = FALSE]
    technical <- !is.null(read$units)
    if (identical(part, "cheap")) {
        return(list(
            d1 = ruvDiagD1(read$group, read$batch, read$declaration),
            d2 = ruvDiagD2(values, read$group, read$batch, read$declaration, technical_replicates = technical),
            d5 = ruvDiagD5(values, read$group, control_ids, technical_replicates = technical, match_ids = match_ids)))
    }
    complete <- sum(rowSums(!is.finite(values)) == 0L)
    saved <- is.list(estimate) && identical(as.integer(estimate$features_used), complete) &&
        identical(as.integer(estimate$samples), ncol(values))
    batch_variant <- isTRUE(read$declaration$declared)
    oversize <- !requested && complete * ncol(values)^2 > RUV_DIAGNOSTICS_AUTO_SIZE
    size_status <- list(status = "not_computed_size", features_complete = complete, samples = ncol(values))
    if (oversize && !saved) return(list(d3 = size_status, d3_batch = if (batch_variant) size_status, d4 = size_status))
    if (!is.null(recorded_timeout)) {
        status <- list(status = "timed_out", seconds = as.numeric(recorded_timeout))
        return(list(d3 = status, d3_batch = if (batch_variant) status, d4 = status))
    }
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

# ------------------------------------------------------------------------------------------------------------------
# The product of one request (a stage and a part, every assay), numbers only, and what the analysis record keeps.
# ------------------------------------------------------------------------------------------------------------------

#' D3's shuffled-data value of the noise term for `k` factors from a saved estimate alone (no shuffle is repeated):
#' sqrt((1 - mean shuffled share of the first k patterns) nu0 / (nu0 - k)).
#' @noRd
ruvDiagShuffledNoise <- function(estimate, k, nu0) {
    shares <- if (is.list(estimate)) estimate$null_shares
    if (!is.matrix(shares) || k < 1L || ncol(shares) < k || nu0 - k < 1L) return(NA_real_)
    sqrt((1 - mean(rowSums(shares[, seq_len(k), drop = FALSE]))) * nu0 / (nu0 - k))
}

#' The diagnostics that exist only after a run, for one assay: D6 and D7 with the cheap part, D8 with the shuffle
#' part. D6 is computed under declared technical replicates as without them (ticket 3.5).
#'
#' KIT-314's batch designs (`run$batch_in_model`) test with the declared batch in the model as a fixed term. D7 then
#' describes the model the test fitted: the batch's columns, with the factors where the design estimated any. Its value
#' names that (`batch_in_model`, and `k`, the number of factors among the terms) and holds per pair the batch's overlap
#' on all samples (`pairs$layout`, D1's number: the reference of a batch term is exact from the layout). It holds no
#' random-factor reference and no shuffled-data noise value, which describe factors alone. D6 reads the estimated
#' factors alone, so the batch alone in the model gives it no factor.
#' @param part `cheap` or `shuffle`.
#' @param run What the run left for the assay: `legacy` (the option tests corrected values), `terms` (the factors in
#'   the model, samples in rows, or NULL), `test_values` (the matrix the test uses), `all_features` (the factors are
#'   the leading patterns of all features), `estimate` (the run's saved estimate), `supplied` (the option used the
#'   control list), `k`, `ruv_values` (the matrix the RUV step read), `kernel` (see `ruvDiagD8`),
#'   `association_factors` (the per-factor values the step recorded for UVR-070, or NULL), `first_pass_check`
#'   (whether the step ran KIT-313's joint check) and `batch_in_model` (the run declared the batch as a model term);
#'   KIT-327: `association` (the whole check the step recorded, or NULL) and `setting` (see `ruvDiagD6`).
#' @param design,group_column,control_ids,units As `computeRuvDiagnostics`.
#' @param sample_column,technical_column KIT-327: the names of the design's sample and technical-replicate columns.
#' @return `list(d6, d7)` or `list(d8)`.
#' @noRd
computeRuvDiagnosticsOfRun <- function(part, run, design, group_column, control_ids = NULL, units = NULL,
    match_ids = control_ids, sample_column = NULL, technical_column = NULL) {
    read <- ruvDiagDesign(design, group_column, units)
    technical <- !is.null(read$units)
    # KIT-327: D6 with the factors against every design column and the recorded limit
    d6 <- function(terms) {
        ruvDiagD6(terms, read$group, read$batch, read$declaration, recorded = run$association_factors,
            first_pass_check = run$first_pass_check,
            columns = ruvDiagDesignColumns(design, group_column, read$keep, sample_column, technical_column,
                colnames(run$terms), technical_replicates = technical),
            # exact names: `run$association` would also match `association_factors`
            association = run[["association"]], setting = run[["setting"]])
    }
    if (isTRUE(run$legacy)) {
        legacy <- list(status = "legacy_option")
        if (!identical(part, "cheap")) return(list(d8 = legacy))
        # KIT-327 (F-04): a legacy run that kept its factors (DIA with limpa in correction mode) has D6; D7 stays as it is
        if (is.null(run$terms)) return(list(d6 = legacy, d7 = legacy))
        return(list(d6 = d6(as.matrix(run$terms)[read$keep, , drop = FALSE]), d7 = legacy))
    }
    if (identical(part, "cheap")) {
        terms <- if (!is.null(run$terms)) as.matrix(run$terms)[read$keep, , drop = FALSE]
        batch <- isTRUE(run$batch_in_model) && isTRUE(read$declaration$declared)
        shuffled <- if (isTRUE(run$all_features) && !is.null(terms) && !batch) {
            ruvDiagShuffledNoise(run$estimate, ncol(terms), sum(read$keep) - length(unique(read$group)))
        } else {
            NA_real_
        }
        d7 <- ruvDiagD7(run$test_values[, read$keep, drop = FALSE], read$group,
            if (batch) cbind(terms, ruvDiagIndicators(read$batch)) else terms,
            technical_replicates = technical, noise_shuffled = shuffled, random_reference = !batch)
        if (batch) {
            d7$batch_in_model <- TRUE
            d7$k <- if (is.null(terms)) 0L else ncol(terms)
            if (identical(d7$status, "ok")) d7$pairs$layout <- ruvDiagPairOverlap(read$group, ruvDiagIndicators(read$batch))
        }
        return(list(d6 = d6(terms), d7 = d7))
    }
    if (!isTRUE(run$supplied)) return(list(d8 = list(status = "not_supplied_controls")))
    list(d8 = ruvDiagD8(run$ruv_values[, read$keep, drop = FALSE], read$group, control_ids, run$k, run$kernel,
        technical_replicates = technical, match_ids = match_ids))
}

#' KIT-327 (3.5): D6 of a run for the figure of the factors against the design, from the factors, the design rows and
#' the recorded check only (no matrix, no kernel). The same call as the after stage's (`computeRuvDiagnosticsOfRun`):
#' the rows of the design are those of the factors' samples, in the factors' order, and the technical-replicate units
#' are read from them as `ruvDiagnosticsObjectInputs` reads them.
#' @param W The run's factors, rows named by sample, or NULL.
#' @param design The design table.
#' @param group_column,sample_column,technical_column The design's slots.
#' @param association The recorded check, or NULL. @param setting See `ruvDiagD6`.
#' @param association_factors The per-factor values the step recorded, or NULL.
#' @param first_pass_check Whether the step ran KIT-313's joint check.
#' @return D6's value (status `no_terms` without a factor).
#' @noRd
ruvFactorsDesignValue <- function(W, design, group_column, sample_column, technical_column = NA_character_, association = NULL,
    setting = NULL, association_factors = NULL, first_pass_check = FALSE) {
    if (is.null(W) || NCOL(W) == 0L) return(list(status = "no_terms"))
    W <- as.matrix(W)
    design <- as.data.frame(design)
    # the factors' samples in the factors' own order, as the after stage reads them (the matrix's columns)
    W <- W[rownames(W) %in% as.character(design[[sample_column]]), , drop = FALSE]
    # VAL-1257: the ordinary samples; values the step recorded over every sample are then computed again.
    if (length(omicsExcludedRuns(design, sample_column))) {
        W <- omicsOrdinaryFactors(W, design, sample_column)
        association_factors <- NULL
    }
    rows <- design[match(rownames(W), as.character(design[[sample_column]])), , drop = FALSE]
    technical <- resolveProtTechnicalReplicateBlock(rows, group_column, technical_column, check = FALSE)
    read <- ruvDiagDesign(rows, group_column, if (isTRUE(technical$technical)) technical$block)
    ruvDiagD6(W[read$keep, , drop = FALSE], read$group, read$batch, read$declaration, recorded = association_factors,
        first_pass_check = first_pass_check,
        columns = ruvDiagDesignColumns(rows, group_column, read$keep, sample_column, technical_column, colnames(W),
            technical_replicates = !is.null(read$units)),
        association = association, setting = setting)
}

#' KIT-327 (3.5): the file name of the figure of the factors against the design (`ruv_factors_design.png`; with an assay,
#' `<safe assay name>_ruv_factors_design.png`, the safe name of the per-assay figure writers).
#' @param assay An assay name, or NULL.
#' @noRd
ruvFactorsDesignFileName <- function(assay = NULL) {
    if (is.null(assay)) return("ruv_factors_design.png")
    paste0(gsub("[^A-Za-z0-9]", "_", tolower(as.character(assay))), "_ruv_factors_design.png")
}

#' KIT-327 (3.5): write the figure of the factors against the design from D6's value: one PNG at the figure's own size
#' (`ruvFactorsDesignSize`). A value that is not `ok` (no factor, factors not kept, one group) writes nothing and
#' removes a file of that name, so no figure of an earlier run stays beside this run's.
#' @param d6 D6's value. @param texts The texts table. @param path The file.
#' @return `path`, or NULL when nothing was written.
#' @noRd
writeRuvFactorsDesignFigure <- function(d6, texts, path) {
    if (!identical(d6$status, "ok")) {
        unlink(path.expand(path), expand = FALSE)
        return(NULL)
    }
    size <- ruvFactorsDesignSize(d6)
    saveFigureFile(path, plotRuvFactorsDesign(d6, texts), width = size$width, height = size$height, dpi = size$dpi, limitsize = FALSE)
    if (!file.exists(path)) checkWorkflowFigureFiles(path, "a figure was drawn but its file was not written")
    path
}

#' KIT-327 (3.5): lipidomics and metabolomics, D6 of each assay of a RUV-corrected state for the figure: the factors and
#' the recorded check of `args$ruv_factors`, the state's design rows and the declared design's ids, as
#' `omicsRuvDiagnosticsRunInputs` reads them. A state of an option that keeps no factors (no declaration) has none.
#' @param object The RUV-corrected state's object. @param omic_type The omic.
#' @return A list of D6 values named by assay; empty without a declaration.
#' @noRd
omicsRuvFactorsDesignValues <- function(object, omic_type) {
    declaration <- object@args$ruvFactorsDeclaration
    if (is.null(declaration)) return(list())
    lapply(stats::setNames(nm = names(object@args$ruv_factors)), function(name) {
        record <- object@args$ruv_factors[[name]]
        ruvFactorsDesignValue(if (is.matrix(record$W)) record$W, object@design_matrix, object@group_id, object@sample_id,
            object@technical_replicate_id, association = record[["ruv_group_association"]],
            setting = list(omic = omic_type, ruv_design = declaration$ruv_design, ruv_k_rule = declaration$ruv_k_rule,
                earlier_approach = FALSE),
            association_factors = unlist(record[["ruv_group_association"]][["ruv_group_association_factors"]]),
            first_pass_check = !is.null(record[["ruv_first_pass"]]))
    })
}

#' KIT-327 (3.5): lipidomics and metabolomics, the per-assay figure files of the RUV-corrected stage, written with that
#' stage's QC images (in process and on the worker, which both draw the stage through the binding's `qc_plots`). Any
#' other stage writes nothing. A failure costs the figure only, as a stage image's does.
#' @param object The stage's state object. @param qc_dir The QC folder (the worker's staging folder).
#' @param stage The stage drawn. @param omic_type The omic.
#' @return The files written, invisibly.
#' @noRd
writeOmicsRuvFactorsDesignFigures <- function(object, qc_dir, stage, omic_type) {
    if (!identical(stage, "ruv_corrected") || is.null(qc_dir)) return(invisible(character()))
    texts <- omicNormRuvRunTable(omic_type)$texts
    written <- tryCatch({
        values <- omicsRuvFactorsDesignValues(object, omic_type)
        unlist(lapply(names(values), function(name) {
            writeRuvFactorsDesignFigure(values[[name]], texts, file.path(qc_dir, ruvFactorsDesignFileName(name)))
        }))
    }, error = function(e) {
        logger::log_warn(paste("The figure of the RUV factors against the design could not be drawn:", conditionMessage(e)))
        character()
    })
    invisible(as.character(written))
}

#' What the diagnostics read from a route's state object, before any normalisation: per assay the matrix, the rows of
#' the design for its columns and the biological units under declared technical replicates; the group slot; and the
#' diagnostic scale of the omic (ticket 3.2). A sample without any value in an assay is left out of that assay, as the
#' run leaves it out.
#' @param object The state's S4 object (proteomics, transcriptomics, lipidomics or metabolomics).
#' @param offset The panel's log2 offset (lipidomics and metabolomics).
#' @return `list(scale, group_column, assays, sample_column, technical_replicate_column)`; each assay is
#'   `list(values, design, units, offset)`.
#' @noRd
ruvDiagnosticsObjectInputs <- function(object, offset = 0) {
    design <- as.data.frame(object@design_matrix)
    samples <- as.character(design[[object@sample_id]])
    # KIT-327: the names of the sample and technical-replicate columns, which D6's design columns leave out or place
    columns <- list(sample_column = object@sample_id, technical_replicate_column = object@technical_replicate_id)
    entry <- function(values) {
        # VAL-1257: the diagnostics of unwanted variation read the ordinary samples.
        values <- values[, omicsOrdinarySamples(colnames(values), design, object@sample_id), drop = FALSE]
        values <- values[, colSums(is.finite(values)) > 0L, drop = FALSE]
        assay_design <- design[match(colnames(values), samples), , drop = FALSE]
        technical <- resolveProtTechnicalReplicateBlock(assay_design, object@group_id, object@technical_replicate_id, check = FALSE)
        list(values = values, design = assay_design, units = if (isTRUE(technical$technical)) technical$block, offset = offset)
    }
    if (inherits(object, "TranscriptomicsAssayData")) {
        counts <- trxAssayInputs(object)
        values <- trxTmmLogCpm(counts$counts, counts$group)$log_cpm_tmm
        return(c(list(scale = "tmm_log_cpm", group_column = object@group_id, assays = list(genes = entry(values))), columns))
    }
    if (inherits(object, c("LipidomicsAssayData", "MetaboliteAssayData"))) {
        slots <- omicsRuvAssaySlots(object)
        tables <- methods::slot(object, slots$data)
        assays <- lapply(stats::setNames(nm = names(tables)), function(name) {
            entry(omicsRuvAssayValues(tables[[name]], methods::slot(object, slots$id), samples, name))
        })
        return(c(list(scale = "raw_log2_median", group_column = object@group_id, assays = assays), columns))
    }
    table <- as.data.frame(object@protein_quant_table)
    present <- samples[samples %in% names(table)]
    values <- as.matrix(table[, present, drop = FALSE])
    storage.mode(values) <- "double"
    dimnames(values) <- list(as.character(table[[object@protein_id_column]]), present)
    c(list(scale = "log2_median", group_column = object@group_id, assays = list(proteins = entry(values))), columns)
}

#' The product of one diagnostics request: for every assay the diagnostics of one stage and part, with what they were
#' computed from. Before a run the values are put on the diagnostic scale; after a run they are the matrix that
#' entered the RUV step, as it is (ticket 3.2).
#' @param stage `before` or `after`.
#' @param part `cheap` (before: D1, D2, D5; after: D2, D5, D6, D7) or `shuffle` (D3, D4; after also D8).
#' @param inputs `list(scale, group_column, assays)`: the diagnostic scale of the before stage, the design's group slot
#'   and, per assay by name, `values` (feature-by-sample matrix, rows named by feature id), `design` (one row per
#'   column of `values`, in its order), `units` (the biological unit of each sample under declared technical
#'   replicates, or NULL), `offset` (the log2 offset of `raw_log2_median`), `estimate` (a saved estimate for `values`,
#'   or NULL) and, after a run, `run` (see `computeRuvDiagnosticsOfRun`; NULL when the run made no RUV step).
#' @param control_ids The design's control list, or NULL.
#' @param requested Whether the analyst asked for the shuffle part.
#' @param state The identity of the state the values were read from.
#' @param deadline Seconds after which an automatic shuffle request stops.
#' @param recorded_timeout See `computeRuvDiagnostics`.
#' @param match_ids The control rows to match (KIT-322, `ruvDiagD5`), or NULL for the control list itself.
#' @return A list: `schema`, `stage`, `part`, `requested`, `state`, the design-derived inputs, `scale`, `control_list`
#'   (count and sha256 only), `seeds`, `rng_kind`, `package_version` and `assays`.
#' @noRd
buildRuvDiagnosticsProduct <- function(stage = c("before", "after"), part = c("cheap", "shuffle"), inputs,
    control_ids = NULL, requested = FALSE, state = NA_character_, deadline = ruvDiagnosticsDeadline(),
    recorded_timeout = NULL, match_ids = NULL) {
    stage <- match.arg(stage)
    part <- match.arg(part)
    checkmate::assert_list(inputs$assays, min.len = 1L, names = "unique")
    checkmate::assert_choice(inputs$scale, c("log2_median", "raw_log2_median", "tmm_log_cpm"))
    before <- identical(stage, "before")
    control_ids <- if (length(control_ids)) as.character(control_ids)
    match_ids <- if (is.null(match_ids)) control_ids else as.character(match_ids)
    computed <- lapply(inputs$assays, function(assay) {
        values <- if (before) ruvDiagnosticScale(assay$values, inputs$scale, assay$offset %||% 0)$values else assay$values
        values[!is.finite(values)] <- NA_real_
        diagnostics <- computeRuvDiagnostics(values, assay$design, inputs$group_column, part, control_ids = control_ids,
            units = assay$units, estimate = assay$estimate, requested = requested, deadline = deadline,
            recorded_timeout = recorded_timeout, match_ids = match_ids)
        if (before) return(diagnostics)
        diagnostics$d1 <- NULL
        # a state no RUV step made (the run skipped it): the values after the run, and nothing of a run
        if (is.null(assay$run)) return(diagnostics)
        c(diagnostics, computeRuvDiagnosticsOfRun(part, assay$run, assay$design, inputs$group_column, control_ids, assay$units,
            match_ids = match_ids, sample_column = inputs$sample_column, technical_column = inputs$technical_replicate_column))
    })
    first <- inputs$assays[[1L]]
    list(schema = RUV_DIAGNOSTICS_SCHEMA, stage = stage, part = part, requested = isTRUE(requested), state = state,
        group_column = inputs$group_column, batch_column = if ("batch" %in% names(first$design)) "batch" else NA_character_,
        technical_replicates = !is.null(first$units),
        scale = list(name = if (before) inputs$scale else "as_normalised", version = RUV_DIAGNOSTICS_SCALE_VERSION,
            offset = if (before && identical(inputs$scale, "raw_log2_median")) as.numeric(first$offset %||% 0) else NA_real_),
        control_list = if (length(control_ids)) {
            list(listed = length(trxCanonicalControlIds(control_ids)), sha256 = trxControlListSha256(control_ids))
        },
        seeds = list(row_shuffles = RUV_FACTOR_COUNT_SEED, random_factor_sets = RUV_DIAGNOSTICS_REFERENCE_SEED,
            label_arrangements = RUV_DIAGNOSTICS_LABEL_SEED),
        rng_kind = unname(RUV_FACTOR_COUNT_RNG[["kind"]]),
        package_version = as.character(utils::packageVersion("MultiScholaR")), assays = computed)
}

#' A value of the product as plain lists and vectors: a data frame as its columns, a matrix as its rows, a named
#' vector as a named list (JSON keeps no names of a vector; the state head takes no objects).
#' @noRd
ruvDiagPlain <- function(x) {
    if (is.data.frame(x)) return(lapply(as.list(x), ruvDiagPlain))
    if (is.matrix(x)) {
        return(list(rows = rownames(x), columns = colnames(x), values = lapply(seq_len(nrow(x)), function(i) unname(x[i, ]))))
    }
    if (is.list(x)) return(lapply(x, ruvDiagPlain))
    if (is.factor(x)) return(as.character(x))
    if (is.atomic(x) && !is.null(names(x))) return(as.list(x))
    x
}

#' What the analysis record keeps of a product (ticket section 7): every value and status, as plain lists. The
#' sample-level plot values (D4's and D6's samples, scores and labels) and the estimate's shuffle-by-pattern matrix
#' stay in the product.
#' @param product The value of `buildRuvDiagnosticsProduct`.
#' @return A list of plain lists and vectors.
#' @noRd
ruvDiagnosticsRecordSection <- function(product) {
    product$assays <- lapply(product$assays, function(assay) {
        for (name in c("d3", "d3_batch")) if (is.list(assay[[name]])) assay[[name]]$estimate <- NULL
        for (name in c("d4", "d6")) if (is.list(assay[[name]])) assay[[name]][c("samples", "scores", "group", "labels")] <- NULL
        assay
    })
    ruvDiagPlain(product)
}

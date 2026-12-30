# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-063: the standard results of a trained integration model (MOFA2), read from the model's saved product
# (`integrationModelProduct`, KIT-062) and the imported inputs state; nothing here trains or changes the model. The
# results are pure reads of the stored model, so they are no declared operation; saving them to the project goes
# through the owner's action-output publication (`publishWorkflowActionOutputs`, the journal the omics' publications
# use), drawn in a short folder and every file checked (`withWorkflowShortStaging`, `checkWorkflowFigureFiles`;
# KIT-052). Every choice (how many features, which factors, the statistic, figure size and format) is a declared
# parameter with its default and the decision behind it in one table, `integrationResultsParameterSpec()`. Enrichment on the weights is KIT-141, the record and report KIT-142 (a saved
# publication is kept with its model for the record, `integrationRecordResultsPublication`).

#' The label of the results' publication on the owner's action-output journal.
#' @noRd
INTEGRATION_RESULTS_LABEL <- "integration-results"

#' The Results tab's parameters with their defaults, each with the decision that settled it (`settled_by`; KIT-240:
#' every default kept by the owner's decision VAL-221 of 2026-11-25, the values unchanged), in the form of
#' `integrationMofaParameterSpec()`.
#' @return Named list by parameter: `default`, `choices` (NULL for a number or a free value), `settled_by`.
#' @noRd
integrationResultsParameterSpec <- function() {
    kept <- "Decided 2026-11-25 (default kept)"
    list(
        # Which factors the figures and tables show: "all", or factor names (Factor1, ...).
        factors_shown = list(default = "all", choices = NULL, type = "factors", settled_by = kept),
        # How many features per factor and data set are listed and drawn (the starter workbook's plot_weights: 10).
        top_features = list(default = 10L, choices = NULL, type = "whole", settled_by = kept),
        # The weights' plot: scaled by the largest absolute weight of the factor in the data set (MOFA2's
        # plot_weights(scale = TRUE)), or as estimated.
        weight_scale = list(default = "scaled", choices = c("scaled", "raw"), settled_by = kept),
        # The design column the factors are related to (the integration design holds the group only).
        design_covariate = list(default = "group", choices = "group", settled_by = kept),
        # The factor-design statistic: one-way analysis of variance of each factor on the group, R^2 as the effect;
        # KIT-151 (plan item E): or the Kruskal-Wallis rank test. One effect size under every test (VAL-849, VAL-910).
        # KIT-349 (VAL-852, S3): the default is the share of the factor's variance between the groups with an exact
        # permutation p (complete enumeration where feasible, else a declared number of permutations); the analysis of
        # variance and the Kruskal-Wallis test stay selectable.
        association_test = list(default = "permutation", choices = c("permutation", "anova", "kruskal_wallis"),
            settled_by = "Added in this version: R-squared with a permutation p replaces the analysis of variance p"),
        # The p-values' adjustment across the factors tested.
        p_adjust_method = list(default = "BH", choices = c("BH", "holm", "bonferroni", "none"), settled_by = kept),
        figure_format = list(default = "png", choices = c("png", "pdf"), settled_by = kept),
        figure_width = list(default = 8, choices = NULL, type = "number", settled_by = kept),
        figure_height = list(default = 6, choices = NULL, type = "number", settled_by = kept),
        figure_dpi = list(default = 300L, choices = NULL, type = "whole", settled_by = kept),
        # KIT-152 (audit SCI-17; ledger row "integration: the values the top-feature scatter and heatmap show"): the
        # values handed to the model (the aligned table: runs averaged, the model's features, any per-feature scaling;
        # before MOFA2 centres and scales the data sets), the only choice.
        feature_values = list(default = "model_input", choices = "model_input", settled_by = kept),
        # KIT-152 (SCI-17): the heatmap's colours, display only: each feature centred on its mean, or also scaled to
        # standard deviation 1.
        heatmap_scaling = list(default = "centre", choices = c("centre", "centre_scale"), settled_by = kept),
        # KIT-152 (INT-9, audit SCI-15; ledger row "integration: UMAP and t-SNE maps of the factors"): the maps are off
        # unless chosen; uwot's default number of neighbours; a perplexity valid from 17 biological samples; one seed.
        umap = list(default = FALSE, choices = NULL, type = "flag", settled_by = kept),
        umap_n_neighbors = list(default = 15L, choices = NULL, type = "whole", settled_by = kept),
        tsne = list(default = FALSE, choices = NULL, type = "flag", settled_by = kept),
        tsne_perplexity = list(default = 5, choices = NULL, type = "number", settled_by = kept),
        map_seed = list(default = 20261119L, choices = NULL, type = "whole", settled_by = kept))
}

#' The Results parameter table (one row per parameter), for the ticket, the ledger and the hand-off.
#' @return `data.frame(parameter, default, choices, settled_by)`.
#' @noRd
integrationResultsParameterTable <- function() {
    spec <- integrationResultsParameterSpec()
    data.frame(parameter = names(spec),
        default = vapply(spec, function(entry) paste(format(entry$default), collapse = ", "), character(1)),
        choices = vapply(spec, function(entry) if (is.null(entry$choices)) "" else paste(entry$choices, collapse = ", "),
            character(1)),
        settled_by = vapply(spec, function(entry) entry$settled_by, character(1)),
        stringsAsFactors = FALSE, row.names = NULL)
}

#' Resolve the Results parameters (absent ones take the table's default) and check them. Refused in plain words
#' (`integration_parameters_invalid`): a value outside its choices, an unknown factor, a number that is not positive.
#' @param parameters The caller's parameters (named list).
#' @param factors The model's factor names.
#' @return The parameters, named in the table's order.
#' @noRd
integrationResolveResultsParameters <- function(parameters = list(), factors) {
    spec <- integrationResultsParameterSpec()
    invalid <- function(message) integrationRefuse(message, "integration_parameters_invalid")
    out <- list()
    for (name in names(spec)) {
        value <- parameters[[name, exact = TRUE]]
        out[name] <- list(if (is.null(value)) spec[[name]]$default else value)
        choices <- spec[[name]]$choices
        if (!is.null(choices) && !(is.character(out[[name]]) && length(out[[name]]) == 1L && isTRUE(out[[name]] %in% choices))) {
            invalid(sprintf("%s must be one of %s", name, paste(choices, collapse = ", ")))
        }
    }
    shown <- out$factors_shown
    if (!is.character(shown) || !length(shown) || anyNA(shown) ||
        !(identical(shown, "all") || all(shown %in% factors))) {
        invalid(sprintf("factors_shown must be all or factor names of the model (%s)", paste(factors, collapse = ", ")))
    }
    out$factors_shown <- if (identical(shown, "all")) factors else factors[factors %in% shown]
    positive <- function(name, whole) {
        value <- out[[name]]
        if (!(is.numeric(value) && length(value) == 1L && !is.na(value) && value > 0 && (!whole || value == round(value)))) {
            invalid(sprintf("%s must be a positive %s", name, if (whole) "whole number" else "number"))
        }
        if (whole) as.integer(value) else as.numeric(value)
    }
    out$top_features <- positive("top_features", TRUE)
    out$figure_width <- positive("figure_width", FALSE)
    out$figure_height <- positive("figure_height", FALSE)
    out$figure_dpi <- positive("figure_dpi", TRUE)
    # KIT-152: the maps' switches and settings (their validity for the number of samples is checked when a map is drawn).
    for (name in c("umap", "tsne")) {
        if (!(is.logical(out[[name]]) && length(out[[name]]) == 1L && !is.na(out[[name]]))) {
            invalid(sprintf("%s must be TRUE or FALSE", name))
        }
    }
    out$umap_n_neighbors <- positive("umap_n_neighbors", TRUE)
    out$tsne_perplexity <- positive("tsne_perplexity", FALSE)
    out$map_seed <- positive("map_seed", TRUE)
    out
}

#' Which data sets were corrected for unwanted variation with the groups as replicate sets (KIT-060 D10): a corrected
#' matrix whose correction names no technical-replicate structure (`replicate_structure` or
#' `ruv_replicate_structure`), except data sets the correction lists as not corrected. An unrecorded structure on a
#' corrected matrix counts as the groups (the cautious reading). KIT-153: the matrix the model used decides; with
#' `input_matrix = uncorrected` no data set was corrected, with `ruv_corrected` each data set the omic corrected was; a
#' model recorded before KIT-153 (no `input_matrix`) is read by its manifest's role, as before.
#' @param object The imported inputs state (`inputs` hydrated).
#' @param views The model's data sets.
#' @param input_matrix The model's `input_matrix`, or NULL for a model recorded before KIT-153.
#' @return Named logical by data set.
#' @noRd
integrationGroupCorrectedViews <- function(object, views, input_matrix = NULL) {
    out <- stats::setNames(rep(FALSE, length(views)), views)
    if (identical(input_matrix, "uncorrected")) return(out)
    for (entry in object@inputs) {
        manifest <- entry$manifest
        mine <- intersect(entry$views, views)
        used_corrected <- if (is.null(input_matrix)) identical(manifest$matrix_role, "corrected") else
            identical(input_matrix, "ruv_corrected")
        if (!length(mine) || !used_corrected || !is.list(manifest$correction)) next
        correction <- manifest$correction
        structure <- c(integrationGuiScalar(correction$replicate_structure), integrationGuiScalar(correction$ruv_replicate_structure))
        if (any(structure %in% "technical_replicates")) next
        out[mine] <- TRUE
        if (is.list(correction$views)) {
            for (view in correction$views) {
                applied <- as.logical(integrationGuiScalar(view$applied))
                assay <- as.character(integrationGuiScalar(view$assay))
                named <- mine[mine == assay | mine == paste(entry$omic, assay, sep = "_")]
                if (length(named) && identical(applied, FALSE)) out[named] <- FALSE
            }
        }
    }
    out
}

#' R-squared (between-group over total sum of squares) of values on groups, as a fraction; NA when the values do not vary.
#' @noRd
integrationGroupR2 <- function(y, group) {
    total <- sum((y - mean(y))^2)
    if (!is.finite(total) || total <= 0) return(NA_real_)
    between <- sum(tapply(y, group, function(v) length(v) * (mean(v) - mean(y))^2))
    between / total
}

#' R-squared adjusted for the numbers of samples and groups, 1 - (1 - R^2)(n - 1)/(n - k), in percent (Kelley's
#' epsilon-squared, as the ANOVA literature names it; VAL-849, VAL-910): without a group difference R-squared averages (k - 1)/(n - 1), so it is too high in
#' a small study. It is not cut at zero: a negative value says the groups explain less than chance would.
#' @param r2 R-squared as a fraction.
#' @noRd
integrationAdjustedR2Percent <- function(r2, n, k) 100 * (1 - (1 - r2) * (n - 1) / (n - k))

#' The largest value the Kruskal-Wallis rank-based share H / (n - 1) can take for groups of the given sizes, in percent:
#' that of the completely separated arrangement (the groups' ranks in blocks), the best order of the groups (all orders
#' tried up to seven groups, else the sizes as given). For two groups it is 3 n1 n2 / (n^2 - 1).
#' @param sizes The group sizes.
#' @noRd
integrationRankShareMax <- function(sizes) {
    sizes <- as.numeric(sizes)
    n <- sum(sizes)
    share <- function(order) {
        ends <- cumsum(sizes[order])
        mid <- (ends - sizes[order] + 1 + ends) / 2
        100 * sum(sizes[order] * (mid - (n + 1) / 2)^2) / (n * (n^2 - 1) / 12)
    }
    if (length(sizes) > 7L) return(share(seq_along(sizes)))
    orders <- if (length(sizes) == 1L) list(1L) else {
        rows <- function(v) if (length(v) == 1L) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(rows(v[-i]), function(r) c(v[[i]], r))))
        rows(seq_along(sizes))
    }
    max(vapply(orders, share, numeric(1)))
}

#' The relation of each factor to the design's groups (KIT-063; ledger row "integration: factors against the design"):
#' per factor, over the biological samples with a group, a one-way analysis of variance of the factor's values on the
#' group; the share of the factor's variance between the groups (R^2 = between-group over total sum of squares, in
#' percent) is the effect size, the F test's p-value is reported raw and adjusted across every factor of the model
#' (KIT-151, INT-20: the family is the model's factors, whichever are shown; `adjusted_over` says how many). Without a
#' test (`tested = FALSE`, D10) the p-values are NA; with fewer than two groups or no residual degree of freedom
#' nothing is computed. KIT-151 (plan item E): `test = "kruskal_wallis"` uses the Kruskal-Wallis rank test instead
#' (`stats::kruskal.test`, its chi-squared approximation with the tie correction), its H and degrees of freedom. The
#' effect size is the same under every test (VAL-849, VAL-910; owner 2026-12-14): R-squared on the factor's values, with
#' R-squared adjusted for the numbers of samples and groups, 1 - (1 - R^2)(n - 1)/(n - k), beside it. Under Kruskal-Wallis
#' H / (n - 1) (in percent; `epsilon_squared_percent`, the test's rank-based share: R-squared computed on the ranks) is kept as
#' that test's own value, with the largest value it can take for the design (`rank_share_max_percent`); it is not
#' compared with 50 percent. The claim limit applies alike.
#' @param values `data.frame(biological_sample, group, <factor columns>)`.
#' @param factors Every factor of the model: all are tested and the p-values adjusted over them.
#' @param tested Whether p-values are given (FALSE under D10's claim limit).
#' @param adjust The `p.adjust` method.
#' @param shown The factors whose rows are returned (default every factor), in the order of `factors`.
#' @param test `permutation` (KIT-349, VAL-852: R-squared as the effect size, the p-value from the permutations; adds
#'   `permutations`, `p_floor` and `p_exact`), `anova` or `kruskal_wallis`.
#' @return `data.frame(factor, samples, groups, test, r2_percent, r2_adjusted_percent, f_statistic, df_group, df_residual,
#'   epsilon_squared_percent, rank_share_max_percent, h_statistic, p_value, p_adjusted, adjusted_over, status)`; the
#'   ANOVA's columns are NA under Kruskal-Wallis and its columns (the last two named) NA under the other tests; `status` is `tested`, `not_tested` (D10) or `cannot_test`.
#' @noRd
integrationFactorAssociation <- function(values, factors, tested = TRUE, adjust = "BH", shown = factors, test = "permutation") {
    permutation <- list()
    rows <- lapply(factors, function(name) {
        y <- values[[name]]
        group <- as.character(values$group)
        keep <- !is.na(y) & !is.na(group) & nzchar(group)
        y <- y[keep]
        group <- factor(group[keep])
        k <- nlevels(group)
        n <- length(y)
        if (k < 2L || n - k < 1L) {
            return(data.frame(factor = name, samples = n, groups = k, r2_percent = NA_real_, r2_adjusted_percent = NA_real_,
                f_statistic = NA_real_, df_group = NA_integer_, df_residual = NA_integer_, epsilon_squared_percent = NA_real_,
                rank_share_max_percent = NA_real_, h_statistic = NA_real_, p_value = NA_real_, status = "cannot_test",
                stringsAsFactors = FALSE))
        }
        # KIT-349 (S3): R-squared with the exact (or declared-number) permutation p, its number of arrangements and floor.
        if (identical(test, "permutation")) {
            perm <- integrationGroupPermutation(y, group)
            permutation[[name]] <<- perm
            return(data.frame(factor = name, samples = n, groups = k, r2_percent = 100 * perm$r2,
                r2_adjusted_percent = integrationAdjustedR2Percent(perm$r2, n, k), f_statistic = NA_real_,
                df_group = NA_integer_, df_residual = NA_integer_, epsilon_squared_percent = NA_real_,
                rank_share_max_percent = NA_real_, h_statistic = NA_real_, p_value = if (isTRUE(tested)) perm$p else NA_real_,
                status = if (isTRUE(tested)) "tested" else "not_tested", stringsAsFactors = FALSE))
        }
        if (identical(test, "kruskal_wallis")) {
            kw <- stats::kruskal.test(y, group)
            h <- unname(kw$statistic)
            # VAL-849 / VAL-910: the same R-squared on the values as under every test, beside the test's own rank-based share.
            r2 <- integrationGroupR2(y, group)
            return(data.frame(factor = name, samples = n, groups = k, r2_percent = 100 * r2,
                r2_adjusted_percent = integrationAdjustedR2Percent(r2, n, k), f_statistic = NA_real_,
                df_group = as.integer(kw$parameter), df_residual = NA_integer_, epsilon_squared_percent = 100 * h / (n - 1),
                rank_share_max_percent = integrationRankShareMax(table(group)), h_statistic = h, p_value = if (isTRUE(tested)) kw$p.value else NA_real_,
                status = if (isTRUE(tested)) "tested" else "not_tested", stringsAsFactors = FALSE))
        }
        table <- stats::anova(stats::lm(y ~ group))
        between <- table[["Sum Sq"]][[1L]]
        within <- table[["Sum Sq"]][[2L]]
        data.frame(factor = name, samples = n, groups = k, r2_percent = 100 * between / (between + within),
            r2_adjusted_percent = integrationAdjustedR2Percent(between / (between + within), n, k), f_statistic = table[["F value"]][[1L]], df_group = as.integer(table[["Df"]][[1L]]),
            df_residual = as.integer(table[["Df"]][[2L]]), epsilon_squared_percent = NA_real_,
            rank_share_max_percent = NA_real_, h_statistic = NA_real_,
            p_value = if (isTRUE(tested)) table[["Pr(>F)"]][[1L]] else NA_real_,
            status = if (isTRUE(tested)) "tested" else "not_tested", stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    out$p_adjusted <- NA_real_
    done <- out$status == "tested" & !is.na(out$p_value)
    if (any(done)) out$p_adjusted[done] <- stats::p.adjust(out$p_value[done], method = adjust)
    out$adjusted_over <- sum(done)
    # KIT-151 (INT-20): adjusted over every factor, then the factors shown.
    out <- out[out$factor %in% shown, , drop = FALSE]
    out$test <- rep(test, nrow(out))
    out$permutations <- vapply(out$factor, function(f) as.numeric(permutation[[f]]$arrangements %||% NA_real_), numeric(1),
        USE.NAMES = FALSE)
    out$p_floor <- vapply(out$factor, function(f) as.numeric(permutation[[f]]$floor %||% NA_real_), numeric(1), USE.NAMES = FALSE)
    out$p_exact <- vapply(out$factor, function(f) as.logical(permutation[[f]]$exact %||% NA), logical(1), USE.NAMES = FALSE)
    rownames(out) <- NULL
    out[c("factor", "samples", "groups", "test", "r2_percent", "r2_adjusted_percent", "f_statistic", "df_group", "df_residual",
        "epsilon_squared_percent", "rank_share_max_percent", "h_statistic", "p_value", "p_adjusted", "adjusted_over", "status", "permutations",
        "p_floor", "p_exact")]
}

#' The most arrangements of the group labels the exact permutation test enumerates (KIT-349, VAL-852); more are sampled.
#' @noRd
INTEGRATION_PERMUTATION_EXACT_MAX <- 100000

#' The random arrangements of the permutation test when the complete enumeration is too large (KIT-349, VAL-852).
#' @noRd
INTEGRATION_PERMUTATION_SAMPLED <- 10000L

#' The seed of the sampled permutations (KIT-349): the model's default seed, so the test repeats.
#' @noRd
INTEGRATION_PERMUTATION_SEED <- 20261119L

#' Every distinct assignment of the samples to groups of the given sizes (KIT-349): a matrix, one column per assignment,
#' holding the sample positions in the order group 1's members, group 2's, and so on.
#' @param idx Sample positions.
#' @param sizes Group sizes.
#' @noRd
integrationGroupArrangements <- function(idx, sizes) {
    if (length(sizes) == 1L) return(matrix(idx, ncol = 1L))
    chosen <- utils::combn(length(idx), sizes[[1L]])
    do.call(cbind, lapply(seq_len(ncol(chosen)), function(j) {
        rest <- integrationGroupArrangements(idx[-chosen[, j]], sizes[-1L])
        rbind(matrix(idx[chosen[, j]], nrow = sizes[[1L]], ncol = ncol(rest)), rest)
    }))
}

#' Share of a factor's variance between groups, with a permutation p (KIT-349, VAL-852; S3). The statistic is R-squared,
#' between-group over total sum of squares. The p is the share of assignments of the samples to groups of the same sizes with
#' an R-squared at least the observed one: by complete enumeration when there are at most
#' `INTEGRATION_PERMUTATION_EXACT_MAX` assignments, else over `INTEGRATION_PERMUTATION_SAMPLED` random assignments (seeded;
#' the observed one counted, p = (1 + hits) / (1 + number)). The floor is the smallest p the design allows: the assignments
#' that give the same split (equal-sized groups swapped) over all assignments, or 1 / (1 + number).
#' @param y Factor values.
#' @param group Factor of groups, same length.
#' @return `list(r2, p, arrangements, floor, exact)`; p NA when the values do not vary.
#' @noRd
integrationGroupPermutation <- function(y, group) {
    group <- droplevels(group)
    sizes <- as.integer(table(group))
    n <- length(y)
    total <- sum((y - mean(y))^2)
    between <- function(ys) {
        starts <- c(0L, cumsum(sizes))
        sums <- vapply(seq_along(sizes), function(g) colSums(ys[(starts[[g]] + 1L):starts[[g + 1L]], , drop = FALSE])^2 / sizes[[g]],
            numeric(ncol(ys)))
        (matrix(sums, nrow = ncol(ys)) %*% rep(1, length(sizes)))[, 1L] - n * mean(y)^2
    }
    ordered <- order(as.integer(group))
    observed <- between(matrix(y[ordered], ncol = 1L)) / total
    count <- exp(lgamma(n + 1) - sum(lgamma(sizes + 1)))
    swaps <- prod(factorial(tabulate(sizes)))
    if (!is.finite(total) || total <= 0) {
        return(list(r2 = NA_real_, p = NA_real_, arrangements = round(count), floor = swaps / count, exact = count <= INTEGRATION_PERMUTATION_EXACT_MAX))
    }
    if (count <= INTEGRATION_PERMUTATION_EXACT_MAX) {
        arrangements <- integrationGroupArrangements(seq_len(n), sizes)
        r2 <- between(matrix(y[arrangements], nrow = n)) / total
        return(list(r2 = observed, p = mean(r2 >= observed - 1e-12), arrangements = ncol(arrangements), floor = swaps / ncol(arrangements),
            exact = TRUE))
    }
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv())
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(INTEGRATION_PERMUTATION_SEED)
    draws <- matrix(vapply(seq_len(INTEGRATION_PERMUTATION_SAMPLED), function(i) y[sample.int(n)], numeric(n)), nrow = n)
    r2 <- between(draws) / total
    list(r2 = observed, p = (1 + sum(r2 >= observed - 1e-12)) / (1 + INTEGRATION_PERMUTATION_SAMPLED),
        arrangements = INTEGRATION_PERMUTATION_SAMPLED, floor = 1 / (1 + INTEGRATION_PERMUTATION_SAMPLED), exact = FALSE)
}

#' The most arrangements the within-medium re-pairing test enumerates (KIT-443 PRE-2, VAL-1076); more are refused, never sampled.
#' @noRd
INTEGRATION_PAIRING_ARRANGEMENTS_MAX <- 100000

#' Every ordering of `m` positions (KIT-443 PRE-2): a matrix, one column per ordering, the first column the identity.
#' @noRd
integrationOrderings <- function(m) {
    if (m <= 1L) return(matrix(seq_len(m), nrow = m))
    rest <- integrationOrderings(m - 1L)
    do.call(cbind, lapply(seq_len(m), function(first) {
        rbind(first, matrix(seq_len(m)[-first][rest], nrow = m - 1L))
    }))
}

#' Share of a factor's variance between the batches, with the exact p over every re-pairing within medium (KIT-443 PRE-2,
#' VAL-1076). The design must hold exactly one sample per medium per batch. The first medium (in sorted order) is held
#' fixed; the samples of each other medium are given to the batches in every possible order, so every sample stays in its
#' medium. The statistic is R-squared of `y` on the batch (between-batch over total sum of squares); the p is the share of
#' arrangements (the observed one counted) with an R-squared at least the observed one. The arrangements are enumerated,
#' never sampled; the floor is 1 over their number.
#' @param y Factor values.
#' @param batch The declared batch (pair) of each sample.
#' @param group The medium of each sample.
#' @return `list(r2, p, arrangements, floor, exact = TRUE, within_share, within_adjusted)`; r2 and p NA when the values do not vary;
#'   `within_share` (VAL-1085) is the between-pair share of the variation within media, `within_adjusted` that share adjusted on the
#'   two-way degrees of freedom. The p is the same under every one of these statistics.
#' @noRd
integrationWithinMediumPermutation <- function(y, batch, group) {
    refuse <- function(text) integrationRefuse(text, "integration_pairing_refused")
    if (anyNA(y) || anyNA(batch) || anyNA(group) || length(batch) != length(y) || length(group) != length(y)) {
        refuse("Pairing was not tested: a sample has no value, batch or group.")
    }
    batch <- as.character(batch)
    group <- as.character(group)
    batches <- sort(unique(batch), method = "radix")
    media <- sort(unique(group), method = "radix")
    if (length(media) < 2L || length(batches) < 2L) refuse("Pairing was not tested: it needs two or more groups and two or more batches.")
    if (!all(table(batch, group) == 1L)) {
        refuse("Pairing was not tested: it needs exactly one sample of each group in each batch.")
    }
    m <- length(batches)
    count <- exp((length(media) - 1L) * lgamma(m + 1))
    if (count > INTEGRATION_PAIRING_ARRANGEMENTS_MAX) {
        refuse(sprintf("Pairing was not tested: there are %s arrangements, more than the %s the test enumerates.",
            format(round(count), big.mark = ",", scientific = FALSE, trim = TRUE),
            format(INTEGRATION_PAIRING_ARRANGEMENTS_MAX, big.mark = ",", scientific = FALSE, trim = TRUE)))
    }
    # One column per medium, its values in the order of the batches.
    by_medium <- vapply(media, function(medium) y[group == medium][match(batches, batch[group == medium])], numeric(m))
    total <- sum((y - mean(y))^2)
    between <- function(sums) colSums(sums^2) / length(media) - length(y) * mean(y)^2
    observed <- between(matrix(rowSums(by_medium), ncol = 1L)) / total
    if (!is.finite(total) || total <= 0) {
        return(list(r2 = NA_real_, p = NA_real_, arrangements = round(count), floor = 1 / count, exact = TRUE,
            within_share = NA_real_, within_adjusted = NA_real_))
    }
    # VAL-1085: the share of the variation left after the media (total less the between-media sum of squares, every medium
    # holding m samples) that lies between the pairs, adjusted on the two-way residual degrees of freedom (m - 1)(M - 1).
    within_total <- total - m * sum((colMeans(by_medium) - mean(y))^2)
    within_share <- if (within_total > 1e-12 * total) observed * total / within_total else NA_real_
    within_adjusted <- 1 - (1 - within_share) * (length(y) - length(media)) / ((m - 1) * (length(media) - 1))
    orderings <- integrationOrderings(m)
    sums <- matrix(by_medium[, 1L], ncol = 1L)
    for (j in seq_along(media)[-1L]) {
        again <- matrix(by_medium[, j][orderings], nrow = m)
        sums <- sums[, rep(seq_len(ncol(sums)), each = ncol(again)), drop = FALSE] +
            again[, rep(seq_len(ncol(again)), times = ncol(sums)), drop = FALSE]
    }
    r2 <- between(sums) / total
    list(r2 = observed, p = mean(r2 >= observed - 1e-12), arrangements = ncol(sums), floor = 1 / ncol(sums), exact = TRUE,
        within_share = within_share, within_adjusted = within_adjusted)
}

#' The second association table (KIT-443 PRE-2, VAL-1076, VAL-1085): each factor against the declared batch (the pairing), tested by
#' re-pairing within medium (`integrationWithinMediumPermutation`), the p-values adjusted over the factors. The medium
#' table (`integrationFactorAssociation`) is a separate table and unchanged. Beside the exact p: R-squared of the factor on the
#' pairs as a share of the total variation (`r2_percent`), and the share of the variation within media that lies between the pairs,
#' with its adjustment on the two-way degrees of freedom (`within_share_percent`, `within_share_adjusted_percent`). The factor named as
#' the pairing factor (`named`) is the one with the smallest adjusted p, named only if that p is at most 0.05 (ties: the larger share
#' within media). A design that does not admit the test, or a batch not declared the same way in every data set (`batch` NULL),
#' gives every factor `cannot_test` with the reason.
#' @param values `data.frame(biological_sample, group, <factor columns>)`.
#' @param factors Every factor of the model.
#' @param batch The declared batch, named by biological sample (`integrationDeclaredBatch()`); NULL when it is declared in some
#'   data set but not in the same way in all.
#' @param tested Whether p-values are given (FALSE under D10's claim limit, or when the batch was removed before training).
#' @param adjust The `p.adjust` method.
#' @param shown The factors whose rows are returned.
#' @param untested_reason The reason shown when `tested` is FALSE, or NA.
#' @param batch_reason The reason shown when `batch` is NULL.
#' @return `data.frame(factor, samples, groups, batches, test, r2_percent, within_share_percent, within_share_adjusted_percent,
#'   p_value, p_adjusted, adjusted_over, status, permutations, p_floor, p_exact, named, reason)`.
#' @noRd
integrationPairingAssociation <- function(values, factors, batch, tested = TRUE, adjust = "BH", shown = factors,
    untested_reason = NA_character_, batch_reason = integrationGuiTexts()[["pairing_batch_not_alike"]]) {
    sample_batch <- if (is.null(batch)) rep(NA_character_, nrow(values)) else as.character(batch[match(as.character(values$biological_sample), names(batch))])
    group <- as.character(values$group)
    n <- nrow(values)
    k <- if (is.null(batch)) NA_integer_ else length(unique(sample_batch))
    row <- function(name, perm = NULL, reason = NA_character_) {
        r2 <- perm$r2 %||% NA_real_
        data.frame(factor = name, samples = n, groups = length(unique(group)), batches = k, test = "within_group_repairing",
            r2_percent = 100 * r2, within_share_percent = 100 * (perm$within_share %||% NA_real_),
            within_share_adjusted_percent = 100 * (perm$within_adjusted %||% NA_real_),
            p_value = if (!is.null(perm) && isTRUE(tested)) perm$p else NA_real_, p_adjusted = NA_real_, adjusted_over = NA_integer_,
            status = if (is.null(perm)) "cannot_test" else if (isTRUE(tested)) "tested" else "not_tested",
            permutations = as.numeric(perm$arrangements %||% NA_real_), p_floor = as.numeric(perm$floor %||% NA_real_),
            p_exact = as.logical(perm$exact %||% NA), named = FALSE,
            reason = if (!is.null(perm) && !isTRUE(tested)) untested_reason else reason, stringsAsFactors = FALSE)
    }
    rows <- if (is.null(batch)) {
        lapply(factors, row, perm = NULL, reason = batch_reason)
    } else {
        tryCatch(lapply(factors, function(name) row(name, integrationWithinMediumPermutation(values[[name]], sample_batch, group))),
            integration_pairing_refused = function(condition) lapply(factors, row, perm = NULL,
                # One line: the condition's message is wrapped, and a break would split the saved table's row.
                reason = gsub("[[:space:]]+", " ", conditionMessage(condition))))
    }
    out <- do.call(rbind, rows)
    done <- out$status == "tested" & !is.na(out$p_value)
    if (any(done)) out$p_adjusted[done] <- stats::p.adjust(out$p_value[done], method = adjust)
    out$adjusted_over <- sum(done)
    if (any(done)) {
        pick <- which(done)
        share <- ifelse(is.na(out$within_share_percent[pick]), -Inf, out$within_share_percent[pick])
        pick <- pick[order(out$p_adjusted[pick], -share, method = "radix")][[1L]]
        if (out$p_adjusted[[pick]] <= 0.05) out$named[[pick]] <- TRUE
    }
    out <- out[out$factor %in% shown, , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' The declared batch of the model's samples for the pairing table (KIT-443 PRE-2): `integrationDeclaredBatch()` over the
#' design with the model's sample match, the samples of the factor table and the omics of the model's data sets, in the
#' order of `samples`.
#' @return `list(batch, declared_somewhere)`: `batch` the named vector, or NULL when it is not declared the same way in every
#'   data set; `declared_somewhere` whether any of the model's data sets has a `batch` column (no column anywhere: no table).
#' @noRd
integrationResultsPairingBatch <- function(object, model_parameters, samples, views) {
    omics <- unique(integrationViewOmics(object)[views])
    # A batch counts as declared only with at least one non-empty value (the GUI's default column is all empty).
    declared_somewhere <- any(vapply(object@inputs, function(entry) {
        samples <- as.data.frame(entry$samples)
        entry$omic %in% omics && "batch" %in% names(samples) && any(!is.na(samples$batch) & nzchar(trimws(as.character(samples$batch))))
    }, logical(1)))
    design <- integrationApplySampleMatch(object@design_matrix, model_parameters$sample_match_table)
    batch <- integrationDeclaredBatch(object, design, samples, omics)
    if (!is.null(batch) && !all(samples %in% names(batch))) batch <- NULL
    list(batch = if (!is.null(batch)) batch[samples], declared_somewhere = declared_somewhere)
}

#' MOFA2's own warnings, kept with the model (`integrationTrainMofa`'s `messages`, prefix "WARNING:"), in plain words
#' (KIT-063). The warning that factors follow each sample's overall level ("strongly correlated with the average
#' expression of features", earlier "with the total number of expressed features") is named with its factors, and
#' (KIT-348, E7) with the data set that triggered it when the model's text says so; a factor the module itself reports
#' as having most of its variation between the groups (`association`: R-squared of the values at least 50 percent, KIT-348 A3, VAL-912) gets the sentence that says its overall
#' level may differ between the groups, not the one that puts it down to normalisation. Any other warning (from the
#' preparation or the training, KIT-348 E3) is said to exist with its text.
#' @param value The model's product.
#' @param texts `integrationGuiTexts()`.
#' @param association NULL, or `integrationFactorAssociation()`'s table (or the record's), for the group test.
#' @return A list of `list(kind, sentence, detail)`.
#' @noRd
integrationModelAdvisories <- function(value, texts = integrationGuiTexts(), association = NULL) {
    raw <- as.character(value$messages %||% character())
    raw <- unique(trimws(sub("^WARNING:\\s*", "", raw[startsWith(raw, "WARNING:")])))
    raw <- raw[nzchar(raw)]
    # KIT-348 (A3; owner's decision), reworded VAL-912: most of a factor's variation lies between the groups when
    # R-squared on the factor's values is >= 50 percent, whichever association test was run and whether or not a p-value
    # was given (the rank-based share of Kruskal-Wallis is never used here, VAL-910). The adjusted R-squared and the
    # adjusted p-value are shown beside it as evidence only: a permutation test cannot give a small p in a small design.
    associated <- character()
    evidence <- character()
    if (is.data.frame(association) && "factor" %in% names(association)) {
        effect <- if ("r2_percent" %in% names(association)) association$r2_percent else rep(NA_real_, nrow(association))
        adjusted <- if ("r2_adjusted_percent" %in% names(association)) association$r2_adjusted_percent else rep(NA_real_, nrow(association))
        yes <- !is.na(effect) & effect >= 50
        associated <- as.character(association$factor)[yes]
        p_adjusted <- if ("p_adjusted" %in% names(association)) association$p_adjusted else rep(NA_real_, nrow(association))
        evidence <- stats::setNames(sprintf("%s: %.0f%% of its variation lies between the groups%s%s", association$factor, effect,
            ifelse(is.na(adjusted), "", sprintf(" (%.0f%% adjusted for the number of samples and groups)", adjusted)),
            ifelse(is.na(p_adjusted), "", sprintf(", adjusted p-value %s", format.pval(p_adjusted, digits = 2)))),
            as.character(association$factor))
    }
    out <- list()
    for (message in raw) {
        # MOFA2 1.22.0's wording is "strongly correlated with the average expression of features" (MOFA2 lane run
        # 44616769378); earlier releases said "the total number of expressed features".
        if (grepl("correlated with the (average expression of features|total number of expressed features)", message)) {
            listed <- regmatches(message, regexpr("Factor\\(s\\)\\s*[0-9][0-9, ]*", message))
            numbers <- if (length(listed)) regmatches(listed, gregexpr("[0-9]+", listed))[[1L]] else character()
            factors <- if (length(numbers)) paste0("Factor", numbers) else character()
            found <- integrationOverallLevelDataSets(message)
            where <- function(these) {
                views <- unique(found$view[found$factor %in% these])
                if (length(views)) sprintf(texts[["advisory_in_data_sets"]], paste(views, collapse = ", ")) else
                    texts[["advisory_in_a_data_set"]]
            }
            group <- intersect(factors, associated)
            other <- setdiff(factors, associated)
            if (!length(factors)) other <- "?"
            if (length(other)) out[[length(out) + 1L]] <- list(kind = "overall_level",
                sentence = sprintf(texts[["advisory_overall_level"]], paste(other, collapse = ", "), where(other)), detail = message)
            if (length(group)) out[[length(out) + 1L]] <- list(kind = "overall_level_group",
                sentence = sprintf(texts[["advisory_overall_level_group"]], paste(group, collapse = ", "), where(group),
                    paste(evidence[group], collapse = "; ")),
                detail = message)
            next
        }
        out[[length(out) + 1L]] <- list(kind = "other",
            sentence = sprintf(texts[["advisory_other"]], trimws(gsub("[[:space:]]+", " ", message))), detail = message)
    }
    out
}

#' The data sets each biological sample lacks (KIT-348, E5), from the aligned sample table (`<view>_runs` is empty where
#' the sample has no run in that data set). A sample missing from a data set has a value on every factor all the same:
#' it comes from the model's prior and the other data sets, not from measurements.
#' @param samples The model product's `samples`.
#' @param ids The biological samples to describe, in the order wanted.
#' @param views The model's data sets.
#' @return A named list by sample of character vectors (empty for a sample measured in every data set).
#' @noRd
integrationMissingViews <- function(samples, ids, views) {
    samples <- integrationRecordFrame(samples)
    at <- match(ids, as.character(samples$biological_sample))
    missing <- lapply(views, function(view) {
        runs <- as.character(samples[[paste0(view, "_runs")]])[at]
        is.na(runs) | !nzchar(runs)
    })
    stats::setNames(lapply(seq_along(ids), function(i) views[vapply(missing, function(m) isTRUE(m[[i]]), logical(1))]), ids)
}

#' Per factor, how much of it rests on the data sets a sample lacks (KIT-348, E5): the number of samples lacking at
#' least one data set, and the largest share, over those samples, of the factor's explained variation (the sum over the
#' data sets of its per-data-set share) that lies in the data sets the sample lacks, in percent. A factor made of one
#' data set (94 percent RNA, say) has a value for a sample without that data set that is not measured.
#' @param missing `integrationMissingViews()`'s value.
#' @param variance The model's `variance_explained` (`factor`, `view`, `r2_percent`), every factor.
#' @param factors The factors.
#' @return `data.frame(factor, samples_lacking, share_lacking_percent)`.
#' @noRd
integrationLackingShares <- function(missing, variance, factors) {
    lacking <- Filter(length, missing)
    do.call(rbind, lapply(factors, function(name) {
        r2 <- variance[variance$factor == name, , drop = FALSE]
        total <- sum(r2$r2_percent, na.rm = TRUE)
        share <- vapply(lacking, function(views) sum(r2$r2_percent[r2$view %in% views], na.rm = TRUE), numeric(1))
        data.frame(factor = name, samples_lacking = length(lacking),
            share_lacking_percent = if (length(lacking) && total > 0) 100 * max(share) / total else NA_real_,
            stringsAsFactors = FALSE)
    }))
}

#' The words that say what the agreement across seeds shows (KIT-348, E4). MOFA2 starts from a principal component
#' analysis, so seeds that give the identical model (the lowest agreement 1 to six decimals) say nothing about
#' stability. This is the one place where the statement is made: the measure that replaces the seeds (KIT-349) is
#' reported beside it, and this statement is then the seeds' caveat only.
#' @param stability `value$seeds$stability` (`factor`, `agreement_lowest`, ...), or NULL.
#' @param texts The wording table that holds `stability_identical` and `stability_differs`.
#' @return One sentence.
#' @noRd
integrationStabilityStatement <- function(stability, texts = integrationGuiTexts()) {
    lowest <- suppressWarnings(min(as.numeric(integrationRecordFrame(stability)$agreement_lowest), na.rm = TRUE))
    if (is.finite(lowest) && lowest >= 1 - 1e-6) sprintf(texts[["stability_identical"]], sprintf("%.3f", lowest)) else
        texts[["stability_differs"]]
}

#' The display names of one data set's features (KIT-348, E6): a protein's gene name (`reference_gene`, where the
#' reference mapping gave one) with its product when the feature table has one (`product`), else the name the omic
#' saved; an RNA feature's symbol is already the omic's saved name.
#' @param features The data set's feature table.
#' @param ids The feature ids wanted.
#' @return A character vector, the feature id where no name exists.
#' @noRd
integrationFeatureDisplay <- function(features, ids) {
    ids <- as.character(ids)
    if (is.null(features)) return(ids)
    at <- match(ids, as.character(features$feature_id))
    column <- function(name) if (name %in% names(features)) as.character(features[[name]])[at] else rep(NA_character_, length(ids))
    usable <- function(x) !is.na(x) & nzchar(trimws(x)) & !trimws(x) %in% "NA"
    saved <- column("display_name")
    gene <- column("reference_gene")
    product <- column("product")
    out <- ifelse(usable(gene), trimws(gene), ifelse(usable(saved), saved, ids))
    ifelse(usable(gene) & usable(product), sprintf("%s (%s)", out, trimws(product)), out)
}

#' Make display names unique across the model's data sets and within each (KIT-348, E6). A name met in more than one
#' data set takes the data set after it (`name [data set]`); one still repeated inside a data set (duplicate or
#' "unknown" names) takes its feature id (`name (id)`).
#' @param names Character vector of display names.
#' @param view,feature_id The data set and feature id of each name.
#' @return The names, made unique where they were not.
#' @noRd
integrationUniqueDisplay <- function(names, view, feature_id) {
    across <- vapply(split(view, names), function(v) length(unique(v)) > 1L, logical(1))
    shared <- unname(across[names])
    out <- ifelse(shared, sprintf("%s [%s]", names, view), names)
    again <- duplicated(paste(view, out)) | duplicated(paste(view, out), fromLast = TRUE)
    ifelse(again, sprintf("%s (%s)", out, feature_id), out)
}

#' The standard results of a trained model (KIT-063), each a pure read of its saved product: (1) the variance each
#' factor explains per data set and in all per data set; (2) the factor values per biological sample with the group,
#' and each factor's relation to the group (`integrationFactorAssociation`), without p-values where D10's claim limit
#' applies; (3) every weight per factor and data set with the feature's display name, its scaled weight and its rank by
#' absolute weight, and the `top_features` first; (4) the correlation of the factors; (5) MOFA2's warnings in words;
#' and the claim limit's facts. KIT-152 adds (6) the top features' values in every biological sample
#' (`integrationTopFeatureValues`) with the scale they are on, for the scatter and the heatmap, and (7) the UMAP and
#' t-SNE maps of the factors when chosen (`integrationFactorMap`; a map refused for its settings is kept as its refusal,
#' so the other results still show).
#' @param value The model's product (`integrationModelProduct`, v2).
#' @param object The imported inputs state, hydrated (display names, corrections).
#' @param parameters The Results parameters (absent ones take the table's defaults).
#' @param manager The owner of the store that holds the model (KIT-148: each data set's weights are read from it, one
#'   data set at a time).
#' @param model_parameters The model's resolved parameters (for the per-feature scaling the values are on); NULL or
#'   empty takes those of the model accepted on the owner's head.
#' @return A list of tables and facts (see the body).
#' @noRd
integrationResults <- function(value, object, parameters = list(), texts = integrationGuiTexts(), manager,
    model_parameters = NULL) {
    integrationAssertModelProduct(value)
    factors <- setdiff(names(value$factors), "biological_sample")
    p <- integrationResolveResultsParameters(parameters, factors)
    shown <- p$factors_shown
    views <- unique(value$variance_explained$view)
    # (1) Variance explained, per factor and data set, and all factors together per data set.
    variance <- value$variance_explained[value$variance_explained$factor %in% shown, c("factor", "view", "r2_percent")]
    rownames(variance) <- NULL
    total <- value$variance_total[c("view", "r2_percent")]
    # (2) Factor values with the design, and each factor's relation to the group.
    samples <- value$samples
    missing_views <- integrationMissingViews(samples, as.character(value$factors$biological_sample), views)
    factor_values <- data.frame(biological_sample = value$factors$biological_sample,
        group = as.character(samples[[p$design_covariate]][match(value$factors$biological_sample, samples$biological_sample)]),
        # KIT-348 (E5): the data sets the sample lacks; its values on the factors made of them are not measured.
        views_missing = vapply(missing_views, paste, "", collapse = ", "),
        value$factors[factors], check.names = FALSE, stringsAsFactors = FALSE)
    # KIT-153: the claim limit follows the matrix the model used (its `input_matrix`).
    if (!length(model_parameters)) model_parameters <- manager$.context$snapshot$exports[[INTEGRATION_MODEL_OPERATION]]$parameters
    input_matrix <- model_parameters$input_matrix
    corrected <- integrationGroupCorrectedViews(object, views, input_matrix)
    # KIT-151 (INT-20): every factor tested and adjusted together; the factors shown kept.
    # UX review G1-24: MOFA2's warnings are worded from every factor's relation to the group, not only the shown ones'.
    association_all <- integrationFactorAssociation(factor_values, factors, tested = !any(corrected), adjust = p$p_adjust_method,
        test = p$association_test)
    association <- association_all[association_all$factor %in% shown, , drop = FALSE]
    # KIT-348 (E5): per factor, the samples lacking a data set and how much of the factor rests on what they lack.
    lacking <- integrationLackingShares(missing_views, value$variance_explained, factors)
    association <- cbind(association, lacking[match(association$factor, lacking$factor), c("samples_lacking", "share_lacking_percent")])
    rownames(association) <- NULL
    # KIT-443 (PRE-2, VAL-1076): a second table, each factor against the declared batch by re-pairing within medium; none
    # when no batch is declared. The medium table above is not changed by it.
    declared <- integrationResultsPairingBatch(object, model_parameters, as.character(factor_values$biological_sample), views)
    removed <- identical(as.character(model_parameters$remove_before_training), "group_means_and_batch")
    pairing <- if (declared$declared_somewhere) integrationPairingAssociation(factor_values, factors, declared$batch,
        tested = !any(corrected) && !removed, adjust = p$p_adjust_method, shown = shown,
        untested_reason = if (removed) texts[["pairing_removed_before_training"]] else NA_character_)
    # KIT-348 (E5), as the medium table: the samples lacking a data set, and how much of the factor rests on what they lack.
    if (!is.null(pairing)) pairing <- cbind(pairing, lacking[match(pairing$factor, lacking$factor), c("samples_lacking", "share_lacking_percent")])
    if (!is.null(pairing)) rownames(pairing) <- NULL
    # (3) Weights with display names, scaled and ranked per factor and data set. KIT-152: each data set's feature order
    # (the weights' rows, which are the aligned values' rows) is kept to find the top features' rows.
    feature_rows <- list()
    shown_names <- list()
    weights <- do.call(rbind, lapply(views, function(view) {
        w <- integrationModelViewTable(manager, value, "weights", view)
        feature_rows[[view]] <<- w$feature_id
        display <- integrationFeatureDisplay(object@features[[view]], w$feature_id)
        shown_names[[view]] <<- data.frame(view = view, feature_id = w$feature_id, display_name = display, stringsAsFactors = FALSE)
        do.call(rbind, lapply(shown, function(name) {
            x <- w[[name]]
            largest <- max(abs(x), na.rm = TRUE)
            rank <- integer(length(x))
            rank[order(-abs(x), seq_along(x))] <- seq_along(x)
            data.frame(factor = name, view = view, rank = rank, feature_id = w$feature_id, display_name = display, weight = x,
                weight_scaled = if (is.finite(largest) && largest > 0) x / largest else 0, stringsAsFactors = FALSE)
        }))
    }))
    # KIT-348 (E6): names unique across the data sets, and within each.
    names_all <- do.call(rbind, shown_names)
    names_all$display_name <- integrationUniqueDisplay(names_all$display_name, names_all$view, names_all$feature_id)
    weights$display_name <- names_all$display_name[match(paste(weights$view, weights$feature_id),
        paste(names_all$view, names_all$feature_id))]
    weights <- weights[order(match(weights$factor, shown), match(weights$view, views), weights$rank, method = "radix"), ,
        drop = FALSE]
    rownames(weights) <- NULL
    top <- weights[weights$rank <= p$top_features, , drop = FALSE]
    rownames(top) <- NULL
    # (4) The factors' correlation over the biological samples.
    correlation <- stats::cor(as.matrix(value$factors[factors]), use = "pairwise.complete.obs")
    # KIT-151 (INT-14): each factor's agreement across the training seeds (NULL for a model trained before KIT-151).
    stability <- value$seeds$stability
    if (!is.null(stability)) {
        stability <- stability[stability$factor %in% shown, , drop = FALSE]
        rownames(stability) <- NULL
    }
    # The claim limit's facts: each omic's correction in words, and the data sets corrected with the groups.
    corrections <- vapply(object@inputs, function(entry) integrationCorrectionText(entry$manifest, texts), character(1))
    # (6) KIT-152: the top features' values, and the scale each data set's values are on.
    feature_values <- integrationTopFeatureValues(manager, value, top, feature_rows, factor_values, factors)
    # (7) KIT-152: the maps, when chosen.
    maps <- list()
    for (method in c("umap", "tsne")[c(p$umap, p$tsne)]) {
        maps[[method]] <- tryCatch(integrationFactorMap(factor_values, factors, method, p, texts),
            integration_map_invalid = function(condition) list(refusal = conditionMessage(condition)))
    }
    list(parameters = p, factors = factors, shown = shown, views = views, variance = variance, variance_total = total,
        factor_values = factor_values, association = association, pairing_association = pairing, weights = weights, top_weights = top,
        correlation = correlation, advisories = integrationModelAdvisories(value, texts, association_all), notes = value$notes,
        # For the record, which holds the shown factors only (NULL when every factor is shown).
        advisory_association = if (!all(factors %in% shown)) association_all,
        shared_samples = value$shared_samples,
        claim = list(group_corrected = names(corrected)[corrected], corrections = corrections,
            uncorrected = identical(input_matrix, "uncorrected")),
        feature_values = feature_values, value_scales = integrationFeatureValueScales(object, views, model_parameters$scaling),
        maps = maps, seeds = value$seeds$seeds, stability = stability,
        # KIT-239 (INT-28): the limitations of the model, with this model's own numbers.
        limitations = integrationLimitationsText(integrationLimitationFacts(value$samples, value$shared_samples, views,
            model_parameters$missing_samples), texts),
        # KIT-240 (VAL-221 (1)): the reported model's rank among the seeds by final ELBO (NULL for a model trained before).
        elbo_rank = value$seeds$elbo_rank,
        # KIT-349: the support of each factor (NULL for a model trained before), each data set's share of the model, and the
        # protein-against-RNA concordance.
        support = value$support, balance = integrationBalance(value, model_parameters, texts),
        concordance = tryCatch(integrationConcordance(value, object), error = function(error) {
            message("Protein-against-RNA concordance not computed: ", conditionMessage(error))
            list(reason = "values")
        }))
}

# ------------------------------------------------------------------------------------------------
# KIT-349: what supports each factor (S1, S2), each data set's share of the model (S5) and the protein-against-RNA
# concordance (S9).
# ------------------------------------------------------------------------------------------------

#' The correlation of protein and RNA log fold changes below which the result says they agree poorly (KIT-349, VAL-856;
#' DRAFT for the owner). The sepsis deep dive found 0.03 for K. pneumoniae.
#' @noRd
INTEGRATION_CONCORDANCE_LOW <- 0.3

#' Each data set's share of the model (KIT-349, VAL-854; S5), in words: its features in the model over all, and the cap that
#' equalises the large data sets.
#' @param value The model's product.
#' @param model_parameters The model's resolved parameters.
#' @return `list(table = data.frame(view, features, share_percent), sentence)`; NULL for a product without a summary.
#' @noRd
integrationBalance <- function(value, model_parameters, texts = integrationGuiTexts()) {
    summary <- value$view_summary
    if (!is.data.frame(summary) || !nrow(summary)) return(NULL)
    features <- as.numeric(summary$features_model)
    table <- data.frame(view = summary$view, features = features, share_percent = 100 * features / sum(features),
        stringsAsFactors = FALSE)
    cap <- suppressWarnings(as.integer(integrationGuiScalar(model_parameters$features_per_view)))
    shares <- paste(sprintf("%s %.0f%%", table$view, table$share_percent), collapse = ", ")
    capped <- length(cap) && !is.na(cap) && !identical(integrationGuiScalar(model_parameters$feature_selection), "none")
    sentence <- if (capped) {
        sprintf(texts[["balance_statement"]], shares, cap)
    } else {
        sprintf(texts[["balance_statement_uncapped"]], shares)
    }
    list(table = table, sentence = sentence)
}

#' The first gene name of a feature table's row, from the columns the omics write (KIT-349).
#' @noRd
integrationFeatureGeneNames <- function(features, ids) {
    pick <- function(column) {
        if (!column %in% names(features)) return(rep(NA_character_, length(ids)))
        first <- vapply(strsplit(as.character(features[[column]]), "[;, |]+"), function(x) if (length(x)) x[[1L]] else NA_character_,
            character(1))
        first[match(ids, as.character(features$feature_id))]
    }
    name <- pick("gene_names")
    fallback <- pick("reference_gene")
    name[is.na(name) | !nzchar(name)] <- fallback[is.na(name) | !nzchar(name)]
    name
}

#' One data set's log2 fold change between two groups from its input matrix (KIT-349, VAL-856): per biological sample the
#' mean of its runs, then the mean of the second group less the mean of the first, per feature.
#' @noRd
integrationGroupFoldChange <- function(matrix_table, samples, view, groups) {
    values <- as.matrix(matrix_table[-1L])
    storage.mode(values) <- "double"
    rownames(values) <- as.character(matrix_table[[1L]])
    runs <- strsplit(as.character(samples[[paste0(view, "_runs")]]), ";", fixed = TRUE)
    per_sample <- vapply(runs, function(r) {
        r <- intersect(r, colnames(values))
        if (!length(r)) return(rep(NA_real_, nrow(values)))
        out <- rowMeans(values[, r, drop = FALSE], na.rm = TRUE)
        out[is.nan(out)] <- NA_real_
        out
    }, numeric(nrow(values)))
    per_sample <- matrix(per_sample, nrow = nrow(values), dimnames = list(rownames(values), samples$biological_sample))
    mean_of <- function(g) {
        m <- rowMeans(per_sample[, samples$group %in% g, drop = FALSE], na.rm = TRUE)
        m[is.nan(m)] <- NA_real_
        m
    }
    mean_of(groups[[2L]]) - mean_of(groups[[1L]])
}

#' The protein-against-RNA concordance table (KIT-349, VAL-856; S9): for each gene with one protein and one RNA feature
#' (matched by the protein's locus tag against the RNA feature id, else by gene name, one to one), the two log2 fold changes
#' between the two groups, taken from the data sets' input matrices (not from the single-omic differential analysis, whose
#' tables the integration inputs do not carry), with their correlation and a note when it is low.
#' @param value The model's product (`samples`).
#' @param object The imported inputs state with the data sets' values.
#' @return `list(table, n, groups, pearson, spearman, same_sign, low)`, or `list(reason)` (`views`, `groups`, `values`,
#'   `match`).
#' @noRd
integrationConcordance <- function(value, object) {
    view_omic <- integrationViewOmics(object)
    protein <- names(view_omic)[view_omic == "proteomics"][1L]
    rna <- names(view_omic)[view_omic == "transcriptomics"][1L]
    if (is.na(protein) || is.na(rna) || !all(c(protein, rna) %in% value$view_summary$view)) return(list(reason = "views"))
    samples <- value$samples
    groups <- sort(unique(stats::na.omit(as.character(samples$group))))
    if (length(groups) != 2L) return(list(reason = "groups"))
    if (!nrow(object@views[[protein]]) || !nrow(object@views[[rna]])) return(list(reason = "values"))
    lfc_protein <- integrationGroupFoldChange(object@views[[protein]], samples, protein, groups)
    lfc_rna <- integrationGroupFoldChange(object@views[[rna]], samples, rna, groups)
    pf <- object@features[[protein]]
    rf <- object@features[[rna]]
    p_ids <- names(lfc_protein)
    r_ids <- names(lfc_rna)
    r_names <- if ("GeneName" %in% names(rf)) as.character(rf$GeneName) else as.character(rf$display_name)
    r_names <- tolower(r_names[match(r_ids, as.character(rf$feature_id))])
    p_names <- integrationFeatureGeneNames(pf, p_ids)
    tag <- if ("locus_tag" %in% names(pf)) as.character(pf$locus_tag)[match(p_ids, as.character(pf$feature_id))] else rep(NA_character_, length(p_ids))
    hit <- ifelse(!is.na(tag) & tag %in% r_ids, tag, NA_character_)
    usable_name <- !is.na(r_names) & nzchar(r_names) & !(r_names %in% r_names[duplicated(r_names)])
    name_to_id <- stats::setNames(r_ids[usable_name], r_names[usable_name])
    by_name <- is.na(hit) & !is.na(p_names) & nzchar(p_names)
    hit[by_name] <- unname(name_to_id[tolower(p_names[by_name])])
    pairs <- data.frame(protein = p_ids, rna = hit, stringsAsFactors = FALSE)
    pairs <- pairs[!is.na(pairs$rna), , drop = FALSE]
    pairs <- pairs[!(pairs$rna %in% pairs$rna[duplicated(pairs$rna)]), , drop = FALSE]
    pairs$gene <- ifelse(!is.na(p_names[match(pairs$protein, p_ids)]) & nzchar(p_names[match(pairs$protein, p_ids)]),
        p_names[match(pairs$protein, p_ids)], pairs$rna)
    pairs$lfc_protein <- lfc_protein[pairs$protein]
    pairs$lfc_rna <- lfc_rna[pairs$rna]
    pairs <- pairs[stats::complete.cases(pairs), c("gene", "protein", "rna", "lfc_protein", "lfc_rna"), drop = FALSE]
    if (nrow(pairs) < 10L) return(list(reason = "match"))
    rownames(pairs) <- NULL
    pearson <- stats::cor(pairs$lfc_protein, pairs$lfc_rna)
    moving <- pairs$lfc_protein != 0 & pairs$lfc_rna != 0
    list(table = pairs, n = nrow(pairs), groups = groups, pearson = pearson,
        spearman = stats::cor(pairs$lfc_protein, pairs$lfc_rna, method = "spearman"),
        same_sign = if (any(moving)) mean(sign(pairs$lfc_protein[moving]) == sign(pairs$lfc_rna[moving])) else NA_real_,
        low = is.finite(pearson) && pearson < INTEGRATION_CONCORDANCE_LOW)
}

#' The concordance in words (KIT-349): its sentences, or the reason it is missing.
#' @noRd
integrationConcordanceText <- function(concordance, texts = integrationGuiTexts()) {
    if (!is.null(concordance$reason)) {
        return(sprintf(texts[["concordance_unavailable"]], texts[[paste0("concordance_reason_", concordance$reason)]]))
    }
    c(sprintf(texts[["concordance_intro"]], concordance$n, concordance$groups[[2L]], concordance$groups[[1L]],
            sprintf("%.2f", concordance$pearson), sprintf("%.2f", concordance$spearman),
            if (is.na(concordance$same_sign)) "not computed" else sprintf("%.0f%%", 100 * concordance$same_sign)),
        if (isTRUE(concordance$low)) sprintf(texts[["concordance_low"]], INTEGRATION_CONCORDANCE_LOW))
}

#' The support of each factor as a display table (KIT-349); NULL when not assessed.
#' @noRd
integrationResultsSupportTable <- function(results, texts = integrationGuiTexts()) {
    support <- results$support
    if (is.null(support) || !nrow(support$table)) return(NULL)
    t <- support$table
    limit <- t$largest_sample_limit %||% rep(NA_real_, nrow(t))
    reason <- vapply(strsplit(t$reason, ",", fixed = TRUE), function(r) paste(unname(vapply(r, function(x) texts[[paste0("support_reason_", x)]],
        character(1))), collapse = "; "), character(1))
    status <- unname(vapply(t$status, function(x) texts[[paste0("support_status_", x)]], character(1)))
    table <- data.frame(t$factor, ifelse(is.na(t$lowest_correlation), "", sprintf("%.2f", t$lowest_correlation)),
        ifelse(is.na(t$median_correlation), "", sprintf("%.2f", t$median_correlation)), ifelse(is.na(t$largest_sample), "", t$largest_sample),
        ifelse(is.na(t$largest_sample_share), "", ifelse(is.na(limit), sprintf("%.0f%%", 100 * t$largest_sample_share),
            sprintf("%.0f%% (limit %.0f%%)", 100 * t$largest_sample_share, 100 * limit))),
        ifelse(nzchar(reason), paste0(status, ": ", reason), status), stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_factor", "col_support_lowest", "col_support_median", "col_support_sample",
        "col_support_share", "col_support_status")])
    table
}

#' The sentence that opens the support section (KIT-349).
#' @noRd
integrationSupportText <- function(results, texts = integrationGuiTexts()) {
    support <- results$support
    if (is.null(support)) return(texts[["support_not_assessed"]])
    if (!isTRUE(support$refits > 0L)) {
        # One text per cause: turned off, fewer than four samples, or every refit failed.
        cause <- if (!isTRUE(support$enabled)) "turned_off" else if (nrow(support$table) && all(support$table$reason == "too_few_samples")) {
            "too_few_samples"
        } else "refits_failed"
        return(texts[[paste0("support_not_assessed_", cause)]])
    }
    folded <- isTRUE(support$folds > 0L)
    left_out <- if (folded) {
        sprintf(texts[[paste0("support_left_out_fold_", support$unit)]], as.integer(support$folds))
    } else {
        texts[[paste0("support_left_out_", support$unit)]]
    }
    intro <- texts[["support_intro"]]
    shares <- if (is.numeric(support$left_out_max) && length(support$left_out_max) == 1L && is.finite(support$left_out_max)) {
        as.integer(round(100 * support$left_out_max))
    }
    # A model trained before the share was stored has no clause.
    if (is.null(shares)) intro <- sub(" (%d%% of the samples at most)", "", intro, fixed = TRUE)
    text <- do.call(sprintf, c(list(intro, as.integer(support$refits), left_out), as.list(shares),
        list(sprintf("%.2f", support$rule$min_median), sprintf("%.2f", support$rule$min_lowest))))
    # KIT-404 (VAL-917): whole batches (none folded) get the batch counts; samples, folds and batches folded into ten groups the sample counts.
    counts_key <- if (identical(support$unit, "batch") && !folded) "support_counts_batch" else "support_counts_sample"
    text <- paste(text, texts[[counts_key]])
    if (nzchar(support$batch_problem %||% "")) {
        text <- paste(text, sprintf(texts[["support_batch_not_used"]], support$batch_problem))
    }
    text
}

# ------------------------------------------------------------------------------------------------
# KIT-152: the top features' values and the maps of the factors, from the stored tables only (no MOFA2 object).
# ------------------------------------------------------------------------------------------------

#' The scale of the values handed to the model, per data set (KIT-152; SCI-17): `feature_zscore` when the model scaled
#' each feature, else the scale the omic saved (`log2`, `log2_cpm`), `unknown` when it saved none.
#' @param object The imported inputs state.
#' @param views The model's data sets.
#' @param scaling The model's `scaling` parameter.
#' @return `data.frame(view, scale)`.
#' @noRd
integrationFeatureValueScales <- function(object, views, scaling) {
    saved <- character()
    for (entry in object@inputs) saved[entry$views] <- as.character(integrationGuiScalar(entry$manifest$scale))
    scale <- if (identical(scaling, "feature_zscore")) rep("feature_zscore", length(views)) else unname(saved[views])
    scale[is.na(scale) | !nzchar(scale)] <- "unknown"
    data.frame(view = views, scale = scale, stringsAsFactors = FALSE)
}

#' Rows of one data set's aligned values, read by position (KIT-152; audit ENG-13): the store reads at most 10,000 rows
#' and 64 columns at a time (`readWorkflowSelectedOrdinals`), so the rows are read in pages of 10,000 and the biological
#' samples in blocks of 64; each page's feature identifiers are read back and must be the ones asked for.
#' @param manager The owner of the store that holds the model.
#' @param value The model product (v2).
#' @param view The data set.
#' @param rows The rows' positions (1-based, in the model's feature order).
#' @param features The features expected at those rows.
#' @return A matrix: one row per position (named by feature), one column per biological sample.
#' @noRd
integrationModelAlignedRows <- function(manager, value, view, rows, features) {
    reference <- integrationModelTableReference(value, "aligned_values", view)
    withWorkflowStateScope(manager, function() {
        store <- manager$.context$store
        scope <- newWorkflowTableReadScope(store, reference, reader = "duckdb")
        on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
        samples <- setdiff(scope$metadata$columns, "feature_id")
        out <- matrix(NA_real_, length(rows), length(samples), dimnames = list(features, samples))
        for (page in split(seq_along(rows), ceiling(seq_along(rows) / 10000L))) {
            read <- readWorkflowSelectedOrdinals(store, reference, "feature_id", rows[page], scope = scope)$feature_id
            if (!identical(as.character(read), features[page])) {
                integrationRefuse(sprintf("the stored values of the data set %s do not match its weights", view),
                    "integration_model_outdated")
            }
            for (block in split(samples, ceiling(seq_along(samples) / 64L))) {
                part <- readWorkflowSelectedOrdinals(store, reference, block, rows[page], scope = scope)
                out[page, block] <- as.matrix(part[block])
            }
        }
        out
    })
}

#' The top features' values in every biological sample (KIT-152; SCI-17): for each factor shown and data set, the
#' `top_features` features ranked by absolute weight (`top_weights`), each with its value as handed to the model (the
#' stored aligned table, read by keyed rows: never a whole data set) and the factor's value, one row per feature and
#' sample; missing values stay missing.
#' @param manager,value The store's owner and the model product.
#' @param top The top weights (`integrationResults()`'s `top_weights`).
#' @param feature_rows Per data set, its feature identifiers in the model's order (the weights' rows).
#' @param factor_values `integrationResults()`'s `factor_values`.
#' @param factors The model's factors.
#' @return `data.frame(factor, view, rank, feature_id, display_name, weight, biological_sample, group, factor_value,
#'   value)`, in the order of `top` and then of the samples.
#' @noRd
integrationTopFeatureValues <- function(manager, value, top, feature_rows, factor_values, factors) {
    samples <- factor_values$biological_sample
    blocks <- lapply(unique(top$view), function(view) {
        features <- unique(top$feature_id[top$view == view])
        m <- integrationModelAlignedRows(manager, value, view, match(features, feature_rows[[view]]), features)
        rownames(m) <- paste(view, features, sep = "\r")
        m[, samples, drop = FALSE]
    })
    values <- do.call(rbind, blocks)
    i <- rep(seq_len(nrow(top)), each = length(samples))
    j <- rep(seq_along(samples), times = nrow(top))
    factor_matrix <- as.matrix(factor_values[factors])
    out <- data.frame(factor = top$factor[i], view = top$view[i], rank = top$rank[i], feature_id = top$feature_id[i],
        display_name = top$display_name[i], weight = top$weight[i], biological_sample = samples[j],
        group = factor_values$group[j], factor_value = factor_matrix[cbind(j, match(top$factor[i], factors))],
        value = values[cbind(match(paste(top$view[i], top$feature_id[i], sep = "\r"), rownames(values)), j)],
        stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
}

#' The heatmap's values for one factor and data set (KIT-152; SCI-17), display only: the top features' values, each
#' feature centred on its mean over the samples where it is observed and, with `centre_scale`, divided by its standard
#' deviation there (a feature with no spread is left centred); features in order of rank, samples in order of the
#' factor's value.
#' @param results `integrationResults()`'s value.
#' @param factor,view The factor and the data set.
#' @return A matrix: features (named by display name and rank) by biological samples.
#' @noRd
integrationHeatmapValues <- function(results, factor, view) {
    data <- results$feature_values[results$feature_values$factor == factor & results$feature_values$view == view, ,
        drop = FALSE]
    features <- unique(data$feature_id[order(data$rank)])
    order_samples <- results$factor_values$biological_sample[order(results$factor_values[[factor]],
        results$factor_values$biological_sample, method = "radix")]
    m <- matrix(NA_real_, length(features), length(order_samples), dimnames = list(features, order_samples))
    m[cbind(match(data$feature_id, features), match(data$biological_sample, order_samples))] <- data$value
    m <- m - rowMeans(m, na.rm = TRUE)
    if (identical(results$parameters$heatmap_scaling, "centre_scale")) {
        spread <- apply(m, 1L, stats::sd, na.rm = TRUE)
        spread[!is.finite(spread) | spread == 0] <- 1
        m <- m / spread
    }
    m
}

#' A map of the factors (KIT-152; INT-9, audit SCI-15): UMAP (`uwot::umap`) or t-SNE (`Rtsne::Rtsne`) of the biological
#' samples with every factor observed, on all the model's factors; single-threaded, seeded (`withr::with_seed`, R's
#' default generators), every setting recorded. Refused in plain words (`integration_map_invalid`) before anything is
#' computed: fewer than two factors; for UMAP a number of neighbours below 2 or above the samples minus 1 (uwot would
#' lower a larger number to the number of samples itself, silently changing the setting; at least one other sample is
#' kept outside each neighbourhood); for t-SNE a perplexity whose triple is not below the samples minus 1 (Rtsne's own
#' limit, `3 * perplexity < nrow(X) - 1`). t-SNE is exact (theta 0), started from the first two principal components
#' of the factors scaled to a standard deviation of 1e-4 (Kobak and Berens 2019), with Rtsne's usual early
#' exaggeration (250 iterations). The software missing is refused in words too.
#' @param factor_values `integrationResults()`'s `factor_values`.
#' @param factors The model's factors.
#' @param method `umap` or `tsne`.
#' @param p The resolved Results parameters.
#' @return `list(settings, coordinates = data.frame(biological_sample, group, map_1, map_2), notes)`: `notes` holds any
#'   warning the software gave.
#' @noRd
integrationFactorMap <- function(factor_values, factors, method = c("umap", "tsne"), p, texts = integrationGuiTexts()) {
    method <- match.arg(method)
    refuse <- function(sentence) integrationGuiRefuse(sentence, "integration_map_invalid")
    x <- as.matrix(factor_values[factors])
    complete <- stats::complete.cases(x)
    x <- x[complete, , drop = FALSE]
    n <- nrow(x)
    if (length(factors) < 2L) refuse(sprintf(texts[["map_refused_factors"]], length(factors)))
    package <- if (method == "umap") "uwot" else "Rtsne"
    if (method == "umap" && (p$umap_n_neighbors < 2L || p$umap_n_neighbors > n - 1L)) {
        refuse(sprintf(texts[["map_refused_neighbors"]], p$umap_n_neighbors, n, n - 1L))
    }
    if (method == "tsne" && !(p$tsne_perplexity > 0 && 3 * p$tsne_perplexity < n - 1)) {
        refuse(sprintf(texts[["map_refused_perplexity"]], format(p$tsne_perplexity), n, format(round((n - 1) / 3, 2))))
    }
    if (!optionalPackageAvailable(package)) {
        refuse(sprintf(texts[["map_unavailable"]], texts[[paste0("map_", method)]], package))
    }
    requireOptionalPackage(package, "the maps of the integration factors")
    common <- list(method = method, package = package, version = as.character(utils::packageVersion(package)),
        samples = n, factors = length(factors), seed = p$map_seed, threads = 1L,
        random_generator = withr::with_seed(p$map_seed, paste(RNGkind(), collapse = ", ")))
    notes <- character()
    keep <- function(warning) {
        notes <<- c(notes, conditionMessage(warning))
        invokeRestart("muffleWarning")
    }
    if (method == "umap") {
        settings <- c(common, list(n_neighbors = p$umap_n_neighbors, n_components = 2L, metric = "euclidean", min_dist = 0.01,
            spread = 1, n_epochs = 500L, init = "spectral", n_sgd_threads = 1L))
        xy <- withCallingHandlers(withr::with_seed(p$map_seed, uwot::umap(x, n_neighbors = settings$n_neighbors,
            n_components = 2L, metric = "euclidean", min_dist = settings$min_dist, spread = settings$spread,
            n_epochs = settings$n_epochs, init = settings$init, n_threads = 1L, n_sgd_threads = 1L, verbose = FALSE)),
            warning = keep)
    } else {
        pcs <- stats::prcomp(x, center = TRUE, scale. = FALSE)$x[, 1:2, drop = FALSE]
        start <- pcs / stats::sd(pcs[, 1L]) * 1e-4
        settings <- c(common, list(perplexity = p$tsne_perplexity, dims = 2L, theta = 0, max_iter = 1000L,
            initialisation = "first two principal components, standard deviation 1e-4", stop_lying_iter = 250L,
            mom_switch_iter = 250L, exaggeration_factor = 12, eta = 200, normalize = TRUE, pca = FALSE))
        xy <- withCallingHandlers(withr::with_seed(p$map_seed, Rtsne::Rtsne(x, dims = 2L, perplexity = settings$perplexity,
            theta = 0, check_duplicates = FALSE, pca = FALSE, max_iter = settings$max_iter, Y_init = start,
            stop_lying_iter = 250L, mom_switch_iter = 250L, exaggeration_factor = 12, eta = 200, normalize = TRUE,
            num_threads = 1L, verbose = FALSE)$Y), warning = keep)
    }
    list(settings = settings, notes = notes,
        coordinates = data.frame(biological_sample = factor_values$biological_sample[complete],
            group = factor_values$group[complete], views_missing = factor_values$views_missing[complete],
            map_1 = unname(xy[, 1L]), map_2 = unname(xy[, 2L]), stringsAsFactors = FALSE))
}

# ------------------------------------------------------------------------------------------------
# The figures (ggplot2, the package's theme_bw), each from `integrationResults()`'s tables.
# ------------------------------------------------------------------------------------------------

#' Variance explained per factor and data set, as a heatmap with the percentages written in.
#' @noRd
integrationPlotVariance <- function(results, texts = integrationGuiTexts()) {
    data <- results$variance
    data$factor <- factor(data$factor, levels = rev(results$shown))
    data$view <- factor(data$view, levels = results$views)
    ggplot2::ggplot(data, ggplot2::aes(x = .data$view, y = .data$factor, fill = .data$r2_percent)) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", .data$r2_percent)), size = 3.5) +
        ggplot2::scale_fill_gradient(low = "white", high = "steelblue", limits = c(0, NA), name = texts[["plot_variance"]]) +
        ggplot2::labs(x = texts[["plot_dataset"]], y = texts[["plot_factor"]]) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank())
}

#' Variance explained by all factors together, per data set.
#' @noRd
integrationPlotVarianceTotal <- function(results, texts = integrationGuiTexts()) {
    data <- results$variance_total
    data$view <- factor(data$view, levels = results$views)
    ggplot2::ggplot(data, ggplot2::aes(x = .data$view, y = .data$r2_percent)) +
        ggplot2::geom_col(fill = "steelblue") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", .data$r2_percent)), vjust = -0.3, size = 3.5) +
        ggplot2::labs(x = texts[["plot_dataset"]], y = texts[["plot_variance"]]) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' The factors' values per biological sample against the groups: one panel per factor shown, a box per group and the
#' samples as points (jittered with a fixed seed, so a saved figure is the same each time).
#' @noRd
integrationPlotFactorsByGroup <- function(results, texts = integrationGuiTexts()) {
    values <- results$factor_values
    data <- do.call(rbind, lapply(results$shown, function(name) data.frame(factor = name, group = values$group,
        value = values[[name]], lacks = integrationLacksView(values), stringsAsFactors = FALSE)))
    data <- data[!is.na(data$value), , drop = FALSE]
    data$group[is.na(data$group)] <- ""
    data$factor <- factor(data$factor, levels = results$shown)
    ggplot2::ggplot(data, ggplot2::aes(x = .data$group, y = .data$value, colour = .data$group)) +
        ggplot2::geom_boxplot(outlier.shape = NA) +
        ggplot2::geom_point(ggplot2::aes(shape = .data$lacks),
            position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1L)) +
        integrationLacksShape(data$lacks, texts) +
        integrationGroupScale(results) +
        ggplot2::guides(colour = "none") +
        ggplot2::facet_wrap(ggplot2::vars(.data$factor), scales = "free_y") +
        ggplot2::labs(x = texts[["plot_group"]], y = texts[["plot_factor_value"]]) +
        ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "bottom")
}

#' KIT-348 (E5): whether each row of the factor values is a sample missing from at least one data set.
#' @noRd
integrationLacksView <- function(values) {
    if (is.null(values$views_missing)) return(rep(FALSE, nrow(values)))
    !is.na(values$views_missing) & nzchar(values$views_missing)
}

#' KIT-348 (E5): the point shape that marks the samples missing a data set (a ring, not a filled point), with its legend
#' only when some sample is missing one.
#' @noRd
integrationLacksShape <- function(lacks, texts = integrationGuiTexts()) {
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), name = NULL,
        labels = c(`FALSE` = texts[["plot_view_present"]], `TRUE` = texts[["plot_view_missing"]]),
        guide = if (any(lacks)) "legend" else "none", drop = FALSE)
}

#' The `top_features` largest weights of one factor in one data set, labelled with the features' display names (a
#' name shared by two features carries its identifier).
#' @param factor,view The factor and the data set.
#' @noRd
integrationPlotWeights <- function(results, factor, view, texts = integrationGuiTexts()) {
    data <- results$top_weights[results$top_weights$factor == factor & results$top_weights$view == view, , drop = FALSE]
    scaled <- identical(results$parameters$weight_scale, "scaled")
    data$shown <- if (scaled) data$weight_scaled else data$weight
    shared <- duplicated(data$display_name) | duplicated(data$display_name, fromLast = TRUE)
    data$label <- ifelse(shared, sprintf("%s (%s)", data$display_name, data$feature_id), data$display_name)
    data$label <- factor(data$label, levels = rev(data$label))
    ggplot2::ggplot(data, ggplot2::aes(x = .data$shown, y = .data$label, fill = .data$shown > 0)) +
        ggplot2::geom_col() +
        ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
        ggplot2::scale_fill_manual(values = c(`TRUE` = "firebrick", `FALSE` = "steelblue"), guide = "none") +
        ggplot2::labs(x = texts[[if (scaled) "plot_weight_scaled" else "plot_weight"]], y = NULL,
            title = sprintf(texts[["plot_weights_title"]], factor, view)) +
        ggplot2::theme_bw()
}

#' The factors' correlation over the biological samples, as a heatmap with the coefficients written in.
#' @noRd
integrationPlotFactorCorrelation <- function(results, texts = integrationGuiTexts()) {
    correlation <- results$correlation[results$shown, results$shown, drop = FALSE]
    data <- data.frame(row = rep(rownames(correlation), times = ncol(correlation)),
        column = rep(colnames(correlation), each = nrow(correlation)), r = as.vector(correlation), stringsAsFactors = FALSE)
    data$row <- factor(data$row, levels = rev(results$shown))
    data$column <- factor(data$column, levels = results$shown)
    ggplot2::ggplot(data, ggplot2::aes(x = .data$column, y = .data$row, fill = .data$r)) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$r)), size = 3.5) +
        ggplot2::scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", limits = c(-1, 1),
            name = texts[["plot_correlation"]]) +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#' KIT-152: the factor pair plot. Each pair of the factors shown in its own panel (columns the first factor, rows the
#' second), each biological sample a point coloured by its group; with fewer than two factors shown, a sentence saying so.
#' @noRd
integrationPlotFactorPairs <- function(results, texts = integrationGuiTexts()) {
    shown <- results$shown
    if (length(shown) < 2L) {
        return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = texts[["plot_pairs_one"]]) +
            ggplot2::theme_void())
    }
    values <- results$factor_values
    pairs <- utils::combn(shown, 2L)
    data <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) data.frame(x_factor = pairs[1L, k],
        y_factor = pairs[2L, k], x = values[[pairs[1L, k]]], y = values[[pairs[2L, k]]], group = values$group,
        lacks = integrationLacksView(values), stringsAsFactors = FALSE)))
    data$x_factor <- factor(data$x_factor, levels = shown)
    data$y_factor <- factor(data$y_factor, levels = shown)
    ggplot2::ggplot(data, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group, shape = .data$lacks)) +
        ggplot2::geom_point(size = 2) +
        integrationLacksShape(data$lacks, texts) +
        integrationGroupScale(results) +
        ggplot2::facet_grid(ggplot2::vars(.data$y_factor), ggplot2::vars(.data$x_factor), scales = "free") +
        ggplot2::labs(x = texts[["plot_factor_value"]], y = texts[["plot_factor_value"]], colour = texts[["plot_group"]]) +
        ggplot2::theme_bw()
}

#' KIT-152 (SCI-17): the top features' values against the factor, one panel per feature (in order of rank, named by
#' rank and display name), each biological sample a point coloured by its group; the axis says which values are shown.
#' @param factor,view The factor and the data set.
#' @noRd
integrationPlotTopFeatureScatter <- function(results, factor, view, texts = integrationGuiTexts()) {
    data <- results$feature_values[results$feature_values$factor == factor & results$feature_values$view == view &
        !is.na(results$feature_values$value), , drop = FALSE]
    labels <- unique(data[order(data$rank), c("rank", "feature_id", "display_name")])
    labels$label <- sprintf("%d. %s", labels$rank, labels$display_name)
    shared <- duplicated(labels$label) | duplicated(labels$label, fromLast = TRUE)
    labels$label[shared] <- sprintf("%s (%s)", labels$label[shared], labels$feature_id[shared])
    data$panel <- factor(labels$label[match(data$feature_id, labels$feature_id)], levels = labels$label)
    scale <- results$value_scales$scale[match(view, results$value_scales$view)]
    ggplot2::ggplot(data, ggplot2::aes(x = .data$factor_value, y = .data$value, colour = .data$group)) +
        ggplot2::geom_point(size = 1.8) +
        integrationGroupScale(results) +
        ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
        ggplot2::labs(x = sprintf(texts[["plot_scatter_x"]], factor), y = texts[[paste0("plot_values_", scale)]],
            colour = texts[["plot_group"]], title = sprintf(texts[["plot_scatter_title"]], factor, view),
            caption = texts[["plot_scatter_caption"]]) +
        ggplot2::theme_bw()
}

#' KIT-152 (SCI-17): the top features' heatmap, display only (`integrationHeatmapValues`): features in order of rank,
#' biological samples in order of the factor's value, the legend saying how the values were centred (and scaled).
#' @param factor,view The factor and the data set.
#' @noRd
integrationPlotTopFeatureHeatmap <- function(results, factor, view, texts = integrationGuiTexts()) {
    m <- integrationHeatmapValues(results, factor, view)
    data <- results$feature_values[results$feature_values$factor == factor & results$feature_values$view == view, ,
        drop = FALSE]
    names <- data$display_name[match(rownames(m), data$feature_id)]
    shared <- duplicated(names) | duplicated(names, fromLast = TRUE)
    names[shared] <- sprintf("%s (%s)", names[shared], rownames(m)[shared])
    tiles <- data.frame(feature = rep(names, times = ncol(m)), sample = rep(colnames(m), each = nrow(m)), value = as.vector(m),
        stringsAsFactors = FALSE)
    tiles$feature <- factor(tiles$feature, levels = rev(names))
    tiles$sample <- factor(tiles$sample, levels = colnames(m))
    ggplot2::ggplot(tiles, ggplot2::aes(x = .data$sample, y = .data$feature, fill = .data$value)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", midpoint = 0, na.value = "grey85") +
        ggplot2::labs(x = sprintf(texts[["plot_heatmap_x"]], factor), y = NULL,
            fill = texts[[paste0("plot_heatmap_", results$parameters$heatmap_scaling)]],
            title = sprintf(texts[["plot_scatter_title"]], factor, view), caption = texts[["plot_heatmap_caption"]]) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
            panel.grid = ggplot2::element_blank())
}

#' KIT-152 (SCI-15): the caution beside the maps, in words: always that they are a picture with the number of samples
#' on them; per map shown, what it depends on (UMAP: the seed and the neighbours; t-SNE, started from the principal
#' components: the perplexity, not the seed); where a data set was corrected with the groups as replicate sets, that
#' groups separate by construction.
#' @param results `integrationResults()`'s value.
#' @param samples The biological samples on the map.
#' @param methods The maps shown (`umap`, `tsne`).
#' @return A character vector of sentences.
#' @noRd
integrationMapCaution <- function(results, samples, methods, texts = integrationGuiTexts()) {
    corrected <- results$claim$group_corrected
    c(sprintf(texts[["maps_caution"]], as.integer(samples)),
        unname(texts[paste0("maps_caution_", intersect(c("umap", "tsne"), methods))]),
        if (length(corrected)) sprintf(texts[["maps_caution_group_corrected"]], paste(corrected, collapse = ", ")))
}

#' KIT-152: one map of the factors (`integrationFactorMap`), each biological sample a point coloured by its group, its
#' settings in the title and the caution under it.
#' @param method `umap` or `tsne`.
#' @noRd
integrationPlotFactorMap <- function(results, method, texts = integrationGuiTexts()) {
    map <- results$maps[[method]]
    name <- texts[[paste0("map_", method)]]
    s <- map$settings
    details <- if (method == "umap") sprintf(texts[["map_settings_umap"]], as.integer(s$n_neighbors), as.integer(s$seed)) else
        sprintf(texts[["map_settings_tsne"]], format(s$perplexity), as.integer(s$seed))
    caution <- paste(strwrap(paste(integrationMapCaution(results, s$samples, method, texts), collapse = " "), 110L), collapse = "\n")
    lacks <- integrationLacksView(map$coordinates)
    ggplot2::ggplot(map$coordinates, ggplot2::aes(x = .data$map_1, y = .data$map_2, colour = .data$group, shape = lacks)) +
        ggplot2::geom_point(size = 2.5) +
        integrationLacksShape(lacks, texts) +
        integrationGroupScale(results) +
        ggplot2::labs(x = sprintf(texts[["plot_map_axis"]], name, 1L), y = sprintf(texts[["plot_map_axis"]], name, 2L),
            colour = texts[["plot_group"]], title = sprintf(texts[["plot_map_title"]], name, as.integer(s$factors),
                as.integer(s$samples), details), caption = caution) +
        ggplot2::theme_bw() +
        ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))
}

# ------------------------------------------------------------------------------------------------
# The tables as the tab shows them, the headers in words.
# ------------------------------------------------------------------------------------------------

#' The variance table: one row per factor, one column per data set, percentages to two decimals.
#' @noRd
integrationResultsVarianceTable <- function(results, texts = integrationGuiTexts()) {
    variance <- results$variance
    table <- data.frame(results$shown, stringsAsFactors = FALSE)
    names(table) <- texts[["col_factor"]]
    for (view in results$views) {
        table[[view]] <- sprintf("%.2f", variance$r2_percent[match(paste(results$shown, view), paste(variance$factor, variance$view))])
    }
    table
}

#' The summary of the factors, figures only (owner choice, 28 Dec 2026): for each shown factor the share of its values
#' that lies between the groups with the adjusted p-value, and the share of each data set's variance it explains. No verdict
#' and no cut-off; the numbers are those of the association and variance tables.
#' @noRd
integrationResultsSummaryTable <- function(results, texts = integrationGuiTexts()) {
    associated <- integrationResultsAssociationTable(results, texts)
    variance <- integrationResultsVarianceTable(results, texts)
    rows <- match(results$shown, associated[[texts[["col_factor"]]]])
    table <- data.frame(results$shown, associated[rows, texts[["col_group_r2"]]], associated[rows, texts[["col_p_adjusted"]]],
        stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_factor", "col_group_r2", "col_p_adjusted")])
    for (view in results$views) table[[sprintf(texts[["col_view_share"]], view)]] <- variance[[view]]
    table
}

#' Each factor's agreement across the training seeds (KIT-151; INT-14), to three decimals; NULL when not measured.
#' @noRd
integrationResultsStabilityTable <- function(results, texts = integrationGuiTexts()) {
    stability <- results$stability
    if (is.null(stability) || !nrow(stability) || all(is.na(stability$agreement_lowest))) return(NULL)
    table <- data.frame(stability$factor, sprintf("%.3f", stability$agreement_lowest), sprintf("%.3f", stability$agreement_median),
        stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_factor", "col_agreement_lowest", "col_agreement_median")])
    table
}

#' The relation of the factors to the groups, in words: a p-value not given under the claim limit, or not computable.
#' @noRd
integrationResultsAssociationTable <- function(results, texts = integrationGuiTexts()) {
    a <- results$association
    number <- function(x, format) ifelse(is.na(x), "", sprintf(format, x))
    p <- function(x) ifelse(a$status == "tested", ifelse(is.na(x), "", format.pval(x, digits = 3)),
        ifelse(a$status == "not_tested", texts[["cell_not_tested"]], texts[["cell_cannot_test"]]))
    # KIT-348 (E5): the samples lacking a data set, and how much of the factor rests on what they lack.
    lacking <- function(table) {
        if (!"samples_lacking" %in% names(a)) return(table)
        table[[texts[["col_samples_lacking"]]]] <- a$samples_lacking
        table[[texts[["col_share_lacking"]]]] <- number(a$share_lacking_percent, "%.0f")
        table
    }
    # VAL-910/VAL-912: R-squared on the factor's values under every test, with R-squared adjusted for the numbers of samples and groups beside it.
    adjusted <- if ("r2_adjusted_percent" %in% names(a)) a$r2_adjusted_percent else rep(NA_real_, nrow(a))
    # KIT-349 (S3): R-squared, the permutation p, the arrangements it rests on and the smallest p they allow.
    if (identical(results$parameters$association_test, "permutation")) {
        table <- data.frame(a$factor, a$samples, a$groups, number(a$r2_percent, "%.1f"), number(adjusted, "%.1f"), p(a$p_value), p(a$p_adjusted),
            ifelse(is.na(a$permutations), "", format(a$permutations, big.mark = ",", scientific = FALSE, trim = TRUE)),
            ifelse(is.na(a$p_floor), "", format.pval(a$p_floor, digits = 2)), stringsAsFactors = FALSE)
        names(table) <- unname(texts[c("col_factor", "col_samples_tested", "col_groups_n", "col_group_r2", "col_group_r2_adjusted",
            "col_p", "col_p_adjusted", "col_permutations", "col_p_floor")])
        # KIT-348 (E5), kept on every path (the permutation branch of KIT-349 returned before it in the plain merge).
        return(lacking(table))
    }
    # KIT-151 (plan item E): the Kruskal-Wallis test's own effect size, statistic and degrees of freedom.
    if (identical(results$parameters$association_test, "kruskal_wallis")) {
        rank_max <- if ("rank_share_max_percent" %in% names(a)) a$rank_share_max_percent else rep(NA_real_, nrow(a))
        table <- data.frame(a$factor, a$samples, a$groups, number(a$r2_percent, "%.1f"), number(adjusted, "%.1f"),
            number(a$epsilon_squared_percent, "%.1f"), number(rank_max, "%.1f"), number(a$h_statistic, "%.2f"), ifelse(is.na(a$df_group), "", sprintf("%d", a$df_group)), p(a$p_value),
            p(a$p_adjusted), stringsAsFactors = FALSE)
        names(table) <- unname(texts[c("col_factor", "col_samples_tested", "col_groups_n", "col_group_r2", "col_group_r2_adjusted",
            "col_epsilon2", "col_rank_share_max", "col_h", "col_df", "col_p", "col_p_adjusted")])
        return(lacking(table))
    }
    table <- data.frame(a$factor, a$samples, a$groups, number(a$r2_percent, "%.1f"), number(adjusted, "%.1f"), number(a$f_statistic, "%.2f"),
        ifelse(is.na(a$df_group), "", sprintf("%d, %d", a$df_group, a$df_residual)), p(a$p_value), p(a$p_adjusted),
        stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_factor", "col_samples_tested", "col_groups_n", "col_group_r2", "col_group_r2_adjusted",
        "col_f", "col_df", "col_p", "col_p_adjusted")])
    lacking(table)
}

#' The factors against the declared batch (KIT-443 PRE-2), in words: the pairing table's cells, NULL when none was computed.
#' @noRd
integrationResultsPairingTable <- function(results, texts = integrationGuiTexts()) {
    a <- results$pairing_association
    if (is.null(a)) return(NULL)
    number <- function(x, format) ifelse(is.na(x), "", sprintf(format, x))
    p <- function(x) ifelse(a$status == "tested", ifelse(is.na(x), "", format.pval(x, digits = 3)),
        ifelse(a$status == "not_tested", texts[["cell_not_tested"]], texts[["cell_pairing_cannot_test"]]))
    table <- data.frame(a$factor, a$samples, ifelse(is.na(a$batches), "", sprintf("%d", a$batches)), number(a$r2_percent, "%.1f"),
        number(a$within_share_percent, "%.1f"), number(a$within_share_adjusted_percent, "%.1f"), p(a$p_value), p(a$p_adjusted),
        ifelse(is.na(a$permutations), "", format(a$permutations, big.mark = ",", scientific = FALSE, trim = TRUE)),
        ifelse(is.na(a$p_floor), "", format.pval(a$p_floor, digits = 2)), ifelse(a$named, texts[["cell_pairing_named"]], ""),
        stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_factor", "col_samples_tested", "col_batches_n", "col_pair_r2", "col_pair_within",
        "col_pair_within_adjusted", "col_p", "col_p_adjusted", "col_permutations", "col_p_floor", "col_pairing_named")])
    if ("samples_lacking" %in% names(a)) {
        table[[texts[["col_samples_lacking"]]]] <- a$samples_lacking
        table[[texts[["col_share_lacking"]]]] <- number(a$share_lacking_percent, "%.0f")
    }
    table
}

#' The top features of one factor in one data set.
#' @noRd
integrationResultsWeightsTable <- function(results, factor, view, texts = integrationGuiTexts()) {
    top <- results$top_weights[results$top_weights$factor == factor & results$top_weights$view == view, , drop = FALSE]
    # KIT-445 item 3: the table already names its data set, so the unique-name suffix " [view]" (for plots and joins) is not shown.
    shown <- sub(sprintf(" [%s]", view), "", top$display_name, fixed = TRUE)
    table <- data.frame(top$rank, shown, top$feature_id, sprintf("%.4g", top$weight), sprintf("%.3f", top$weight_scaled),
        stringsAsFactors = FALSE)
    names(table) <- unname(texts[c("col_rank", "col_feature", "col_feature_id", "col_weight", "col_weight_scaled")])
    table
}

#' The factor correlation as a table, to two decimals.
#' @noRd
integrationResultsCorrelationTable <- function(results, texts = integrationGuiTexts()) {
    correlation <- results$correlation[results$shown, results$shown, drop = FALSE]
    table <- data.frame(rownames(correlation), matrix(sprintf("%.2f", correlation), nrow(correlation)), stringsAsFactors = FALSE)
    names(table) <- c(texts[["col_factor"]], colnames(correlation))
    table
}

#' The claim limit beside the factor-against-group figure (KIT-060 D10), in words: always that the factors are
#' descriptive; where a data set was corrected with the groups as replicate sets, that no p-value is given and why;
#' KIT-153: where the model used the uncorrected matrices, that unwanted variation correlated with the groups was not
#' removed; each omic's correction.
#' @return A character vector: the sentences, then one line per omic.
#' @noRd
integrationClaimLimitText <- function(results, texts = integrationGuiTexts()) {
    claim <- results$claim
    sentences <- texts[["claim_descriptive"]]
    if (length(claim$group_corrected)) {
        sentences <- c(sentences, sprintf(texts[["claim_group_corrected"]], paste(claim$group_corrected, collapse = ", ")))
    }
    if (isTRUE(as.logical(integrationGuiScalar(claim$uncorrected)))) sentences <- c(sentences, texts[["claim_uncorrected"]])
    c(sentences, sprintf(texts[["claim_correction"]], tools::toTitleCase(names(claim$corrections)), unname(claim$corrections)))
}

#' The facts the limitations of the model are computed from (KIT-239, INT-28): the biological samples in the model and
#' those measured in every data set, the samples missing from at least one data set, and per data set the runs that
#' were averaged (`integrationAverageRuns`), read from the aligned sample table (`views_present`, `<view>_runs` with
#' the runs joined by ";").
#' @param samples The aligned sample table: the model product's `samples`, or the record's `matching$samples` (a data
#'   frame or a list of rows).
#' @param shared_samples The number of biological samples measured in every data set.
#' @param views The data sets in the model.
#' @param missing_samples The rule for a sample missing from a data set (`keep_missing` or `drop_incomplete`).
#' @param services NULL when not known here (the Results tab); else the databases and releases the analysis's
#'   enrichment used, `character()` for none (the report).
#' @return `list(samples, shared, missing, averaged = data.frame(view, samples, repeated, most_runs), services)`.
#' @noRd
integrationLimitationFacts <- function(samples, shared_samples, views, missing_samples, services = NULL) {
    samples <- integrationRecordFrame(samples)
    keep <- identical(as.character(integrationRecordScalar(missing_samples)), "keep_missing")
    missing <- if (keep) sum(as.integer(samples$views_present) < length(views), na.rm = TRUE) else 0L
    averaged <- do.call(rbind, lapply(views, function(view) {
        runs <- as.character(samples[[paste0(view, "_runs")]])
        runs[is.na(runs)] <- ""
        counts <- lengths(strsplit(runs, ";", fixed = TRUE))
        data.frame(view = view, samples = sum(counts > 0L), repeated = sum(counts > 1L), most_runs = max(c(0L, counts)),
            stringsAsFactors = FALSE)
    }))
    list(samples = nrow(samples), shared = as.integer(integrationRecordScalar(shared_samples)), missing = as.integer(missing),
        averaged = averaged, services = services)
}

#' The limitations of the model in words (KIT-239, INT-28), one element per point in INT-28's order: (1) the samples,
#' then what the simulations could find; (2) the samples missing from a data set when there are any, then how missing
#' values are treated; (3) per data set whose runs were averaged its counts, then why such averages can be too high, or
#' that no runs were averaged; (4) the model's form; (5) what the check against the analysis script covered; (6) the
#' enrichment services (the Results tab's general sentence when `services` is NULL, else those the analysis used, or
#' none). Without facts (a record that cannot be read), the sentences true for every run (points 1, 2, 4 and 5), then
#' `limits_not_computed`.
#' @param facts `integrationLimitationFacts()`, or NULL.
#' @return A character vector.
#' @noRd
integrationLimitationsText <- function(facts, texts = integrationGuiTexts()) {
    if (is.null(facts)) {
        return(unname(texts[c("limits_fixed_samples", "limits_fixed_missing", "limits_fixed_model", "limits_fixed_check",
            "limits_not_computed")]))
    }
    joined <- function(...) paste(c(...), collapse = " ")
    averaged <- facts$averaged[facts$averaged$repeated > 0L, , drop = FALSE]
    runs <- if (nrow(averaged)) {
        joined(sprintf(texts[["limits_averaged_item"]], averaged$view, averaged$repeated, averaged$samples, averaged$most_runs),
            texts[["limits_fixed_averaged"]])
    } else {
        texts[["limits_averaged_none"]]
    }
    services <- if (is.null(facts$services)) texts[["limits_fixed_services"]] else if (length(facts$services)) {
        sprintf(texts[["limits_services_report"]], paste(facts$services, collapse = "; "))
    } else {
        texts[["limits_services_none"]]
    }
    c(joined(sprintf(texts[["limits_samples"]], facts$samples, facts$shared), texts[["limits_fixed_samples"]]),
        joined(if (facts$missing > 0L) sprintf(texts[["limits_missing_samples"]], facts$missing, facts$samples),
            texts[["limits_fixed_missing"]]),
        runs, texts[["limits_fixed_model"]], texts[["limits_fixed_check"]], services)
}

# ------------------------------------------------------------------------------------------------
# Saving the results to the project (the owner's action-output publication).
# ------------------------------------------------------------------------------------------------

#' Write the results' tables and figures into the staged folders (KIT-063): tables tab-separated in
#' `mofa_tables_dir`, figures in `mofa_plots_dir` in the table's format and size; every file checked
#' (`checkWorkflowFigureFiles`: a figure the device did not write stops the save by name).
#' @param results `integrationResults()`'s value.
#' @param staged The staged folders by role (`mofa_tables_dir`, `mofa_plots_dir`, `mofa_inputs_dir`).
#' @param writeInputs NULL, or `function(directory, weights)` writing the model input's files there and returning their paths
#'   (`integrationModelInputWriter()`).
#' @return The display: the files written, by role.
#' @noRd
integrationWriteResults <- function(results, staged, texts = integrationGuiTexts(), writeInputs = NULL) {
    p <- results$parameters
    write <- function(table, name) {
        path <- file.path(staged$mofa_tables_dir, name)
        utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        path
    }
    correlation <- data.frame(factor = rownames(results$correlation), results$correlation, check.names = FALSE,
        stringsAsFactors = FALSE, row.names = NULL)
    advisories <- data.frame(kind = vapply(results$advisories, `[[`, "", "kind"),
        sentence = vapply(results$advisories, `[[`, "", "sentence"),
        mofa2_text = gsub("[\t\r\n]+", " ", vapply(results$advisories, `[[`, "", "detail")), stringsAsFactors = FALSE)
    tables <- c(write(results$variance, "variance_explained.tsv"), write(results$variance_total, "variance_explained_total.tsv"),
        write(results$factor_values, "factor_values.tsv"), write(results$association, "factor_group_association.tsv"),
        if (!is.null(results$pairing_association)) write(results$pairing_association, "factor_batch_pairing_association.tsv"),
        write(results$weights, "weights.tsv"), write(results$top_weights, "top_weights.tsv"),
        write(correlation, "factor_correlation.tsv"), write(advisories, "model_warnings.tsv"),
        # KIT-152: the top features' values (the scatter's and, before display centring, the heatmap's).
        write(results$feature_values, "top_feature_values.tsv"),
        # KIT-151 (INT-14): each factor's agreement across the training seeds.
        # KIT-348 (E4): with the sentence that says what the agreement shows (identical seeds say nothing of stability).
        if (!is.null(results$stability)) write(cbind(results$stability, note = integrationStabilityStatement(results$stability,
            texts)), "factor_stability.tsv"),
        # KIT-349: the support of each factor, each data set's share of the model, the protein-against-RNA fold changes.
        if (!is.null(results$support)) write(results$support$table, "factor_support.tsv"),
        if (!is.null(results$balance)) write(results$balance$table, "view_share_of_model.tsv"),
        if (!is.null(results$concordance$table)) write(results$concordance$table, "cross_omic_concordance.tsv"))
    maps <- Filter(function(map) is.null(map$refusal), results$maps)
    for (method in names(maps)) tables <- c(tables, write(maps[[method]]$coordinates, sprintf("map_%s.tsv", method)))
    if (length(maps)) {
        settings <- do.call(rbind, lapply(names(maps), function(method) {
            s <- maps[[method]]$settings
            data.frame(method = method, setting = names(s), value = vapply(s, function(x) paste(format(x), collapse = ", "), ""),
                stringsAsFactors = FALSE, row.names = NULL)
        }))
        tables <- c(tables, write(settings, "map_settings.tsv"))
    }
    safe <- function(text) gsub("[^A-Za-z0-9_-]", "_", text)
    save <- function(plot, name) {
        path <- file.path(staged$mofa_plots_dir, paste0(safe(name), ".", p$figure_format))
        saveFigureFile(path, plot, width = p$figure_width, height = p$figure_height, units = "in", dpi = p$figure_dpi)
        path
    }
    figures <- c(save(integrationPlotVariance(results, texts), "variance_explained"),
        save(integrationPlotVarianceTotal(results, texts), "variance_explained_total"),
        save(integrationPlotFactorsByGroup(results, texts), "factors_by_group"),
        save(integrationPlotFactorCorrelation(results, texts), "factor_correlation"))
    for (factor in results$shown) for (view in results$views) {
        figures <- c(figures, save(integrationPlotWeights(results, factor, view, texts), sprintf("weights_%s_%s", factor, view)))
    }
    # KIT-152: the pair plot, the top features' scatter and heatmap per factor and data set, the maps chosen.
    figures <- c(figures, save(integrationPlotFactorPairs(results, texts), "factor_pairs"))
    for (factor in results$shown) for (view in results$views) {
        figures <- c(figures, save(integrationPlotTopFeatureScatter(results, factor, view, texts),
            sprintf("top_features_%s_%s", factor, view)),
            save(integrationPlotTopFeatureHeatmap(results, factor, view, texts), sprintf("top_features_heatmap_%s_%s", factor, view)))
    }
    for (method in names(maps)) figures <- c(figures, save(integrationPlotFactorMap(results, method, texts), paste0("map_", method)))
    # KIT-348 (E9): the values handed to MOFA2, per data set, so that the selection can be checked against them.
    inputs <- if (is.function(writeInputs)) writeInputs(staged$mofa_inputs_dir, results$weights)
    checkWorkflowFigureFiles(c(tables, figures, inputs), "the integration results' files were not written")
    list(completed = TRUE, tables = basename(tables), figures = basename(figures), inputs = basename(inputs))
}

#' The writer of the model's input (KIT-348, E9): one tab-separated file per data set, `model_input_<data set>.tsv`, the
#' values handed to MOFA2 (before it centres and scales them; the scale is the one the Results tab names): one row per
#' model feature with its id and display name, one column per biological sample. One data set is read at a time.
#' @param manager The owner of the store that holds the model.
#' @param model_reference The model product's reference.
#' @return `function(directory, weights)` writing the files and returning their paths; `weights` is
#'   `integrationResults()`'s table, for the display names.
#' @noRd
integrationModelInputWriter <- function(manager, model_reference) {
    function(directory, weights) {
        value <- hydrateSavedWorkflowEntity(manager$.context$store, model_reference)$value
        views <- unique(value$variance_explained$view)
        unlist(lapply(views, function(view) {
            table <- integrationModelViewTable(manager, value, "aligned_values", view)
            names_in <- weights[weights$view == view & !duplicated(weights$feature_id), c("feature_id", "display_name")]
            table <- data.frame(feature_id = table$feature_id,
                display_name = names_in$display_name[match(table$feature_id, names_in$feature_id)],
                table[setdiff(names(table), "feature_id")], check.names = FALSE, stringsAsFactors = FALSE)
            path <- file.path(directory, sprintf("model_input_%s.tsv", gsub("[^A-Za-z0-9_-]", "_", view)))
            utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
            path
        }), use.names = FALSE)
    }
}

#' Save a trained model's results to the project (KIT-063) through the owner's action-output publication: staged under
#' `<scripts>/.workflow-export`, drawn in a short folder (`withWorkflowShortStaging`; a Windows path over 259 characters
#' stops the save by name), journaled, then copied into `results/integration/mofa/{tables,plots}`. Its identity is the
#' model's product and the Results parameters: the same model and parameters saved again republish the same files.
#' @param manager The integration owner (the inputs state at its head).
#' @param model_reference The model product's reference.
#' @param results `integrationResults()`'s value for that model.
#' @param paths `project_dirs$integration` (`mofa_tables_dir`, `mofa_plots_dir`, `source_dir`, `results_dir`).
#' @return The display: the files written, by role, and the folders.
#' @noRd
integrationSaveResults <- function(manager, model_reference, results, paths, texts = integrationGuiTexts()) {
    # KIT-152: a map chosen but refused for its settings stops the save with its sentence; nothing is saved without it.
    for (map in results$maps) if (!is.null(map$refusal)) integrationGuiRefuse(map$refusal, "integration_map_invalid")
    destinations <- list(mofa_tables_dir = paths$mofa_tables_dir %||% file.path(paths$results_dir, "mofa", "tables"),
        mofa_plots_dir = paths$mofa_plots_dir %||% file.path(paths$results_dir, "mofa", "plots"),
        # KIT-348 (E9): the model input.
        mofa_inputs_dir = paths$mofa_inputs_dir %||% file.path(paths$results_dir, "mofa", "inputs"))
    for (dir in destinations) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    identity <- digest::digest(list(schema = "multischolar.integration_results.v1", model = model_reference$entity_id,
        parameters = results$parameters), algo = "sha256")
    display <- withWorkflowStateScope(manager, function() {
        # The publication stages under the project's scripts folder, not inside the results folders.
        if (is.null(manager$.context$experiment_paths) && is.character(paths$source_dir)) {
            manager$.context$experiment_paths <- list(source_dir = paths$source_dir)
        }
        publishWorkflowActionOutputs(manager, getWorkflowStateReference(manager), INTEGRATION_RESULTS_LABEL, destinations,
            function(staging) withWorkflowShortStaging(staging, function(staged) integrationWriteResults(results, staged, texts,
                integrationModelInputWriter(manager, model_reference)),
                "the integration results could not be copied into the project's staging folder"),
            identity = identity)
    })
    # KIT-142: the saved results are kept with their model, for the analysis record.
    integrationRecordResultsPublication(manager, model_reference, results,
        list(tables = file.path(destinations$mofa_tables_dir, display$tables),
            figures = file.path(destinations$mofa_plots_dir, display$figures)), identity)
    c(display, list(tables_dir = destinations$mofa_tables_dir, plots_dir = destinations$mofa_plots_dir))
}

#' The groups' colours in the result figures, the same as in the single-omic figures; a sample without a group is grey.
#' @noRd
integrationGroupScale <- function(results) {
    groups <- results$factor_values$group
    ggplot2::scale_colour_manual(values = c(omicsGroupColours(groups), stats::setNames("grey60", "")), na.value = "grey60")
}

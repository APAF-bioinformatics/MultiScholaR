# KIT-316 (VAL-559 item 3, VAL-562): the diagnostics section beside the RUV choice. The numbers come from the product
# of `buildRuvDiagnosticsProduct` (R/func_ruv_diagnostics.R); here are the sentences (one template per diagnostic and
# status, `omicGuiRuvTexts`), the plots (pure functions of the product), the section's tags and its outputs. Nothing
# here is read by a pre-selection, an availability rule, a warning or a refusal.
# KIT-321: without the managed worker the "Compute" is a blocking compute after a notice, in place of ExtendedTask: the
# diagnostics read and publish the entity store the app process owns, and the worker is the package's only way out of it.
# Recorded divergence from conventions/R-shiny.md, under the existing-code scope rule of conventions/R.md.

#' Numbers as the sentences print them: `formatRuvDiagnosticNumber` over a vector.
#' @noRd
ruvDiagFormat <- function(values, type) {
    vapply(values, formatRuvDiagnosticNumber, character(1), type = type, USE.NAMES = FALSE)
}

#' The sentence of a level drawn by rearranging labels (rule L), or its status: one of three templates.
#' @param level The value of `ruvDiagLabelLevel`.
#' @param texts The texts table.
#' @param labels The labels rearranged, in words.
#' @param statistic The name of the level's statistic.
#' @param within Whether the labels were rearranged within the groups.
#' @return A character vector of length 0 or 1.
#' @noRd
ruvDiagLevelSentence <- function(level, texts, labels, statistic, within = TRUE) {
    switch(level$status %||% "",
        ok = sprintf(texts[["diag_level"]], labels, texts[[if (within) "diag_level_within" else "diag_level_among"]],
            paste(ruvDiagFormat(level$level[[statistic]], "percent"), "%"),
            if (identical(level$case, "enumerated")) {
                sprintf(texts[["diag_level_enumerated"]], ruvDiagFormat(level$distinct, "count"))
            } else {
                sprintf(texts[["diag_level_drawn"]], ruvDiagFormat(level$draws, "count"), ruvDiagFormat(level$seed, "seed"))
            }),
        too_few_arrangements = sprintf(texts[["diag_level_too_few"]], ruvDiagFormat(level$distinct, "count")),
        technical_replicates = texts[["diag_level_technical"]],
        character(0))
}

#' The sentences of one diagnostic of one assay, from its saved values: every number by `formatRuvDiagnosticNumber`,
#' every word from a template of the texts table. A diagnostic that is not shown gives no sentence.
#' @param id `d1`, `d2`, `d3`, `d3_batch`, `d4`, `d5`, `d6`, `d7` or `d8`.
#' @param d The diagnostic's saved value (a list with a `status`).
#' @param texts The texts table (`omicGuiRuvTexts`).
#' @param context `list(stage, scale, technical_replicates, route, batch_options)`: the product's stage and scale name,
#'   whether the design declares technical replicates, the route's label of D7 (`unweighted`, `counts_model` or NULL)
#'   and whether the batch options are offered (`omicGuiRuvBatchOptionsEnabled`; D1's cost of the batch in the model
#'   is told only then, ticket 3.5).
#' @return A character vector.
#' @noRd
ruvDiagnosticSentences <- function(id, d, texts, context = list()) {
    if (is.null(d) || is.null(d$status)) return(character(0))
    count <- function(x) ruvDiagFormat(x, "count")
    ratio <- function(x) ruvDiagFormat(x, "ratio")
    percent <- function(x) ruvDiagFormat(x, "percent")
    # D4 has no values without D3, whose own sentence says why.
    if (identical(id, "d4") && !identical(d$status, "ok")) return(character(0))
    if (identical(d$status, "not_computed_size")) {
        return(sprintf(texts[["diag_not_computed_size"]], count(d$features_complete), count(d$samples)))
    }
    if (identical(d$status, "timed_out")) return(sprintf(texts[["diag_timed_out"]], ruvDiagFormat(d$seconds, "seed")))
    # A legacy option: one sentence in place of D6, D7 and D8 (ticket 3.3), under D7's heading.
    if (identical(d$status, "legacy_option")) return(if (identical(id, "d7")) texts[["diag_legacy"]] else character(0))
    switch(id,
        d1 = {
            if (!identical(d$status, "ok")) return(character(0))
            costed <- d$pairs[d$pairs$separable & !is.na(d$pairs$overlap), , drop = FALSE]
            cost <- isTRUE(context$batch_options) && nrow(costed) > 0L
            c(sprintf(texts[["diag_d1"]], count(d$groups), count(d$n_levels)),
                if (cost) {
                    sprintf(texts[["diag_d1_cost"]], costed$label, ratio(costed$overlap),
                        count(d$residual_df_without_batch - d$residual_df), count(d$residual_df_without_batch), count(d$residual_df))
                },
                # limpa's test uses precision weights, which the layout's number does not (VAL-633 (2)): D7's label
                if (cost && identical(context$route, "unweighted")) texts[["diag_d7_unweighted"]],
                if (any(d$pairs$separable)) {
                    sprintf(texts[["diag_d1_separable"]], paste(d$pairs$label[d$pairs$separable], collapse = ", "))
                },
                sprintf(texts[["diag_d1_inseparable"]], d$pairs$label[!d$pairs$separable]))
        },
        d2 = {
            if (identical(d$status, "not_declared")) return(character(0))
            if (!identical(d$status, "ok")) return(texts[[paste0("diag_d2_", d$reason_code)]])
            complete <- d$features_complete > 0L
            c(if (complete) sprintf(texts[["diag_d2"]], percent(d$median), count(d$features_complete)),
                if (complete) ruvDiagLevelSentence(d$level, texts, "batch", "median"),
                if (complete) sprintf(texts[["diag_d2_share"]], percent(d$share_above_complete)),
                if (complete && identical(d$level$status, "ok")) ruvDiagLevelSentence(d$level, texts, "batch", "share_above"),
                sprintf(texts[["diag_d2_share_all"]], count(d$features), percent(d$share_above)),
                if (isTRUE(d$nested)) texts[["diag_d2_nested"]])
        },
        d3 = , d3_batch = {
            if (!identical(d$status, "ok")) {
                if (identical(d$reason_code, "ruv_factor_count_term_adds_nothing")) return(texts[["diag_d3_batch_nothing"]])
                return(sprintf(texts[["diag_not_computable"]], cli::ansi_strip(d$reason)))
            }
            key <- paste0("diag_d3_count", if (identical(id, "d3_batch")) {
                "_batch"
            } else if (isTRUE(context$technical_replicates)) {
                "_units"
            })
            approximate <- if (identical(context$scale, "tmm_log_cpm") || identical(context$route, "counts_model")) {
                texts[["diag_d3_approximate_counts"]]
            } else if (identical(context$stage, "before")) {
                texts[["diag_d3_approximate"]]
            }
            # VAL-668: after D3's count, on the two routes with a measured rate only (transcriptomics, DIA with limpa).
            rate <- if (identical(id, "d3") && !is.null(context$route)) RUV_DIAGNOSTICS_D3_NULL_RATE[context$route]
            c(if (d$k == 1L) texts[[paste0(key, "_one")]] else sprintf(texts[[key]], count(d$k)),
                if (length(rate) == 1L && !is.na(rate)) sprintf(texts[["diag_d3_count_caution"]], count(rate)),
                sprintf(texts[["diag_d3_pattern"]], count(d$patterns$pattern), percent(d$patterns$share),
                    percent(d$patterns$shuffled_mean), count(d$patterns$reached), count(d$permutations)),
                sprintf(texts[["diag_d3_rule"]], count(d$rule_threshold), count(d$permutations)),
                if (!is.na(d$noise)) sprintf(texts[["diag_d3_noise"]], ratio(d$noise), ratio(d$noise_shuffled)),
                if (!is.null(d$pairs)) sprintf(texts[["diag_d3_overlap"]], d$pairs$label, ratio(d$pairs$overlap)),
                if (!is.na(d$noise)) approximate,
                sprintf(texts[["diag_d3_basis"]], count(d$features_used), ruvDiagFormat(d$seed, "seed")),
                texts[["diag_d3_limit"]])
        },
        d4 = {
            as.character(unlist(lapply(names(d$columns), function(name) {
                column <- d$columns[[name]]
                label <- gsub("_", " ", name, fixed = TRUE)
                if (!identical(column$status, "ok")) {
                    missing <- identical(column$reason_code, "missing_values")
                    return(sprintf(texts[[if (missing) "diag_d4_missing" else "diag_d4_constant"]], label))
                }
                items <- sprintf(texts[["diag_d4_item"]], percent(column$shares), count(seq_along(column$shares)))
                c(sprintf(texts[["diag_d4"]], label, paste(items, collapse = "; ")),
                    ruvDiagLevelSentence(column$level, texts, label, "largest"))
            }), use.names = FALSE))
        },
        d5 = {
            if (identical(d$status, "no_list")) return(character(0))
            if (identical(d$status, "no_control_in_data")) return(sprintf(texts[["diag_d5_none_in_data"]], count(d$listed)))
            if (d$usable < 1L) return(sprintf(texts[["diag_d5_none_usable"]], count(d$found)))
            largest <- which.max(abs(d$pairs$median_difference))
            shift <- d$pairs$median_difference[[largest]]
            lower <- if (shift < 0) d$pairs$group_b[[largest]] else d$pairs$group_a[[largest]]
            c(sprintf(texts[["diag_d5"]], count(d$below), count(d$usable), percent(d$share)),
                ruvDiagLevelSentence(d$level, texts, "group", "share", within = FALSE),
                sprintf(texts[["diag_d5_shift"]], d$pairs$group_b[[largest]], d$pairs$group_a[[largest]], ratio(abs(shift)), lower),
                texts[["diag_d5_either"]], texts[["diag_d5_normalisation"]], texts[["diag_d5_unreached"]])
        },
        d6 = {
            if (!identical(d$status, "ok")) return(character(0))
            correlation <- function(x) ruvDiagFormat(x, "correlation")
            # Under KIT-313's check its own text reads the joint value; with one factor the joint value is that factor's.
            joint <- d$k > 1L && !isTRUE(d$first_pass_check)
            c(sprintf(texts[["diag_d6"]], count(d$factors$factor), correlation(d$factors$group), correlation(d$factors$group_reference)),
                if (isTRUE(d$batch_declared)) {
                    sprintf(texts[["diag_d6_batch"]], count(d$factors$factor), correlation(d$factors$batch),
                        correlation(d$factors$batch_reference))
                },
                if (joint) sprintf(texts[["diag_d6_joint"]], count(d$k), correlation(d$joint), correlation(d$joint_reference)))
        },
        d7 = {
            if (identical(d$status, "technical_replicates")) return(texts[["diag_d7_technical"]])
            if (identical(d$status, "not_computable")) return(texts[["diag_d7_not_computable"]])
            if (!identical(d$status, "ok")) return(character(0))
            pairs <- d$pairs
            if (nrow(pairs) > 15L) pairs <- pairs[order(-pairs$product)[1:15], , drop = FALSE]
            # KIT-314's batch designs: the terms are the batch, or the factors with the batch.
            of <- if (!isTRUE(d$batch_in_model)) "" else if (d$k > 0L) "_factors_batch" else "_batch"
            per_pair <- unlist(lapply(seq_len(nrow(pairs)), function(row) {
                pair <- pairs[row, ]
                c(if (pair$features > 0L) {
                    sprintf(texts[[paste0("diag_d7", of)]], pair$label, ratio(pair$product), ratio(d$noise), ratio(pair$overlap),
                        count(pair$features))
                },
                    if (!is.na(pair$reference)) sprintf(texts[["diag_d7_reference"]], ratio(pair$reference)),
                    if (!is.null(pair$layout) && !is.na(pair$layout)) sprintf(texts[["diag_d7_layout"]], ratio(pair$layout)),
                    sprintf(texts[["diag_d7_counts"]], count(pair$above_2), count(pair$above_5), count(pair$above_10), count(pair$lost)),
                    sprintf(texts[["diag_d7_moved"]], count(pair$moved), ratio(d$amount)))
            }), use.names = FALSE)
            c(per_pair, texts[[paste0("diag_d7_noise", of)]],
                if (!is.na(d$noise_shuffled)) sprintf(texts[["diag_d7_noise_shuffled"]], ratio(d$noise_shuffled)),
                texts[["diag_d7_limit"]], if (!is.null(context$route)) texts[[paste0("diag_d7_", context$route)]])
        },
        d8 = {
            if (identical(d$status, "outside_validated_size")) {
                return(sprintf(texts[["diag_d8_size"]], count(RUV_DIAGNOSTICS_D8_CONTROLS), count(RUV_DIAGNOSTICS_D8_MAX_K),
                    count(d$usable), count(d$k)))
            }
            if (identical(d$status, "not_computable")) return(sprintf(texts[["diag_d8_refused"]], d$reason))
            if (!identical(d$status, "ok")) return(character(0))
            c(sprintf(texts[["diag_d8"]], count(d$before$below), count(d$usable), percent(d$before$share), count(d$after$below),
                count(d$usable), percent(d$after$share)),
                ruvDiagLevelSentence(d$before$level, texts, "group", "share", within = FALSE),
                texts[["diag_d5_either"]], texts[["diag_d5_unreached"]], texts[["diag_d8_removal"]])
        },
        character(0))
}

# ------------------------------------------------------------------------------------------------------------------
# The plots: pure functions of the saved values.
# ------------------------------------------------------------------------------------------------------------------

#' A histogram of saved bin counts over 0 to 1 (D2's shares, D5's and D8's p-values), with the count expected in each
#' bin under the chance law when one is given.
#' @param bins The saved counts, a vector or a named list of vectors (one panel each).
#' @param expected The expected count per bin (same shape as `bins`), or NULL.
#' @param x_label,y_label,expected_label The axis titles and the name of the expected line.
#' @return A ggplot object.
#' @noRd
plotRuvDiagBins <- function(bins, expected = NULL, x_label, y_label, expected_label = NULL) {
    if (!is.list(bins)) bins <- list(bins)
    panels <- names(bins) %||% ""
    frame <- function(values) do.call(rbind, lapply(seq_along(bins), function(panel) {
        data.frame(panel = factor(panels[[panel]], levels = panels), mid = (seq_along(values[[panel]]) - 0.5) / length(values[[panel]]),
            count = as.numeric(values[[panel]]))
    }))
    plot <- ggplot2::ggplot(frame(bins), ggplot2::aes(x = .data$mid, y = .data$count)) +
        ggplot2::geom_col(width = 1 / length(bins[[1L]]), fill = "grey70", colour = "white") +
        ggplot2::labs(x = x_label, y = y_label) + ggplot2::theme_minimal()
    if (!is.null(expected)) {
        if (!is.list(expected)) expected <- list(expected)
        plot <- plot + ggplot2::geom_line(data = frame(expected), ggplot2::aes(linetype = expected_label), linewidth = 0.8) +
            ggplot2::labs(linetype = NULL) + ggplot2::theme(legend.position = "bottom")
    }
    if (length(bins) > 1L) plot <- plot + ggplot2::facet_wrap(ggplot2::vars(.data$panel))
    plot
}

#' D2's plot: the per-feature shares with the chance law of one feature, Beta(q/2, nu1/2), as the count expected per
#' bin (no curve under declared technical replicates).
#' @noRd
plotRuvDiagD2 <- function(d2, texts, technical_replicates = FALSE) {
    expected <- if (!isTRUE(technical_replicates)) sum(d2$bins) * diff(stats::pbeta(seq(0, 1, length.out = 21L), d2$q / 2, d2$nu1 / 2))
    plotRuvDiagBins(d2$bins, expected, texts[["diag_axis_share"]], texts[["diag_axis_features"]], texts[["diag_axis_expected"]])
}

#' The design column D4's plot is coloured by until the analyst picks one: the batch when declared, else the
#' technical-replicate unit when declared, else the group (`.group`).
#' @noRd
ruvDiagD4DefaultColour <- function(d4) {
    Find(function(name) name %in% names(d4$labels), c("batch", "technical_replicate_unit")) %||% ".group"
}

#' D4's plot: the samples on patterns 1 and 2 (groups removed), colour by a design column, shape by group.
#' @param colour_by The name of one of the saved label columns, `.group`, or NULL for the default.
#' @noRd
plotRuvDiagD4 <- function(d4, texts, colour_by = NULL) {
    colour_by <- colour_by %||% ruvDiagD4DefaultColour(d4)
    chosen <- if (isTRUE(colour_by %in% names(d4$labels))) colour_by
    data <- data.frame(pattern1 = d4$scores[, 1L], pattern2 = if (ncol(d4$scores) > 1L) d4$scores[, 2L] else 0, group = d4$group,
        colour = if (is.null(chosen)) d4$group else d4$labels[[chosen]])
    ggplot2::ggplot(data, ggplot2::aes(x = .data$pattern1, y = .data$pattern2, colour = .data$colour, shape = .data$group)) +
        ggplot2::geom_point(size = 3) +
        ggplot2::labs(x = sprintf(texts[["diag_axis_pattern"]], "1"), y = sprintf(texts[["diag_axis_pattern"]], "2"),
            colour = if (is.null(chosen)) texts[["diag_axis_group"]] else gsub("_", " ", chosen, fixed = TRUE),
            shape = texts[["diag_axis_group"]]) + ggplot2::theme_minimal()
}

#' D5's plot: the controls' p-values with the flat line (20 or more usable controls; no line under declared
#' technical replicates).
#' @noRd
plotRuvDiagD5 <- function(d5, texts, technical_replicates = FALSE) {
    expected <- if (!isTRUE(technical_replicates)) rep(sum(d5$bins) / length(d5$bins), length(d5$bins))
    plotRuvDiagBins(d5$bins, expected, texts[["diag_axis_p"]], texts[["diag_axis_controls"]], texts[["diag_axis_flat"]])
}

#' D6's plot: each factor's sample values by group, one panel per factor, colour by the batch when declared.
#' @noRd
plotRuvDiagD6 <- function(d6, texts) {
    k <- ncol(d6$scores)
    panels <- sprintf(texts[["diag_axis_factor"]], seq_len(k))
    data <- data.frame(panel = factor(rep(panels, each = nrow(d6$scores)), levels = panels), value = as.vector(d6$scores),
        group = rep(d6$group, k))
    batch <- d6$labels$batch
    if (!is.null(batch)) data$batch <- rep(batch, k)
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$group, y = .data$value)) +
        ggplot2::labs(x = texts[["diag_axis_group"]], y = texts[["diag_axis_factor_value"]]) +
        ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") + ggplot2::theme_minimal()
    if (is.null(batch)) return(plot + ggplot2::geom_point(size = 3, alpha = 0.7))
    plot + ggplot2::geom_point(ggplot2::aes(colour = .data$batch), size = 3, alpha = 0.7) + ggplot2::labs(colour = "batch")
}

#' D7's plot: per group pair one mark on a log2 axis, the median product, with the line at 1 (no change).
#' @noRd
plotRuvDiagD7 <- function(d7, texts) {
    pairs <- d7$pairs[!is.na(d7$pairs$product), , drop = FALSE]
    if (nrow(pairs) > 15L) pairs <- pairs[order(-pairs$product)[1:15], , drop = FALSE]
    pairs$label <- factor(pairs$label, levels = rev(pairs$label))
    pairs$log2_product <- log2(pairs$product)
    ggplot2::ggplot(pairs, ggplot2::aes(x = .data$log2_product, y = .data$label)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed") + ggplot2::geom_point(size = 3) +
        ggplot2::scale_x_continuous(labels = function(x) formatC(2^x, format = "f", digits = 2)) +
        ggplot2::labs(x = texts[["diag_axis_product"]], y = NULL) + ggplot2::theme_minimal()
}

#' D8's plot: the held-out controls' p-values before and after, side by side.
#' @noRd
plotRuvDiagD8 <- function(d8, texts) {
    bins <- stats::setNames(list(d8$before$bins, d8$after$bins), c(texts[["diag_axis_before"]], texts[["diag_axis_after"]]))
    plotRuvDiagBins(bins, NULL, texts[["diag_axis_p"]], texts[["diag_axis_controls"]])
}

# ------------------------------------------------------------------------------------------------------------------
# The section: what is shown for an assay row, its tags and its outputs.
# ------------------------------------------------------------------------------------------------------------------

#' The diagnostics in the order they are shown, and those with a plot.
#' @noRd
RUV_DIAGNOSTICS_SHOWN <- c("d1", "d2", "d3", "d3_batch", "d4", "d5", "d6", "d7", "d8")

#' What the section shows for one assay row: per diagnostic the saved value of the latest stage that holds it (the
#' values after a run replace those before it; ticket 3.2), with the stage and scale it belongs to.
#' @param state The tab's diagnostics, `list(before = list(cheap, shuffle), after = list(cheap, shuffle))` of products.
#' @param slot The assay row.
#' @return A named list by diagnostic: `list(value, stage, scale, technical_replicates)`; empty without a product.
#' @noRd
ruvDiagnosticsView <- function(state, slot = 1L) {
    view <- list()
    for (stage in c("before", "after")) for (part in c("cheap", "shuffle")) {
        product <- state[[stage]][[part]]
        if (is.null(product) || length(product$assays) < slot) next
        for (id in names(product$assays[[slot]])) {
            view[[id]] <- list(value = product$assays[[slot]][[id]], stage = stage, scale = product$scale$name,
                technical_replicates = isTRUE(product$technical_replicates), assay = names(product$assays)[[slot]])
        }
    }
    view[intersect(RUV_DIAGNOSTICS_SHOWN, names(view))]
}

#' Whether a diagnostic's saved value has a plot.
#' @noRd
ruvDiagnosticHasPlot <- function(id, d) {
    if (!identical(d$status, "ok")) return(FALSE)
    switch(id, d2 = TRUE, d3 = , d3_batch = is.list(d$estimate), d4 = TRUE, d5 = !is.null(d$bins), d6 = TRUE,
        d7 = any(!is.na(d$pairs$product)), d8 = TRUE, FALSE)
}

#' The plot of one diagnostic from its saved value.
#' @noRd
plotRuvDiagnostic <- function(id, entry, texts, colour_by = NULL) {
    d <- entry$value
    switch(id, d2 = plotRuvDiagD2(d, texts, entry$technical_replicates), d3 = , d3_batch = plotRuvFactorCount(d$estimate),
        d4 = plotRuvDiagD4(d, texts, colour_by), d5 = plotRuvDiagD5(d, texts, entry$technical_replicates),
        d6 = plotRuvDiagD6(d, texts), d7 = plotRuvDiagD7(d, texts), d8 = plotRuvDiagD8(d, texts))
}

#' The section's tags inside the RUV design section: a labelled region, its plots in a native disclosure that is open
#' by default, one output per assay row (static ids).
#' @param ns The module's namespace function.
#' @param design The norm group's `ruv_design`.
#' @param slots The tab's assay rows.
#' @return A tag.
#' @noRd
omicNormRuvDiagnosticsSection <- function(ns, design, slots = 1L) {
    texts <- design$tables[[1L]]$texts
    shiny::tags$section(class = "ruv-diagnostics", `aria-label` = texts[["diag_heading"]],
        shiny::tags$details(open = NA, shiny::tags$summary(shiny::tags$strong(texts[["diag_heading"]])),
            shiny::helpText(texts[["diag_head"]]),
            lapply(seq_len(slots %||% 1L), function(slot) shiny::uiOutput(ns(sprintf("ruv_diag_assay%d", slot))))))
}

#' The tags of one assay row: per shown diagnostic its heading, the caption of its stage, D1's table, the sentences,
#' the plot's slot, D4's colour choice and, for a D3 without values (above the size constant, or stopped at its time limit), the "Compute" control.
#' @param view The value of `ruvDiagnosticsView`.
#' @param ns The module's namespace function.
#' @param slot The assay row.
#' @param texts The texts table.
#' @param route The route's label of D7 (`unweighted`, `counts_model` or NULL).
#' @param titled Whether the row carries the assay's name (an omic with several rows).
#' @param colour_by The current colour choice of D4.
#' @param pending The stage whose shuffle part waits for "Compute" (a session without the managed worker), or NULL: the
#'   first row says so and holds the one control, and no row draws its own under D3.
#' @return A tag list, or NULL without a product and without a pending stage.
#' @noRd
ruvDiagnosticsAssayTags <- function(view, ns, slot, texts, route = NULL, titled = FALSE, colour_by = NULL, pending = NULL) {
    waiting <- if (!is.null(pending) && slot == 1L) shiny::tagList(shiny::tags$p(texts[["diag_compute_pending"]]),
        shiny::actionButton(ns("ruv_diag_compute"), texts[["diag_compute"]]))
    if (!length(view)) return(waiting)
    blocks <- lapply(names(view), function(id) {
        entry <- view[[id]]
        d <- entry$value
        sentences <- ruvDiagnosticSentences(id, d, texts, list(stage = entry$stage, scale = entry$scale,
            technical_replicates = entry$technical_replicates, route = route, batch_options = omicGuiRuvBatchOptionsEnabled()))
        if (!length(sentences)) return(NULL)
        caption <- if (identical(entry$stage, "after")) {
            # after a run of a batch design (D7 names it) the values are those before the batch is removed for plots
            texts[[if (isTRUE(view$d7$value$batch_in_model)) "diag_caption_after_batch" else "diag_caption_after"]]
        } else if (identical(entry$scale, "tmm_log_cpm")) {
            texts[["diag_caption_before_counts"]]
        } else {
            texts[["diag_caption_before"]]
        }
        shiny::tags$div(class = paste0("ruv-diagnostic ruv-diagnostic-", id),
            shiny::h5(texts[[paste0("diag_", id, "_heading")]]),
            if (!identical(id, "d1")) shiny::tags$p(class = "help-block", caption),
            if (identical(id, "d1") && identical(d$status, "ok")) ruvDiagnosticsLayoutTable(d, texts),
            lapply(sentences, shiny::tags$p),
            if (identical(id, "d3") && is.null(pending) && (d$status %||% "") %in% c("not_computed_size", "timed_out")) {
                shiny::actionButton(ns("ruv_diag_compute"), texts[["diag_compute"]])
            },
            if (identical(id, "d4") && identical(d$status, "ok") && slot == 1L) {
                shiny::selectInput(ns("ruv_diag_d4_colour"), texts[["diag_d4_colour"]],
                    choices = stats::setNames(c(".group", names(d$labels)),
                        c(texts[["diag_axis_group"]], gsub("_", " ", names(d$labels), fixed = TRUE))),
                    selected = colour_by %||% ruvDiagD4DefaultColour(d))
            },
            if (ruvDiagnosticHasPlot(id, d)) shiny::plotOutput(ns(sprintf("ruv_diag_%s_assay%d", id, slot)), height = "320px"))
    })
    shiny::tagList(waiting, if (titled) shiny::h4(sprintf(texts[["diag_assay"]], view[[1L]]$assay)), blocks)
}

#' D1's table: the number of samples of each group in each batch.
#' @noRd
ruvDiagnosticsLayoutTable <- function(d1, texts) {
    shiny::tags$table(class = "table table-condensed", style = "width: auto;",
        shiny::tags$thead(shiny::tags$tr(shiny::tags$th(scope = "col", texts[["diag_table_group"]]),
            lapply(colnames(d1$counts), function(batch) shiny::tags$th(scope = "col", batch)))),
        shiny::tags$tbody(lapply(seq_len(nrow(d1$counts)), function(row) shiny::tags$tr(
            shiny::tags$th(scope = "row", rownames(d1$counts)[[row]]),
            lapply(d1$counts[row, ], function(count) shiny::tags$td(formatRuvDiagnosticNumber(count, "count")))))))
}

#' The section's outputs: per assay row the tags, and per diagnostic with a plot one plot whose alternative text is
#' the diagnostic's sentences. They read `normData$ruv_diagnostics`, which the stage's requests fill.
#' @param input,output,session The module's.
#' @param normData The tab's state.
#' @param design The norm group's `ruv_design`.
#' @param slots The tab's assay rows.
#' @param route A function without arguments giving the route's label of D7, or NULL.
#' @return NULL, invisibly.
#' @noRd
registerOmicNormRuvDiagnosticsOutputs <- function(input, output, session, normData, design, slots = 1L, route = NULL) {
    texts <- design$tables[[1L]]$texts
    slots <- slots %||% 1L
    label <- function() if (is.function(route)) route()
    for (n in seq_len(slots)) local({
        slot <- n
        view <- shiny::reactive(ruvDiagnosticsView(normData$ruv_diagnostics, slot))
        output[[sprintf("ruv_diag_assay%d", slot)]] <- shiny::renderUI(ruvDiagnosticsAssayTags(view(), session$ns, slot, texts,
            route = label(), titled = slots > 1L, colour_by = shiny::isolate(input$ruv_diag_d4_colour),
            pending = normData$ruv_diagnostics_pending))
        for (name in setdiff(RUV_DIAGNOSTICS_SHOWN, "d1")) local({
            id <- name
            output[[sprintf("ruv_diag_%s_assay%d", id, slot)]] <- shiny::renderPlot({
                entry <- view()[[id]]
                shiny::req(!is.null(entry), ruvDiagnosticHasPlot(id, entry$value))
                plotRuvDiagnostic(id, entry, texts, input$ruv_diag_d4_colour)
            }, alt = shiny::reactive({
                entry <- view()[[id]]
                if (is.null(entry)) return("")
                paste(ruvDiagnosticSentences(id, entry$value, texts, list(stage = entry$stage, scale = entry$scale,
                    technical_replicates = entry$technical_replicates, route = label())), collapse = " ")
            }))
        })
    })
    invisible(NULL)
}

#' The route's label of D7: limpa's test uses precision weights and the transcriptomics test a count model, which the
#' two plain fits do not reproduce (ticket 3.5).
#' @param manager The bus's state manager.
#' @return `unweighted`, `counts_model` or NULL.
#' @noRd
ruvDiagnosticsRouteLabel <- function(manager) {
    if (!is.environment(manager)) return(NULL)
    if (identical(manager$workflow_type, "DIA_LIMPA")) return("unweighted")
    if (identical(manager$.context$omic_type, "transcriptomics")) "counts_model"
}

# ------------------------------------------------------------------------------------------------------------------
# The requests (ticket 3.7): the same triggers under a managed session and in process, no button for the automatic set.
# ------------------------------------------------------------------------------------------------------------------

#' Whether the head is a state before any normalisation of the tab: going back through the history, a Reset is met
#' before any step of a run (or neither is met). The before stage is computed for such a head only.
#' @param manager The session's state owner.
#' @param prefix The binding's prefix.
#' @noRd
ruvDiagnosticsBeforeApplies <- function(manager, prefix) {
    snapshot <- manager$.context$snapshot
    run <- paste0(prefix, c("_itsd_normalisation", "_log2", "_between_sample_normalisation", "_ruv", "_ruvs"))
    for (state in rev(as.character(unlist(snapshot$state_history)))) {
        operation <- snapshot$step_provenance[[state]]$operation %||% ""
        if (identical(operation, paste0(prefix, "_reset"))) return(TRUE)
        if (operation %in% run) return(FALSE)
    }
    TRUE
}

#' The products the head holds for states of its history (`acceptRuvDiagnosticsProduct`), as the section reads them:
#' what a restored project shows without computing anything again.
#' @param manager The session's state owner.
#' @return `list(before = list(cheap, shuffle), after = list(cheap, shuffle))` of products; absent ones are left out.
#' @noRd
readRuvDiagnosticsOfHead <- function(manager) {
    snapshot <- manager$.context$snapshot
    state <- list()
    for (stage in names(snapshot$ruv_diagnostics)) for (part in names(snapshot$ruv_diagnostics[[stage]])) {
        entry <- snapshot$ruv_diagnostics[[stage]][[part]]
        if (!workflowRecordExportIsCurrent(snapshot, entry)) next
        state[[stage]][[part]] <- withWorkflowStateScope(manager, function() resolveWorkflowStateValue(manager$.context, entry$reference))
    }
    state
}

#' Request the diagnostics of one stage: the cheap part, then the shuffles, so that the cheap ones are shown first.
#' Under a managed session they are the worker's actions, queued behind what runs; in process they are computed here.
#' Each delivery accepts the product on the head and gives it to the section. A failure is logged and stops nothing.
#' A request that another action's failure dropped from the queue leaves the head unmarked (`ruv_diagnostics_head`).
#' @param stage `before` or `after`.
#' @param route `list(operation, runner, in_process, offset, busy_text)`: the action's registered name, a function giving
#'   the omic's managed runner or NULL, a function `(parameters)` running the action in process and giving its display,
#'   the panel's log2 offset and the notice of a blocking compute.
#' @param workflowData The bus (`state_manager`, `ruv_control_list`).
#' @param normData The tab's state.
#' @param addLog The tab's log.
#' @param parts The parts to request.
#' @param requested Whether the analyst asked (no size limit, no automatic deadline).
#' @return Whether anything was requested, invisibly.
#' @details Without a runner (KIT-321) an automatic request computes the cheap part only and records the stage whose
#'   shuffle part is skipped (`normData$ruv_diagnostics_pending`); the analyst's request computes the parts asked for
#'   after a notice that the browser has received first (`route$busy_text`), and clears the stage when a shuffle part is
#'   delivered.
#' @noRd
requestOmicNormRuvDiagnostics <- function(stage, route, workflowData, normData, addLog, parts = c("cheap", "shuffle"),
    requested = FALSE) {
    manager <- shiny::isolate(workflowData$state_manager)
    if (!inherits(manager, "DIAStateAdapter")) return(invisible(FALSE))
    listed <- shiny::isolate(workflowData$ruv_control_list)
    request <- function(part) list(stage = stage, part = part, requested = requested,
        control_ids = if (length(listed)) as.character(listed), offset = route$offset %||% 0)
    not_computed <- function(text) addLog(paste("RUV diagnostics not computed:", text))
    deliver <- function(display) {
        if (!is.null(display$message)) return(not_computed(display$message))
        product <- acceptRuvDiagnosticsProduct(manager, display)
        state <- shiny::isolate(normData$ruv_diagnostics) %||% list()
        state[[product$stage]][[product$part]] <- product
        normData$ruv_diagnostics <- state
    }
    failed <- function(error) not_computed(conditionMessage(error))
    # Dropped before they started by another action's failure, which the step has told (implementation audit I-08): the
    # head is no longer marked as requested, so the tab asks again where it asks on entry.
    dropped <- function() normData$ruv_diagnostics_head <- NULL
    runner <- route$runner()
    if (!is.null(runner)) {
        runner$run(lapply(parts, function(part) omicsManagedProduct(route$operation, request(part),
            function(result) deliver(result$display))), failed = failed, dropped = dropped)
        return(invisible(TRUE))
    }
    compute <- function(parts) for (part in parts) tryCatch({
        display <- route$in_process(request(part))
        deliver(display)
        if (identical(part, "shuffle") && is.null(display$message)) normData$ruv_diagnostics_pending <- NULL
    }, error = failed)
    if (!requested) {
        if ("shuffle" %in% parts) normData$ruv_diagnostics_pending <- stage
        compute(intersect(parts, "cheap"))
        return(invisible(TRUE))
    }
    domain <- shiny::getDefaultReactiveDomain()
    if (is.null(domain)) {
        compute(parts)
    } else {
        remove <- ruvDiagnosticsNotice(route$busy_text)
        # a flushed callback runs outside any reactive context, where the log's read of the tab's state would fail
        domain$onFlushed(function() {
            on.exit(remove())
            shiny::isolate(compute(parts))
        }, once = TRUE)
    }
    invisible(TRUE)
}

#' The notice of a compute that blocks the session, and the function that removes it.
#' @param text The notice.
#' @param session The session, taken now because the flush that computes has no default domain.
#' @return A function without arguments that removes the notice.
#' @noRd
ruvDiagnosticsNotice <- function(text, session = shiny::getDefaultReactiveDomain()) {
    id <- shiny::showNotification(text, id = "ruv_diag_busy", duration = NULL, type = "message", session = session)
    function() shiny::removeNotification(id, session = session)
}

#' The stage the analyst's "Compute" asks for: with a runner the stage the tab shows (after a run, `after`); without one
#' (KIT-321) the stage left pending, and NULL when that stage's shuffle product already holds a D3 for every assay (a
#' press queued while the session computed finds nothing to do).
#' @param normData The tab's state.
#' @param runner The omic's managed runner, or NULL.
#' @return `before` or `after`, or NULL.
#' @noRd
ruvDiagnosticsComputeStage <- function(normData, runner) {
    state <- shiny::isolate(normData$ruv_diagnostics)
    shown <- if (length(state$after)) "after" else "before"
    if (!is.null(runner)) return(shown)
    stage <- shiny::isolate(normData$ruv_diagnostics_pending) %||% shown
    assays <- state[[stage]]$shuffle$assays
    computed <- length(assays) > 0L && all(vapply(assays, function(assay) !(assay$d3$status %||% "") %in%
        c("not_computed_size", "timed_out", ""), logical(1L)))
    if (computed) NULL else stage
}

#' Whether the shuffle part of the stage the tab requests for this head is pending in a session without a runner, from
#' the products the head holds (KIT-321): its cheap part is held and its shuffle part is not. A returning tab and a
#' restored project offer "Compute" for it as a fresh one does. Only the stage the tab requests for this head is asked
#' about: the before stage is computed for a head before any run only (`ruvDiagnosticsBeforeApplies`).
#' @param held The value of `readRuvDiagnosticsOfHead`.
#' @param runner The omic's managed runner, or NULL.
#' @param stage The stage the tab requests for this head, `before` or `after`.
#' @return `stage`, or NULL.
#' @noRd
ruvDiagnosticsPendingStage <- function(held, runner, stage) {
    if (is.null(runner) && !is.null(held[[stage]]$cheap) && is.null(held[[stage]]$shuffle)) stage
}

#' The section's requests for the omics of the shared frame: the before stage on entry to the tab, once per head state
#' (a restored project first shows what its head holds); the after stage when a run has finished (`normData$ruv_run_finished`,
#' which the run's completion advances); and the analyst's "Compute" for an estimate too large to compute automatically.
#' @param input The module's input.
#' @param selectedTab The reactive of the selected tab, or NULL.
#' @param workflowData,experimentPaths,normData,addLog The tab's.
#' @param config The omic's GUI configuration.
#' @return NULL, invisibly.
#' @noRd
registerOmicNormRuvDiagnosticsRequests <- function(input, selectedTab, workflowData, experimentPaths, normData, addLog, config) {
    binding <- config$binding$binding
    if (!omicGuiRuvDesignEnabled(binding$omic_type)) return(invisible(NULL))
    route <- list(operation = paste0(binding$prefix, "_ruv_diagnostics"),
        runner = function() workflowOmicsManagedActions(binding$omic_type),
        in_process = function(parameters) runWorkflowOmicsPublicationInProcess(binding, shiny::isolate(workflowData$state_manager),
            paste0(binding$prefix, "_ruv_diagnostics"), parameters, experimentPaths),
        offset = config$norm$panels$log2$offset %||% 0,
        busy_text = omicGuiRuvTexts(omicsDesignControlListFeatures(binding$omic_type))[["diag_computing"]])
    if (!is.null(selectedTab)) shiny::observeEvent(selectedTab(), {
        manager <- workflowData$state_manager
        if (!identical(selectedTab(), "norm") || !inherits(manager, "DIAStateAdapter")) return(invisible(NULL))
        current <- tryCatch(config$binding$read_metadata(manager), error = function(e) NULL)
        head <- getWorkflowStateReference(manager)
        if (is.null(current) || !identical(current$class, binding$class) || is.null(head)) return(invisible(NULL))
        if (identical(shiny::isolate(normData$ruv_diagnostics_head), head$entity_id)) return(invisible(NULL))
        normData$ruv_diagnostics_head <- head$entity_id
        held <- readRuvDiagnosticsOfHead(manager)
        normData$ruv_diagnostics <- held
        before <- ruvDiagnosticsBeforeApplies(manager, binding$prefix)
        normData$ruv_diagnostics_pending <- ruvDiagnosticsPendingStage(held, route$runner(), if (before) "before" else "after")
        if (before && !identical(held$before$cheap$state, head$entity_id)) {
            requestOmicNormRuvDiagnostics("before", route, workflowData, normData, addLog)
        }
    }, ignoreInit = FALSE)
    shiny::observeEvent(normData$ruv_run_finished, {
        state <- shiny::isolate(normData$ruv_diagnostics) %||% list()
        state$after <- NULL
        normData$ruv_diagnostics <- state
        requestOmicNormRuvDiagnostics("after", route, workflowData, normData, addLog)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$ruv_diag_compute, {
        stage <- ruvDiagnosticsComputeStage(normData, route$runner())
        if (is.null(stage)) return(invisible(NULL))
        requestOmicNormRuvDiagnostics(stage, route, workflowData, normData, addLog, parts = "shuffle", requested = TRUE)
    }, ignoreInit = TRUE)
    invisible(NULL)
}

#' The section's requests on the proteomics routes, from the state of the head (every commit advances
#' `state_update_trigger`): while the tab is shown, the before stage for the head while no RUV step has run, and the after
#' stage for the state a RUV step committed, each once per state (a restored project first shows what its head holds);
#' and the analyst's "Compute". Under a managed session the requests are the worker's alone: nothing is computed in
#' this process (on-disk audit F-01). While another module's action holds the application the runner cannot queue
#' behind it, so nothing is requested and the request is made once the application is free. The in-process route is
#' the unmanaged session's.
#' @param input The module's input.
#' @param selectedTab The reactive of the selected tab, or NULL.
#' @param workflowData,normData The tab's.
#' @param addLog The tab's log.
#' @return NULL, invisibly.
#' @noRd
registerProtNormRuvDiagnosticsRequests <- function(input, selectedTab, workflowData, normData, addLog) {
    if (!omicGuiRuvDesignEnabled("proteomics")) return(invisible(NULL))
    operation <- "normalization-ruv-diagnostics"
    # Whether another module's action holds the application of a managed session.
    held <- function() {
        runner <- workflowOmicsManagedActions("proteomics")
        application <- workflowSessionApplication(shiny::getDefaultReactiveDomain())
        !is.null(runner) && !is.null(application$active) && is.null(shiny::isolate(runner$step$active()))
    }
    route <- list(operation = operation, offset = 0, runner = function() workflowOmicsManagedActions("proteomics"),
        busy_text = omicGuiRuvTexts("proteins")[["diag_computing"]],
        in_process = function(parameters) {
            manager <- shiny::isolate(workflowData$state_manager)
            withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager, list(operation = operation,
                parameters = parameters, input_references = list(state = getWorkflowStateReference(manager))), NULL)$display)
        })
    states <- c("protein_replicate_filtered", "peptide_count_filtered", "normalized", "ruv_corrected", "correlation_filtered", "ruv_covariates")
    shiny::observe({
        workflowData$state_update_trigger
        tab <- if (is.function(selectedTab)) selectedTab()
        manager <- workflowData$state_manager
        if (identical(tab, "normalization") && held()) {
            shiny::invalidateLater(500)
            return(invisible(NULL))
        }
        shiny::isolate({
            if (!identical(tab, "normalization") || !inherits(manager, "DIAStateAdapter") ||
                !isTRUE(manager$current_state %in% states)) return(invisible(NULL))
            ran <- diaRuvDiagnosticsRunState(manager)
            stage <- if (is.null(ran)) "before" else "after"
            target <- ran %||% getWorkflowStateReference(manager)
            key <- paste(stage, target$entity_id)
            if (is.null(target) || identical(normData$ruv_diagnostics_head, key)) return(invisible(NULL))
            normData$ruv_diagnostics_head <- key
            held <- readRuvDiagnosticsOfHead(manager)
            normData$ruv_diagnostics <- held
            normData$ruv_diagnostics_pending <- ruvDiagnosticsPendingStage(held, route$runner(), stage)
            if (!identical(held[[stage]]$cheap$state, target$entity_id)) {
                requestOmicNormRuvDiagnostics(stage, route, workflowData, normData, addLog)
            }
        })
    })
    compute <- shiny::reactiveVal(FALSE)                  # the analyst's "Compute", until it is requested
    shiny::observeEvent(input$ruv_diag_compute, compute(TRUE), ignoreInit = TRUE)
    shiny::observe({
        if (!isTRUE(compute())) return(invisible(NULL))
        if (held()) {
            shiny::invalidateLater(500)
            return(invisible(NULL))
        }
        compute(FALSE)
        shiny::isolate({
            stage <- ruvDiagnosticsComputeStage(normData, route$runner())
            if (is.null(stage)) return(invisible(NULL))
            requestOmicNormRuvDiagnostics(stage, route, workflowData, normData, addLog, parts = "shuffle", requested = TRUE)
        })
    })
    invisible(NULL)
}

# KIT-341 (VAL-834): the sample quality check of the transcriptomics, metabolomics and lipidomics QC tabs. The measures,
# the sample-sample correlation and the outlier flag are computed from the head state read for the action; the flag only
# marks, and nothing is removed unless the user chooses samples. The removal is a declared whole-matrix step
# (`<prefix>_sample_removal`) that the record and the replay carry like every other step: the chosen samples leave
# every assay and the design, so later steps read the smaller design (the model of the correlation filter,
# `omicsCorrelationFilterWithinAssay`, which also removes samples from the assays and the design).

#' The numbers the sample check reads from a state: one genes-or-features by samples matrix per assay (the design's
#' samples, in the design's order; a sample an assay lacks is NA there), the samples and their groups.
#' @param binding The omic's declaration binding.
#' @param object The omic's state (transcriptomics, lipidomics or metabolomics).
#' @return `list(matrices, samples, groups, counts, noun)`; `counts` is TRUE for transcriptomics (read counts).
#' @noRd
omicsSampleQcInputs <- function(binding, object) {
    design <- as.data.frame(object@design_matrix)
    samples <- as.character(design[[object@sample_id]])
    tables <- methods::slot(object, binding$data_slot)
    if (is.null(names(tables))) names(tables) <- paste0("Assay_", seq_along(tables))
    matrices <- lapply(tables, function(table) {
        table <- as.data.frame(table)
        values <- matrix(NA_real_, nrow(table), length(samples), dimnames = list(NULL, samples))
        present <- intersect(samples, names(table))
        if (length(present)) values[, present] <- as.matrix(table[, present, drop = FALSE])
        values
    })
    groups <- if (object@group_id %in% names(design)) as.character(design[[object@group_id]]) else rep(NA_character_, length(samples))
    list(matrices = matrices, samples = samples, groups = stats::setNames(groups, samples),
        counts = identical(binding$omic_type, "transcriptomics"), noun = binding$feature_noun)
}

#' The per-sample measures: for read counts the library size (total counts), the genes detected (count above 0) and the
#' share of zero counts; for intensities the features detected (a value that is neither missing nor 0, as the QC tabs
#' count) and the share missing. One set per assay when there are several.
#' @param inputs `omicsSampleQcInputs()`.
#' @return A data frame with one row per sample: `Sample`, `Group` and the measures.
#' @noRd
omicsSampleQcMeasures <- function(inputs) {
    table <- data.frame(Sample = inputs$samples, Group = unname(inputs$groups[inputs$samples]), stringsAsFactors = FALSE)
    noun <- paste0(toupper(substr(inputs$noun, 1L, 1L)), substring(inputs$noun, 2L), "s")
    for (assay in names(inputs$matrices)) {
        values <- inputs$matrices[[assay]]
        suffix <- if (length(inputs$matrices) > 1L) paste0(" (", assay, ")") else ""
        if (inputs$counts) {
            table[[paste0("Library size", suffix)]] <- unname(colSums(values))
            table[[paste0(noun, " detected", suffix)]] <- unname(colSums(values > 0))
            table[[paste0("Zero counts (%)", suffix)]] <- unname(round(100 * colMeans(values == 0), 1))
        } else {
            missing <- is.na(values) | values == 0
            table[[paste0(noun, " detected", suffix)]] <- unname(colSums(!missing))
            table[[paste0("Missing (%)", suffix)]] <- unname(round(100 * colMeans(missing), 1))
        }
    }
    table
}

#' The sample-sample Pearson correlation, one matrix per assay. Read counts: log2 counts per million
#' (`edgeR::cpm(log = TRUE, prior.count = 2)`) of the genes with a count above 0 in at least one sample. Intensities: log2
#' of the positive values (a missing value or 0 is not used). Each pair of samples uses the features measured in both.
#' @param inputs `omicsSampleQcInputs()`.
#' @return A named list with one samples-by-samples matrix per assay (NA where a pair has too few shared values).
#' @noRd
omicsSampleQcCorrelation <- function(inputs) {
    lapply(inputs$matrices, function(values) {
        samples <- colnames(values)
        empty <- matrix(NA_real_, length(samples), length(samples), dimnames = list(samples, samples))
        if (inputs$counts) {
            values <- values[rowSums(values > 0, na.rm = TRUE) > 0, , drop = FALSE]
            usable <- colSums(values, na.rm = TRUE) > 0
            if (!nrow(values) || sum(usable) < 2L) return(empty)
            logged <- matrix(NA_real_, nrow(values), length(samples), dimnames = list(NULL, samples))
            logged[, usable] <- edgeR::cpm(values[, usable, drop = FALSE], log = TRUE, prior.count = 2)
        } else {
            values[!is.na(values) & values <= 0] <- NA_real_
            logged <- log2(values)
            if (!nrow(logged)) return(empty)
        }
        suppressWarnings(stats::cor(logged, use = "pairwise.complete.obs"))
    })
}

#' The outlier flag: a sample is flagged when its median correlation with the other samples is below the Tukey lower
#' fence (first quartile minus 1.5 times the interquartile range) of all the samples' median correlations. It needs at
#' least 4 samples with a median; with fewer, nothing is flagged. The flag only marks; it removes nothing.
#' @param correlation `omicsSampleQcCorrelation()`.
#' @return `list(median_correlation, fence, flagged)`: the medians named by sample, the fence (NA when not computed) and
#'   the flagged samples.
#' @noRd
omicsSampleQcOutliers <- function(correlation) {
    samples <- colnames(correlation)
    n <- length(samples)
    medians <- vapply(seq_len(n), function(i) {
        if (n > 1L) stats::median(correlation[i, -i], na.rm = TRUE) else NA_real_
    }, numeric(1))
    names(medians) <- samples
    known <- medians[!is.na(medians)]
    fence <- NA_real_
    if (length(known) >= 4L) {
        quartiles <- stats::quantile(known, c(0.25, 0.75), names = FALSE)
        fence <- quartiles[[1L]] - 1.5 * (quartiles[[2L]] - quartiles[[1L]])
    }
    list(median_correlation = medians, fence = fence, flagged = samples[!is.na(medians) & !is.na(fence) & medians < fence])
}

#' The outlier flag over the assays: each assay has its own medians and fence, and a sample is flagged when it is an
#' outlier in any assay; the assays it is flagged in are named.
#' @param correlations `omicsSampleQcCorrelation()`.
#' @return `list(median_correlation, fence, flagged, flagged_assays, per_assay)`: the medians (a matrix, samples by
#'   assay), the fence per assay, the flagged samples, the assays each is flagged in, and each assay's own result.
#' @noRd
omicsSampleQcFlags <- function(correlations) {
    per_assay <- lapply(correlations, omicsSampleQcOutliers)
    samples <- colnames(correlations[[1L]])
    medians <- vapply(per_assay, function(one) unname(one$median_correlation[samples]), numeric(length(samples)))
    medians <- matrix(medians, length(samples), length(per_assay), dimnames = list(samples, names(per_assay)))
    flagged_assays <- lapply(stats::setNames(samples, samples), function(sample)
        names(per_assay)[vapply(per_assay, function(one) sample %in% one$flagged, logical(1))])
    flagged_assays <- flagged_assays[lengths(flagged_assays) > 0L]
    list(median_correlation = medians, fence = vapply(per_assay, function(one) one$fence, numeric(1)),
        flagged = samples[samples %in% names(flagged_assays)], flagged_assays = flagged_assays, per_assay = per_assay)
}

#' What the sample tab shows for a state: the measures with the median correlation (per assay) and the flag, the
#' correlation matrices and the outlier result.
#' @param binding The omic's declaration binding.
#' @param object The omic's state.
#' @return `list(table, correlation, groups, outliers)`.
#' @noRd
omicsSampleQcSummary <- function(binding, object) {
    inputs <- omicsSampleQcInputs(binding, object)
    correlation <- omicsSampleQcCorrelation(inputs)
    outliers <- omicsSampleQcFlags(correlation)
    table <- omicsSampleQcMeasures(inputs)
    several <- length(correlation) > 1L
    for (assay in names(correlation)) {
        table[[paste0("Median correlation", if (several) paste0(" (", assay, ")") else "")]] <-
            round(unname(outliers$median_correlation[table$Sample, assay]), 3)
    }
    table[["Flagged"]] <- vapply(table$Sample, function(sample) {
        assays <- outliers$flagged_assays[[sample]]
        if (!length(assays)) "" else if (several) sprintf("Check (%s)", paste(assays, collapse = ", ")) else "Check"
    }, "")
    list(table = table, correlation = correlation, groups = inputs$groups, outliers = outliers)
}

#' The sample-sample correlation as a heat map, the samples ordered by group and labelled with it.
#' @param correlation `omicsSampleQcCorrelation()` (one panel per assay when there are several).
#' @param groups The samples' groups, named by sample.
#' @return A ggplot.
#' @noRd
omicsSampleQcHeatmap <- function(correlation, groups) {
    if (is.matrix(correlation)) correlation <- list(correlation)
    samples <- colnames(correlation[[1L]])
    group <- ifelse(is.na(groups[samples]), "no group", groups[samples])
    ordered <- samples[order(group, samples)]
    labels <- paste0(ordered, " [", ifelse(is.na(groups[ordered]), "no group", groups[ordered]), "]")
    grid <- expand.grid(x = seq_along(ordered), y = seq_along(ordered))
    long <- do.call(rbind, lapply(seq_along(correlation), function(i) data.frame(assay = names(correlation)[[i]] %||% "",
        x = factor(labels[grid$x], levels = labels), y = factor(labels[grid$y], levels = rev(labels)),
        correlation = correlation[[i]][cbind(ordered[grid$x], ordered[grid$y])])))
    plot <- ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$correlation)) + ggplot2::geom_tile() +
        ggplot2::scale_fill_viridis_c(name = "Correlation", na.value = "grey85") +
        ggplot2::labs(x = NULL, y = NULL, title = "Sample-to-sample correlation (log2 scale)") + ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
    if (length(correlation) > 1L) plot <- plot + ggplot2::facet_wrap(ggplot2::vars(.data$assay))
    plot
}

#' Why removing `samples` is refused, or NULL: the one rule of the removal itself and of the page's button.
#' @param omic_type The omic. @param design The design. @param sample_id,group_id Its columns.
#' @param samples The samples to remove.
#' @noRd
omicsSampleRemovalRefusal <- function(omic_type, design, sample_id, group_id, samples) {
    samples <- sort(unique(as.character(samples)))
    present <- as.character(design[[sample_id]])
    if (!length(samples)) return("No sample was chosen for removal.")
    unknown <- setdiff(samples, present)
    if (length(unknown)) return(sprintf("These samples are not in the design: %s.", paste(unknown, collapse = ", ")))
    if (!length(setdiff(present, samples))) return("At least one sample must stay.")
    if (!group_id %in% names(design)) return(NULL)
    groups <- as.character(design[[group_id]])
    emptied <- setdiff(unique(groups[!is.na(groups)]), unique(groups[!present %in% samples & !is.na(groups)]))
    if (length(emptied)) return(sprintf("Removing these samples would leave no sample in the group %s, and its comparisons could not be made.",
        paste(emptied, collapse = ", ")))
    # KIT-128 (trxDesignCheck): the transcriptomics design needs two biological units in every group (RUVs and RUVIII need
    # replicates); a transcriptomics state has one sample per unit, because the design step sums technical replicates.
    if (identical(omic_type, "transcriptomics")) {
        left <- table(groups[!present %in% samples & !is.na(groups)])
        small <- names(left)[left < 2L & names(left) %in% unique(groups[present %in% samples])]
        if (length(small)) return(sprintf("Removing these samples would leave fewer than two samples in the group %s; the analysis needs at least two in every group.",
            paste(small, collapse = ", ")))
    }
    NULL
}

#' Remove the chosen samples from every assay and from the design.
#' Refused (class `omics_sample_removal_invalid`) when no sample is chosen, a sample is not in the design, no sample would
#' stay, or a group would be left with no sample (its comparisons could not be made). The removal is recorded in
#' `args$sample_removals` (the sample, named, with its group) and the last call's in `args$sample_removal_last`.
#' A transcriptomics removal is also refused when a group would keep fewer than two samples (KIT-128).
#' @param binding The omic's declaration binding.
#' @param object The omic's state.
#' @param samples The samples to remove.
#' @return The state without those samples.
#' @noRd
omicsSampleRemovalApply <- function(binding, object, samples) {
    samples <- sort(unique(as.character(samples)))
    refuse <- function(message) rlang::abort(message, class = "omics_sample_removal_invalid")
    design <- object@design_matrix
    present <- as.character(design[[object@sample_id]])
    refusal <- omicsSampleRemovalRefusal(binding$omic_type, design, object@sample_id, object@group_id, samples)
    if (!is.null(refusal)) refuse(refusal)
    groups <- if (object@group_id %in% names(design)) as.character(design[[object@group_id]]) else rep(NA_character_, length(present))
    methods::slot(object, binding$data_slot) <- lapply(methods::slot(object, binding$data_slot), function(table) {
        table[, setdiff(names(table), samples), drop = FALSE]
    })
    kept <- design[!present %in% samples, , drop = FALSE]
    rownames(kept) <- NULL
    object@design_matrix <- kept
    # The record names each removed sample with its group (the methods text states them).
    removed_groups <- stats::setNames(ifelse(is.na(groups[match(samples, present)]), "", groups[match(samples, present)]), samples)
    object@args$sample_removal_last <- removed_groups
    previous <- object@args$sample_removals
    object@args$sample_removals <- c(previous[setdiff(names(previous), samples)], removed_groups)
    object
}

#' The sample removal as a declared step: whole matrix, one declared parameter (`samples`, the user's choice).
#' @noRd
omicsSampleRemovalOperation <- function(binding) {
    label <- paste0(binding$prefix, "-samples-removed")
    newOmicsOperation(binding, paste0(binding$prefix, "_sample_removal"), "whole_matrix", parameters = "samples",
        product_type = paste0(binding$prefix, ".sample_removal_result"),
        kernel = function(object, parameters, store) {
            samples <- sort(unique(as.character(parameters$samples)))
            removed <- omicsSampleRemovalApply(binding, object, samples)
            list(final = store$checkpoint(removed, label), removed = samples,
                remaining = as.character(removed@design_matrix[[removed@sample_id]]))
        })
}

#' The sample removal's tab step: the chosen samples, the state name and the description for the commit.
#' @noRd
omicsSampleRemovalStep <- function(binding, samples, description = NULL, state_name = NULL) {
    samples <- sort(unique(as.character(samples)))
    parameters <- list()
    parameters["samples"] <- list(samples)
    list(operation = paste0(binding$prefix, "_sample_removal"), parameters = parameters,
        state_name = state_name %||% paste0(binding$prefix, "_samples_removed"),
        description = description %||% sprintf("Removed %d sample(s) chosen in the sample quality check: %s", length(samples),
            paste(samples, collapse = ", ")))
}

#' @noRd
runWorkflowOmicsReferenceSampleRemoval <- function(binding, manager, samples, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    runWorkflowOmicsReferenceStep(manager, omicsSampleRemovalStep(binding, samples, description, state_name), config, hydrate = hydrate)
}

#' The sample removal step's realised outcomes for the record: the samples this removal took out and their groups, in the
#' same order (the methods text states them). Nothing for another step.
#' @param binding The omic's binding.
#' @param operation The step's operation.
#' @param record The state's record.
#' @param outcomes The outcomes every step has.
#' @noRd
omicsSampleRemovalRecordOutcomes <- function(binding, operation, record, outcomes) {
    if (!identical(operation, paste0(binding$prefix, "_sample_removal"))) return(outcomes)
    last <- record$data$slots$args$sample_removal_last
    if (length(last)) {
        outcomes$sample_removal_samples <- as.character(names(last))
        outcomes$sample_removal_groups <- as.character(unname(last))
    }
    outcomes
}

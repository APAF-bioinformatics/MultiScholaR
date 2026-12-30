#' Share of variance each component explains, over the observed cells (KIT-333, VAL-820)
#' @description With missing cells the stored proportion of `pcaWithMissing` (and of mixOmics, which it reproduces) divides
#'   the component's variance, summed over every sample's score (a missing cell counts as 0 in the projection), by a total
#'   summed over the observed cells only. The two sums run over different values, so the ratio can pass 1 (HYE100: 102%).
#'   Here the numerator and the denominator are taken over the same cells. The share of component h is the fall in the sum
#'   of squares of the observed cells of the centred matrix when the rank-one fit `t_h w_h'` is removed, divided by the sum
#'   of squares of all observed cells. This is the quantity NIPALS minimises (a least-squares fit over the observed cells,
#'   each score the regression of the sample's observed cells on the loading), so the shares are never negative and add up
#'   to at most 1. With no missing cell it equals the stored proportion. The components and the stored proportions are not
#'   changed.
#' @param pca.res The result of `pcaWithMissing` or `mixOmics::pca` (fields `X`, `loadings$X`, `prop_expl_var$X`).
#' @return Named numeric vector of proportions (0 to 1), one per component.
#' @noRd
pcaShareOfVariance <- function(pca.res) {
  stored <- pca.res$prop_expl_var$X
  centred <- pca.res$X
  loadings <- pca.res$loadings$X
  if (is.null(centred) || is.null(loadings) || !anyNA(centred)) {
    return(stored)
  }
  observed <- !is.na(centred)
  observed_01 <- observed * 1
  residual <- centred
  total <- sum(centred^2, na.rm = TRUE)
  shares <- stats::setNames(numeric(ncol(loadings)), names(stored)[seq_len(ncol(loadings))])
  for (h in seq_len(ncol(loadings))) {
    w <- loadings[, h]
    residual_0 <- residual
    residual_0[!observed] <- 0
    t <- drop(residual_0 %*% w) / drop(observed_01 %*% w^2)
    before <- sum(residual^2, na.rm = TRUE)
    residual <- residual - tcrossprod(t, w)
    shares[h] <- (before - sum(residual^2, na.rm = TRUE)) / total
  }
  shares
}

#' The percentage of variance a component explains, as an axis label number
#' @param proportion Proportion explained (0 to 1).
#' @return Whole percent.
#' @noRd
formatPcaPercentExplained <- function(proportion) {
  round(proportion * 100, 0)
}

#' S-11: below this number of features the PCA uses all of them, else the `cv_percentile` selection.
#' @noRd
PCA_ALL_FEATURES_BELOW <- 200L

#' G3-27: what a PCA was drawn from, in words: the features used of all, and a caution when they are too few.
#' @param used,all Features used and in the table. @param cv_percentile The CV percentile of the selection.
#' @param values_scale The line on the scale of the values, or NULL where the caller does not know it.
#' @return One to three lines.
#' @noRd
pcaFeatureCaption <- function(used, all, cv_percentile, values_scale = NULL) {
  drawn <- if (used < all) sprintf("Drawn from the %d most variable of %d features (top %d%% by coefficient of variation).",
    used, all, as.integer(round((1 - cv_percentile) * 100))) else sprintf("Drawn from all %d features.", all)
  lines <- c(drawn, values_scale, if (used < 3L) "Too few features for a PCA; read it with care.")
  # Wrapped, so that a narrow panel does not cut a line off.
  paste(unlist(lapply(lines, strwrap, width = 62L)), collapse = "\n")
}

#' G3-27: the line on the scale of a lipid or metabolite table, from the object's record of its log2 step.
#' @noRd
pcaScaleFromRecord <- function(logged) {
  if (isTRUE(logged)) "Values: log2." else "Values: as imported (the app has not log2 transformed them)."
}

#' G3-27: the line on the scale of a protein or peptide table. These objects record no scale; a log2 intensity cannot
#' reach 64.
#' @noRd
pcaScaleFromValues <- function(values) {
  if (any(values[is.finite(values)] > 64)) "Values: intensities, not log2 transformed." else "Values: log2 intensities."
}

# ----------------------------------------------------------------------------
# plotPcaHelper
# ----------------------------------------------------------------------------
## -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
#' Plot PCA Helper
#'
#' @description
#' This function performs a Principal Component Analysis (PCA) on the given data and generates a ggplot object for visualization.
#' It includes filtering steps to select the most variable features before running PCA.
#'
#' @param data A matrix or data frame of quantitative data, with features in rows and samples in columns.
#' @param design_matrix A data frame containing sample metadata.
#' @param sample_id_column The name of the column in `design_matrix` that identifies samples. Defaults to "Sample_ID".
#' @param grouping_variable The column in `design_matrix` used for coloring points in the PCA plot. Defaults to "group".
#' @param shape_variable An optional column in `design_matrix` to be used for the shape aesthetic of points.
#' @param label_column An optional column in `design_matrix` to be used for labeling points.
#' @param title The title of the plot.
#' @param geom.text.size The size of the text labels if `label_column` is provided. Defaults to 11.
#' @param ncomp The number of principal components to compute. Defaults to 2.
#' @param cv_percentile The percentile threshold for selecting features based on coefficient of variation. Defaults to 0.90 (top 10% most variable features). A table with fewer than 200 features is used whole.
#' @param values_scale A line for the caption saying what scale the values have, or `NULL` (the default) for none.
#' @param ... Additional arguments passed to other methods (not currently used).
#'
#' @return A `ggplot` object representing the PCA plot.
#'
#' @importFrom ggplot2 ggplot aes geom_point xlab ylab labs theme element_blank scale_x_continuous scale_y_continuous coord_cartesian
#' @importFrom ggrepel geom_text_repel
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr left_join
#' @importFrom rlang sym
#'
#' @examples
#' # Create dummy data
#' data <- matrix(rnorm(1000), nrow = 100, ncol = 10)
#' colnames(data) <- paste0("Sample", 1:10)
#' rownames(data) <- paste0("Protein", 1:100)
#'
#' # Create dummy design matrix
#' design_matrix <- data.frame(
#'   Sample_ID = paste0("Sample", 1:10),
#'   group = rep(c("A", "B"), each = 5),
#'   batch = rep(c("X", "Y"), times = 5)
#' )
#'
#' # Generate PCA plot
#' plotPcaHelper(
#'   data = data,
#'   design_matrix = design_matrix,
#'   title = "PCA of Dummy Data",
#'   grouping_variable = "group",
#'   shape_variable = "batch"
#' )
#'
#' @export
plotPcaHelper <- function(data,
                          design_matrix,
                          sample_id_column = "Sample_ID",
                          grouping_variable = "group",
                          shape_variable = NULL,
                          label_column = NULL,
                          title, geom.text.size = 11, ncomp = 2,
                          cv_percentile = 0.90,
                          values_scale = NULL,
                          ...) {
  checkMem <- function(step) {
    checkMemoryBoth(step, context = "plotPcaHelper")
  }

  entry_mem <- checkMem("Entry")

  # Ensure design_matrix is a data frame
  design_matrix <- as.data.frame(design_matrix)

  # --- START of modification ---
  if (nrow(data) > 1) {
    # 1. Filter by presence in samples
    # Keep features that have values in at least 5% of the samples.
    num_samples <- ncol(data)
    # KIT-064 (roar BUG-18): `floor(0.05 * n)` is 0 below 20 samples, so every row passes this filter there. Raising it to
    # 2 changed the recorded `dia_normalization_pca` product on the 5-sample fixtures, so the threshold is kept as it is:
    # the PCA input filter is part of the recorded science and its change is the user's decision, not a repair.
    min_samples_present <- floor(0.05 * num_samples)
    data_abundant <- data[rowSums(!is.na(data)) >= min_samples_present, , drop = FALSE]

    # 2. Filter by Coefficient of Variation (CV) on the already filtered data
    if (nrow(data_abundant) > 1) {
      cvs <- apply(data_abundant, 1, function(x) {
        if (all(is.na(x))) {
          return(NA)
        }
        s <- sd(x, na.rm = TRUE)
        m <- mean(x, na.rm = TRUE)
        if (is.na(s) || is.na(m) || abs(m) < 1e-6) {
          return(0)
        }
        s / m
      })

      # Find the CV threshold based on the specified percentile
      cv_threshold <- quantile(cvs, cv_percentile, na.rm = TRUE)

      # S-11: fewer than PCA_ALL_FEATURES_BELOW features are all used
      if (nrow(data_abundant) >= PCA_ALL_FEATURES_BELOW && !is.na(cv_threshold) && cv_threshold > 0) {
        data_filtered <- data_abundant[which(cvs >= cv_threshold), , drop = FALSE]
        message(sprintf("   [plotPcaHelper] Filtering by CV. Rows before: %d, Rows after: %d", nrow(data), nrow(data_filtered)))
      } else {
        data_filtered <- data_abundant
      }
    } else {
      data_filtered <- data_abundant
    }
  } else {
    data_filtered <- data
  }
  # --- END of modification ---

  checkMem("After CV filtering")

  checkMem("Before mixOmics::pca")
  pca_input <- t(as.matrix(data_filtered))
  requested_components <- as.integer(ncomp)[1]
  if (is.na(requested_components) || requested_components < 1L) {
    stop("ncomp must be a positive integer")
  }
  component_names <- paste0("PC", seq_len(max(2L, requested_components)))

  run_fallback_pca <- function() {
    pca_input_complete <- pca_input[, colSums(is.finite(pca_input)) == nrow(pca_input), drop = FALSE]
    if (ncol(pca_input_complete) > 0) {
      feature_sds <- apply(pca_input_complete, 2, stats::sd)
      pca_input_complete <- pca_input_complete[, is.finite(feature_sds) & feature_sds > sqrt(.Machine$double.eps), drop = FALSE]
    }

    if (nrow(pca_input_complete) < 2 || ncol(pca_input_complete) < 1) {
      pca_scores <- as.data.frame(matrix(
        0,
        nrow = nrow(pca_input),
        ncol = length(component_names),
        dimnames = list(rownames(pca_input), component_names)
      ))
      explained_variance <- stats::setNames(rep(0, length(component_names)), component_names)
    } else {
      # KIT-064 (roar BUG-19): a constant column cannot be scaled to unit variance.
      fallback_variance <- apply(pca_input_complete, 2, stats::var, na.rm = TRUE)
      pca_input_complete <- pca_input_complete[, !is.na(fallback_variance) & fallback_variance > 0, drop = FALSE]
      pca_fallback <- stats::prcomp(pca_input_complete, center = TRUE, scale. = TRUE)
      available_components <- min(requested_components, ncol(pca_fallback$x))
      pca_scores <- as.data.frame(matrix(
        0,
        nrow = nrow(pca_fallback$x),
        ncol = length(component_names),
        dimnames = list(rownames(pca_fallback$x), component_names)
      ))
      pca_scores[, seq_len(available_components)] <- pca_fallback$x[, seq_len(available_components), drop = FALSE]

      total_variance <- sum(pca_fallback$sdev^2)
      explained_variance <- stats::setNames(rep(0, length(component_names)), component_names)
      if (is.finite(total_variance) && total_variance > 0) {
        explained_variance[seq_len(available_components)] <- (pca_fallback$sdev[seq_len(available_components)]^2) / total_variance
      }
    }

    list(
      variates = list(X = pca_scores),
      prop_expl_var = list(
        X = explained_variance
      )
    )
  }

  if (requireNamespace("mixOmics", quietly = TRUE)) {
    max_mixomics_components <- min(
      requested_components,
      nrow(pca_input),
      ncol(pca_input)
    )

    if (max_mixomics_components < 1L) {
      pca.res <- run_fallback_pca()
    } else {
      pca.res <- tryCatch(
        pcaWithMissing(pca_input, ncomp = max_mixomics_components),
        error = function(error) {
          message(sprintf(
            "   DEBUG66 [plotPcaHelper] mixOmics::pca() failed (%s); falling back to stats::prcomp()",
            conditionMessage(error)
          ))
          run_fallback_pca()
        }
      )
    }
  } else {
    pca.res <- run_fallback_pca()
  }

  raw_scores <- as.data.frame(pca.res$variates$X)
  score_row_names <- rownames(raw_scores)
  if (is.null(score_row_names)) {
    score_row_names <- rownames(pca_input)
  }
  padded_scores <- as.data.frame(matrix(
    0,
    nrow = nrow(raw_scores),
    ncol = length(component_names),
    dimnames = list(score_row_names, component_names)
  ))
  available_components <- min(ncol(raw_scores), length(component_names))
  if (available_components > 0L) {
    padded_scores[, seq_len(available_components)] <- raw_scores[, seq_len(available_components), drop = FALSE]
  }

  raw_explained_variance <- as.numeric(pcaShareOfVariance(pca.res))
  explained_variance <- stats::setNames(rep(0, length(component_names)), component_names)
  available_variances <- min(length(raw_explained_variance), length(component_names))
  if (available_variances > 0L) {
    explained_variance[seq_len(available_variances)] <- raw_explained_variance[seq_len(available_variances)]
  }
  pca.res$variates$X <- padded_scores
  pca.res$prop_expl_var$X <- explained_variance

  checkMem("After mixOmics::pca")
  proportion_explained <- pca.res$prop_expl_var

  checkMem("Before temp_tbl creation")
  temp_tbl <- pca.res$variates$X |>
    as.data.frame() |>
    rownames_to_column(var = sample_id_column) |>
    left_join(design_matrix, by = sample_id_column)
  checkMem("After temp_tbl creation")

  # --- START of fix for shape aesthetic ---
  # Ensure the shape variable is treated as a discrete factor for plotting
  if (!is.null(shape_variable) && shape_variable %in% colnames(temp_tbl)) {
    temp_tbl[[shape_variable]] <- as.factor(temp_tbl[[shape_variable]])
  }
  # --- END of fix for shape aesthetic ---

  # More defensive check for grouping variables
  if (!grouping_variable %in% colnames(temp_tbl)) {
    stop(sprintf("Grouping variable '%s' not found in the data", grouping_variable))
  }

  if (!is.null(shape_variable) && !shape_variable %in% colnames(temp_tbl)) {
    stop(sprintf("Shape variable '%s' not found in the data", shape_variable))
  }

  checkMem("Before ggplot creation")

  # Create base plot with appropriate aesthetics based on whether shape_variable is NULL
  if (is.null(label_column) || label_column == "") {
    if (is.null(shape_variable)) {
      # No shape variation, only color
      base_plot <- temp_tbl |>
        ggplot(aes(PC1, PC2, color = !!sym(grouping_variable)))
    } else {
      # Both color and shape
      base_plot <- temp_tbl |>
        ggplot(aes(PC1, PC2, color = !!sym(grouping_variable), shape = !!sym(shape_variable)))
    }
  } else {
    if (!label_column %in% colnames(temp_tbl)) {
      stop(sprintf("Label column '%s' not found in the data", label_column))
    }

    if (is.null(shape_variable)) {
      # No shape variation, only color, with labels
      base_plot <- temp_tbl |>
        ggplot(aes(PC1, PC2, color = !!sym(grouping_variable), label = !!sym(label_column)))
    } else {
      # Both color and shape, with labels
      base_plot <- temp_tbl |>
        ggplot(aes(PC1, PC2,
          color = !!sym(grouping_variable), shape = !!sym(shape_variable),
          label = !!sym(label_column)
        ))
    }
  }

  output <- base_plot +
    geom_point(size = 3) +
    xlab(paste("PC1 (", formatPcaPercentExplained(proportion_explained$X[["PC1"]]), "% of the variance)", sep = "")) +
    ylab(paste("PC2 (", formatPcaPercentExplained(proportion_explained$X[["PC2"]]), "% of the variance)", sep = "")) +
    labs(title = title, caption = pcaFeatureCaption(nrow(data_filtered), nrow(data), cv_percentile, values_scale)) +
    theme(legend.title = element_blank()) +
    scale_x_continuous(labels = function(x) format(x, scientific = FALSE, digits = 3)) +
    scale_y_continuous(labels = function(x) format(x, scientific = FALSE, digits = 3))

  # Add explicit color and shape scales to support >6 discrete levels
  # Get color palette (supports many levels)
  categorical_colors <- omicsGroupColours(temp_tbl[[grouping_variable]])

  # Add explicit color scale
  output <- output + scale_color_manual(values = categorical_colors)

  # Add explicit shape scale (15 distinct shapes - first 6 match ggplot2 defaults)
  if (!is.null(shape_variable)) {
    shape_values <- c(16, 17, 15, 3, 7, 8, 0, 1, 2, 4, 5, 6, 9, 10, 11)
    output <- output + scale_shape_manual(values = shape_values)
  }

  # Calculate axis limits based on the full range of data
  pc1_range <- range(temp_tbl$PC1, na.rm = TRUE)
  pc2_range <- range(temp_tbl$PC2, na.rm = TRUE)
  pc1_width <- pc1_range[2] - pc1_range[1]
  pc2_width <- pc2_range[2] - pc2_range[1]
  buffer_pc1 <- if (is.finite(pc1_width) && pc1_width > 0) pc1_width * 0.05 else 1
  buffer_pc2 <- if (is.finite(pc2_width) && pc2_width > 0) pc2_width * 0.05 else 1

  output <- output + coord_cartesian(
    xlim = c(pc1_range[1] - buffer_pc1, pc1_range[2] + buffer_pc1),
    ylim = c(pc2_range[1] - buffer_pc2, pc2_range[2] + buffer_pc2)
  )

  if (!is.null(label_column) && label_column != "") {
    output <- output + geom_text_repel(size = geom.text.size, show.legend = FALSE)
  }

  checkMem("After ggplot creation")

  checkMem("Exit")

  # Strip captured environment to prevent memory bloat
  output$plot_env <- rlang::base_env()

  # class(output) <- "ggplot"
  output
}

# ----------------------------------------------------------------------------
# plotPcaListHelper
# ----------------------------------------------------------------------------
#' @export
plotPcaListHelper <- function(data,
                              design_matrix,
                              sample_id_column = "Sample_ID",
                              grouping_variables_list = c("group"),
                              label_column = NULL,
                              title, geom.text.size = 11, ncomp = 2,
                              cv_percentile = 0.90,
                              ...) {
  requireOptionalPackage("mixOmics", "the mixOmics PCA") # KIT-064 (roar BUG-24)
  # --- START of modification ---
  if (nrow(data) > 1) {
    # 1. Filter by presence in samples
    # Keep features that have values in at least 5% of the samples.
    num_samples <- ncol(data)
    # KIT-064 (roar BUG-18): `floor(0.05 * n)` is 0 below 20 samples, so every row passes this filter there. Raising it to
    # 2 changed the recorded `dia_normalization_pca` product on the 5-sample fixtures, so the threshold is kept as it is:
    # the PCA input filter is part of the recorded science and its change is the user's decision, not a repair.
    min_samples_present <- floor(0.05 * num_samples)
    data_abundant <- data[rowSums(!is.na(data)) >= min_samples_present, , drop = FALSE]

    # 2. Filter by Coefficient of Variation (CV) on the already filtered data
    if (nrow(data_abundant) > 1) {
      cvs <- apply(data_abundant, 1, function(x) {
        if (all(is.na(x))) {
          return(NA)
        }
        s <- sd(x, na.rm = TRUE)
        m <- mean(x, na.rm = TRUE)
        if (is.na(s) || is.na(m) || abs(m) < 1e-6) {
          return(0)
        }
        s / m
      })

      # Find the CV threshold based on the specified percentile
      cv_threshold <- quantile(cvs, cv_percentile, na.rm = TRUE)

      # S-11: fewer than PCA_ALL_FEATURES_BELOW features are all used
      if (nrow(data_abundant) >= PCA_ALL_FEATURES_BELOW && !is.na(cv_threshold) && cv_threshold > 0) {
        data_filtered <- data_abundant[which(cvs >= cv_threshold), , drop = FALSE]
        message(sprintf("   [plotPcaHelper] Filtering by CV. Rows before: %d, Rows after: %d", nrow(data), nrow(data_filtered)))
      } else {
        data_filtered <- data_abundant
      }
    } else {
      data_filtered <- data_abundant
    }
  } else {
    data_filtered <- data
  }
  # --- END of modification ---


  pca.res <- pcaWithMissing(t(as.matrix(data_filtered)), ncomp = ncomp)
  proportion_explained <- list(X = pcaShareOfVariance(pca.res)) # KIT-333: numerator and denominator over the same cells

  temp_tbl <- pca.res$variates$X |>
    as.data.frame() |>
    rownames_to_column(var = sample_id_column) |>
    left_join(design_matrix, by = sample_id_column)


  plotOneGgplotPca <- function(grouping_variable) {
    unique_groups <- temp_tbl |>
      distinct(!!sym(grouping_variable)) |>
      dplyr::pull(!!sym(grouping_variable))

    if (is.null(label_column) || label_column == "") {
      output <- temp_tbl |>
        ggplot(aes(PC1, PC2, col = !!sym(grouping_variable))) +
        geom_point() +
        xlab(paste("PC1 (", formatPcaPercentExplained(proportion_explained$X[["PC1"]]), "%)", sep = "")) +
        ylab(paste("PC2 (", formatPcaPercentExplained(proportion_explained$X[["PC2"]]), "%)", sep = "")) +
        labs(title = title, caption = pcaFeatureCaption(nrow(data_filtered), nrow(data), cv_percentile)) +
        theme(legend.title = element_blank())
    } else {
      output <- temp_tbl |>
        ggplot(aes(PC1, PC2, col = !!sym(grouping_variable), label = !!sym(label_column))) +
        geom_point() +
        geom_text_repel(size = geom.text.size, show.legend = FALSE) +
        xlab(paste("PC1 (", formatPcaPercentExplained(proportion_explained$X[["PC1"]]), "%)", sep = "")) +
        ylab(paste("PC2 (", formatPcaPercentExplained(proportion_explained$X[["PC2"]]), "%)", sep = "")) +
        labs(title = title, caption = pcaFeatureCaption(nrow(data_filtered), nrow(data), cv_percentile)) +
        theme(legend.title = element_blank())
    }

    output <- output + omicsGroupScales(temp_tbl[[grouping_variable]])

    # Strip captured environment to prevent memory bloat
    output$plot_env <- rlang::base_env()
    return(output)
  }

  output_list <- purrr::map(grouping_variables_list, plotOneGgplotPca)

  output_list
}

# ----------------------------------------------------------------------------
# plotPcaGgpairs
# ----------------------------------------------------------------------------
#' @export
plotPcaGgpairs <- function(
  data_matrix,
  design_matrix,
  grouping_variable,
  sample_id_column,
  ncomp = 2
) {
  requireOptionalPackage("mixOmics", "the mixOmics PCA") # KIT-064 (roar BUG-24)
  requireOptionalPackage("GGally", "PCA pair plots")
  pca.res <- pcaWithMissing(t(as.matrix(data_matrix)), ncomp = ncomp)


  share_of_variance <- pcaShareOfVariance(pca.res) # KIT-333: once, not once per component
  pca_prop_explained_helper <- function(pca_obj, comp_idx) {
    proportion_explained <- list(X = share_of_variance)

    pc_label <- paste0("PC", comp_idx)

    perc_label <- paste(paste0(pc_label, " ("), formatPcaPercentExplained(proportion_explained$X[[pc_label]]), "%)", sep = "")

    perc_label
  }

  pc_list <- purrr::map_chr(
    seq_len(ncomp),
    \(comp_idx){
      pca_prop_explained_helper(pca.res, comp_idx)
    }
  )

  pca_variates_x <- pca.res$variates$X

  colnames(pca_variates_x) <- pc_list

  pca_plot_ggpairs <- pca_variates_x |>
    as.data.frame() |>
    rownames_to_column(sample_id_column) |>
    left_join(design_matrix,
      by = join_by(!!sym(sample_id_column) == !!sym(sample_id_column))
    ) |>
    GGally::ggpairs(
      columns = pc_list, aes(colour = !!sym(grouping_variable), fill = !!sym(grouping_variable), alpha = 0.4),
      legend = 1
    ) + omicsGroupScales(design_matrix[[grouping_variable]])

  pca_plot_ggpairs
}

# ----------------------------------------------------------------------------
# plotRleHelper
# ----------------------------------------------------------------------------
#' A copy of a metabolomics or lipidomics object whose sample values are log2 of the stored ones, for the RLE display only
#' (KIT-344, M16; coordinator decision 2026-12-09, ledger VAL-836). RLE is defined on the log scale, and these omics log2 only
#' in the normalisation step, so their pre-normalisation panel would otherwise be a difference of raw intensities. The stored
#' object is not changed; a value that is not positive or not finite becomes missing. An object already marked as log
#' transformed is returned as it is.
#' @param object A MetaboliteAssayData or LipidomicsAssayData.
#' @param data_slot,id_slot The names of its assay list and id column slots.
#' @return The object copy.
#' @noRd
rleLog2DisplayObject <- function(object, data_slot, id_slot) {
  if (isTRUE(object@args$log_transformed)) return(object)
  design_samples <- as.character(object@design_matrix[[object@sample_id]])
  id <- methods::slot(object, id_slot)
  methods::slot(object, data_slot) <- lapply(methods::slot(object, data_slot), function(assay) {
    for (column in intersect(setdiff(colnames(assay), id), design_samples)) {
      values <- suppressWarnings(as.numeric(assay[[column]]))
      assay[[column]] <- ifelse(is.finite(values) & values > 0, log2(values), NA_real_)
    }
    assay
  })
  object
}

#' @title Plot RLE
#' @export
#' @param Y  Rows = Samples, Columns = Proteins or Peptides
#' @param rowinfo,probs,yaxis_limit Runtime inputs used by this function; see the usage section for accepted values.
plotRleHelper <- function(Y, rowinfo = NULL, probs = c(
                            0.05, 0.25, 0.5, 0.75,
                            0.95
                          ), yaxis_limit = c(-0.5, 0.5)) {
  #  checks = check.ggplot()
  # if (checks) {
  rle <- t(apply(t(Y) - apply(Y, 2, function(x) {
    median(x, na.rm = TRUE)
  }), 2, function(x) {
    quantile(x, probs = probs, na.rm = TRUE)
  }))
  colnames(rle) <- c(
    "min", "lower", "middle", "upper",
    "max"
  )
  df <- cbind(data.frame(rle.x.factor = rownames(rle)), data.frame(rle))

  if (!is.null(rowinfo)) {
    rowinfo <- data.frame(rowinfo = rowinfo)
    df_temp <- cbind(df, rowinfo)

    my.x.factor.levels <- df_temp |>
      arrange(as.character(rowinfo)) |> # the samples' order, whatever the group list's
      distinct(rle.x.factor) |>
      dplyr::pull(rle.x.factor)

    df <- df_temp |>
      mutate(rle.x.factor = factor(rle.x.factor,
        levels = my.x.factor.levels
      )) |>
      arrange(as.character(rowinfo))
  }

  rleplot <- ggplot(df, aes(x = .data[["rle.x.factor"]])) +
    geom_boxplot(
      aes(
        lower = .data[["lower"]],
        middle = .data[["middle"]],
        upper = .data[["upper"]],
        max = .data[["max"]],
        min = .data[["min"]]
      ),
      stat = "identity"
    ) +
    theme_bw() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 90) # , axis.ticks.x = element_blank()
    ) +
    theme(axis.title.y = element_blank(), axis.text.y = element_text(size = rel(1.5))) +
    geom_hline(yintercept = 0)


  if (length(yaxis_limit) == 2) {
    rleplot <- rleplot +
      coord_cartesian(ylim = yaxis_limit)
  }


  if (!is.null(rowinfo)) {
    if (ncol(rowinfo) == 1) {
      rleplot <- rleplot + aes(fill = rowinfo) + omicsGroupScales(df$rowinfo, "fill") + labs(fill = "")
    }
  }

  # Strip captured environment to prevent memory bloat
  rleplot$plot_env <- rlang::base_env()
  return(rleplot)
  # }
  # else return(FALSE)
}

# ----------------------------------------------------------------------------
# getMaxMinBoxplot
# ----------------------------------------------------------------------------
#' @title Get Max and Min Boxplot
#' @export
#' @description Input a ggplot2 boxplot, return the maximum and minimum data point adjusted by the adjust_factor.
#' @param input_boxplot A ggplot2 boxplot object.
#' @param adjust_factor A numeric value to adjust the maximum and minimum data point.
getMaxMinBoxplot <- function(input_boxplot, adjust_factor = 0.05) {
  df_min <- min(input_boxplot$data$min, na.rm = TRUE)

  df_max <- max(input_boxplot$data$max, na.rm = TRUE)

  if (df_min > 0) {
    df_min <- df_min * (1 - adjust_factor)
  } else {
    df_min <- df_min * (1 + adjust_factor)
  }

  if (df_max > 0) {
    df_max <- df_max * (1 + adjust_factor)
  } else {
    df_max <- df_max * (1 - adjust_factor)
  }

  return(c(df_min, df_max))
}

# ----------------------------------------------------------------------------
# rlePcaPlotList
# ----------------------------------------------------------------------------
#' @export
rlePcaPlotList <- function(list_of_data_matrix, list_of_design_matrix,
                           sample_id_column = Sample_ID, grouping_variable = group, list_of_descriptions) {
  requireOptionalPackage("ggpubr", "arranging RLE and PCA plots")
  rle_list <- purrr::pmap(
    list(data_matrix = list_of_data_matrix, description = list_of_descriptions, design_matrix = list_of_design_matrix),
    function(data_matrix, description, design_matrix) {
      plotRleHelper(t(as.matrix(data_matrix)),
        rowinfo = design_matrix[colnames(data_matrix), as_name(enquo(grouping_variable))]
      ) +
        labs(title = description)
    }
  )

  pca_list <- purrr::pmap(
    list(data_matrix = list_of_data_matrix, description = list_of_descriptions, design_matrix = list_of_design_matrix),
    function(data_matrix, description, design_matrix) {
      plotPcaHelper(data_matrix,
        design_matrix = design_matrix,
        sample_id_column = sample_id_column,
        grouping_variable = grouping_variable,
        title = description, cex = 7
      )
    }
  )

  list_of_plots <- c(rle_list, pca_list)

  rle_pca_plots_arranged <- ggpubr::ggarrange(
    plotlist = list_of_plots, nrow = 2, ncol = length(list_of_descriptions),
    common.legend = FALSE, legend = "bottom", widths = 10, heights = 10
  )

  rle_pca_plots_arranged
}

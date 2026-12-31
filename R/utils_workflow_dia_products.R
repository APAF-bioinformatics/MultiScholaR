#' Build the complete identity for one existing DIA normalization QC producer.
#' @param s4Object Existing ProteinQuantitativeData input.
#' @param stage Existing QC stage name.
#' @param plotType pca, rle, density or correlation.
#' @param aesthetics Existing color/shape selections.
#' @param software Installed software/build identity.
#' @return Scientific identity for the shared saved-entity store.
#' @noRd
newWorkflowDiaQcProductIdentity <- function(s4Object, stage, plotType,
                                            aesthetics, software) {
  if (!methods::is(s4Object, "ProteinQuantitativeData") ||
      !plotType %in% c("pca", "rle", "density", "correlation")) {
    cli::cli_abort("invalid DIA QC identity input", class = "saved_entity_invalid")
  }
  checkSavedEntityString(stage, "stage")
  checkSavedEntityString(software, "software")
  quant <- methods::slot(s4Object, "protein_quant_table")
  design <- methods::slot(s4Object, "design_matrix")
  key <- methods::slot(s4Object, "protein_id_column")
  sample_id <- methods::slot(s4Object, "sample_id")
  input <- digest::digest(list(key = key, feature_ids = quant[[key]],
    sample_columns = setdiff(names(quant), key), values = quant), algo = "sha256")
  design_id <- digest::digest(list(sample_id = sample_id, design = design),
    algo = "sha256")
  parameters <- digest::digest(list(plot_type = plotType,
    color_variable = aesthetics$color_var,
    shape_variable = aesthetics$shape_var,
    pca_cv_percentile = 0.90,
    rle_yaxis_limit = c(-6, 6),
    correlation_exclude_pool_samples = TRUE), algo = "sha256")
  population <- if (identical(plotType, "density"))
    "density_independent_pca_call" else paste0(plotType, "_existing_producer")
  selectors <- digest::digest(list(stage = stage, population = population),
    algo = "sha256")
  newSavedWorkflowScientificIdentity(input, design_id, parameters, selectors, software)
}

#' Save one bounded DIA QC product through the shared product contract.
#' @param store Shared store.
#' @param product Product returned by buildProtNormQcPlotProduct.
#' @param request_id Idempotent request identity.
#' @param identity Complete scientific identity.
#' @param stage Existing workflow stage.
#' @return Accepted scientific-product descriptor.
#' @noRd
saveWorkflowDiaQcProduct <- function(store, product, request_id, identity, stage) {
  if (!is.list(product) || !identical(product$schema,
      "prot_norm_qc_plot_product_v1")) {
    cli::cli_abort("invalid DIA QC product", class = "saved_entity_invalid")
  }
  persisted_product <- product
  persisted_product["plot"] <- list(NULL)
  envelope <- newSavedWorkflowScientificProduct(persisted_product,
    paste0("dia_normalization_", product$plot_type),
    provenance = list(route = "iq", stage = stage,
      population_role = product$population_role))
  saveWorkflowConsumerEntity(store, envelope, request_id, identity,
    "scientific_product", factors = list(route = "iq", stage = stage,
      plot_type = product$plot_type))
}

#' Rebuild an existing QC display from bounded calculated product data.
#' @param product Saved or newly produced QC product.
#' @return Baseline-equivalent plot without access to the source assay.
#' @noRd
rebuildWorkflowDiaQcPlot <- function(product) {
  data <- product$data
  parameters <- product$scientific_parameters
  metadata <- product$render_metadata
  type <- product$plot_type
  if (!is.data.frame(data) || !type %in% c("pca", "rle", "density", "correlation")) {
    cli::cli_abort("invalid saved DIA QC plot product", class = "saved_entity_invalid")
  }
  if (identical(type, "density")) {
    seed <- ggplot2::ggplot(data, ggplot2::aes(.data[["PC1"]], .data[["PC2"]]))
    return(plotPcaBox(seed, grouping_variable = parameters$color_variable,
      show_legend = TRUE))
  }
  if (identical(type, "correlation")) {
    # KIT-259 (A2): no within-group pair with a correlation gives a labelled figure, not an error.
    if (!any(is.finite(data$pearson_correlation))) {
      return(buildProtPearsonUnavailablePlot(data, parameters$color_variable))
    }
    breaks <- seq(min(round(data$pearson_correlation - 0.5, 2), na.rm = TRUE),
      1, 0.001)
    return(ggplot2::ggplot(data, ggplot2::aes(.data[["pearson_correlation"]])) +
      ggplot2::geom_histogram(breaks = breaks) +
      protPearsonCountScale() +
      ggplot2::xlab("Pearson Correlation") + ggplot2::ylab("Counts") +
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.background = ggplot2::element_blank()))
  }
  if (identical(type, "rle")) {
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data[["rle.x.factor"]])) +
      ggplot2::geom_boxplot(ggplot2::aes(lower = .data[["lower"]],
        middle = .data[["middle"]], upper = .data[["upper"]],
        max = .data[["max"]], min = .data[["min"]]), stat = "identity") +
      ggplot2::theme_bw() + ggplot2::geom_hline(yintercept = 0) +
      ggplot2::coord_cartesian(ylim = parameters$rle_yaxis_limit) +
      ggplot2::theme(axis.title.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 90),
        axis.title.y = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(size = ggplot2::rel(1.5)))
    if ("rowinfo" %in% names(data)) {
      plot <- plot + ggplot2::aes(fill = .data[["rowinfo"]]) + omicsGroupScales(data[["rowinfo"]], "fill") +
        ggplot2::labs(fill = "")
    }
    return(plot)
  }
  mapping <- if (is.null(parameters$shape_variable) ||
      !nzchar(parameters$shape_variable)) {
    ggplot2::aes(x = .data[["PC1"]], y = .data[["PC2"]],
      color = .data[[parameters$color_variable]])
  } else {
    ggplot2::aes(x = .data[["PC1"]], y = .data[["PC2"]],
      color = .data[[parameters$color_variable]],
      shape = .data[[parameters$shape_variable]])
  }
  plot <- ggplot2::ggplot(data, mapping) + ggplot2::geom_point(size = 3) +
    ggplot2::xlab(metadata$x_label) + ggplot2::ylab(metadata$y_label) +
    ggplot2::theme(legend.title = ggplot2::element_blank()) +
    ggplot2::scale_x_continuous(labels = function(x) format(x, scientific = FALSE, digits = 3)) +
    ggplot2::scale_y_continuous(labels = function(x) format(x, scientific = FALSE, digits = 3)) +
    ggplot2::scale_color_manual(values = omicsGroupColours(data[[parameters$color_variable]])) +
    ggplot2::coord_cartesian(xlim = metadata$x_limits, ylim = metadata$y_limits)
  # S-11: how many features the PCA used (a product saved before has none, and its figure says nothing about it)
  if (!is.null(metadata$caption)) plot <- plot + ggplot2::labs(caption = metadata$caption)
  if (!is.null(parameters$shape_variable) && nzchar(parameters$shape_variable)) {
    plot <- plot + ggplot2::scale_shape_manual(
      values = c(16, 17, 15, 3, 7, 8, 0, 1, 2, 4, 5, 6, 9, 10, 11))
  }
  plot
}

#' Resolve one exact saved DIA QC product without invoking its producer.
#' @param store Shared store.
#' @param identity Scientific identity.
#' @param stage,plotType Exact typed factors.
#' @return Explicit hit or miss.
#' @noRd
resolveWorkflowDiaQcProduct <- function(store, identity, stage, plotType) {
  resolveSavedWorkflowEntity(store, "scientific_product", identity,
    factors = list(route = "iq", stage = stage, plot_type = plotType))
}

#' Apply bounded render-only style to a product plot.
#' @param product Existing QC product.
#' @param style Named title and font_size.
#' @return Styled plot without rerunning scientific production.
#' @noRd
styleWorkflowDiaQcPlot <- function(product, style) {
  if (!is.list(product) || !identical(product$schema,
      "prot_norm_qc_plot_product_v1") ||
      !is.list(style) || !identical(sort(names(style)), c("font_size", "title")) ||
      !is.character(style$title) || length(style$title) != 1L || is.na(style$title) ||
      !is.numeric(style$font_size) || length(style$font_size) != 1L ||
      !is.finite(style$font_size) || style$font_size <= 0) {
    cli::cli_abort("invalid DIA QC render style", class = "saved_entity_invalid")
  }
  product_plot <- product[["plot", exact = TRUE]]
  plot <- if (is.null(product_plot)) rebuildWorkflowDiaQcPlot(product) else product_plot
  if (inherits(plot, "patchwork")) {
    plot + patchwork::plot_annotation(title = style$title,
      theme = ggplot2::theme(text = ggplot2::element_text(size = style$font_size)))
  } else {
    plot + ggplot2::labs(title = style$title) +
      ggplot2::theme(text = ggplot2::element_text(size = style$font_size))
  }
}

#' Render one existing QC product to self-contained bytes.
#' @param product Existing QC product, never the source assay.
#' @param style Render-only style.
#' @param format png or pdf.
#' @param dimensions Integer pixel width and height.
#' @param dpi Raster resolution.
#' @param savePlotFn Existing ggsave-compatible renderer.
#' @return Explicit rendered-asset envelope.
#' @noRd
renderWorkflowDiaQcProduct <- function(product, style, format, dimensions,
    dpi = 150, savePlotFn = saveFigureFile) {
  if (!format %in% c("png", "pdf") || !is.integer(dimensions) ||
      length(dimensions) != 2L || anyNA(dimensions) || any(dimensions < 1L) ||
      !is.numeric(dpi) || length(dpi) != 1L || !is.finite(dpi) || dpi <= 0) {
    cli::cli_abort("invalid DIA QC render request", class = "saved_entity_invalid")
  }
  plot <- styleWorkflowDiaQcPlot(product, style)
  path <- tempfile(fileext = paste0(".", format))
  on.exit(unlink(path.expand(as.character(path)), expand = FALSE), add = TRUE)
  savePlotFn(path, plot = plot, width = dimensions[[1L]] / dpi,
    height = dimensions[[2L]] / dpi, dpi = dpi, units = "in")
  if (!file.exists(path) || is.na(file.size(path)) || file.size(path) <= 0) {
    cli::cli_abort("DIA QC renderer produced no asset", class = "saved_entity_write")
  }
  bytes <- readBin(path, "raw", n = file.size(path))
  newSavedWorkflowRenderedAsset(bytes,
    if (identical(format, "png")) "image/png" else "application/pdf",
    dimensions)
}

#' Save one rendered QC asset independently of its source product.
#' @param store Shared store.
#' @param asset Rendered envelope.
#' @param request_id Idempotent request identity.
#' @param render_identity Identity returned by newSavedWorkflowRenderIdentity.
#' @return Accepted rendered-asset descriptor.
#' @noRd
saveWorkflowDiaQcAsset <- function(store, asset, request_id, render_identity) {
  saveWorkflowConsumerEntity(store, asset, request_id, render_identity,
    "rendered_asset")
}

#' One product's root in a snapshot, not yet published.
#' @param manager Current component owner.
#' @param snapshot The head snapshot to add to.
#' @param reference Accepted existing-store product descriptor.
#' @param dependencies What the product depends on.
#' @return The snapshot.
#' @noRd
addWorkflowProductRoot <- function(manager, snapshot, reference, dependencies = list()) {
    snapshot$products[[reference$entity_id]] <- reference
    roots <- collectDIANativeReferences(dependencies)
    for (root in roots) {
        if (identical(root$kind, "checkpoint") && identical(root$payload$codec, "rds")) {
            record <- readDIAStateMetadata(manager, root)
            roots <- collectDIANativeReferences(list(record$data$components, record$data$support,
                record$data$products, record$data$dependencies), roots)
        }
    }
    snapshot$product_dependencies[[reference$entity_id]] <- roots
    snapshot
}

#' Root a reusable scientific or display product in the durable session head. A worker holds no head (KIT-078): an
#' owner whose context carries `deferred_roots` collects the root instead, and the controller's completion publishes it.
#' @param manager Current component owner.
#' @param reference Accepted existing-store product descriptor.
#' @return Descriptor invisibly, without hydrating its source components.
#' @noRd
rootWorkflowProduct <- function(manager, reference, dependencies = list()) {
    if (is.list(manager$.context$deferred_roots)) {
        manager$.context$deferred_roots[[length(manager$.context$deferred_roots) + 1L]] <- list(reference = reference,
            dependencies = collectDIANativeReferences(dependencies))
        return(invisible(reference))
    }
    publishDIAStateHead(manager$.context, addWorkflowProductRoot(manager, manager$.context$snapshot, reference, dependencies))
    invisible(reference)
}

#' DIA name of `rootWorkflowProduct` (KIT-045): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `rootWorkflowProduct`.
#' @return What `rootWorkflowProduct` returns.
#' @noRd
rootDIAProduct <- rootWorkflowProduct

#' Identify science using immutable component identities and ordered input roles.
#' @param manager,reference Current owner and source checkpoint.
#' @param operation,parameters Explicit producer and population-affecting parameters.
#' @return Existing store scientific identity, without any assay read.
#' @noRd
workflowComponentScientificIdentity <- function(manager, reference, operation, parameters) {
    spec <- readDIAStateMetadata(manager, reference)$data
    # KIT-031: the class declaration names the assay component (the proteomics identities unchanged: their assay is
    # one table); a `lists` assay (lipidomics, metabolomics) holds one component per named table and is identified by
    # the digest of its sorted element ids (the KIT-070 harness rule), its roles the declaration's.
    declaration <- workflowClassDeclaration(spec$class)
    proteomics <- spec$class %in% c("PeptideQuantitativeData", "ProteinQuantitativeData")
    assay <- if (proteomics) spec$components$protein_quant_table %||% spec$components$peptide_data else
        spec$components[[declaration$assay]]
    input <- if (is.character(assay$entity_id)) assay$entity_id else
        digest::digest(sort(unname(vapply(assay, function(element) element$entity_id, character(1)))), algo = "sha256")
    roles <- if (proteomics) c("protein_id_column", "sample_id", "group_id", "technical_replicate_id") else declaration$roles
    scientific_slots <- spec$slots
    # The DA step's argument records are not identity: the UI block and the publication settings (KIT-004), and the
    # DA defaults the step commits (`differentialAbundanceAnalysis`, its helper), which duplicate the contrast
    # operation's explicit parameters (KIT-022: the commit precedes the contrasts, so the head carries them).
    scientific_slots$args[c("daAnalysisUI", "outputDaResultsAllContrasts", "differentialAbundanceAnalysis",
        "differentialAbundanceAnalysisHelper")] <- NULL
    newSavedWorkflowScientificIdentity(input,
        spec$components$design_matrix$entity_id,
        digest::digest(list(operation, parameters, slots = scientific_slots), algo = "sha256"),
        digest::digest(list(columns = spec$dimensions$columns, roles = spec$slots[roles]), algo = "sha256"),
        manager$.context$software)
}

#' DIA name of `workflowComponentScientificIdentity` (KIT-045): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `workflowComponentScientificIdentity`.
#' @return What `workflowComponentScientificIdentity` returns.
#' @noRd
diaComponentScientificIdentity <- workflowComponentScientificIdentity

#' Resolve one normalization display product before assembling any matrix.
#' @param reference Input checkpoint descriptor.
#' @param aesthetics,plot_type Current render choices and existing scientific producer.
#' @param build_product,plot_pca,plot_rle,build_density,build_correlation Existing kernels.
#' @return Plot with a product reference and bounded render identity only.
#' @noRd
resolveDIAReferenceQcPlot <- function(reference, aesthetics, plot_type, build_product,
    plot_pca, plot_rle, build_density, build_correlation) {
    manager <- getDIAActiveManager()
    spec <- readDIAStateMetadata(manager, reference)$data
    # Correlation grouping selects pairs; PCA/RLE colour and shape only render them.
    parameters <- list(plot_type = plot_type, pca_cv_percentile = 0.90,
        correlation_group = if (plot_type == "correlation") aesthetics$color_var else NULL,
        exclude_pool_samples = TRUE, population = if (plot_type == "density")
            "density_independent_pca_call" else paste0(plot_type, "_existing_producer"))
    identity <- diaComponentScientificIdentity(manager, reference, "normalization-qc", parameters)
    hit <- resolveWorkflowDiaQcProduct(manager$.context$store, identity, "component-qc", plot_type)
    if (identical(hit$status, "hit")) {
        product <- hit$value$value
        product_reference <- hit$reference
    } else {
        object <- readDIAExecutionComponents(manager, reference)
        product <- build_product(object, aesthetics, plot_type, plot_pca, plot_rle,
            build_density, build_correlation)
        product$sample_id <- object@sample_id
        product$plot <- NULL
        object <- NULL
        product_reference <- saveWorkflowDiaQcProduct(manager$.context$store, product,
            basename(tempfile("dia-qc-product-")), identity, "component-qc")
        rootDIAProduct(manager, product_reference, list(reference))
    }
    for (field in c(aesthetics$color_var, aesthetics$shape_var)) {
        if (!field %in% names(product$annotations)) cli::cli_abort("unknown QC annotation")
    }
    product$scientific_parameters$color_variable <- aesthetics$color_var
    product$scientific_parameters$shape_variable <- aesthetics$shape_var
    if (plot_type == "rle") {
        at <- match(as.character(product$data$rle.x.factor),
            as.character(product$annotations[[product$sample_id]]))
        product$data$rowinfo <- product$annotations[[aesthetics$color_var]][at]
    }
    plot <- rebuildWorkflowDiaQcPlot(product)
    attr(plot, "dia_product_reference") <- product_reference
    attr(plot, "dia_render_aesthetics") <- aesthetics
    plot
}

#' The normalisation + RUV operation (KIT-004): one declaration producing the existing
#' `dia-normalization-ruv` product. The normalised object is checkpointed before RUV so the corrected
#' object inherits it as its source, exactly as before.
#' @param ruv_design KIT-126. `"legacy"` (the default): today's declaration and kernel path, the corrected matrix
#'   tested by the DA; its ten parameters and identities are unchanged. `"declared"`: the declaration gains
#'   the parameters `ruv_design` (`"groups_all_features"`, `"technical_replicates"` or `"first_pass_nulls"`, KIT-129
#'   section 1e; the replicate sets and controls by `protRuvModelReplicateSets` and `computeProtRuvModelFactors`),
#'   `ruv_k_rule` and `ruv_k_seed`, and the kernel runs KIT-124's arm 7 (groups as replicate sets, every protein a
#'   control), arm 16 (the declared units as replicate sets) or arm 23 (the first pass's controls): k by the shared resolver
#'   (KIT-129 item 3) under `ruv_k_rule`: `num_sv_be` (the estimated count, seeded by `ruv_k_seed`, NULL for the
#'   default seed) or `sweep_bounded` (the sweep's estimate; undefined with every protein a control, so refused) with
#'   `ruv_mode = "automatic"`, `user` (the manual k) with `ruv_mode = "manual"`. The final state's table is the
#'   corrected matrix and it carries the factors and the normalised matrix for the DA (`attachProtRuvModelFactors`);
#'   a count of 0 applies no RUV (the final state is the normalised one, `ruv_result$ruv_applied` FALSE with the
#'   reason). The count's record is `ruv_result$k_estimate` (`plotRuvFactorCount`).
#' @param first_pass KIT-313: under `"declared"`, the first-pass variant, which declares the share and the floor of the
#'   first-pass controls (`RUV_FIRST_PASS_PARAMETERS`); selected by `workflowRequestOperation` when the request carries the share.
#' @param supplied KIT-129 fifth pass item 3: the declared declaration of the design `supplied_controls`, whose identity
#'   adds the list's hash and count (`RUV_SUPPLIED_LIST_PARAMETERS`); the list itself is the request's `ruv_control_ids`
#'   (`ruvDeclaredSuppliedList`), and the controls are the listed proteins of the table (arm 8 of simulator S1: the
#'   groups as replicate sets). Listed ids that are not proteins of the table are named in a warning
#'   (`ruv_control_ids_unmatched`) and in `ruv_result`; a list that matches none is refused.
#' @param batch KIT-314: under `"declared"`, the variant of the designs `batch_in_model` and `groups_all_features_batch`; it
#'   declares the parameter `ruv_batch_column` (the design's `batch` column, carried in the DA model as a fixed term, never
#'   as a W column) beside the others, and no other declaration does.
#' @noRd
diaNormalizationOperation <- function(ruv_design = c("legacy", "declared"), supplied = FALSE, first_pass = FALSE, batch = FALSE) {
    ruv_design <- match.arg(ruv_design)
    factors_in_model <- identical(ruv_design, "declared")
    supplied <- factors_in_model && isTRUE(supplied)
    first_pass_variant <- factors_in_model && isTRUE(first_pass)
    batch <- factors_in_model && isTRUE(batch)
    newWorkflowOperation("normalization-ruv", "ProteinQuantitativeData",
        fields = c("protein_quant_table", "design_matrix", "protein_id_table"), unit = "whole_matrix",
        output_class = "ProteinQuantitativeData", product_type = "dia-normalization-ruv",
        parameters = c("norm_method", "ruv_mode", "auto_percentage_min", "auto_percentage_max",
            "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", "ruv_k", "grouping",
            if (factors_in_model) c("ruv_design", "ruv_k_rule", "ruv_k_seed"), if (supplied) RUV_SUPPLIED_LIST_PARAMETERS,
            if (first_pass_variant) RUV_FIRST_PASS_PARAMETERS, if (batch) "ruv_batch_column"),
        kernel = function(object, parameters, store) {
            # The kernels record their arguments under the calling name; the legacy path calls them through
            # these aliases, so the aliases keep the recorded args (and every checkpoint hash) identical.
            normaliseBetweenSamplesFn <- normaliseBetweenSamples
            # KIT-126 audit F-06: today's declaration does not know the design; handed it, it refuses rather than
            # run today's design under a record that names the other.
            if (!factors_in_model) assertProtNormLegacyRuvParameters(parameters)
            # KIT-314: the batch designs run under their own declaration, with the one batch column the builders write.
            batch_design <- factors_in_model && isTRUE(parameters$ruv_design %in% RUV_BATCH_DESIGNS)
            if (batch_design != batch || (batch_design && !identical(parameters$ruv_batch_column, "batch"))) {
                cli::cli_abort("the batch designs run under their own declaration, with ruv_batch_column = \"batch\"",
                    class = "workflow_execution_invalid", call = NULL)
            }
            batch_only <- batch_design && identical(parameters$ruv_design, "batch_in_model")
            if (batch_only && !identical(parameters$ruv_mode, "skip"))
                cli::cli_abort("the design batch_in_model runs with the skip mode only", class = "workflow_execution_invalid")
            # Audit F-08: under the new design a manual k is one whole number, refused otherwise (not truncated, no default).
            if (factors_in_model && identical(parameters$ruv_mode, "manual")) validateProtRuvModelK(parameters$ruv_k)
            if (factors_in_model) assertProtRuvModelKRule(parameters)
            # KIT-129 fifth pass item 3: the supplied list, checked against the request's identity of it.
            listed <- if (factors_in_model) ruvDeclaredSuppliedList(parameters)
            # KIT-313: the first-pass variant's share and floor (NULL: the earlier rule).
            first_pass_parameters <- if (factors_in_model) ruvFirstPassParameters(parameters, identical(parameters$ruv_design,
                "first_pass_nulls")) else list(share = NULL, min = NULL)
            if (first_pass_variant != !is.null(first_pass_parameters$share)) {
                cli::cli_abort("the share of the first-pass controls runs under the first-pass variant of the declaration, with its parameters",
                    class = "workflow_execution_invalid", call = NULL)
            }
            if (!is.null(listed) && !supplied) {
                cli::cli_abort("the design supplied_controls runs under its own declaration", class = "workflow_execution_invalid")
            }
            # KIT-312: the controls the quality filters kept are this step's supplied list, or none.
            assertRuvProtectedListMatches(object@args[[QC_PROTECTED_ARGS_KEY]], listed)
            # KIT-129 integration item 2: the option set's None is the design `none`, with the step's skip mode only.
            none <- factors_in_model && identical(parameters$ruv_design, "none")
            if (none && !identical(parameters$ruv_mode, "skip"))
                cli::cli_abort("the design none runs with the skip mode only", class = "workflow_execution_invalid")
            # KIT-242 Part C (VAL-373 Q-C): a sample with no value leaves the design; the samples removed are carried in
            # the value, so that the record and the tab name them (the limpa route's capture).
            removed <- character()
            controls_removed <- NULL
            # A state saved before identifiers were read as text holds them as numbers, which the later joins refuse.
            object@protein_quant_table <- omicsIdColumnsAsText(object@protein_quant_table, object@protein_id_column)
            object@protein_id_table <- omicsIdColumnsAsText(object@protein_id_table, c(object@protein_id_column, PROT_ID_COLUMNS))
            normalized <- withCallingHandlers(normaliseBetweenSamplesFn(object, normalisation_method = parameters$norm_method),
                omics_normalisation_sample_removed = function(w) {
                    removed <<- unique(c(removed, w$sample))
                    invokeRestart("muffleWarning")
                })
            normalized_reference <- store$checkpoint(normalized, "normalized-science")
            batch_levels <- if (batch_design) ruvBatchLevelsText(normalized@design_matrix, parameters$ruv_batch_column)
            object <- NULL
            if (parameters$ruv_mode == "skip") {
                ruv_result <- buildProtNormSkippedRuvResult()
                final_reference <- normalized_reference
                # The new option set's None declares itself, so that its DA is the new design's (decision M30).
                if (none) final_reference <- store$checkpoint(declareProtRuvNoFactors(normalized, list(ruv_design = "none",
                    reason = "the design none: no correction for unwanted variation")), "ruv-none-science", from = normalized_reference)
                # KIT-314: the batch alone in the model: declared estimable here, carried by the DA as a fixed term.
                if (batch_only) {
                    assertProtRuvBatchEstimable(omicsOrdinaryRows(normalized@design_matrix), normalized@group_id)
                    final_reference <- store$checkpoint(declareProtRuvNoFactors(normalized, list(ruv_design = "batch_in_model",
                        ruv_batch_column = parameters$ruv_batch_column,
                        reason = "the design batch_in_model: the batch is in the model, no factors")), "ruv-none-science",
                        from = normalized_reference)
                }
                best_k <- NA
                controls <- NA
                best_percentage <- NA
            } else {
                resolved <- resolveProtRuvParameters(normalized, parameters, parameters$grouping)
                ruv_result <- resolved$result
                if (!is.null(ruv_result$best_cancor_plot)) {
                    ruv_result$best_cancor_plot <- ggplot2::ggplotGrob(
                        stripProtNormQcPlotOwners(ruv_result$best_cancor_plot))
                }
                ruvIII_C_VaryingFn <- ruvIII_C_Varying
                removeRowsWithMissingValuesPercentFn <- removeRowsWithMissingValuesPercent
                translation <- NULL
                if (factors_in_model) {
                    # KIT-126: the sweep (or the manual k) gives k only; every protein is a control, the groups are
                    # the replicate sets, and the corrected matrix uses the same controls, k and sets as the factors.
                    # KIT-129 third pass item 3: the technical-replicate design (the declared units as the replicate
                    # sets) and first-pass nulls (its controls; the replicate sets the design resolves) as well.
                    replicate_sets <- protRuvModelReplicateSets(normalized, parameters$ruv_design, parameters$grouping)
                    # KIT-129 fifth pass item 3: the listed proteins of the table are the controls (arm 8).
                    list_controls <- NULL
                    unmatched <- character()
                    if (!is.null(listed)) {
                        protein_ids <- as.character(normalized@protein_quant_table[[normalized@protein_id_column]])
                        # KIT-322: the list is written in the import spelling; match it against the table as the accession
                        # clean-up left it (without that clean-up's key map the entries match as listed).
                        translation <- ruvTranslateControlList(listed, protein_ids, normalized@args)
                        if (!any(translation$rows)) {
                            cli::cli_abort(sprintf("none of the %d listed control identifiers is a protein of this data set", length(listed)),
                                class = "workflow_execution_invalid", call = NULL)
                        }
                        unmatched <- warnRuvSuppliedListUnmatched(listed, listed[translation$found], "proteins")
                        list_controls <- translation$rows
                    }
                    # KIT-129 fifth pass item 4: with a supplied list the separation rule reads that list (arm 22 of
                    # simulator S1), not the sweep's own controls; its plot is the one shown.
                    if (!is.null(listed) && identical(parameters$ruv_k_rule, "sweep_bounded")) {
                        separated <- protRuvSeparationRuleK(normalized, list_controls, parameters$grouping)
                        resolved$k <- separated$k
                        ruv_result$best_cancor_plot <- ggplot2::ggplotGrob(stripProtNormQcPlotOwners(separated$plot))
                    }
                    ruv_model <- computeProtRuvModelFactors(normalized,
                        ruv_k = if (!identical(parameters$ruv_k_rule, "num_sv_be")) resolved$k, ruv_k_rule = parameters$ruv_k_rule,
                        controls = list_controls,
                        ruv_grouping_variable = replicate_sets, ruv_k_seed = parameters$ruv_k_seed %||% RUV_FACTOR_COUNT_SEED,
                        ruv_design = switch(parameters$ruv_design, first_pass_nulls = "first_pass_nulls", supplied_controls = "supplied_controls",
                            "groups_all_features"),
                        ruv_batch_column = if (batch_design) parameters$ruv_batch_column,
                        ruv_first_pass_control_share = first_pass_parameters$share, ruv_first_pass_control_min = first_pass_parameters$min)
                    applied <- identical(ruv_model$status, "ok")
                    resolved$k <- ruv_model$k
                    resolved$controls <- if (applied) ruv_model$controls else NA
                    resolved$percentage <- if (applied) 100 * mean(ruv_model$controls) else NA
                    # Audit F-05: the result every reader takes (the panel text, the study parameters, the optimisation
                    # RDS, the reports) names what was used: every protein a control, the k of the factors. The
                    # control selection's own values (the sweep's, or the manual percentage's) stay as a diagnostic;
                    # the canonical-correlation plot and the optimisation table are that selection's too.
                    if (!is.null(ruv_result)) ruv_result$sweep_diagnostic <-
                        ruv_result[c("best_percentage", "best_k", "best_control_genes_index")]
                    ruv_result$best_percentage <- resolved$percentage
                    ruv_result$best_k <- ruv_model$k
                    ruv_result$best_control_genes_index <- if (applied) ruv_model$controls
                    ruv_result$ruv_design <- protRuvModelDesign(ruv_model)
                    # KIT-129 item 3: the rule that gave k, the count's record (for `plotRuvFactorCount`) and whether RUV
                    # was applied, by the names the other omics' products use.
                    ruv_result$ruv_k_rule <- ruv_model$ruv_k_rule
                    ruv_result$ruv_k_estimate <- ruv_model$ruv_k_estimate
                    ruv_result$k_estimate <- ruv_model$k_estimate
                    ruv_result$ruv_applied <- applied
                    ruv_result$ruv_not_applied_reason <- ruv_model$reason
                    # KIT-129 fifth pass item 3: the supplied list by section 1e's names (its hash, the ids listed, those not
                    # found); the controls used are `ruv_model$control_count`.
                    if (!is.null(listed)) {
                        ruv_result$ruv_control_rule <- "supplied_list"
                        ruv_result[c("ruv_control_list_sha256", "ruv_control_list_count")] <- list(parameters$ruv_control_list_sha256,
                            length(listed))
                        ruv_result$ruv_control_list_unmatched <- unmatched
                        # KIT-322: what the clean-up's key map did to the list, only when the map was in force.
                        if (isTRUE(translation$in_force)) ruv_result[names(ruvTranslationRecordFields(translation))] <-
                            ruvTranslationRecordFields(translation)
                        # KIT-312: the listed controls the quality filters kept although they failed a rule.
                        kept_exempt <- qcKeptByExemptionIds(normalized@args)
                        if (!is.null(kept_exempt)) ruv_result$ruv_control_count_kept_by_exemption <- length(kept_exempt)
                    }
                    # KIT-129 integration item 3: the count beside a k the user chose (section 1e), once, here; and the
                    # seed the count was (or would be) made with.
                    ruv_result$ruv_k_seed <- as.integer(parameters$ruv_k_seed %||% RUV_FACTOR_COUNT_SEED)
                    if (identical(parameters$ruv_k_rule, "user")) {
                        # VAL-1257: the count is made, as the factors are, on the ordinary samples.
                        estimating <- omicsOrdinaryRows(normalized@design_matrix)
                        samples <- as.character(estimating[[normalized@sample_id]])
                        technical <- resolveProtTechnicalReplicateBlock(estimating, normalized@group_id,
                            normalized@technical_replicate_id)
                        beside <- recordRuvFactorCountBesideUserK(as.matrix(normalized@protein_quant_table[, samples, drop = FALSE]),
                            estimating[[parameters$grouping]], ruv_result$ruv_k_seed,
                            units = if (isTRUE(technical$technical)) technical$block)
                        ruv_result$ruv_k_estimate <- beside$k_estimate
                        ruv_result$ruv_k_estimate_reason <- beside$k_estimate_reason
                        ruv_result$k_estimate <- beside$estimate
                    }
                    if (applied) {
                        corrected <- ruvIII_C_VaryingFn(protRuvGroupReplicateObject(normalized),
                            ruv_grouping_variable = replicate_sets, ruv_number_k = resolved$k, ctrl = resolved$controls)
                        # KIT-312: the clean-up after RUV is not exempt: the protected list does not travel into it.
                corrected@args[[QC_PROTECTED_ARGS_KEY]] <- NULL
                corrected <- removeRowsWithMissingValuesPercentFn(theObject = corrected)
                        corrected <- attachProtRuvModelFactors(corrected, normalized, ruv_model)
                    }
                    # KIT-129 fourth pass item 4: the factor-tied-to-groups check on this run's W (decision M27).
                    # VAL-1257: pooled samples are not in the statistic.
                    warned <- omicsOrdinaryFactors(ruv_model$W, normalized@design_matrix, normalized@sample_id)
                    ruv_result$ruv_group_association <- ruvGroupAssociationCheck(warned, ruvFactorGroups(warned,
                        normalized@design_matrix, normalized@sample_id, normalized@group_id), "proteomics", parameters$ruv_design,
                        ruv_model$ruv_k_rule, ruv_model$k, ruv_result$ruv_k_estimate %||% NA_integer_)
                    # KIT-313: the joint check under the design first_pass_nulls at the current rule only (VAL-592: the earlier rule
                    # runs no check and records none of its fields); a refusal stops the step before its checkpoint.
                    if (identical(parameters$ruv_design, "first_pass_nulls") && ruvFirstPassCurrent()) {
                        # VAL-1257: the factors are tested against the groups of the ordinary samples.
                        tested <- omicsOrdinaryFactors(ruv_model$W, normalized@design_matrix, normalized@sample_id)
                        check <- ruvDesignCorrelationCheck(tested, ruvFactorGroups(tested, normalized@design_matrix,
                            normalized@sample_id, normalized@group_id), "proteomics", "RUV-III")
                        ruvSignalDesignCorrelation(check, "proteomics", first_pass_parameters$share %||% NA_real_, ruv_model$k)
                        ruv_result$ruv_first_pass <- ruvFirstPassRecordFields(check, first_pass_parameters$share,
                            first_pass_parameters$min, "RUV-III")
                    }
                    ruv_model$W <- ruv_model$controls <- ruv_model$k_estimate <- NULL
                } else {
                corrected <- ruvIII_C_VaryingFn(normalized,
                    ruv_grouping_variable = parameters$grouping, ruv_number_k = resolved$k, ctrl = resolved$controls)
                # KIT-312: the clean-up after RUV is not exempt: the protected list does not travel into it.
                corrected@args[[QC_PROTECTED_ARGS_KEY]] <- NULL
                corrected <- removeRowsWithMissingValuesPercentFn(theObject = corrected)
                }
                # A count of 0 under the new design applies no RUV: the final state is the normalised one, declaring
                # the design without factors (KIT-129 integration item 2), so that its DA is the new design's.
                # KIT-312 (VAL-553): the supplied controls leave the final tables, applied or not.
                supplied_removed <- !is.null(listed) && ruvSuppliedControlsRemovedInForce()
                if (supplied_removed) {
                    # KIT-322: the control rows, in the table's spelling (the listed entries themselves without the key map).
                    table_ids <- as.character(normalized@protein_quant_table[[normalized@protein_id_column]])
                    controls_removed <- sort(intersect(listed, table_ids), method = "radix")
                    if (isTRUE(translation$in_force)) controls_removed <- sort(unique(table_ids[translation$rows]), method = "radix")
                }
                # Without a key map the listed entries themselves are dropped from every table, as before KIT-322.
                without_controls <- function(final) if (supplied_removed) dropProtSuppliedControls(final,
                    if (isTRUE(translation$in_force)) controls_removed else listed) else final
                final_reference <- if (factors_in_model && !applied) {
                    store$checkpoint(without_controls(declareProtRuvNoFactors(normalized, c(list(ruv_design = parameters$ruv_design,
                        ruv_batch_column = if (batch_design) parameters$ruv_batch_column),
                        ruv_model[c("ruv_k_rule", "ruv_k_estimate", "reason")]))), "ruv-none-science", from = normalized_reference)
                } else store$checkpoint(without_controls(corrected), "ruv-science", from = normalized_reference)
                corrected <- NULL
                best_k <- resolved$k
                controls <- resolved$controls
                best_percentage <- resolved$percentage
            }
            normalized <- NULL
            value <- list(normalized = normalized_reference, final = final_reference, ruv_result = ruv_result,
                best_k = best_k, controls = controls, percentage = best_percentage,
                parameters = parameters[c("norm_method", "ruv_mode", "auto_percentage_min", "auto_percentage_max",
                    "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", "ruv_k", "grouping")])
            # Only when a sample was removed, so that every other product is as before.
            if (length(removed)) value$samples_removed <- removed
            # KIT-312: the supplied controls removed at the end of the step and their digest
            if (!is.null(controls_removed)) value[c("ruv_controls_removed", "ruv_controls_removed_sha256")] <- list(controls_removed,
                trxControlListSha256(controls_removed))
            # Audit F-08: a skipped RUV step applied no design, so none is recorded on its product; the design none is
            # recorded as itself (KIT-129 integration item 2).
            if (none || batch_only) value$parameters[c("ruv_design", "ruv_k_rule", "ruv_k_seed")] <- parameters[c("ruv_design", "ruv_k_rule", "ruv_k_seed")]
            if (batch_design) {
                value$parameters["ruv_batch_column"] <- parameters["ruv_batch_column"]
                value$parameters$ruv_batch_levels <- batch_levels
            }
            if (factors_in_model && parameters$ruv_mode != "skip") {
                value$parameters[c("ruv_design", "ruv_k_rule", "ruv_k_seed")] <- parameters[c("ruv_design", "ruv_k_rule", "ruv_k_seed")]
                if (supplied) value$parameters[RUV_SUPPLIED_LIST_PARAMETERS] <- parameters[RUV_SUPPLIED_LIST_PARAMETERS]
                value$ruv_model <- c(list(ruv_design = protRuvModelDesign(ruv_model)), ruv_model)
            }
            value
        },
        # KIT-187 (VAL-71, D2): the clean-up after RUV decides by counts; a recorded step without this marker replays
        # with the earlier rounded-percentage comparison (`workflowReplayRuleMarkers`). KIT-242 Part C (VAL-242 OD-4 (c)):
        # the normalisation's handling of a sample with no value, likewise. KIT-280 (VAL-354): the clean-up counts only an absent value as missing
        # (`threshold_values_in_filter`; neither it nor strict mode was measured), a recorded step without the marker replays
        # with the earlier rule.
        fixed = c(list(missing_value_comparison = "counts", protein_normalisation_fallback = "remove",
            threshold_values_in_filter = "present", ruv_supplied_controls = "removed"), ruvFirstPassMarkerFixed(), ruvBatchSeFixed()))
}

#' Today's normalisation declaration takes none of the new design's parameters (KIT-126 audit F-06, KIT-129 B1): its
#' identity reads its ten parameters only, so `runSavedOperation` calls this before the identity, and a request that
#' names the new design is refused rather than served today's saved product. The condition is the legacy refusal of
#' every omic (`workflow_execution_invalid`).
#' @param parameters A request's parameters.
#' @return `parameters`, invisibly.
#' @noRd
assertProtNormLegacyRuvParameters <- function(parameters) {
    if (!is.null(parameters[["ruv_design", exact = TRUE]])) {
        cli::cli_abort(c("the normalisation declaration of today's design was handed ruv_design = {.val {parameters$ruv_design}}",
            i = "declare it with diaNormalizationOperation(\"declared\")"), class = "workflow_execution_invalid", call = NULL)
    }
    given <- Filter(\(name) !is.null(parameters[[name, exact = TRUE]]), c(PROT_NORM_RUV_K_PARAMETERS, "ruv_control_ids",
        RUV_SUPPLIED_LIST_PARAMETERS))
    if (length(given)) {
        cli::cli_abort(c("the normalisation declaration of today's design takes no k rule; the request carries {.val {given}}",
            i = "declare it with diaNormalizationOperation(\"declared\")"), class = "workflow_execution_invalid", call = NULL)
    }
    invisible(parameters)
}

#' The new design's k parameters of the classic normalisation (KIT-129 item 3), after `ruv_design`.
#' @noRd
PROT_NORM_RUV_K_PARAMETERS <- c("ruv_k_rule", "ruv_k_seed")

#' The k rule of the classic new design agrees with the step's mode (KIT-129 item 3): the user's k under `manual`, the
#' estimated count or the separation rule under `automatic`; a seed is a whole number or NULL (the default seed).
#' @param parameters The declaration's parameters.
#' @return `parameters`, invisibly; an error of class `workflow_execution_invalid` otherwise.
#' @noRd
assertProtRuvModelKRule <- function(parameters) {
    invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
    rule <- parameters$ruv_k_rule
    if (identical(parameters$ruv_mode, "skip")) return(invisible(parameters))
    if (!checkmate::test_choice(rule, RUV_K_RULES)) invalid(paste("ruv_k_rule must be one of", paste(RUV_K_RULES, collapse = ", ")))
    if (identical(parameters$ruv_mode, "manual") != identical(rule, "user")) {
        invalid("ruv_k_rule is user with ruv_mode manual, and num_sv_be or sweep_bounded with ruv_mode automatic")
    }
    if (!is.null(parameters$ruv_k_seed) && !checkmate::test_int(parameters$ruv_k_seed)) invalid("ruv_k_seed must be a whole number")
    invisible(parameters)
}

#' Run or reuse the normalisation + RUV declaration and publish its outputs.
#' @param settings Plain list of the normalisation settings (`norm_method`, `ruv_mode`, the RUV fields,
#'   `color_variable`, `shape_variable`); the module edge builds it from its inputs.
#' @param workflow,norm_data,paths Existing GUI owners and publication paths.
#' @param omic_type,experiment_label Existing publication labels.
#' @param post_qc,ruv_qc,grouping Existing callbacks.
#' @return TRUE after science, required tables and plots have completed.
#' @noRd
#' Save a display table (KIT-018): a bounded data frame the module renders, saved once as a result table
#' (content-addressed, so a repeated save is a hit) and paged on demand by `readDIADisplayTablePage`.
#' @param manager Session owner.
#' @param table Data frame; NULL or zero rows save nothing.
#' @return Table reference, or NULL.
#' @noRd
saveWorkflowDisplayTable <- function(manager, table) {
    if (!is.data.frame(table) || !nrow(table) || !ncol(table)) return(NULL)
    # Only atomic columns are displayable and saveable (a g:Profiler result carries list columns such as
    # `parents`); the module's download handlers keep the full frame.
    table <- as.data.frame(table, stringsAsFactors = FALSE)
    table <- table[vapply(table, function(column) is.atomic(column) && is.null(dim(column)), logical(1))]
    if (!ncol(table)) return(NULL)
    saveDIATableComponent(manager$.context, table)
}

#' DIA name of `saveWorkflowDisplayTable` (KIT-045): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `saveWorkflowDisplayTable`.
#' @return What `saveWorkflowDisplayTable` returns.
#' @noRd
saveDIADisplayTable <- saveWorkflowDisplayTable

#' Read one page of a saved display table (KIT-018), optionally restricted to the rows whose `filter$column`
#' equals `filter$value` (the column is scanned in 10,000-row reads; the selected rows are read by ordinal).
#' @param reference Table reference from `saveDIADisplayTable`.
#' @param columns Columns to read; NULL for every column the table has.
#' @param filter NULL or `list(column, value)`.
#' @param offset,limit Page position and size (at most 10,000 rows per read).
#' @return `list(data, rows)`: the page and the matching row count.
#' @noRd
readWorkflowDisplayTablePage <- function(reference, columns = NULL, filter = NULL, offset = 0L, limit = 1000L,
    manager = getDIAActiveManager()) {
    # KIT-017 screen run: the widget's page requests are served by Shiny's request handler, which carries no
    # reactive domain and no open scope, so a render resolves the owner once and the pager passes it here.
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("no state owner for the display table page", class = "dia_owner_missing")
    store <- manager$.context$store
    if (!isWorkflowTableReference(reference)) cli::cli_abort("not a saved display table", class = "saved_entity_invalid")
    scope <- newWorkflowTableReadScope(store, reference, "duckdb")
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    if (is.null(columns)) columns <- scope$metadata$columns
    rows <- reference$metadata$shape[[1L]]
    read <- function(columns, offset, limit) readSavedWorkflowTable(store, reference, columns, offset = offset,
        limit = limit, scope = scope, reader = "duckdb")$data
    if (is.null(filter)) return(list(data = read(columns, offset, limit), rows = rows))
    selected <- integer()
    at <- 0L
    while (at < rows) {
        count <- min(10000L, rows - at)
        part <- read(filter$column, at, count)
        selected <- c(selected, at + which(part[[filter$column]] == filter$value))
        at <- at + count
    }
    chosen <- selected[seq.int(offset + 1L, length.out = max(0L, min(limit, length(selected) - offset)))]
    page <- if (length(chosen)) readWorkflowSelectedOrdinals(store, reference, columns, chosen, scope = scope) else
        read(columns, 0L, 1L)[0L, , drop = FALSE]
    list(data = page, rows = length(selected))
}

#' DIA name of `readWorkflowDisplayTablePage` (KIT-045): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `readWorkflowDisplayTablePage`.
#' @return What `readWorkflowDisplayTablePage` returns.
#' @noRd
readDIADisplayTablePage <- readWorkflowDisplayTablePage

#' A server-side page filter for the table widget over a saved table (KIT-024): the widget asks for a page
#' (`start`, `length`, `draw`) and the store serves it through `read_page(offset, limit)`; ordering and searching
#' are not applied (the renders disable them), so the row count is the table's. Without an installed pager
#' (`pager$read` NULL: an in-memory table) the widget's own filter runs.
#' @param pager Environment with `read` (`function(offset, limit)` returning a data frame) and `rows`.
#' @return `function(data, params)` for `DT::renderDT(funcFilter = )`.
#' @noRd
workflowDisplayTableFilter <- function(pager) {
    default_filter <- utils::getFromNamespace("dataTablesFilter", "DT")
    # The widget reads each row as an array, so the page is unnamed the way the widget's own filter unnames it
    # (KIT-017 screen run: a named page serialised as objects and the widget's error dialog blocked the browser).
    clean <- utils::getFromNamespace("cleanDataFrame", "DT")
    function(data, params) {
        if (is.null(pager$read)) return(default_filter(data, params))
        rows <- as.integer(pager$rows)
        start <- max(0L, as.integer(params$start %||% 0L))
        length <- as.integer(params$length %||% 10L)
        if (is.na(length) || length < 0L) length <- rows
        length <- min(max(length, 1L), 10000L)
        page <- if (start < rows) pager$read(start, length) else pager$read(0L, 1L)[0L, , drop = FALSE]
        page <- as.data.frame(lapply(page, function(column)
            if (is.factor(column) || inherits(column, c("Date", "POSIXt"))) as.character(column) else column),
            stringsAsFactors = FALSE, check.names = FALSE)
        rownames(page) <- NULL
        if (!identical(params$escape, "false")) for (j in seq_len(ncol(page)))
            if (is.character(page[[j]])) page[[j]] <- htmltools::htmlEscape(page[[j]])
        list(draw = as.integer(params$draw %||% 0L), recordsTotal = rows, recordsFiltered = rows, data = clean(page),
            DT_rows_all = seq_len(rows), DT_rows_current = seq.int(start + 1L, length.out = nrow(page)))
    }
}

#' DIA name of `workflowDisplayTableFilter` (KIT-045): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `workflowDisplayTableFilter`.
#' @return What `workflowDisplayTableFilter` returns.
#' @noRd
diaDisplayTableFilter <- workflowDisplayTableFilter

#' The table widget options the paged renders share (KIT-024): server-side pages, no client ordering or search
#' (the store serves rows in source order), a visible row count.
#' @noRd
diaDisplayTableOptions <- function(page_length = 25L, ...) list(pageLength = page_length, ordering = FALSE,
    searching = FALSE, serverSide = TRUE, processing = TRUE, ...)

#' The copy, CSV and Excel buttons of a table paged from the store (A27). The widget holds only the page on screen, so
#' these save that page and say so; the whole table is the download button beside the table. DRAFT WORDING FOR THE OWNER.
#' @return A list of DataTables button definitions.
#' @noRd
diaDisplayTablePageButtons <- function() list(list(extend = "copy", text = "Copy this page"),
    list(extend = "csv", text = "CSV (this page)"), list(extend = "excel", text = "Excel (this page)"))

#' The enrichment method an `EnrichmentResults` object was produced with (KIT-024): `clusterprofiler` when its
#' entries are `enrichResult` objects, else `gprofiler2`.
#' @noRd
diaEnrichmentMethodOf <- function(results) {
    for (contrast in names(results@enrichment_data)) for (direction in names(results@enrichment_data[[contrast]])) {
        entry <- results@enrichment_data[[contrast]][[direction]]
        if (isS4(entry) && methods::is(entry, "enrichResult")) return("clusterprofiler")
        if (is.list(entry)) return("gprofiler2")
    }
    "gprofiler2"
}

#' The RUV optimisation result of the accepted normalisation (KIT-018): read from the saved normalisation
#' product the current normalised state references, never from a module copy or an RDS file.
#' @param manager Session owner; NULL or a non-reference owner gives NULL.
#' @return The `ruv_result` list the normalisation declaration produced, or NULL before normalisation.
#' @noRd
resolveDIARuvOptimizationResult <- function(manager) {
    if (!usesDIAReferenceStates(manager)) return(NULL)
    history <- manager$getHistory()
    for (state in intersect(c("correlation_filtered", "ruv_corrected", "normalized"), history)) {
        record <- tryCatch(readDIAStateMetadata(manager, getDIAStateReference(manager, state))$data, error = function(e) NULL)
        product <- record$products$normalization_science
        if (!is.null(product)) return(hydrateSavedWorkflowEntity(manager$.context$store, product)$value$ruv_result)
    }
    NULL
}

#' The RUV mode and grouping of the run that produced the accepted RUV result (KIT-122, audit F2): the declared
#' parameters its saved product carries (`grouping` for the normalisation, `ruv_grouping_variable` for the DIA_LIMPA
#' covariates), read from the head state's product, else from the newest state that references one (after the DIA
#' route's correlation filter, or an Open). The tab's RUV summary reads this, never the tab's inputs.
#' @param manager Session owner; NULL or a non-reference owner gives NULL.
#' @return `list(ruv_mode, grouping)`, or NULL before normalisation.
#' @noRd
resolveDIARuvRunDescription <- function(manager) {
    if (!usesDIAReferenceStates(manager)) return(NULL)
    states <- unique(c(manager$current_state, rev(manager$getHistory())))
    for (state in intersect(states, c("ruv_covariates", "correlation_filtered", "ruv_corrected", "normalized"))) {
        metadata <- tryCatch(readDIAStateMetadata(manager, getDIAStateReference(manager, state)), error = function(e) NULL)
        record <- metadata$data
        product <- record$products$ruv_covariates_science %||% record$products$normalization_science
        if (is.null(product)) next
        value <- hydrateSavedWorkflowEntity(manager$.context$store, product)$value
        parameters <- value$parameters
        # KIT-129 (audit F2): a declared-rule run that applied no RUV (a count of 0, or a refused automatic k) is
        # described as such, whatever mode its parameters asked for.
        ruv_mode <- if (identical(value$ruv_applied, FALSE)) "none" else parameters$ruv_mode
        # KIT-216 (I04): the normalisation method of the same run (the product's parameters, else the state's config).
        return(list(ruv_mode = ruv_mode, grouping = parameters$grouping %||% parameters$ruv_grouping_variable,
            norm_method = parameters$norm_method %||% metadata$config$norm_method))
    }
    NULL
}

#' KIT-216 (I04, P08, E-5): the between-sample normalisation method of the run, for the session file. On DIA, LFQ and
#' TMT the method of the normalisation product `resolveDIARuvRunDescription` resolves (`run`), else that state's config;
#' on DIA with limpa the protein QC step `protein_normalised`'s method when it is in the active history, else "none" once
#' the route has a normalised table; the tab's selector only before any normalisation.
#' @param manager The session's owner.
#' @param run `resolveDIARuvRunDescription(manager)`.
#' @param selector The tab's selector value.
#' @return A method name, or `selector`.
#' @noRd
resolveDIANormalisationMethod <- function(manager, run, selector) {
    if (!usesDIAReferenceStates(manager)) return(selector)
    history <- diaStateHistory(manager)
    if (identical(manager$workflow_type, "DIA_LIMPA")) {
        if ("protein_normalised" %in% history) {
            config <- tryCatch(readDIAStateMetadata(manager, getDIAStateReference(manager, "protein_normalised"))$config,
                error = function(e) NULL)
            method <- config$outcomes$norm_method %||% config$norm_method
            if (!is.null(method)) return(method)
        }
        normalised <- any(c("ruv_covariates", "ruv_corrected", "correlation_filtered") %in% history)
        return(if (normalised) "none" else selector)
    }
    run$norm_method %||% selector
}

#' The in-process normalisation: the gate, the request, the compute half, the commit and the publication half.
#' @param pre_qc KIT-182 (F-e): the tab's pre-normalisation figure generator, called when the run's source differs from
#'   the table the figures were drawn from (`diaNormalizationRequest`'s `redraw_pre`), before the publication copies
#'   them; NULL draws nothing, as before.
#' @noRd
runDIAReferenceNormalization <- function(settings, workflow, norm_data, paths, omic_type,
    experiment_label, post_qc, ruv_qc, grouping, pre_qc = NULL) {
    prior_plot <- ggplot2::get_last_plot()
    on.exit(ggplot2::set_last_plot(prior_plot), add = TRUE)
    manager <- workflow$state_manager
    withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "normalization")
        request <- diaNormalizationRequest(manager, settings, norm_data, grouping())
        # KIT-257 (VAL-250): the earlier run's own files go before anything is drawn, computed or committed.
        removed <- removeProtNormOwnFiles(paths, "normalization")
        # AUDIT-KIT-257-impl I05: a failure after the removal carries the removed files, for the tab's notice.
        withProtNormRemovedFiles(removed, {
            if (isTRUE(request$redraw_pre) && is.function(pre_qc)) pre_qc()
            run <- computeDIAReferenceNormalization(manager, request$source, request$parameters)
            commit <- diaNormalizationCommit(manager, settings, run)
            if (!is.null(commit)) commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
            publishDIAReferenceNormalization(manager, settings, run, workflow, norm_data, paths, omic_type, experiment_label,
                post_qc, ruv_qc)
        })
    })
}

# --- KIT-182 (VAL-48, VAL-91, VAL-99): the normalisation reads the current quality-control result ---

#' The normalisation tab's own states (KIT-182): pressed there, "Run Normalization & RUV" re-runs from the table the
#' previous run read (the restore treats the same three names as "normalisation active").
#' @noRd
DIA_NORMALISATION_TAB_STATES <- c("normalized", "ruv_corrected", "correlation_filtered")

#' The save labels that mark a table as normalised (KIT-182): the tab's own states and the normalisation's
#' between-sample checkpoint, saved by the operation's store as `owner:normalized-science`.
#' @noRd
DIA_NORMALISED_LABELS <- c(DIA_NORMALISATION_TAB_STATES, "owner:normalized-science")

#' The heads on which a protein quality-control step is refused by name (KIT-182, VAL-91 D1): the normalisation's and the
#' DIA_LIMPA RUV covariates' states, the correlation filter's, and the result table enrichment commits after DA.
#' @noRd
DIA_QC_REFUSED_HEADS <- c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered", "enrichment_completed")

#' The quality-control steps as the Quality Control tab names them (KIT-182), for the refusals' "Revert until" step.
#' @noRd
DIA_QC_STEP_TITLES <- c(protein_s4_initial = "the design step (before quality control)",
    protein_s4_created = "IQ Protein Rollup", protein_accession_cleaned = "Accession Cleanup",
    protein_intensity_filtered = "Protein Intensity Filter", duplicates_removed = "Duplicate Removal",
    protein_replicate_filtered = "Protein Replicate Filter", protein_dpc_quant = "DPC Quantification",
    protein_normalised = "Between-Sample Normalisation", peptide_count_filtered = "Peptide Count Filter")

#' The peptide quality-control steps as the Quality Control tab names them, for `assertQcStepNotApplied`'s refusal
#' (KIT-279; with `DIA_QC_STEP_TITLES`, draft wording for the owner's pass).
#' @noRd
DIA_QC_PEPTIDE_STEP_TITLES <- c(qvalue_filtered = "Q-Value Filter", protein_peptide_filtered = "Protein Evidence",
    precursor_rollup = "Precursor Rollup", intensity_filtered = "Intensity Filter",
    sample_filtered = "Sample Quality", replicate_filtered = "Replicate Filter",
    imputed = "Imputation", log2_matrix = "Log2 Matrix",
    peptide_accession_cleaned = "Peptide Accession Cleanup")

#' A saved state's bounded record for the lineage checks (KIT-182), or NULL when it is not a readable component
#' checkpoint (a legacy payload, or no component metadata): logged, and the caller keeps today's outcome.
#' @param manager Session owner.
#' @param reference Saved state descriptor, or NULL.
#' @return The record's `data` (the component checkpoint), or NULL.
#' @noRd
readDIALineageRecord <- function(manager, reference) {
    if (!isSavedWorkflowReference(reference)) return(NULL)
    unread <- function(condition) {
        logger::log_info(paste("KIT-182: a state record was not read for the normalisation lineage:",
            conditionMessage(condition)))
        NULL
    }
    tryCatch(readComponentMetadata(manager, reference)$data,
        saved_entity_unsupported = unread, saved_entity_corrupt = unread)
}

#' Whether a protein state has normalisation in its lineage (KIT-182, the ticket's 7.1): (i) its record carries the
#' normalisation product; or (ii) a reference among its record's cumulative dependencies was saved under a
#' normalisation label (`DIA_NORMALISED_LABELS`: the label every descriptor keeps unaltered); or (iii), for the head
#' only, the head was adopted from a legacy session (`adopted` provenance) with `normalized` or `ruv_corrected` earlier
#' in the active history.
#' @param manager Session owner.
#' @param spec The state's record (`readDIALineageRecord`).
#' @param head TRUE when `spec` is the head's record, which enables clause (iii).
#' @return TRUE or FALSE.
#' @noRd
diaNormalisedLineage <- function(manager, spec, head = FALSE) {
    if (!is.null(spec$products$normalization_science)) return(TRUE)
    labelled <- vapply(spec$dependencies, function(dependency)
        is.list(dependency) && isTRUE(dependency$identity$parameters %in% DIA_NORMALISED_LABELS), logical(1))
    if (any(labelled)) return(TRUE)
    if (!head || !isTRUE(manager$.context$snapshot$step_provenance[[manager$current_state]]$adopted)) return(FALSE)
    history <- diaStateHistory(manager)
    any(match(c("normalized", "ruv_corrected"), history) < match(manager$current_state, history), na.rm = TRUE)
}

#' The last quality-control step before normalisation, as the Quality Control tab names it (KIT-182, the ticket's 7.3):
#' the active history walked back from the position before its first normalisation-tab state (from the head's position
#' when there is none), to the first state whose record satisfies neither lineage clause (i) nor (ii).
#' @param manager Session owner.
#' @return The step's title (`DIA_QC_STEP_TITLES`), or "the peptide quality-control steps" for any other state.
#' @noRd
diaPreNormalisationStepName <- function(manager) {
    history <- diaStateHistory(manager)
    tab <- which(history %in% c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered"))
    start <- if (length(tab)) tab[[1L]] - 1L else match(manager$current_state, history, nomatch = length(history))
    title <- function(state) if (isTRUE(state %in% names(DIA_QC_STEP_TITLES))) DIA_QC_STEP_TITLES[[state]] else
        "the peptide quality-control steps"
    for (state in rev(history[seq_len(start)])) {
        spec <- readDIALineageRecord(manager, getDIAStateReference(manager, state))
        if (is.null(spec) || !diaNormalisedLineage(manager, spec)) return(title(state))
    }
    title(NA_character_)
}

#' The refusal of "Run Normalization & RUV" on a normalised input (KIT-182, VAL-91 D1; wording proposed, VAL-41).
#' @param manager Session owner.
#' @noRd
abortDIANormalisedInput <- function(manager) {
    rlang::abort(paste0("this normalisation would start from a table that has already been normalised ",
        "(quality-control steps were applied after normalisation, or the project recorded a normalised table as its ",
        "starting table), so it cannot be normalised again. In the Quality control tab press \"Undo last step\" until the step ",
        "before the one you want to change is current, apply that step and the later steps again, then press ",
        "\"Run Normalisation & RUV\" again."),
        class = "prot_norm_input_after_normalisation")
}

#' Today's chain for a press at the tab's own state (KIT-182 `guard`): a source saved under a normalisation-tab state's
#' name, or whose record satisfies lineage clause (i) or (ii), is refused; a NULL source, a value that is not a saved
#' reference or an unreadable record passes unchanged (today's outcome).
#' @param manager Session owner.
#' @param source The candidate source.
#' @return `source`.
#' @noRd
guardDIANormalizationSource <- function(manager, source) {
    if (!isSavedWorkflowReference(source)) return(source)
    normalised <- isTRUE(source$identity$parameters %in% DIA_NORMALISATION_TAB_STATES)
    if (!normalised) {
        spec <- readDIALineageRecord(manager, source)
        normalised <- !is.null(spec) && diaNormalisedLineage(manager, spec)
    }
    if (normalised) abortDIANormalisedInput(manager)
    source
}

#' The states the normalisation tab (and what follows it) adds after the Quality Control tab's table (G1-06).
#' @noRd
DIA_AFTER_QC_STATES <- c(DIA_NORMALISATION_TAB_STATES, "ruv_covariates", "enrichment_completed")

#' The state holding the Quality Control tab's current table (G1-06): the last state of the active history before any
#' normalisation-tab state. "initial" means every step, and the saved design, was undone.
#' @param manager Session owner.
#' @return A state name.
#' @noRd
diaQcTableState <- function(manager) {
    history <- diaStateHistory(manager)
    after <- which(history %in% DIA_AFTER_QC_STATES)
    if (length(after) && after[[1L]] == 1L) return("initial")
    history[[if (length(after)) after[[1L]] - 1L else length(history)]]
}

#' Whether the normalised table in the history was made from a table that is not the Quality Control tab's: every step
#' undone before the normalisation ("initial"), or another recorded input (a project of an earlier version, G1-06). An
#' old session adopted without any Quality Control state is as it was.
#' @param manager Session owner.
#' @param input The recorded normalisation input, or NULL (then only the first case can be told).
#' @return TRUE or FALSE.
#' @noRd
diaNormalisationStale <- function(manager, input = NULL) {
    if (!usesDIAReferenceStates(manager)) return(FALSE)
    after <- intersect(diaStateHistory(manager), DIA_AFTER_QC_STATES)
    if (!length(after)) return(FALSE)
    if (identical(diaQcTableState(manager), "initial")) return(!all(vapply(after, function(state)
        isTRUE(manager$.context$snapshot$step_provenance[[state]]$adopted), logical(1))))
    diaNormalisedAnotherTable(manager, input)
}

#' Set a stale normalisation (`diaNormalisationStale`) aside when its project is loaded: the history goes back to the
#' Quality Control tab's table and the results made from the other table are dropped, so that nothing can report them
#' and "Run Normalization & RUV" takes the current table. Saved files stay.
#' @param manager Session owner.
#' @param input The recorded normalisation input, or NULL.
#' @return NULL, or the notice to show.
#' @noRd
discardDIAStaleNormalisation <- function(manager, input) {
    if (!diaNormalisationStale(manager, input)) return(invisible(NULL))
    floor <- diaQcTableState(manager)
    selectDIAStateReference(manager, floor)
    context <- manager$.context
    snapshot <- context$snapshot
    snapshot$da_results <- snapshot$enrichment_results <- NULL
    snapshot$qc_sources$pre_normalization <- NULL
    publishDIAStateHead(context, snapshot)
    context$normalisation_undone <- TRUE
    context$native_extra_references[c("normalization_input_reference", "normalized_protein_obj", "ruv_normalized_obj",
        "correlation_filtered")] <- NULL
    lead <- paste("The normalised table saved in this project was made from a table that had since been undone in Quality",
        "Control, so it and the results made from it have been set aside. The saved files are still in the project folder.")
    covariates <- if (identical(manager$workflow_type, "DIA_LIMPA"))
        " press 'Compute RUV-III Covariates' if you use RUV-III," else ""
    paste(lead, if (identical(floor, "initial")) paste0("All Quality Control steps had been undone: ", DIA_SAVE_DESIGN_AGAIN,
        ", do the Quality Control steps, run the normalisation, apply or skip the correlation filter,", covariates,
        " then run the differential analysis again.") else paste0("Open the Normalisation tab and press 'Run Normalisation",
        " & RUV', apply or skip the correlation filter,", covariates, " then run the differential analysis again."))
}

#' Whether the table a normalisation recorded as its input is another table than the Quality Control tab's (G1-06).
#' FALSE when either record cannot be read.
#' @param manager Session owner.
#' @param input The recorded input reference, or NULL.
#' @return TRUE or FALSE.
#' @noRd
diaNormalisedAnotherTable <- function(manager, input) {
    if (!isSavedWorkflowReference(input)) return(FALSE)
    recorded <- readDIALineageRecord(manager, input)
    current <- readDIALineageRecord(manager, getDIAStateReference(manager, diaQcTableState(manager)))
    !is.null(recorded) && !is.null(current) && !identical(recorded$components, current$components)
}

#' How a design is saved again, also in a reopened project, whose builder is empty.
#' @noRd
DIA_SAVE_DESIGN_AGAIN <- paste("press 'Save Design' on the Design tab (in a reopened project press 'Import",
    "Existing Design' there instead and choose the project's own scripts/proteomics folder)")

#' The refusal of a normalisation when no table is left (G1-06): only a project saved after every step was undone.
#' @noRd
abortDIANoQcTable <- function() {
    rlang::abort(paste0("There is no table to normalise yet: ", DIA_SAVE_DESIGN_AGAIN,
        ", do the Quality Control steps, then come back here."),
        class = "prot_norm_no_qc_table")
}

#' DIA with limpa: a table recorded by an earlier normalisation, and the results made from it, leave the history when
#' the Quality Control tab's table is another one (G1-06: a project in which the undone table was already used), so
#' that "Run Normalization & RUV" starts from the current table.
#' @param manager,norm_data Session owner and the tab's state.
#' @return TRUE when the history was cut back, invisibly.
#' @noRd
returnDIALimpaToQcTable <- function(manager, norm_data) {
    if (!usesDIAReferenceStates(manager) || !manager$current_state %in% DIA_AFTER_QC_STATES ||
        !diaNormalisedAnotherTable(manager, norm_data$normalization_input_reference)) return(invisible(FALSE))
    selectDIAStateReference(manager, diaQcTableState(manager))
    norm_data$normalization_input_reference <- NULL
    invisible(TRUE)
}

#' The DIA_LIMPA covariates step's refusal of a table that is not the Quality Control tab's (G1-06), for the Apply and
#' the Skip, before anything is stored: the step was taking the correlation result remembered from before an Undo.
#' A no-op on any other route or owner.
#' @param manager,norm_data Session owner and the tab's state.
#' @return TRUE invisibly, or an error of class `prot_norm_no_qc_table` or `prot_ruv_covariates_input_stale`.
#' @noRd
assertDIARuvCovariatesCurrent <- function(manager, norm_data) {
    if (!usesDIAReferenceStates(manager) || !identical(manager$workflow_type, "DIA_LIMPA")) return(invisible(TRUE))
    refuse <- function(text) rlang::abort(text, class = "prot_ruv_covariates_input_stale")
    state <- diaQcTableState(manager)
    if (identical(state, "initial")) abortDIANoQcTable()
    spec <- readDIALineageRecord(manager, getDIAStateReference(manager, state))
    if (identical(spec$class, "PeptideQuantitativeData")) refuse(paste0("The Quality control tab has no protein table ",
        "at the moment. Finish the Quality Control steps, press 'Run Normalisation & RUV', apply or skip the ",
        "correlation filter, then press this button again."))
    # The correlation result belongs to this history only while its state is in it.
    if (!"correlation_filtered" %in% diaStateHistory(manager) ||
        diaNormalisedAnotherTable(manager, norm_data$normalization_input_reference))
        refuse(paste0("The table in the Quality control tab has changed since normalisation was last run. Press ",
            "'Run Normalisation & RUV', then apply or skip the correlation filter, then press this button again."))
    invisible(TRUE)
}

#' The normalisation's source (KIT-182, VAL-48; the ticket's 7.1). At the tab's own state (`normalized`,
#' `ruv_corrected`, `correlation_filtered`; checked first) the table the previous run read, as before (R3), so a
#' settings change never normalises a normalised table. Otherwise the head when it is a protein or peptide state with no
#' normalisation in its lineage (R1: the current quality-control result; a peptide head meets the operation's existing
#' refusal), refused when it has (R2: quality control applied after normalisation, in a session saved before the fix or
#' by a script). Any other head (a result table, an unreadable record): today's chain (R3). Every R3 result is guarded.
#' A NULL or non-reference owner keeps today's chain unguarded.
#' @param manager,norm_data Session owner and the tab's state.
#' @return The source reference.
#' @noRd
diaNormalizationSource <- function(manager, norm_data) {
    today <- function() norm_data$normalization_input_reference %||%
        manager$.context$snapshot$qc_sources$pre_normalization %||%
        getDIAStateReference(manager, "protein_replicate_filtered") %||% getDIAStateReference(manager)
    if (!usesDIAReferenceStates(manager)) return(today())
    # G1-06: with every step undone, the remembered table is not the user's table any more.
    if (identical(diaQcTableState(manager), "initial") && (identical(manager$current_state, "initial") ||
        diaNormalisationStale(manager))) abortDIANoQcTable()
    if (manager$current_state %in% DIA_NORMALISATION_TAB_STATES) return(guardDIANormalizationSource(manager, today()))
    head <- getDIAStateReference(manager)
    spec <- readDIALineageRecord(manager, head)
    if (!is.null(spec) && isTRUE(spec$class %in% c("ProteinQuantitativeData", "PeptideQuantitativeData"))) {
        if (!diaNormalisedLineage(manager, spec, head = TRUE)) return(head)
        abortDIANormalisedInput(manager)
    }
    guardDIANormalizationSource(manager, today())
}

#' The refusal of a protein quality-control Apply on a normalised table (KIT-182, VAL-91 D1). It decides by name
#' first (`DIA_QC_REFUSED_HEADS`); only then does it read the head's record (`readComponentMetadata` through
#' `readDIALineageRecord`, before any read of the history or provenance) and refuse a protein state with normalisation
#' in its lineage (a session saved before the fix). A no-op on a NULL or non-reference owner. Called first by the six
#' protein QC sub-tabs' steps in process and before their managed `apply`; not by the kernels, the registry handlers or
#' replay.
#' @param workflowData The workflow bus (`state_manager`).
#' @return TRUE invisibly, or an error of class `prot_qc_input_normalised`.
#' @noRd
assertProtQcHeadNotNormalised <- function(workflowData) {
    manager <- workflowData$state_manager
    if (is.null(manager) || !usesDIAReferenceStates(manager)) return(invisible(TRUE))
    refuse <- function() rlang::abort(paste0("quality-control steps cannot be applied to a table that has already ",
        "been normalised. To change quality control, press \"Undo last step\" in this tab until the step before the one you want ",
        "to change is current, then apply that step and the later steps again, and press \"Run Normalisation & RUV\" ",
        "again."), class = "prot_qc_input_normalised")
    if (isTRUE(manager$current_state %in% DIA_QC_REFUSED_HEADS)) refuse()
    spec <- readDIALineageRecord(manager, getDIAStateReference(manager))
    if (identical(spec$class, "ProteinQuantitativeData") && diaNormalisedLineage(manager, spec, head = TRUE)) refuse()
    invisible(TRUE)
}

#' The refusal of a Quality Control Apply of a step that is already applied to the table (KIT-279, VAL-359 (1)): its
#' state is in the active history, so applying it again would apply it a second time to its own result while the record
#' keeps one application. A first application after a Revert is allowed (Revert cuts the history). The pending resume of
#' a step's own outputs is not decided here: the in-process runners call this after their resume check, and the managed
#' check after it finds no publication waiting. A no-op on a NULL or non-reference owner. Not called by the kernels, the
#' registry handlers or the replay.
#' @param workflowData The workflow bus (`state_manager`).
#' @param state_name The state the step commits.
#' @return TRUE invisibly, or an error of class `prot_qc_step_applied`.
#' @noRd
assertQcStepNotApplied <- function(workflowData, state_name) {
    manager <- workflowData$state_manager
    if (is.null(manager) || !usesDIAReferenceStates(manager)) return(invisible(TRUE))
    if (!state_name %in% diaStateHistory(manager)) return(assertPeptideStepBeforeRollup(state_name, diaStateHistory(manager)))
    history <- diaStateHistory(manager)
    step <- qcUndoStepTitle(state_name)
    if (is.na(step)) step <- "This step"
    current <- qcUndoStepTitle(history[[length(history)]])
    presses <- length(history) - match(state_name, history) + 1L
    # A12 (UX review 2026-12-22): a plain notice that names the current step and how to redo this one. Q-value Filter and
    # IQ Protein Rollup go back further than one step in one press, so their own tab needs one press.
    how <- if (state_name %in% c("qvalue_filtered", "protein_s4_created"))
        paste0("press \"Undo\" on its own tab (one press undoes it and everything after it)") else
        paste0("press \"Undo last step\" ", presses, if (presses == 1L) " time" else " times")
    rlang::abort(paste0(step, " is already done; its result is on its tab. ",
        if (!is.na(current)) paste0("The table is now at: ", current, ". ") else "",
        "To redo it, ", how, ", then apply it and the later steps again."), class = "prot_qc_step_applied")
}

#' The plain refusal of a peptide step pressed after the protein rollup: the current table is then the protein table,
#' which the step cannot read.
#' @param state_name The state the step commits.
#' @param history The active history.
#' @return TRUE invisibly, or an error of class `prot_qc_step_applied` (shown as a plain notice).
#' @noRd
assertPeptideStepBeforeRollup <- function(state_name, history) {
    peptide <- c("protein_peptide_filtered", "precursor_rollup", "intensity_filtered", "replicate_filtered",
        "sample_filtered", "imputed", "peptide_accession_cleaned", "log2_matrix")
    rollup <- intersect(c("protein_s4_created", "protein_dpc_quant"), history)
    if (!state_name %in% peptide || !length(rollup)) return(invisible(TRUE))
    name <- qcUndoStepTitle(rollup[[1L]])
    rlang::abort(paste0(qcUndoStepTitle(state_name), " works on the peptide table, so it belongs before the protein rollup (",
        name, "). To apply it, press \"Undo last step\" until the table is back at the peptide steps, then apply it, ",
        name, " and the later steps again."), class = "prot_qc_step_applied")
}

#' The Quality Control step named by a state, as its tab names it, or NA for a state with no step name (A1, A12, S-2).
#' The normalisation-tab states that Undo also discards are named too, so the question can say so.
#' @param state A state name from the active history.
#' @return A step title, "the imported data" for the raw state, or NA_character_.
#' @noRd
qcUndoStepTitle <- function(state) {
    titles <- c(DIA_QC_STEP_TITLES, DIA_QC_PEPTIDE_STEP_TITLES, raw_data_s4 = "the imported data",
        normalized = "Normalisation", ruv_corrected = "RUV correction", ruv_covariates = "RUV covariates",
        correlation_filtered = "Correlation Filter", enrichment_completed = "Enrichment")
    if (length(state) != 1L || is.na(state)) return(NA_character_)
    if (state %in% names(titles)) return(titles[[state]])
    # G1-34: the lipidomics, metabolomics and transcriptomics states, named by what follows the omic's prefix.
    shared <- c(raw_data_s4 = "the saved design", intensity_filtered = "Intensity Filter",
        expression_filtered = "Expression Filter", duplicates_resolved = "Duplicate Resolution",
        samples_removed = "Sample Removal", qc_complete = "Finalise QC", itsd_norm = "Internal Standards", log2 = "Log2",
        normalized = "Normalisation", ruv_corrected = "RUV correction", ruvs = "Normalisation",
        correlation_filtered = "Correlation Filter", norm_complete = "Correlation Filter", reset = "Reset to Pre-Normalisation")
    own <- regmatches(state, regexec("^(lipid|metab|trx)_(.+)$", state))[[1L]]
    if (length(own) && own[[3L]] %in% names(shared)) shared[[own[[3L]]]] else NA_character_
}

#' The one rule of how far Undo and Revert go: "initial" is the import, with no table, so going back to it would lose
#' the saved design. The design and the import are never undone from a Quality Control tab.
#' @noRd
qcUndoBelowFloor <- function(back) identical(back, "initial")

#' What a tab's Undo discards (A1, S-1, S-2): the state it goes back to and every state it removes.
#' @param manager Session owner.
#' @param target Function(history) naming the state the tab's undo returns to; NULL for the previous state.
#' @return list(back, undone) or NULL when the tab has nothing to undo.
#' @noRd
qcUndoPlan <- function(manager, target = NULL) {
    history <- tryCatch(diaStateHistory(manager), error = function(e) character())
    if (length(history) < 2L) return(NULL)
    back <- if (is.null(target)) history[[length(history) - 1L]] else target(history)
    position <- match(back, history)
    # G1-06, G1-34: the saved design's table is the floor; "initial" below it holds no table.
    if (length(back) != 1L || is.na(position) || position >= length(history) || qcUndoBelowFloor(back)) return(NULL)
    # Quality control never goes back past the table it starts from: the design step (TMT, LFQ), else the imported data.
    start <- match(c("protein_s4_initial", "raw_data_s4"), history)
    start <- start[!is.na(start)]
    if (length(start) && position < start[[1L]]) return(NULL)
    list(back = back, undone = history[(position + 1L):length(history)])
}

#' The state's title for the undo texts: the step name, "the imported data", or the generic "the previous step".
#' @noRd
qcUndoWhere <- function(state) {
    title <- qcUndoStepTitle(state)
    if (is.na(title) || identical(state, "protein_s4_initial")) "the previous step" else title
}

#' The label of a Quality Control Undo button, from the tab's own undo (A1, S-1).
#' @param manager Session owner.
#' @param target Function(history) naming the state the tab's undo returns to; NULL for the previous state.
#' @return "Undo last step (<step title>)", "Undo N steps (back to <title>)" or "Nothing to undo on this tab".
#' @noRd
qcUndoLabel <- function(manager, target = NULL) {
    plan <- qcUndoPlan(manager, target)
    if (is.null(plan)) return("Nothing to undo on this tab")
    if (length(plan$undone) > 1L) return(paste0("Undo ", length(plan$undone), " steps (back to ", qcUndoWhere(plan$back), ")"))
    title <- qcUndoStepTitle(plan$undone)
    if (is.na(title) || identical(plan$undone, "protein_s4_initial")) "Undo last step" else paste0("Undo last step (", title, ")")
}

#' The confirmation an Undo asks before it undoes (A1, S-2): every state it discards, counted and named, and where the
#' table goes back to.
#' @param manager Session owner.
#' @param target Function(history) naming the state the tab's undo returns to; NULL for the previous state.
#' @param running TRUE when the tab's step is running, so the question says the undo stops it.
#' @param elsewhere Name of a step running on another tab, or NULL; the undo leaves it running and its result is refused.
#' @return A single string, or NULL when there is nothing to undo.
#' @noRd
qcUndoConfirmText <- function(manager, target = NULL, running = FALSE, elsewhere = NULL) {
    plan <- qcUndoPlan(manager, target)
    if (is.null(plan)) return(NULL)
    where <- if (identical(plan$back, "raw_data_s4")) "the imported data" else
        if (grepl("_raw_data_s4$|^protein_s4_initial$", plan$back)) "how it was when you saved the design" else
        paste0("how it was after ", qcUndoWhere(plan$back))
    titles <- vapply(plan$undone, qcUndoStepTitle, character(1))
    named <- unname(titles[!is.na(titles) & plan$undone != "protein_s4_initial"])
    n <- length(plan$undone)
    body <- if (n == 1L && length(named) == 1L) paste0("Undo ", named, "?") else
        paste0("This undoes ", n, if (n == 1L) " step" else " steps",
            if (length(named)) paste0(" (", paste(named, collapse = ", "),
                if (length(named) < n) paste0(" and ", n - length(named), " more") else "", ")") else "", ".")
    paste0(body, " The table goes back to ", where, ".", if (isTRUE(running)) " A step that is still running is stopped.",
        if (!is.null(elsewhere)) paste0(" ", elsewhere,
            " is still running on another tab; undoing does not stop it, but its result will not be used."))
}

#' The text shown after an undo (S-3): the step the table is now at.
#' @param state The state the undo returned to.
#' @noRd
qcUndoDoneText <- function(state) {
    title <- qcUndoStepTitle(state)
    if (identical(state, "protein_s4_initial")) "Undone. The table is back to how it was when you saved the design." else
        if (is.na(title)) "Undone. The table is back at the previous step." else
        paste0("Undone. The table is now at: ", title, ".")
}

#' G3-01: after an undo, the steps that used the undone table are to do again. A Quality Control result at the head sets
#' Quality Control pending and every later tab disabled, as a saved design does; a normalisation result keeps Quality
#' Control. One notice names the finished steps whose results no longer match.
#' @param workflowData The workflow bus.
#' @param history The active history after the undo.
#' @param notify `shiny::showNotification`'s contract.
#' @noRd
markStepsUndone <- function(workflowData, history, notify = shiny::showNotification, undone = character(),
                            session = shiny::getDefaultReactiveDomain()) {
    status <- shiny::isolate(workflowData$tab_status)
    head <- history[[length(history)]]
    normalising <- grepl("(^|_)(itsd_norm|log2|normalized|ruv_corrected|ruv_covariates|ruvs|correlation_filtered|norm_complete|enrichment_completed)$", head)
    first <- if (normalising) "normalization" else "quality_control"
    at <- match(first, names(status))
    if (is.na(at)) return(invisible(status))
    after <- names(status)[-seq_len(at)]
    names_shown <- c(normalization = "Normalisation", differential_expression = "Differential abundance",
        differential_analysis = "Differential abundance", enrichment_analysis = "Enrichment", session_summary = "Summary")
    if (!is.null(shiny::isolate(workflowData$state_manager)) &&
        any(grepl("^trx_", history))) names_shown[c("differential_expression", "differential_analysis")] <- "Differential expression"
    lost <- Filter(function(key) identical(status[[key]], "complete") && key %in% names(names_shown),
        c(if (normalising) character() else "normalization", setdiff(after, "normalization")))
    status[[first]] <- "pending"
    for (key in after) status[[key]] <- "disabled"
    workflowData$tab_status <- status
    clearUndoneStepResults(workflowData, head, undone, after, pressed = if (!is.null(session)) session$ns(""))
    if (length(lost)) notify(paste0("Run ", paste(unique(unname(names_shown[lost])), collapse = ", "),
        " again: the earlier results no longer match your table."), type = "warning", duration = 15)
    invisible(status)
}

#' Once a second normalisation, a correlation filter applied or skipped again, or limpa's RUV covariates computed again
#' has replaced the table in use, the later steps are set back through `markStepsUndone`, with its one notice. Called
#' where that step completes, so a failed, refused or cancelled one never gets here. Where the app holds the
#' differential analysis current against the table (the identical one), a finished mark the completion moved is put
#' back. Where it holds it out of date, or has none saved (a Summary made without one), the later steps are set back.
#' A first normalisation has no finished later step. Files on disk stay.
#' @param workflowData The workflow bus.
#' @param before The tab status read before the completion changed any mark.
#' @param omicType The omic; proteomics keeps the marks while a RUV step is owed.
#' @return The later steps set back, invisibly, or NULL.
#' @noRd
settleNormReplacedSteps <- function(workflowData, before, omicType = "", session = shiny::getDefaultReactiveDomain()) {
    later <- c("differential_expression", "differential_analysis", "enrichment_analysis", "session_summary")
    done <- Filter(function(key) identical(before[[key]], "complete"), intersect(later, names(before)))
    manager <- shiny::isolate(workflowData$state_manager)
    if (!length(done) || is.null(manager) || !usesWorkflowReferenceStates(manager)) return(invisible(NULL))
    status <- shiny::isolate(workflowData$tab_status)
    if (identical(workflowDaResultStatus(manager), "current")) {
        owed <- identical(omicType, "proteomics") &&
            shiny::isolate(protNormRuvFailed(workflowData) || protNormRuvPendingForDa(workflowData))
        moved <- Filter(function(key) !identical(status[[key]], "complete"), done)
        if (length(moved) && !owed) {
            status[moved] <- "complete"
            workflowData$tab_status <- status
        }
        return(invisible(NULL))
    }
    setNormLaterStepsBack(workflowData, manager, done, status, session = session)
}

#' Set the finished later steps back through `markStepsUndone`, keeping Quality Control and the normalisation mark in
#' `status`; the next step, Differential abundance, is left to do.
#' @param done The later steps that were finished.
#' @param status The tab status to start from.
#' @param text The notice to show in place of `markStepsUndone`'s, or NULL.
#' @return `done`, invisibly.
#' @noRd
setNormLaterStepsBack <- function(workflowData, manager, done, status, text = NULL,
    session = shiny::getDefaultReactiveDomain()) {
    marked <- status
    marked[done] <- "complete"
    workflowData$tab_status <- marked
    notify <- function(message, ...) shiny::showNotification(text %||% message, ...)
    # "norm_complete" as the head: Quality Control and the Normalisation page keep their results.
    markStepsUndone(workflowData, c(diaStateHistory(manager), "norm_complete"), notify = notify, session = session)
    marked <- shiny::isolate(workflowData$tab_status)
    marked$normalization <- status$normalization
    for (key in intersect(c("differential_expression", "differential_analysis"), names(status))) {
        marked[[key]] <- if (identical(status[[key]], "disabled")) "disabled" else "pending"
    }
    workflowData$tab_status <- marked
    invisible(done)
}

#' What a normalisation run starts from: the tab status and the table in use, read at the press.
#' @noRd
normRunStartState <- function(workflowData) {
    manager <- shiny::isolate(workflowData$state_manager)
    list(status = shiny::isolate(workflowData$tab_status), table = normTableInUse(manager))
}

#' The id of the table in use, or NULL where the manager saves none.
#' @noRd
normTableInUse <- function(manager) {
    if (is.null(manager) || !usesWorkflowReferenceStates(manager)) return(NULL)
    tryCatch(getWorkflowStateReference(manager)$entity_id, error = function(error) NULL)
}

#' A normalisation that failed or was cancelled after the run rule had moved the table: the finished later steps were
#' made from another table, so they are set back and the notice says where the table now is (DRAFT wording). Where the
#' table is the one of the press, or the differential analysis is current against it, everything stays. The earlier
#' table is not brought back.
#' @param before `normRunStartState()` of the press.
#' @param step The step that did not finish: the normalisation or the correlation filter.
#' @param itsd_applied FALSE where the run's internal standard step normalised no assay.
#' @return The later steps set back, invisibly, or NULL.
#' @noRd
settleNormFailedSteps <- function(workflowData, before, step = c("normalisation", "correlation"),
    itsd_applied = TRUE, session = shiny::getDefaultReactiveDomain()) {
    step <- match.arg(step)
    later <- c("differential_expression", "differential_analysis", "enrichment_analysis", "session_summary")
    done <- Filter(function(key) identical(before$status[[key]], "complete"), intersect(later, names(before$status)))
    manager <- shiny::isolate(workflowData$state_manager)
    if (!length(done) || is.null(before$table)) return(invisible(NULL))
    table <- normTableInUse(manager)
    if (is.null(table) || identical(table, before$table) || identical(workflowDaResultStatus(manager), "current")) {
        return(invisible(NULL))
    }
    place <- normTablePlace(manager, itsd_applied)
    shown <- c(differential_expression = "Differential abundance", differential_analysis = "Differential abundance",
        enrichment_analysis = "Enrichment", session_summary = "Summary")
    if (any(grepl("^trx_", diaStateHistory(manager)))) shown[1:2] <- "Differential expression"
    form <- if (identical(step, "normalisation")) "The normalisation did not finish. Your table is at %s; run Normalisation, %s again." else
        "The correlation filter did not finish. Your table is at %s; apply or skip the filter, then run %s again."
    text <- sprintf(form, place, paste(unique(unname(shown[done])), collapse = ", "))
    status <- shiny::isolate(workflowData$tab_status)
    status$normalization <- "pending"
    setNormLaterStepsBack(workflowData, manager, done, status, text = text, session = session)
}

#' "Reset to Pre-Normalization": where it moved the table, Normalisation is to do again (as proteomics' and RNA's own
#' Reset mark it) and the finished later steps follow, as at a replaced table. A Reset that failed, was refused or had
#' nothing to bring back leaves the table, and so every mark, as it was.
#' @param before `normRunStartState()` of the press.
#' @noRd
settleNormResetSteps <- function(workflowData, before, omicType = "", session = shiny::getDefaultReactiveDomain()) {
    if (identical(normTableInUse(shiny::isolate(workflowData$state_manager)), before$table)) return(invisible(NULL))
    status <- shiny::isolate(workflowData$tab_status)
    if (identical(status$normalization, "complete")) {
        status$normalization <- "pending"
        workflowData$tab_status <- status
    }
    settleNormReplacedSteps(workflowData, before$status, omicType, session = session)
}

#' Where the table in use is, by the app's own step name. A Reset's state holds the table of Quality Control's end, and
#' an internal standard step that normalised no assay holds the table of the step before it.
#' @return "the <step> step", the title where it reads on its own, or "an earlier step" where none is known.
#' @noRd
normTablePlace <- function(manager, itsd_applied = TRUE) {
    history <- diaStateHistory(manager)
    state <- manager$current_state
    if (grepl("_reset$", state)) state <- utils::tail(c(state, grep("_qc_complete$", history, value = TRUE)), 1L)
    at <- match(state, history)
    if (!itsd_applied && grepl("_itsd_norm$", state) && !is.na(at) && at > 1L) state <- history[[at - 1L]]
    title <- qcUndoStepTitle(state)
    if (is.na(title)) "an earlier step" else if (startsWith(title, "the ")) title else paste("the", title, "step")
}

#' The state names a normalisation, or a step after it that keeps its table, leaves.
#' @noRd
OMIC_NORMALISED_STATE <- "(^|_)(itsd_norm|log2|normalized|ruv_corrected|ruv_covariates|ruvs|correlation_filtered|norm_complete)$"

#' Whether the project holds a normalised table; TRUE where it cannot be told.
#' @noRd
omicHoldsNormalisedState <- function(manager) {
    history <- if (is.null(manager)) NULL else tryCatch(diaStateHistory(manager), error = function(e) NULL)
    is.null(history) || any(grepl(OMIC_NORMALISED_STATE, history))
}

#' G3-01: nothing of an undone step stays on a page. The modules of the undone Quality Control states
#' (`dropOmicQcOnRestart`) and of every step after (`onOmicAnalysisRestart`) drop what they hold.
#' @param head The state the table is now at.
#' @param undone The states that left the history.
#' @param after The steps after the one the head is in (tab status keys).
#' @param pressed The namespace of the tab whose Undo was pressed, or NULL.
#' @param qc The Quality Control sub-tabs to empty, where they are not those of `undone`.
#' @noRd
clearUndoneStepResults <- function(workflowData, head, undone, after, pressed = NULL, qc = NULL) {
    manager <- shiny::isolate(workflowData$state_manager)
    if (any(grepl(OMIC_NORMALISED_STATE, undone)) && !is.null(manager$.context)) manager$.context$normalisation_undone <- TRUE
    steps <- after
    # A head part of the way through normalisation leaves nothing of the normalisation to show.
    if (grepl("(^|_)(itsd_norm|log2)$", head)) steps <- c("normalization", steps)
    qc <- qc %||% omicQcStateTabs(undone, if (any(grepl("^(lipid|metab|trx)_", undone))) "" else "proteomics")
    dropUndoneQcSettings(workflowData, qc)
    workflowData$analysis_undone <- list(count = (shiny::isolate(workflowData$analysis_undone)$count %||% 0L) + 1L,
        steps = steps, pressed = pressed, qc = qc)
    invisible(steps)
}

#' The settings and accession counts the proteomics steps of these sub-tabs recorded for the report leave with them.
#' @param tabs Sub-tabs as `omicQcStateTabs()` names them.
#' @noRd
dropUndoneQcSettings <- function(workflowData, tabs) {
    if (any(c("protein_qc-cleanup", "peptide_qc-accession_cleanup") %in% tabs) &&
        !is.null(shiny::isolate(workflowData$accession_cleanup_results))) workflowData$accession_cleanup_results <- NULL
    params <- shiny::isolate(workflowData$qc_params)
    if (is.null(params)) return(invisible(NULL))
    other <- c(cleanup = "accession_cleanup", normalisation = "protein_normalisation", peptide_count = "peptide_count_filter",
        rollup = "precursor_rollup", accession_cleanup = "peptide_accession_cleanup")
    for (tab in grep("_qc-", tabs, value = TRUE)) {
        level <- sub("-.*$", "", tab)
        step <- sub("^[^-]*-", "", tab)
        if (!is.null(params[[level]])) params[[level]][stats::na.omit(c(step, other[step]))] <- NULL
    }
    workflowData$qc_params <- params
    invisible(NULL)
}

#' Wire one Quality Control Undo button (A1): its label names what it undoes, it says so when there is nothing to
#' undo, and a press asks for confirmation before `undo` runs. The undo itself, and which state it returns to, are the
#' tab's own. Without a session (a unit test of the wiring) the press runs `undo` directly.
#' @param input The module's input.
#' @param button_id The Undo button's input id.
#' @param workflowData The workflow bus (`state_manager`).
#' @param target Function(history) naming the state the undo returns to, or NULL for the previous state.
#' @param undo Function() that runs the tab's undo.
#' @param observeEventFn `shiny::observeEvent`, injectable for the wiring tests.
#' @param nothing_text What a press says when only the saved design is left.
#' @noRd
installQcUndoGuard <- function(input, button_id, workflowData, target = NULL, undo, observeEventFn = shiny::observeEvent,
    label_button = TRUE, accept = function() TRUE, nothing_text = "There is nothing to undo on this tab.") {
    force(accept) # read the button's starting value now, not at the first press
    session <- shiny::getDefaultReactiveDomain()
    confirmed_head <- NULL
    head_state <- function() {
        history <- tryCatch(diaStateHistory(workflowData$state_manager), error = function(e) character())
        if (length(history)) history[[length(history)]] else NA_character_
    }
    if (!is.null(session)) {
        poll <- function() paste(qcUndoLabel(workflowData$state_manager, target), head_state(), sep = "|")
        state <- shiny::reactivePoll(1000, session, poll, poll)
        can_disable <- "disabled" %in% names(formals(shiny::updateActionButton))
        shiny::observe({
            state()
            # Read so that the state is sent again once the button is drawn: a message sent before that is lost.
            input[[button_id]]
            label <- qcUndoLabel(shiny::isolate(workflowData$state_manager), target)
            none <- identical(label, "Nothing to undo on this tab")
            # The shared pages keep their own names, which their other texts use.
            if (is.character(label_button) && !none) label <- label_button
            if (is.function(label_button) && !none) label <- label_button(label)
            if (can_disable) shiny::updateActionButton(session, button_id, label = label, disabled = none) else
                shiny::updateActionButton(session, button_id, label = label)
        })
    }
    confirm_id <- paste0(button_id, "_confirm")
    # G3-01: what was done with the undone table is marked as to do again.
    run_undo <- function() {
        history <- function() tryCatch(diaStateHistory(workflowData$state_manager), error = function(e) character())
        before <- history()
        value <- undo()
        after <- history()
        if (length(after) && length(after) < length(before)) markStepsUndone(workflowData, after, undone = setdiff(before, after))
        invisible(value)
    }
    observeEventFn(input[[button_id]], {
        if (!accept()) return(invisible(NULL))
        if (is.null(session)) return(run_undo())
        # A press while a step runs is refused before anything is asked.
        if (workflowPressRefused(session)) return(invisible(NULL))
        # R-1, W-2: every managed step of this project that is starting or running (`installWorkflowManagedStep` registers
        # each by namespace). The tab's own is stopped by its undo; one on another tab is not, and ends as stale.
        busy <- Filter(function(step) {
            action <- shiny::isolate(step$active())
            isTRUE(action$phase %in% c("starting", "running")) &&
                (is.null(action$owner) || identical(action$owner$manager, shiny::isolate(workflowData$state_manager)))
        }, as.list(session$userData$qc_managed_steps))
        running <- session$ns("step") %in% names(busy)
        elsewhere <- if (!running && length(busy)) {
            label <- busy[[1L]]$label
            if (identical(label, "DA publication")) "The differential analysis" else
                if (is.null(label) || grepl(" step$", label)) "A step" else
                    paste0(toupper(substr(label, 1L, 1L)), substring(label, 2L))
        }
        text <- qcUndoConfirmText(workflowData$state_manager, target, running, elsewhere)
        if (is.null(text)) {
            # With a readable history, nothing to undo is said plainly; otherwise the tab's own undo reports it.
            if (!length(tryCatch(diaStateHistory(workflowData$state_manager), error = function(e) character())))
                return(run_undo())
            shiny::showNotification(nothing_text, type = "message")
            return(invisible(NULL))
        }
        confirmed_head <<- head_state()
        steps <- length(qcUndoPlan(workflowData$state_manager, target)$undone)
        title <- if (steps > 1L) paste0("Undo ", steps, " steps?") else "Undo last step?" # G3-01
        shiny::showModal(shiny::modalDialog(title = title, text, easyClose = TRUE,
            footer = shiny::tagList(shiny::modalButton("Keep it"),
                shiny::actionButton(session$ns(confirm_id), "Undo", class = "btn-warning"))))
    })
    observeEventFn(input[[confirm_id]], {
        shiny::removeModal()
        if (!is.null(session) && workflowPressRefused(session)) return(invisible(NULL)) # started while the question was open
        if (!is.null(session) && !identical(confirmed_head, head_state())) {
            shiny::showNotification("The table changed while the question was open. Press Undo again.", type = "warning")
            return(invisible(NULL))
        }
        run_undo()
    })
    invisible(NULL)
}

#' G3-20: a Quality Control Apply that failed, shown the same way in process as under a managed session: a step that is
#' already done is a plain notice, anything else the error.
#' @noRd
showQcApplyFailure <- function(e, errorMessage, showNotificationFn = shiny::showNotification) {
    if (inherits(e, "prot_qc_step_applied")) {
        showNotificationFn(protQcSay(conditionMessage(e), "attention"), type = "warning", duration = 15)
    } else showNotificationFn(protQcSay(errorMessage), type = "error", duration = 15)
}

#' The managed Quality Control sub-tab's check before `apply` (KIT-182, VAL-91 D1; KIT-279): the normalised-head refusal
#' (protein sub-tabs with a head assertion, `head`) and, when `state_name` is given and no publication is waiting on
#' `managed_step` (a waiting publication is the retry of a committed step, never refused), the refusal of a step already
#' applied. The refusal, or any error reading the head, is shown as a warning that names the current step (the refusal) or as an error ("Error applying
#' <label>: ...") and the step is not started.
#' @param workflowData The workflow bus.
#' @param label The label the sub-tab gives `installWorkflowManagedStep`.
#' @param state_name The state the step commits, or NULL for the head check alone.
#' @param managed_step The sub-tab's managed step, or NULL.
#' @param head FALSE for a sub-tab with no normalised-head assertion.
#' @return TRUE when `apply` may run.
#' @noRd
protQcManagedApplyAllowed <- function(workflowData, label, state_name = NULL, managed_step = NULL, head = TRUE) {
    tryCatch({
        withDIAStateScope(workflowData$state_manager, function() {
            if (isTRUE(head)) assertProtQcHeadNotNormalised(workflowData)
            # A waiting publication is the retry only when it is this project's: `apply` drops one left by a replaced project.
            waiting <- is.function(managed_step$pending) &&
                identical(shiny::isolate(managed_step$pending())$owner$manager, workflowData$state_manager)
            if (!is.null(state_name) && !waiting) assertQcStepNotApplied(workflowData, state_name)
        })
        TRUE
    }, error = function(e) {
        if (inherits(e, "prot_qc_step_applied")) {
            # A12: the step is already done; a plain notice, not an error.
            logger::log_info(conditionMessage(e))
            shiny::showNotification(protQcSay(conditionMessage(e), "attention"), type = "warning", duration = 15)
            return(FALSE)
        }
        message <- paste0("Error applying ", label, ": ", conditionMessage(e))
        logger::log_error(message)
        shiny::showNotification(protQcSay(message), type = "error", duration = 15)
        FALSE
    })
}

#' The DIA_LIMPA pass-through's refusal of a normalised table (KIT-182, VAL-91 D1, second part; the third re-check's
#' C02): the table it would designate (`diaLimpaPassThroughSource`) is a protein state with normalisation in its lineage,
#' as in a session saved before the fix in which Between-Sample Normalisation or Peptide Count Filter ran on
#' `ruv_corrected`, `ruv_covariates` or `correlation_filtered`. KIT-244: a peptide table (the press before DPC
#' Quantification) is refused first, in plain words, before anything is designated, drawn or queued. A no-op on a
#' non-reference owner.
#' @param manager,normData Session owner and the tab's state.
#' @return TRUE invisibly, or an error of class `prot_norm_limpa_peptide_input` or
#'   `prot_norm_input_after_normalisation`.
#' @noRd
assertDIALimpaDesignationNotNormalised <- function(manager, normData) {
    if (!usesDIAReferenceStates(manager)) return(invisible(TRUE))
    source <- diaLimpaPassThroughSource(manager, normData)
    spec <- readDIALineageRecord(manager, source)
    # KIT-244 (draft wording, VAL-41): names no state, so it holds at every peptide head.
    if (identical(spec$class, "PeptideQuantitativeData")) rlang::abort(paste0("on DIA with limpa, \"Run Normalisation & ",
        "RUV\" needs the protein table that DPC Quantification makes, and the current table is still a peptide table. ",
        "In the Quality control tab apply the remaining peptide steps and DPC Quantification (normally followed by ",
        "Between-Sample Normalisation and the Peptide Count Filter), then press \"Run Normalisation & RUV\" again."),
        class = "prot_norm_limpa_peptide_input")
    head <- identical(source$entity_id, getDIAStateReference(manager)$entity_id)
    if (identical(spec$class, "ProteinQuantitativeData") && diaNormalisedLineage(manager, spec, head = head))
        abortDIANormalisedInput(manager)
    invisible(TRUE)
}

#' The normalisation's source and declared parameters, as the tab sends them in process and to the worker (KIT-111 D3):
#' the source by `diaNormalizationSource` (KIT-182), recorded as the tab's normalisation input. KIT-182: after a completed
#' run, a protein source other than the previous run's signals the classed message `prot_norm_input_current`, which the
#' tab shows as a notice; a source other than the table the pre-normalisation figures were drawn from becomes the
#' figures' source (`qc_sources$pre_normalization`) and `redraw_pre` is TRUE.
#' @param manager,norm_data Session owner and the tab's state.
#' @param settings The normalisation settings (`runDIAReferenceNormalization`).
#' @param grouping The RUV grouping variable.
#' @return `list(source, parameters, redraw_pre)`.
#' @noRd
diaNormalizationRequest <- function(manager, settings, norm_data, grouping) {
    previous <- norm_data$normalization_input_reference
    source <- diaNormalizationSource(manager, norm_data)
    # A peptide table (the Q-value filter applied after the rollup) is refused before anything is changed.
    if (usesDIAReferenceStates(manager) && isSavedWorkflowReference(source) &&
        identical(readDIALineageRecord(manager, source)$class, "PeptideQuantitativeData")) {
        rlang::abort(paste0("on DIA, \"Run Normalisation & RUV\" needs the protein table that IQ Protein Rollup makes, ",
            "and the current table is still a peptide table. In the Quality control tab apply the remaining peptide ",
            "steps and IQ Protein Rollup, then press \"Run Normalisation & RUV\" again."), class = "prot_norm_peptide_input")
    }
    norm_data$normalization_input_reference <- source
    redraw_pre <- FALSE
    if (usesDIAReferenceStates(manager) && isSavedWorkflowReference(source)) {
        # KIT-247 (VAL-239; coordinator's ruling on R1-01 (a)): not shown for a run from the design state, where no
        # Quality Control was applied (the sentence would be false).
        if (isTRUE(norm_data$normalization_complete) && isSavedWorkflowReference(previous) &&
            !identical(previous$entity_id, source$entity_id) && !identical(manager$current_state, "protein_s4_initial") &&
            identical(readDIALineageRecord(manager, source)$class, "ProteinQuantitativeData")) {
            message(structure(class = c("prot_norm_input_current", "message", "condition"), list(message = paste(
                "This normalisation uses your current quality-control result. The previous normalisation used an",
                "earlier table, from before your latest quality-control changes."), call = NULL)))
        }
        snapshot <- manager$.context$snapshot
        drawn <- snapshot$qc_sources$pre_normalization
        if (!is.null(drawn) && !identical(drawn$entity_id, source$entity_id)) {
            snapshot$qc_sources$pre_normalization <- source
            publishDIAStateHead(manager$.context, snapshot)
            redraw_pre <- TRUE
        }
    }
    fields <- c("norm_method", "ruv_mode", "auto_percentage_min", "auto_percentage_max",
        "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", "ruv_k")
    parameters <- stats::setNames(lapply(fields, \(field) settings[[field]]), fields)
    parameters$grouping <- grouping
    # KIT-129 integration item 1: with the gate on, a new design the tab names travels with its k rule and seed.
    if (omicGuiRuvDesignEnabled("proteomics") && is.character(settings$ruv_design) && !identical(settings$ruv_design, "legacy")) {
        parameters[c("ruv_design", PROT_NORM_RUV_K_PARAMETERS)] <- list(settings$ruv_design, settings$ruv_k_rule, settings$ruv_k_seed)
        # KIT-129 fifth pass item 3: the supplied list beside them (its identity is set by `workflowRequestOperation`).
        if (identical(settings$ruv_design, "supplied_controls")) parameters$ruv_control_ids <- settings$ruv_control_ids
        # KIT-314: the batch designs name the design's batch column.
        if (settings$ruv_design %in% RUV_BATCH_DESIGNS) parameters$ruv_batch_column <- settings$ruv_batch_column
    }
    list(source = source, parameters = parameters, redraw_pre = redraw_pre)
}

#' The normalisation's compute half (KIT-111 D3): the declaration on the source, reused on a hit. Worker-safe: no head
#' write, no Shiny, no tab state.
#' @return `runSavedOperation`'s run.
#' @noRd
computeDIAReferenceNormalization <- function(manager, source, parameters) {
    # KIT-129 integration item 1: the new design's declaration when the request names it (`ruv_design`), on both paths.
    chosen <- workflowRequestOperation(manager, workflowOperationEntry("normalization-ruv"), source, parameters)
    runSavedOperation(manager, chosen$declaration, source, chosen$parameters)
}

#' The normalisation's commit description (KIT-111 D3), shared by the in-process runner and the worker's completion.
#' @param settings The settings or the request's parameters (`norm_method`, `ruv_mode`).
#' @param run The compute half's run.
#' @return `list(state_name, checkpoint, config, description)`, or NULL when the head already holds the state with
#'   this product.
#' @noRd
diaNormalizationCommit <- function(manager, settings, run) {
    saved <- run$value
    skipped <- identical(settings$ruv_mode, "skip")
    final <- readDIAStateMetadata(manager, saved$final)$data
    config <- list(norm_method = settings$norm_method, ruv_mode = settings$ruv_mode,
        ruv_k = saved$best_k, percentage_as_neg_ctrl = saved$percentage)
    if (skipped) config$ruv_applied <- FALSE
    # KIT-242 Part C (VAL-373 Q-C): the samples removed from the design for having no value, in the record's outcomes.
    if (length(saved$samples_removed)) {
        config$samples_removed <- saved$samples_removed
        config$outcomes <- list(samples_removed = saved$samples_removed)
    }
    # KIT-129 seventh pass item 2: a new design whose k rule gave no factor (a count of 0) keeps the state's name and its
    # normalised matrix, and records that no RUV was applied (the integration input then says not corrected).
    if (!is.null(saved$parameters$ruv_design) && identical(saved$ruv_result$ruv_applied, FALSE)) config$ruv_applied <- FALSE
    state_name <- if (skipped) "normalized" else "ruv_corrected"
    final$products$normalization_science <- run$reference
    previous <- if (manager$current_state == state_name) readDIAStateMetadata(manager) else NULL
    if (!is.null(previous) && identical(previous$data$products$normalization_science, run$reference)) return(NULL)
    list(state_name = state_name, checkpoint = final, config = config,
        description = if (skipped) "Post-normalisation complete: RUV-III skipped by user" else
            "Post-normalisation complete: RUV-III correction and missing value cleanup completed")
}

#' The normalisation's publication half (KIT-111 D3), in the controller on both paths: the tab's state, the RUV
#' optimisation table and the step's files and display, on the accepted head.
#' @param run The compute half's run (`value`, `reference`); on the worker path the delivered product.
#' @inheritParams runDIAReferenceNormalization
#' @return TRUE after the required tables and plots have completed.
#' @noRd
publishDIAReferenceNormalization <- function(manager, settings, run, workflow, norm_data, paths, omic_type,
    experiment_label, post_qc, ruv_qc) {
    saved <- run$value
    product <- run$reference
    norm_data$normalized_protein_obj <- saved$normalized
    norm_data$ruv_normalized_obj <- saved$final
    norm_data$best_k <- saved$best_k
    # KIT-242 Part C (VAL-373 Q-C; VAL-383): the samples removed from the design, for the tab's notice. The field exists
    # only once a run removed a sample (then cleared by a later run that removes none), so other runs' data are as before.
    if (length(saved$samples_removed) || !is.null(shiny::isolate(norm_data$samples_removed))) {
        norm_data$samples_removed <- saved$samples_removed
    }
    norm_data$control_genes_index <- saved$controls
    norm_data$ruv_optimization_result <- saved$ruv_result
    workflow$ruv_optimization_result <- saved$ruv_result
    # KIT-129 fourth pass item 3: what a new design's run did, for the RUV design section (nothing with the gate off).
    omicNormSetRuvDesignResult(norm_data, protNormRuvDesignResult(saved), "proteomics")
    # KIT-018: the optimisation grid is a saved display table the module pages on demand.
    norm_data$ruv_optimization_table <- saveDIADisplayTable(manager, saved$ruv_result$optimization_results)
    skipped <- identical(settings$ruv_mode, "skip")
    final <- readDIAStateMetadata(manager, saved$final)$data
    accepted <- getDIAStateReference(manager)
    # KIT-052: drawn in a short folder and copied into the action staging folder (`withWorkflowShortStaging`); drawn
    # there, a QC figure, the cancor figure and the composite were lost without a word from 260 characters on Windows.
    display <- publishDIAActionOutputs(manager, accepted, "normalization",
        paths[c("source_dir", "protein_qc_dir", "time_dir")], function(staging) withWorkflowShortStaging(staging, function(staged) {
            norm_data$publication_paths <- staged
            on.exit({ norm_data$publication_paths <- NULL }, add = TRUE)
            # KIT-259 third pass (VAL-307, C01): with their placeholders' markers, which the combined figure's list reads.
            pre_files <- list.files(paths$protein_qc_dir, pattern = "^pre_norm_.*[.]png([.]placeholder)?$", full.names = TRUE)
            if (length(pre_files) && !all(file.copy(pre_files, staged$protein_qc_dir))) {
                cli::cli_abort("cannot stage pre-normalisation display inputs")
            }
            norm_spec <- readDIAStateMetadata(manager, saved$normalized)$data
            writeDIADesignTable(manager, norm_spec$components$protein_quant_table,
                file.path(staged$protein_qc_dir, "normalized_protein_matrix_pre_ruv.tsv"), vroom::vroom_write)
            saveRDS(saved$ruv_result, file.path(staged$source_dir, "ruv_optimization_results.RDS"))
            post_qc(saved$normalized)
            if (!skipped) {
                ruv_qc(saved$final)
                summary <- withDIAProteinProgressIds(manager, saved$final, readDIAProteinProgress(manager, saved$final),
                    step = "11_RUV_filtered")
                directories <- stats::setNames(list(list(time_dir = staged$time_dir,
                    publication_graphs_dir = paths$publication_graphs_dir)),
                    paste(omic_type, experiment_label, sep = "_"))
                norm_data$post_norm_filtering_plot <- updateProteinFiltering(summary,
                    "11_RUV_filtered", omic_type, experiment_label, overwrite = TRUE,
                    return_grid = TRUE, project_dirs = directories)
                workflow$protein_counts$after_ruv_filtering <- final$metadata$proteins
                norm_data$filtering_summary_text <- protNormRuvFilteringText(norm_spec$components$protein_quant_table$metadata$shape[[1L]],
                    final$metadata$proteins, settings$norm_method, settings$ruv_mode, saved$best_k, saved$percentage)
                # KIT-259 (B2): a canonical-correlation figure that cannot be drawn is replaced by its placeholder.
                if (!is.null(saved$ruv_result$best_cancor_plot)) drawProtNormQcFigure(staged$protein_qc_dir,
                    "ruv_corrected_cancor.png", 8, 6, function() ggplot2::ggsave(
                    file.path(staged$protein_qc_dir, "ruv_corrected_cancor.png"),
                    saved$ruv_result$best_cancor_plot, width = 8, height = 6, dpi = 150))
                # KIT-327: the figure of the RUV factors against the design, beside it
                drawDiaRuvFactorsDesignFigure(staged$protein_qc_dir, function() diaRuvFactorsDesignValue(manager, saved),
                    omicNormRuvRunTable("proteomics")$texts)
            } else {
                norm_data$filtering_summary_text <- protNormNoRemovalText(norm_spec$components$protein_quant_table$metadata$shape[[1L]])
            }
            # KIT-122: on a managed session the worker built the composite from these staged images and saved its files
            # (`saveWorkflowDiaCompositeFigure`); their bytes are written here. Not found saved (no runner, or other
            # images than the worker read), the figure is built here, as before.
            shown_mode <- omicsRuvShownMode(settings$ruv_mode, saved$ruv_result$ruv_applied)
            if (!writeDIACompositeFigureFiles(manager, product, shown_mode, staged$protein_qc_dir, omic_type))
                generateProtNormCompositeQcFigure(shown_mode, staged$protein_qc_dir, omic_type)
            # KIT-259 third pass (VAL-307, C01): the combined figure's replaced panels, written with it.
            writeProtNormCompositePlaceholders(settings$ruv_mode, staged$protein_qc_dir, omic_type)
            list(qc_paths = norm_data$qc_plot_paths, filtering_plot = norm_data$post_norm_filtering_plot,
                filtering_text = norm_data$filtering_summary_text, staged_qc_dir = staged$protein_qc_dir)
        }, "the normalisation's files could not be copied into the project's staging folder"), identity = list(product = product$entity_id, color = settings$color_variable,
            shape = settings$shape_variable, output_schema = 2L))
    norm_data$qc_plot_paths <- lapply(display$qc_paths, function(group) lapply(group, function(path) {
        if (is.character(path)) sub(display$staged_qc_dir, paths$protein_qc_dir, path, fixed = TRUE) else path
    }))
    norm_data$post_norm_filtering_plot <- display$filtering_plot
    norm_data$filtering_summary_text <- display$filtering_text
    norm_data$normalization_complete <- TRUE
    finalizeProtNormWorkflowState(norm_data)
    TRUE
}

#' The accepted proteins' ids, added to a protein progress summary for the figure only (KIT-329).
#' @description The saved summary (a recorded product with a frozen identity) is not changed; the ids are put on the
#'   copy handed to `updateProteinFiltering`, so the peptide totals of the earlier step can follow the proteins a step
#'   keeps.
#' @param manager,reference Current owner and accepted checkpoint.
#' @param summary A `DIAFilteringSummary` of a protein step.
#' @return `summary` with `protein_ids`; unchanged when the ids cannot be read.
#' @noRd
withDIAProteinProgressIds <- function(manager, reference, summary, step = NA_character_) {
    if (!inherits(summary, "DIAFilteringSummary") || !isTRUE(summary$is_protein_quant)) return(summary)
    tryCatch({
        spec <- readDIAStateMetadata(manager, reference)$data
        scope <- newWorkflowTableReadScope(manager$.context$store, spec$components$protein_quant_table)
        on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
        assertWorkflowPhysicalTableScope(scope)
        key <- as.character(DBI::dbQuoteIdentifier(scope$connection, spec$slots$protein_id_column))
        summary$protein_ids <- as.character(DBI::dbGetQuery(scope$connection,
            paste0("SELECT DISTINCT ", key, " FROM read_parquet(?, hive_partitioning = false)"), params = list(duckDbLiteralPath(scope$path)))[[1L]])
        summary
    }, error = function(e) {
        # KIT-329: a failure is logged with the step named, never swallowed; the display then carries the earlier peptide totals.
        text <- sprintf("filtering progress, step '%s': the retained protein ids could not be read (%s); the earlier peptide totals are carried forward",
            step, conditionMessage(e))
        logger::log_warn(text)
        message("   [progress] ", text)
        summary
    })
}

#' Count the accepted protein display population with projected columns.
#' @param manager,reference Current owner and accepted checkpoint.
#' @return Bounded FilteringProgress input, with no retained assay.
#' @noRd
readDIAProteinProgress <- function(manager, reference, summary = NULL) {
    spec <- readDIAStateMetadata(manager, reference)$data
    context <- manager$.context
    scope <- newWorkflowTableReadScope(context$store, spec$components$protein_quant_table,
        reader = "arrow", metadata_only = TRUE)
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    identity <- newSavedWorkflowScientificIdentity(workflowTablePopulationId(scope),
        spec$components$design_matrix$entity_id, digest::digest(spec$slots[c("sample_id", "protein_id_column")],
            algo = "sha256"), "protein-filtering-counts-v1", context$software)
    hit <- resolveSavedWorkflowEntity(context$store, "scientific_product", identity)
    if (identical(hit$status, "hit")) return(hit$value$value$summary)
    if (is.null(summary)) {
        design <- readDIAExecutionComponents(manager, reference, fields = "design_matrix")@design_matrix
        columns <- as.character(design[[spec$slots$sample_id]])
        if (length(columns) > 10000L || anyNA(columns) || !all(columns %in% scope$metadata$columns))
            cli::cli_abort("declared progress samples are invalid", class = "saved_entity_invalid")
        releaseWorkflowTableReadScope(scope)
        scope <- newWorkflowTableReadScope(context$store, spec$components$protein_quant_table)
        assertWorkflowPhysicalTableScope(scope)
        unique_columns <- unique(columns)
        counts <- stats::setNames(integer(length(unique_columns)), unique_columns)
        for (block in split(unique_columns, ceiling(seq_along(unique_columns) / 64L))) {
            quoted <- as.character(DBI::dbQuoteIdentifier(scope$connection, block))
            expressions <- paste0("count(*) FILTER (WHERE ", quoted,
                " IS NOT NULL AND NOT isnan(", quoted, ")) AS ", quoted)
            value <- DBI::dbGetQuery(scope$connection, paste0("SELECT ",
                paste(expressions, collapse = ", "), " FROM read_parquet(?, hive_partitioning = false)"), params = list(duckDbLiteralPath(scope$path)))
            counts[block] <- as.integer(value[1L, ])
        }
        per_run <- data.frame(Run = columns, n_proteins = counts[columns])
        summary <- structure(list(is_protein_quant = TRUE, proteins = spec$dimensions$rows,
            proteins_per_run = dplyr::arrange(per_run, .data$Run), total_peptides = NA_integer_,
            peptides_per_protein = data.frame(), peptides_per_run = data.frame()), class = "DIAFilteringSummary")
    }
    value <- list(summary = summary, dependencies = list(scope$physical_reference,
        spec$components$design_matrix))
    product <- saveWorkflowConsumerEntity(context$store,
        newSavedWorkflowScientificProduct(value, "dia-protein-filtering-counts"),
        basename(tempfile("dia-protein-counts-")), identity, "scientific_product")
    snapshot <- context$snapshot
    snapshot$output_products[[paste0("counts-", reference$entity_id)]] <- product
    publishDIAStateHead(context, snapshot)
    summary
}

#' The two correlation operations (KIT-004): within-group Pearson pairs (a product) and the sample
#' selection at a threshold (a checkpointed object whose reference is the product).
#' @noRd
diaPearsonPairsOperation <- function() {
    newWorkflowOperation("pearson-pairs", "ProteinQuantitativeData",
        fields = c("protein_quant_table", "design_matrix", "protein_id_table"), unit = "whole_matrix",
        product_type = "dia-pearson-pairs", parameters = c("group", "tech_rep_remove_regex"),
        kernel = function(object, parameters, store) {
            pearsonCorForSamplePairs(object, tech_rep_remove_regex = parameters$tech_rep_remove_regex,
                correlation_group = parameters$group)
        })
}

diaPearsonSelectionOperation <- function() {
    newWorkflowOperation("pearson-selection", "ProteinQuantitativeData",
        fields = c("protein_quant_table", "design_matrix", "protein_id_table"), unit = "whole_matrix",
        output_class = "ProteinQuantitativeData", product_type = "dia-pearson-selection",
        parameters = c("pairs", "threshold"),
        kernel = function(object, parameters, store) {
            filterSamplesFn <- filterSamplesByProteinCorrelationThreshold
            filtered <- filterSamplesFn(object, pearson_correlation_per_pair = parameters$correlations,
                min_pearson_correlation_threshold = parameters$threshold)
            # KIT-041: on the DIA_LIMPA route the Limpa results travel with the object; a dropped sample leaves the
            # quantified EList (and its standard errors) as well as the matrix, so the EList the DA branch fits
            # matches the design. A DIA route object carries no such entry and is untouched.
            filtered <- subsetLimpaResultsToSamples(filtered)
            store$checkpoint(filtered, "pearson-filtered-science")
        })
}

#' The correlation filter's Skip as a step (KIT-248, VAL-238): no parameters, the fixed constant `skipped = TRUE`, no
#' kernel work. The Skip commits the normalised source as `correlation_filtered` in the controller
#' (`runDIAReferenceCorrelation`); the declaration names that step for the analysis record, the study parameters and
#' the replay.
#' @noRd
diaPearsonSkipOperation <- function() {
    newWorkflowOperation("pearson-skip", "ProteinQuantitativeData", fields = "design_matrix", unit = "store",
        parameters = character(), product_type = "dia-pearson-skip", fixed = list(skipped = TRUE),
        kernel = function(object, parameters, store) list())
}

#' Keep the Limpa results' sample columns in step with the design (KIT-041): the quantified EList, its standard
#' errors and observation counts are subset to the design's samples when a sample was dropped.
#' @noRd
subsetLimpaResultsToSamples <- function(object) {
    results <- object@args$limpa_dpc_quant_results
    if (!is.list(results) || is.null(results$quantified_elist)) return(object)
    samples <- as.character(object@design_matrix[[object@sample_id]])
    present <- colnames(results$quantified_elist$E)
    if (is.null(present) || setequal(present, samples)) return(object)
    keep <- intersect(present, samples)
    results$quantified_elist <- results$quantified_elist[, keep]
    for (field in c("standard_errors", "n_observations", "y_peptide_for_dpc")) {
        value <- results[[field]]
        if (is.matrix(value) && !is.null(colnames(value)) && all(keep %in% colnames(value)))
            results[[field]] <- value[, keep, drop = FALSE]
    }
    object@args$limpa_dpc_quant_results <- results
    object
}

#' RUV-III factors as covariates (KIT-041, the limpa script's chunk 19b) as a whole-matrix declaration run in
#' process: the script's negative-control sweep (`findBestNegCtrlPercentageCapped`), then `computeRuvCovariates`
#' (RUV-III with the design's replicate structure, the W factors); the output state carries the quantified matrix
#' unchanged and the design with `W1..Wk` appended; the optimisation table, the cancor plot and the RUV-adjusted
#' matrix (a component checkpoint, never a state) are the product.
#' @param ruv_design KIT-129 W3. `"legacy"` (the default): today's declaration and kernel path, the sweep gives the
#'   controls and k; its ten parameters and identities are unchanged. `"declared"`: the declaration gains the
#'   parameters of `diaRuvCovariatesRuleParameters` and the kernel is `diaRuvCovariatesByRuleKernel` (the control
#'   rule and the k rule as declared; the sweep runs only when the k rule is today's estimate).
#' @param first_pass KIT-313: under `"declared"`, the first-pass variant, which declares the share and the floor of the
#'   first-pass controls (`RUV_FIRST_PASS_PARAMETERS`); selected by `workflowRequestOperation` when the request carries the share.
#' @param batch KIT-314: under `"declared"`, the variant of the designs `batch_in_model` and `groups_all_features_batch`; it
#'   declares `ruv_design` and `ruv_batch_column` beside the rules (the design's `batch` column, carried in the DA model as a
#'   fixed term, never as a W column), and no other declaration does.
#' @noRd
diaRuvCovariatesOperation <- function(ruv_design = c("legacy", "declared"), first_pass = FALSE, batch = FALSE) {
    declared_rules <- identical(match.arg(ruv_design), "declared")
    first_pass_variant <- declared_rules && isTRUE(first_pass)
    batch <- declared_rules && isTRUE(batch)
    newWorkflowOperation("protein_ruv_covariates", "ProteinQuantitativeData",
        fields = c("protein_quant_table", "design_matrix", "protein_id_table"), unit = "whole_matrix",
        output_class = "ProteinQuantitativeData", product_type = "dia-ruv-covariates",
        # KIT-312 (VAL-553): the replay marker; a recorded step without it replays with the supplied controls tested.
        parameters = c("percentage_min", "percentage_max", "num_components_to_impute", "ruv_grouping_variable",
            "ruv_qval_cutoff", "ruv_fdr_method", "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_mode",
            if (declared_rules) diaRuvCovariatesRuleParameters, if (first_pass_variant) RUV_FIRST_PASS_PARAMETERS,
            if (batch) c("ruv_design", "ruv_batch_column")),
        # KIT-313: the replay markers of the first-pass rule; the first-pass variant declares the share and the floor.
        fixed = c(list(ruv_supplied_controls = "removed"), ruvFirstPassMarkerFixed(), ruvBatchSeFixed()),
        kernel = function(object, parameters, store) {
            if (declared_rules && (batch != isTRUE(parameters$ruv_design %in% RUV_BATCH_DESIGNS))) {
                cli::cli_abort("the batch designs run under their own declaration, with ruv_batch_column = \"batch\"",
                    class = "workflow_execution_invalid", call = NULL)
            }
            if (declared_rules) return(diaRuvCovariatesByRuleKernel(object, parameters, store))
            assertDiaRuvSweepParameters(parameters)
            # KIT-312: no supplied list here, so a state with a protected list is refused.
            assertRuvProtectedListMatches(object@args[[QC_PROTECTED_ARGS_KEY]], NULL)
            findBestNegCtrlPercentageCappedFn <- findBestNegCtrlPercentageCapped
            sweep <- suppressMessages(findBestNegCtrlPercentageCappedFn(object,
                percentage_range = seq(parameters$percentage_min, parameters$percentage_max, by = 1),
                num_components_to_impute = parameters$num_components_to_impute,
                ruv_grouping_variable = parameters$ruv_grouping_variable, ruv_qval_cutoff = parameters$ruv_qval_cutoff,
                ruv_fdr_method = parameters$ruv_fdr_method, separation_metric = parameters$separation_metric,
                k_penalty_weight = parameters$k_penalty_weight, adaptive_k_penalty = isTRUE(parameters$adaptive_k_penalty),
                verbose = FALSE))
            computeRuvCovariatesFn <- computeRuvCovariates
            factors <- computeRuvCovariatesFn(object, sweep$best_k, sweep$best_control_genes_index, parameters$ruv_grouping_variable)
            with_w <- object
            samples <- as.character(with_w@design_matrix[[with_w@sample_id]])
            for (i in seq_len(factors$k)) with_w@design_matrix[[paste0("W", i)]] <- unname(factors$W[samples, i])
            control_count <- sum(sweep$best_control_genes_index, na.rm = TRUE)
            with_w@args$ruvCovariates <- list(k = factors$k, percentage_as_neg_ctrl = sweep$best_percentage,
                control_count = control_count, replicate_structure = factors$replicate_structure,
                block_reason = factors$block_reason, blocks = factors$blocks,
                ruv_grouping_variable = parameters$ruv_grouping_variable, separation_score = sweep$best_separation_score,
                composite_score = sweep$best_composite_score, max_acceptable_k = sweep$max_acceptable_k,
                ruv_mode = parameters$ruv_mode %||% "covariates")
            covariates_reference <- store$checkpoint(with_w, "ruv-covariates-science")
            adjusted <- object
            adjusted_table <- as.data.frame(factors$adjusted)
            adjusted_table[[adjusted@protein_id_column]] <- rownames(factors$adjusted)
            rownames(adjusted_table) <- NULL
            adjusted@protein_quant_table <- adjusted_table[, colnames(object@protein_quant_table), drop = FALSE]
            adjusted_reference <- store$checkpoint(adjusted, "ruv-adjusted-science", from = covariates_reference)
            final_reference <- covariates_reference
            if (identical(parameters$ruv_mode, "correction")) {
                # KIT-056 (user decision 2026-10-22): the DIA route's form on this route. The RUV-III adjusted matrix
                # (Y - W alpha, RUV-III's newY, the same fit, k and controls as the covariates mode) becomes the state's
                # protein table and the owned DPC EList's E; the DPC standard errors and observation counts are kept as
                # quantified (a linear shift of E leaves both valid); the design carries no W terms; dpcDE then fits the
                # plain formula on the corrected EList.
                corrected <- adjusted
                results <- corrected@args$limpa_dpc_quant_results
                if (!is.list(results) || is.null(results$quantified_elist))
                    cli::cli_abort("the RUV-III correction needs the DPC quantification's owned EList", class = "workflow_execution_invalid")
                E <- results$quantified_elist$E
                if (!all(rownames(E) %in% rownames(factors$adjusted)) || !all(colnames(E) %in% colnames(factors$adjusted)))
                    cli::cli_abort("the RUV-III adjusted matrix does not cover the quantified EList", class = "workflow_execution_invalid")
                results$quantified_elist$E <- factors$adjusted[rownames(E), colnames(E), drop = FALSE]
                corrected@args$limpa_dpc_quant_results <- results
                corrected@args$ruvCovariates <- with_w@args$ruvCovariates
                final_reference <- store$checkpoint(corrected, "ruv-corrected-science", from = covariates_reference)
                corrected <- results <- E <- NULL
            }
            cancor_plot <- if (!is.null(sweep$best_cancor_plot)) ggplot2::ggplotGrob(stripProtNormQcPlotOwners(sweep$best_cancor_plot)) else NULL
            ruv_result <- list(best_percentage = sweep$best_percentage, best_k = factors$k,
                best_control_genes_index = sweep$best_control_genes_index, best_separation_score = sweep$best_separation_score,
                best_composite_score = sweep$best_composite_score, optimization_results = sweep$optimization_results,
                best_cancor_plot = cancor_plot, max_acceptable_k = sweep$max_acceptable_k, sample_size = sweep$sample_size,
                separation_metric_used = parameters$separation_metric, k_penalty_weight = parameters$k_penalty_weight,
                adaptive_k_penalty_used = isTRUE(parameters$adaptive_k_penalty),
                ruv_mode = parameters$ruv_mode %||% "covariates", replicate_structure = factors$replicate_structure, block_reason = factors$block_reason)
            object <- with_w <- adjusted <- NULL
            list(covariates = covariates_reference, adjusted = adjusted_reference, final = final_reference,
                ruv_mode = parameters$ruv_mode %||% "covariates", ruv_result = ruv_result,
                W = factors$W, best_k = factors$k, percentage = sweep$best_percentage, controls = sweep$best_control_genes_index,
                control_count = control_count, replicate_structure = factors$replicate_structure,
                block_reason = factors$block_reason, blocks = factors$blocks,
                parameters = parameters[c("percentage_min", "percentage_max", "num_components_to_impute", "ruv_grouping_variable",
                    "ruv_qval_cutoff", "ruv_fdr_method", "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_mode")])
        })
}

#' The `[ruvCovariates]` parameters of a project (KIT-041): the project's configuration section when present, else
#' the shipped defaults; `ruv_grouping_variable` from the tab's selection when given; `ruv_mode` (KIT-056) the tab's
#' choice, `covariates` (the script's method, the default) or `correction` (the DIA route's form).
#' @param ruv_control_rule,ruv_k_rule,ruv_k,ruv_control_ids,ruv_k_seed KIT-129 W3. With the defaults the value is
#'   today's ten parameters, unchanged. A control rule other than today's sweep appends the five rule parameters
#'   (`resolveDiaRuvRuleParameters`), for `diaRuvCovariatesOperation("declared")`.
#' @noRd
resolveDIARuvCovariatesParameters <- function(config_list, grouping = NULL, ruv_mode = "covariates",
    ruv_control_rule = "sweep_least_significant", ruv_k_rule = NULL, ruv_k = NULL, ruv_control_ids = NULL, ruv_k_seed = NULL) {
    if (!is.character(ruv_mode) || length(ruv_mode) != 1L || !ruv_mode %in% c("covariates", "correction"))
        cli::cli_abort("ruv_mode must be covariates or correction", class = "workflow_execution_invalid")
    section <- config_list$ruvCovariates %||% list()
    shipped <- readWorkflowShippedDefaults()$ruvCovariates %||% list()
    pick <- function(name, default) {
        value <- section[[name]] %||% shipped[[name]] %||% default
        value
    }
    numeric <- function(name, default) as.numeric(pick(name, default))
    parameters <- list(percentage_min = numeric("percentage_min", 1), percentage_max = numeric("percentage_max", 30),
        num_components_to_impute = numeric("num_components_to_impute", 5),
        ruv_grouping_variable = grouping %||% as.character(pick("ruv_grouping_variable", "group")),
        ruv_qval_cutoff = numeric("ruv_qval_cutoff", 0.05), ruv_fdr_method = as.character(pick("ruv_fdr_method", "BH")),
        separation_metric = as.character(pick("separation_metric", "max_difference")),
        k_penalty_weight = numeric("k_penalty_weight", 0.5),
        adaptive_k_penalty = tolower(as.character(pick("adaptive_k_penalty", "true"))) %in% c("true", "1", "yes"),
        ruv_mode = ruv_mode)
    todays_sweep <- identical(ruv_control_rule, "sweep_least_significant") && is.null(ruv_k_rule) && is.null(ruv_k) &&
        is.null(ruv_control_ids) && is.null(ruv_k_seed)
    if (todays_sweep) return(parameters)
    c(parameters, resolveDiaRuvRuleParameters(ruv_mode, ruv_control_rule, ruv_k_rule, ruv_k, ruv_control_ids, ruv_k_seed))
}

#' The declared parameters of the RUV covariates' control rule and k rule (KIT-129 W3), after the sweep's ten.
#' @noRd
diaRuvCovariatesRuleParameters <- c("ruv_control_rule", "ruv_k_rule", "ruv_k", "ruv_control_ids", "ruv_k_seed")

#' Today's declaration takes none of the rule parameters (KIT-129 audit F3): a request that carries one is refused,
#' never run as the sweep. Its identity reads the sweep's ten parameters only, so `runSavedOperation` returns a saved
#' sweep product for such a request before any kernel runs; the route's compute half
#' (`computeDIAReferenceRuvCovariates`) therefore checks before the runner, and the kernel checks on a computed run.
#' @param parameters A request's parameters.
#' @return `parameters`, invisibly; an error of class `workflow_execution_invalid` (the legacy refusal of every omic,
#'   KIT-129 item 1) when a rule parameter is present with a value.
#' @noRd
assertDiaRuvSweepParameters <- function(parameters) {
    given <- Filter(\(name) !is.null(parameters[[name]]), diaRuvCovariatesRuleParameters)
    if (length(given)) {
        cli::cli_abort(c("today's RUV covariates declaration (the sweep) takes no rule parameter; the request carries {.val {given}}",
            i = "a control rule or a k rule runs under {.code diaRuvCovariatesOperation(\"declared\")}"),
            class = "workflow_execution_invalid", call = NULL)
    }
    invisible(parameters)
}

#' The control rule and the k rule of the RUV covariates as declared parameters (KIT-129 W3). The control rules are
#' the designs of KIT-129 section 1b that leave today's sweep: `all_features` (arms 7 and 16 of simulator S2),
#' `supplied_list` (arm 8) and `first_pass_drop_top_25` (arm 5). The k rule, when none is given, is the one the
#' design was measured with: the estimated count, or today's estimate for the first-pass nulls. Offered in the
#' covariates mode only.
#' @param ruv_mode,ruv_control_rule,ruv_k_rule,ruv_k,ruv_control_ids,ruv_k_seed The tab's choices; `ruv_k` for the
#'   k rule `user` only, `ruv_control_ids` for `supplied_list` only, `ruv_k_seed` the seed of the estimated count.
#' @return The five parameters of `diaRuvCovariatesRuleParameters`.
#' @noRd
resolveDiaRuvRuleParameters <- function(ruv_mode, ruv_control_rule, ruv_k_rule = NULL, ruv_k = NULL,
                                        ruv_control_ids = NULL, ruv_k_seed = NULL) {
    invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
    declared <- setdiff(RUV_CONTROL_RULES, "sweep_least_significant")
    if (!checkmate::test_choice(ruv_control_rule, declared)) {
        invalid(paste0("a k rule, a k, a control list or a seed needs ruv_control_rule to be one of ",
            paste(declared, collapse = ", "), "; today's sweep takes none of them"))
    }
    if (!identical(ruv_mode, "covariates")) invalid("a declared control rule is offered in the covariates mode only")
    ruv_k_rule <- ruv_k_rule %||% if (ruv_control_rule %in% c("first_pass_drop_top_25", RUV_FIRST_PASS_RULE)) "sweep_bounded" else "num_sv_be"
    if (!checkmate::test_choice(ruv_k_rule, RUV_K_RULES)) {
        invalid(paste("ruv_k_rule must be one of", paste(RUV_K_RULES, collapse = ", ")))
    }
    if (identical(ruv_k_rule, "user") != checkmate::test_int(ruv_k, lower = 1)) {
        invalid("ruv_k is a whole number of 1 or more for the k rule user, and is given for no other rule")
    }
    if (identical(ruv_control_rule, "supplied_list") != checkmate::test_character(ruv_control_ids, min.len = 1L, any.missing = FALSE)) {
        invalid("ruv_control_ids names the control proteins for the control rule supplied_list, and is given for no other rule")
    }
    ruv_k_seed <- ruv_k_seed %||% RUV_FACTOR_COUNT_SEED
    if (!checkmate::test_int(ruv_k_seed)) invalid("ruv_k_seed must be a whole number")
    list(ruv_control_rule = ruv_control_rule, ruv_k_rule = ruv_k_rule, ruv_k = if (!is.null(ruv_k)) as.integer(ruv_k),
        ruv_control_ids = if (!is.null(ruv_control_ids)) sort(unique(ruv_control_ids)), ruv_k_seed = as.integer(ruv_k_seed))
}

#' The first pass of the first-pass-nulls control rule on the DIA_LIMPA route (KIT-129 W3; arm 5 of simulator S2):
#' the route's own test without RUV, `limpa::dpcDE` on the quantified EList with the groups as the model and the
#' design's technical-replicate block, then the moderated F test of the differences between the groups (trend and
#' robust, the shipped settings). The contrasts of the DA are not known at the RUV step; with two groups the F test
#' is the test of their difference, which is what the arm ranked.
#' @param object The quantified `ProteinQuantitativeData` object, carrying the DPC quantification's EList.
#' @param grouping The RUV grouping variable.
#' @return The p-values, named by protein.
#' @noRd
diaRuvFirstPassPValues <- function(object, grouping) {
    results <- object@args$limpa_dpc_quant_results
    if (!is.list(results) || is.null(results$quantified_elist) || !requireNamespace("limpa", quietly = TRUE)) {
        cli::cli_abort("the first-pass test needs limpa and the DPC quantification's owned EList", class = "workflow_execution_invalid")
    }
    design <- asOmicsDesignLabels(as.data.frame(object@design_matrix))
    rownames(design) <- as.character(design[[object@sample_id]])
    model <- stats::model.matrix(stats::as.formula(paste("~ 0 +", grouping)), design)
    samples <- rownames(model)
    elist <- results$quantified_elist
    if (ncol(model) < 2L || !all(samples %in% colnames(elist$E))) {
        cli::cli_abort("the first-pass test needs two groups or more and every sample of the design in the quantified EList",
            class = "workflow_execution_invalid")
    }
    replicate <- resolveProtTechnicalReplicateBlock(design[samples, , drop = FALSE], object@group_id, object@technical_replicate_id)
    fit <- limpa::dpcDE(elist[, samples], model, plot = FALSE, block = if (isTRUE(replicate$technical)) replicate$block else NULL)
    differences <- rbind(-1, diag(ncol(model) - 1L))
    rownames(differences) <- colnames(model)
    tested <- limma::eBayes(limma::contrasts.fit(fit, differences), trend = TRUE, robust = TRUE)
    stats::setNames(tested$F.p.value, rownames(tested$coefficients))
}

#' The separation rule for k on a supplied control list on the DIA with limpa route (KIT-129 sixth pass item 3), as
#' simulator S2's `separationK` computes it for arm 22: the canonical-correlation curve of the controls against all
#' proteins (`prepareRuvCancorInput` with the declaration's components, `ruvCancorFromInput` with the grouping), up to
#' `min(calculateAdaptiveMaxK(samples), controls - 1)`, k at the first largest all-minus-control difference.
#' @param object The quantified `ProteinQuantitativeData` object.
#' @param controls A logical vector over the protein rows.
#' @param grouping The grouping column. @param components `num_components_to_impute`.
#' @return `list(k, plot)`; refuses with `ruv_k_not_estimated` (and `ruv_k_refused`) when the curve gives no k.
#' @noRd
diaRuvSeparationRuleK <- function(object, controls, grouping, components) {
    plot <- ruvCancorFromInput(prepareRuvCancorInput(object, components), object, unname(controls), grouping)
    curve <- plot$data[plot$data$K <= min(calculateAdaptiveMaxK(nrow(omicsOrdinaryRows(object@design_matrix))), sum(controls) - 1), , drop = FALSE]
    of_controls <- curve$featureset == "Control"
    difference <- curve$cc[curve$featureset == "All"] - curve$cc[of_controls]
    best <- which(difference == max(difference, na.rm = TRUE))
    if (!length(best)) {
        cli::cli_abort("the number of unwanted factors (k) is refused: the separation rule returned no k for the supplied list",
            class = c("ruv_k_not_estimated", "ruv_k_refused"), call = NULL)
    }
    list(k = as.integer(curve$K[of_controls][[best[[1L]]]]), plot = plot)
}

#' The controls, k and factors of the RUV covariates by declared rules (KIT-129 W3), with no store: the science of
#' `diaRuvCovariatesByRuleKernel`. The controls follow the control rule; k comes from `resolveRuvFactorCount` (the
#' estimated count on the quantified matrix, today's sweep estimate, or the user's number) under the limit the
#' design carries; the factors are `computeRuvCovariates` with the design's replicate structure, as today (the
#' declared technical replicates where the design has them, else the groups).
#'
#' A user's k above the limit, the separation rule with all proteins as controls and a missing `sva` are errors
#' for the user to act on. Under an automatic rule, what the data cannot give (too few complete proteins or
#' samples for the estimate, a k above the limit) leaves the run without RUV, with a warning of class
#' `dia_ruv_not_applied`; an estimate of 0 does the same with the resolver's message (`ruv_k_zero`).
#' @param object The quantified `ProteinQuantitativeData` object.
#' @param parameters The declaration's parameters (`resolveDIARuvCovariatesParameters` with a control rule).
#'
#' Supplied ids that are not in the protein table raise a warning of class `dia_ruv_control_ids_unmatched` with
#' the fields `matched`, `listed` and `unmatched` (audit F6); a list that matches none is refused, as before.
#' @return `list(status, reason, k, factors, controls, controls_unmatched, sweep, replicate_structure, block_reason,
#'   blocks)`: `status` is `ok`, `none` (k = 0) or `refused`; `k` the resolver's record; `factors` the value of
#'   `computeRuvCovariates` or NULL; `controls` a logical vector named by protein; `sweep` today's sweep when it ran.
#' @noRd
computeDiaRuvCovariatesByRule <- function(object, parameters) {
    invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
    control_rule <- parameters$ruv_control_rule
    k_rule <- parameters$ruv_k_rule
    grouping <- parameters$ruv_grouping_variable
    design <- object@design_matrix
    if (!checkmate::test_choice(control_rule, setdiff(RUV_CONTROL_RULES, "sweep_least_significant")) ||
        !checkmate::test_choice(k_rule, RUV_K_RULES) || !identical(parameters$ruv_mode, "covariates")) {
        invalid("the declared RUV covariates need a control rule, a k rule and the covariates mode")
    }
    if (!checkmate::test_choice(grouping, names(design))) invalid("the RUV grouping variable is not a column of the design")
    ids <- as.character(object@protein_quant_table[[object@protein_id_column]])
    # VAL-1257: controls, k and the limits are decided on the ordinary samples; the factors are then given to every sample.
    every_sample <- object
    object <- omicsModelObject(object)
    design <- object@design_matrix
    samples <- as.character(design[[object@sample_id]])
    # KIT-314: with the batch in the model the second limit is n - rank([groups, batch]) - 1.
    batch_declaration <- if (!is.null(parameters$ruv_batch_column)) assertProtRuvBatchEstimable(design, object@group_id)

    # --- Controls ---
    unmatched <- character()
    controls <- if (identical(control_rule, "all_features")) {
        rep(TRUE, length(ids))
    } else if (identical(control_rule, "supplied_list")) {
        unmatched <- setdiff(parameters$ruv_control_ids, ids)
        matched <- ids %in% parameters$ruv_control_ids
        if (!any(matched)) invalid("none of the supplied control ids is in the protein table")
        if (length(unmatched)) {
            listed <- length(unique(parameters$ruv_control_ids))
            cli::cli_warn(c("{sum(matched)} of {listed} supplied control ids are in the protein table; the controls are those {sum(matched)}",
                i = "not in the table: {.val {utils::head(unmatched, 5L)}}{if (length(unmatched) > 5L) ' and others'}"),
                class = "dia_ruv_control_ids_unmatched", matched = sum(matched), listed = listed, unmatched = unmatched)
        }
        matched
    } else {
        first_pass <- diaRuvFirstPassPValues(object, grouping)[ids]
        if (anyNA(first_pass)) invalid("the first-pass test gave no p-value for some proteins of the table")
        # arm 5 of simulator S2: every protein outside the 25% most significant of the first pass; KIT-313: the proteins with
        # the largest p-values, at most the declared share of them (the earlier rule without the share)
        first_pass_parameters <- ruvFirstPassParameters(parameters, TRUE)
        if (identical(control_rule, RUV_FIRST_PASS_RULE) == is.null(first_pass_parameters$share)) {
            invalid("the control rule first_pass_least_changed takes the share of the first-pass controls, and the earlier rule takes none")
        }
        ruvFirstPassRankControls(first_pass, first_pass_parameters$share, first_pass_parameters$min)
    }

    # --- k ---
    replicates <- resolveProtRuvReplicateBlocks(design, object@sample_id, object@group_id, object@technical_replicate_id, grouping)
    block <- resolveProtTechnicalReplicateBlock(design, object@group_id, object@technical_replicate_id)
    # Decision M28: on a design with declared technical replicates the biological units carry the test, so k is limited
    # by them and the count removes them.
    units <- if (isTRUE(block$technical)) block$block
    limit <- ruvFactorCountLimit(length(samples), replicates$blocks, length(unique(as.character(design[[grouping]]))), sum(controls),
        units = if (!is.null(units)) length(unique(units)), batch_residual_df = batch_declaration$residual_df)
    # Today's sweep runs only where the resolver reads it: the separation rule, which it refuses with all proteins
    # as controls before asking for a k. KIT-129 sixth pass item 3: with a supplied list the separation rule reads that
    # list (simulator S2's arm 22, `diaRuvSeparationRuleK`), as in the other omics; the sweep is not run.
    # A refusal of the rule is raised where the resolver reads it, so that an automatic rule leaves the run without RUV.
    separation <- if (identical(k_rule, "sweep_bounded") && identical(control_rule, "supplied_list")) {
        tryCatch(diaRuvSeparationRuleK(object, controls, grouping, parameters$num_components_to_impute),
            ruv_k_not_estimated = \(condition) condition)
    }
    sweep <- if (identical(k_rule, "sweep_bounded") && !identical(control_rule, "all_features") && is.null(separation)) {
        suppressMessages(findBestNegCtrlPercentageCapped(object,
            percentage_range = seq(parameters$percentage_min, parameters$percentage_max, by = 1),
            num_components_to_impute = parameters$num_components_to_impute,
            ruv_grouping_variable = grouping, ruv_qval_cutoff = parameters$ruv_qval_cutoff,
            ruv_fdr_method = parameters$ruv_fdr_method, separation_metric = parameters$separation_metric,
            k_penalty_weight = parameters$k_penalty_weight, adaptive_k_penalty = isTRUE(parameters$adaptive_k_penalty),
            verbose = FALSE))
    }
    resolveK <- function() {
        resolveRuvFactorCount(k_rule, control_rule, limit, k_user = parameters$ruv_k,
            # The count removes the groups, or the biological units on a design with technical replicates (M28).
            estimate_count = \() estimateRuvFactorCount(as.matrix(object@protein_quant_table[, samples, drop = FALSE]),
                design[[grouping]], seed = parameters$ruv_k_seed, technical_replicates = isTRUE(block$technical), units = units),
            separation_rule = \() if (inherits(separation, "condition")) stop(separation) else if (!is.null(separation)) separation$k else
                sweep$best_k)
    }
    keep <- \(condition) condition
    k <- if (identical(k_rule, "user")) {
        resolveK()
    } else {
        tryCatch(resolveK(), ruv_factor_count_too_few_features = keep, ruv_factor_count_too_few_samples = keep,
            ruv_k_above_limit = keep, ruv_k_not_estimated = keep)
    }
    if (inherits(k, "condition")) {
        # What the data cannot give under an automatic rule: no RUV for this run, said and recorded.
        reason <- conditionMessage(k)
        cli::cli_warn("RUV is not applied on this run: {reason}", class = "dia_ruv_not_applied")
        k <- list(k = 0L, k_rule = k_rule, k_estimate = NA_integer_, k_estimate_reason = reason, k_max = limit$k_max,
            control_rule = control_rule, status = "refused", reason = reason, estimate = NULL)
    }

    # --- Factors ---
    factors <- if (identical(k$status, "ok")) computeRuvCovariates(every_sample, k$k, controls, grouping)
    list(status = k$status, reason = k$reason, k = k, factors = factors, controls = stats::setNames(controls, ids),
        controls_unmatched = unmatched, sweep = sweep, separation = if (!inherits(separation, "condition")) separation,
        replicate_structure = replicates$structure,
        block_reason = block$reason, blocks = replicates$blocks)
}

#' The kernel of the RUV covariates by declared rules (KIT-129 W3): `computeDiaRuvCovariatesByRule`, then the same
#' products as today's kernel. The output state carries the quantified matrix unchanged, `W1..Wk` in the design and
#' the declaration `args$ruvCovariates` with the rules and k's source; the RUV-adjusted matrix is a component
#' checkpoint for the QC plots.
#'
#' The product describes what this run used (audit F2 of 2026-11-18). A run without RUV (an estimate of 0, or a
#' refusal) returns the input as the state and no adjusted matrix of its own; its mode is `"none"` in the product,
#' in `ruv_result` and in the state's `args`, with `ruv_applied = FALSE` and the reason, and it names no controls
#' and no control count as used (`controls` NULL, `control_count` NA). The sweep's percentage is not a quantity of a
#' declared run (`percentage`, `best_percentage` NA); the count the control rule selected is
#' `ruv_controls_selected`. When the sweep gave k, its own record (its k, percentage, control count, scores, table
#' and plot) is `ruv_result$k_sweep`, never the run's own fields (`optimization_results` and `best_cancor_plot`
#' absent, the scores NA). The estimated count's record (`k_estimate`, for `plotRuvFactorCount`) is kept whenever
#' it was computed.
#' @param object,parameters,store As a declaration's kernel.
#' @return Today's product (`covariates`, `adjusted`, `final`, `ruv_mode`, `ruv_result`, `W`, `best_k`,
#'   `percentage`, `controls`, `control_count`, `replicate_structure`, `block_reason`, `blocks`, `parameters`) and
#'   `ruv_control_rule`, `ruv_k_rule`, `ruv_k_estimate`, `ruv_applied`, `ruv_not_applied_reason`,
#'   `ruv_controls_selected`.
#' @noRd
diaRuvCovariatesByRuleKernel <- function(object, parameters, store) {
    # KIT-312: DIA with limpa runs no filter that protects a list, so a state that carries a protected list must carry this
    # step's list; a supplied list on a state with none is as the filters left it (they are not in scope here).
    supplied <- identical(parameters$ruv_control_rule, "supplied_list")
    listed <- if (supplied) parameters$ruv_control_ids
    protected <- object@args[[QC_PROTECTED_ARGS_KEY]]
    if (length(protected) || !supplied) assertRuvProtectedListMatches(protected, listed)
    # KIT-314: the batch designs name the design's `batch` column; the batch alone in the model removes nothing, so no factors
    # are computed: the state declares the batch and no W.
    batch_design <- isTRUE(parameters$ruv_design %in% RUV_BATCH_DESIGNS)
    if (batch_design && !identical(parameters$ruv_batch_column, "batch")) {
        cli::cli_abort("the batch designs run with ruv_batch_column = \"batch\"", class = "workflow_execution_invalid", call = NULL)
    }
    result <- if (identical(parameters$ruv_design, "batch_in_model")) {
        assertProtRuvBatchEstimable(omicsOrdinaryRows(object@design_matrix), object@group_id)
        reason <- "the design batch_in_model: the batch is in the model, no factors"
        list(status = "none", reason = reason, k = list(control_rule = "all_features", k_rule = NA_character_,
            k_estimate = NA_integer_, k_estimate_reason = NA_character_, k_max = NA_integer_, estimate = NULL),
            factors = NULL, controls = NULL, controls_unmatched = character(), sweep = NULL, separation = NULL,
            replicate_structure = NA_character_, block_reason = NA_character_, blocks = NA_integer_)
    } else computeDiaRuvCovariatesByRule(object, parameters)
    applied <- identical(result$status, "ok")
    factors <- result$factors
    # KIT-313: the joint check under the first-pass control rule at the current rule only (VAL-592: the earlier rule runs no
    # check and records none of its fields); a refusal stops the step before anything is saved. The limpa route passes the design its control rule names.
    first_pass_check <- NULL
    if (parameters$ruv_control_rule %in% c("first_pass_drop_top_25", RUV_FIRST_PASS_RULE) && ruvFirstPassCurrent()) {
        first_pass_parameters <- ruvFirstPassParameters(parameters, TRUE)
        # VAL-1257: the factors are tested against the groups of the ordinary samples.
        tested <- omicsOrdinaryFactors(factors$W, object@design_matrix, object@sample_id)
        first_pass_check <- ruvDesignCorrelationCheck(tested, ruvFactorGroups(tested, object@design_matrix, object@sample_id,
            object@group_id), "dia_limpa", "RUV-III")
        ruvSignalDesignCorrelation(first_pass_check, "dia_limpa", first_pass_parameters$share %||% NA_real_,
            if (applied) factors$k else 0L)
    }
    sweep <- result$sweep
    best_k <- if (applied) factors$k else 0L
    ruv_mode <- if (applied) "covariates" else "none"
    controls <- if (applied) result$controls
    control_count <- if (applied) sum(result$controls) else NA_integer_
    rules <- list(ruv_control_rule = result$k$control_rule, ruv_k_rule = result$k$k_rule, ruv_k_estimate = result$k$k_estimate,
        ruv_applied = applied, ruv_not_applied_reason = result$reason, ruv_controls_selected = sum(result$controls))
    with_w <- object
    samples <- as.character(with_w@design_matrix[[with_w@sample_id]])
    for (i in seq_len(best_k)) with_w@design_matrix[[paste0("W", i)]] <- unname(factors$W[samples, i])
    with_w@args$ruvCovariates <- c(list(k = best_k, percentage_as_neg_ctrl = NA_real_, control_count = control_count,
        replicate_structure = result$replicate_structure, block_reason = result$block_reason, blocks = result$blocks,
        ruv_grouping_variable = parameters$ruv_grouping_variable, separation_score = NA_real_, composite_score = NA_real_,
        max_acceptable_k = NA_integer_, ruv_mode = ruv_mode), rules, if (batch_design) list(ruv_batch_column = parameters$ruv_batch_column),
        # KIT-320 (VAL-651 (3)): the batch alone in the model takes the exact per-comparison step; absent under the earlier rule
        if (batch_design && !isTRUE(best_k > 0L) && ruvBatchSeInForce()) list(ruv_batch_se = "exact_per_comparison"))
    # KIT-312 (VAL-553): the supplied controls leave the states the DA reads, after W is estimated and applied; the owned
    # DPC EList the limpa DA fits loses their rows with them.
    removed_controls <- NULL
    without_controls <- function(state) state
    if (supplied && ruvSuppliedControlsRemovedInForce()) {
        removed_controls <- sort(intersect(listed, as.character(object@protein_quant_table[[object@protein_id_column]])), method = "radix")
        without_controls <- function(state) dropLimpaSuppliedControls(state, listed)
    }
    covariates_reference <- store$checkpoint(without_controls(with_w), "ruv-covariates-science")
    adjusted_reference <- covariates_reference
    if (applied) {
        adjusted <- object
        adjusted_table <- as.data.frame(factors$adjusted)
        adjusted_table[[adjusted@protein_id_column]] <- rownames(factors$adjusted)
        rownames(adjusted_table) <- NULL
        adjusted@protein_quant_table <- adjusted_table[, colnames(object@protein_quant_table), drop = FALSE]
        adjusted_reference <- store$checkpoint(without_controls(adjusted), "ruv-adjusted-science", from = covariates_reference)
    }
    # KIT-129 sixth pass item 3: the separation rule on a supplied list keeps its k and plot where the sweep's are kept.
    k_sweep <- if (!is.null(result$separation)) {
        list(best_k = result$separation$k, control_count = sum(result$controls), rule = "separation_on_supplied_list",
            cancor_plot = ggplot2::ggplotGrob(stripProtNormQcPlotOwners(result$separation$plot)))
    } else if (!is.null(sweep)) {
        list(best_k = sweep$best_k, best_percentage = sweep$best_percentage,
            control_count = sum(sweep$best_control_genes_index, na.rm = TRUE), separation_score = sweep$best_separation_score,
            composite_score = sweep$best_composite_score, max_acceptable_k = sweep$max_acceptable_k,
            separation_metric = parameters$separation_metric, k_penalty_weight = parameters$k_penalty_weight,
            adaptive_k_penalty = isTRUE(parameters$adaptive_k_penalty), optimization_results = sweep$optimization_results,
            cancor_plot = if (!is.null(sweep$best_cancor_plot)) ggplot2::ggplotGrob(stripProtNormQcPlotOwners(sweep$best_cancor_plot)))
    }
    ruv_result <- c(list(best_percentage = NA_real_, best_k = best_k, best_control_genes_index = controls,
        best_separation_score = NA_real_, best_composite_score = NA_real_, max_acceptable_k = NA_integer_,
        sample_size = length(samples), ruv_mode = ruv_mode, replicate_structure = result$replicate_structure,
        block_reason = result$block_reason), rules,
        list(ruv_k_estimate_reason = result$k$k_estimate_reason, k_max = result$k$k_max, k_estimate = result$k$estimate,
            k_sweep = k_sweep, controls_unmatched = result$controls_unmatched,
            # KIT-129 fourth pass item 4: the factor-tied-to-groups check on this run's W (no threshold validated on this
            # route, decision M27: the value without a verdict).
            # VAL-1257: pooled samples are not in the statistic.
            ruv_group_association = ruvGroupAssociationCheck(omicsOrdinaryFactors(factors$W, object@design_matrix, object@sample_id),
                ruvFactorGroups(omicsOrdinaryFactors(factors$W, object@design_matrix, object@sample_id), object@design_matrix,
                    object@sample_id, object@group_id), "dia_limpa", NA_character_, result$k$k_rule)),
        # KIT-313 (VAL-592): the name exists only where the check ran; a product that did not run it has no such name
        if (!is.null(first_pass_check)) list(ruv_first_pass = ruvFirstPassRecordFields(first_pass_check, first_pass_parameters$share,
            first_pass_parameters$min, "RUV-III")))
    c(list(covariates = covariates_reference, adjusted = adjusted_reference, final = covariates_reference,
        ruv_mode = ruv_mode, ruv_result = ruv_result, W = factors$W, best_k = best_k, percentage = NA_real_,
        controls = controls, control_count = control_count, replicate_structure = result$replicate_structure,
        block_reason = result$block_reason, blocks = result$blocks,
        parameters = c(parameters[c("percentage_min", "percentage_max", "num_components_to_impute", "ruv_grouping_variable",
            "ruv_qval_cutoff", "ruv_fdr_method", "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_mode",
            diaRuvCovariatesRuleParameters, intersect(RUV_FIRST_PASS_PARAMETERS, names(parameters)),
            if (batch_design) c("ruv_design", "ruv_batch_column"))],
            if (batch_design) list(ruv_batch_levels = ruvBatchLevelsText(object@design_matrix, parameters$ruv_batch_column)))),
        # KIT-312: the controls removed at the end of the step and their digest
        if (!is.null(removed_controls)) list(ruv_controls_removed = removed_controls,
            ruv_controls_removed_sha256 = trxControlListSha256(removed_controls)), rules)
}

#' Run or reuse the RUV-covariates declaration on the DIA_LIMPA route and publish its outputs (KIT-041): after
#' the correlation filter, the state `ruv_covariates` (label `13_ruv_covariates`) commits the quantified matrix
#' unchanged with the W design; the adjusted matrix's QC plots, the cancor plot, the optimisation table and the
#' W design are published as the step's files.
#' @param settings `ruv_mode` (`covariates`, or `correction` since KIT-056: the state `ruv_corrected` commits the
#'   adjusted matrix as the protein table and the owned EList's E, no W terms), `color_variable`, `shape_variable`.
#' @param workflow,norm_data,paths Existing GUI owners and publication paths.
#' @param ruv_qc The module's RUV-corrected QC callback (takes a reference).
#' @param grouping Function returning the RUV grouping variable.
#' @return The accepted `ruv_covariates` reference.
#' @noRd
runDIAReferenceRuvCovariates <- function(settings, workflow, norm_data, paths, omic_type, experiment_label, ruv_qc, grouping) {
    prior_plot <- ggplot2::get_last_plot()
    on.exit(ggplot2::set_last_plot(prior_plot), add = TRUE)
    manager <- workflow$state_manager
    withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "ruv-covariates")
        source <- diaRuvCovariatesSource(manager, norm_data)
        parameters <- diaRuvCovariatesRequestParameters(workflow$config_list, grouping(), settings)
        run <- computeDIAReferenceRuvCovariates(manager, source, parameters)
        commit <- diaRuvCovariatesCommit(manager, parameters, run)
        if (!is.null(commit)) commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        publishDIAReferenceRuvCovariates(manager, settings, run, workflow, norm_data, paths, ruv_qc)
    })
}

#' The RUV covariates' source, as the tab sends it in process and to the worker (GUI audit P-35, F111-02): the recorded
#' input, else the tab's correlation result, else the head. The source is recorded as the step's input, as the
#' normalisation records its own (`diaNormalizationRequest`), because the publication half points the tab's correlation
#' result at the committed RUV state: a repeated click or a mode switch then starts from the correlation result again,
#' never from a state that already holds the correction or the W terms. The correlation's publication clears the record.
#' @param manager,norm_data Session owner and the tab's state.
#' @return The source reference.
#' @noRd
diaRuvCovariatesSource <- function(manager, norm_data) {
    assertDIARuvCovariatesCurrent(manager, norm_data)
    source <- norm_data$ruv_covariates_input_reference %||% norm_data$correlation_filtered_obj %||% getDIAStateReference(manager)
    if (!isSavedWorkflowReference(source)) cli::cli_abort("the correlation step must complete before the RUV covariates")
    norm_data$ruv_covariates_input_reference <- source
    source
}

#' The RUV covariates' compute half (KIT-111 D3): the declaration on the source, reused on a hit. Worker-safe.
#' @return `runSavedOperation`'s run.
#' @noRd
computeDIAReferenceRuvCovariates <- function(manager, source, parameters) {
    # KIT-129 integration item 1: the declared rules' declaration when the request names a control rule, on both paths.
    chosen <- workflowRequestOperation(manager, workflowOperationEntry("protein_ruv_covariates"), source, parameters)
    # KIT-129 audit F3: before the runner, whose identity lookup would return today's saved product for a request
    # that carries rule parameters.
    if (identical(chosen$declaration$parameters, workflowOperationEntry("protein_ruv_covariates")$parameters)) assertDiaRuvSweepParameters(parameters)
    runSavedOperation(manager, chosen$declaration, source, chosen$parameters)
}

#' The RUV covariates' parameters the tab sends, in process and to the worker (KIT-129 integration item 1): today's
#' (`resolveDIARuvCovariatesParameters`), and with the gate on the rules of a declared design the settings name
#' (`ruv_control_rule`, `ruv_k_rule`, `ruv_k`, `ruv_control_ids`, `ruv_k_seed`).
#' @param config_list,grouping As `resolveDIARuvCovariatesParameters`.
#' @param settings The tab's settings (`ruv_mode`, and the rules).
#' @return The declaration's parameters.
#' @noRd
diaRuvCovariatesRequestParameters <- function(config_list, grouping, settings) {
    mode <- settings$ruv_mode %||% "covariates"
    if (!omicGuiRuvDesignEnabled("proteomics") || is.null(settings$ruv_control_rule)) return(resolveDIARuvCovariatesParameters(config_list, grouping, mode))
    parameters <- resolveDIARuvCovariatesParameters(config_list, grouping, mode, ruv_control_rule = settings$ruv_control_rule,
        ruv_k_rule = settings$ruv_k_rule, ruv_k = settings$ruv_k, ruv_control_ids = settings$ruv_control_ids, ruv_k_seed = settings$ruv_k_seed)
    # KIT-314: the batch designs name the design and the design's batch column (the variant `workflowRequestOperation` selects).
    if (isTRUE(settings$ruv_design %in% RUV_BATCH_DESIGNS)) {
        parameters$ruv_design <- settings$ruv_design
        parameters$ruv_batch_column <- settings$ruv_batch_column
    }
    parameters
}

#' The RUV covariates' commit description (KIT-111 D3), shared by the in-process runner and the worker's completion.
#' Today's product commits today's fields. A declared-rule product (KIT-129) adds its rules to the configuration
#' (`ruv_control_rule`, `ruv_k_rule`, `ruv_k_estimate`, `ruv_not_applied_reason`, `ruv_controls_selected`) and to
#' the outcomes; a run without RUV commits the state `ruv_covariates` with `ruv_applied = FALSE` and mode `none`.
#' @param parameters The declaration's parameters (`resolveDIARuvCovariatesParameters`).
#' @param run The compute half's run.
#' @return `list(state_name, checkpoint, config, description)`, or NULL when the head already holds the state with
#'   this product.
#' @noRd
diaRuvCovariatesCommit <- function(manager, parameters, run) {
    saved <- run$value
    ruv_mode <- saved$ruv_mode %||% "covariates"
    correction <- identical(ruv_mode, "correction")
    # KIT-129 (audit F2): whether RUV was applied is the product's own statement. Today's product (the sweep) makes
    # none and always applies; a declared-rule product says, with its reason and its rules.
    declared <- !is.null(saved$ruv_control_rule)
    applied <- !identical(saved$ruv_applied, FALSE)
    state_name <- if (correction) "ruv_corrected" else "ruv_covariates"
    final <- readDIAStateMetadata(manager, saved$final %||% saved$covariates)$data
    final$products$ruv_covariates_science <- run$reference
    config <- list(ruv_mode = ruv_mode, ruv_k = saved$best_k, percentage_as_neg_ctrl = saved$percentage,
        control_count = saved$control_count, separation_score = saved$ruv_result$best_separation_score,
        composite_score = saved$ruv_result$best_composite_score, max_acceptable_k = saved$ruv_result$max_acceptable_k,
        replicate_structure = saved$replicate_structure, block_reason = saved$block_reason, replicate_blocks = saved$blocks,
        ruv_grouping_variable = parameters$ruv_grouping_variable, ruv_applied = applied,
        outcomes = list(k = saved$best_k, percentage_as_neg_ctrl = saved$percentage, control_count = saved$control_count,
            separation_score = saved$ruv_result$best_separation_score, composite_score = saved$ruv_result$best_composite_score,
            replicate_structure = saved$replicate_structure, block_reason = saved$block_reason, ruv_mode = ruv_mode))
    description <- if (correction) {
        sprintf("RUV-III correction applied to the quantified matrix and the DPC EList (k = %d; Y - W alpha); no W terms in the design", saved$best_k)
    } else {
        sprintf("RUV-III factors appended to the design as covariates (W1..W%d); the quantified matrix unchanged", saved$best_k)
    }
    if (declared) {
        # What this run used, from its product: the control rule, k and the rule that gave it, and the reason when
        # no RUV was applied.
        config <- c(config, saved[c("ruv_control_rule", "ruv_k_rule", "ruv_k_estimate", "ruv_not_applied_reason", "ruv_controls_selected")])
        config$outcomes <- c(config$outcomes, list(ruv_applied = applied, control_rule = saved$ruv_control_rule,
            k_rule = saved$ruv_k_rule, k_estimate = saved$ruv_k_estimate, not_applied_reason = saved$ruv_not_applied_reason,
            controls_selected = saved$ruv_controls_selected,
            # KIT-129 integration item 3: the count's seed, with the rule and the estimate.
            k_seed = saved$parameters$ruv_k_seed %||% parameters$ruv_k_seed),
            # KIT-129 fourth pass item 4: the factor-tied-to-groups check (statistic, threshold, outcome).
            saved$ruv_result$ruv_group_association[ruvGroupAssociationRecordFields])
        description <- if (applied) {
            sprintf("RUV-III factors appended to the design as covariates (W1..W%d; controls by the rule %s, %d proteins; k by the rule %s); the quantified matrix unchanged",
                saved$best_k, saved$ruv_control_rule, saved$control_count, saved$ruv_k_rule)
        } else {
            sprintf("RUV not applied (%s); the quantified matrix and the design unchanged", saved$ruv_not_applied_reason)
        }
    }
    previous <- if (identical(manager$current_state, state_name)) readDIAStateMetadata(manager) else NULL
    if (!is.null(previous) && identical(previous$data$products$ruv_covariates_science, run$reference)) return(NULL)
    list(state_name = state_name, checkpoint = final, config = config, description = description)
}

#' Says that a file of an earlier covariates run is still in the project (DRAFT wording).
#' @noRd
sayDiaRuvEarlierFileLeft <- function(file) {
    text <- sprintf(paste("The RUV-III covariates step is done. The file %s in %s is left from an earlier run and could not",
        "be removed. It does not belong to this analysis: close any program that has it open, then delete it."),
        basename(file), dirname(file))
    logger::log_warn(logger::skip_formatter(text))
    # without a window there is nobody to tell
    tryCatch(shiny::showNotification(text, type = "warning", duration = NULL), error = function(error) NULL)
    invisible(NULL)
}

#' The RUV covariates' publication half (KIT-111 D3), in the controller on both paths: the tab's state and the step's
#' files and display, on the accepted head.
#' @param run The compute half's run (`value`, `reference`); on the worker path the delivered product.
#' @inheritParams runDIAReferenceRuvCovariates
#' @return The accepted reference.
#' @noRd
publishDIAReferenceRuvCovariates <- function(manager, settings, run, workflow, norm_data, paths, ruv_qc) {
    saved <- run$value
    product <- run$reference
    norm_data$ruv_optimization_result <- saved$ruv_result
    workflow$ruv_optimization_result <- saved$ruv_result
    norm_data$ruv_optimization_table <- saveDIADisplayTable(manager, saved$ruv_result$optimization_results)
    # KIT-129 fourth pass item 3: what a declared rule's run did, for the RUV design section (nothing with the gate off).
    omicNormSetRuvDesignResult(norm_data, diaRuvDesignResult(saved, settings$ruv_design), "proteomics")
    norm_data$best_k <- saved$best_k
    norm_data$control_genes_index <- saved$controls
    accepted <- getDIAStateReference(manager)
    norm_data$ruv_normalized_obj <- accepted
    norm_data$correlation_filtered_obj <- accepted
    workflow$ruv_normalised_for_da_analysis_obj <- accepted
    # KIT-052: drawn in a short folder and copied into the action staging folder, as the normalisation.
    display <- publishDIAActionOutputs(manager, accepted, "ruv-covariates", paths[c("source_dir", "protein_qc_dir")],
        function(staging) withWorkflowShortStaging(staging, function(staged) {
            norm_data$publication_paths <- staged
            on.exit({ norm_data$publication_paths <- NULL }, add = TRUE)
            writeDIADesignTable(manager, readDIAStateMetadata(manager, saved$covariates)$data$components$design_matrix,
                file.path(staged$protein_qc_dir, "ruv_covariates_design.tsv"), vroom::vroom_write)
            adjusted_spec <- readDIAStateMetadata(manager, saved$adjusted)$data
            writeDIADesignTable(manager, adjusted_spec$components$protein_quant_table,
                file.path(staged$protein_qc_dir, "ruv_adjusted_protein_matrix.tsv"), vroom::vroom_write)
            # KIT-129 fourth pass item 3: a declared rule's run has no sweep table unless the sweep gave k.
            if (is.data.frame(saved$ruv_result$optimization_results)) {
                vroom::vroom_write(saved$ruv_result$optimization_results, file.path(staged$protein_qc_dir, "ruv_covariates_optimization.tsv"))
            }
            saveRDS(saved$ruv_result[setdiff(names(saved$ruv_result), "best_cancor_plot")],
                file.path(staged$source_dir, "ruv_covariates_optimization_results.RDS"))
            # KIT-259 second correction (VAL-287; AUDIT-KIT-259-impl I04): guarded as the normalisation's cancor figure.
            if (!is.null(saved$ruv_result$best_cancor_plot)) drawProtNormQcFigure(staged$protein_qc_dir,
                "ruv_covariates_cancor.png", 8, 6, function() ggplot2::ggsave(
                file.path(staged$protein_qc_dir, "ruv_covariates_cancor.png"),
                saved$ruv_result$best_cancor_plot, width = 8, height = 6, dpi = 150))
            # KIT-327: the figure of the RUV factors against the design, beside it
            drawDiaRuvFactorsDesignFigure(staged$protein_qc_dir, function() diaLimpaRuvFactorsDesignValue(manager, saved),
                omicNormRuvRunTable("proteomics", "DIA_LIMPA")$texts)
            ruv_qc(saved$adjusted)
            list(completed = TRUE, qc_paths = norm_data$qc_plot_paths, staged_qc_dir = staged$protein_qc_dir)
        }, "the RUV covariates' files could not be copied into the project's staging folder"), identity = list(product = product$entity_id, color = settings$color_variable,
            shape = settings$shape_variable, output_schema = 1L))
    # GUI audit A111-08 (F111-05): the tab's QC images are the published files, not the staging copy, as after the
    # normalisation. A display saved before this fix names no staging directory and is left as it was.
    if (!is.null(display$staged_qc_dir) && length(display$qc_paths)) {
        norm_data$qc_plot_paths <- lapply(display$qc_paths, function(group) lapply(group, function(path) {
            if (is.character(path)) sub(display$staged_qc_dir, paths$protein_qc_dir, path, fixed = TRUE) else path
        }))
    }
    # A run without a search table leaves none behind: an earlier run's would be kept in the project and in the session
    # as this one's. Only after this run's files are published, so a failed run removes nothing.
    # A file that cannot be removed (open in another program) does not undo the step, which is committed and published:
    # the user is told which file is not this run's. A session takes no search table from a run that made none.
    if (!is.data.frame(saved$ruv_result$optimization_results)) {
        left <- file.path(paths$protein_qc_dir, "ruv_covariates_optimization.tsv")
        tryCatch(removeWorkflowOwnFiles(left, "%s"), workflow_figure_unwritten = function(e) sayDiaRuvEarlierFileLeft(left))
    }
    norm_data$ruv_covariates_complete <- TRUE
    accepted
}

#' KIT-273 (VAL-317 (2), VAL-332): what the differential analysis used, delivered with the results package on DIA with
#' limpa. Decided by the store's DA record (`manifest$model`: its model, `ruv_mode` and `w_terms`), and only when that
#' analysis is current (`workflowDaResultStatus`); the tables are read from the record's source state, so a file left in the
#' protein QC folder by an earlier run is never delivered. RUV-III correction: the source's protein table (the corrected
#' matrix the model fitted) as `Publication_tables/ruv_corrected_results.tsv`. RUV-III factors as covariates: the source's
#' whole design (study columns and W1..Wk) as `Study_report/design_matrix_with_ruv_factors.tab`. No analysis, a stale
#' analysis, a skipped RUV step or a design that applied no RUV: nothing. The names are drafts for the wording pass.
#' @param manager The reference-state owner (Copy reads it from the active scope).
#' @param directory The results summary folder; its `Publication_tables` and `Study_report` folders exist.
#' @return NULL when nothing is delivered; else `list(name, display_name, console)` and, when the table could not be
#'   decided or written, the failure's text as `error` (nothing escapes: Copy records it as a failed copy).
#' @noRd
writeDIARuvDeliveryTables <- function(manager, directory) {
    entry <- list(name = "ruv_delivery", display_name = "RUV-III delivery table")
    tryCatch(withDIAStateScope(manager, function() {
        if (!identical(workflowDaResultStatus(manager), "current")) return(NULL)
        context <- manager$.context
        manifest <- resolveWorkflowStateValue(context, context$snapshot$da_results)
        model <- manifest$model
        if (!identical(model$model, "dpcDE")) return(NULL)
        if (identical(model$ruv_mode, "correction")) {
            entry <<- list(name = "Publication_tables/ruv_corrected_results.tsv", display_name = "RUV-III Corrected Results TSV",
                field = "protein_quant_table", console = paste0("COPY: DIA with limpa, RUV-III correction: the corrected matrix ",
                "the analysis used is delivered as Publication_tables/ruv_corrected_results.tsv"))
        } else if (length(model$w_terms) > 0L) {
            entry <<- list(name = "Study_report/design_matrix_with_ruv_factors.tab", display_name = "Design Matrix with RUV-III Factors",
                field = "design_matrix", console = paste0("COPY: DIA with limpa, RUV-III factors as covariates: the design with ",
                "the factors the analysis used is delivered as Study_report/design_matrix_with_ruv_factors.tab"))
        } else {
            return(NULL)
        }
        components <- readDIAStateMetadata(manager, manifest$source)$data$components
        writeDIADesignTable(manager, components[[entry$field]], file.path(directory, entry$name), vroom::vroom_write)
        entry
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The RUV-III delivery table could not be written:", conditionMessage(error))))
        c(entry, list(error = conditionMessage(error)))
    })
}

#' Apply, skip or reapply Pearson filtering from the original saved population.
#' @param workflow,norm_data,paths Existing module owners and publication paths.
#' @param threshold,skipped User filtering decision.
#' @param omic_type,experiment_label Existing output labels.
#' @param grouping,aesthetics Current scientific grouping and render selections.
#' @return Final reference, after required output completion; the module edge completes the GUI state.
#' @noRd
runDIAReferenceCorrelation <- function(workflow, norm_data, paths, threshold,
    skipped, omic_type, experiment_label, grouping, aesthetics) {
    manager <- workflow$state_manager
    withDIAStateScope(manager, function() {
        assertDIAExportReady(manager, allow_action = "correlation")
        source <- diaCorrelationSource(manager, norm_data)
        # KIT-257 (VAL-250): the earlier results table (either name) goes before anything is committed; a threshold that
        # would leave no sample is refused first, and then nothing is removed.
        removed <- NULL
        remove <- function() if (is.null(removed)) removed <<- removeProtNormOwnFiles(paths, "correlation")
        tryCatch({
            original <- readDIAStateMetadata(manager, source)$data
            run <- if (skipped) {
                remove()
                list(final = source)
            } else computeDIAReferenceCorrelation(manager, source, grouping(), threshold, before_selection = remove,
                ask = shiny::isolate(norm_data$correlation_ask))
            commit <- diaCorrelationCommit(manager, run$final, threshold, skipped)
            if (!is.null(commit)) {
                # KIT-248 (VAL-238): the Skip records itself, only when it commits (a second Skip commits nothing and leaves
                # nothing pending); a stale pending Apply is dropped so it is not chained into the Skip's entry.
                if (skipped) {
                    clearDIAStepProvenance(manager)
                    setDIAStepProvenance(manager, "pearson-skip", "whole", character(), fixed = list(skipped = TRUE))
                }
                commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
            }
            publishDIAReferenceCorrelation(manager, run, workflow, norm_data, paths, threshold, skipped, omic_type,
                experiment_label, aesthetics)
        }, error = function(e) {
            # A failure of the pairs themselves still removes the earlier table, as before.
            if (!omicsCorrelationRefused(e)) remove()
            stop(protNormTagRemovedFiles(e, removed))
        })
    })
}

#' The correlation filter's source, as the tab sends it in process and to the worker (GUI audit P-35): the normalisation's
#' final. On the DIA_LIMPA route that is the pass-through's recorded input (`normalization_input_reference`), not the
#' tab's `ruv_normalized_obj`, which the RUV covariates' publication points at the committed RUV state: a correlation
#' re-apply after the covariates then starts where the first correlation did, never from a state that already holds the
#' correction or the W terms. On a first click the two are the same reference. Every other route reads
#' `ruv_normalized_obj`, as before. KIT-182 (VAL-91 D2, VAL-99 (4)): refused when the Quality Control tab's table has
#' changed since normalisation (`assertDIACorrelationHeadCurrent`).
#' @param manager,norm_data Session owner and the tab's state.
#' @return The source reference.
#' @noRd
diaCorrelationSource <- function(manager, norm_data) {
    source <- if (identical(manager$workflow_type, "DIA_LIMPA"))
        norm_data$normalization_input_reference %||% norm_data$ruv_normalized_obj else norm_data$ruv_normalized_obj
    if (!isSavedWorkflowReference(source)) {
        rlang::abort(omicNormNotNormalisedText(omicGuiConfig("proteomics")$norm$panels$actions$run_label))
    }
    if (usesDIAReferenceStates(manager)) assertDIACorrelationHeadCurrent(manager, source)
    source
}

#' The correlation filter's refusal after a Quality Control change (KIT-182, VAL-91 D2; the ticket's 7.5), for Apply and
#' Skip on both paths. DIA, LFQ, TMT: allowed at the tab's own states, at `normalized` or `ruv_corrected` only when the
#' head's table is the source's (VAL-99 (4): a Revert between two normalisations leaves an earlier run's state current
#' while the tab holds the later run's result); refused at any other protein or peptide head (a step applied or
#' reverted since normalisation). DIA_LIMPA (its normalisation commits no state): allowed at its tab states
#' (`ruv_covariates`, `ruv_corrected`, `correlation_filtered`) or when the head is the table the pass-through designated;
#' refused at any other protein or peptide head. A result-class head or an unreadable record: allowed, as today.
#' @param manager Reference-backed session owner.
#' @param source The correlation's source (`diaCorrelationSource`).
#' @return TRUE invisibly, or an error of class `prot_norm_correlation_input_stale`.
#' @noRd
assertDIACorrelationHeadCurrent <- function(manager, source) {
    # True after a Quality Control change and after a normalisation that did not finish (DRAFT wording).
    refuse <- function() rlang::abort(paste0("the table in use is not the result of the last completed normalisation (a ",
        "Quality Control step was applied or reverted since, or a run did not finish), so the correlation filter would use ",
        "a table that does not match it. Press \"Run Normalisation & RUV\" again, then apply or skip the correlation filter."),
        class = "prot_norm_correlation_input_stale")
    limpa <- identical(manager$workflow_type, "DIA_LIMPA")
    head <- getDIAStateReference(manager)
    if (!limpa && manager$current_state %in% c("normalized", "ruv_corrected")) {
        head_spec <- readDIALineageRecord(manager, head)
        source_spec <- readDIALineageRecord(manager, source)
        if (!is.null(head_spec) && !is.null(source_spec) && !identical(head_spec$components, source_spec$components)) refuse()
        return(invisible(TRUE))
    }
    own <- if (limpa) c("ruv_covariates", "ruv_corrected", "correlation_filtered") else "correlation_filtered"
    if (manager$current_state %in% own) return(invisible(TRUE))
    if (limpa && identical(head$entity_id, source$entity_id)) return(invisible(TRUE))
    spec <- readDIALineageRecord(manager, head)
    if (is.null(spec) || !isTRUE(spec$class %in% c("ProteinQuantitativeData", "PeptideQuantitativeData")))
        return(invisible(TRUE))
    refuse()
}

#' The within-group Pearson pairs' parameters (KIT-111 D3): the grouping and the pool-sample pattern the tab removes.
#' @noRd
diaPearsonPairsParameters <- function(grouping) list(group = grouping, tech_rep_remove_regex = "pool")

#' The correlation filter's compute half (KIT-111 D3): the pairs, then the selection on them at the threshold, each
#' reused on a hit. Worker-safe; the worker runs the two as two actions (`computeWorkflowDiaPearsonPairsAction`,
#' `computeWorkflowDiaPearsonSelectionAction`).
#' @return `list(pairs, final)`: the pairs product and the selection's checkpoint.
#' @noRd
computeDIAReferenceCorrelation <- function(manager, source, grouping, threshold, before_selection = function() NULL,
    ask = NULL) {
    # What an Apply that failed left pending is not part of this one, or the record lists its sample pairs again.
    clearDIAStepProvenance(manager)
    pairs <- runSavedOperation(manager, diaPearsonPairsOperation(), source, diaPearsonPairsParameters(grouping))
    diaCorrelationAssertSamples(manager, source, pairs$value, threshold, ask)
    before_selection()
    selection <- runSavedOperation(manager, diaPearsonSelectionOperation(), source,
        list(pairs = pairs$reference$entity_id, threshold = threshold, correlations = pairs$value),
        dependencies = list(pairs$reference))
    list(pairs = pairs$reference, final = selection$value)
}

#' Refuse a threshold that would leave no sample, before anything is removed or committed: a sample stays when a pair
#' of it reaches the threshold, or when it is in no pair (`filterSamplesByProteinCorrelationThresholdHelper`).
#' @param pairs The sample pairs' correlations.
#' @noRd
diaCorrelationAssertSamples <- function(manager, source, pairs, threshold, ask = NULL) {
    data <- readDIAStateMetadata(manager, source)$data
    samples <- setdiff(as.character(unlist(data$dimensions$columns)), data$slots$protein_id_column)
    columns <- paste0(data$slots$sample_id %||% "Run", c(".x", ".y"))
    if (!length(samples) || !all(c(columns, "pearson_correlation") %in% names(pairs))) return(invisible(NULL))
    passing <- !is.na(pairs$pearson_correlation) & pairs$pearson_correlation >= threshold
    of <- function(rows) as.character(unlist(lapply(columns, function(column) pairs[[column]][rows]), use.names = FALSE))
    kept <- union(of(passing), setdiff(samples, of(TRUE)))
    if (!length(intersect(samples, kept))) omicsCorrelationRefuseEmpty(length(samples), pairs$pearson_correlation, threshold)
    if (is.null(ask)) return(invisible(NULL))
    design <- readDIAExecutionComponents(manager, source, fields = "design_matrix")@design_matrix
    ask(omicsCorrelationRemoval(design, data$slots$sample_id %||% "Run", data$slots$group_id %||% "group",
        setdiff(samples, kept)), threshold)
    invisible(NULL)
}

#' The correlation filter's commit description (KIT-111 D3), shared by the in-process runner and the worker's completion.
#' @param final The selection's checkpoint (the source when skipped).
#' @param threshold,skipped The user's filtering decision.
#' @return `list(state_name, checkpoint, config, description)`, or NULL when the head is `correlation_filtered` with
#'   the same components and config.
#' @noRd
diaCorrelationCommit <- function(manager, final, threshold, skipped) {
    spec <- readDIAStateMetadata(manager, final)$data
    config <- if (skipped) list(min_pearson_correlation_threshold = 0, skipped = TRUE) else
        list(min_pearson_correlation_threshold = threshold)
    previous <- if (manager$current_state == "correlation_filtered") readDIAStateMetadata(manager) else NULL
    if (!is.null(previous) && identical(previous$data$components, spec$components) &&
        identical(previous$config, config)) return(NULL)
    list(state_name = "correlation_filtered", checkpoint = spec, config = config,
        description = if (skipped) "Skipped final sample correlation filter" else "Applied final sample correlation filter (chunk 28)")
}

#' The correlation filter's publication half (KIT-111 D3), in the controller on both paths: the tab's state and the
#' step's files and display, on the accepted head.
#' @param run `list(pairs, final)` (`computeDIAReferenceCorrelation`; `final` alone when skipped).
#' @inheritParams runDIAReferenceCorrelation
#' @return The selection's checkpoint (the source when skipped).
#' @noRd
publishDIAReferenceCorrelation <- function(manager, run, workflow, norm_data, paths, threshold, skipped, omic_type,
    experiment_label, aesthetics) {
    final <- run$final
    if (!skipped) norm_data$correlation_vector <- run$pairs
    norm_data$correlation_filtered_obj <- final
    # GUI audit P-35: a new correlation result is the RUV covariates' new input.
    if (!is.null(norm_data$ruv_covariates_input_reference)) norm_data$ruv_covariates_input_reference <- NULL
    norm_data$correlation_threshold <- if (skipped) 0 else threshold
    spec <- readDIAStateMetadata(manager, final)$data
    accepted <- getDIAStateReference(manager)
    # KIT-052 (KIT-285): drawn in a short folder and copied into the action staging folder (`withWorkflowShortStaging`), as the
    # normalisation, the RUV covariates and the DA are; drawn in the staging folder itself, the filter's figures and its table were
    # lost from 260 characters on Windows and the publication stayed pending (the enrichment lane's second session, run 46601191430).
    display <- publishDIAActionOutputs(manager, accepted, "correlation",
        paths[c("protein_qc_dir", "time_dir")], function(staging) withWorkflowShortStaging(staging, function(staged) {
            summary <- withDIAProteinProgressIds(manager, final, readDIAProteinProgress(manager, final),
                step = "correlation_filtered") # KIT-329
            directories <- stats::setNames(list(list(time_dir = staged$time_dir,
                publication_graphs_dir = paths$publication_graphs_dir)),
                paste(omic_type, experiment_label, sep = "_"))
            # KIT-041: the DIA_LIMPA route labels the correlation step as the limpa script does.
            step_label <- if (identical(manager$workflow_type, "DIA_LIMPA")) "12_samplecorr_filtered" else "12_correlation_filtered"
            filtering_plot <- updateProteinFiltering(summary, step_label,
                omic_type, experiment_label, overwrite = TRUE, return_grid = TRUE, project_dirs = directories)
            plot <- resolveDIAReferenceQcPlot(final, aesthetics(), "pca", buildProtNormQcPlotProduct,
                plotPca, plotRle, buildProtNormDensityPlot, buildProtNormCorrelationPlot)
            qc_plot <- stripProtNormQcPlotOwners(plot + ggplot2::labs(title = if (skipped)
                "Final Data (Correlation Filter Skipped)" else "Final Correlation-Filtered Data"))
            names <- resolveProtNormCorrelationTableNames(manager, norm_data$ruv_optimization_result,
                workflow$ruv_optimization_result)
            writeDIADesignTable(manager, spec$components$protein_quant_table,
                file.path(staged$protein_qc_dir, names$tsvFilename), readr::write_tsv)
            list(filtering_plot = filtering_plot, qc_plot = qc_plot)
        }, "the correlation filter's files could not be copied into the project's staging folder"), identity = list(result = final$entity_id, skipped = skipped, threshold = threshold,
            aesthetics = aesthetics(), output_schema = 2L))
    norm_data$final_filtering_plot <- display$filtering_plot
    norm_data$final_qc_plot <- display$qc_plot
    final
}

# ---------------------------------------------------------------------------------------------------------------
# KIT-111 D3: the normalisation tab's declarations on the managed worker's `omics` role. Each handler runs its compute
# half on the request's state and returns references and the commit description only; the controller's completion
# (`completeWorkflowOmicsAction`) commits, and the tab's delivery runs the publication half. A hit is rooted with the
# saved references the run names, never with the product's value (F111-01).
# ---------------------------------------------------------------------------------------------------------------

#' The worker's value for a state-producing DIA action: the committed record (the head's when the commit description is
#' NULL), the product and the commit description without its checkpoint.
#' @noRd
diaWorkerCommitValue <- function(manager, run, commit) {
    list(checkpoint = if (is.null(commit)) readWorkflowStateMetadata(manager)$data else commit$checkpoint,
        reference = run$reference, commit = if (!is.null(commit)) commit[c("state_name", "config", "description")])
}

#' The normalisation on the worker (`normalization-ruv`).
#' @noRd
computeWorkflowDiaNormalizationAction <- function(manager, request, variant) {
    source <- request$input_references$state
    run <- computeDIAReferenceNormalization(manager, source, request$parameters)
    if (identical(run$status, "hit")) rootDIAProduct(manager, run$reference, list(source, run$value$normalized, run$value$final))
    diaWorkerCommitValue(manager, run, diaNormalizationCommit(manager, request$parameters, run))
}

#' The within-group Pearson pairs on the worker (`pearson-pairs`, a product): the source's record is returned.
#' @noRd
computeWorkflowDiaPearsonPairsAction <- function(manager, request, variant) {
    source <- request$input_references$state
    run <- runSavedOperation(manager, diaPearsonPairsOperation(), source, request$parameters)
    if (identical(run$status, "hit")) rootDIAProduct(manager, run$reference, list(source))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = run$reference)
}

#' The sample selection on the worker (`pearson-selection`): the correlations come from the pairs product its `pairs`
#' parameter names in the session; the request carries no vector.
#' @noRd
computeWorkflowDiaPearsonSelectionAction <- function(manager, request, variant) {
    source <- request$input_references$state
    pairs <- manager$.context$snapshot$products[[request$parameters$pairs]]
    if (is.null(pairs)) cli::cli_abort("the Pearson pairs product is not in the session", class = "workflow_operation_parameters")
    parameters <- c(request$parameters, list(correlations = hydrateSavedWorkflowEntity(manager$.context$store, pairs)$value))
    run <- runSavedOperation(manager, diaPearsonSelectionOperation(), source, parameters, dependencies = list(pairs))
    if (identical(run$status, "hit")) rootDIAProduct(manager, run$reference, list(source, pairs, run$value))
    diaWorkerCommitValue(manager, run, diaCorrelationCommit(manager, run$value, request$parameters$threshold, FALSE))
}

#' The RUV covariates on the worker (`protein_ruv_covariates`, DIA_LIMPA).
#' @noRd
computeWorkflowDiaRuvCovariatesAction <- function(manager, request, variant) {
    source <- request$input_references$state
    run <- computeDIAReferenceRuvCovariates(manager, source, request$parameters)
    if (identical(run$status, "hit"))
        rootDIAProduct(manager, run$reference, c(list(source), run$value[c("covariates", "adjusted", "final")]))
    diaWorkerCommitValue(manager, run, diaRuvCovariatesCommit(manager, request$parameters, run))
}

# ---------------------------------------------------------------------------------------------------------------
# KIT-122 (audit E1, F3): the normalisation tab's QC figures as a worker product, as the lipid and metab tabs' are
# (`lipid_qc_figures`, `lipid_final_pca`). The action commits nothing. It saves, for the request's named state, what the
# tab's generators and publication halves would otherwise compute in the application: the QC plot products
# (`resolveDIAReferenceQcPlot`, which hydrates the state on a miss) and, for the stage figures, their rendered images
# (`saveProtNormQcPlotArtifact`). The controller's completion roots them. The tab's code is unchanged: run after the
# delivery, it finds the product saved (no state is hydrated, nothing is computed) and writes the saved image's bytes
# (nothing is drawn). With no runner, or if a figure is not found saved, it computes as before.
# ---------------------------------------------------------------------------------------------------------------

#' The stage figures' kinds, in the generators' order, with the width and height in inches each is saved at
#' (`generateProtNorm*QcArtifacts`, mod_prot_norm_qc_generation_helpers.R).
#' @noRd
diaQcStageFigureSizes <- list(pca = c(8, 6), rle = c(10, 6), density = c(8, 6), correlation = c(10, 8))

#' The QC figures action's parameters: the aesthetics the tab draws with, and which figures.
#' @param aesthetics `list(color_var, shape_var)`.
#' @param figures `stage` (the four figures of a stage, with their images), `final_pca` (the correlation tab's PCA,
#'   which the tab draws from the saved product; no image), `composite` (the normalisation's composite QC figure, its
#'   three files; `saveWorkflowDiaCompositeFigure`) or `limpa_composite` (the DIA with limpa route's combined figure,
#'   built from the project's stage images; `saveWorkflowDiaLimpaCompositeFigure`).
#' @param composite For `composite`: `list(product, ruv_mode)`, the entity id of the normalisation run's product
#'   and the run's RUV mode. For `limpa_composite`: `list(ruv_mode, norm_method)`, the layout (`skip`, `covariates` or
#'   `correction`) and the recorded between-sample method.
#' @return The parameters.
#' @noRd
diaQcFiguresParameters <- function(aesthetics, figures = "stage", composite = NULL) {
    c(list(color_variable = aesthetics$color_var, shape_variable = aesthetics$shape_var, figures = figures), composite)
}

#' Index, in the controller's store handle, the products the head roots, when a QC figures action is delivered. The
#' worker saved them under its own handle and the completion rooted them in the head, but an identity lookup
#' (`resolveSavedWorkflowEntity`) reads the handle's own index, which is otherwise rebuilt from the head's roots only when
#' a store is reopened (`newDIAStateAdapter`). Without this the tab would not find the worker's products, would compute
#' and save them again, and the two saves of one identity would be refused as ambiguous by the next reader.
#' @param manager The session owner.
#' @return NULL, invisibly.
#' @noRd
indexWorkflowHeadProducts <- function(manager) {
    store <- manager$.context$store
    for (reference in manager$.context$snapshot$products) registerSavedWorkflowMetadata(store, reference)
    invisible(NULL)
}

#' The normalisation tab's QC figures on the worker (`normalization-qc-figures`): the products and images of the
#' request's state under the request's aesthetics; for `composite`, the composite QC figure of the normalisation run
#' whose final state the request names.
#' @noRd
computeWorkflowDiaQcFiguresAction <- function(manager, request, variant) {
    source <- request$input_references$state
    parameters <- request$parameters
    if (!isTRUE(parameters$figures %in% c("stage", "final_pca", "composite", "limpa_composite")))
        cli::cli_abort("the QC figures must be stage, final_pca, composite or limpa_composite", class = "workflow_operation_parameters")
    aesthetics <- list(color_var = parameters$color_variable, shape_var = parameters$shape_variable)
    plot <- function(kind) resolveDIAReferenceQcPlot(source, aesthetics, kind, buildProtNormQcPlotProduct,
        plotPca, plotRle, buildProtNormDensityPlot, buildProtNormCorrelationPlot)
    if (identical(parameters$figures, "final_pca")) {
        plot("pca")
    } else if (identical(parameters$figures, "composite")) {
        saveWorkflowDiaCompositeFigure(manager, request, aesthetics)
    } else if (identical(parameters$figures, "limpa_composite")) {
        saveWorkflowDiaLimpaCompositeFigure(manager, request)
    } else {
        # KIT-131: in a worker, not under its request-owned temporary folder (on Windows past 259 characters).
        directory <- tempfile("dia-qc-figures-", tmpdir = workflowShortScratchRoot())
        dir.create(directory)
        on.exit(unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
        # KIT-259 (B2): a figure that cannot be drawn is skipped and logged; the publication then draws it, or replaces
        # it by its placeholder.
        for (kind in names(diaQcStageFigureSizes)) {
            size <- diaQcStageFigureSizes[[kind]]
            drawProtNormQcFigure(directory, paste0(kind, ".png"), size[[1L]], size[[2L]], function()
                saveProtNormQcPlotArtifact(directory, paste0(kind, ".png"), plot(kind), width = size[[1L]], height = size[[2L]]),
                placeholder = FALSE, signal = FALSE)
        }
    }
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source)
}

#' KIT-316: what the after stage reads of a proteomics state a RUV step committed, or NULL when the state declares no
#' RUV design (the skip of earlier versions): the values are then the state's own. A new design without factors (`none`,
#' a rule that found no factor, the batch alone in the model) is a run without factors.
#'
#' DIA, label-free and TMT (`normalization-ruv`, product `normalization_science`): the matrix that entered RUV is the
#' product's `normalized` checkpoint; a run with the factors in the model left `args$ruvCovariates`, the factors as the
#' design's `W1..Wk` and the tested matrix `args$ruv_uncorrected_quant` (a new design without factors tests the state's
#' own table); a run without them tested corrected values (a legacy option). DIA with limpa (`protein_ruv_covariates`,
#' product `ruv_covariates_science`): the matrix that entered is the state `correlation_filtered`; the mode `covariates`
#' left `W` in the product and tests the EList's values; the mode `correction` tested corrected values. With supplied
#' controls the kernel is the run's own, on the entered object without the held-out rows. On either route a declaration
#' that names `ruv_batch_column` tests with the batch in the model (KIT-314).
#' @param manager Session owner.
#' @param source The state's reference.
#' @return The `inputs` of `buildRuvDiagnosticsProduct` with `estimate` and `run`, or NULL.
#' @noRd
diaRuvDiagnosticsRunInputs <- function(manager, source) {
    record <- readWorkflowStateMetadata(manager, source)$data
    limpa <- !is.null(record$products$ruv_covariates_science)
    product <- record$products$ruv_covariates_science %||% record$products$normalization_science
    if (!isSavedWorkflowReference(product)) return(NULL)
    value <- hydrateSavedWorkflowEntity(manager$.context$store, product)$value
    object <- readWorkflowExecutionComponents(manager, source)
    declared <- if (limpa) value$parameters else object@args$ruvCovariates
    legacy <- if (limpa) identical(value$ruv_mode, "correction") else {
        is.null(declared) && !identical(value$parameters$ruv_mode, "skip") && !identical(value$ruv_result$ruv_applied, FALSE)
    }
    if (!limpa && is.null(declared) && !legacy) return(NULL)
    entered_reference <- if (limpa) getWorkflowStateReference(manager, "correlation_filtered") else value$normalized
    if (!isSavedWorkflowReference(entered_reference)) cli::cli_abort("the RUV diagnostics find no state before the RUV step", class = "workflow_execution_invalid")
    entered <- readWorkflowExecutionComponents(manager, entered_reference)
    inputs <- ruvDiagnosticsObjectInputs(entered)
    assay <- inputs$assays$proteins
    assay$estimate <- value$ruv_result$k_estimate
    runs <- colnames(assay$values)
    final_design <- as.data.frame(object@design_matrix)
    final_runs <- as.character(final_design[[object@sample_id]])
    # KIT-327: the ids of the run's setting, for D6's limit. A limpa product that names no control rule, in either mode,
    # is the approach of earlier versions (`diaRuvDesignResult`); its design id is the record's
    # (`workflowRecordRuvDesignOutcomes`).
    setting <- if (limpa) {
        list(omic = "dia_limpa", ruv_k_rule = value$ruv_k_rule, earlier_approach = is.null(value$ruv_control_rule),
            ruv_design = value$parameters$ruv_design %||% switch(value$ruv_control_rule %||% "", supplied_list = "supplied_controls",
                first_pass_drop_top_25 = , first_pass_least_changed = "first_pass_nulls",
                all_features = if (identical(value$replicate_structure, "technical_replicates")) "technical_replicates" else
                    "groups_all_features", NULL))
    } else {
        list(omic = "proteomics", ruv_design = declared$ruv_design, ruv_k_rule = value$ruv_result$ruv_k_rule, earlier_approach = FALSE)
    }
    if (legacy) {
        assay$run <- list(legacy = TRUE)
        # KIT-327 (F-04): DIA with limpa in correction mode keeps its factors in the product; D6 reads them, and D7
        # and D8 stay as they are (the test reads corrected values). The step records no check on this path.
        kept <- if (limpa && is.matrix(value$W) && ncol(value$W) > 0L) value$W
        if (!is.null(kept) && is.null(rownames(kept)) && nrow(kept) == length(final_runs)) rownames(kept) <- final_runs
        if (!is.null(kept) && all(runs %in% rownames(kept))) {
            assay$run <- list(legacy = TRUE, terms = kept[runs, , drop = FALSE], setting = setting)
        }
        inputs$assays$proteins <- assay
        return(inputs)
    }
    W <- if (limpa) value$W else {
        columns <- grep("^W[0-9]+$", names(final_design), value = TRUE)
        if (length(columns)) as.matrix(final_design[, columns, drop = FALSE])
    }
    # the design's columns are in the design's sample order; a product's W without sample names is too
    if (is.matrix(W) && (!limpa || is.null(rownames(W)))) rownames(W) <- final_runs
    tested <- if (limpa) {
        object@args$limpa_dpc_quant_results$quantified_elist$E
    } else if (protRuvNoFactorsDeclared(object)) {
        # a new design without factors (`none`, a count of 0, the batch alone in the model) stores no second matrix: the
        # test reads the state's own table (`resolveProtRuvModelInput`)
        ruvDiagnosticsObjectInputs(object)$assays$proteins$values
    } else {
        object@args$ruv_uncorrected_quant
    }
    rule <- if (limpa) declared$ruv_control_rule else declared$ruv_design
    supplied <- isTRUE(rule %in% c("supplied_list", "supplied_controls"))
    k <- as.integer((if (limpa) value$best_k else declared$k) %||% 0L)
    grouping <- declared$ruv_grouping_variable %||% object@group_id
    ids <- as.character(entered@protein_quant_table[[entered@protein_id_column]])
    kernel <- function(control_ids, excluded_ids) {
        kept <- !ids %in% excluded_ids
        subset <- entered
        subset@protein_quant_table <- entered@protein_quant_table[kept, , drop = FALSE]
        # a row subset of a data frame keeps its row names, and `computeRuvCovariates` moves the id column to the row
        # names of a table that has none (as `computeProtRuvModelFactors` resets them for the same call)
        rownames(subset@protein_quant_table) <- NULL
        tryCatch({
            estimated <- if (limpa) {
                # The factor estimate of the limpa step for a supplied list and a given k (`computeRuvCovariates`, as
                # `computeDiaRuvCovariatesByRule` calls it), without that function's count estimate beside a user's k:
                # D8 is two factor estimates and repeats no shuffle (ticket 3.7).
                list(status = "ok", W = computeRuvCovariates(subset, k, ids[kept] %in% control_ids, grouping)$W)
            } else {
                computeProtRuvModelFactors(subset, ruv_k = k, ruv_k_rule = "user", controls = ids[kept] %in% control_ids,
                    ruv_grouping_variable = grouping, ruv_design = "supplied_controls")
            }
            if (!identical(estimated$status, "ok") || !is.matrix(estimated$W)) {
                list(status = "refused", reason = estimated$reason %||% "no factor was estimated", W = NULL)
            } else {
                list(status = "ok", reason = NA_character_, W = estimated$W)
            }
        }, error = function(e) list(status = "refused", reason = conditionMessage(e), W = NULL))
    }
    assay$run <- list(legacy = FALSE, terms = if (is.matrix(W) && ncol(W) > 0L) W[runs, , drop = FALSE],
        test_values = as.matrix(tested)[, runs, drop = FALSE],
        all_features = isTRUE(rule %in% c("all_features", "groups_all_features", "technical_replicates")),
        estimate = assay$estimate, supplied = supplied, k = k, ruv_values = assay$values, kernel = kernel,
        # D6: the per-factor values the step saved for UVR-070, and whether it ran KIT-313's joint check
        # VAL-1257: the recorded values include pooled samples' rows, so with marks they are computed again
        association_factors = if (!length(omicsExcludedRuns(final_design, object@sample_id)))
            unlist(value$ruv_result[["ruv_group_association"]][["ruv_group_association_factors"]]),
        first_pass_check = !is.null(value$ruv_result[["ruv_first_pass"]]),
        # KIT-314's batch designs: the test carries the declared batch as a model term, which D7 describes
        batch_in_model = !is.null(object@args$ruvCovariates$ruv_batch_column),
        # KIT-327: the whole recorded check (none on limpa's sweep path) and the setting's ids, for D6's limit
        association = value$ruv_result[["ruv_group_association"]], setting = setting)
    inputs$assays$proteins <- assay
    inputs
}

#' KIT-316: the state the RUV step of the proteomics route committed, from the head's history: on DIA with limpa the
#' RUV step is `protein_ruv_covariates` (the normalisation before it holds no RUV), on DIA, label-free and TMT it is
#' `normalization-ruv`. NULL before any.
#' @noRd
diaRuvDiagnosticsRunState <- function(manager) {
    snapshot <- manager$.context$snapshot
    operation <- if (identical(manager$workflow_type, "DIA_LIMPA")) "protein_ruv_covariates" else "normalization-ruv"
    state <- Find(function(state) identical(snapshot$step_provenance[[state]]$operation, operation),
        rev(as.character(unlist(snapshot$state_history))))
    if (!is.null(state)) snapshot$states[[state]]
}

#' KIT-316: the diagnostics action of the proteomics routes (`ruvDiagnosticsActionDisplay`; the frame omics' is
#' `computeWorkflowOmicsRuvDiagnosticsAction`). Stage `before` reads the request's state; stage `after` the latest state
#' of the history a RUV step committed (`diaRuvDiagnosticsRunState`), with what the run saved, or that state as it is
#' when the run left no RUV. A failure is the tab's to tell (`display$message`).
#' @noRd
computeWorkflowDiaRuvDiagnosticsAction <- function(manager, request, variant) {
    parameters <- request$parameters
    head <- request$input_references$state
    display <- tryCatch({
        after <- identical(parameters$stage, "after")
        ran <- diaRuvDiagnosticsRunState(manager)
        source <- if (!is.null(parameters$state)) {
            getWorkflowStateReference(manager, parameters$state) %||%
                cli::cli_abort("no state {.val {parameters$state}}", class = "workflow_execution_invalid")
        } else if (after && !is.null(ran)) {
            ran
        } else {
            head
        }
        inputs <- (if (after) diaRuvDiagnosticsRunInputs(manager, source)) %||%
            ruvDiagnosticsObjectInputs(readWorkflowExecutionComponents(manager, source))
        parameters$match_ids <- diaRuvDiagnosticsMatchIds(manager, source, inputs, parameters$control_ids)
        ruvDiagnosticsActionDisplay(manager, source, parameters, inputs)
    }, error = function(error) list(message = substr(conditionMessage(error), 1L, 1024L)))
    list(checkpoint = readWorkflowStateMetadata(manager, head)$data, reference = head, display = display)
}

#' KIT-322: the control rows a diagnostics request's list names in the table the diagnostics read, through the accession
#' clean-up's key map held in the state's `args`; NULL (the list matches as listed) without a list or a map.
#' @param manager,source The owner and the state read. @param inputs The diagnostics inputs. @param control_ids The list.
#' @noRd
diaRuvDiagnosticsMatchIds <- function(manager, source, inputs, control_ids) {
    listed <- as.character(unlist(control_ids, use.names = FALSE))
    if (!length(listed)) return(NULL)
    present <- rownames(inputs$assays[[1L]]$values)
    translation <- ruvTranslateControlList(listed, present, readWorkflowStateMetadata(manager, source)$data$slots$args)
    if (translation$in_force) present[translation$rows]
}

# ---------------------------------------------------------------------------------------------------------------
# KIT-122 (composite): the normalisation's composite QC figure as a worker product. Assembled in the application, its
# rasters are the normalisation step's largest memory event there (as the lipid tab's were,
# `computeWorkflowOmicsCompositeFigureAction`). The publication stays the journaled transaction it is: the figure's
# three files are written inside its `produce`, where the builder wrote them. On a managed session the worker has built
# the figure before the publication half runs (the `composite` figures of `normalization-qc-figures`) and saved the
# files; the publication half finds them by identity and writes their bytes. With no runner, or when a file is not
# found saved, it builds the figure as before and saves nothing.
# ---------------------------------------------------------------------------------------------------------------

#' The composite QC figure's files, by kind, with the media type each is saved under. The store holds each as a
#' rendered asset under an identity of its own, as it holds the interactive volcano pages
#' (`saveDIAInteractiveVolcanoAsset`): `newSavedWorkflowRenderIdentity` names image and page formats only, and the
#' `rds` is the plot object `savePlot` writes beside its renderings.
#' @noRd
diaCompositeFigureMediaTypes <- c(png = "image/png", pdf = "application/pdf", rds = "application/octet-stream")

#' The identities of the composite QC figure's files for the stage images in a QC directory: the normalisation run's
#' product, the RUV mode (the layout), each stage image there by name and content (the builder's inputs,
#' `resolveProtNormCompositeFigureInputs`), and the file's kind. The images' content carries the aesthetics they were
#' drawn with and a missing or older pre-normalisation image, so a figure is found saved only for the images it was
#' built from. The canonical-correlation image is not read here: it is the product's own plot at a fixed size. The
#' worker computes the identities on the directory it builds the figure in, the application on the publication's
#' staged directory.
#' @param manager The session owner.
#' @param product The normalisation run's product reference (the DIA with limpa figure: the state reference the action
#'   names, KIT-266).
#' @param ruv_mode The run's RUV mode (the DIA with limpa figure: its layout string, `diaLimpaCompositeLayoutString`).
#' @param qc_dir The directory that holds the stage images.
#' @return The identities, named by kind (`diaCompositeFigureMediaTypes`).
#' @noRd
diaCompositeFigureIdentities <- function(manager, product, ruv_mode, qc_dir) {
    files <- sort(list.files(qc_dir, pattern = "^(pre_norm|post_norm|ruv_corrected)_(pca|density|rle|correlation)[.]png$"),
        method = "radix")
    # KIT-327: with the figure of the RUV factors against the design, when it is there (a row of the composite). Without
    # it the identities are those of before.
    if (!identical(ruv_mode, "skip") && file.exists(file.path(qc_dir, ruvFactorsDesignFileName()))) {
        files <- c(files, ruvFactorsDesignFileName())
    }
    images <- stats::setNames(vapply(file.path(qc_dir, files), function(file) digest::digest(file = file, algo = "sha256"), ""),
        files)
    parameters <- digest::digest(list(ruv_mode = ruv_mode, images = images), algo = "sha256")
    lapply(stats::setNames(nm = names(diaCompositeFigureMediaTypes)), function(kind) newSavedWorkflowScientificIdentity(
        product$entity_id, "dia-composite-qc-figure-v1", parameters, kind, manager$.context$software))
}

#' KIT-327 (3.5): classic proteomics, D6 of a normalisation run for the figure of the factors against the design, from
#' the saved product: the final state's design (the factors are its columns `W1..Wk`), the declared design and the
#' recorded check, as `diaRuvDiagnosticsRunInputs` reads them (the design table only; no matrix). A run of the option of
#' earlier versions keeps no factors.
#' @param manager The session owner. @param saved The normalisation product's value.
#' @return D6's value.
#' @noRd
diaRuvFactorsDesignValue <- function(manager, saved) {
    final <- readWorkflowExecutionComponents(manager, saved$final, fields = "design_matrix")
    declared <- final@args$ruvCovariates
    if (is.null(declared)) return(list(status = "legacy_option"))
    design <- as.data.frame(final@design_matrix)
    columns <- grep("^W[0-9]+$", names(design), value = TRUE)
    W <- if (length(columns)) {
        as.matrix(design[, columns, drop = FALSE])
    }
    if (!is.null(W)) rownames(W) <- as.character(design[[final@sample_id]])
    check <- saved$ruv_result[["ruv_group_association"]]
    ruvFactorsDesignValue(W, design, final@group_id, final@sample_id, final@technical_replicate_id, association = check,
        setting = list(omic = "proteomics", ruv_design = declared$ruv_design, ruv_k_rule = saved$ruv_result$ruv_k_rule,
            earlier_approach = FALSE),
        association_factors = unlist(check[["ruv_group_association_factors"]]),
        first_pass_check = !is.null(saved$ruv_result[["ruv_first_pass"]]))
}

#' KIT-327 (3.5): DIA with limpa, D6 of a RUV covariates run (either mode) for the figure, from the saved product: its
#' factors `W`, the design of the state the step entered (`correlation_filtered`) and the recorded check, as
#' `diaRuvDiagnosticsRunInputs` reads them (the design table only).
#' @param manager The session owner. @param saved The RUV covariates product's value.
#' @return D6's value.
#' @noRd
diaLimpaRuvFactorsDesignValue <- function(manager, saved) {
    entered <- readWorkflowExecutionComponents(manager, getWorkflowStateReference(manager, "correlation_filtered"),
        fields = "design_matrix")
    design <- as.data.frame(entered@design_matrix)
    W <- if (is.matrix(saved$W) && ncol(saved$W) > 0L) saved$W
    samples <- as.character(design[[entered@sample_id]])
    if (!is.null(W) && is.null(rownames(W)) && nrow(W) == nrow(design)) rownames(W) <- samples
    # the samples in the design's order, the order of the matrix the after stage reads (`ruvDiagnosticsObjectInputs`)
    if (!is.null(W)) W <- W[samples[samples %in% rownames(W)], , drop = FALSE]
    check <- saved$ruv_result[["ruv_group_association"]]
    ruvFactorsDesignValue(W, design, entered@group_id, entered@sample_id, entered@technical_replicate_id, association = check,
        setting = list(omic = "dia_limpa", ruv_k_rule = saved$ruv_k_rule, earlier_approach = is.null(saved$ruv_control_rule),
            ruv_design = saved$parameters$ruv_design %||% switch(saved$ruv_control_rule %||% "", supplied_list = "supplied_controls",
                first_pass_drop_top_25 = , first_pass_least_changed = "first_pass_nulls",
                all_features = if (identical(saved$replicate_structure, "technical_replicates")) "technical_replicates" else
                    "groups_all_features", NULL)),
        association_factors = unlist(check[["ruv_group_association_factors"]]),
        first_pass_check = !is.null(saved$ruv_result[["ruv_first_pass"]]))
}

#' KIT-327 (3.5): proteomics, write `ruv_factors_design.png` into a QC folder through `drawProtNormQcFigure` (KIT-259's
#' placeholder rule for a figure that cannot be drawn). A run without a figure (no factor, factors not kept, one group)
#' writes nothing and leaves no file or marker of that name there.
#' @param qc_dir The folder. @param value `function()` giving D6's value. @param texts The texts table.
#' @param signal As `drawProtNormQcFigure`.
#' @return The path written, or NULL.
#' @noRd
drawDiaRuvFactorsDesignFigure <- function(qc_dir, value, texts, signal = TRUE) {
    name <- ruvFactorsDesignFileName()
    d6 <- tryCatch(value(), error = function(e) {
        logger::log_warn(paste("The RUV factors could not be read for their figure against the design:", conditionMessage(e)))
        NULL
    })
    if (!identical(d6$status, "ok")) {
        unlink(path.expand(file.path(qc_dir, paste0(name, c("", ".placeholder")))), expand = FALSE)
        return(NULL)
    }
    size <- ruvFactorsDesignSize(d6)
    drawProtNormQcFigure(qc_dir, name, size$width, size$height, function() writeRuvFactorsDesignFigure(d6, texts, file.path(qc_dir, name)),
        signal = signal)
}

#' Whether a composite QC figure's file is saved under `identity`, without reading it.
#' @noRd
diaCompositeFigureSaved <- function(manager, identity) {
    identical(resolveSavedWorkflowEntity(manager$.context$store, "rendered_asset", identity, hydrate = FALSE)$status, "hit")
}

#' The composite QC figure on the worker (the `composite` figures of `normalization-qc-figures`). In a temporary
#' directory the worker gathers what the publication half stages before it writes the figure
#' (`publishDIAReferenceNormalization`): the published pre-normalisation images, the images of the normalised state and,
#' unless RUV was skipped, of the final one (the stage figures saved them before this action, so their bytes are
#' written and nothing is drawn again) and the canonical-correlation image. It runs the tab's unchanged builder there
#' and saves the files it wrote, rooted on the run's product. A figure already saved for these images is not built again.
#' @param manager The worker's owner.
#' @param request The request: `parameters$product` names the normalisation run's product in the session,
#'   `parameters$ruv_mode` its RUV mode.
#' @param aesthetics `list(color_var, shape_var)`, the stage figures'.
#' @return NULL, invisibly.
#' @noRd
saveWorkflowDiaCompositeFigure <- function(manager, request, aesthetics) {
    # KIT-266: the DIA with limpa route's twin is `saveWorkflowDiaLimpaCompositeFigure` (it has no normalisation product).
    store <- manager$.context$store
    parameters <- request$parameters
    product <- manager$.context$snapshot$products[[parameters$product]]
    if (is.null(product)) cli::cli_abort("the normalisation product is not in the session", class = "workflow_operation_parameters")
    saved <- hydrateSavedWorkflowEntity(store, product)$value
    skipped <- identical(parameters$ruv_mode, "skip")
    directory <- tempfile("dia-qc-composite-", tmpdir = workflowShortScratchRoot())
    dir.create(directory)
    on.exit(unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
    published <- workflowRequestExperimentPaths(request)$protein_qc_dir
    if (!is.null(published)) file.copy(list.files(published, pattern = "^pre_norm_.*[.]png$", full.names = TRUE), directory)
    states <- c(list(post_norm = saved$normalized), if (!skipped) list(ruv_corrected = saved$final))
    # KIT-259 (B2): a figure that cannot be drawn is replaced by the publication's placeholder, so that the composite's
    # identity matches the publication's staged images.
    for (stage in names(states)) for (kind in names(diaQcStageFigureSizes)) {
        size <- diaQcStageFigureSizes[[kind]]
        drawProtNormQcFigure(directory, paste0(stage, "_", kind, ".png"), size[[1L]], size[[2L]], function() {
            plot <- resolveDIAReferenceQcPlot(states[[stage]], aesthetics, kind, buildProtNormQcPlotProduct,
                plotPca, plotRle, buildProtNormDensityPlot, buildProtNormCorrelationPlot)
            saveProtNormQcPlotArtifact(directory, paste0(stage, "_", kind, ".png"), plot, width = size[[1L]], height = size[[2L]])
        }, signal = FALSE)
    }
    # KIT-327: the figure of the RUV factors against the design, drawn from the saved product as the publication draws
    # it, before the identity is taken (its content is part of it)
    if (!skipped) drawDiaRuvFactorsDesignFigure(directory, function() diaRuvFactorsDesignValue(manager, saved),
        omicNormRuvRunTable("proteomics")$texts, signal = FALSE)
    shown_mode <- omicsRuvShownMode(parameters$ruv_mode, saved$ruv_result$ruv_applied)
    identities <- diaCompositeFigureIdentities(manager, product, shown_mode, directory)
    absent <- names(identities)[!vapply(identities, function(identity) diaCompositeFigureSaved(manager, identity), NA)]
    if (!length(absent)) return(invisible(NULL))
    if (!skipped && !is.null(saved$ruv_result$best_cancor_plot)) drawProtNormQcFigure(directory, "ruv_corrected_cancor.png",
        8, 6, function() ggplot2::ggsave(file.path(directory, "ruv_corrected_cancor.png"), saved$ruv_result$best_cancor_plot,
            width = 8, height = 6, dpi = 150), signal = FALSE)
    omic_type <- workflowActionSpec(request$operation)$omic_type
    generateProtNormCompositeQcFigure(shown_mode, directory, omic_type)
    files <- stats::setNames(file.path(directory, paste0(omic_type, "_composite_QC_figure.", names(identities))), names(identities))
    # The builder reports its own failure and leaves no file; nothing is saved, and the application builds as before.
    if (!all(file.exists(files))) return(invisible(NULL))
    # The figure's size in pixels, from the image's header (the asset envelope needs positive dimensions).
    dimensions <- readBin(readBin(files[["png"]], "raw", n = 24L)[17:24], "integer", n = 2L, size = 4L, endian = "big")
    for (kind in absent) {
        asset <- newSavedWorkflowRenderedAsset(readBin(files[[kind]], "raw", n = file.size(files[[kind]])),
            diaCompositeFigureMediaTypes[[kind]], dimensions)
        reference <- saveWorkflowConsumerEntity(store, asset, basename(tempfile("dia-qc-composite-")), identities[[kind]],
            "rendered_asset")
        rootDIAProduct(manager, reference, list(product))
    }
    invisible(NULL)
}

#' The DIA with limpa route's combined QC figure on the worker (the `limpa_composite` figures of
#' `normalization-qc-figures`; KIT-266, the memory rule of VAL-316: the build is 0.9 GiB in the application, measured by
#' G0). A SIBLING of `saveWorkflowDiaCompositeFigure`, which is left as it is: its body reads the classic run's product,
#' which this route does not have. The stage images are in the project already (the pass-through's, the covariates
#' publication's and the left column's, written before this action), so the worker copies from `protein_qc_dir` every file the
#' identity digests, and the canonical-correlation image, into a short temporary folder, runs the classic builder there through the limpa
#' layout, and saves the three files as rendered assets rooted on the request's input state. The application's delivery
#' (`deliverDiaLimpaCompositeFigure`) writes their bytes and builds in the application only if they are not found saved.
#' With no project folder nothing is saved (the classic action reads the published pre images from the project the same
#' way). A figure already saved for these images and this layout is not built again.
#' @param manager The worker's owner.
#' @param request The request: the input state, `parameters$ruv_mode` (the layout) and `parameters$norm_method`.
#' @return NULL, invisibly.
#' @noRd
saveWorkflowDiaLimpaCompositeFigure <- function(manager, request) {
    # KIT-266: the classic route's twin is `saveWorkflowDiaCompositeFigure`.
    parameters <- request$parameters
    source <- request$input_references$state
    published <- workflowRequestExperimentPaths(request)$protein_qc_dir
    if (is.null(published)) return(invisible(NULL))
    directory <- tempfile("dia-qc-composite-", tmpdir = workflowShortScratchRoot())
    dir.create(directory)
    on.exit(unlink(path.expand(as.character(directory)), recursive = TRUE, expand = FALSE), add = TRUE)
    stages <- list.files(published, pattern = "^(pre_norm|post_norm|ruv_corrected)_(pca|density|rle|correlation)[.]png$", full.names = TRUE)
    cancor <- file.path(published, "ruv_covariates_cancor.png")
    # KIT-327: with the figure of the RUV factors against the design (a row of the layouts with a RUV column, and part
    # of the identity)
    factors <- file.path(published, ruvFactorsDesignFileName())
    file.copy(c(stages, if (file.exists(cancor)) cancor,
        if (!identical(parameters$ruv_mode, "skip") && file.exists(factors)) factors), directory)
    layout <- diaLimpaCompositeLayoutString(parameters$ruv_mode, parameters$norm_method, directory)
    identities <- diaCompositeFigureIdentities(manager, source, layout, directory)
    absent <- names(identities)[!vapply(identities, function(identity) diaCompositeFigureSaved(manager, identity), NA)]
    if (!length(absent)) return(invisible(NULL))
    omic_type <- workflowActionSpec(request$operation)$omic_type
    generateProtNormCompositeQcFigure(parameters$ruv_mode, directory, omic_type, resolveInputsFn = function(ruvMode, qcDir)
        resolveDiaLimpaCompositeFigureInputs(ruvMode, qcDir, parameters$norm_method))
    files <- stats::setNames(file.path(directory, paste0(omic_type, "_composite_QC_figure.", names(identities))), names(identities))
    # The builder reports its own failure and leaves no file; nothing is saved, and the application builds.
    if (!all(file.exists(files))) return(invisible(NULL))
    dimensions <- readBin(readBin(files[["png"]], "raw", n = 24L)[17:24], "integer", n = 2L, size = 4L, endian = "big")
    for (kind in absent) {
        asset <- newSavedWorkflowRenderedAsset(readBin(files[[kind]], "raw", n = file.size(files[[kind]])),
            diaCompositeFigureMediaTypes[[kind]], dimensions)
        reference <- saveWorkflowConsumerEntity(manager$.context$store, asset, basename(tempfile("dia-qc-composite-")),
            identities[[kind]], "rendered_asset")
        rootDIAProduct(manager, reference, list(source))
    }
    invisible(NULL)
}

#' Write the composite QC figure's files from the store into a QC directory, under the builder's names
#' (`generateProtNormCompositeQcFigure`), when all three are saved for the stage images that are there.
#' @param manager The session owner.
#' @param product The normalisation run's product reference (the DIA with limpa figure: the state reference the action
#'   names, KIT-266).
#' @param ruv_mode The run's RUV mode (the DIA with limpa figure: its layout string, `diaLimpaCompositeLayoutString`).
#' @param qc_dir The publication's staged QC directory (the DIA with limpa figure: the project's `protein_qc` folder).
#' @param omic_type The omic, which names the files.
#' @return TRUE when the files were written; FALSE when one is not saved (nothing is written).
#' @noRd
writeDIACompositeFigureFiles <- function(manager, product, ruv_mode, qc_dir, omic_type) {
    if (is.null(qc_dir)) return(FALSE)
    identities <- diaCompositeFigureIdentities(manager, product, ruv_mode, qc_dir)
    if (!all(vapply(identities, function(identity) diaCompositeFigureSaved(manager, identity), NA))) return(FALSE)
    for (kind in names(identities)) {
        asset <- resolveSavedWorkflowEntity(manager$.context$store, "rendered_asset", identities[[kind]])$value
        writeBin(asset$bytes, file.path(qc_dir, paste0(omic_type, "_composite_QC_figure.", kind)))
    }
    TRUE
}

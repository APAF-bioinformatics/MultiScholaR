# KIT-105 W1: the normalisation tab through its public entry points, written before the shared
# normalisation core (W2) and the shared frame and panel library (R/mod_omic_norm.R,
# R/mod_omic_norm_panels.R; W4, W5) exist. Lipid and metab are driven through
# `mod_{lipid,metab}_norm_server` in `testServer`, in process (no runner), on the MCI-021/MCI-015
# fixtures, so the blocks hold through phases B to D.
#   (a) Identity: the norm UIs' HTML digests and their namespaced input ids, output ids, test ids and
#       tab titles (lipid, metab, and trx's mount of the lipid UI under its profile).
#   (b) Server captures: the run under RUV skip (ITSD off), manual (a manual ITSD selection) and
#       automatic (ITSD by the state's pattern); correlation apply and skip; reset; the export (and
#       its refusal before the run); the final QC plot; the tab entry's pre-normalisation QC.
#   (c) The twin differences (design D7): skip-correlation when the store commit fails, the final
#       PCA failing, and the composite with a missing figure file, recorded per omic.
#   F105-01 (gated): each QC image slot and assay label shows its own assay, stage and kind.
# (a) to (c) were frozen on the start commit (9a98e765) and pass there
# (docs/qa/workflow-execution/kit/kit-105/w1/test-first.txt). The RUV kernels are the MCI lanes'
# stubs; every other kernel is real. MULTISCHOLAR_KIT105_W1_DUMP=<file> writes the captures as R
# code (how the frozen values were made).

#' Skip a block that fails until a later step lands it, unless MULTISCHOLAR_KIT105_PENDING=1.
omicNormPending <- function(phase) {
    if (!identical(Sys.getenv("MULTISCHOLAR_KIT105_PENDING"), "1")) {
        testthat::skip(sprintf("KIT-105 W1: expected to fail until %s lands it (MULTISCHOLAR_KIT105_PENDING=1 runs it)",
            phase))
    }
}

#' The rendered HTML, with shiny's random tabset ids masked (as the entry suite does, without angle
#' brackets, so that the tags stay readable).
omicNormHtml <- function(x) {
    html <- if (inherits(x, c("shiny.tag", "shiny.tag.list"))) htmltools::renderTags(x)$html else x$html
    html <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"ID\"", as.character(html))
    gsub("tab-[0-9]+-([0-9]+)", "tab-ID-\\1", html)
}

#' A value's sha256 (version-3 serialisation).
omicNormSha <- function(x) digest::digest(serialize(x, NULL, version = 3L), algo = "sha256", serialize = FALSE)

#' Where MULTISCHOLAR_KIT105_W1_DUMP points, or NULL.
omicNormDumpPath <- function() {
    path <- Sys.getenv("MULTISCHOLAR_KIT105_W1_DUMP")
    if (nzchar(path)) path else NULL
}

#' R code for a capture (lists, named vectors and scalars): a list's elements one per line, a long
#' vector's packed into lines, indented.
omicNormCode <- function(x, indent = 0L) {
    pad <- strrep(" ", indent + 4L)
    label <- function(names, i) {
        if (is.null(names) || !nzchar(names[[i]])) return("")
        paste0(if (make.names(names[[i]]) == names[[i]]) names[[i]] else paste0("`", names[[i]], "`"), " = ")
    }
    if (is.list(x)) {
        if (length(x) == 0L) return("list()")
        items <- vapply(seq_along(x), function(i) paste0(pad, label(names(x), i), omicNormCode(x[[i]], indent + 4L)), "")
        return(paste0("list(\n", paste(items, collapse = ",\n"), ")"))
    }
    if (is.null(x)) return("NULL")
    scalar <- function(value) deparse(value, control = c("keepNA", "keepInteger"))
    if (length(x) == 0L) return(if (is.null(names(x))) scalar(x) else sprintf("stats::setNames(%s, character())", scalar(unname(x))))
    if (length(x) == 1L && is.null(names(x))) return(scalar(x))
    items <- paste0(vapply(seq_along(x), function(i) paste0(label(names(x), i), scalar(unname(x[[i]]))), ""), ",")
    items[[length(items)]] <- sub(",$", ")", items[[length(items)]])
    if (sum(nchar(items) + 1L) + indent < 90L) return(paste0("c(", paste(items, collapse = " ")))
    # Items packed into lines of about 110 characters.
    lines <- character()
    for (item in items) {
        last <- length(lines)
        if (last && nchar(lines[[last]]) + nchar(item) < 110L) {
            lines[[last]] <- paste(lines[[last]], item)
        } else {
            lines <- c(lines, paste0(pad, item))
        }
    }
    paste0("c(\n", paste(lines, collapse = "\n"))
}

#' Append `name <- <value>` to the dump file.
omicNormDump <- function(name, value) {
    cat(sprintf("%s <- %s\n\n", name, omicNormCode(value)), file = omicNormDumpPath(), append = TRUE)
}

# ------------------------------------------------------------------------------------------------
# (a) Identity: the norm UIs, frozen at 9a98e765.
# ------------------------------------------------------------------------------------------------

#' One norm UI's HTML digest and its ids: inputs (every namespaced `id` that is not an output, a
#' label or a tab pane), outputs (`shiny-*-output` and widget outputs), `data-testid` values and the
#' tab titles in order.
omicNormUiParts <- function(ui) {
    html <- omicNormHtml(ui)
    tags <- regmatches(html, gregexpr("<[a-zA-Z][^>]*>", html))[[1L]]
    attr_of <- function(name) vapply(tags, function(tag) {
        m <- regmatches(tag, regexec(sprintf("[[:space:]]%s=\"([^\"]*)\"", name), tag))[[1L]]
        if (length(m)) m[[2L]] else NA_character_
    }, "", USE.NAMES = FALSE)
    ids <- attr_of("id")
    classes <- attr_of("class")
    is_output <- !is.na(ids) & grepl("(^| )(shiny-[a-z]+-output|html-widget-output)( |$)", classes)
    inputs <- ids[!is.na(ids) & !is_output & !grepl("-label$", ids) & !startsWith(ids, "tab-ID-")]
    list(html = digest::digest(html, algo = "sha256", serialize = FALSE), inputs = sort(unique(inputs)),
        outputs = sort(unique(ids[is_output])), testids = sort(unique(stats::na.omit(attr_of("data-testid")))),
        tabs = attr_of("data-value")[grepl("data-toggle=\"tab\"", tags)])
}

# The frozen values between the markers are the dump's (MULTISCHOLAR_KIT105_W1_DUMP), pasted.
# OMIC_NORM_FROZEN_UI_START
# VAL-1203 (norm-choices-1203): the lipid and metab `html` digests were re-frozen from the runner (50393812807 for the removed
# Scale entry; 50408286312 for the ITSD checkbox help and the KIT-293 between-sample help); they were f15c0d5c... and b7866271....
# UX fix2 shell (G1-35): the lipid and metab `html` digests were re-frozen from run 51569042481 for the added help line
# under the export button; ids, test ids and tab titles did not change.
omicNormFrozenUi <- list(
    lipid = list(
        html = "f0fc40aadc69d6b656c8f50e388821681fcb744a965d77fcbc836e675a76e500",
        inputs = c(
            "norm-adaptive_k_penalty", "norm-apply_correlation_filter", "norm-apply_itsd",
            "norm-auto_percentage_max", "norm-auto_percentage_min", "norm-color_variable",
            "norm-export_session", "norm-itsd_aggregation", "norm-k_penalty_weight",
            "norm-min_pearson_correlation_threshold", "norm-norm_method", "norm-norm_qc_tabs",
            "norm-reset_normalization", "norm-run_normalization", "norm-ruv_design",
            "norm-ruv_grouping_variable", "norm-ruv_k", "norm-ruv_k_rule", "norm-ruv_k_seed",
            "norm-ruv_k_user", "norm-ruv_mode", "norm-ruv_percentage", "norm-separation_metric",
            "norm-shape_variable", "norm-skip_correlation_filter"),
        outputs = c(
            "norm-assay1_label_correlation", "norm-assay1_label_density", "norm-assay1_label_pca",
            "norm-assay1_label_rle", "norm-assay2_label_correlation", "norm-assay2_label_density",
            "norm-assay2_label_pca", "norm-assay2_label_rle", "norm-correlation_filter_summary",
            "norm-correlation_post_filter_assay1", "norm-correlation_post_filter_assay2",
            "norm-correlation_post_norm_assay1", "norm-correlation_post_norm_assay2",
            "norm-correlation_ruv_corrected_assay1", "norm-correlation_ruv_corrected_assay2",
            "norm-density_post_filter_assay1", "norm-density_post_filter_assay2",
            "norm-density_post_norm_assay1", "norm-density_post_norm_assay2",
            "norm-density_ruv_corrected_assay1", "norm-density_ruv_corrected_assay2", "norm-final_qc_heading",
            "norm-final_qc_plot", "norm-itsd_outcome", "norm-itsd_selection_ui", "norm-log2_recorded_offset",
            "norm-norm_log", "norm-norm_method_note", "norm-norm_next_step", "norm-pca_post_filter_assay1",
            "norm-pca_post_filter_assay2", "norm-pca_post_norm_assay1", "norm-pca_post_norm_assay2",
            "norm-pca_ruv_corrected_assay1", "norm-pca_ruv_corrected_assay2", "norm-rle_post_filter_assay1",
            "norm-rle_post_filter_assay2", "norm-rle_post_norm_assay1", "norm-rle_post_norm_assay2",
            "norm-rle_ruv_corrected_assay1", "norm-rle_ruv_corrected_assay2", "norm-ruv_apply_hint",
            "norm-ruv_control_list_count", "norm-ruv_control_list_readonly", "norm-ruv_default_note",
            "norm-ruv_design_association_table", "norm-ruv_design_now", "norm-ruv_design_summary",
            "norm-ruv_diag_assay1", "norm-ruv_diag_assay2", "norm-ruv_factors_design_assay1",
            "norm-ruv_factors_design_assay2", "norm-ruv_factors_design_text_assay1",
            "norm-ruv_factors_design_text_assay2", "norm-ruv_k_estimate_assay1", "norm-ruv_k_estimate_assay2",
            "norm-ruv_k_separation_assay1", "norm-ruv_k_separation_assay2", "norm-ruv_qc_ui",
            "norm-ruv_search_note"),
        testids = c(
            "lipid-norm-export-session", "lipid-norm-method", "lipid-norm-run", "lipid-norm-ruv-design",
            "lipid-norm-ruv-mode"),
        tabs = c(
            "ITSD Selection", "RUV QC", "PCA", "PC1/PC2 box plots", "RLE", "Correlation",
            "Correlation Filtering", "Log")),
    metab = list(
        html = "9c1b2a4398812a8ebfc6307618ae28544b6eb604ffe51bf55c87078077a6ff8f",
        inputs = c(
            "norm-adaptive_k_penalty", "norm-apply_correlation_filter", "norm-apply_itsd",
            "norm-auto_percentage_max", "norm-auto_percentage_min", "norm-color_variable",
            "norm-export_session", "norm-itsd_aggregation", "norm-k_penalty_weight",
            "norm-min_pearson_correlation_threshold", "norm-norm_method", "norm-norm_qc_tabs",
            "norm-reset_normalization", "norm-run_normalization", "norm-ruv_design",
            "norm-ruv_grouping_variable", "norm-ruv_k", "norm-ruv_k_rule", "norm-ruv_k_seed",
            "norm-ruv_k_user", "norm-ruv_mode", "norm-ruv_percentage", "norm-separation_metric",
            "norm-shape_variable", "norm-skip_correlation_filter"),
        outputs = c(
            "norm-assay1_label_correlation", "norm-assay1_label_density", "norm-assay1_label_pca",
            "norm-assay1_label_rle", "norm-assay2_label_correlation", "norm-assay2_label_density",
            "norm-assay2_label_pca", "norm-assay2_label_rle", "norm-correlation_filter_summary",
            "norm-correlation_post_filter_assay1", "norm-correlation_post_filter_assay2",
            "norm-correlation_post_norm_assay1", "norm-correlation_post_norm_assay2",
            "norm-correlation_ruv_corrected_assay1", "norm-correlation_ruv_corrected_assay2",
            "norm-density_post_filter_assay1", "norm-density_post_filter_assay2",
            "norm-density_post_norm_assay1", "norm-density_post_norm_assay2",
            "norm-density_ruv_corrected_assay1", "norm-density_ruv_corrected_assay2", "norm-final_qc_heading",
            "norm-final_qc_plot", "norm-itsd_outcome", "norm-itsd_selection_ui", "norm-log2_recorded_offset",
            "norm-norm_log", "norm-norm_method_note", "norm-norm_next_step", "norm-pca_post_filter_assay1",
            "norm-pca_post_filter_assay2", "norm-pca_post_norm_assay1", "norm-pca_post_norm_assay2",
            "norm-pca_ruv_corrected_assay1", "norm-pca_ruv_corrected_assay2", "norm-rle_post_filter_assay1",
            "norm-rle_post_filter_assay2", "norm-rle_post_norm_assay1", "norm-rle_post_norm_assay2",
            "norm-rle_ruv_corrected_assay1", "norm-rle_ruv_corrected_assay2", "norm-ruv_apply_hint",
            "norm-ruv_control_list_count", "norm-ruv_control_list_readonly", "norm-ruv_default_note",
            "norm-ruv_design_association_table", "norm-ruv_design_now", "norm-ruv_design_summary",
            "norm-ruv_diag_assay1", "norm-ruv_diag_assay2", "norm-ruv_factors_design_assay1",
            "norm-ruv_factors_design_assay2", "norm-ruv_factors_design_text_assay1",
            "norm-ruv_factors_design_text_assay2", "norm-ruv_k_estimate_assay1", "norm-ruv_k_estimate_assay2",
            "norm-ruv_k_separation_assay1", "norm-ruv_k_separation_assay2", "norm-ruv_qc_ui",
            "norm-ruv_search_note"),
        testids = c(
            "metab-norm-export-session", "metab-norm-method", "metab-norm-run", "metab-norm-ruv-design",
            "metab-norm-ruv-mode"),
        tabs = c(
            "ITSD Selection", "RUV QC", "PCA", "PC1/PC2 box plots", "RLE", "Correlation",
            "Correlation Filtering", "Log")),
    # VAL-1254: trx gained the session export button; digest, inputs and test ids re-frozen.
    trx = list(
        html = "696d7ae0b8c384f0afddbc5e9dde6713c898b0feb4452b54b2a6259be422db35",
        inputs = c(
            "norm-auto_percentage_max", "norm-auto_percentage_min", "norm-auto_percentage_step",
            "norm-export_session", "norm-k_penalty_weight", "norm-norm_qc_tabs", "norm-reset_normalization",
            "norm-run_normalization", "norm-ruv_design", "norm-ruv_estimation_counts", "norm-ruv_k",
            "norm-ruv_k_rule", "norm-ruv_k_seed", "norm-ruv_k_user", "norm-ruv_mode", "norm-ruv_percentage"),
        outputs = c(
            "norm-assay1_label_pca", "norm-assay1_label_rle", "norm-norm_log", "norm-norm_next_step",
            "norm-pca_post_filter_assay1", "norm-pca_post_norm_assay1", "norm-pca_ruv_corrected_assay1",
            "norm-rle_post_filter_assay1", "norm-rle_post_norm_assay1", "norm-rle_ruv_corrected_assay1",
            "norm-ruv_apply_hint", "norm-ruv_control_list_count", "norm-ruv_control_list_readonly",
            "norm-ruv_default_note", "norm-ruv_design_association_table", "norm-ruv_design_now",
            "norm-ruv_design_summary", "norm-ruv_diag_assay1", "norm-ruv_factors_design_assay1",
            "norm-ruv_factors_design_text_assay1", "norm-ruv_k_estimate_assay1", "norm-ruv_k_separation_plot",
            "norm-ruv_qc_ui", "norm-ruv_search_note"),
        testids = c("trx-norm-export-session", "trx-norm-reset", "trx-norm-run", "trx-norm-ruv-design", "trx-norm-ruv-mode"),
        tabs = c("RUV QC", "PCA", "RLE", "Log")))
# OMIC_NORM_FROZEN_UI_END

test_that("(a) the lipid, metab and trx-profile norm UIs keep their HTML, ids, test ids and tab titles", {
    actual <- list(lipid = omicNormUiParts(mod_lipid_norm_ui("norm")), metab = omicNormUiParts(mod_metab_norm_ui("norm")),
        trx = omicNormUiParts(mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm)))
    if (!is.null(omicNormDumpPath())) omicNormDump("omicNormFrozenUi", actual)
    expect_named(actual, names(omicNormFrozenUi))
    for (omic in names(omicNormFrozenUi)) {
        for (part in names(omicNormFrozenUi[[omic]])) {
            expect_identical(actual[[omic]][[part]], omicNormFrozenUi[[omic]][[part]], info = paste(omic, part))
        }
    }
})

# ------------------------------------------------------------------------------------------------
# (b) and (c): the server, driven in process.
# ------------------------------------------------------------------------------------------------

#' Each omic's entry points, fixture, QC-directory key and the kernels the lanes stub or record.
omicNormSpec <- function(omic) {
    switch(omic,
        lipid = list(omic_type = "lipidomics", server = mod_lipid_norm_server, ui = mod_lipid_norm_ui,
            object = module_ci_lipid_norm_object, workflow = module_ci_lipid_norm_workflow,
            ruv_results = module_ci_lipid_norm_ruv_results, qc_key = "lipid_qc_dir",
            ruv_kernel = "runLipidPerAssayRuvOptimization", qc_kernel = "generateLipidQcPlots"),
        metab = list(omic_type = "metabolomics", server = mod_metab_norm_server, ui = mod_metab_norm_ui,
            object = module_ci_metab_norm_object, workflow = module_ci_metab_norm_workflow,
            ruv_results = module_ci_metab_norm_ruv_results, qc_key = "metabolite_qc_dir",
            ruv_kernel = "runPerAssayRuvOptimization", qc_kernel = "generateMetabQcPlots"))
}

# The 24 image slots and 8 assay labels of the stage grid, and the file stage each slot shows.
omicNormImageIds <- as.vector(t(outer(c("pca", "density", "rle", "correlation"),
    c("post_filter_assay1", "post_norm_assay1", "ruv_corrected_assay1", "post_filter_assay2", "post_norm_assay2",
        "ruv_corrected_assay2"), paste, sep = "_")))
omicNormLabelIds <- as.vector(outer(1:2, c("pca", "density", "rle", "correlation"),
    function(n, kind) sprintf("assay%d_label_%s", n, kind)))

#' What one image slot shows: the QC files whose bytes its `src` holds (several when figures are
#' byte-identical) with its alt text, or the alt text alone when it has no image.
omicNormImageShown <- function(value, encoded) {
    if (!is.list(value)) return(paste("<value>", paste(value, collapse = " ")))
    src <- value$src %||% ""
    if (!nzchar(src)) return(paste("<none>", value$alt %||% ""))
    shown <- names(encoded)[encoded == sub("^data:[^,]*,", "", src)]
    paste0(if (length(shown)) paste(shown, collapse = "|") else "<unknown>", " alt=", value$alt %||% "")
}

#' The `normData` flags, assay names, ITSD selections and each state slot's committed state.
omicNormFlags <- function(nd, manager) {
    flags <- c("normalization_complete", "ruv_complete", "correlation_filtering_complete", "pre_norm_qc_generated")
    slots <- c("post_filter_obj", "post_itsd_obj", "post_log2_obj", "post_norm_obj", "ruv_corrected_obj",
        "correlation_filtered_obj")
    c(vapply(stats::setNames(flags, flags), function(flag) as.character(isTRUE(nd[[flag]])), ""),
        assay_names = paste(nd$assay_names, collapse = "|"),
        itsd_selections = paste(names(nd$itsd_selections), vapply(nd$itsd_selections, paste, "", collapse = ","),
            sep = "=", collapse = ";"),
        vapply(stats::setNames(slots, slots), function(slot) omicNormSlotState(nd[[slot]], manager), ""))
}

#' The step provenance entries without their build identity and time; a stored product's entity id
#' (the correlation pairs') differs between processes, so it is read as `<ENTITY>`.
omicNormProvenance <- function(manager) {
    lapply(manager$.context$snapshot$step_provenance, function(entry) {
        entry <- entry[intersect(c("operation", "variant", "parameter_names", "fixed", "values", "preceded_by"), names(entry))]
        rapply(entry, function(value) sub("^[0-9a-f]{64}$", "<ENTITY>", value), classes = "character", how = "replace")
    })
}

#' The committed state (or states) a `normData` slot's reference names; an object by its class.
omicNormSlotState <- function(value, manager) {
    if (is.null(value)) return("<NULL>")
    if (!isSavedWorkflowReference(value)) return(paste0("<", class(value)[[1L]], ">"))
    states <- manager$.context$snapshot$states
    named <- names(Filter(function(ref) identical(ref$entity_id, value$entity_id), states))
    if (length(named)) paste(named, collapse = "|") else "<unlisted reference>"
}

#' Run one omic's norm tab through its public server under `steps` (named functions of the context)
#' and capture after each step. The bus is the MCI fixture's, with a real owner; the tab starts on
#' `qc`. Returns `captures` (by step), `extra` (what steps kept) and `choices` (the design-driven
#' select choices the server sent).
omicNormDrive <- function(omic, steps) {
    spec <- omicNormSpec(omic)
    root <- normalizePath(withr::local_tempdir(pattern = paste0("kit105-norm-", omic, "-")))
    source_dir <- file.path(root, "source")
    dir.create(source_dir)
    paths <- stats::setNames(list(file.path(root, "qc"), source_dir, file.path(root, "export")),
        c(spec$qc_key, "source_dir", "export_dir"))
    workflow <- spec$workflow(spec$object(positive_only = TRUE), experiment_paths = list(source_dir = source_dir))
    log <- new.env(parent = emptyenv())
    for (field in c("updates", "notes", "choices")) log[[field]] <- list()
    log$modals <- integer()
    guiEntryInstallBrowserDouble(log)
    withr::local_seed(20261108L)
    acc <- new.env(parent = emptyenv())
    for (field in c("captures", "slots", "extra", "pca", "labels", "previous")) acc[[field]] <- list()
    acc$log <- 0L
    # The MCI lanes' RUV stubs (test-module-ci-{lipid,metab}-norm.R): the optimisation's per-assay
    # results, and a correction that records its arguments.
    ruv_results <- spec$ruv_results
    stubs <- list(function(theObject, ruv_mode, params, experiment_paths) ruv_results(theObject, mode = ruv_mode),
        function(theObject, ruv_grouping_variable, ruv_number_k, ctrl) {
        theObject@args$ruvIII_C_Varying <- list(ruv_grouping_variable = ruv_grouping_variable,
            ruv_number_k = ruv_number_k, ctrl = ctrl)
        theObject
    })
    names(stubs) <- c(spec$ruv_kernel, "ruvIII_C_Varying")
    # The PCA kernel, called through: the final QC plot's calls are recorded (and refused when
    # `acc$fail` is set).
    plot_pca <- plotPca
    stubs$plotPca <- function(theObject, ...) {
        args <- list(...)
        final <- identical(args$title, "Final QC - PCA")
        if (final && !is.null(acc$fail)) stop(acc$fail)
        plots <- plot_pca(theObject, ...)
        if (final) {
            acc$pca[[length(acc$pca) + 1L]] <- list(class = class(theObject)[[1L]], state = guiEntryDigest(theObject),
                grouping_variable = args$grouping_variable, shape_variable = args$shape_variable, title = args$title,
                data = omicNormSha(lapply(if (inherits(plots, "ggplot")) list(plots) else plots,
                    function(plot) guiEntryCanonical(plot$data))))
        }
        plots
    }
    # The QC figures' kernel, called through; `acc$drop` names a file removed after a stage (the
    # composite with a missing file).
    qc_kernel <- get(spec$qc_kernel, envir = asNamespace("MultiScholaR"))
    stubs[[spec$qc_kernel]] <- function(...) {
        result <- qc_kernel(...)
        if (!is.null(acc$drop) && identical(list(...)$stage, acc$drop$stage)) unlink(file.path(paths[[1L]], acc$drop$file))
        result
    }
    do.call(testthat::local_mocked_bindings, c(stubs, list(.package = "MultiScholaR")))
    # Every annotation label drawn (the placeholders, the composite's labels and titles).
    annotate <- ggplot2::annotate
    testthat::local_mocked_bindings(annotate = function(geom, x = NULL, y = NULL, ..., label = NULL, size = NULL) {
        if (!is.null(label)) acc$labels[[length(acc$labels) + 1L]] <- paste0(paste(label, collapse = " "), " [", size %||% "", "]")
        annotate(geom, x = x, y = y, ..., label = label, size = size)
    }, .package = "ggplot2")
    tab <- shiny::reactiveVal("qc")
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(spec$server, args = list(id = "norm",
        workflow_data = workflow, experiment_paths = paths, omic_type = spec$omic_type, experiment_label = "kit105",
        selected_tab = function() tab()), {
        apply_updates <- function() {
            for (i in seq_len(20L)) {
                if (!length(log$updates)) return(invisible())
                pending <- log$updates
                log$updates <- list()
                values <- stats::setNames(lapply(pending, `[[`, "value"), sub("^norm-", "", vapply(pending, `[[`, "", "id")))
                do.call(session$setInputs, values[!duplicated(names(values), fromLast = TRUE)])
            }
        }
        set <- function(...) {
            session$setInputs(...)
            apply_updates()
        }
        read <- function(name) tryCatch(output[[name]], error = function(e) {
            if (inherits(e, c("shiny.silent.error", "shiny.output.cancel"))) "<req>" else paste("<error>", conditionMessage(e))
        })
        norm_data <- session$returned
        # The UI's own defaults, as the browser sends them.
        defaults <- omicsUiInputDefaults(spec$ui("x"))
        names(defaults) <- sub("^x-", "", names(defaults))
        do.call(set, defaults)
        capture <- function(step) {
            session$flushReact()
            manager <- workflow$state_manager
            nd <- shiny::reactiveValuesToList(norm_data)
            log_lines <- nd$normalization_log
            new_log <- log_lines[seq_along(log_lines) > acc$log]
            acc$log <- length(log_lines)
            notes <- vapply(log$notes, function(note) paste0("[", note$type, "] ", guiEntryMask(note$message, root)), "")
            log$notes <- list()
            qc_files <- sort(list.files(paths[[1L]]))
            pngs <- file.path(paths[[1L]], qc_files[endsWith(qc_files, ".png")])
            encoded <- stats::setNames(vapply(pngs, base64enc::base64encode, ""), basename(pngs))
            out_names <- sub("^norm-", "", sort(names(session$.__enclos_env__$private$outs)))
            others <- setdiff(out_names[!grepl("^(final_qc_plot|cancor_plot_)", out_names)], c(omicNormImageIds, omicNormLabelIds))
            files <- names(guiEntryArtifacts(source_dir, root, keep_identity = omic %in% c("lipid", "metab")))
            record <- list(
                history = as.character(manager$getHistory()),
                tab_status = vapply(workflow$tab_status, as.character, ""),
                log = vapply(sub("^\\[[0-9:]+\\] ", "", new_log), guiEntryMask, "", roots = root, USE.NAMES = FALSE),
                notes = notes,
                norm = omicNormFlags(nd, manager),
                operations = vapply(omicNormProvenance(manager), function(entry) {
                    paste0(entry$operation, if (!is.na(entry$variant %||% NA)) paste0(":", entry$variant))
                }, ""),
                states = omicNormSha(guiEntryStateDigests(manager)),
                provenance = omicNormSha(omicNormProvenance(manager)),
                normdata = omicNormSha(guiEntryCanonical(nd[c("ruv_optimization_results", "correlation_results",
                    "itsd_candidate_ids")])),
                images = NULL, labels = NULL,
                outputs = omicNormSha(lapply(stats::setNames(others, others), function(id) guiEntryOutputValue(read(id), root))),
                final_pca = acc$pca,
                annotations = unlist(acc$labels),
                qc_files = qc_files,
                source_files = files[!startsWith(files, "<store")])
            # The grid's slots in full (F105-01 reads them); the capture holds their digests.
            slots <- list(assay_names = nd$assay_names, qc_files = qc_files,
                images = vapply(omicNormImageIds, function(id) omicNormImageShown(read(id), encoded), ""),
                labels = vapply(omicNormLabelIds, function(id) paste(read(id), collapse = " "), ""))
            record$images <- omicNormSha(slots$images)
            record$labels <- omicNormSha(slots$labels)
            # A field the step left as the previous step had it is held as "<unchanged>".
            for (field in c("history", "tab_status", "norm", "operations", "qc_files", "source_files")) {
                value <- record[[field]]
                if (identical(value, acc$previous[[field]])) record[[field]] <- "<unchanged>"
                acc$previous[[field]] <- value
            }
            acc$pca <- list()
            acc$labels <- list()
            acc$captures[[step]] <- record
            acc$slots[[step]] <- slots
        }
        ctx <- list(omic = omic, ruv_design = defaults$ruv_design, set = set, read = read, tab = tab, workflow = workflow, paths = paths, acc = acc,
            capture = capture, keep = function(name, value) acc$extra[[name]] <- value,
            flags = function() omicNormFlags(shiny::isolate(shiny::reactiveValuesToList(norm_data)), workflow$state_manager),
            closed = function() session$isClosed(),
            notes = function() {
                notes <- vapply(log$notes, function(note) paste0("[", note$type, "] ", guiEntryMask(note$message, root)), "")
                log$notes <- list()
                notes
            })
        for (step in names(steps)) steps[[step]](ctx)
    }))))
    list(captures = acc$captures, extra = acc$extra, choices = lapply(log$choices, as.character), slots = acc$slots,
        after = acc$after)
}

#' The export's session RDS and summary as the step left them.
omicNormExportRecord <- function(source_dir) {
    out <- list()
    latest <- list.files(source_dir, pattern = "_filtered_session_data_latest\\.rds$", full.names = TRUE)
    if (length(latest)) {
        session <- readRDS(latest[[1L]])
        out$rds_fields <- names(session)
        out$feature_counts <- vapply(names(session$feature_counts), function(assay) {
            counts <- session$feature_counts[[assay]]
            sprintf("%s: %s features, %s samples", assay, counts$features, counts$samples)
        }, "", USE.NAMES = FALSE)
        out$rds_values <- omicNormSha(guiEntryCanonical(session[setdiff(names(session),
            c("export_timestamp", "current_s4_object"))]))
        out$current_s4_object <- guiEntryDigest(session$current_s4_object)
    }
    summary <- list.files(source_dir, pattern = "_filtered_session_summary\\.txt$", full.names = TRUE)
    if (length(summary)) out$summary <- strsplit(guiEntryMask(readLines(summary[[1L]], warn = FALSE), source_dir), "\n")[[1L]]
    out
}

#' The steps of each scenario, by name.
omicNormScenarioSteps <- function(scenario) {
    run <- function(ctx, n, ...) {
        args <- list(...)
        # KIT-315: where the design radio's default is Skip (`none`), the legacy Automatic and Manual modes are reachable
        # only under the `legacy` design, as in the browser; the driver chooses it with the mode.
        if (identical(ctx$ruv_design, "none") && !is.null(args$ruv_mode) && !identical(args$ruv_mode, "skip")) args$ruv_design <- "legacy"
        # VAL-643 (3): lipid and metab pre-select groups_all_features, so their scenarios choose the design by the mode: the
        # Skip entry (`none`) for skip, `legacy` for Automatic and Manual. Transcriptomics is unchanged.
        if (ctx$omic %in% c("lipid", "metab") && !is.null(args$ruv_mode))
            args$ruv_design <- if (identical(args$ruv_mode, "skip")) "none" else "legacy"
        do.call(ctx$set, args)
        ctx$set(run_normalization = n)
    }
    switch(scenario,
        # RUV skip, ITSD off, cyclicloess: the tab entry's pre-QC, the export refused before the run,
        # the run, the correlation filter (0.5), the final QC plot, the export and the reset.
        skip = list(
            entry = function(ctx) {
                ctx$tab("norm")
                ctx$capture("entry")
            },
            export_refused = function(ctx) {
                ctx$set(export_session = 1L)
                ctx$capture("export_refused")
            },
            run = function(ctx) {
                run(ctx, 1L, apply_itsd = FALSE, norm_method = "cyclicloess", ruv_mode = "skip")
                ctx$capture("run")
            },
            correlation = function(ctx) {
                ctx$set(min_pearson_correlation_threshold = 0.5)
                ctx$set(apply_correlation_filter = 1L)
                ctx$capture("correlation")
            },
            final_plot = function(ctx) {
                value <- ctx$read("final_qc_plot")
                ctx$keep("final_plot", if (is.list(value) && !is.null(value$src)) "<plot>" else paste(value, collapse = " "))
                ctx$capture("final_plot")
            },
            export = function(ctx) {
                ctx$set(export_session = 2L)
                ctx$keep("export", omicNormExportRecord(ctx$paths$source_dir))
                ctx$capture("export")
            },
            reset = function(ctx) {
                ctx$set(reset_normalization = 1L)
                ctx$capture("reset")
            }),
        # RUV manual (k 2, 5%), a manual ITSD selection (IS_A in the first assay, IS_B in the
        # second), quantile; correlation skipped; reset.
        manual = list(
            run = function(ctx) {
                ctx$set(itsd_table_lcms_pos_rows_selected = 2L, itsd_table_gcms_rows_selected = 1L)
                run(ctx, 1L, apply_itsd = TRUE, norm_method = "quantile", ruv_mode = "manual", ruv_k = 2, ruv_percentage = 5)
                ctx$capture("run")
            },
            skip_correlation = function(ctx) {
                ctx$set(skip_correlation_filter = 1L)
                ctx$capture("skip_correlation")
            },
            reset = function(ctx) {
                ctx$set(reset_normalization = 1L)
                ctx$capture("reset")
            }),
        # RUV automatic, ITSD by the state's pattern (no manual selection), cyclicloess, with the first
        # assay's post-normalisation density figure removed before the composite (c); the final QC
        # plot; (c) the final PCA failing; (c) skip-correlation with the store commit failing.
        automatic = list(
            run = function(ctx) {
                ctx$acc$drop <- list(stage = "post_norm", file = "lcms_pos_post_norm_density.png")
                run(ctx, 1L, apply_itsd = TRUE, norm_method = "cyclicloess", ruv_mode = "automatic")
                ctx$acc$drop <- NULL
                ctx$capture("run")
            },
            final_plot = function(ctx) {
                value <- ctx$read("final_qc_plot")
                ctx$keep("final_plot", if (is.list(value) && !is.null(value$src)) "<plot>" else paste(value, collapse = " "))
                ctx$capture("final_plot")
            },
            final_plot_failing = function(ctx) {
                ctx$acc$fail <- "kit105: the final PCA is refused"
                ctx$set(shape_variable = "batch")
                value <- ctx$read("final_qc_plot")
                ctx$keep("final_plot_failing", if (is.list(value) && !is.null(value$src)) "<plot>" else paste(value, collapse = " "))
                ctx$acc$fail <- NULL
                ctx$capture("final_plot_failing")
            },
            # Last: the observer's error ends the session (shiny closes it), so what the tab held is
            # read when the commit is refused, and the bus and owner after.
            skip_correlation_failing = function(ctx) {
                held <- new.env(parent = emptyenv())
                testthat::local_mocked_bindings(commitWorkflowReferenceState = function(...) {
                    held$at_commit <- ctx$flags()
                    stop("kit105: the store commit is refused")
                }, .package = "MultiScholaR")
                held$errors <- character()
                withCallingHandlers(ctx$set(skip_correlation_filter = 1L), warning = function(w) {
                    if (grepl("kit105", conditionMessage(w), fixed = TRUE)) {
                        held$errors <- c(held$errors, conditionMessage(w))
                        invokeRestart("muffleWarning")
                    }
                })
                ctx$keep("skip_correlation_failing", list(at_commit = held$at_commit, errors = held$errors,
                    session_closed = ctx$closed(), history = as.character(ctx$workflow$state_manager$getHistory()),
                    tab_status = vapply(ctx$workflow$tab_status, as.character, ""), notes = ctx$notes()))
                # KIT-105 W4 (F105-02): the tab's flags after the refused commit, read by the F105-02 block only.
                ctx$acc$after <- ctx$flags()
            }))
}

# Each scenario runs once per omic in this file; the blocks that read it share the run.
omicNormRuns <- new.env(parent = emptyenv())

omicNormScenario <- function(omic, scenario) {
    key <- paste(omic, scenario)
    if (is.null(omicNormRuns[[key]])) {
        omicNormRuns[[key]] <- omicNormDrive(omic, omicNormScenarioSteps(scenario))
        if (!is.null(omicNormDumpPath())) {
            run <- omicNormRuns[[key]]
            omicNormDump(sprintf("omicNormFrozen[[\"%s\"]][[\"%s\"]]", omic, scenario), run[c("captures", "extra", "choices")])
            omicNormDump(sprintf("omicNormSlotsSeen[[\"%s\"]][[\"%s\"]]", omic, scenario), run$slots)
        }
    }
    omicNormRuns[[key]]
}

# The frozen captures, per omic and scenario (the dump's `omicNormFrozen` entries, pasted; its
# `omicNormSlotsSeen` entries are each step's full image and label slots, for reading only).
# OMIC_NORM_FROZEN_START
# 2026-12-25 (UX fix lane design, G3-07): these designs hold a batch and the approach selected does not use it, so 
# the Normalisation tab says so; only the `outputs` digests changed (run 51634229682, identical without the sentence; the longer sentence: run 51663012360).
omicNormFrozen <- list(lipid = list(), metab = list())

omicNormFrozen[["lipid"]][["skip"]] <- list(
    captures = list(
        entry = list(
            history = c("initial", "lipid_qc_complete"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = character(0),
            notes = character(0),
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "<NULL>",
                post_itsd_obj = "<NULL>", post_log2_obj = "<NULL>", post_norm_obj = "<NULL>",
                ruv_corrected_obj = "<NULL>", correlation_filtered_obj = "<NULL>"),
            operations = c(initial = "import", lipid_qc_complete = "legacy"),
            states = "18718ca7e8dc19cb278104f17e926b39a4fed1c3e4da6849abd58f74fb9ba00d",
            provenance = "e5742a3192359a1dcb99c39a6776d7dfc81dcd2ef7ef37d78336723d9722c711",
            normdata = "a1e8493f5e12162b1d94c08c2995c23fcdc9c9deece0d43cc697982c9c3975ec",
            images = "4bdea295ea0d47b6047c5361fe208faac892aab01215030b3fa2fb5bcbb46748",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "15dc7da97931d8a1398b2210c70d76b2402f57510f7d34c53352933f25eddf99",
            final_pca = list(),
            annotations = NULL,
            qc_files = c("gcms_pre_norm_correlation.png", "lcms_pos_pre_norm_correlation.png"),
            source_files = character(0)),
        export_refused = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = "[warning] Please complete normalisation before exporting session data.",
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "18718ca7e8dc19cb278104f17e926b39a4fed1c3e4da6849abd58f74fb9ba00d",
            provenance = "e5742a3192359a1dcb99c39a6776d7dfc81dcd2ef7ef37d78336723d9722c711",
            normdata = "a1e8493f5e12162b1d94c08c2995c23fcdc9c9deece0d43cc697982c9c3975ec",
            images = "4bdea295ea0d47b6047c5361fe208faac892aab01215030b3fa2fb5bcbb46748",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "15dc7da97931d8a1398b2210c70d76b2402f57510f7d34c53352933f25eddf99",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        run = list(
            history = c("initial", "lipid_qc_complete", "lipid_log2", "lipid_normalized"),
            tab_status = "<unchanged>",
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "ITSD normalisation skipped",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: cyclicloess )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "RUV-III skipped", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = "[message] Normalisation pipeline complete!",
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "lipid_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "lipid_log2", post_norm_obj = "lipid_normalized",
                ruv_corrected_obj = "lipid_normalized", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole"),
            states = "31025199f5c405d27d8c93889dd5d8b1f6fc57dde91dd0a6ec8e2ecd5d7176dc",
            provenance = "1c4d02c3ec56c2480974d25032a0f72277147eedc2412731f2fdbc705c1d995d",
            normdata = "a1e8493f5e12162b1d94c08c2995c23fcdc9c9deece0d43cc697982c9c3975ec",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "3d2d5c5130b32196e6893da041d7603b2ca971d8d52ebf7725463811475cb482",
            final_pca = list(
                list(
                    class = "LipidomicsAssayData",
                    state = "61456e6cb1d87bba7cd019525e3b6174b1a09b04e02b20dedabbe57f0f816dc8",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "fc7843d5a58a38dbf6712848c4a6869c68a19548dbc61be7d75c446c51e865c3")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "a) [5]", "b) [5]", "c) [5]", "d) [5]",
                "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]", "l) [5]", "m) [5]",
                "n) [5]", "o) [5]", "p) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_density.png",
                "lcms_pos_post_norm_pca.png", "lcms_pos_post_norm_rle.png",
                "lcms_pos_pre_norm_correlation.png", "lipidomics_composite_QC_figure.pdf",
                "lipidomics_composite_QC_figure.png", "lipidomics_composite_QC_figure.rds"),
            source_files = "<unchanged>"),
        correlation = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_log2", "lipid_normalized",
                "lipid_correlation_filtered"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "complete", differential_analysis = "locked"),
            log = c(
                "Applying correlation filter (threshold: 0.5 )", "Correlation filtering complete"),
            notes = c(
                "[default] Applying correlation filter...",
                "[message] Correlation filtering complete! Ready for differential abundance analysis."),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "TRUE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "lipid_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "lipid_log2", post_norm_obj = "lipid_normalized",
                ruv_corrected_obj = "lipid_normalized",
                correlation_filtered_obj = "lipid_correlation_filtered"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_correlation_filtered = "lipid_pearson_selection:whole"),
            states = "c92a31aee01598bc48101707760df6df0e6c4ea04b15544be69f1fada02b7874",
            provenance = "ba45865bdc8fc25c583cbabff4dc9531f0dfd540dfb6b2b120d1b677326a215e",
            normdata = "b90ac22ef2936d4e91b22b73b14fb49b69e0174f5e897117c525e4004d2fbe9c",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "36dff7b290e84ade611cf7fb6c005c9b1f3a664478ed708053a9721abc5f3c99",
            final_pca = list(
                list(
                    class = "LipidomicsAssayData",
                    state = "61456e6cb1d87bba7cd019525e3b6174b1a09b04e02b20dedabbe57f0f816dc8",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "fc7843d5a58a38dbf6712848c4a6869c68a19548dbc61be7d75c446c51e865c3")),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        final_plot = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "c92a31aee01598bc48101707760df6df0e6c4ea04b15544be69f1fada02b7874",
            provenance = "ba45865bdc8fc25c583cbabff4dc9531f0dfd540dfb6b2b120d1b677326a215e",
            normdata = "b90ac22ef2936d4e91b22b73b14fb49b69e0174f5e897117c525e4004d2fbe9c",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "36dff7b290e84ade611cf7fb6c005c9b1f3a664478ed708053a9721abc5f3c99",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        export = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = c(
                "Exported comprehensive session data to: <ROOT>/source/lipid_filtered_session_data_<TIME>.rds",
                "Exported the complete session to: <ROOT>/source/filtered_session_<TIME>_native-export-<HEX>.msdia.tar"),
            notes = "[message] Session data exported successfully!\nSaved as: lipid_filtered_session_data_<TIME>.rds\nSee summary file for details.",
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "c92a31aee01598bc48101707760df6df0e6c4ea04b15544be69f1fada02b7874",
            provenance = "ba45865bdc8fc25c583cbabff4dc9531f0dfd540dfb6b2b120d1b677326a215e",
            normdata = "b90ac22ef2936d4e91b22b73b14fb49b69e0174f5e897117c525e4004d2fbe9c",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "5ae49928699c8862c11ed36f40e095d0714f8d861381b03746403970ccc614fd",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = c(
                "export_complete_dia-export-<HEX>.json",
                "filtered_session_<TIME>_native-export-<HEX>.msdia.tar", "filtered_session_latest.json",
                "lipid_filtered_session_archive_pair.json", "lipid_filtered_session_data_<TIME>.rds",
                "lipid_filtered_session_data_latest.rds", "lipid_filtered_session_summary.txt",
                "lipid_qc_params.RDS", "native_export_complete_native-export-<HEX>.json",
                "session_project_id.txt")),
        reset = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_log2", "lipid_normalized",
                "lipid_correlation_filtered", "lipid_reset"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = "Reset to pre-normalisation state",
            notes = "[message] Reset to pre-normalisation state",
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "lipid_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "lipid_log2", post_norm_obj = "<NULL>",
                ruv_corrected_obj = "<NULL>", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_correlation_filtered = "lipid_pearson_selection:whole",
                lipid_reset = "lipid_reset:whole"),
            states = "6260d1a2ec7d90fc81215f989130f624f31bb7e802e2ef5fc47c50c456ac23bb",
            provenance = "500c67aaa28baaaeaac90edc8a839cb6d3c0a342cd94f8d7a4003e56013b1ced",
            normdata = "b90ac22ef2936d4e91b22b73b14fb49b69e0174f5e897117c525e4004d2fbe9c",
            images = "4eeaa4b2135eb0e355cae6eafeb3f36ba0b5ea135dde98572a5317dc08db6fbb",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "d802ba82908fffde6435509ced9aa171587f6ad4f7bb2d882dac5de3c39edcc6",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(
        final_plot = "<plot>",
        export = list(
            rds_fields = c(
                "r6_current_state_name", "current_s4_object", "contrasts_tbl", "design_matrix", "config_list",
                "itsd_selections", "ruv_optimization_results", "correlation_results", "assay_names",
                "export_timestamp", "omic_type", "experiment_label", "normalization_method", "ruv_mode",
                "itsd_applied", "itsd_aggregation", "log_offset", "correlation_threshold",
                "ruv_grouping_variable", "feature_counts", "lipid_counts", "qc_params",
                "normalization_complete", "ruv_complete", "correlation_filtering_complete"),
            feature_counts = c("LCMS_Pos: 14 features, 4 samples", "GCMS: 14 features, 4 samples"),
            rds_values = "81956a6011619f17805cbbfd09db887ab5ba8ec7ddbd32bfdc9e29c20b86715b",
            current_s4_object = "61456e6cb1d87bba7cd019525e3b6174b1a09b04e02b20dedabbe57f0f816dc8",
            summary = c(
                "Lipidomics Normalised Session Data Export Summary",
                "===================================================", "", "Export Timestamp: <TIME>",
                "Session File: lipid_filtered_session_data_<TIME>.rds", "", "Data Summary:",
                "  LCMS_Pos: 14 features, 4 samples", "  GCMS: 14 features, 4 samples", "",
                "Normalisation Parameters:", "- Method: cyclicloess", "- ITSD applied: No",
                "- ITSD aggregation: N/A", "- Log2 offset: 0", "- RUV mode: skip",
                "- RUV grouping variable: group", "- Correlation threshold: 0.5", "",
                "RUV Optimisation Results (per-assay):", "  (RUV skipped or not applied)", "", "Contrasts:",
                "KO_vs_WT", "", "This data is ready for differential abundance analysis.",
                "Use 'Load Filtered Session' in the Differential abundance tab to import."))),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))

omicNormFrozen[["metab"]][["skip"]] <- list(
    captures = list(
        entry = list(
            history = c("initial", "metab_qc_complete"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = character(0),
            notes = character(0),
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "<NULL>",
                post_itsd_obj = "<NULL>", post_log2_obj = "<NULL>", post_norm_obj = "<NULL>",
                ruv_corrected_obj = "<NULL>", correlation_filtered_obj = "<NULL>"),
            operations = c(initial = "import", metab_qc_complete = "legacy"),
            states = "ae77f074a695bb53081b733e93d8f4192000ed74f1ae3eb7ac862b19b1ff3855",
            provenance = "206b5b584d03d53aedd4c17c18c117f3c4987d73e0d10667ac39d7c4860a9e8a",
            normdata = "ca1f0c4aeca22e0dd27fbea0183feb769fa43a36f40a40846f46eecefac62a7d",
            images = "4bdea295ea0d47b6047c5361fe208faac892aab01215030b3fa2fb5bcbb46748",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "15dc7da97931d8a1398b2210c70d76b2402f57510f7d34c53352933f25eddf99",
            final_pca = list(),
            annotations = NULL,
            qc_files = c("gcms_pre_norm_correlation.png", "lcms_pos_pre_norm_correlation.png"),
            source_files = character(0)),
        export_refused = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = "[warning] Please complete normalisation before exporting session data.",
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "ae77f074a695bb53081b733e93d8f4192000ed74f1ae3eb7ac862b19b1ff3855",
            provenance = "206b5b584d03d53aedd4c17c18c117f3c4987d73e0d10667ac39d7c4860a9e8a",
            normdata = "ca1f0c4aeca22e0dd27fbea0183feb769fa43a36f40a40846f46eecefac62a7d",
            images = "4bdea295ea0d47b6047c5361fe208faac892aab01215030b3fa2fb5bcbb46748",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "15dc7da97931d8a1398b2210c70d76b2402f57510f7d34c53352933f25eddf99",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        run = list(
            history = c("initial", "metab_qc_complete", "metab_log2", "metab_normalized"),
            tab_status = "<unchanged>",
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "ITSD normalisation skipped",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: cyclicloess )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "RUV-III skipped", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = "[message] Normalisation pipeline complete!",
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "metab_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "metab_log2", post_norm_obj = "metab_normalized",
                ruv_corrected_obj = "metab_normalized", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole"),
            states = "88ae8a7dfb4884bf1cdb1e75ab7eae65def800bddd17cb42aff7d5b194aadd26",
            provenance = "b83aa0453217ba4978b8cc24ec868daf2c6f67a455e5923a1029f392a1475432",
            normdata = "ca1f0c4aeca22e0dd27fbea0183feb769fa43a36f40a40846f46eecefac62a7d",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "67ee3f4917b71e8f9f0dd4f0a86eac1874b255a6fc1defc411fb544c2e7697bf",
            final_pca = list(
                list(
                    class = "MetaboliteAssayData",
                    state = "9ddd450e5ad72255e7158ae822cfed9374a61d4831e7b77abd487d3c248b4e37",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "fc7843d5a58a38dbf6712848c4a6869c68a19548dbc61be7d75c446c51e865c3")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "a) [5]", "b) [5]", "c) [5]", "d) [5]",
                "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]", "l) [5]", "m) [5]",
                "n) [5]", "o) [5]", "p) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_density.png",
                "lcms_pos_post_norm_pca.png", "lcms_pos_post_norm_rle.png",
                "lcms_pos_pre_norm_correlation.png", "metabolomics_composite_QC_figure.pdf",
                "metabolomics_composite_QC_figure.png", "metabolomics_composite_QC_figure.rds"),
            source_files = "<unchanged>"),
        correlation = list(
            history = c(
                "initial", "metab_qc_complete", "metab_log2", "metab_normalized",
                "metab_correlation_filtered"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "complete", differential_analysis = "locked"),
            log = c(
                "Applying correlation filter (threshold: 0.5 )", "Correlation filtering complete"),
            notes = c(
                "[default] Applying correlation filter...",
                "[message] Correlation filtering complete! Ready for differential abundance analysis."),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "TRUE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "metab_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "metab_log2", post_norm_obj = "metab_normalized",
                ruv_corrected_obj = "metab_normalized",
                correlation_filtered_obj = "metab_correlation_filtered"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_correlation_filtered = "metab_pearson_selection:whole"),
            states = "0276c3872e8663bda7d88702701f7dbd41bb36b034189cc7652f356e8a9ceae6",
            provenance = "acf4a0c1cfe0ac3b6aa73e3f681e4c8eb9dcfe3a468611974805d073295c59b6",
            normdata = "4b0dea10b7acc65c43d560580b2cfbce4827a2d280afc5f527a06956115b41a2",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "36dff7b290e84ade611cf7fb6c005c9b1f3a664478ed708053a9721abc5f3c99",
            final_pca = list(
                list(
                    class = "MetaboliteAssayData",
                    state = "9ddd450e5ad72255e7158ae822cfed9374a61d4831e7b77abd487d3c248b4e37",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "fc7843d5a58a38dbf6712848c4a6869c68a19548dbc61be7d75c446c51e865c3")),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        final_plot = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "0276c3872e8663bda7d88702701f7dbd41bb36b034189cc7652f356e8a9ceae6",
            provenance = "acf4a0c1cfe0ac3b6aa73e3f681e4c8eb9dcfe3a468611974805d073295c59b6",
            normdata = "4b0dea10b7acc65c43d560580b2cfbce4827a2d280afc5f527a06956115b41a2",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "36dff7b290e84ade611cf7fb6c005c9b1f3a664478ed708053a9721abc5f3c99",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        export = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = c(
                "Exported comprehensive session data to: <ROOT>/source/metab_filtered_session_data_<TIME>.rds",
                "Exported the complete session to: <ROOT>/source/filtered_session_<TIME>_native-export-<HEX>.msdia.tar"),
            notes = "[message] Session data exported successfully!\nSaved as: metab_filtered_session_data_<TIME>.rds\nSee summary file for details.",
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "0276c3872e8663bda7d88702701f7dbd41bb36b034189cc7652f356e8a9ceae6",
            provenance = "acf4a0c1cfe0ac3b6aa73e3f681e4c8eb9dcfe3a468611974805d073295c59b6",
            normdata = "4b0dea10b7acc65c43d560580b2cfbce4827a2d280afc5f527a06956115b41a2",
            images = "b52ce8c03954a0f4935a23111e6053b47802d0f77b0c9918c9ee4f6cd7ba642f",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "1432558661490626d9956905d9930a542e3ea52741847af3fa313af6b4999861",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = c(
                "export_complete_dia-export-<HEX>.json",
                "filtered_session_<TIME>_native-export-<HEX>.msdia.tar", "filtered_session_latest.json",
                "metab_filtered_session_archive_pair.json", "metab_filtered_session_data_<TIME>.rds",
                "metab_filtered_session_data_latest.rds", "metab_filtered_session_summary.txt",
                "metab_qc_params.RDS", "native_export_complete_native-export-<HEX>.json",
                "session_project_id.txt")),
        reset = list(
            history = c(
                "initial", "metab_qc_complete", "metab_log2", "metab_normalized",
                "metab_correlation_filtered", "metab_reset"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = "Reset to pre-normalisation state",
            notes = "[message] Reset to pre-normalisation state",
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "TRUE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "metab_qc_complete",
                post_itsd_obj = "<NULL>", post_log2_obj = "metab_log2", post_norm_obj = "<NULL>",
                ruv_corrected_obj = "<NULL>", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_correlation_filtered = "metab_pearson_selection:whole",
                metab_reset = "metab_reset:whole"),
            states = "56ae7e9a2daf2a48e07625a7954894db060bc6dcf8ca1af824b2a0db4783b64a",
            provenance = "898330c876eeee1ca893209e56a87d1e84f489031b1e422819a1738633278c8f",
            normdata = "4b0dea10b7acc65c43d560580b2cfbce4827a2d280afc5f527a06956115b41a2",
            images = "4eeaa4b2135eb0e355cae6eafeb3f36ba0b5ea135dde98572a5317dc08db6fbb",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "aa28b4aa74260ccf6a61e670018c98e57b37a9fe04315e46d08e35e9ca21e259",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(
        final_plot = "<plot>",
        export = list(
            rds_fields = c(
                "r6_current_state_name", "current_s4_object", "contrasts_tbl", "design_matrix", "config_list",
                "itsd_selections", "ruv_optimization_results", "correlation_results", "assay_names",
                "export_timestamp", "omic_type", "experiment_label", "normalization_method", "ruv_mode",
                "itsd_applied", "itsd_aggregation", "log_offset", "correlation_threshold",
                "ruv_grouping_variable", "feature_counts", "metabolite_counts", "qc_params",
                "normalization_complete", "ruv_complete", "correlation_filtering_complete"),
            feature_counts = c("LCMS_Pos: 14 features, 4 samples", "GCMS: 14 features, 4 samples"),
            rds_values = "a90028aa4d8b789d1eb8df0bf7638230a28097c9a3114f042c3c38f4c73d7a91",
            current_s4_object = "9ddd450e5ad72255e7158ae822cfed9374a61d4831e7b77abd487d3c248b4e37",
            summary = c(
                "Metabolomics Normalised Session Data Export Summary",
                "===================================================", "", "Export Timestamp: <TIME>",
                "Session File: metab_filtered_session_data_<TIME>.rds", "", "Data Summary:",
                "  LCMS_Pos: 14 features, 4 samples", "  GCMS: 14 features, 4 samples", "",
                "Normalisation Parameters:", "- Method: cyclicloess", "- ITSD applied: No",
                "- ITSD aggregation: N/A", "- Log2 offset: 0", "- RUV mode: skip",
                "- RUV grouping variable: group", "- Correlation threshold: 0.5", "",
                "RUV Optimisation Results (per-assay):", "  (RUV skipped or not applied)", "", "Contrasts:",
                "KO_vs_WT", "", "This data is ready for differential abundance analysis.",
                "Use 'Load Filtered Session' in the Differential abundance tab to import."))),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))

omicNormFrozen[["lipid"]][["manual"]] <- list(
    captures = list(
        run = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
                "lipid_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "Applying ITSD normalisation (aggregation: median )",
                "Assay LCMS_Pos : 1 ITSD features selected", "Assay GCMS : 1 ITSD features selected",
                "ITSD normalisation complete", "Internal standards used per assay: LCMS_Pos 1; GCMS 1",
                "ITSD, assay LCMS_Pos: 1 rows used as internal standards, then removed: IS_A (lipid_id IS_A)",
                "ITSD, assay GCMS: 1 rows used as internal standards, then removed: IS_B (lipid_id IS_B)",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: quantile )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "Running RUV-III (mode: manual )",
                "RUV finished. Unwanted factors removed per assay: LCMS_Pos = 2, GCMS = 2",
                "RUV-III not applied: no assay could be corrected (see the warnings above); the data continue without RUV",
                "RUV QC plots generated", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = c(
                "[message] Internal-standard normalisation used 1 (LCMS_Pos) and 1 (GCMS) rows as internal standards and removed them; the log names them.",
                "[message] Normalisation pipeline complete!"),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "lipid_qc_complete", post_itsd_obj = "lipid_itsd_norm",
                post_log2_obj = "lipid_log2", post_norm_obj = "lipid_normalized",
                ruv_corrected_obj = "lipid_ruv_corrected", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy",
                lipid_itsd_norm = "lipid_itsd_normalisation:whole", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_ruv_corrected = "lipid_ruv:whole"),
            states = "4b6da3b69230309d59b92983e80bcbe854db5f5c47fba6d742d20e23d4d19ed4",
            provenance = "6650de0e6f43b41dc963f62287cb18b52d3401a1215c6f4d56ef6fffbf1f3206",
            normdata = "d73553f170cf0ca694467a4ff6e7a214cd714c4e50778c6182bb0b4964d8070e",
            images = "7066c7615f45de6a6ebf853998448f99d1f939f1a9f75acb65fd14094092028c",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "40b4ee8ab2d19595fb5281ccf5aad8a9f3c6feb3b7530c3ec36e41fc06e1d4ab",
            final_pca = list(
                list(
                    class = "LipidomicsAssayData",
                    state = "3586083c9fc2eab6fe11208b9c7da2560ffd49f0f19c996d7e085ddf254157f7",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "faf63c5884dfed553d1ebbf293ec41068d0ca6b479671cf91edcb8806ad35bb3")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "RUV-Corrected [6]", "a) [5]", "b) [5]",
                "c) [5]", "d) [5]", "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]",
                "l) [5]", "m) [5]", "n) [5]", "o) [5]", "p) [5]", "q) [5]", "r) [5]", "s) [5]", "t) [5]",
                "u) [5]", "v) [5]", "w) [5]", "x) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "gcms_ruv_corrected_correlation.png", "gcms_ruv_corrected_density.png",
                "gcms_ruv_corrected_pca.png", "gcms_ruv_corrected_rle.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_density.png",
                "lcms_pos_post_norm_pca.png", "lcms_pos_post_norm_rle.png",
                "lcms_pos_pre_norm_correlation.png", "lcms_pos_ruv_corrected_correlation.png",
                "lcms_pos_ruv_corrected_density.png", "lcms_pos_ruv_corrected_pca.png",
                "lcms_pos_ruv_corrected_rle.png", "lipidomics_composite_QC_figure.pdf",
                "lipidomics_composite_QC_figure.png", "lipidomics_composite_QC_figure.rds"),
            source_files = character(0)),
        skip_correlation = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
                "lipid_ruv_corrected", "lipid_norm_complete"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "complete", differential_analysis = "locked"),
            log = "Correlation filtering skipped - ready for differential abundance analysis",
            notes = "[message] Normalisation complete. Next: open the differential analysis tab.",
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "TRUE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "lipid_qc_complete", post_itsd_obj = "lipid_itsd_norm",
                post_log2_obj = "lipid_log2", post_norm_obj = "lipid_normalized",
                ruv_corrected_obj = "lipid_ruv_corrected", correlation_filtered_obj = "lipid_ruv_corrected"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy",
                lipid_itsd_norm = "lipid_itsd_normalisation:whole", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_ruv_corrected = "lipid_ruv:whole", lipid_norm_complete = "lipid_norm_complete:whole"),
            states = "ac6c2911efa3f5e4fdd9dc0bf01868fbd89dca147a1154ac4f3cc3d72433d0c0",
            provenance = "a0e5a9c1c10db5cd21c5f3882d5ceb0a5e124cbdd6155388d9e69c96f7db0483",
            normdata = "d73553f170cf0ca694467a4ff6e7a214cd714c4e50778c6182bb0b4964d8070e",
            images = "7066c7615f45de6a6ebf853998448f99d1f939f1a9f75acb65fd14094092028c",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "e7dc72debc7a93bf6a12661197ac053976a02c151844fdbc8b301b220f55e333",
            final_pca = list(
                list(
                    class = "LipidomicsAssayData",
                    state = "3586083c9fc2eab6fe11208b9c7da2560ffd49f0f19c996d7e085ddf254157f7",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "faf63c5884dfed553d1ebbf293ec41068d0ca6b479671cf91edcb8806ad35bb3")),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        reset = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
                "lipid_ruv_corrected", "lipid_norm_complete", "lipid_reset"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = "Reset to pre-normalisation state",
            notes = "[message] Reset to pre-normalisation state",
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "lipid_qc_complete", post_itsd_obj = "lipid_itsd_norm",
                post_log2_obj = "lipid_log2", post_norm_obj = "<NULL>", ruv_corrected_obj = "<NULL>",
                correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy",
                lipid_itsd_norm = "lipid_itsd_normalisation:whole", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_ruv_corrected = "lipid_ruv:whole", lipid_norm_complete = "lipid_norm_complete:whole",
                lipid_reset = "lipid_reset:whole"),
            states = "970e63b8fad261c22d06bfb55036b03af1301eb1dac6ef6fad94caa9b4d3de60",
            provenance = "350b69e35b8afbf07aa213294e1bf1059f8cd17a6d1caf6cef589f3b74fdfbd6",
            normdata = "a1e8493f5e12162b1d94c08c2995c23fcdc9c9deece0d43cc697982c9c3975ec",
            images = "463b26d2387a6e293bcb17513f29040557c6da6ddfe32d9475ff15fa61efe995",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "496de081f32bf64b209832efb6ee7499eb3c4a73566686bcd91f2017ff56fc16",
            final_pca = list(),
            annotations = c("No data [6]", "No data [6]"),
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))

omicNormFrozen[["metab"]][["manual"]] <- list(
    captures = list(
        run = list(
            history = c(
                "initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
                "metab_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "Applying ITSD normalisation (aggregation: median )",
                "Assay LCMS_Pos : 1 ITSD features selected", "Assay GCMS : 1 ITSD features selected",
                "ITSD normalisation complete", "Internal standards used per assay: LCMS_Pos 1; GCMS 1",
                "ITSD, assay LCMS_Pos: 1 rows used as internal standards, then removed: IS_A (database_identifier IS_A)",
                "ITSD, assay GCMS: 1 rows used as internal standards, then removed: IS_B (database_identifier IS_B)",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: quantile )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "Running RUV-III (mode: manual )",
                "RUV finished. Unwanted factors removed per assay: LCMS_Pos = 2, GCMS = 2",
                "RUV-III not applied: no assay could be corrected (see the warnings above); the data continue without RUV",
                "RUV QC plots generated", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = c(
                "[message] Internal-standard normalisation used 1 (LCMS_Pos) and 1 (GCMS) rows as internal standards and removed them; the log names them.",
                "[message] Normalisation pipeline complete!"),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "metab_qc_complete", post_itsd_obj = "metab_itsd_norm",
                post_log2_obj = "metab_log2", post_norm_obj = "metab_normalized",
                ruv_corrected_obj = "metab_ruv_corrected", correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy",
                metab_itsd_norm = "metab_itsd_normalisation:whole", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_ruv_corrected = "metab_ruv:whole"),
            states = "2d2e38f6012d3fafc24d82c4d2be212e3f37f93451ca8fdf81d09da3c86178d7",
            provenance = "a7eb2bf3db659e222ecf6386b048e5c4bd0d93c91e90b7b8492e253d56761655",
            normdata = "6b1b9c5dcdc5e0469b79aed84a3e0a6dfd8ba98b9a936a9a33e23be4889180b0",
            images = "7066c7615f45de6a6ebf853998448f99d1f939f1a9f75acb65fd14094092028c",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "f079d1ee110f57292413c7948893759a2246be0b35e54ac1988c1836ae48b381",
            final_pca = list(
                list(
                    class = "MetaboliteAssayData",
                    state = "2df61485a2829452979720fb320007d95bc0713fe0b391eadc15cb311362e061",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "faf63c5884dfed553d1ebbf293ec41068d0ca6b479671cf91edcb8806ad35bb3")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "RUV-Corrected [6]", "a) [5]", "b) [5]",
                "c) [5]", "d) [5]", "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]",
                "l) [5]", "m) [5]", "n) [5]", "o) [5]", "p) [5]", "q) [5]", "r) [5]", "s) [5]", "t) [5]",
                "u) [5]", "v) [5]", "w) [5]", "x) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "gcms_ruv_corrected_correlation.png", "gcms_ruv_corrected_density.png",
                "gcms_ruv_corrected_pca.png", "gcms_ruv_corrected_rle.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_density.png",
                "lcms_pos_post_norm_pca.png", "lcms_pos_post_norm_rle.png",
                "lcms_pos_pre_norm_correlation.png", "lcms_pos_ruv_corrected_correlation.png",
                "lcms_pos_ruv_corrected_density.png", "lcms_pos_ruv_corrected_pca.png",
                "lcms_pos_ruv_corrected_rle.png", "metabolomics_composite_QC_figure.pdf",
                "metabolomics_composite_QC_figure.png", "metabolomics_composite_QC_figure.rds"),
            source_files = character(0)),
        skip_correlation = list(
            history = c(
                "initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
                "metab_ruv_corrected", "metab_norm_complete"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "complete", differential_analysis = "locked"),
            log = "Correlation filtering skipped - ready for differential abundance analysis",
            notes = "[message] Normalisation complete. Next: open the differential analysis tab.",
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "TRUE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "metab_qc_complete", post_itsd_obj = "metab_itsd_norm",
                post_log2_obj = "metab_log2", post_norm_obj = "metab_normalized",
                ruv_corrected_obj = "metab_ruv_corrected", correlation_filtered_obj = "metab_ruv_corrected"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy",
                metab_itsd_norm = "metab_itsd_normalisation:whole", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_ruv_corrected = "metab_ruv:whole", metab_norm_complete = "metab_norm_complete:whole"),
            states = "0527a0ad99f6485d1ad46f8c4c75fd161cb5d846ab98dbd97947bc780d45d024",
            provenance = "45a0ab35417ac36075904444ab73c4d39993f8d6c1b9e28c4cb6ea0c9d6075cd",
            normdata = "6b1b9c5dcdc5e0469b79aed84a3e0a6dfd8ba98b9a936a9a33e23be4889180b0",
            images = "7066c7615f45de6a6ebf853998448f99d1f939f1a9f75acb65fd14094092028c",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "be1689e452c6e535c8d10a87f900debbec4a6af9e0744e89434084f23793dcec",
            final_pca = list(
                list(
                    class = "MetaboliteAssayData",
                    state = "2df61485a2829452979720fb320007d95bc0713fe0b391eadc15cb311362e061",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "faf63c5884dfed553d1ebbf293ec41068d0ca6b479671cf91edcb8806ad35bb3")),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        reset = list(
            history = c(
                "initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
                "metab_ruv_corrected", "metab_norm_complete", "metab_reset"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = "Reset to pre-normalisation state",
            notes = "[message] Reset to pre-normalisation state",
            norm = c(
                normalization_complete = "FALSE", ruv_complete = "FALSE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "LCMS_Pos=2;GCMS=1",
                post_filter_obj = "metab_qc_complete", post_itsd_obj = "metab_itsd_norm",
                post_log2_obj = "metab_log2", post_norm_obj = "<NULL>", ruv_corrected_obj = "<NULL>",
                correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy",
                metab_itsd_norm = "metab_itsd_normalisation:whole", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_ruv_corrected = "metab_ruv:whole", metab_norm_complete = "metab_norm_complete:whole",
                metab_reset = "metab_reset:whole"),
            states = "fd41081265fcca6f1b01acbf6808be5042dd8d10c7cec6aa62f8ad54a3f3eb04",
            provenance = "9d3f1e7f3ff9d556d55bc6deb25a0faf3f72f5310f22edf7016d879a396e328b",
            normdata = "ca1f0c4aeca22e0dd27fbea0183feb769fa43a36f40a40846f46eecefac62a7d",
            images = "463b26d2387a6e293bcb17513f29040557c6da6ddfe32d9475ff15fa61efe995",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "692622bbb07b66da5e2b5853b52c1cc193e679da755a65e883a3f0b0695f0812",
            final_pca = list(),
            annotations = c("No data [6]", "No data [6]"),
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))

omicNormFrozen[["lipid"]][["automatic"]] <- list(
    captures = list(
        run = list(
            history = c(
                "initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
                "lipid_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "Applying ITSD normalisation (aggregation: median )",
                "ITSD normalisation complete", "Internal standards used per assay: LCMS_Pos 2; GCMS 2",
                "ITSD, assay LCMS_Pos: 2 rows used as internal standards, then removed: IS_A (lipid_id IS_A); IS_B (lipid_id IS_B)",
                "ITSD, assay GCMS: 2 rows used as internal standards, then removed: IS_A (lipid_id IS_A); IS_B (lipid_id IS_B)",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: cyclicloess )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "Running RUV-III (mode: automatic )",
                "RUV finished. Unwanted factors removed per assay: LCMS_Pos = 1, GCMS = 2",
                "RUV-III not applied: no assay could be corrected (see the warnings above); the data continue without RUV",
                "RUV QC plots generated", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = c(
                "[message] Internal-standard normalisation used 2 (LCMS_Pos) and 2 (GCMS) rows as internal standards and removed them; the log names them.",
                "[message] Normalisation pipeline complete!"),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "lipid_qc_complete",
                post_itsd_obj = "lipid_itsd_norm", post_log2_obj = "lipid_log2",
                post_norm_obj = "lipid_normalized", ruv_corrected_obj = "lipid_ruv_corrected",
                correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", lipid_qc_complete = "legacy",
                lipid_itsd_norm = "lipid_itsd_normalisation:whole", lipid_log2 = "lipid_log2:partitioned",
                lipid_normalized = "lipid_between_sample_normalisation:whole",
                lipid_ruv_corrected = "lipid_ruv:whole"),
            states = "5e9bf639c8c496b222e6b3bfe716b42b426035166ee459d52a92730e04360200",
            provenance = "fd5c98bdd5c54eb41207bc6eafe401b726c64ee6979abb410cb1b86052c7b166",
            normdata = "b2502fa3988a015890ef4adc797513da5d000e55d29c5edb15068f6ebdd557ac",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "42278934c05c94e2f62a7b33b32faf1564192e48271a85f5b62ad14fd06314ac",
            final_pca = list(
                list(
                    class = "LipidomicsAssayData",
                    state = "90ac00f16b1aea04b8b6d6ddd25239e5d5067afada0fe9854ffd5c005ac81b42",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "22e285f329be62ec4b9ada0406dbda317f9256969517541d2ca413946ddcab09")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "RUV-Corrected [6]", "a) [5]", "b) [5]",
                "c) [5]", "d) [5]", "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]",
                "l) [5]", "m) [5]", "n) [5]", "o) [5]", "p) [5]", "q) [5]", "r) [5]", "s) [5]", "t) [5]",
                "u) [5]", "v) [5]", "w) [5]", "x) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "gcms_ruv_corrected_correlation.png", "gcms_ruv_corrected_density.png",
                "gcms_ruv_corrected_pca.png", "gcms_ruv_corrected_rle.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_pca.png",
                "lcms_pos_post_norm_rle.png", "lcms_pos_pre_norm_correlation.png",
                "lcms_pos_ruv_corrected_correlation.png", "lcms_pos_ruv_corrected_density.png",
                "lcms_pos_ruv_corrected_pca.png", "lcms_pos_ruv_corrected_rle.png",
                "lipidomics_composite_QC_figure.pdf", "lipidomics_composite_QC_figure.png",
                "lipidomics_composite_QC_figure.rds"),
            source_files = character(0)),
        final_plot = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "5e9bf639c8c496b222e6b3bfe716b42b426035166ee459d52a92730e04360200",
            provenance = "fd5c98bdd5c54eb41207bc6eafe401b726c64ee6979abb410cb1b86052c7b166",
            normdata = "b2502fa3988a015890ef4adc797513da5d000e55d29c5edb15068f6ebdd557ac",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "42278934c05c94e2f62a7b33b32faf1564192e48271a85f5b62ad14fd06314ac",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        final_plot_failing = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "5e9bf639c8c496b222e6b3bfe716b42b426035166ee459d52a92730e04360200",
            provenance = "fd5c98bdd5c54eb41207bc6eafe401b726c64ee6979abb410cb1b86052c7b166",
            normdata = "b2502fa3988a015890ef4adc797513da5d000e55d29c5edb15068f6ebdd557ac",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "42278934c05c94e2f62a7b33b32faf1564192e48271a85f5b62ad14fd06314ac",
            final_pca = list(),
            annotations = "Error: kit105: the final PCA is refused [4]",
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(
        final_plot = "<plot>",
        final_plot_failing = "<plot>",
        skip_correlation_failing = list(
            at_commit = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "TRUE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "lipid_qc_complete",
                post_itsd_obj = "lipid_itsd_norm", post_log2_obj = "lipid_log2",
                post_norm_obj = "lipid_normalized", ruv_corrected_obj = "lipid_ruv_corrected",
                correlation_filtered_obj = "lipid_ruv_corrected"),
            errors = character(0),
            session_closed = FALSE,
            history = c(
                "initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
                "lipid_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            notes = "[error] Error: kit105: the store commit is refused")),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))

omicNormFrozen[["metab"]][["automatic"]] <- list(
    captures = list(
        run = list(
            history = c(
                "initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
                "metab_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            log = c(
                "Starting normalisation pipeline...", "Post-filtering state captured",
                "Pre-normalisation QC plots generated", "Applying ITSD normalisation (aggregation: median )",
                "ITSD normalisation complete", "Internal standards used per assay: LCMS_Pos 2; GCMS 2",
                "ITSD, assay LCMS_Pos: 2 rows used as internal standards, then removed: IS_A (database_identifier IS_A); IS_B (database_identifier IS_B)",
                "ITSD, assay GCMS: 2 rows used as internal standards, then removed: IS_A (database_identifier IS_A); IS_B (database_identifier IS_B)",
                "Applying log2 transformation", "Log2 transformation complete",
                "Log2 step: values set to missing (0 or below; not finite): LCMS_Pos 0 non-positive, 0 non-finite; GCMS 0 non-positive, 0 non-finite",
                "Applying between-sample normalisation (method: cyclicloess )",
                "Between-sample normalisation complete", "Post-normalisation QC plots generated",
                "Running RUV-III (mode: automatic )",
                "RUV finished. Unwanted factors removed per assay: LCMS_Pos = 1, GCMS = 2",
                "RUV-III not applied: no assay could be corrected (see the warnings above); the data continue without RUV",
                "RUV QC plots generated", "Generating composite QC figure...",
                "Composite QC figure saved to: <ROOT>/qc/composite_QC_figure",
                "Normalisation pipeline complete!"),
            notes = c(
                "[message] Internal-standard normalisation used 2 (LCMS_Pos) and 2 (GCMS) rows as internal standards and removed them; the log names them.",
                "[message] Normalisation pipeline complete!"),
            norm = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "metab_qc_complete",
                post_itsd_obj = "metab_itsd_norm", post_log2_obj = "metab_log2",
                post_norm_obj = "metab_normalized", ruv_corrected_obj = "metab_ruv_corrected",
                correlation_filtered_obj = "<NULL>"),
            operations = c(
                initial = "import", metab_qc_complete = "legacy",
                metab_itsd_norm = "metab_itsd_normalisation:whole", metab_log2 = "metab_log2:partitioned",
                metab_normalized = "metab_between_sample_normalisation:whole",
                metab_ruv_corrected = "metab_ruv:whole"),
            states = "706a759f462a32a350b711bbf446c15879607eb99655fb30b4c3a94246c3b72d",
            provenance = "fa9e1c02566170a453a8a6a509b2144d044549eda8766854e1866e7e44e41a3a",
            normdata = "260bfecdd01ac4fb72a07ca8fdd80bc9591bf1f371010c75110d292c5e16f754",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "555472a725b499a86c122e0e74576e6d6b5df270660109536a095af6a52522c3",
            final_pca = list(
                list(
                    class = "MetaboliteAssayData",
                    state = "cc4cbc39c9d8594d039c228c567b08446c19ce78c8bb687673df2a4ec955ba8d",
                    grouping_variable = "group",
                    shape_variable = "group",
                    title = "Final QC - PCA",
                    data = "22e285f329be62ec4b9ada0406dbda317f9256969517541d2ca413946ddcab09")),
            annotations = c(
                "Pre-Normalisation [6]", "Post-Normalisation [6]", "RUV-Corrected [6]", "a) [5]", "b) [5]",
                "c) [5]", "d) [5]", "e) [5]", "f) [5]", "g) [5]", "h) [5]", "i) [5]", "j) [5]", "k) [5]",
                "l) [5]", "m) [5]", "n) [5]", "o) [5]", "p) [5]", "q) [5]", "r) [5]", "s) [5]", "t) [5]",
                "u) [5]", "v) [5]", "w) [5]", "x) [5]"),
            qc_files = c(
                "gcms_post_norm_correlation.png", "gcms_post_norm_density.png", "gcms_post_norm_pca.png",
                "gcms_post_norm_rle.png", "gcms_pre_norm_correlation.png",
                "gcms_ruv_corrected_correlation.png", "gcms_ruv_corrected_density.png",
                "gcms_ruv_corrected_pca.png", "gcms_ruv_corrected_rle.png",
                "lcms_pos_post_norm_correlation.png", "lcms_pos_post_norm_pca.png",
                "lcms_pos_post_norm_rle.png", "lcms_pos_pre_norm_correlation.png",
                "lcms_pos_ruv_corrected_correlation.png", "lcms_pos_ruv_corrected_density.png",
                "lcms_pos_ruv_corrected_pca.png", "lcms_pos_ruv_corrected_rle.png",
                "metabolomics_composite_QC_figure.pdf", "metabolomics_composite_QC_figure.png",
                "metabolomics_composite_QC_figure.rds"),
            source_files = character(0)),
        final_plot = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "706a759f462a32a350b711bbf446c15879607eb99655fb30b4c3a94246c3b72d",
            provenance = "fa9e1c02566170a453a8a6a509b2144d044549eda8766854e1866e7e44e41a3a",
            normdata = "260bfecdd01ac4fb72a07ca8fdd80bc9591bf1f371010c75110d292c5e16f754",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "555472a725b499a86c122e0e74576e6d6b5df270660109536a095af6a52522c3",
            final_pca = list(),
            annotations = NULL,
            qc_files = "<unchanged>",
            source_files = "<unchanged>"),
        final_plot_failing = list(
            history = "<unchanged>",
            tab_status = "<unchanged>",
            log = character(0),
            notes = character(0),
            norm = "<unchanged>",
            operations = "<unchanged>",
            states = "706a759f462a32a350b711bbf446c15879607eb99655fb30b4c3a94246c3b72d",
            provenance = "fa9e1c02566170a453a8a6a509b2144d044549eda8766854e1866e7e44e41a3a",
            normdata = "260bfecdd01ac4fb72a07ca8fdd80bc9591bf1f371010c75110d292c5e16f754",
            images = "df91a47d2de170b7ccf9c369912d77bd6410be3bd1e2a9fd4fa02ea27e8c1986",
            labels = "aaf4247ea00fa60b9ef6d876a18a08971175b031209ba32ca975b9e31310635f",
            outputs = "555472a725b499a86c122e0e74576e6d6b5df270660109536a095af6a52522c3",
            final_pca = list(),
            annotations = "Error: kit105: the final PCA is refused [4]",
            qc_files = "<unchanged>",
            source_files = "<unchanged>")),
    extra = list(
        final_plot = "<plot>",
        final_plot_failing = "<plot>",
        skip_correlation_failing = list(
            at_commit = c(
                normalization_complete = "TRUE", ruv_complete = "TRUE",
                correlation_filtering_complete = "FALSE", pre_norm_qc_generated = "FALSE",
                assay_names = "LCMS_Pos|GCMS", itsd_selections = "", post_filter_obj = "metab_qc_complete",
                post_itsd_obj = "metab_itsd_norm", post_log2_obj = "metab_log2",
                post_norm_obj = "metab_normalized", ruv_corrected_obj = "metab_ruv_corrected",
                correlation_filtered_obj = "<NULL>"),
            errors = character(0),
            session_closed = FALSE,
            history = c(
                "initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
                "metab_ruv_corrected"),
            tab_status = c(
                setup_import = "complete", design_matrix = "complete", quality_control = "complete",
                normalization = "pending", differential_analysis = "locked"),
            notes = "[error] Error: kit105: the store commit is refused")),
    choices = list(
        `norm-color_variable` = c("group", "batch"),
        `norm-shape_variable` = c("group", "batch"),
        `norm-ruv_grouping_variable` = c("group", "batch"),
        `norm-ruv_design` = c(
            "groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "batch_in_model", "groups_all_features_batch", "none")))
# OMIC_NORM_FROZEN_END

#' Compare one scenario's captures with the frozen ones, step by step and field by field.
expectOmicNormScenario <- function(omic, scenario) {
    actual <- omicNormScenario(omic, scenario)
    frozen <- omicNormFrozen[[omic]][[scenario]]
    expect_false(is.null(frozen), info = paste(omic, scenario, "is frozen"))
    expect_identical(names(actual$captures), names(frozen$captures), info = paste(omic, scenario, "steps"))
    for (step in names(frozen$captures)) {
        for (field in union(names(frozen$captures[[step]]), names(actual$captures[[step]]))) {
            expect_identical(actual$captures[[step]][[field]], frozen$captures[[step]][[field]],
                info = paste(omic, scenario, step, field))
        }
    }
    expect_identical(actual$extra, frozen$extra, info = paste(omic, scenario, "extra"))
    expect_identical(actual$choices, frozen$choices, info = paste(omic, scenario, "choices"))
    invisible(actual)
}

test_that("(b) lipid, RUV skip and ITSD off: entry pre-QC, export refused, run, correlation, final QC plot, export, reset", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("lipid", "skip")
})

test_that("(b) metab, RUV skip and ITSD off: entry pre-QC, export refused, run, correlation, final QC plot, export, reset", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("metab", "skip")
})

test_that("(b) lipid, RUV manual with a manual ITSD selection: run, skip correlation, reset", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("lipid", "manual")
})

test_that("(b) metab, RUV manual with a manual ITSD selection: run, skip correlation, reset", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("metab", "manual")
})

test_that("(b, c) lipid, RUV automatic: run with a figure missing at the composite, final QC plot, the final PCA failing, skip-correlation with the commit failing", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("lipid", "automatic")
})

test_that("(b, c) metab, RUV automatic: run with a figure missing at the composite, final QC plot, the final PCA failing, skip-correlation with the commit failing", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormScenario("metab", "automatic")
})

# ------------------------------------------------------------------------------------------------
# F105-01: each image slot `<kind>_<stage>_assay<n>` shows `<assay n>_<pre_norm|post_norm|
# ruv_corrected>_<kind>.png` (its alt `<kind> - <assay>`), or says that file is not generated yet;
# each label `assay<n>_label_<kind>` names assay n. Metab's hand-written bindings do; lipid's
# generated ones (registerLipidNormStaticQcImageOutputs, registerLipidNormAssayLabelOutputs) bind
# every slot to the last spec (lazy arguments read after the loop), so every lipid slot shows the
# second assay's RUV-corrected correlation figure and every label the second assay. Trx's mount
# registers the same lipid functions.
# ------------------------------------------------------------------------------------------------

#' The slot and label mismatches of one step: what each shows against what it should.
omicNormSlotMismatches <- function(capture) {
    assays <- capture$assay_names
    stages <- c(post_filter = "pre_norm", post_norm = "post_norm", ruv_corrected = "ruv_corrected")
    bad <- character()
    for (id in omicNormImageIds) {
        parts <- regmatches(id, regexec("^([a-z]+)_(post_filter|post_norm|ruv_corrected)_assay([0-9])$", id))[[1L]]
        assay <- assays[as.integer(parts[[4L]])]
        file <- sprintf("%s_%s_%s.png", gsub("[^A-Za-z0-9]", "_", tolower(assay)), stages[[parts[[3L]]]], parts[[2L]])
        shown <- capture$images[[id]]
        ok <- if (file %in% capture$qc_files) {
            file %in% strsplit(sub(" alt=.*$", "", shown), "|", fixed = TRUE)[[1L]] &&
                identical(sub("^.* alt=", "", shown), sprintf("%s %s, %s",
                    c(pca = "PCA", density = "PC1 and PC2 box plots", rle = "Relative log expression (RLE) plot",
                        correlation = "Sample correlation plot")[[parts[[2L]]]],
                    c(post_filter = "before normalisation", post_norm = "after normalisation",
                        ruv_corrected = "after RUV-III")[[parts[[3L]]]], assay))
        } else any(vapply(c("Plot not generated yet:", "Plot could not be drawn:", "Plot not produced for this route:"),
            function(reason) identical(shown, paste("<none>", reason, file)), logical(1))) # KIT-344: the alt names the reason
        if (!ok) bad <- c(bad, sprintf("%s shows '%s', not %s", id, shown, file))
    }
    for (id in omicNormLabelIds) {
        assay <- assays[as.integer(sub("^assay([0-9])_.*$", "\\1", id))]
        if (!identical(capture$labels[[id]], paste("Assay:", assay))) {
            bad <- c(bad, sprintf("%s reads '%s', not Assay: %s", id, capture$labels[[id]], assay))
        }
    }
    bad
}

expectOmicNormSlots <- function(omic) {
    for (scenario in c("skip", "manual", "automatic")) {
        slots <- omicNormScenario(omic, scenario)$slots
        for (step in names(slots)) {
            expect_identical(omicNormSlotMismatches(slots[[step]]), character(), info = paste(omic, scenario, step))
        }
    }
}

test_that("F105-01: each metab QC image slot and assay label shows its own assay, stage and kind", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormSlots("metab")
})

test_that("F105-01: each lipid QC image slot and assay label shows its own assay, stage and kind (fails before)", {
    skip_if_not(workflowOwnerCapable())
    expectOmicNormSlots("lipid")
})

# ------------------------------------------------------------------------------------------------
# KIT-105 W4: the lipid tab on the shared frame (R/mod_omic_norm.R, R/mod_omic_norm_panels.R).
# ------------------------------------------------------------------------------------------------

test_that("W4: the lipid norm wrappers are thin wrappers over the shared frame, defined in mod_omic_norm*.R", {
    expect_true("mod_omic_norm_ui" %in% all.names(body(mod_lipid_norm_ui)))
    expect_true("mod_omic_norm_server" %in% all.names(body(mod_lipid_norm_server)))
    # KIT-110 W3 (D1): the wrappers hold no profile branch; `profile` only selects the omic's configuration.
    expect_false("norm_options" %in% all.names(body(mod_lipid_norm_ui)))
    expect_false("norm_server" %in% all.names(body(mod_lipid_norm_server)))
    expect_true("omicGuiConfig" %in% all.names(body(mod_lipid_norm_ui)))
    expect_true("omicGuiConfig" %in% all.names(body(mod_lipid_norm_server)))
    files <- c(mod_omic_norm_ui = "mod_omic_norm.R", mod_omic_norm_server = "mod_omic_norm.R",
        skipOmicNormCorrelation = "mod_omic_norm.R", omicNormQcTabset = "mod_omic_norm_panels.R",
        registerOmicNormQcImageOutputs = "mod_omic_norm_panels.R")
    for (name in names(files)) {
        fn <- get0(name, envir = asNamespace("MultiScholaR"), inherits = FALSE)
        expect_true(is.function(fn), info = name)
        # Source references are kept under load_all only.
        if (is.function(fn) && !is.null(utils::getSrcref(fn))) {
            expect_identical(basename(utils::getSrcFilename(fn, full.names = TRUE)), files[[name]], info = name)
        }
    }
})

# F105-02: an error in skip-correlation's store commit was unhandled, so shiny ended the session. The frame catches it,
# shows an error notification and puts the tab's flags back; the history and tab_status are unchanged. Lipid sets its
# flags before the commit (D7), so they were TRUE at the commit. Fails on 9a98e765 (the session is closed). Metab gets
# the fix when it joins the frame (W5).
test_that("F105-02: lipid skip-correlation with the store commit refused notifies and keeps the session and the state (fails before)", {
    skip_if_not(workflowOwnerCapable())
    run <- omicNormScenario("lipid", "automatic")
    failing <- run$extra$skip_correlation_failing
    expect_false(failing$session_closed)
    expect_identical(failing$errors, character())
    expect_identical(failing$notes, "[error] Error: kit105: the store commit is refused")
    expect_identical(failing$history, c("initial", "lipid_qc_complete", "lipid_itsd_norm", "lipid_log2", "lipid_normalized",
        "lipid_ruv_corrected"))
    expect_identical(failing$tab_status[["normalization"]], "pending")
    expect_identical(failing$at_commit[["correlation_filtering_complete"]], "TRUE")
    expect_identical(run$after[c("correlation_filtering_complete", "correlation_filtered_obj", "ruv_corrected_obj")],
        c(correlation_filtering_complete = "FALSE", correlation_filtered_obj = "<NULL>", ruv_corrected_obj = "lipid_ruv_corrected"))
})

# ------------------------------------------------------------------------------------------------
# KIT-105 W5: the metab tab on the shared frame (R/mod_omic_norm.R, R/mod_omic_norm_panels.R).
# ------------------------------------------------------------------------------------------------

test_that("W5: the metab norm wrappers are thin wrappers over the shared frame, and the metab helper files are gone (fails before)", {
    expect_true("mod_omic_norm_ui" %in% all.names(body(mod_metab_norm_ui)))
    expect_true("mod_omic_norm_server" %in% all.names(body(mod_metab_norm_server)))
    # One top-level function from each deleted helper file (mod_metab_norm_{binding,entry,pipeline,render,session}_helpers.R).
    for (name in c("runMetabNormQcImageBindingShell", "runMetabNormModuleServerPublicWrapper", "runMetabNormNormalizationPipelineShell",
        "generateMetabNormCompositeFromFiles", "buildMetabNormExportSessionData")) {
        expect_false(exists(name, envir = asNamespace("MultiScholaR"), inherits = FALSE), info = name)
    }
})

# F105-02 for metab: the frame catches the refused commit (W4), and metab's flags are set after the commit (D7), so
# they were FALSE at the commit and stay so. Fails on the start commit (metab's own handler: the session is closed).
test_that("F105-02: metab skip-correlation with the store commit refused notifies and keeps the session and the state (fails before)", {
    skip_if_not(workflowOwnerCapable())
    run <- omicNormScenario("metab", "automatic")
    failing <- run$extra$skip_correlation_failing
    expect_false(failing$session_closed)
    expect_identical(failing$errors, character())
    expect_identical(failing$notes, "[error] Error: kit105: the store commit is refused")
    expect_identical(failing$history, c("initial", "metab_qc_complete", "metab_itsd_norm", "metab_log2", "metab_normalized",
        "metab_ruv_corrected"))
    expect_identical(failing$tab_status[["normalization"]], "pending")
    expect_identical(failing$at_commit[["correlation_filtering_complete"]], "FALSE")
    expect_identical(run$after[c("correlation_filtering_complete", "correlation_filtered_obj", "ruv_corrected_obj")],
        c(correlation_filtering_complete = "FALSE", correlation_filtered_obj = "<NULL>", ruv_corrected_obj = "metab_ruv_corrected"))
})

# D7 (W5): the export's progress display and the summary's time, per omic. Lipid's tab shows "Gathering data and
# publishing outputs..." and "Export complete", and its summary carries the session's export time; metab's shows
# "Gathering data..." and steps through the saver's files, and its summary carries the time it is written. The
# publication is held a second (runWorkflowLegacyExport, called through) so the two times differ. Passes before and
# after.
test_that("W5 (D7): the export's progress and summary time are each omic's", {
    skip_if_not(workflowOwnerCapable())
    held <- new.env(parent = emptyenv())
    held$progress <- character()
    testthat::local_mocked_bindings(incProgress = function(amount = NULL, message = NULL, detail = NULL, session = NULL) {
        held$progress <- c(held$progress, paste(amount, detail))
        invisible(NULL)
    }, .package = "shiny")
    publish <- runWorkflowLegacyExport
    testthat::local_mocked_bindings(runWorkflowLegacyExport = function(...) {
        Sys.sleep(1.1)
        publish(...)
    }, .package = "MultiScholaR")
    export <- function(omic) {
        steps <- list(
            run = function(ctx) {
                # VAL-643: no ruv_design is set, so this run uses the pre-selected groups_all_features, not Skip; the
                # assertions (progress lines, summary time) do not depend on RUV.
                ctx$set(apply_itsd = FALSE, norm_method = "cyclicloess", ruv_mode = "skip")
                ctx$set(run_normalization = 1L)
            },
            export = function(ctx) {
                held$progress <- character()
                ctx$set(export_session = 1L)
                source_dir <- ctx$paths$source_dir
                session <- readRDS(list.files(source_dir, pattern = "_filtered_session_data_latest\\.rds$", full.names = TRUE)[[1L]])
                summary <- readLines(list.files(source_dir, pattern = "_filtered_session_summary\\.txt$", full.names = TRUE)[[1L]])
                written <- sub("^Export Timestamp: ", "", grep("^Export Timestamp: ", summary, value = TRUE))
                ctx$keep("export", list(progress = held$progress, session_time = format(session$export_timestamp, "%Y-%m-%d %H:%M:%S"),
                    summary_time = written))
            })
        omicNormDrive(omic, steps)$extra$export
    }
    lipid <- export("lipid")
    expect_identical(lipid$progress, c("0.2 Gathering data and publishing outputs...", "0.8 Export complete"))
    expect_identical(lipid$summary_time, lipid$session_time)
    metab <- export("metab")
    expect_identical(metab$progress, c("0.2 Gathering data...", "0.3 Saving to file...", "0.1 Creating latest version...",
        "0.1 Saving metadata files...", "0.2 Creating summary..."))
    expect_true(as.POSIXct(metab$summary_time) > as.POSIXct(metab$session_time))
})

# D7 (W5): a managed correlation's failure on the worker. Both tabs log it, close the working notification and show it
# as an error notification (lipid's since the correlation refusal). Driven through each public server with a runner whose
# actions fail.
test_that("W5 (D7): a failed managed correlation is notified on the lipid and metab tabs", {
    skip_if_not(workflowOwnerCapable())
    failed_correlation <- function(omic) {
        spec <- omicNormSpec(omic)
        object <- spec$object(positive_only = TRUE)
        workflow <- spec$workflow(object)
        notes <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ..., id = NULL, type = "default") {
            notes <<- c(notes, paste0("[", type, "] ", paste(as.character(ui), collapse = " ")))
            invisible(id %||% "note")
        }, removeNotification = function(...) invisible(NULL), .package = "shiny")
        runner <- list(retrying = function() FALSE, progress = function(message) list(inc = function(...) NULL, close = function() NULL),
            run = function(actions, done = NULL, failed = NULL, ...) failed(simpleError("kit105: the worker refused the correlation")))
        testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) if (identical(omic_type, spec$omic_type)) runner,
            .package = "MultiScholaR")
        log <- NULL
        suppressWarnings(suppressMessages(shiny::testServer(spec$server, args = list(id = "norm", workflow_data = workflow,
            experiment_paths = list(), omic_type = spec$omic_type, experiment_label = "kit105"), {
            norm_data <- session$returned
            norm_data$post_norm_obj <- getWorkflowStateReference(workflow$state_manager)
            norm_data$normalization_complete <- TRUE
            session$setInputs(ruv_grouping_variable = "group", min_pearson_correlation_threshold = 0.5)
            session$setInputs(apply_correlation_filter = 1L)
            log <<- sub("^\\[[0-9:]+\\] ", "", shiny::isolate(norm_data$normalization_log))
        })))
        list(log = log, notes = notes)
    }
    lipid <- failed_correlation("lipid")
    expect_identical(lipid$log, c("Applying correlation filter (threshold: 0.5 )",
        "ERROR in correlation filtering: kit105: the worker refused the correlation"))
    expect_identical(lipid$notes, c("[default] Applying correlation filter...",
        "[error] Error: kit105: the worker refused the correlation"))
    metab <- failed_correlation("metab")
    expect_identical(metab$log, lipid$log)
    expect_identical(metab$notes, lipid$notes)
})

# ------------------------------------------------------------------------------------------------
# KIT-110 W3: trx's tab on the shared frame under its `norm` configuration (D2 to D4); the trx
# module file and profile entries deleted (D1). test-trx-norm-module.R (W1 b-trx) holds the captures.
# ------------------------------------------------------------------------------------------------

test_that("KIT-110 W3 (D2): trx's norm UI from the frame and its configuration equals W1 (a)'s trx digest and ids (fails before)", {
    actual <- omicNormUiParts(mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm))
    for (part in names(omicNormFrozenUi$trx)) {
        expect_identical(actual[[part]], omicNormFrozenUi$trx[[part]], info = part)
    }
})

#' The outputs the frame registers at start for one omic's `norm` group, on a bus with no state.
omicNormRegisteredAtStart <- function(omic_type, norm) {
    bus <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, config_list = list(),
        tab_status = list(normalization = "pending"))
    registered <- NULL
    suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "norm", workflow_data = bus,
        experiment_paths = list(), omic_type = omic_type, experiment_label = "kit110", config = norm), {
        session$flushReact()
        registered <<- sort(names(session$.__enclos_env__$private$outs))
    })))
    registered
}

test_that("KIT-110 W3 (D3): the frame registers each omic's outputs: lipid's and metab's as W1, trx's as W1 (b-trx) (fails before)", {
    # Lipid and metab: every output their UIs show (W1 (a)), as before.
    # Since KIT-316 (RUV diagnostics D2 to D8, rendered per assay) and KIT-129 (the k separation plot) the server also
    # registers outputs that the UI fills in later, so they are not in the UI's frozen output list.
    ruv_later <- paste0("norm-", c(as.vector(outer(c("ruv_diag_d2", "ruv_diag_d3", "ruv_diag_d3_batch", "ruv_diag_d4",
        "ruv_diag_d5", "ruv_diag_d6", "ruv_diag_d7", "ruv_diag_d8"), c("_assay1", "_assay2"), paste0)),
        "ruv_k_separation_plot"))
    for (omic in c("lipidomics", "metabolomics")) {
        expect_identical(omicNormRegisteredAtStart(omic, omicGuiConfig(omic)$norm),
            # G3-10: the route's method note is in every UI and registered by proteomics' server only.
            sort(setdiff(c(omicNormFrozenUi[[if (omic == "lipidomics") "lipid" else "metab"]]$outputs, ruv_later),
                "norm-norm_method_note")), info = omic)
    }
    # Trx: the stage grid for two assay rows (P-21), its labels, the log and the RUV QC; the RUV renderers once the
    # grid has results (W1 (b-trx): 34 outputs before, 37 after).
    expect_identical(omicNormRegisteredAtStart("transcriptomics", omicGuiConfig("transcriptomics")$norm),
        sort(paste0("norm-", c(omicNormImageIds, omicNormLabelIds, "norm_log", "ruv_qc_ui",
            # G3-21 (the next step) and G4-13 (the approach selected, and what applies it)
            "norm_next_step", "ruv_apply_hint", "ruv_design_now", "ruv_search_note",
            # KIT-312 (control list), KIT-129 (RUV design panel, k estimate and separation), KIT-316 (diagnostics D1 to D8)
            "ruv_control_list_count", "ruv_control_list_readonly", "ruv_default_note", "ruv_design_association_table", "ruv_design_summary",
            "ruv_diag_assay1", paste0(c("ruv_diag_d2", "ruv_diag_d3", "ruv_diag_d3_batch", "ruv_diag_d4", "ruv_diag_d5",
                "ruv_diag_d6", "ruv_diag_d7", "ruv_diag_d8"), "_assay1"), "ruv_k_estimate_assay1", "ruv_k_separation_plot",
            # KIT-327 (the factors against the study design: figure and sentence)
            "ruv_factors_design_assay1", "ruv_factors_design_text_assay1"))))
})

test_that("KIT-110 W3 (D4): the frame calls an omic's own run and reset handlers with its settings and callbacks (fails before)", {
    calls <- new.env(parent = emptyenv())
    calls$run <- list()
    calls$reset <- list()
    calls$notes <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., duration = 5, id = NULL, type = "default") {
        calls$notes <- c(calls$notes, sprintf("[%s %s] %s", type, format(duration), paste(as.character(ui), collapse = " ")))
        invisible(id %||% "note")
    }, .package = "shiny")
    norm <- omicGuiConfig("transcriptomics")$norm
    norm$run$settings <- function(input) list(ruv_mode = input$ruv_mode)
    norm$run$handler <- function(run, binding, manager, settings, normData, config, experimentPaths, addLog, notify, setStatus,
        on_failed) {
        calls$run[[length(calls$run) + 1L]] <- list(run = run, binding = binding$prefix, manager = manager, settings = settings,
            config = config, paths = experimentPaths, assay_names = shiny::isolate(normData$assay_names), on_failed = on_failed)
        addLog("handler ran")
        notify("ran", type = "error", duration = 15)
        setStatus("normalization", "complete")
    }
    norm$reset <- function(manager, normData, config, addLog, notify, setStatus) {
        calls$reset[[length(calls$reset) + 1L]] <- list(manager = manager, config = config)
        notify("reset", type = "message")
        setStatus("normalization", "pending")
    }
    bus <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, config_list = list(kit = 110L),
        tab_status = list(design_matrix = "complete", normalization = "pending"))
    suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "norm", workflow_data = bus,
        experiment_paths = list(gene_qc_dir = "qc"), omic_type = "transcriptomics", experiment_label = "kit110",
        config = norm), {
        # The run needs the session's state owner (`req`), as trx's server did; the reset does not.
        session$setInputs(ruv_mode = "manual", run_normalization = 1L)
        expect_length(calls$run, 0L)
        bus$state_manager <- "owner"
        session$setInputs(run_normalization = 2L)
        expect_length(calls$run, 1L)
        expect_identical(calls$run[[1L]][c("binding", "manager", "settings", "config", "paths", "assay_names")],
            list(binding = "trx", manager = "owner", settings = list(ruv_mode = "manual"), config = list(kit = 110L),
                paths = list(gene_qc_dir = "qc"), assay_names = "counts"))
        expect_identical(calls$run[[1L]]$run, norm$run)
        expect_true(is.function(calls$run[[1L]]$on_failed))
        expect_identical(shiny::isolate(bus$tab_status), list(design_matrix = "complete", normalization = "complete"))
        expect_match(shiny::isolate(session$returned$normalization_log), "handler ran$")
        bus$state_manager <- NULL
        session$setInputs(reset_normalization = 1L)
        expect_identical(calls$reset, list(list(manager = NULL, config = list(kit = 110L))))
        expect_identical(shiny::isolate(bus$tab_status), list(design_matrix = "complete", normalization = "pending"))
    })))
    expect_identical(calls$notes, c("[error 15] ran", "[message 5] reset"))
})

test_that("KIT-110 W3: the trx norm module file's functions and the six norm_* profile entries are gone (fails before)", {
    ns <- asNamespace("MultiScholaR")
    # KIT-109 removed the profile itself, entries and all.
    for (name in c("trxNormOptionsPanel", "mod_trx_norm_server", "trxOmicProfile")) {
        expect_false(exists(name, envir = ns, inherits = FALSE), info = name)
    }
})

# ------------------------------------------------------------------------------------------------
# KIT-120 W3: the frame's entries for an omic with its own server (proteomics' tab; kit-120/sites.md section 2).
# The group here has proteomics' shape; proteomics' own group is W2's.
# ------------------------------------------------------------------------------------------------

omicNormKit120Group <- function(server = function(input, output, session, context) NULL) {
    list(module_id = "normalization",
        panels = list(aesthetics = list(),
            between_sample = list(methods = c("Cyclic Loess" = "cyclicloess", "None" = "none"), default = "cyclicloess",
                help = "Method for between-sample normalisation (default: Cyclic Loess)"),
            ruv_iii = list(modes = c("Automatic (recommended)" = "automatic", "Manual (advanced users)" = "manual",
                "Skip RUV (troublesome datasets)" = "skip"), default = "automatic", percentage = 5, k = NULL, noun = "Proteins",
                help = c(grouping = "GROUPING HELP", automatic = "AUTOMATIC HELP", range = "RANGE HELP", metric = "METRIC HELP",
                    penalty = "PENALTY HELP", adaptive = "ADAPTIVE HELP", manual_k = "MANUAL K HELP", skip = "SKIP HELP",
                    skip_alternative = "SKIP ALTERNATIVE HELP")),
            actions = list(run_label = "Run Normalisation & RUV"),
            export = list(button = "export_filtered_session", label = "Export Filtered Data Session", help = "EXPORT HELP"),
            s4_download = list(button = "export_s4_compatibility", label = "Export S4 compatibility RDS", help = "S4 HELP")),
        plot_tabs = c("ruv", "pca", "density", "rle", "correlation", "post_norm_qc", "correlation_filter"),
        stage_labels = c("Post-Filtering", "Post-Normalisation", "RUV-Corrected"), assay_slots = 1L,
        ruv_heading = "RUV Parameter Optimisation Results", ruv_help = "RUV TAB HELP",
        post_norm_qc = list(heading = "Filtering Progression Summary", help = "POST NORM HELP"),
        correlation_slot = "ruv_covariates_panel", server = server,
        assay_names = "proteins", image_stemless = TRUE, qc_dir = "protein_qc_dir", assay_labels = FALSE,
        testids = c(method = "prot-norm-method", ruv_mode = "prot-norm-ruv-mode", run = "prot-norm-run",
            export = "prot-norm-export-session"))
}

test_that("KIT-120 W3: the frame's UI under a group with its own texts, S4 download, Post-Normalisation QC tab and slot (fails before)", {
    html <- as.character(htmltools::renderTags(mod_omic_norm_ui("normalization", omicNormKit120Group()))$html)
    ids <- unlist(regmatches(html, gregexpr('id="normalization-[A-Za-z0-9_]+"', html)))
    ids <- sub('"$', "", sub('^id="normalization-', "", ids))
    # Every input proteomics' tab has today (mod_prot_norm_ui.R at 8ca68e93), under the same ids.
    inputs <- c("norm_method", "color_variable", "shape_variable", "ruv_mode", "ruv_grouping_variable", "auto_percentage_min",
        "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", "ruv_k",
        "run_normalization", "reset_normalization", "export_filtered_session", "export_s4_compatibility", "norm_qc_tabs",
        "min_pearson_correlation_threshold", "apply_correlation_filter", "skip_correlation_filter")
    expect_identical(setdiff(inputs, ids), character())
    # The outputs the omic's server fills, and the stage grid's one assay row without a label row.
    expect_identical(setdiff(c("ruv_qc_ui", "post_norm_filtering_summary", "filtering_summary_text", "correlation_filter_summary",
        "ruv_covariates_panel", "final_qc_plot", "pca_post_filter_assay1", "density_post_norm_assay1",
        "correlation_ruv_corrected_assay1"), ids), character())
    expect_false(any(grepl("^assay[0-9]_label_|_assay2$|^norm_log$", ids)))
    # The tabs, in the frame's order, without a Log tab.
    titles <- unlist(regmatches(html, gregexpr('data-value="[^"]+"', html)))
    # (each title is on its tab link and on its pane)
    expect_identical(unique(sub('"$', "", sub('^data-value="', "", titles))),
        c("PCA", "PC1/PC2 box plots", "RLE", "Correlation", "RUV QC", "Post-Normalisation QC", "Correlation Filtering"))
    # The omic's own texts, each once; the library's texts they replace are absent.
    for (text in c("Method for between-sample normalisation (default: Cyclic Loess)", "GROUPING HELP", "AUTOMATIC HELP", "RANGE HELP",
        "METRIC HELP", "PENALTY HELP", "ADAPTIVE HELP", "MANUAL K HELP", "SKIP HELP", "SKIP ALTERNATIVE HELP",
        "Run Normalisation &amp; RUV", "Export Filtered Data Session", "EXPORT HELP", "Export S4 compatibility RDS", "S4 HELP",
        "Filtering Progression Summary", "POST NORM HELP", "% Proteins as Negative Controls:")) {
        # G5-14: a slider's label also names its number box (aria-label).
        times <- if (identical(text, "% Proteins as Negative Controls:")) 2L else 1L
        expect_identical(lengths(regmatches(html, gregexpr(text, html, fixed = TRUE))), times, info = text)
    }
    for (text in c("Run Normalisation Pipeline", "Export Normalised Data", "Auto-optimisation runs independently",
        "Number of unwanted variation factors to remove")) {
        expect_false(grepl(text, html, fixed = TRUE), info = text)
    }
    # The manual k has no starting value; the test ids are the group's.
    expect_false(grepl('id="normalization-ruv_k"[^>]*value=', html))
    for (id in c("prot-norm-method", "prot-norm-ruv-mode", "prot-norm-run", "prot-norm-export-session")) {
        expect_true(grepl(sprintf('data-testid="%s"', id), html, fixed = TRUE), info = id)
    }
    # The slot is under the correlation summary, in the same well.
    expect_true(grepl('id="normalization-correlation_filter_summary"[^<]*</pre>\\s*<div[^>]*id="normalization-ruv_covariates_panel"', html))
})

test_that("KIT-120 W3: with its own server, the frame registers the state and the stage grid and leaves the actions to the omic (fails before)", {
    qc_dir <- withr::local_tempdir()
    file.create(file.path(qc_dir, c("pre_norm_pca.png", "ruv_corrected_correlation.png")))
    calls <- new.env(parent = emptyenv())
    calls$server <- list()
    testthat::local_mocked_bindings(
        runOmicNormPipeline = function(...) stop("the frame's run was called"),
        runOmicNormHandler = function(...) stop("the frame's run handler was called"),
        resetOmicNorm = function(...) stop("the frame's reset was called"),
        applyOmicNormCorrelation = function(...) stop("the frame's correlation was called"),
        skipOmicNormCorrelation = function(...) stop("the frame's correlation skip was called"),
        exportOmicNormSession = function(...) stop("the frame's export was called"),
        runOmicNormTabEntry = function(...) stop("the frame's tab entry was called"))
    norm <- omicNormKit120Group(server = function(input, output, session, context) {
        calls$server[[length(calls$server) + 1L]] <- context
        output$correlation_filter_summary <- shiny::renderText("the omic's summary")
        shiny::observeEvent(input$run_normalization, calls$run <- input$run_normalization)
    })
    bus <- shiny::reactiveValues(state_manager = "owner", design_matrix = data.frame(group = c("a", "b"), batch = c("x", "y")),
        config_list = list(kit = 120L), tab_status = list(normalization = "pending"))
    selected <- shiny::reactiveVal("norm")
    suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "normalization", workflow_data = bus,
        experiment_paths = list(protein_qc_dir = qc_dir), omic_type = "lipidomics", experiment_label = "kit120",
        selected_tab = selected, config = norm), {
        session$setInputs(color_variable = "group", shape_variable = "group", run_normalization = 1L, reset_normalization = 1L,
            apply_correlation_filter = 1L, skip_correlation_filter = 1L, export_filtered_session = 1L)
        # The omic's server was called once, with the frame's state and callbacks.
        expect_length(calls$server, 1L)
        context <- calls$server[[1L]]
        expect_identical(sort(names(context)), sort(c("workflow_data", "experiment_paths", "omic_type", "experiment_label",
            "selected_tab", "norm_data", "add_log", "plot_aesthetics", "config")))
        expect_identical(context$norm_data, session$returned)
        expect_identical(context$experiment_label, "kit120")
        expect_identical(context$plot_aesthetics(), list(color_var = "group", shape_var = "group"))
        expect_identical(calls$run, 1L)
        expect_identical(output$correlation_filter_summary, "the omic's summary")
        # The stage grid: the fixed assay, the files `<stage prefix>_<kind>.png` in the group's QC directory.
        expect_identical(shiny::isolate(session$returned$assay_names), "proteins")
        # (a slot whose file exists shows it, with the alt `<kind> - <assay>`; one without names the file it looks for)
        expect_identical(output$pca_post_filter_assay1$alt, "PCA before normalisation, proteins")
        expect_match(output$pca_post_filter_assay1$src, "^data:image/png")
        expect_identical(output$correlation_ruv_corrected_assay1$alt, "Sample correlation plot after RUV-III, proteins")
        expect_identical(output$density_post_norm_assay1$alt, "Plot not generated yet: post_norm_density.png")
        expect_identical(output$rle_post_filter_assay1$alt, "Plot not generated yet: pre_norm_rle.png")
    })))
})

test_that("KIT-120 W2: proteomics' server on the frame sets the tab's state and registers its outputs and route panel (fails before)", {
    testthat::local_mocked_bindings(installWorkflowOmicsActions = function(...) invisible(NULL))
    bus <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, config_list = list(),
        tab_status = list(normalization = "pending"), state_update_trigger = 0L)
    suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "normalization", workflow_data = bus,
        experiment_paths = list(protein_qc_dir = withr::local_tempdir()), omic_type = "proteomics", experiment_label = "kit120",
        selected_tab = shiny::reactiveVal("import"), config = omicGuiConfig("proteomics")$norm), {
        state <- shiny::isolate(shiny::reactiveValuesToList(session$returned))
        # The tab's own fields at their starting values, and the frame's fixed assay.
        fields <- protNormStateFields()
        expect_true(all(names(fields) %in% names(state)))
        expect_identical(state[names(fields)], fields)
        expect_null(state$qc_plot_paths)
        expect_identical(state$assay_names, "proteins")
        # The RUV QC tab's content: proteomics' plot, summary and table under their ids. KIT-122 (audit F5): they are
        # static outputs of the tab's UI (the library's single-result entry); the server renders no `ruv_qc_ui`.
        html <- as.character(htmltools::renderTags(mod_omic_norm_ui("normalization", omicGuiConfig("proteomics")$norm))$html)
        for (id in c("ruv_canonical_correlation_plot", "ruv_optimization_summary", "ruv_optimization_table")) {
            expect_true(grepl(sprintf('id="normalization-%s"', id), html, fixed = TRUE), info = id)
        }
        expect_false(grepl('id="normalization-ruv_qc_ui"', html, fixed = TRUE))
        expect_error(output$ruv_qc_ui)
        # The covariates panel: on the DIA_LIMPA route only.
        expect_null(output$ruv_covariates_panel)
        bus$state_manager <- list(workflow_type = "DIA_LIMPA")
        bus$state_update_trigger <- 1L
        session$flushReact()
        # The covariates button stands in the page's bar, once; the panel only holds what it applies.
        expect_false(grepl('id="normalization-apply_ruv_covariates"', as.character(output$ruv_covariates_panel$html), fixed = TRUE))
        expect_true(grepl('id="normalization-apply_ruv_covariates"', html, fixed = TRUE))
    })))
})

test_that("KIT-120 W4: the proteomics norm wrappers are thin wrappers over the shared frame (fails before)", {
    for (wrapper in list(mod_prot_norm_ui, mod_prot_norm_server)) {
        names <- all.names(body(wrapper))
        expect_true(any(c("mod_omic_norm_ui", "mod_omic_norm_server") %in% names))
        expect_true("omicGuiConfig" %in% names)
        expect_false(any(c("runProtNormModuleServerPublicWrapper", "wellPanel", "tabsetPanel") %in% names))
    }
    # (audit F4) The frame looks up no configuration for an omic with its own server, so the exported wrapper still
    # accepts any `omic_type` label, as it did when it used the label for file names only.
    testthat::local_mocked_bindings(installWorkflowOmicsActions = function(...) invisible(NULL))
    expect_no_error(suppressWarnings(suppressMessages(shiny::testServer(mod_prot_norm_server, args = list(id = "normalization",
        workflow_data = shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, state_update_trigger = 0L),
        experiment_paths = list(protein_qc_dir = withr::local_tempdir()), omic_type = "proteomics_tmt",
        experiment_label = "kit120"), expect_identical(shiny::isolate(session$returned$assay_names), "proteins")))))
    # The exported signatures are unchanged (notebook and applet callers).
    expect_identical(names(formals(mod_prot_norm_ui)), "id")
    expect_identical(names(formals(mod_prot_norm_server)), c("id", "workflow_data", "experiment_paths", "omic_type",
        "experiment_label", "selected_tab"))
    # The wrapper's UI is the frame's under proteomics' group (two renders differ only by the resizable plots' random ids).
    ids <- function(ui) {
        html <- as.character(htmltools::renderTags(ui)$html)
        sort(unlist(regmatches(html, gregexpr('id="normalization-[A-Za-z0-9_]+"', html))))
    }
    expect_identical(ids(mod_prot_norm_ui("normalization")),
        ids(mod_omic_norm_ui("normalization", omicGuiConfig("proteomics")$norm)))
})

# ------------------------------------------------------------------------------------------------
# KIT-122: the proteomics tab's leftovers (gui-journey-audit-20261115.md, F2 and F5 to F10).
# ------------------------------------------------------------------------------------------------

#' The proteomics tab on the frame with no session owner and no runner, driven by `drive(session, output, state)`.
#' `omic_type` is the tab's label (a group with its own server takes any, audit F4).
omicNormK122ProtTab <- function(drive, env = parent.frame(), omic_type = "proteomics") {
    testthat::local_mocked_bindings(installWorkflowOmicsActions = function(...) invisible(NULL), .env = env)
    bus <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, config_list = list(),
        tab_status = list(normalization = "pending"), state_update_trigger = 0L)
    suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "normalization", workflow_data = bus,
        experiment_paths = list(protein_qc_dir = withr::local_tempdir(.local_envir = env)), omic_type = omic_type,
        experiment_label = "kit122", selected_tab = shiny::reactiveVal("import"), config = omicGuiConfig("proteomics")$norm),
        drive(session, output, session$returned))))
}

test_that("KIT-122 (audit F5): the RUV tab's single-result content is a library entry of static outputs (fails before)", {
    ids <- function(norm) {
        html <- as.character(htmltools::renderTags(mod_omic_norm_ui("normalization", norm))$html)
        sub('"$', "", sub('^id="normalization-', "", unlist(regmatches(html, gregexpr('id="normalization-[A-Za-z0-9_]+"', html)))))
    }
    single <- c("ruv_canonical_correlation_plot", "ruv_optimization_summary", "ruv_optimization_table")
    # Proteomics' group names the entry; the three outputs are in the tab's UI and there is no `ruv_qc_ui` container.
    proteomics <- omicGuiConfig("proteomics")$norm
    expect_true(proteomics$ruv_single_result)
    expect_true(all(single %in% ids(proteomics)))
    expect_false("ruv_qc_ui" %in% ids(proteomics))
    # The same group without the entry, and lipid's, metab's and trx's groups, keep the per-assay container.
    proteomics$ruv_single_result <- NULL
    expect_true("ruv_qc_ui" %in% ids(proteomics))
    expect_false(any(single %in% ids(proteomics)))
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        norm <- omicGuiConfig(omic)$norm
        expect_null(norm$ruv_single_result, info = omic)
        expect_true("ruv_qc_ui" %in% ids(norm), info = omic)
    }
    # Proteomics' server creates no output through a `renderUI` for that tab.
    expect_false("renderUI" %in% all.names(body(protNormFrameServer)))
    # The field is checked by type.
    config <- omicGuiConfig("proteomics")
    config$norm$ruv_single_result <- "yes"
    expect_error(validateOmicGuiConfig(config), "ruv_single_result")
})

test_that("KIT-122 (audit F6): the tab's state has no field that only uncalled code gave a value (fails before)", {
    fields <- names(protNormStateFields())
    expect_false(any(c("QC_composite_figure", "qc_plots") %in% fields))
    # The reset gives neither a value.
    omicNormK122ProtTab(function(session, output, state) {
        session$setInputs(reset_normalization = 1)
        expect_false(any(c("QC_composite_figure", "qc_plots") %in% names(shiny::isolate(shiny::reactiveValuesToList(state)))))
    })
    # Every field proteomics adds to the frame's state is read or written by name in the package's code.
    directory <- testthat::test_path("..", "..", "R")
    skip_if_not(dir.exists(directory), "the package sources are read under load_all only")
    sources <- unlist(lapply(list.files(directory, pattern = "[.]R$", full.names = TRUE), readLines, warn = FALSE))
    sources <- sources[!grepl("^\\s*#", sources)]
    used <- vapply(fields, function(field) sum(grepl(paste0("$", field), sources, fixed = TRUE)) > 0L, NA)
    expect_identical(names(used)[!used], character())
})

test_that("KIT-122 (audit F7): the module's start line names the tab's omic (fails before)", {
    lines <- character()
    testthat::local_mocked_bindings(log_info = function(...) {
        lines <<- c(lines, paste0(...))
        invisible(NULL)
    }, .package = "logger")
    omicNormK122ProtTab(function(session, output, state) NULL)
    expect_identical(lines[1:2], c("=== PROTEOMICS NORMALIZATION MODULE STARTED ===", "Module ID: normalization"))
    # The line follows the tab's `omic_type` (the frame is one function for every omic).
    lines <- character()
    omicNormK122ProtTab(function(session, output, state) NULL, omic_type = "lipidomics")
    expect_identical(lines[[1L]], "=== LIPIDOMICS NORMALIZATION MODULE STARTED ===")
})

test_that("KIT-122 (audit F10): after a reset a later run's filtering and RUV summaries show again (fails before)", {
    omicNormK122ProtTab(function(session, output, state) {
        session$setInputs(ruv_mode = "manual", ruv_grouping_variable = "group")
        # What a run's publication leaves on the tab's state.
        run <- function(text) {
            state$filtering_summary_text <- text
            state$ruv_optimization_result <- list(best_percentage = 5, best_k = 2L, best_control_genes_index = c(TRUE, FALSE),
                separation_metric_used = "manual")
            session$flushReact()
        }
        run("first run")
        expect_identical(output$filtering_summary_text, "first run")
        expect_match(output$ruv_optimization_summary, "Manual RUV Parameters", fixed = TRUE)
        session$setInputs(reset_normalization = 1)
        expect_identical(output$filtering_summary_text, getProtNormFilteringSummaryText(NULL))
        expect_identical(output$ruv_optimization_summary, "Run normalisation to see RUV optimisation results")
        expect_identical(output$correlation_filter_summary, getProtNormDefaultCorrelationFilterSummaryText())
        run("second run")
        expect_identical(output$filtering_summary_text, "second run")
        expect_match(output$ruv_optimization_summary, "Manual RUV Parameters", fixed = TRUE)
    })
})


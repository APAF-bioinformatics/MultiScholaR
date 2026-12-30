#' Read DA and Summary prerequisites without constructing a saved S4 state.
#' @param manager Current state owner.
#' @param state_name Optional existing state.
#' @return Bounded slot metadata and design, plus a reference on the component path.
#' @noRd
readWorkflowStateGuiMetadata <- function(manager, state_name = NULL) {
    if (!usesDIAReferenceStates(manager)) {
        object <- manager$getState(state_name)
        if (is.null(object)) return(NULL)
        return(c(stats::setNames(lapply(methods::slotNames(object),
            \(name) methods::slot(object, name)), methods::slotNames(object)), list(legacy_object = object)))
    }
    reference <- getDIAStateReference(manager, state_name)
    if (is.null(reference)) return(NULL)
    spec <- readDIAStateMetadata(manager, reference)$data
    if (!is.null(spec$slots$args$daAnalysisUI$formula_string)) {
        spec$slots$args$deAnalysisParameters$formula_string <- spec$slots$args$daAnalysisUI$formula_string
    }
    c(spec$slots, list(reference = reference, dimensions = spec$dimensions,
        design_matrix = materializeDIATable(manager$.context, spec$components$design_matrix)))
}

#' DIA name of `readWorkflowStateGuiMetadata` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `readWorkflowStateGuiMetadata`.
#' @return What `readWorkflowStateGuiMetadata` returns.
#' @noRd
readDIAStateGuiMetadata <- readWorkflowStateGuiMetadata

#' Obtain a protein key from a GUI reference without loading quantities.
#' @param value Existing S4 or component reference.
#' @return Declared protein identifier column.
#' @noRd
diaGuiProteinKey <- function(value) {
    if (isSavedWorkflowReference(value)) readDIAStateMetadata(getDIAActiveManager(), value)$data$slots$protein_id_column else
        methods::slot(value, "protein_id_column")
}

#' Invalidate GUI result references when the selected scientific population changes.
#' @param da_data,workflow Existing module owners.
#' @return NULL invisibly; immutable cached products remain reusable for their own inputs.
#' @noRd
invalidateDIAVisibleResults <- function(da_data, workflow) {
    manager <- workflow$state_manager
    if (!usesDIAReferenceStates(manager)) return(invisible(NULL))
    # KIT-053: the DIA_LIMPA route's final state is ruv_covariates; without it here the state-update observer that
    # fires after the DA cleared the accepted results and the status text the browser acknowledges never held.
    valid_state <- manager$current_state %in% c("ruv_covariates", "normalized", "ruv_corrected", "correlation_filtered")
    result <- da_data$da_results_list
    changed <- !valid_state
    # KIT-277 (R04): shown results whose DA the store no longer holds (a design Save set it back) are cleared.
    if (!changed && isDIAResultManifest(result) && is.null(manager$.context$snapshot$da_results)) changed <- TRUE
    if (!changed && isDIAResultManifest(result)) {
        changed <- !identical(result$source$owner, manager$.context$store$identity)
        if (!changed) {
            fields <- c("protein_quant_table", "design_matrix", "protein_id_table")
            changed <- !identical(readDIAStateMetadata(manager)$data$components[fields],
                readDIAStateMetadata(manager, result$source)$data$components[fields])
        }
    }
    if (changed) {
        da_data$da_results_list <- NULL
        da_data$analysis_complete <- FALSE
        clearDaUnsaved(da_data)
        da_data$current_heatmap_plot <- NULL
        da_data$current_row_clusters <- da_data$current_col_clusters <- NULL
        workflow$da_analysis_results_list <- NULL
        if (!valid_state) da_data$current_s4_object <- NULL
    }
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# KIT-212 (VAL-172): whether the differential analysis the store holds was run on the current table, and which DA files
# in the project folder it made. The Summary's Save, Report and Copy, the lipid, metab and trx DA tab and the replay read
# these. Recorded divergence: a read error makes the status "none", logged at warn (as KIT-182 and KIT-207's Report guard),
# over conventions/R.md's specific conditions, so that a guard never stops an action for an unreadable record.
# ------------------------------------------------------------------------------------------------

#' The components that identify the table of a state of `class`: proteomics' three (as `invalidateDIAVisibleResults`),
#' every other class's assay component and design.
#' @param class A declared assay class.
#' @return Component names.
#' @noRd
workflowDaTableFields <- function(class) {
    if (identical(class, "ProteinQuantitativeData")) return(c("protein_quant_table", "design_matrix", "protein_id_table"))
    c(workflowClassDeclaration(class)$assay, "design_matrix")
}

#' The head's table state: the head, or, when the head's class is a declared result class (the proteomics enrichment),
#' the last state of the active history whose class is an assay class. Never through the result's `previous_state`: a
#' result committed again on itself names itself (KIT-206 audit I01). Inside the owner's state scope.
#' @param manager A reference-state session owner.
#' @return `list(reference, record)`; an error when the head has no table state.
#' @noRd
workflowDaTableState <- function(manager) {
    snapshot <- manager$.context$snapshot
    head <- getWorkflowStateReference(manager)
    if (is.null(head)) cli::cli_abort("the store has no current state", class = "saved_entity_missing")
    record <- readComponentMetadata(manager, head)
    if (!isTRUE(record$data$class %in% workflowDeclaredClassNames("result"))) return(list(reference = head, record = record))
    for (state in rev(as.character(unlist(snapshot$state_history)))) {
        reference <- snapshot$states[[state]]
        if (is.null(reference)) next
        candidate <- tryCatch(readComponentMetadata(manager, reference), saved_entity_unsupported = function(error) NULL)
        if (isTRUE(candidate$data$class %in% workflowDeclaredClassNames("assay"))) {
            return(list(reference = reference, record = candidate))
        }
    }
    cli::cli_abort("the active history holds no table state", class = "saved_entity_missing")
}

#' Whether a DA's source state and a table state hold different tables (their components compared with `identical()`).
#' @param source The source state's reference.
#' @param table `workflowDaTableState()`'s value.
#' @noRd
workflowDaTablesDiffer <- function(manager, source, table) {
    fields <- workflowDaTableFields(table$record$data$class)
    !identical(readComponentMetadata(manager, source)$data$components[fields], table$record$data$components[fields])
}

#' KIT-212 (VAL-172 (2)): whether the store's last DA was run on the current table. "current" when its source belongs to
#' this store, is a state of the active history, and has the head's table components; "stale" otherwise; "none" when
#' the manager is not a reference-state session owner, the store holds no DA, or a record cannot be read. Opens its own
#' state scope.
#' @param manager The bus's state manager.
#' @return `"none"`, `"current"` or `"stale"`.
#' @noRd
workflowDaResultStatus <- function(manager) {
    if (!usesWorkflowReferenceStates(manager)) return("none")
    tryCatch(withWorkflowStateScope(manager, function() {
        context <- manager$.context
        snapshot <- context$snapshot
        if (!isSavedWorkflowReference(snapshot$da_results)) return("none")
        source <- resolveWorkflowStateValue(context, snapshot$da_results)$source
        if (!identical(source$owner, context$store$identity)) return("stale")
        history <- as.character(unlist(snapshot$state_history))
        if (!any(vapply(history, function(state) identical(snapshot$states[[state]]$entity_id, source$entity_id), logical(1)))) {
            return("stale")
        }
        if (workflowDaTablesDiffer(manager, source, workflowDaTableState(manager))) "stale" else "current"
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The differential analysis status could not be read:",
            conditionMessage(error))))
        "none"
    })
}

#' The DA files of an omic's project folder that the Summary's Copy collects and that match the DA publication's naming
#' (G0): the tables of Copy's pattern (`copyToResultsSummary`), and in the figure folders Copy copies the files named as
#' the publication names its per-contrast, per-assay and per-run files, and (proteomics) the heatmaps Save Heatmap writes.
#' Any other file there is not a candidate.
#' @param paths The omic's project paths (`da_output_dir`, `publication_graphs_dir`).
#' @param omicType The omic.
#' @return Paths, as `file.path(<folder>, <name>)`.
#' @noRd
workflowDaCandidateFiles <- function(paths, omicType) {
    found <- function(dir, pattern) {
        if (is.null(dir) || !dir.exists(dir)) return(character())
        file.path(dir, sort(list.files(dir, pattern = pattern)))
    }
    graphs <- function(folder) if (is.null(paths$publication_graphs_dir)) NULL else file.path(paths$publication_graphs_dir, folder)
    saved_heatmaps <- found(graphs("Heatmap"), "_(heatmap\\.(png|pdf)|heatmap_methods\\.md|clusters\\.csv)$")
    tables <- found(paths$da_output_dir, if (identical(omicType, "transcriptomics")) "^de_results_.+\\.csv$" else
        "(da|de)_.+_long_annot\\.xlsx$")
    figures <- switch(omicType,
        proteomics = c(found(graphs("Volcano_Plots"), "\\.(png|pdf)$"),
            found(graphs("Interactive_Volcano_Plots"), "(\\.html|\\.unavailable\\.txt)$"),
            found(graphs("NumSigDaMolecules"), "^da_proteins_num_sig_da_molecules\\.(tab|xlsx|png|pdf)$"),
            saved_heatmaps),
        lipidomics = c(found(graphs("Heatmaps"), "(_heatmap\\.(png|pdf)|^all_heatmaps_combined\\.pdf)$"), saved_heatmaps,
            found(graphs("NumSigDeMolecules"), "^lipids_num_sig_(de_molecules\\.(tab|xlsx)|barplot\\.png)$")),
        metabolomics = c(found(graphs("Heatmaps"), "(_heatmap\\.(png|pdf)|^all_heatmaps_combined\\.pdf)$"), saved_heatmaps),
        transcriptomics = c(found(graphs("Volcano_Plots"), "^volcano_plot_.+\\.(png|pdf)$"),
            found(graphs("NumSigDeMolecules"), "^summary_barplot_.+\\.(png|pdf)$"), saved_heatmaps),
        character())
    c(tables, figures)
}

#' The files the store's last DA's publication writes, from its manifest by the writers' own naming (lipid and metab
#' `omicsDaFileNames`, trx `trxDaPublicationNames`, proteomics `diaDaPublicationFiles` and
#' `diaInteractiveVolcanoFileName`), its per-run files, and (proteomics) the Save Heatmap files of its contrasts. Inside
#' the owner's state scope.
#' @param manager A reference-state session owner holding a DA.
#' @param paths,omicType As `workflowDaCandidateFiles`.
#' @return Paths.
#' @noRd
workflowDaMadeFiles <- function(manager, paths, omicType) {
    manifest <- resolveWorkflowStateValue(manager$.context, manager$.context$snapshot$da_results)
    da <- paths$da_output_dir %||% ""
    graphs <- function(folder) file.path(paths$publication_graphs_dir %||% "", folder)
    # The Save Heatmap files of the run's comparisons, under every name the Heatmap tab may offer them by.
    savedHeatmaps <- function(save_prefix) {
        contrasts <- as.data.frame(manifest$contrasts, stringsAsFactors = FALSE)
        saved <- unique(as.character(unlist(contrasts[intersect(c("contrasts", "friendly_names", "full_format"), names(contrasts))])))
        prefixes <- vapply(saved, function(contrast) omicDaHeatmapSavePrefix(save_prefix, contrast), "")
        file.path(graphs("Heatmap"), as.vector(outer(prefixes, c("_heatmap.png", "_heatmap.pdf", "_heatmap_methods.md",
            "_clusters.csv"), paste0)))
    }
    if (identical(omicType, "proteomics")) {
        contrasts <- as.data.frame(manifest$contrasts, stringsAsFactors = FALSE)
        friendly <- as.character(contrasts$friendly_names %||% character())
        return(c(diaDaPublicationFiles(manifest, list(da_output_dir = da, publication_graphs_dir = paths$publication_graphs_dir %||% "")),
            file.path(graphs("Interactive_Volcano_Plots"), vapply(friendly, diaInteractiveVolcanoFileName, "")),
            vapply(friendly, function(contrast) diaInteractiveVolcanoUnavailablePath(graphs("Interactive_Volcano_Plots"), contrast), ""),
            file.path(graphs("NumSigDaMolecules"), paste0("da_proteins_num_sig_da_molecules.", c("png", "pdf"))),
            savedHeatmaps("prot_")))
    }
    if (identical(omicType, "transcriptomics")) {
        names_of <- unlist(lapply(manifest$results, function(entry) if (!is.null(entry$products$da_contrast)) entry$comparison))
        return(c(savedHeatmaps("trx_"), unlist(lapply(as.character(names_of), function(name) {
            files <- trxDaPublicationNames(name)
            c(file.path(da, files$table), file.path(graphs("Volcano_Plots"), paste0(files$volcano, c(".png", ".pdf"))),
                file.path(graphs("NumSigDeMolecules"), paste0(files$bar, c(".png", ".pdf"))))
        }))))
    }
    noun <- c(lipidomics = "lipids", metabolomics = "metabolites")[[omicType]]
    per_contrast <- unlist(lapply(names(manifest$results), function(contrast) {
        lapply(Filter(function(entry) isTRUE((entry$rows %||% 0L) > 0L), manifest$results[[contrast]]$assays), function(entry) {
            files <- omicsDaFileNames(noun, entry$assay, contrast)
            c(file.path(da, paste0(files$table, ".xlsx")), file.path(graphs("Heatmaps"), paste0(files$plot, c("_heatmap.png", "_heatmap.pdf"))))
        })
    }))
    c(per_contrast, savedHeatmaps(c(lipidomics = "lipid_", metabolomics = "metab_")[[omicType]]),
        file.path(graphs("Heatmaps"), "all_heatmaps_combined.pdf"),
        file.path(graphs("NumSigDeMolecules"), c("lipids_num_sig_de_molecules.tab", "lipids_num_sig_de_molecules.xlsx",
            "lipids_num_sig_barplot.png")))
}

#' KIT-212 (VAL-172 (5)): the DA files of the project folder that no DA of this session made: every candidate
#' (`workflowDaCandidateFiles`) when the store holds no current DA, otherwise the candidates its publication does not
#' write. Only for a reference-state session owner (on every application manager KIT-207's rule); another manager (a test
#' fake, the legacy ingest's staging state) is not checked.
#' @param manager The bus's state manager.
#' @param paths,omicType As `workflowDaCandidateFiles`.
#' @return Paths, possibly none.
#' @noRd
workflowDaFilesUnmade <- function(manager, paths, omicType) {
    if (!usesWorkflowReferenceStates(manager)) return(character())
    candidates <- workflowDaCandidateFiles(paths, omicType)
    if (!length(candidates) || !identical(workflowDaResultStatus(manager), "current")) return(candidates)
    made <- withWorkflowStateScope(manager, function() workflowDaMadeFiles(manager, paths, omicType))
    setdiff(candidates, made)
}

#' KIT-243 (part D): the marker that the newest DA's publication has not completed, at the root of the publication folder,
#' which neither Copy (named subfolders), KIT-212's candidates, the proteomics session archive nor Push reads.
#' @param paths The omic's project paths.
#' @return The marker's path, or NULL when the publication folder is unset.
#' @noRd
workflowDaPublicationMarker <- function(paths) {
    folder <- paths$publication_graphs_dir
    if (!is.character(folder) || length(folder) != 1L || is.na(folder) || !nzchar(folder)) return(NULL)
    file.path(folder, ".multischolar_da_publication_pending")
}

#' KIT-243 (VAL-212 (1)): before a DA publication writes into the project, remove the files the newest DA's publication
#' writes by name (`workflowDaMadeFiles`, the accepted manifest's) that an earlier DA left in the publication folder or a
#' folder directly under it, Save Heatmap's `Heatmap/` excepted (told apart by folder: the publications write
#' `Heatmaps/`). Part D's marker is written first, so a failure here or in the publication leaves Copy and the Report
#' refused until a publication completes (`clearWorkflowDaPublicationPending`). A path that is a directory is never
#' deleted: it counts as not removed. A no-op for a manager that is not a reference-state session owner, and when the
#' publication folder is unset.
#' @param manager The session owner, the newest DA's manifest accepted on its head.
#' @param paths The omic's project paths (`publication_graphs_dir`, `da_output_dir`).
#' @param omicType The omic.
#' @return The removed files, invisibly. A condition of class `workflow_figure_unwritten` when the marker cannot be written
#'   (nothing is then removed) or a file is still present.
#' @noRd
removeWorkflowDaOwnFigures <- function(manager, paths, omicType) {
    marker <- workflowDaPublicationMarker(paths)
    if (!usesWorkflowReferenceStates(manager) || is.null(marker)) return(invisible(character()))
    graphs <- paths$publication_graphs_dir
    dir.create(graphs, recursive = TRUE, showWarnings = FALSE)
    written <- suppressWarnings(file.create(marker))
    checkWorkflowFigureFiles(marker, copied = isTRUE(written))
    made <- withWorkflowStateScope(manager, function() {
        if (isSavedWorkflowReference(manager$.context$snapshot$da_results)) workflowDaMadeFiles(manager, paths, omicType) else
            character()
    })
    # dirname() returns "/" separators on Windows (and keeps a network share's "\\"): compare in that form.
    root <- dirname(file.path(graphs, "."))
    folders <- dirname(made)
    own <- made[(folders == root | dirname(folders) == root) & folders != dirname(file.path(graphs, "Heatmap", "."))]
    # KIT-257 (AUDIT-KIT-257-impl M1): the shared core (`removeWorkflowOwnFiles`: a leading `~` expanded, no pattern read).
    removeWorkflowOwnFiles(own, paste0("An earlier file of the differential analysis could not be removed before this ",
        "analysis's files were written: %s. Close any program that has it open, then run the differential analysis again."))
}

#' KIT-243 (part D): delete the marker once the DA's publication has completed. The deletion is checked; a marker still
#' present is a warning naming it (logged, and shown on a Shiny session), and Copy and the Report keep refusing.
#' @param paths The omic's project paths.
#' @return TRUE when no marker is left, invisibly; FALSE otherwise.
#' @noRd
clearWorkflowDaPublicationPending <- function(paths) {
    marker <- workflowDaPublicationMarker(paths)
    if (is.null(marker) || !file.exists(marker)) return(invisible(TRUE))
    unlink(path.expand(marker), expand = FALSE)
    if (!file.exists(marker)) return(invisible(TRUE))
    text <- paste0("The differential analysis completed, but ", marker, " could not be removed, so Copy and the Report still ",
        "refuse. Remove that file, or run the differential analysis again.")
    logger::log_warn(logger::skip_formatter(text))
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::showNotification(text, type = "warning", duration = NULL)
    invisible(FALSE)
}

#' Reuse the exact uncontrasted native limma fit inside an explicit DA action.
#' @param data,design_m,design,samples Existing runTestsContrasts execution inputs.
#' @param formula,weights Existing model identity, including the scalar NA policy.
#' @return Existing base-fit artifact, never a replacement numerical implementation.
#' @noRd
fitDIAExecutionBaseModel <- function(data, design_m, design, samples, formula, weights,
    group_id = "group", technical_replicate_id = "replicates", ruv = "accepted-ruv-component", ruv_removed_k = 0L) {
    manager <- getDIAActiveManager()
    if (!usesDIAReferenceStates(manager) || !isTRUE(manager$.context$da_reference_execution)) {
        return(fitProtDaBaseModel(data, design_m, design, samples, group_id = group_id,
            technical_replicate_id = technical_replicate_id, ruv_removed_k = ruv_removed_k))
    }
    selected_design <- design[samples, , drop = FALSE]
    # KIT-035: the block from the declaration (the same string as the group_replicates block it replaces, so the
    # base-fit identity of an existing store is unchanged).
    replicate <- resolveProtTechnicalReplicateBlock(selected_design, group_id, technical_replicate_id)
    block <- replicate$block
    # KIT-129 integration item 2: `ruv` names the RUV design of the fitted data (today's constant by default, so the
    # base-fit identity of an existing store is unchanged).
    # KIT-434 (F434-08): the replicate-averaging rule is named in the identity, so a fit made under the earlier rule is never
    # served for the current one (and the other way round); a design without declared replicates keeps its identity.
    # VAL-1262: and the rule of the features entering the estimate, only where it leaves some of these data out
    if (isTRUE(replicate$technical)) ruv <- paste(c(ruv, workflowReplicateAveragingToken(),
        workflowReplicateEstimateToken(data, design_m)), collapse = ":")
    identity <- newWorkflowDiaBaseFitIdentity(data, selected_design, formula, block, weights,
        "accepted-normalized-component", ruv, manager$.context$software)
    found <- findSavedWorkflowEntities(manager$.context$store, list(kind = "da_fit", identity = identity), max_matches = 2L)
    if (identical(found$status, "multiple")) cli::cli_abort("ambiguous DA base-fit identity")
    hit <- if (identical(found$status, "hit")) resolveSavedWorkflowEntity(manager$.context$store,
        "da_fit", identity, factors = found$matches[[1L]]$metadata$factors) else list(status = "miss")
    if (identical(hit$status, "hit")) {
        value <- hit$value
        manager$.context$da_base_fit_reference <- hit$reference
        factors <- hit$reference$metadata$factors
        # KIT-434: an averaged fit is at unit level; its unit map is the block's, so it is rebuilt, not stored twice
        averaged <- isTRUE(factors$replicates_averaged)
        return(list(schema = "prot_da_base_fit_v1", fit = value$fit,
            feature_ids = value$feature_ids, sample_ids = value$sample_ids,
            design_columns = value$design_columns, block = block,
            group_id = group_id, technical_replicate_id = technical_replicate_id,
            block_reason = if (averaged) replicateAveragedBlockReason() else replicate$reason,
            # KIT-331 (audit R-1): the flag the stored fit recorded (a design with no unit df stores none, NA correlation)
            uses_duplicate_correlation = isTRUE(factors$uses_duplicate_correlation),
            consensus_correlation = factors$consensus_correlation,
            replicate_averaging = if (!is.null(factors$replicate_variant)) c(list(replicates_averaged = averaged,
                variant = factors$replicate_variant, consensus_correlation = factors$consensus_correlation,
                threshold = factors$replicate_threshold, rule = factors$replicate_rule,
                n_units = factors$replicate_units, n_measurements = factors$replicate_measurements,
                unit_of_sample = if (averaged) stats::setNames(replicateUnitIds(block), colnames(data))),
                if (!is.null(factors$replicate_left_out)) list(n_invariant_left_out = factors$replicate_left_out))))
    }
    fit <- fitProtDaBaseModel(data, design_m, design, samples, group_id = group_id,
        technical_replicate_id = technical_replicate_id, ruv_removed_k = ruv_removed_k)
    reference <- saveWorkflowDiaBaseFit(manager$.context$store, fit,
        basename(tempfile("dia-base-fit-")), identity)
    rootDIAProduct(manager, reference, list(manager$.context$da_source_reference))
    manager$.context$da_base_fit_reference <- reference
    fit
}

#' Identify the bounded reference manifest delivered to DA consumers.
#' @param value GUI-held result manifest.
#' @return Logical scalar, without resolving a payload.
#' @noRd
isDIAResultManifest <- function(value) {
    is.list(value) && identical(value[["schema", exact = TRUE]], "dia.da_results.v1")
}

#' Select an existing contrast reference by its original or friendly label.
#' @param manifest Bounded result manifest.
#' @param contrast Selected UI contrast.
#' @return One immutable contrast manifest.
#' @noRd
selectDIAContrastReference <- function(manifest, contrast) {
    labels <- manifest$contrasts
    selected <- which(labels$contrasts == contrast | labels$friendly_names == contrast |
        labels$full_format == contrast | labels$friendly_names == sub("=.*$", "", contrast))
    if (length(selected) != 1L) cli::cli_abort("contrast is absent or ambiguous", class = "saved_entity_invalid")
    manifest$results[[labels$contrasts[[selected]]]]
}

#' Query table pages and counts from already adjusted full-population results.
#' @param manifest,contrast Accepted results and selected contrast.
#' @param significance,qvalue,lfc Existing display filters.
#' @param offset,limit Bounded page coordinates.
#' @return Display data and full-population counts; statistics are never recomputed.
#' @noRd
readDIAResultPage <- function(manifest, contrast, significance = "all", qvalue = 0.05,
    lfc = 0, offset = 0L, limit = 100L, manager = getDIAActiveManager()) {
    # KIT-017 screen run: the widget's page requests carry no reactive domain; the render passes the owner.
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("no state owner for the result page", class = "dia_owner_missing")
    result <- selectDIAContrastReference(manifest, contrast)
    reference <- result$tables$da_proteins_long
    if (length(limit) != 1L || !is.finite(limit) || limit < 1 || limit > 10000 || limit != floor(limit) ||
        length(offset) != 1L || !is.finite(offset) || offset < 0 || offset != floor(offset) ||
        !significance %in% c("all", "significant", "up", "down")) cli::cli_abort("invalid result page")
    ruv_ids <- as.character(manifest$model$ruv_df_adjustment$not_tested_by_ruv)
    significance_column <- daSignificanceColumn(daResultsSignificanceMethod(manifest))
    view <- resolveDIAResultSelection(manager, reference, qvalue, lfc, ruv_ids = ruv_ids, id_column = manifest$protein_id_column,
        significance_column = significance_column)
    # KIT-280: the flag column pages with the table when the saved result holds it (older results do not).
    columns <- c(manifest$protein_id_column, "log2FC", "raw_pvalue", "fdr_qvalue",
        intersect(c("fdr_value_bh_adjustment", "low_intensity_value"), result$columns))
    if (significance == "all") {
        page <- readSavedWorkflowTable(manager$.context$store, reference, columns,
            offset = offset, limit = limit)$data
    } else {
        reader <- if (requireNamespace("fastduckdb", quietly = TRUE)) "fastduckdb" else "duckdb"
        scope <- newWorkflowTableReadScope(manager$.context$store, view$rows, reader = reader)
        on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
        selected <- integer()
        skipped <- 0L
        at <- 0L
        fields <- if (significance == "significant") "source_order" else c("source_order", significance)
        while (at < scope$metadata$rows && length(selected) < limit) {
            count <- min(10000L, scope$metadata$rows - at)
            part <- readSavedWorkflowTable(scope$store, view$rows, fields,
                offset = at, limit = count, scope = scope, reader = reader)$data
            matches <- if (significance == "significant") part$source_order else
                part$source_order[part[[significance]]]
            remaining <- max(0, offset - skipped)
            skipped <- skipped + length(matches)
            if (remaining < length(matches)) selected <- c(selected,
                utils::head(matches[seq.int(remaining + 1L, length(matches))], limit - length(selected)))
            at <- at + count
        }
        releaseWorkflowTableReadScope(scope)
        page <- readWorkflowSelectedOrdinals(manager$.context$store, reference, columns, selected)
    }
    list(data = page, counts = view$counts, full_population_rows = reference$metadata$shape[[1L]])
}

#' Provide one selected DA display with an explicit expression boundary.
#' @param manifest,contrast Accepted reference collection and selected contrast.
#' @param expression TRUE only for Glimma's linked expression display.
#' @return Projected results and, when required, a transient expression view.
#' @noRd
readDIAResultDisplay <- function(manifest, contrast, expression = FALSE) {
    manager <- getDIAActiveManager()
    selected <- selectDIAContrastReference(manifest, contrast)
    columns <- intersect(unique(c(manifest$protein_id_column, "comparison", "log2FC",
        "raw_pvalue", "fdr_qvalue", "fdr_value_bh_adjustment", "low_intensity_value", "gene_name", "gene_names", "Protein.Ids", "Entry",
        "description")), selected$columns)
    result <- readDIAContrastOutput(selected, "da_proteins_long", columns)
    result$contrasts <- manifest$contrasts # names and expressions, for the titles
    if (expression) result$theObject <- readDIAExecutionComponents(manager, manifest$source,
        fields = c("protein_quant_table", "design_matrix"))
    result
}

#' Read the selected heatmap matrix and reuse clustering across render changes.
#' @param manifest,contrast Accepted DA results and current contrast.
#' @param parameters Existing selection, scaling and clustering settings.
#' @param color_scheme,show_gene_names,show_dendrogram Render-only choices.
#' @return Original heatmap handoff from a bounded saved scientific product.
#' @noRd
generateDIAReferenceHeatmap <- function(manifest, contrast, parameters, color_scheme, show_gene_names, show_dendrogram = TRUE) {
    manager <- getDIAActiveManager()
    selected <- selectDIAContrastReference(manifest, contrast)
    identity <- diaComponentScientificIdentity(manager, manifest$source, "DA-heatmap-clustering",
        c(parameters, list(result = selected$tables$da_proteins_long$entity_id)))
    hit <- resolveSavedWorkflowEntity(manager$.context$store, "scientific_product", identity)
    # The title's direction is read from the manifest's contrasts, which the cached product does not hold.
    expression <- daComparisonExpression(manifest$contrasts, contrast)
    if (identical(hit$status, "hit")) return(renderProtDAHeatmapProduct(c(hit$value$value,
        list(contrast_expression = expression)), color_scheme, show_gene_names, show_dendrogram, parameters$scale_data))
    result_scope <- newWorkflowTableReadScope(manager$.context$store, selected$tables$da_proteins_long)
    on.exit(releaseWorkflowTableReadScope(result_scope), add = TRUE)
    assertWorkflowPhysicalTableScope(result_scope)
    con <- result_scope$connection
    q <- \(value) as.character(DBI::dbQuoteIdentifier(con, value))
    columns <- intersect(unique(c(manifest$protein_id_column, "comparison", parameters$qvalue_column,
        parameters$log2fc_column, "gene_names")), selected$columns)
    if (!is.numeric(parameters$top_n_genes) || length(parameters$top_n_genes) != 1L ||
        !is.finite(parameters$top_n_genes) || parameters$top_n_genes < 1L || parameters$top_n_genes > 10000L) {
        cli::cli_abort("heatmap selection exceeds read limits", class = "saved_entity_limit")
    }
    fc <- q(parameters$log2fc_column)
    top <- DBI::dbGetQuery(con, paste0("SELECT ", paste(q(workflowTableStorageColumns(result_scope$metadata, columns)), collapse = ", "),
        " FROM read_parquet(?, hive_partitioning = false) WHERE ", q(parameters$qvalue_column), " < ? ORDER BY ",
        "CASE WHEN isnan(", fc, ") THEN NULL ELSE abs(", fc, ") END DESC NULLS LAST, ",
        '".multischolar_order" LIMIT ?'), params = list(duckDbLiteralPath(result_scope$path),
            parameters$da_q_val_thresh, as.integer(parameters$top_n_genes)))
    if (as.numeric(object.size(top)) > 67108864) cli::cli_abort("heatmap selection exceeds byte limits")
    top <- restoreSavedWorkflowTable(top, result_scope$metadata, columns)
    releaseWorkflowTableReadScope(result_scope)
    if (!nrow(top)) return(NULL)
    spec <- readDIAStateMetadata(manager, manifest$source)$data
    expression_scope <- newWorkflowTableReadScope(manager$.context$store, spec$components$protein_quant_table)
    on.exit(releaseWorkflowTableReadScope(expression_scope), add = TRUE)
    assertWorkflowPhysicalTableScope(expression_scope)
    DBI::dbExecute(expression_scope$connection, paste0("CREATE TEMP VIEW dia_heatmap_expression AS SELECT * FROM read_parquet(",
        DBI::dbQuoteString(expression_scope$connection, duckDbLiteralPath(expression_scope$path)), ", hive_partitioning = false)"))
    quant <- materializeDIATable(manager$.context, spec$components$protein_quant_table,
        scope = expression_scope, relation = "dia_heatmap_expression", filter_column = manifest$protein_id_column,
        filter_value = unique(as.character(top[[manifest$protein_id_column]])))
    attr(quant, "dia_source_order") <- NULL
    releaseWorkflowTableReadScope(expression_scope)
    object <- readDIAExecutionComponents(manager, manifest$source, fields = "design_matrix")
    object@protein_quant_table <- quant
    product <- do.call(computeProtDAHeatmapProduct, c(list(da_results_list = list(da_proteins_long = top,
        theObject = object), selected_contrast = contrast), parameters))
    object <- quant <- NULL
    if (is.null(product)) return(NULL)
    reference <- saveWorkflowConsumerEntity(manager$.context$store,
        newSavedWorkflowScientificProduct(product, "dia-heatmap-clustering"),
        basename(tempfile("dia-heatmap-")), identity, "scientific_product")
    rootDIAProduct(manager, reference, list(manifest$source, selected$tables$da_proteins_long))
    renderProtDAHeatmapProduct(c(product, list(contrast_expression = expression)), color_scheme, show_gene_names,
        show_dendrogram, parameters$scale_data)
}

#' Resolve one contrast's saved tables or display products for an output consumer.
#' @param result Bounded contrast manifest or native result list.
#' @param fields Required result fields.
#' @param columns Optional projected long-result columns.
#' @return Only the requested values; the caller owns their temporary lifetime.
#' @noRd
readDIAContrastOutput <- function(result, fields = c("da_proteins_long", "num_sig_da_molecules_first_go"),
    columns = NULL) {
    if (!is.list(result) || !identical(result$schema, "dia.contrast_reference.v1")) return(result)
    manager <- getDIAActiveManager()
    values <- list()
    for (field in fields) {
        reference <- result$tables[[field]] %||% result$products[[field]]
        if (is.null(reference)) next
        values[[field]] <- if (isWorkflowTableReference(reference))
            materializeDIATable(manager$.context, reference,
                if (field == "da_proteins_long") columns else NULL) else
            hydrateSavedWorkflowEntity(manager$.context$store, reference)$value
    }
    values
}

#' The per-contrast DA operation (KIT-004): the unchanged `differentialAbundanceAnalysis` kernel on one
#' projected object; tables become components and display values derived products, assembled into
#' the existing `dia.contrast_reference.v1` record saved under the existing identity and factors.
#' @noRd
#' The route factor of the DA identities (KIT-053): `limpa` on the `DIA_LIMPA` type, `iq` otherwise (the constant
#' every DIA, LFQ and TMT identity carried before).
#' @noRd
diaActiveRoute <- function(manager = getDIAActiveManager()) {
    type <- tryCatch(manager$workflow_type, error = function(e) NULL)
    if (identical(type, "DIA_LIMPA")) "limpa" else "iq"
}

#' @param route The route factor (`diaActiveRoute`).
#' @param ruv_da_method KIT-129 integration item 1. NULL (the default): today's declaration, unchanged. A method
#'   (`workflowSourceRuvDaMethod`): the declaration of a new RUV design's source, which declares `ruv_da_method` (so the
#'   product's identity names the method) and refuses a source whose declaration names another. The kernel is the same:
#'   `differentialAbundanceAnalysis` routes the object by its declaration (KIT-126, KIT-129 W3, decisions M29, M30).
#' @noRd
diaContrastOperation <- function(route = "iq", ruv_da_method = NULL) {
    declared <- !is.null(ruv_da_method)
    newWorkflowOperation("DA-contrast-output", "ProteinQuantitativeData",
        fields = c("protein_quant_table", "design_matrix", "protein_id_table"), unit = "whole_matrix",
        product_type = "dia-contrast-references", factors = list(route = route, layer = "contrast_references"),
        parameters = c("formula", "qvalue", "lfc", "weights", "contrast", "annotations", "significance_method",
            if (declared) "ruv_da_method"),
        kernel = function(object, parameters, store) {
            if (declared && !identical(diaObjectRuvDaMethod(object), parameters$ruv_da_method)) {
                cli::cli_abort("the DA method {.val {parameters$ruv_da_method}} is not the one the source's RUV declaration names",
                    class = "workflow_execution_invalid", call = NULL)
            }
            single <- data.frame(contrasts = parameters$contrast, stringsAsFactors = FALSE)
            arguments <- list(contrasts_tbl = single, formula_string = parameters$formula,
                da_q_val_thresh = parameters$qvalue, treat_lfc_cutoff = parameters$lfc,
                eBayes_trend = TRUE, eBayes_robust = TRUE, args_group_pattern = "(\\d+)",
                args_row_id = object@protein_id_column, qvalue_column = daSignificanceColumn(parameters$significance_method),
                raw_pvalue_column = "raw_pvalue")
            for (section in c("differentialAbundanceAnalysis", "differentialAbundanceAnalysisHelper")) {
                if (is.null(object@args[[section]])) object@args[[section]] <- arguments
            }
            result <- differentialAbundanceAnalysis(object, contrasts_tbl = single,
                formula_string = parameters$formula, da_q_val_thresh = parameters$qvalue,
                treat_lfc_cutoff = parameters$lfc, qvalue_column = daSignificanceColumn(parameters$significance_method),
                raw_pvalue_column = "raw_pvalue")
            object <- NULL
            accepted <- list(schema = "dia.contrast_reference.v1", source = store$source,
                contrast = parameters$name, comparison = parameters$comparison,
                tables = list(), products = list(), qvalue_warnings = result$qvalue_warnings)
            for (field in c("da_proteins_long", "da_proteins_wide", "contrasts_results_table",
                "significant_rows", "norm_counts")) {
                if (is.data.frame(result[[field]])) accepted$tables[[field]] <- store$table(result[[field]])
            }
            for (field in c("num_sig_da_molecules_first_go", "num_sig_da_molecules", "qvalue_warnings")) {
                if (is.null(result[[field]])) next
                value <- result[[field]]
                if (field == "num_sig_da_molecules_first_go" ||
                    field == "num_sig_da_molecules" && is.list(value) && !is.data.frame(value))
                    value <- list(table = value$table)
                if (is.list(value)) for (entry in names(value)) {
                    if (inherits(value[[entry]], c("gg", "ggplot", "patchwork")))
                        value[[entry]] <- stripProtNormQcPlotOwners(value[[entry]])
                }
                accepted$products[[field]] <- store$product(value, field, paste0("dia-", field))
            }
            accepted$columns <- names(result$da_proteins_long)
            accepted$rows <- nrow(result$da_proteins_long)
            accepted$model <- result$da_model # KIT-053: limma or dpcDE, the formula used, the W terms, the block
            accepted
        })
}

#' Run native DA one contrast at a time through the DA declaration and retain only accepted references.
#' KIT-112 D3: the request half, the compute half per contrast and the accept half, in today's order, then today's
#' publication; under a managed application the run plugin sends the compute half to the worker.
#' @param settings Plain list: `formula_string`, `da_q_val_thresh`, `treat_lfc_cutoff`.
#' @param da_data,workflow,paths Existing module owners and publication paths.
#' @param contrasts Contrasts table; NULL uses `workflow$contrasts_tbl`, then the available contrasts.
#' @param annotations Bounded annotation table for the published outputs; NULL uses
#'   `workflow$uniprot_dat_cln`, then an empty table.
#' @return Reference manifest after required outputs have completed; the module edge updates the
#'   selectors and notifies.
#' @noRd
runDIAReferenceDaAnalysis <- function(settings, da_data, workflow, paths, contrasts = NULL, annotations = NULL,
    publish = TRUE) {
    manager <- workflow$state_manager
    withDIAStateScope(manager, function() {
        request <- diaDaRequest(manager, settings, da_data, workflow, contrasts, annotations)
        context <- manager$.context
        context$da_reference_execution <- TRUE
        context$da_source_reference <- request$source
        on.exit({ context$da_reference_execution <- FALSE; context$da_source_reference <- NULL }, add = TRUE)
        route <- diaActiveRoute(manager)
        results <- list()
        for (parameters in request$steps) {
            computed <- computeDIAReferenceDaContrast(manager, request$source, parameters, route)
            run <- computed$run
            noteDIADaContrastFit(context, run$value, computed$base_fit)
            if (identical(run$status, "computed")) {
                snapshot <- context$snapshot
                snapshot$da_dependencies[[run$reference$entity_id]] <- collectDIANativeReferences(run$value)
                publishDIAStateHead(context, snapshot)
            }
            results[[parameters$name]] <- run$value
        }
        manifest <- acceptDIADaManifest(manager, request$manifest, results)
        # KIT-019: under a managed application the DA module requests the publication from the worker
        # (`da_publication`); in process the publication runs here as before.
        # KIT-052 (KIT-134 run 44275615462): drawn in a short folder and copied into the action staging folder, as the
        # worker does; drawn in place, ggsave's PNG device on Windows wrote nothing, and said nothing, from 260 characters.
        # KIT-243 (S1): the earlier files under this DA's names removed first, on every publication (a retry or an identical
        # repeated request, whose `produce` is skipped, included); the marker is cleared once the publication returns.
        if (publish) {
            removeWorkflowDaOwnFigures(manager, paths, "proteomics")
            publishDIAActionOutputs(manager, getDIAStateReference(manager), "da",
                paths[c("da_output_dir", "publication_graphs_dir")], function(staged)
                    withWorkflowShortStaging(staged, function(short)
                        produceDIADaPublication(manager, manifest, request$annotations, settings$da_q_val_thresh, short),
                        "the DA publication's files could not be copied into the project's staging folder"),
                identity = diaDaPublicationIdentity(manifest, diaAnnotationDigest(request$annotations)))
            clearWorkflowDaPublicationPending(paths)
        }
        if (publish) completeDIADaDisplay(da_data, workflow, manifest)
        manifest
    })
}

#' The DA request half (KIT-112 D3), in the controller on both paths: the gate, the source, the contrasts and
#' annotations defaults, the validation on the design only, the manifest skeleton and the DA arguments' commit. It reads
#' state records and the design table, never an assay.
#' @param manager Session owner, inside its state scope.
#' @inheritParams runDIAReferenceDaAnalysis
#' @return `list(source, spec, contrasts, annotations, manifest, steps)`; each step is one contrast's declared
#'   parameters, as the compute half takes them.
#' @noRd
diaDaRequest <- function(manager, settings, da_data, workflow, contrasts, annotations) {
    assertDIAExportReady(manager, allow_action = "da")
    source <- da_data$current_s4_object
    if (!isSavedWorkflowReference(source)) cli::cli_abort("load a reference-backed protein state before DA")
    if (is.null(contrasts)) contrasts <- workflow$contrasts_tbl
    generated <- is.null(contrasts) # the design holds no comparisons: the pairs the tab offers are tested
    if (is.null(contrasts)) contrasts <- data.frame(contrasts = da_data$contrasts_available)
    contrasts <- normaliseProtDaContrastsTable(contrasts)
    if (is.null(annotations)) annotations <- protDaDisplayAnnotations(workflow$uniprot_dat_cln, workflow)
    if (is.null(annotations)) annotations <- data.frame()
    spec <- readDIAStateMetadata(manager, source)$data
    prototype <- readDIAExecutionComponents(manager, source, fields = "design_matrix")
    # a comparison whose group has no sample left is said as that, in the words the other omics use
    tryCatch(validateProtDaModelAndContrasts(prototype, settings$formula_string, contrasts), error = function(e) {
        stop(paste(omicsDaPlainGroupErrors(conditionMessage(e), prototype@design_matrix, prototype@group_id, contrasts),
            collapse = "; "), call. = FALSE)
    })
    # VAL-1258: a comparison the model cannot estimate takes no step; it is named in the manifest with its reason, and
    # the run stops with those sentences when none is left.
    split <- daSplitEstimableDesign(prototype@design_matrix, settings$formula_string, contrasts$full_format,
        spec$slots$args$ruvCovariates$ruv_batch_column, contrasts$friendly_names)
    daAbortWhenNoneEstimable(split)
    contrasts <- contrasts[contrasts$full_format %in% split$contrasts, , drop = FALSE]
    # after the pairs that cannot be tested are left out: "every pair" is said only of a run that tested every pair
    generated <- generated && protDaEveryPair(contrasts$contrasts, prototype@design_matrix)
    prototype <- NULL
    manifest <- list(schema = "dia.da_results.v1", source = source,
        protein_id_column = spec$slots$protein_id_column, sample_id = spec$slots$sample_id,
        contrasts = contrasts, results = list(), parameters = list(formula = settings$formula_string,
            qvalue = settings$da_q_val_thresh, lfc = settings$treat_lfc_cutoff, weights = NA,
            significance_method = daSignificanceMethod(settings$da_significance_method)))
    # A fact of this run, so that the page, the copy and the report never infer it from a later design.
    if (generated) manifest$comparisons_generated <- TRUE
    committed <- commitDIADaArguments(manager, settings, workflow, contrasts, manifest$protein_id_column)
    if (length(split$not_estimable)) manifest$not_estimable <- lapply(split$not_estimable, `[`, c("comparison", "reason"))
    if (!is.null(committed)) {
        source <- committed
        manifest$source <- source
        # The module's holder follows the head (a reference, KIT-012), so a rerun starts from the head too.
        da_data$current_s4_object <- source
    }
    steps <- lapply(seq_len(nrow(contrasts)), function(i) c(manifest$parameters,
        list(contrast = contrasts$full_format[[i]], annotations = spec$components$protein_id_table$entity_id,
            name = contrasts$contrasts[[i]], comparison = contrasts$friendly_names[[i]])))
    list(source = source, spec = spec, contrasts = contrasts, annotations = annotations, manifest = manifest,
        steps = steps)
}

#' KIT-277 (4.1, AUDIT Q01): a formula-only design Save records the formula on the head's settings, as
#' `commitDIADaArguments` records the DA's: the DA tab refills its box from the head every time it is opened, so the box
#' shows the saved formula and the next run fits it. When the head already holds a `daAnalysisUI` block its formula is
#' replaced too (no partial block is created); the head is re-committed with its table components unchanged.
#' @param manager Session owner.
#' @param formula_string The saved formula.
#' @return The head's reference, invisibly.
#' @noRd
commitDIADesignFormula <- function(manager, formula_string) {
    withWorkflowStateScope(manager, function() {
        state_record <- readDIAStateMetadata(manager)
        checkpoint <- state_record$data
        checkpoint$slots$args$deAnalysisParameters$formula_string <- formula_string
        if (!is.null(checkpoint$slots$args$daAnalysisUI)) checkpoint$slots$args$daAnalysisUI$formula_string <- formula_string
        commitDIAReferenceState(manager, manager$current_state, checkpoint, state_record$config, state_record$description)
        invisible(getDIAStateReference(manager))
    })
}

#' KIT-022: the DA UI arguments are committed onto the current state before the contrasts, so the manifest's source
#' is the head state the module and the worker see (one reference per scientific state). The contrast identity strips
#' these arguments, so the contrast products are unchanged by the commit.
#' @param protein_id_column The manifest's protein identifier column.
#' @inheritParams diaDaRequest
#' @return The committed head's reference, or NULL when the head already records these arguments.
#' @noRd
commitDIADaArguments <- function(manager, settings, workflow, contrasts, protein_id_column) {
    workflow$da_ui_params <- list(q_value_threshold = settings$da_q_val_thresh,
        log_fold_change_cutoff = settings$treat_lfc_cutoff, treat_enabled = settings$treat_lfc_cutoff > 0,
        formula_string = settings$formula_string, timestamp = Sys.time())
    # KIT-325 (VAL-714): the DA parameters record the method only when Storey's q-value was chosen; the head's
    # `qvalue_column` (below, set once while the slot is empty) records the column that decided at that time.
    if (identical(daSignificanceMethod(settings$da_significance_method), "storey")) workflow$da_ui_params$significance_method <- "storey"
    state_record <- readDIAStateMetadata(manager)
    checkpoint <- state_record$data
    da_parameters <- workflow$da_ui_params
    # What a session file records: the method also when it is the default. The head's arguments above stay as they were.
    workflow$da_ui_params$significance_method <- daSignificanceMethod(settings$da_significance_method)
    recorded <- checkpoint$slots$args$daAnalysisUI
    if (identical(recorded[setdiff(names(recorded), "timestamp")],
        da_parameters[setdiff(names(da_parameters), c("timestamp", "treat_enabled"))])) return(NULL)
    first <- data.frame(contrasts = contrasts$full_format[[1L]], stringsAsFactors = FALSE)
    defaults <- list(contrasts_tbl = first, formula_string = settings$formula_string,
        da_q_val_thresh = settings$da_q_val_thresh, treat_lfc_cutoff = settings$treat_lfc_cutoff,
        eBayes_trend = TRUE, eBayes_robust = TRUE, args_group_pattern = "(\\d+)",
        args_row_id = protein_id_column, qvalue_column = daSignificanceColumn(settings$da_significance_method),
        raw_pvalue_column = "raw_pvalue")
    if (is.null(checkpoint$slots$args$differentialAbundanceAnalysis))
        checkpoint$slots$args$differentialAbundanceAnalysis <- defaults
    checkpoint$slots$args$daAnalysisUI <- da_parameters[setdiff(names(da_parameters), "treat_enabled")]
    if (nrow(contrasts) > 1L && is.null(checkpoint$slots$args$differentialAbundanceAnalysisHelper))
        checkpoint$slots$args$differentialAbundanceAnalysisHelper <- defaults
    commitDIAReferenceState(manager, manager$current_state, checkpoint,
        state_record$config, state_record$description)
    getDIAStateReference(manager)
}

#' Whether the comparisons are every pair of the design's groups (the list the tab offers can be left over from a
#' design whose comparisons were since removed).
#' @param contrasts Comparisons as `<group>-<group>`, with or without the model's `group` prefix.
#' @param design The design table.
#' @noRd
protDaEveryPair <- function(contrasts, design) {
    groups <- setdiff(unique(as.character(design$group)), c(omicsExcludedGroups(design), "", NA))
    if (length(groups) < 2L) return(FALSE)
    side <- function(names) ifelse(names %in% paste0("group", groups), sub("^group", "", names), names)
    key <- function(pair) paste(sort(side(pair)), collapse = "\n")
    tested <- vapply(strsplit(sub("^[^=]*=", "", contrasts), "-", fixed = TRUE), key, character(1))
    setequal(tested, utils::combn(groups, 2L, function(pair) paste(sort(pair), collapse = "\n")))
}

#' The DA compute half (KIT-112 D3): one contrast's declaration on the source, reused on a hit. Worker-safe: no head
#' write, no Shiny, no tab state. The reference-path flags the base and contrasted fits read are set for the call and
#' their previous values restored, so the in-process runner, which holds them over its loop, is unchanged.
#' @param manager State owner (the session's, or the worker's reopened owner), inside its state scope.
#' @param source Saved reference of the DA source state.
#' @param parameters One step of `diaDaRequest`.
#' @param route The route factor of the declaration (`diaActiveRoute`).
#' @return `list(run, base_fit)`: `runSavedOperation`'s run, and the base fit's reference when the kernel ran in this
#'   call and fitted or reused one (else NULL).
#' @noRd
computeDIAReferenceDaContrast <- function(manager, source, parameters, route) {
    context <- manager$.context
    previous <- list(execution = context$da_reference_execution, source = context$da_source_reference)
    context$da_reference_execution <- TRUE
    context$da_source_reference <- source
    on.exit({
        context$da_reference_execution <- previous$execution
        context$da_source_reference <- previous$source
    }, add = TRUE)
    # KIT-129 integration item 1: a source of a new RUV design runs the declaration naming its method, on both paths.
    method <- workflowSourceRuvDaMethod(manager, source)
    if (!is.null(method)) parameters$ruv_da_method <- method
    context$da_base_fit_reference <- NULL # only this call's fit is handed back
    run <- runSavedOperation(manager, diaContrastOperation(route, method), source, parameters)
    list(run = run, base_fit = if (identical(run$status, "computed")) context$da_base_fit_reference)
}

#' The DA method an object's RUV declaration names (KIT-129 integration item 1): `workflowSourceRuvDaMethod`'s rule on
#' the hydrated object, for the kernel's check.
#' @param object A `ProteinQuantitativeData` object.
#' @return One string, or NULL.
#' @noRd
diaObjectRuvDaMethod <- function(object) workflowRuvDaMethodOfArgs(object@args)

#' The DA accept half (KIT-112 D3), in the controller on both paths: provenance cleared, the model record, the manifest
#' saved as the head's `da_results` with its `da_dependencies`, the head published. References only.
#' @param manager Session owner, inside its state scope.
#' @param manifest The request half's manifest skeleton.
#' @param results The contrasts' values by contrast name (`run$value`, or the delivered product's value).
#' @return The accepted manifest.
#' @noRd
acceptDIADaManifest <- function(manager, manifest, results) {
    context <- manager$.context
    manifest$results <- results
    clearDIAStepProvenance(manager) # KIT-025 audit PH-01: the contrasts commit no state
    snapshot <- context$snapshot
    # KIT-035: the model that ran, from the base fit's recorded factors (provenance; not part of any identity). The fit is
    # the one noted when these tables were computed, so a result used again never takes the fields of another analysis's fit.
    fit_factors <- context$da_fit_by_tables[[diaDaTablesKey(manifest$results[[1L]])]]$metadata$factors
    # KIT-053: the kernel's own account of the model (limma or dpcDE with the W terms) first; the limma base fit's
    # factors beside it (NULL on the dpcDE branch, which fits no saved base fit).
    kernel_model <- manifest$results[[1L]]$model %||% list(model = "limma")
    manifest$model <- c(kernel_model, list(route = diaActiveRoute(manager),
        group_id = fit_factors$group_id, technical_replicate_id = fit_factors$technical_replicate_id,
        block_reason = kernel_model$block_reason %||% fit_factors$block_reason,
        uses_duplicate_correlation = kernel_model$uses_duplicate_correlation %||% fit_factors$uses_duplicate_correlation,
        consensus_correlation = fit_factors$consensus_correlation),
        # KIT-434 (B1): the replicate decision of this run (the classic and limpa kernels return it in their model; the
        # saved base fit's factors name the rule) and the rule token the replay reads
        workflowReplicateAveragingRuleField(),
        if (is.null(kernel_model$replicate_averaging) && !is.null(fit_factors$replicate_variant))
            list(replicate_averaging = list(replicates_averaged = isTRUE(fit_factors$replicates_averaged),
                variant = fit_factors$replicate_variant, consensus_correlation = fit_factors$consensus_correlation,
                threshold = fit_factors$replicate_threshold, rule = fit_factors$replicate_rule,
                n_units = fit_factors$replicate_units, n_measurements = fit_factors$replicate_measurements)))
    if (!is.null(fit_factors$replicate_left_out) && is.null(kernel_model$replicate_averaging))
        manifest$model$replicate_averaging$n_invariant_left_out <- fit_factors$replicate_left_out
    manifest$model$replicate_estimate_rule <- workflowReplicateEstimateRule(manifest$model$replicate_averaging) # VAL-1262
    if (!is.null(manifest$not_estimable)) {
        manifest$model$not_estimable <- manifest$not_estimable
        manifest$model$estimability <- workflowReplayRuleMarkers$estimability$current
        manifest$not_estimable <- NULL
    }
    # The same tables as the head's analysis (run again, nothing recomputed): the model that made them is the one already
    # recorded. A reopened session holds no base fit to name it again, and another run may have left its own fit here.
    earlier <- diaDaModelOfSameResults(context, snapshot$da_results, manifest)
    if (!is.null(earlier)) manifest$model <- earlier
    manifest_reference <- saveDIAStateValue(context, manifest, "da-result-references", codec = "rds")
    snapshot$da_results <- manifest_reference
    snapshot$da_dependencies[[manifest_reference$entity_id]] <- collectDIANativeReferences(
        list(manifest$source, manifest$results))
    publishDIAStateHead(context, snapshot)
    manifest
}

#' The saved tables of one contrast's value, as one key.
#' @noRd
diaDaTablesKey <- function(value) paste(c("tables", sort(unname(vapply(collectDIANativeReferences(value),
    function(reference) reference$entity_id, character(1))))), collapse = ":")

#' Note the base fit a contrast was computed with, for the session, beside its tables; nothing when the call fitted none.
#' @noRd
noteDIADaContrastFit <- function(context, value, base_fit) {
    if (!is.null(base_fit)) context$da_fit_by_tables[[diaDaTablesKey(value)]] <- base_fit
    invisible(NULL)
}

#' The model record of the head's DA manifest when `manifest` holds exactly its tables of its source; else NULL.
#' @noRd
diaDaModelOfSameResults <- function(context, previous, manifest) {
    if (!isSavedWorkflowReference(previous)) return(NULL)
    earlier <- resolveWorkflowStateValue(context, previous)
    tables <- function(x) sort(unname(vapply(collectDIANativeReferences(x$results), function(reference) reference$entity_id,
        character(1))))
    if (!identical(earlier$source$entity_id, manifest$source$entity_id) ||
        !identical(names(earlier$results), names(manifest$results)) || !identical(tables(earlier), tables(manifest))) return(NULL)
    earlier$model
}

#' The DA contrast on the managed worker (`DA-contrast-output`, KIT-112 D3): the compute half on the request's named
#' input. The route travels in the request (the worker reopens a bare owner) and is stripped, so the declaration receives
#' the in-process parameters. A hit is rooted with the source and the saved references its value names (F111-01). The
#' value holds references only: the source's record, the product, its native references and the base fit's reference.
#' @noRd
computeWorkflowDiaContrastAction <- function(manager, request, variant) {
    source <- request$input_references$state
    parameters <- request$parameters
    route <- parameters$route
    if (!isTRUE(route %in% c("iq", "limpa")))
        cli::cli_abort("the DA contrast request names no route", class = "workflow_operation_parameters")
    parameters$route <- NULL
    computed <- computeDIAReferenceDaContrast(manager, source, parameters, route)
    run <- computed$run
    native <- collectDIANativeReferences(run$value)
    if (identical(run$status, "hit")) rootDIAProduct(manager, run$reference, list(source, native))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = run$reference, native = native,
        display = list(base_fit = computed$base_fit))
}

#' The publication identity of one accepted DA manifest (the request key of its action outputs).
#' @param annotations `diaAnnotationDigest` of the run's annotation table (GUI audit A112-06): a rerun after the
#'   annotations change is another publication. Without a table the identity is the manifest's alone, as before.
#' @noRd
diaDaPublicationIdentity <- function(manifest, annotations = NULL) digest::digest(c(list(manifest, output_schema = 3L),
    if (!is.null(annotations)) list(annotations = annotations)), algo = "sha256")

#' The DA tab's status text once a manifest is accepted (the render and the managed step's expected text).
#' @noRd
diaDaStatusText <- function(contrasts) paste("[OK] Analysis Complete\n",
    sprintf("Contrasts analysed: %d\n", contrasts), "Results available in all tabs")

#' Hand an accepted DA manifest to the module's holders and the tab status (after its publication).
#' @noRd
completeDIADaDisplay <- function(da_data, workflow, manifest) {
    da_data$da_results_list <- manifest
    da_data$analysis_complete <- TRUE
    omicResultsChanged(workflow)
    # The one positive sign that the design held comparisons at this run: an earlier version's run of a design without
    # them stores every pair and no mark, so only a run seen here can later be said to have had them removed.
    # Kept on the owner, not on the tab or the bus: a session load makes another owner.
    manager <- workflow$state_manager
    if (inherits(manager, "DIAStateAdapter")) {
        manager$.context$listed_da_run <- if (!isTRUE(manifest$comparisons_generated) && NROW(workflow$contrasts_tbl))
            manager$.context$snapshot$da_results
    }
    workflow$da_analysis_results_list <- manifest
    status <- workflow$tab_status
    status$differential_expression <- status$differential_abundance <- "complete"
    status$enrichment_analysis <- "pending"
    workflow$tab_status <- status
    # The enrichment of the earlier differential analysis no longer describes this one: study_parameters.txt leaves it out.
    workflow$enrichment_ui_params <- NULL
    workflow$enrichment_organism_filter <- NULL
    # G1-14: a session that holds no state from before normalisation writes its results without those columns
    if (inherits(workflow$state_manager, "DIAStateAdapter") && is.null(protDaStateBeforeNormalisation(workflow$state_manager)))
        noticeProtDaBeforeReason(PROT_DA_NO_BEFORE_REASON)
    invisible(manifest)
}

#' Produce the DA publication into staged directories (KIT-019: the one body the in-process path and the
#' worker share): the annotated exports, the static volcano and NumSig figures through the unchanged
#' `outputDaResultsAllContrasts` kernel, and the interactive Glimma pages; every required file must exist.
#' @param manager Owner (the active manager of the session scope).
#' @param manifest Accepted `dia.da_results.v1` manifest.
#' @param annotations UniProt annotation table or NULL.
#' @param qvalue Display significance threshold.
#' @param staged `list(da_output_dir, publication_graphs_dir)` staging directories.
#' @param save_assets Save each page as a rendered asset here (the in-process owner); the worker leaves that
#'   to the controller's publication, which holds the head.
#' @return `list(completed = TRUE)`.
#' @noRd
produceDIADaPublication <- function(manager, manifest, annotations, qvalue, staged, save_assets = TRUE) {
    metadata_object <- readDIAExecutionComponents(manager, manifest$source, fields = "design_matrix")
    metadata_object@args$outputDaResultsAllContrasts <- list(uniprot_tbl = annotations,
        da_output_dir = staged$da_output_dir, publication_graphs_dir = staged$publication_graphs_dir,
        file_prefix = "da_proteins", args_row_id = manifest$protein_id_column,
        gene_names_column = "gene_names", uniprot_id_column = "Entry",
        da_q_val_thresh = qvalue, fdr_column = daSignificanceColumn(daResultsSignificanceMethod(manifest)),
        log2fc_column = "log2FC", before_normalisation = protDaBeforeNormalisation(manager))
    if (!isTRUE(outputDaResultsAllContrasts(metadata_object, manifest$results,
        uniprot_tbl = annotations, da_output_dir = staged$da_output_dir,
        publication_graphs_dir = staged$publication_graphs_dir, file_prefix = "da_proteins",
        args_row_id = manifest$protein_id_column, gene_names_column = "gene_names", uniprot_id_column = "Entry"))) {
        cli::cli_abort("required DA outputs did not complete", class = "saved_entity_outputs_pending")
    }
    interactive_files <- writeDIAInteractiveVolcanoOutputs(manifest, staged$publication_graphs_dir, annotations, qvalue,
        manager = if (save_assets) manager else NULL)
    assertDIADaPublicationFiles(manifest, staged, interactive_files)
    list(completed = TRUE)
}

#' The files a DA publication must stage from a manifest, by contrast (the exports and the static figures; KIT-212: the
#' list `assertDIADaPublicationFiles` checks, made callable so the Summary can list the files a DA made).
#' @param manifest Accepted `dia.da_results.v1` manifest.
#' @param staged `list(da_output_dir, publication_graphs_dir)`.
#' @return Paths.
#' @noRd
diaDaPublicationFiles <- function(manifest, staged) {
    safe <- gsub("[^A-Za-z0-9_-]", "_", names(manifest$results))
    c(file.path(staged$da_output_dir, as.vector(outer(
        paste0("da_proteins_", safe, "_long_annot"), c("tsv", "xlsx"), paste, sep = "."))),
        file.path(staged$publication_graphs_dir, "Volcano_Plots", as.vector(outer(safe, c("png", "pdf"), paste, sep = "."))),
        file.path(staged$publication_graphs_dir, "Volcano_Plots", "all_volcano_plots_combined.pdf"),
        file.path(staged$publication_graphs_dir, "NumSigDaMolecules", paste0("da_proteins_num_sig_da_molecules.", c("tab", "xlsx"))))
}

#' The files a DA publication must have staged, by contrast (the exports, the figures, the pages).
#' @noRd
assertDIADaPublicationFiles <- function(manifest, staged, interactive_files) {
    required <- c(diaDaPublicationFiles(manifest, staged), interactive_files)
    missing <- required[!file.exists(required) | file.size(required) <= 0]
    if (length(missing)) cli::cli_abort(c("required DA files are incomplete", i = paste(basename(missing), collapse = ", ")),
        class = "saved_entity_outputs_pending")
    invisible(required)
}


#' The service identity an enrichment run reports (KIT-016): the g:Profiler database version carried by each
#' gost result's metadata, the deterministic backend's name under the test double, or the clusterProfiler
#' package version; `unavailable` when a run reports none.
#' @param results `EnrichmentResults`.
#' @return Sorted unique character vector.
#' @noRd
diaEnrichmentServiceIdentity <- function(results) {
    found <- character()
    for (contrast in names(results@enrichment_data)) {
        for (direction in names(results@enrichment_data[[contrast]])) {
            entry <- results@enrichment_data[[contrast]][[direction]]
            if (is.null(entry)) next
            if (is.list(entry) && !isS4(entry)) {
                # A live gost result reports the database version in its metadata; the deterministic double marks
                # every result row with its backend name.
                version <- entry$meta$version
                if (is.null(version) && is.data.frame(entry$result) && "deterministic_backend" %in% names(entry$result))
                    version <- unique(as.character(entry$result$deterministic_backend))
                version <- version[!is.na(version) & nzchar(version)]
                if (is.character(version) && length(version)) found <- c(found, paste0("gprofiler2:", version))
            } else if (isS4(entry) && methods::is(entry, "enrichResult")) {
                found <- c(found, paste0("clusterProfiler:", as.character(utils::packageVersion("clusterProfiler"))))
            }
        }
    }
    if (!length(found)) "unavailable" else sort(unique(found))
}

#' The enrichment analysis as a declaration (KIT-016): whole matrix over the unchanged `processEnrichments`
#' kernel (or the deterministic test double the module selects in test mode), the DA results, annotations
#' and pathway directory as extra inputs beside the declared parameters; the output class is the KIT-003
#' `EnrichmentResults`. The declaration is not cacheable (`factors$cacheable`): the g:Profiler database the
#' call reaches is known only after the call, so its identity is saved with the product afterwards.
#' GUI audit R3, A107-04: when g:Profiler answered no attempt of a query (`perform_enrichment` signals
#' `multischolar_enrichment_service_failure` and returns NULL, as it does for "no significant terms"), the kernel's
#' result is not accepted: the run fails with the service's message (class `workflow_enrichment_service`) before any
#' product or state is saved. A query the service answered with no terms is a result, as before.
#' GUI audit R3, P-28: the organism filter is declared (`organism_filter_enabled`, `organism_filter_taxon`). A run
#' with the filter off declares the first nine names only (`diaEnrichmentDeclaredNames`), so its identity, its product
#' and its record are what they were before the filter was declared.
#' KIT-208 (VAL-147 (1)): the lists `perform_enrichment` did not send to g:Profiler for want of a named identifier
#' (`multischolar_enrichment_no_identifiers`) are collected beside the service failures and judged after the process
#' returns (`diaEnrichmentNoIdentifiers`): a comparison whose background has no named protein refuses the run (class
#' `workflow_enrichment_no_identifiers`) before any product or state is saved; otherwise the lists are returned as
#' `not_tested`, absent when there are none. A service failure is reported first.
#' KIT-215 (VAL-170): the same class carries `processEnrichments`' signals of both routes, judged by their `reason`: a
#' GO comparison with lists and no annotated tested protein or no term of 10 to 500 of them is refused (class
#' `workflow_enrichment_no_identifiers`), an error inside a list's test or a comparison's processing is refused (class
#' `workflow_enrichment_test_error`), a GO list without an annotated protein is returned in `not_tested` beside
#' g:Profiler's, and the directions with no list are returned as `no_list` (absent when every direction has a list).
#' @noRd
diaEnrichmentOperation <- function() {
    newWorkflowOperation("enrichment", "ProteinQuantitativeData", fields = "design_matrix", unit = "whole_matrix",
        output_class = "EnrichmentResults", product_type = "dia-enrichment-results",
        factors = list(cacheable = FALSE, service = "enrichment"),
        parameters = c("taxon_id", "up_cutoff", "down_cutoff", "q_cutoff", "exclude_iea", "correction_method",
            "protein_id_column", "contrast_names", "results", "organism_filter_enabled", "organism_filter_taxon",
            "go_propagation", "significance_rule", "species_taxon_id"),
        global_statistics = c(per_contrast_da_table = paste("the background universe is the rows of each contrast's DA",
            "table with a p-value; the lists are drawn from it")),
        # KIT-205 (VAL-129 (2)): the background is each comparison's tested rows; a recorded step without this marker
        # replays with every row (`workflowReplayRuleMarkers`).
        fixed = list(enrichment_background = "tested", enrichment_coverage = "floors_50_10"),
        kernel = function(object, parameters, store) {
            process <- parameters$process_fn %||% processEnrichments
            arguments <- enrichmentKernelArguments(parameters)
            failures <- character()
            unnamed <- list()
            # G3-41: the first list without an answer ends the kernel; no further list is sent and no file written.
            results <- withRestarts(withCallingHandlers(do.call(process, arguments),
                multischolar_enrichment_service_failure = function(condition) {
                    failures <<- c(failures, conditionMessage(condition))
                    if (!is.null(findRestart("multischolar_enrichment_stop"))) invokeRestart("multischolar_enrichment_stop")
                },
                multischolar_enrichment_no_identifiers = function(condition)
                    unnamed[[length(unnamed) + 1L]] <<- condition),
                multischolar_enrichment_stop = function() NULL)
            if (length(failures)) {
                rlang::abort(paste("The enrichment service did not answer, so nothing was saved.",
                    paste(unique(failures), collapse = "; ")), class = "workflow_enrichment_service")
            }
            judged <- diaEnrichmentNoIdentifiers(unnamed, parameters$da_results)
            if (!methods::is(results, "EnrichmentResults"))
                cli::cli_abort("enrichment kernel returned no EnrichmentResults", class = "workflow_operation_output")
            value <- list(results = results, service = diaEnrichmentServiceIdentity(results))
            value$not_tested <- judged$not_tested
            value$no_list <- judged$no_list # KIT-215: absent when every direction has a list
            value$small_list <- judged$small_list # KIT-429: absent when no list has 1 to 4 proteins
            value
        })
}

#' The arguments the enrichment kernel is called with (KIT-418: the one builder, used by the declaration's kernel and by
#' the background route's child, so that both pass the same names and the same optional ones). `go_propagation` (KIT-173,
#' the clusterProfiler route) and `significance_rule` (KIT-203) only when the run carries one.
#' @param parameters The declaration's parameters or the run's arguments (`da_results`, `taxon_id`, the cutoffs,
#'   `pathway_dir`, `go_annotations`, `exclude_iea`, `protein_id_column`, `contrast_names`, `correction_method`, ...).
#' @return A named list.
#' @noRd
enrichmentKernelArguments <- function(parameters) {
    # S-13: `species_taxon_id` is carried when a strain number was entered.
    arguments <- list(da_results = parameters$da_results, taxon_id = parameters$species_taxon_id %||% parameters$taxon_id,
        up_cutoff = parameters$up_cutoff, down_cutoff = parameters$down_cutoff, q_cutoff = parameters$q_cutoff,
        pathway_dir = parameters$pathway_dir, go_annotations = parameters$go_annotations,
        exclude_iea = parameters$exclude_iea, protein_id_column = parameters$protein_id_column,
        contrast_names = parameters$contrast_names, correction_method = parameters$correction_method)
    # KIT-173: the GO parent-term rule, passed only when the run carries one (the clusterProfiler route).
    if (!is.null(parameters$go_propagation)) arguments$go_propagation <- parameters$go_propagation
    # KIT-203: the significance rule, likewise.
    if (!is.null(parameters$significance_rule)) arguments$significance_rule <- parameters$significance_rule
    # KIT-432: the word and the hint of the coverage sentences, likewise.
    if (!is.null(parameters$coverage_noun)) arguments$coverage_noun <- parameters$coverage_noun
    if (!is.null(parameters$coverage_strain_hint)) arguments$coverage_strain_hint <- parameters$coverage_strain_hint
    arguments
}

#' The display name of each DA table name (KIT-208): the contrasts table's `friendly_names` where its `contrasts`
#' column holds the name, otherwise the name itself.
#' @param contrasts_tbl The contrasts table (`da_results@contrasts`, or the run's), or NULL.
#' @param ids The `da_data` names.
#' @return A character vector as long as `ids`.
#' @noRd
enrichmentContrastDisplayNames <- function(contrasts_tbl, ids) {
    ids <- as.character(ids)
    if (!is.data.frame(contrasts_tbl) || !all(c("contrasts", "friendly_names") %in% names(contrasts_tbl))) return(ids)
    shown <- as.character(contrasts_tbl$friendly_names)[match(ids, as.character(contrasts_tbl$contrasts))]
    ifelse(is.na(shown) | !nzchar(shown), ids, shown)
}

#' The enrichment lists not tested, the comparisons refused and the directions with no list (KIT-208, VAL-147 (1);
#' KIT-215, VAL-170)
#'
#' Judged by each signal's `reason` (a signal without one is KIT-208's `perform_enrichment` signal, `"no_gene_name"`).
#' Refused (class `workflow_enrichment_no_identifiers`): a g:Profiler comparison whose background (its tested rows,
#' `enrichmentTestedRows`) has no named protein; a GO comparison with lists whose background has no annotated protein
#' (`"no_go_annotation_background"`) or no term of 10 to 500 annotated tested proteins (`"no_tested_term"`). Then
#' refused (class `workflow_enrichment_test_error`): a test or a comparison's processing that raised an error
#' (`"error"`). Otherwise a list whose proteins are all unnamed (g:Profiler) or all unannotated (GO,
#' `"no_go_annotation"`) is not tested and returned, and a direction with no list (`"no_list"`) is returned apart.
#' @param signals The `multischolar_enrichment_no_identifiers` conditions the kernel signalled, in order.
#' @param da_results The run's `da_results_for_enrichment` (its contrasts table and DA tables name and count).
#' @return `list(not_tested, no_list, small_list)`, each NULL when empty (KIT-429: `small_list`: `comparison`, `contrast`,
#'   `direction`, `proteins`, `route`). `not_tested`: one row per list in signal order,
#'   `comparison` (display name), `direction` ("up" or "down"), `proteins` (the list's size), `contrast` (the `da_data`
#'   name), `route` ("gprofiler2" or "clusterprofiler"). `no_list`: `comparison`, `contrast`, `direction`.
#' @noRd
diaEnrichmentNoIdentifiers <- function(signals, da_results) {
    if (!length(signals)) return(list(not_tested = NULL, no_list = NULL, small_list = NULL))
    contrasts_tbl <- tryCatch(da_results@contrasts, error = function(e) NULL)
    tables <- tryCatch(da_results@da_data, error = function(e) list())
    label <- function(signal, field) as.character(signal[[field]] %||% NA_character_)[[1L]]
    raw <- vapply(signals, label, "", field = "contrast")
    reason <- vapply(signals, function(signal) as.character(signal$reason %||% "no_gene_name")[[1L]], "")
    count <- function(signal) as.integer(signal$background_ids %||% NA_integer_)[[1L]]
    shown <- function(name) enrichmentContrastDisplayNames(contrasts_tbl, name)
    # KIT-205 alignment (KIT-208 audit I08): n counts the comparison's tested rows, the background in force.
    tested <- function(name) {
        table <- if (!is.na(name)) tables[[name]]
        if (is.null(table)) 0L else NROW(enrichmentTestedRows(table, daEnrichmentColumn(da_results@da_data))$rows)
    }
    empty <- reason == "no_gene_name" & vapply(signals, function(signal) identical(as.numeric(signal$background_ids), 0),
        NA)
    unannotated <- reason == "no_go_annotation_background"
    no_term <- reason == "no_tested_term"
    if (any(empty | unannotated | no_term)) {
        sentences <- c(
            vapply(unique(raw[empty]), function(name) sprintf(paste("g:Profiler tests gene names, and none of the",
                "tested proteins of comparison %s has one (0 of %d tested proteins named), so nothing would be tested."),
                shown(name), tested(name)), ""),
            vapply(unique(raw[unannotated]), function(name) sprintf(paste("None of the tested proteins of comparison",
                "%s has a Gene Ontology annotation that this analysis tests (0 of %d tested proteins annotated), so",
                "nothing would be tested."), shown(name), tested(name)), ""))
        if (any(empty | unannotated)) {
            # VAL-1263 audit (N11): an enrichment runs after Quality Control, where an unchanged design's Save looks nothing up.
            sentences <- c(sentences, "Check that the protein annotation was retrieved for this organism. This happens when",
                "the annotation was not retrieved for these proteins, or when their identifiers are not UniProt accessions.",
                "To retrieve it, import the data again and run the steps again: after Quality Control, saving an unchanged",
                "design again does not look it up.") # DRAFT
        }
        sentences <- c(sentences, vapply(which(no_term), function(i) sprintf(paste("In comparison %s, %d of the tested",
            "proteins have a Gene Ontology annotation, and no Gene Ontology term holds between 10 and 500 of them, so",
            "no term could be tested."), shown(raw[[i]]), count(signals[[i]])), ""))
        rlang::abort(paste(sentences, collapse = " "), class = "workflow_enrichment_no_identifiers")
    }
    failed <- reason == "error"
    if (any(failed)) {
        rlang::abort(paste(vapply(which(failed), function(i) {
            direction <- label(signals[[i]], "direction")
            sprintf("The enrichment test of comparison %s%s stopped with an error, so the run was not completed: %s.",
                shown(raw[[i]]), if (is.na(direction)) "" else paste0(", ", direction),
                conditionMessage(signals[[i]]))
        }, ""), collapse = " "), class = "workflow_enrichment_test_error")
    }
    rows <- function(keep) {
        if (!any(keep)) return(NULL)
        data.frame(comparison = shown(raw[keep]), direction = vapply(signals[keep], label, "", field = "direction"),
            proteins = vapply(signals[keep], function(signal) as.integer(signal$list_size), 1L),
            contrast = raw[keep], route = vapply(signals[keep], function(signal)
                as.character(signal$route %||% "gprofiler2")[[1L]], ""), stringsAsFactors = FALSE)
    }
    no_list <- reason == "no_list"
    # KIT-429: a list of 1 to 4 was tested as it is; it is reported beside the results, never refused or "not tested".
    small <- reason == "small_list"
    # I429-01: a list that was then not tested is not "tested as it is"; its small_list row is dropped.
    not_tested_key <- paste(raw, vapply(signals, label, "", field = "direction"))[reason %in% c("no_gene_name", "no_go_annotation")]
    small <- small & !(paste(raw, vapply(signals, label, "", field = "direction")) %in% not_tested_key)
    list(not_tested = rows(reason %in% c("no_gene_name", "no_go_annotation")),
        small_list = if (any(small)) {
            data.frame(comparison = shown(raw[small]), contrast = raw[small],
                direction = vapply(signals[small], label, "", field = "direction"),
                proteins = vapply(signals[small], function(signal) as.integer(signal$list_size), 1L),
                route = vapply(signals[small], function(signal) as.character(signal$route %||% "gprofiler2")[[1L]], ""),
                stringsAsFactors = FALSE)
        },
        no_list = if (any(no_list)) data.frame(comparison = shown(raw[no_list]), contrast = raw[no_list],
            direction = vapply(signals[no_list], label, "", field = "direction"), stringsAsFactors = FALSE))
}

#' The declared parameter names one enrichment run uses (GUI audit R3, P-28): the organism filter's two only when the
#' run's arguments switch the filter on. Before P-28 no completed run had the filter applied (it failed on the undefined
#' `clean_acc`, P-07, or ran unfiltered for want of a mapping), so a run without the two names is an unfiltered run.
#' KIT-173: `go_propagation` only when the run's arguments carry a propagating value (the clusterProfiler route), so a
#' g:Profiler run and a run without parent terms declare what they did before. KIT-203: `significance_rule` only when the
#' run's arguments carry a rule other than `"qvalue"`, so a g:Profiler run and a q-value run declare what they did before
#' (OD6: a record made before the rule replays with the q-value, its identity unchanged).
#' @param declared The declaration's parameter names.
#' @param arguments The run's arguments (`organism_filter_enabled`, `go_propagation`, `significance_rule`).
#' @return The names, in the declaration's order.
#' @noRd
diaEnrichmentDeclaredNames <- function(declared, arguments) {
    filter <- c("organism_filter_enabled", "organism_filter_taxon")
    if (!isTRUE(arguments$organism_filter_enabled)) declared <- setdiff(declared, filter)
    # KIT-167 (8.3 item 5): the reference identifiers' three names are added only when they are used; the declaration
    # itself is unchanged, so every existing run keeps its names, provenance and identity.
    if (identical(arguments$id_source, "reference")) declared <- c(declared, referenceEnrichmentNames)
    # KIT-432 B4: the user's annotation table's three names, only when the run used one.
    if (!is.null(arguments$annotation_table_sha256)) declared <- c(declared, userAnnotationEnrichmentNames)
    if (is.null(arguments$go_propagation) || identical(arguments$go_propagation, "none"))
        declared <- setdiff(declared, "go_propagation")
    if (is.null(arguments$significance_rule) || identical(arguments$significance_rule, "qvalue"))
        declared <- setdiff(declared, "significance_rule")
    if (is.null(arguments$species_taxon_id)) declared <- setdiff(declared, "species_taxon_id")
    declared
}

#' Run the enrichment declaration on a DA manifest's source state and record its product (KIT-016).
#' @param workflow Session owner (`state_manager`).
#' @param manifest Accepted `dia.da_results.v1` manifest.
#' @param arguments The module's `processEnrichments` arguments (`da_results`, `taxon_id`, cutoffs,
#'   `pathway_dir`, `go_annotations`, `exclude_iea`, `protein_id_column`, `contrast_names`,
#'   `correction_method`), and `organism_filter_enabled = TRUE` with `organism_filter_taxon` when the organism filter
#'   is on (P-28; the kernel takes neither). `correction_method_effective`, when given, is the correction the backend
#'   applies (A107-03): it is the declared `correction_method` of the identity, the product and the returned values,
#'   while the kernel is called with the selected one, as before. `go_propagation` (KIT-173, clusterProfiler route
#'   only) is declared when it is not `"none"`; otherwise the kernel receives it as an undeclared extra, so a record
#'   made before KIT-173 replays with the sets it was made with and the same identity.
#' @param process_fn The selected kernel: `processEnrichments`, or the deterministic double in test mode.
#' @return `list(results, service, reference, parameters)`: the `EnrichmentResults`, the reported service identity,
#'   the saved product reference (identity: source state, the contrast result tables, the declared
#'   parameters and the service identity; rooted on the source and the result tables) and the declared values; and
#'   `not_tested` (KIT-208) when g:Profiler lists were not sent for want of a named identifier, or GO lists had no
#'   annotated protein (KIT-215), and `no_list` (KIT-215) when a direction had no list (`diaEnrichmentNoIdentifiers`).
#' @noRd
runDIAReferenceEnrichment <- function(workflow, manifest, arguments, process_fn = NULL) {
    manager <- workflow$state_manager
    if (!isDIAResultManifest(manifest)) cli::cli_abort("enrichment needs a differential abundance results manifest", class = "saved_entity_invalid")
    declaration <- diaEnrichmentOperation()
    declared <- diaEnrichmentDeclaredNames(declaration$parameters, arguments) # P-28
    results <- vapply(names(manifest$results), function(name)
        manifest$results[[name]]$tables$da_proteins_long$entity_id %||% NA_character_, character(1))
    parameters <- c(arguments[setdiff(declared, "results")], list(results = results,
        da_results = arguments$da_results, pathway_dir = arguments$pathway_dir,
        go_annotations = arguments$go_annotations, process_fn = process_fn))
    # KIT-173: an undeclared `go_propagation` ("none") still reaches the kernel, whose own default propagates.
    if (!is.null(arguments$go_propagation) && !"go_propagation" %in% declared)
        parameters$go_propagation <- arguments$go_propagation
    # KIT-203: an undeclared `significance_rule` ("qvalue") still reaches the kernel, whose own default is the family's.
    if (!is.null(arguments$significance_rule) && !"significance_rule" %in% declared)
        parameters$significance_rule <- arguments$significance_rule
    # KIT-432: the word and the hint of the coverage sentences reach the kernel and stay out of the declared names.
    if (!is.null(arguments$coverage_noun)) parameters$coverage_noun <- arguments$coverage_noun
    if (!is.null(arguments$coverage_strain_hint)) parameters$coverage_strain_hint <- arguments$coverage_strain_hint
    value <- runProjected(manager, declaration, manifest$source, parameters)
    declared_values <- parameters[declared]
    if (!is.null(arguments$correction_method_effective))
        declared_values$correction_method <- arguments$correction_method_effective # A107-03
    identity <- diaComponentScientificIdentity(manager, manifest$source, "enrichment",
        c(declared_values, list(service = value$service)))
    product <- list(schema = "dia_enrichment_product_v1", service = value$service,
        parameters = declared_values[setdiff(declared, "results")], results = results,
        contrasts = names(value$results@enrichment_data), summaries = value$results@enrichment_summaries)
    reference <- saveWorkflowConsumerEntity(manager$.context$store,
        newSavedWorkflowScientificProduct(product, declaration$product_type,
            provenance = list(service = value$service, cacheable = FALSE)),
        basename(tempfile("dia-enrichment-")), identity, "scientific_product", factors = declaration$factors)
    tables <- lapply(manifest$results, function(result) result$tables$da_proteins_long)
    rootDIAProduct(manager, reference, c(list(manifest$source), tables))
    # KIT-026: the service each reported identity names, in the head beside the product.
    for (service in setdiff(value$service, "unavailable")) {
        parts <- strsplit(service, ":", fixed = TRUE)[[1L]]
        recordWorkflowExternalResource(manager, parts[[1L]], paste(parts[-1L], collapse = ":"),
            if (identical(parts[[1L]], "clusterProfiler")) "package_version" else "database_version",
            query_summary = sprintf("enrichment of %d contrasts, taxon %s", length(results), arguments$taxon_id %||% NA))
    }
    out <- list(results = value$results, service = value$service, reference = reference,
        parameters = declared_values) # KIT-107 D4 (F-16): the declared values the identity used
    out$not_tested <- value$not_tested # KIT-208: absent when every list was sent; neither identity nor product
    out$no_list <- value$no_list # KIT-215: absent when every direction has a list; neither identity nor product
    out$small_list <- value$small_list # KIT-429: absent when no list has 1 to 4 proteins; neither identity nor product
    out
}

#' The static volcano display as a saved product (KIT-016): the selected display columns of one contrast's
#' result table, saved once per result table and rebuilt into the plot on demand by the unchanged
#' `generateProtDAVolcanoStatic` kernel (thresholds and labels are render choices, not identity).
#' @param manifest,contrast Accepted results and selected contrast.
#' @return The product (`schema`, `data`, `columns`, `rows`, `comparison`, `protein_id_column`).
#' @noRd
generateDIAReferenceVolcanoProduct <- function(manifest, contrast) {
    manager <- getDIAActiveManager()
    selected <- selectDIAContrastReference(manifest, contrast)
    reference <- selected$tables$da_proteins_long
    identity <- diaComponentScientificIdentity(manager, manifest$source, "DA-volcano-display",
        list(result = reference$entity_id))
    hit <- resolveSavedWorkflowEntity(manager$.context$store, "scientific_product", identity)
    if (identical(hit$status, "hit")) return(hit$value$value)
    columns <- intersect(unique(c(manifest$protein_id_column, "comparison", "log2FC", "raw_pvalue", "fdr_qvalue",
        "fdr_value_bh_adjustment", "gene_name", "gene_names", "Protein.Ids", "Entry", "description")), selected$columns)
    data <- readDIAContrastOutput(selected, "da_proteins_long", columns)$da_proteins_long
    product <- list(schema = "dia_volcano_display_v1", contrast = contrast, comparison = selected$comparison,
        protein_id_column = manifest$protein_id_column, columns = columns, rows = nrow(data), data = data)
    if (as.numeric(object.size(product)) > 67108864)
        cli::cli_abort("volcano display exceeds product limits", class = "saved_entity_limit")
    saved <- saveWorkflowConsumerEntity(manager$.context$store,
        newSavedWorkflowScientificProduct(product, "dia-volcano-display"),
        basename(tempfile("dia-volcano-")), identity, "scientific_product")
    rootDIAProduct(manager, saved, list(manifest$source, reference))
    product
}

#' Identity of one contrast's interactive volcano asset (KIT-016): the result table and the display
#' threshold it was rendered at; the annotation table joins at publication and is not part of the identity.
#' KIT-220: also the run's fold-change cutoff the page colours by (`manifest$parameters$lfc`); the result table is
#' addressed by its content, which the cutoff does not change on a route without TREAT (DIA with limpa).
#' @noRd
diaInteractiveVolcanoIdentity <- function(manager, manifest, contrast, qvalue) {
    selected <- selectDIAContrastReference(manifest, contrast)
    diaComponentScientificIdentity(manager, manifest$source, "DA-volcano-interactive",
        list(result = selected$tables$da_proteins_long$entity_id, qvalue = as.numeric(qvalue),
            lfc = diaRunLfcCutoff(manifest)))
}

#' The fold-change cutoff a DA result ran at (KIT-220): the manifest's `parameters$lfc`; `fallback` (the tab's box)
#' for a result that records none, else 0 (the input's default).
#' @noRd
diaRunLfcCutoff <- function(manifest, fallback = NULL) {
    recorded <- if (is.list(manifest)) manifest$parameters$lfc
    as.numeric(recorded %||% fallback %||% 0)
}

#' The digest of the annotation table a page is built with (GUI audit A112-06): its displayable columns (those
#' `saveWorkflowDisplayTable` keeps for the worker) as text, so the table in memory and the worker's read-back of it give
#' the same value.
#' @param annotations Annotation table, or NULL.
#' @return A sha256 string; NULL for no table or an empty one.
#' @noRd
diaAnnotationDigest <- function(annotations) {
    if (!is.data.frame(annotations) || !nrow(annotations) || !ncol(annotations)) return(NULL)
    columns <- as.list(as.data.frame(annotations, stringsAsFactors = FALSE))
    columns <- columns[vapply(columns, function(column) is.atomic(column) && is.null(dim(column)), logical(1))]
    if (!length(columns)) return(NULL)
    digest::digest(lapply(columns, function(column) as.character(unname(column))), algo = "sha256")
}

#' The current saved page of one identity (GUI audit A112-06): the store keeps every page saved for a result and
#' threshold, each a revision of the one before it; the latest is the page.
#' @param store The owner's store.
#' @param identity `diaInteractiveVolcanoIdentity`.
#' @return The latest page's descriptor, or NULL.
#' @noRd
diaInteractiveVolcanoPage <- function(store, identity) {
    pages <- findSavedWorkflowEntities(store, list(kind = "rendered_asset", identity = identity))$matches
    if (!length(pages)) return(NULL)
    revisions <- vapply(pages, function(page) page$revision, integer(1))
    if (sum(revisions == max(revisions)) != 1L)
        cli::cli_abort("ambiguous saved consumer identity", class = "saved_entity_conflict")
    pages[[which.max(revisions)]]
}

#' Save one contrast's self-contained interactive volcano page as a rendered asset (KIT-016), rooted on the
#' source state and the contrast's result table.
#' @param annotations `diaAnnotationDigest` of the table the page was built with (GUI audit A112-06). It is recorded
#'   with the page (its factors), not in its identity; a page built with other annotations is saved as the next
#'   revision of the current one.
#' @noRd
saveDIAInteractiveVolcanoAsset <- function(manager, manifest, contrast, qvalue, bytes, annotations = NULL) {
    identity <- diaInteractiveVolcanoIdentity(manager, manifest, contrast, qvalue)
    # KIT-112 F112-03: a page already saved for this result and threshold with these annotations (a worker's
    # publication that reused it) is kept.
    current <- diaInteractiveVolcanoPage(manager$.context$store, identity)
    if (!is.null(current) && identical(current$metadata$factors$annotations, annotations)) return(current)
    # The page's display box in the module (the asset envelope needs positive dimensions).
    asset <- newSavedWorkflowRenderedAsset(bytes, "text/html", c(1200L, 820L))
    reference <- saveWorkflowConsumerEntity(manager$.context$store, asset,
        basename(tempfile("dia-volcano-html-")), identity, "rendered_asset",
        factors = if (is.null(annotations)) list() else list(annotations = annotations),
        lineage = if (!is.null(current)) list(parent_id = current$entity_id, revision = current$revision + 1L))
    rootDIAProduct(manager, reference, list(manifest$source, selectDIAContrastReference(manifest, contrast)$tables$da_proteins_long))
    reference
}

#' Resolve one contrast's saved interactive volcano page (KIT-016).
#' @param annotations Given by the publication only (GUI audit A112-06): the `diaAnnotationDigest` of this run's
#'   table, or NULL for none; the page is then resolved only when it was built with it. The DA tab gives none and
#'   takes the current page.
#' @return The HTML as a string, or NULL when no asset exists for the result and threshold.
#' @noRd
resolveDIAInteractiveVolcanoAsset <- function(manifest, contrast, qvalue, annotations) {
    manager <- getDIAActiveManager()
    store <- manager$.context$store
    current <- diaInteractiveVolcanoPage(store, diaInteractiveVolcanoIdentity(manager, manifest, contrast, qvalue))
    if (is.null(current) || !missing(annotations) && !identical(current$metadata$factors$annotations, annotations))
        return(NULL)
    validateSavedWorkflowReference(store, current)
    value <- hydrateSavedWorkflowEntity(store, current, validated = TRUE)
    checkSavedWorkflowConsumerPayload("rendered_asset", value)
    if (!identical(value$status, "available")) return(NULL)
    rawToChar(value$bytes)
}

#' Why a contrast has no interactive volcano (KIT-101 F-08): the publication's record and the DA tab's message.
#' @noRd
diaInteractiveVolcanoUnavailableText <- function(contrast) {
    sprintf(paste("The interactive volcano for contrast '%s' is not available: no protein has a finite FDR and log2 fold",
        "change (the FDR could not be estimated, for example on too few proteins). The differential abundance tables and the static volcano",
        "are published."), contrast)
}

#' The not-available record of one contrast's interactive volcano, beside where its page would be (KIT-101 F-08).
#' @noRd
diaInteractiveVolcanoUnavailablePath <- function(directory, contrast) {
    file.path(directory, paste0(gsub("[^A-Za-z0-9_-]", "_", contrast), ".unavailable.txt"))
}

#' The interactive volcano page's file name of one contrast (KIT-212: made callable so the Summary can list the files a DA
#' made; the name is unchanged).
#' @param contrast The contrast's friendly name.
#' @noRd
diaInteractiveVolcanoFileName <- function(contrast) paste0(gsub("[^A-Za-z0-9_-]", "_", contrast), ".html")

#' Export linked-expression volcano widgets from accepted result references.
#' @param manifest Accepted DIA result manifest.
#' @param directory Owned publication staging directory.
#' @param annotations Existing bounded annotation table.
#' @param qvalue Display significance threshold.
#' @return Paths to HTML files and their portable dependency files; a contrast with nothing to plot (no row with a
#'   finite FDR and log2FC) has a not-available record with the reason instead of a page (KIT-101 F-08).
#' @noRd
writeDIAInteractiveVolcanoOutputs <- function(manifest, directory, annotations, qvalue, manager = NULL) {
    target <- file.path(directory, "Interactive_Volcano_Plots")
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    temporary <- tempfile("dia-volcano-assets-")
    dir.create(temporary)
    on.exit(unlink(path.expand(as.character(temporary)), recursive = TRUE, expand = FALSE), add = TRUE)
    built_with <- diaAnnotationDigest(annotations)
    for (contrast in manifest$contrasts$friendly_names) {
        # KIT-112 F112-03: a page already saved for this result and threshold (KIT-016; a rerun whose contrast products
        # hit under a new manifest) is the page: it is written as saved, not rebuilt, re-serialised or saved again.
        # GUI audit A112-06: only when it was built with this run's annotations. Otherwise the page is built as on a
        # first run, from the contrast's saved tables read here: given the manifest, the kernel would return the saved
        # page.
        page <- resolveDIAInteractiveVolcanoAsset(manifest, contrast, qvalue, built_with)
        owner <- getDIAActiveManager()
        outdated <- is.null(page) && !is.null(diaInteractiveVolcanoPage(owner$.context$store,
            diaInteractiveVolcanoIdentity(owner, manifest, contrast, qvalue)))
        widget <- if (is.null(page)) generateProtDAVolcanoPlotGlimma(
            if (outdated) readDIAResultDisplay(manifest, contrast, expression = TRUE) else manifest, contrast,
            uniprot_tbl = annotations, args_row_id = manifest$protein_id_column,
            da_q_val_thresh = qvalue, lfc_thresh = diaRunLfcCutoff(manifest),
            fdr_column = daSignificanceColumn(daResultsSignificanceMethod(manifest)))
        if (is.null(page) && is.null(widget)) {
            writeLines(diaInteractiveVolcanoUnavailableText(contrast), diaInteractiveVolcanoUnavailablePath(target, contrast))
            next
        }
        filename <- diaInteractiveVolcanoFileName(contrast)
        # One self-contained file, written in R (KIT-036): saveWidget's pandoc pass over this page is the DA
        # step's memory peak (KIT-017 audit PH-01). Only the HTML belongs to the durable publication inventory.
        html <- file.path(temporary, filename)
        if (is.null(page)) saveSelfContainedWidget(widget, html) else writeBin(charToRaw(page), html)
        if (!file.copy(html, file.path(target, filename), overwrite = TRUE))
            cli::cli_abort("cannot stage interactive volcano HTML",
                class = "saved_entity_outputs_pending")
        # KIT-016: the self-contained page is also a saved rendered asset, so the module renders it on demand
        # without rebuilding the widget (and without loading Glimma) in the application process.
        if (is.null(page) && !is.null(manager)) saveDIAInteractiveVolcanoAsset(manager, manifest, contrast, qvalue,
            readBin(html, "raw", n = file.size(html)), built_with)
        widget <- NULL
    }
    list.files(target, recursive = TRUE, full.names = TRUE)
}

#' Build the immutable identity for an uncontrasted DIA limma fit.
#' @param data Ordered feature-by-sample quantities.
#' @param design Ordered sample metadata.
#' @param formula_string Existing model formula string.
#' @param block Effective duplicate-correlation block or NULL.
#' @param weights Existing weights argument, including scalar NA.
#' @param normalization,ruv Effective upstream scientific identities.
#' @param software Installed software/build identity.
#' @return Shared-store scientific identity.
#' @noRd
newWorkflowDiaBaseFitIdentity <- function(data, design, formula_string, block,
    weights, normalization, ruv, software) {
    if (!is.matrix(data) || !is.numeric(data) || is.null(rownames(data)) ||
        is.null(colnames(data)) || !is.data.frame(design) ||
        !identical(colnames(data), rownames(design)) ||
        !(is.null(block) || is.character(block) && length(block) == ncol(data))) {
        cli::cli_abort("invalid DIA base-fit identity inputs", class = "saved_entity_invalid")
    }
    for (value in list(formula_string, normalization, ruv, software)) {
        checkSavedEntityString(value, "DIA fit identity")
    }
    input <- digest::digest(list(values = data, feature_order = rownames(data),
        sample_order = colnames(data)), algo = "sha256")
    design_id <- digest::digest(list(formula = formula_string, design = design),
        algo = "sha256")
    parameters <- digest::digest(list(block = block, weights = weights,
        normalization = normalization, ruv = ruv), algo = "sha256")
    selectors <- digest::digest(list(features = rownames(data),
        samples = colnames(data)), algo = "sha256")
    newSavedWorkflowScientificIdentity(input, design_id, parameters, selectors, software)
}

#' Build a downstream result identity from one immutable base-fit descriptor.
#' @param base_fit_reference Accepted da_fit descriptor.
#' @param contrast_strings Ordered contrast definitions.
#' @param treat_lfc_cutoff,eBayes_trend,eBayes_robust Existing statistics settings.
#' @param adjustment Existing qvalue/BH contract identity.
#' @param software Installed software/build identity.
#' @return Shared-store scientific identity.
#' @noRd
newWorkflowDiaResultIdentity <- function(base_fit_reference, contrast_strings,
    treat_lfc_cutoff, eBayes_trend, eBayes_robust, adjustment, software) {
    if (!is.list(base_fit_reference) || !identical(base_fit_reference$kind, "da_fit") ||
        !grepl("^[a-f0-9]{64}$", base_fit_reference$entity_id) ||
        !is.character(contrast_strings) || !length(contrast_strings) ||
        anyNA(contrast_strings) || anyDuplicated(contrast_strings) ||
        !is.logical(eBayes_trend) || length(eBayes_trend) != 1L ||
        !is.logical(eBayes_robust) || length(eBayes_robust) != 1L) {
        cli::cli_abort("invalid DIA result identity inputs", class = "saved_entity_invalid")
    }
    checkSavedEntityString(adjustment, "adjustment")
    checkSavedEntityString(software, "software")
    newSavedWorkflowScientificIdentity(base_fit_reference$entity_id,
        "dia-contrast-result-v1",
        digest::digest(list(treat_lfc_cutoff = treat_lfc_cutoff,
            eBayes_trend = eBayes_trend, eBayes_robust = eBayes_robust,
            adjustment = adjustment), algo = "sha256"),
        digest::digest(contrast_strings, algo = "sha256"), software)
}

#' Bind Limpa's actual quantified EList, including uncertainty support.
#' @param quantified_elist Actual EList passed to limpa::dpcDE.
#' @param design Ordered design metadata.
#' @param formula_string Existing model formula.
#' @param software Limpa/MultiScholaR build identity.
#' @return Identity that cannot be authorized by displayed quantities alone.
#' @noRd
newWorkflowLimpaFitIdentity <- function(quantified_elist, design,
    formula_string, software) {
    if (!methods::is(quantified_elist, "EList") ||
        !is.matrix(quantified_elist$E) || !is.data.frame(quantified_elist$genes) ||
        !is.list(quantified_elist$other) || !is.data.frame(design) ||
        is.null(rownames(quantified_elist$E)) || is.null(colnames(quantified_elist$E))) {
        cli::cli_abort("invalid Limpa fit identity inputs", class = "saved_entity_invalid")
    }
    checkSavedEntityString(formula_string, "formula_string")
    checkSavedEntityString(software, "software")
    newSavedWorkflowScientificIdentity(
        digest::digest(list(E = quantified_elist$E, genes = quantified_elist$genes,
            other = quantified_elist$other), algo = "sha256"),
        digest::digest(list(formula = formula_string, design = design),
            algo = "sha256"),
        digest::digest(list(uncertainty_members = names(quantified_elist$other)),
            algo = "sha256"),
        digest::digest(list(features = rownames(quantified_elist$E),
            samples = colnames(quantified_elist$E)), algo = "sha256"),
        software)
}

#' Save a real uncontrasted fit through the shared da_fit contract.
#' @param store Shared store.
#' @param base_fit_artifact Artifact returned by fitProtDaBaseModel.
#' @param request_id Idempotent request ID.
#' @param identity Complete base-fit identity.
#' @return Accepted da_fit descriptor.
#' @noRd
saveWorkflowDiaBaseFit <- function(store, base_fit_artifact, request_id, identity) {
    if (!is.list(base_fit_artifact) ||
        !identical(base_fit_artifact$schema, "prot_da_base_fit_v1")) {
        cli::cli_abort("invalid DIA base-fit artifact", class = "saved_entity_invalid")
    }
    envelope <- newSavedWorkflowDaFit(base_fit_artifact$fit,
        base_fit_artifact$feature_ids, base_fit_artifact$sample_ids,
        base_fit_artifact$design_columns)
    saveWorkflowConsumerEntity(store, envelope, request_id, identity, "da_fit",
        factors = c(list(route = diaActiveRoute(), layer = "base_fit",
            uses_duplicate_correlation = base_fit_artifact$uses_duplicate_correlation,
            consensus_correlation = base_fit_artifact$consensus_correlation,
            # KIT-035: which model ran and why (provenance for the analysis record).
            group_id = base_fit_artifact$group_id, technical_replicate_id = base_fit_artifact$technical_replicate_id,
            block_reason = base_fit_artifact$block_reason),
            diaReplicateFactors(base_fit_artifact$replicate_averaging)))
}

#' KIT-434: the replicate decision as saved factors (none for a design without a replicate estimate, so such a fit's
#' factors are as before).
#' @noRd
diaReplicateFactors <- function(record) {
    if (is.null(record)) return(list())
    c(list(replicates_averaged = isTRUE(record$replicates_averaged), replicate_variant = record$variant,
        replicate_threshold = record$threshold, replicate_rule = record$rule,
        replicate_units = record$n_units, replicate_measurements = record$n_measurements),
        if (!is.null(record$n_invariant_left_out)) list(replicate_left_out = record$n_invariant_left_out))
}

#' Resolve one exact DIA base fit without fitting.
#' @param store Shared store.
#' @param identity Complete base-fit identity.
#' @param uses_duplicate_correlation,consensus_correlation Effective provenance.
#' @return Explicit fit hit or miss.
#' @noRd
resolveWorkflowDiaBaseFit <- function(store, identity,
    uses_duplicate_correlation, consensus_correlation, group_id = "group", technical_replicate_id = "replicates",
    block_reason = if (isTRUE(uses_duplicate_correlation)) "technical_replicates" else "no_duplicates",
    replicate_averaging = NULL) {
    # KIT-035: the saved factors carry the model's provenance, so an exact resolve names it too.
    resolveSavedWorkflowEntity(store, "da_fit", identity,
        factors = c(list(route = diaActiveRoute(), layer = "base_fit",
            uses_duplicate_correlation = uses_duplicate_correlation,
            consensus_correlation = consensus_correlation,
            group_id = group_id, technical_replicate_id = technical_replicate_id, block_reason = block_reason),
            diaReplicateFactors(replicate_averaging)))
}

#' Save the complete contrasted result without recomputing statistics on hits.
#' @param store Shared store.
#' @param result Complete result returned by buildProtDaResultTables.
#' @param request_id Idempotent request ID.
#' @param identity Complete result identity.
#' @return Accepted scientific-product descriptor.
#' @noRd
saveWorkflowDiaResult <- function(store, result, request_id, identity) {
    if (!is.list(result) || !identical(result$schema, "prot_da_result_tables_v1")) {
        cli::cli_abort("invalid DIA result artifact", class = "saved_entity_invalid")
    }
    envelope <- newSavedWorkflowScientificProduct(result, "dia_contrast_results",
        provenance = list(route = diaActiveRoute(), full_population = TRUE,
            contrasts = names(result$results)))
    saveWorkflowConsumerEntity(store, envelope, request_id, identity,
        "scientific_product", factors = list(route = diaActiveRoute(), layer = "full_results"))
}

#' Resolve one exact complete DA result without statistical computation.
#' @param store Shared store.
#' @param identity Complete result identity.
#' @return Explicit result hit or miss.
#' @noRd
resolveWorkflowDiaResult <- function(store, identity) {
    resolveSavedWorkflowEntity(store, "scientific_product", identity,
        factors = list(route = diaActiveRoute(), layer = "full_results"))
}

#' Return one deterministic page from already adjusted full-population statistics.
#' @param result_table Result-table envelope.
#' @param page,page_size Positive integers.
#' @param order_by Existing result column.
#' @param decreasing Sort direction.
#' @return Page plus full population metadata; never reruns tests/FDR.
#' @noRd
pageWorkflowDiaResult <- function(result_table, page, page_size,
    order_by = "fdr_qvalue", decreasing = FALSE) {
    checkSavedWorkflowConsumerPayload("result_table", result_table)
    if (!is.numeric(page) || length(page) != 1L || page < 1 || page != floor(page) ||
        !is.numeric(page_size) || length(page_size) != 1L || page_size < 1 ||
        page_size != floor(page_size) || !order_by %in% names(result_table$table) ||
        !is.logical(decreasing) || length(decreasing) != 1L || is.na(decreasing)) {
        cli::cli_abort("invalid DIA result page request", class = "saved_entity_invalid")
    }
    values <- result_table$table[[order_by]]
    order <- order(values, seq_along(values), decreasing = decreasing, na.last = TRUE)
    start <- (page - 1L) * page_size + 1L
    indices <- if (start > length(order)) integer() else
        order[seq.int(start, min(length(order), start + page_size - 1L))]
    list(data = result_table$table[indices, , drop = FALSE], page = as.integer(page),
        page_size = as.integer(page_size), full_population_rows = nrow(result_table$table),
        statistics_recomputed = FALSE)
}

#' Filter a volcano view from already adjusted full-population results.
#' @param result_table Result-table envelope.
#' @param qvalue_threshold,absolute_lfc_threshold Display thresholds.
#' @return View rows and immutable full-population count.
#' @noRd
filterWorkflowDiaVolcano <- function(result_table, qvalue_threshold,
    absolute_lfc_threshold) {
    checkSavedWorkflowConsumerPayload("result_table", result_table)
    table <- result_table$table
    if (!all(c("fdr_qvalue", "logFC") %in% names(table)) ||
        !is.numeric(qvalue_threshold) || length(qvalue_threshold) != 1L ||
        !is.numeric(absolute_lfc_threshold) || length(absolute_lfc_threshold) != 1L) {
        cli::cli_abort("invalid DIA volcano view request", class = "saved_entity_invalid")
    }
    selected <- !is.na(table$fdr_qvalue) & is.finite(table$fdr_qvalue) &
        table$fdr_qvalue <= qvalue_threshold & !is.na(table$logFC) &
        is.finite(table$logFC) & abs(table$logFC) >= absolute_lfc_threshold
    list(data = table[selected, , drop = FALSE], selected = selected,
        full_population_rows = nrow(table), statistics_recomputed = FALSE)
}

#' Select heatmap rows from full DA statistics and the complete tested matrix.
#' @param result_table Result-table envelope.
#' @param matrix Complete tested feature-by-sample matrix.
#' @param top_n Positive number of rows.
#' @param scaling,clustering Existing display settings.
#' @param cluster_method,distance_method,tree_cut_method,n_clusters,color_scheme,show_labels
#'   Existing clustering and display inputs retained for the renderer.
#' @return Ordered view matrix and exact selection inputs.
#' @noRd
selectWorkflowDiaHeatmap <- function(result_table, matrix, top_n,
    scaling = "row", clustering = "both", cluster_method = "ward.D2",
    distance_method = "euclidean", tree_cut_method = "k_clusters",
    n_clusters = 4L, color_scheme = "RdBu", show_labels = TRUE) {
    checkSavedWorkflowConsumerPayload("result_table", result_table)
    table <- result_table$table
    ids <- if (identical(result_table$feature_id, ".rownames")) rownames(table) else
        as.character(table[[result_table$feature_id]])
    if (!is.matrix(matrix) || is.null(rownames(matrix)) || is.null(colnames(matrix)) ||
        !all(ids %in% rownames(matrix)) || !is.numeric(top_n) || length(top_n) != 1L ||
        top_n < 1 || top_n != floor(top_n) || !scaling %in% c("none", "row") ||
        !clustering %in% c("none", "row", "column", "both") ||
        !is.character(cluster_method) || length(cluster_method) != 1L ||
        !is.character(distance_method) || length(distance_method) != 1L ||
        !is.character(tree_cut_method) || length(tree_cut_method) != 1L ||
        !is.integer(n_clusters) || length(n_clusters) != 1L || n_clusters < 1L ||
        !is.character(color_scheme) || length(color_scheme) != 1L ||
        !is.logical(show_labels) || length(show_labels) != 1L || is.na(show_labels)) {
        cli::cli_abort("invalid DIA heatmap view request", class = "saved_entity_invalid")
    }
    ordering <- order(table$fdr_qvalue, -abs(table$logFC), seq_len(nrow(table)),
        na.last = TRUE)
    selected <- ordering[seq_len(min(length(ordering), top_n))]
    selected_ids <- ids[selected]
    view <- matrix[selected_ids, , drop = FALSE]
    if (identical(scaling, "row")) view <- t(scale(t(view)))
    list(matrix = view, feature_ids = selected_ids, sample_ids = colnames(matrix),
        source_rows = selected, full_population_rows = nrow(table),
        full_tested_features = nrow(matrix), scaling = scaling,
        clustering = clustering, cluster_method = cluster_method,
        distance_method = distance_method, tree_cut_method = tree_cut_method,
        n_clusters = n_clusters, color_scheme = color_scheme,
        show_labels = show_labels, statistics_recomputed = FALSE)
}

#' Resolve an interactive feature selection against the complete tested matrix.
#' @param matrix Complete tested feature-by-sample matrix.
#' @param feature_id Selected feature identity.
#' @return Ordered sample/value projection with no statistical recomputation.
#' @noRd
selectWorkflowDiaExpression <- function(matrix, feature_id) {
    if (!is.matrix(matrix) || is.null(rownames(matrix)) || is.null(colnames(matrix)) ||
        !is.character(feature_id) || length(feature_id) != 1L || is.na(feature_id) ||
        !feature_id %in% rownames(matrix)) {
        cli::cli_abort("invalid DIA expression selection", class = "saved_entity_invalid")
    }
    data.frame(sample_id = colnames(matrix), value = unname(matrix[feature_id, ]),
        feature_id = rep(feature_id, ncol(matrix)), stringsAsFactors = FALSE)
}

#' Reuse a narrow DA display-selection index without repeating fit or FDR work.
#' KIT-204 (VAL-129 (1)): the counts include `not_tested`, the rows without a p-value. The identity token is `v2`: under
#' a source load the software component stays the same while the version does, so a `v1` product (without the count)
#' would otherwise be served.
#' @param manager Current saved-result owner.
#' @param reference One immutable complete contrast-result table.
#' @param qvalue,lfc Existing display cutoffs, included in selection identity.
#' @return Selected ordinals/flags and full-population counts (total, significant, up, down, not_tested), never result
#'   collections.
#' @noRd
resolveDIAResultSelection <- function(manager, reference, qvalue, lfc, ruv_ids = character(), id_column = NULL,
    significance_column = "fdr_qvalue") {
    if (length(qvalue) != 1L || !is.finite(qvalue) || qvalue < 0 || qvalue > 1 ||
        length(lfc) != 1L || !is.finite(lfc) || lfc < 0) cli::cli_abort("invalid result cutoffs")
    identity <- newSavedWorkflowScientificIdentity(reference$entity_id, "full-testing-population",
        digest::digest(c(list(qvalue, lfc), if (length(ruv_ids)) list(ruv = sort(unique(ruv_ids))),
            # KIT-325: the deciding column is part of the selection when it is not Storey's q-value (earlier identities stand)
            if (!identical(significance_column, "fdr_qvalue")) list(significance = significance_column)), algo = "sha256"),
        "DA-display-selection-v2", manager$.context$software)
    store <- manager$.context$store
    hit <- resolveSavedWorkflowEntity(store, "scientific_product", identity)
    if (identical(hit$status, "hit")) return(hit$value$value)
    scope <- newWorkflowTableReadScope(store, reference, reader = "arrow")
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    metadata <- workflowSavedTableMetadata(data.frame(source_order = integer(), up = logical(), down = logical()),
        "source_order", 3L)
    metadata$rows <- NULL
    counts <- data.frame(total = as.double(scope$metadata$rows), significant = 0, up = 0, down = 0, not_tested = 0)
    # KIT-309 (VAL-531): with proteins RUV could not correct, `not_tested_ruv` counts those of the not-tested rows (a part of
    # `not_tested`, which keeps its old meaning and value); the column is absent otherwise
    if (length(ruv_ids) && !is.null(id_column)) counts$not_tested_ruv <- 0
    rows <- saveWorkflowTable(store, NULL, basename(tempfile("da-selection-")), identity, "source_order",
        metadata = metadata, write_fn = function(path, restoration) {
            writer <- openWorkflowTableWriter(path, restoration, store$progress)
            on.exit(abortWorkflowTableWriter(writer), add = TRUE)
            streamSavedWorkflowTable(scope, unique(c(significance_column, "log2FC", "raw_pvalue", if (!is.null(counts$not_tested_ruv)) id_column)), function(data, offset, row_names) {
                significant <- !is.na(data[[significance_column]]) & data[[significance_column]] < qvalue
                # Preserve the existing DuckDB display comparison for NaN effects.
                up <- significant & ((!is.na(data$log2FC) & data$log2FC > lfc) | is.nan(data$log2FC))
                down <- significant & !is.na(data$log2FC) & data$log2FC < -lfc
                counts$significant <<- counts$significant + sum(significant)
                counts$up <<- counts$up + sum(up)
                counts$down <<- counts$down + sum(down)
                counts$not_tested <<- counts$not_tested + sum(is.na(data$raw_pvalue))
                if (!is.null(counts$not_tested_ruv)) counts$not_tested_ruv <<- counts$not_tested_ruv +
                    sum(is.na(data$raw_pvalue) & as.character(data[[id_column]]) %in% ruv_ids)
                selected <- which(significant)
                appendWorkflowTableWriter(writer, data.frame(source_order = as.integer(offset + selected),
                    up = up[selected], down = down[selected]))
            })
            finishWorkflowTableWriter(writer)
        })
    value <- list(rows = rows, counts = counts)
    product <- saveWorkflowConsumerEntity(store, newSavedWorkflowScientificProduct(value, "DA-display-selection"),
        basename(tempfile("da-selection-product-")), identity, "scientific_product")
    rootDIAProduct(manager, product, list(reference, rows))
    value
}

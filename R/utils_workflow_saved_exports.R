#' Export one DIA generation, retaining only descriptors for retry and owned reuse.
#' @param manager Active DIA adapter.
#' @param workflowData,normData,input Existing module inputs.
#' @param sourceDir Existing session destination.
#' @param collectFn,saveFn Existing collection and artifact producers.
#' @param serializeFn Writer for the complete legacy RDS, before owner release.
#' @param prefix KIT-071: the omic's file-name prefix (`""` for proteomics, `lipid_` and `metab_` for the two
#'   omics whose sessions are `<prefix>filtered_session_data_<timestamp>.rds` and `<prefix>filtered_session_data_latest.rds`).
#' @return Legacy-shaped output references; no resident session history.
#' @noRd
runWorkflowOwnedSessionExport <- function(manager, workflowData, normData, input, sourceDir,
    collectFn, saveFn, serializeFn = saveRDS, prefix = "") {
    clearWorkflowPathFailure()
    context <- manager$.context
    root <- normalizePath(sourceDir, winslash = "/", mustWork = TRUE)
    request <- context$export_pending
    if (is.null(request) || !identical(request$generation, context$head$entity_id) ||
        !identical(request$root, root)) {
        request <- newWorkflowOwnedExportRequest(context, root, prefix)
        context$export_pending <- request
    }
    paths <- workflowExportPaths(root, request$request_id)
    if (!is.null(request$metadata_reference) && file.exists(file.path(paths$request_dir, "journal.json"))) {
        session_data <- resolveDIAStateValue(context, request$metadata_reference)
    } else {
        session_data <- serializeDIAOwnedSessionExport(manager, request,
            workflowData, normData, input, collectFn, serializeFn, prefix)
        request <- context$export_pending
        # The child frame and working-map roots are gone; the full session is
        # durable on disk. Reclaim that unreachable history before file copying.
        gc(full = TRUE)
        workflowExportBoundary("after_history_release")
    }
    artifacts <- saveFn(sessionData = session_data, sourceDir = root, publicationRequest = request)
    if (!identical(artifacts$publication$status, "complete")) {
        cli::cli_abort("session publication did not complete", class = "saved_entity_outputs_pending")
    }
    request$sha256 <- artifacts$publication$session_sha256
    request$bytes <- artifacts$publication$session_bytes
    request$path <- artifacts$latestFilepath
    request$completion <- file.path(root, paste0("export_complete_", request$request_id, ".json"))
    context$owned_export <- request
    context$export_pending <- NULL
    list(sessionData = NULL, exportArtifacts = artifacts)
}

#' A new export request on the owner's head.
#' @noRd
newWorkflowOwnedExportRequest <- function(context, root, prefix) {
    stamp <- Sys.time()
    # Keep the existing timestamp filename convention without overwriting a
    # completed same-second export. This affects filenames, not scientific time.
    while (file.exists(file.path(root, paste0(prefix, "filtered_session_data_",
        format(stamp, "%Y%m%d_%H%M%S"), ".rds")))) stamp <- stamp + 1
    list(request_id = basename(tempfile("dia-export-")),
        timestamp = format(stamp, "%Y%m%d_%H%M%S"), root = root,
        generation = context$head$entity_id, identity = context$store$identity,
        state_reference = context$snapshot$states[[context$snapshot$current_state]])
}

#' The session list without its state, as the owner keeps it for a retry.
#' @noRd
workflowExportMetadata <- function(session_data) {
    metadata <- session_data
    metadata[c("r6_complete_states", "current_s4_object", "correlation_filtered_s4")] <- NULL
    metadata$config_list <- prepareDIAStateRecord(list(data = NULL, config = metadata$config_list))$config
    metadata
}

#' A managed session's export (KIT-082): the controller collects the session list without its state, the worker serialises
#' the state under the request, and `publish()` runs `runWorkflowOwnedSessionExport`, which finds the staged file and
#' publishes it through its retry path. A publication that failed earlier goes straight there.
#' @param runner The omic's runner.
#' @param collectFn The session collector, leaving `current_s4_object` NULL.
#' @param prefix The omic's file-name prefix, `lipid_` or `metab_`.
#' @param publish Function run once the file is staged.
#' @param failed `function(error)`.
#' @noRd
startWorkflowManagedSessionExport <- function(manager, runner, workflowData, normData, input, sourceDir, collectFn, prefix, publish, failed) {
    context <- manager$.context
    root <- normalizePath(sourceDir, winslash = "/", mustWork = TRUE)
    pending <- context$export_pending
    if (!is.null(pending) && identical(pending$generation, context$head$entity_id) && identical(pending$root, root) && !is.null(pending$metadata_reference) &&
        file.exists(file.path(workflowExportPaths(root, pending$request_id)$request_dir, "journal.json"))) return(publish())
    # A retry continues the first request: nothing is collected again.
    if (runner$retrying()) return(runner$run(list()))
    request <- newWorkflowOwnedExportRequest(context, root, prefix)
    session <- withWorkflowStateScope(manager, function() {
        session_data <- collectFn(workflowData = workflowData, normData = normData, input = input)
        request$correlation_reference <<- saveDIAOwnedValue(session_data$correlation_filtered_s4, "export-correlation", manager)
        request$metadata_reference <<- saveDIAStateValue(context, workflowExportMetadata(session_data), "export-metadata")
        saveWorkflowStateValue(context, session_data, "export-session", codec = "rds")
    })
    runner$run(list(omicsManagedProduct(paste0(sub("_$", "", prefix), "_session_export"),
        list(session = session, root = root, request_id = request$request_id, timestamp = request$timestamp, prefix = prefix),
        function(result) {
            # The action recorded itself on the head; the state, which is what the export holds, did not change.
            request$generation <- context$head$entity_id
            context$export_pending <- request
        })), done = publish, failed = failed)
    invisible(TRUE)
}

#' The lipidomics or metabolomics session list the normalisation export writes (KIT-105 W2, from
#' `buildLipidNormExportSessionData`, `buildMetabNormExportSessionData` and `collectMetabNormFeatureCountsPerAssay`; the
#' fields of every build since the modules' first export, in their order).
#' @param binding The omic's binding.
#' @param workflowData The tab's bus; `state_manager` is the owner.
#' @param normData The normalisation tab's reactive values.
#' @param input The tab's inputs.
#' @param experimentLabel The experiment label.
#' @param export The omic's `norm$export`: `counts_field` names the bus's feature counts the list carries; `samples` is
#'   how an assay's samples are counted (P-18): `design`, the design's samples among its columns (lipid), or `columns`,
#'   its columns less the id and annotation columns (metab).
#' @param exportTimestamp The export time.
#' @return The session list. `current_s4_object` is the head's state as the owner hydrates it; NULL on a managed session,
#'   whose worker serialises the state (KIT-082), and whose counts read the head's shell.
#' @noRd
collectWorkflowOmicsNormSession <- function(binding, workflowData, normData, input, experimentLabel, export, exportTimestamp = Sys.time()) {
    manager <- workflowData$state_manager
    current_state_name <- manager$current_state
    managed <- !is.null(workflowOmicsManagedActions(binding$omic_type))
    current_s4 <- if (managed) readWorkflowOmicsShell(binding, manager, current_state_name, "features") else manager$getState(current_state_name)
    feature_counts <- NULL
    if (!is.null(current_s4) && inherits(current_s4, binding$class)) {
        assays <- methods::slot(current_s4, binding$data_slot)
        id_col <- methods::slot(current_s4, binding$id_slot)
        by_design <- identical(export$samples, "design")
        design_samples <- if (by_design) as.character(current_s4@design_matrix[[current_s4@sample_id]])
        feature_counts <- purrr::map(names(assays), function(assay_name) {
            assay_data <- assays[[assay_name]]
            if (is.null(assay_data)) return(list(features = 0, samples = 0))
            n_features <- attr(current_s4, "feature_counts")[[assay_name]] %||% length(unique(assay_data[[id_col]]))
            n_samples <- if (by_design) {
                length(intersect(colnames(assay_data), design_samples))
            } else {
                ncol(assay_data) - length(c(id_col, current_s4@annotation_id_column))
            }
            list(features = n_features, samples = n_samples)
        }) |> purrr::set_names(names(assays))
    }
    # What the run used; the tab's controls only where no run is recorded.
    # A session loaded from an `.rds` and not normalised since: what that file recorded, "not recorded" where it holds
    # nothing; the tab's controls show defaults then, which are not what was run.
    from_rds <- isTRUE(normData$ruv_run_inputs$from_rds)
    used <- function(name) normData$ruv_run_inputs[[name]] %||% if (from_rds) "not recorded" else input[[name]]
    session <- c(list(
        r6_current_state_name = current_state_name, current_s4_object = if (!managed) current_s4,
        contrasts_tbl = workflowData$contrasts_tbl, design_matrix = workflowData$design_matrix, config_list = workflowData$config_list,
        itsd_selections = if (from_rds) normData$rds_record$itsd_selections else normData$itsd_selections, ruv_optimization_results = normData$ruv_optimization_results,
        correlation_results = normData$correlation_results, assay_names = normData$assay_names,
        export_timestamp = exportTimestamp, omic_type = binding$omic_type, experiment_label = experimentLabel,
        normalization_method = used("norm_method"), ruv_mode = if (from_rds) normData$ruv_run_inputs$ruv_mode_recorded else
            omicNormEffectiveRuvMode(omicNormRuvInput(input, workflowData), binding$omic_type), itsd_applied = used("apply_itsd"),
        itsd_aggregation = if (isTRUE(used("apply_itsd"))) used("itsd_aggregation") else
            if (identical(used("apply_itsd"), "not recorded")) "not recorded" else NA,
        # KIT-172: the offset the log step used (the record's; the tab no longer renders the field).
        log_offset = omicNormRecordedLog2Offset(manager, binding$prefix) %||%
            if (from_rds) used("log_offset") else input$log_offset %||% NA,
        # with no filter applied there is no threshold to name: the box may hold one of a press that was cancelled
        correlation_threshold = if (from_rds || isTRUE(normData$correlation_filtering_complete))
            used("min_pearson_correlation_threshold"), ruv_grouping_variable = used("ruv_grouping_variable"),
        feature_counts = feature_counts),
        stats::setNames(list(workflowData[[export$counts_field]]), export$counts_field),
        list(qc_params = workflowData$qc_params, normalization_complete = normData$normalization_complete,
            ruv_complete = normData$ruv_complete, correlation_filtering_complete = normData$correlation_filtering_complete),
        # KIT-242 (VAL-242 OD-2 (b); outcome 6): what the ITSD step did per assay, from the state (the summary's "ITSD
        # applied" line reads it; `itsd_applied` above keeps the checkbox, what the user asked for).
        # (only when the state records it, so a session list of a state without the ITSD step keeps its fields)
        if (!is.null(omicsItsdOutcomeOfState(current_s4))) list(itsd_outcome_per_assay = omicsItsdOutcomeOfState(current_s4)))
    # KIT-255 (VAL-283): the samples the correlation filter set missing in one assay (added only when there are any, so a session
    # without them is the list it was).
    excluded <- tryCatch(readWorkflowOmicsMetadata(binding, manager, current_state_name)$slots$args$correlation_exclusions,
        error = function(error) NULL)
    if (!is.null(excluded)) session$correlation_exclusions <- excluded
    # KIT-312 (ticket 3.3, audit I-03): the design tab's supplied RUV control list is saved with the session (only when
    # there is one, so a session without a list is the list it was).
    if (length(workflowData$ruv_control_list)) session$ruv_control_list <- workflowData$ruv_control_list
    # A skipped correlation filter (added only then): the summary says so. `correlation_threshold` above keeps the
    # number it held before (the last applied filter's, else the slider's); a load of a skipped filter does not use it.
    if (omicsCorrelationWasSkipped(manager, binding$prefix)) session$correlation_skipped <- TRUE
    # Which imported sample each name of the exported design is: only the session's own record is true for its design.
    if (!is.null(workflowData$design_renames)) session$design_renames <- workflowData$design_renames
    # KIT-326: the k a RUV-III run with a declared design removed, per assay (that run leaves `ruv_optimization_results` empty, so
    # the export summary read "RUV skipped or not applied" after a correction). Only when there is one.
    applied <- lapply(Filter(function(assay) isTRUE(assay$applied), normData$ruv_design_result$assays),
        function(assay) list(k = assay$k))
    if (from_rds && !length(applied)) applied <- normData$rds_record$ruv_design_applied
    if (length(applied)) session$ruv_design_applied <- applied
    session
}

#' Put a session's supplied RUV control list back on the bus (KIT-312, ticket 3.3, audit I-03); a session without one
#' leaves the bus as it is.
#' @param workflow_data The bus. @param session_data The session list.
#' @noRd
restoreWorkflowOmicsControlList <- function(workflow_data, session_data) {
    if (length(session_data$ruv_control_list)) workflow_data$ruv_control_list <- as.character(session_data$ruv_control_list)
    invisible(workflow_data)
}

#' The ITSD step's per-assay outcome a state carries (KIT-242): applied, the reason where not, and the count of standards
#' used; NULL for a state made before KIT-242 or before the ITSD step.
#' @noRd
omicsItsdOutcomeOfState <- function(object) {
    itsd <- tryCatch(object@args$ITSDNormalization, error = function(e) NULL)
    if (is.null(itsd$applied_per_assay)) return(NULL)
    list(applied = itsd$applied_per_assay, reason = itsd$not_applied_reason_per_assay %||% list(),
        counts = itsd$itsd_counts_per_assay %||% list())
}

#' The session summary's "ITSD applied" text (KIT-242, outcome 6): per assay when the state records it ("A1 yes (5
#' standards); A2 no (no internal standard matched)"), else the checkbox as before. Draft wording (VAL-41).
#' @noRd
omicsItsdSummaryText <- function(sessionData) {
    outcome <- sessionData$itsd_outcome_per_assay
    if (identical(sessionData$itsd_applied, "not recorded")) return("not recorded")
    if (!isTRUE(sessionData$itsd_applied) || is.null(outcome)) return(ifelse(isTRUE(sessionData$itsd_applied), "Yes", "No"))
    reasons <- c(no_standard_matched = "no internal standard matched", no_pattern_column = "no annotation column to search",
        no_standard_selected = "no internal standard selected", no_import_pattern = "the import gave no pattern")
    paste(vapply(names(outcome$applied), function(assay) {
        if (isTRUE(outcome$applied[[assay]])) return(sprintf("%s yes (%d standards)", assay, as.integer(outcome$counts[[assay]] %||% 0L)))
        reason <- outcome$reason[[assay]] %||% ""
        sprintf("%s no (%s)", assay, if (reason %in% names(reasons)) reasons[[reason]] else reason)
    }, character(1)), collapse = "; ")
}

#' The session summary's RUV lines (KIT-326): the optimisation's per assay, then the k of a declared-design run for an
#' assay it does not cover; "skipped or not applied" only when neither exists.
#' @param sessionData The session list.
#' @noRd
omicsRuvSessionSummaryLines <- function(sessionData) {
    lines <- ""
    for (assay_name in names(sessionData$ruv_optimization_results)) {
        result <- sessionData$ruv_optimization_results[[assay_name]]
        if (!is.null(result) && isTRUE(result$success)) {
            # KIT-190 I01: the k removed, with the k found where the cap reduced it.
            lines <- paste0(lines, omicsRuvExportSummaryLine(assay_name, result))
        }
    }
    for (assay_name in names(sessionData$ruv_design_applied)) {
        if (!assay_name %in% names(sessionData$ruv_optimization_results)) {
            lines <- paste0(lines, sprintf("\n  %s: k=%d (RUV-III applied)", assay_name,
                as.integer(sessionData$ruv_design_applied[[assay_name]]$k)))
        }
    }
    if (lines != "") return(lines)
    if (identical(sessionData$ruv_mode, "not recorded")) "\n  (not recorded)" else "\n  (RUV skipped or not applied)"
}

#' The normalisation export's files under the owner's publication request (KIT-105 W2, from `saveLipidNormExportArtifacts`
#' and metab's `saveMetabNormExportSessionRdsFiles`, `saveMetabNormExportMetadataFiles` and `saveMetabNormExportSummaryFile`;
#' KIT-071, the KIT-042/043 pattern): the session RDS pair published by `runWorkflowLegacyExport` (the journal and
#' `export_complete_<id>.json` are the manifest), then the three metadata RDS files and the summary text, named and laid
#' out as every build before.
#' @param binding The omic's binding (the summary's title).
#' @param sessionData The session list.
#' @param sourceDir The project source directory.
#' @param publicationRequest The owner's request (`request_id`, `timestamp`); required.
#' @param export The omic's `norm$export` (`prefix`).
#' @param advance Optional `function(amount, detail)`: metab's tab steps its progress display through the files; lipid's
#'   passes none.
#' @param summaryTime The summary's export time: the session's (lipid); metab's tab passes the time the summary is written.
#' @return The file names and paths, under both namings the tabs read, and the publication receipt.
#' @noRd
saveWorkflowOmicsNormSessionArtifacts <- function(binding, sessionData, sourceDir, publicationRequest, export, advance = NULL,
    summaryTime = sessionData$export_timestamp, saveRdsFn = saveRDS, writeLinesFn = writeLines, logInfoFn = logger::log_info,
    logWarnFn = logger::log_warn) {
    if (is.null(publicationRequest)) cli::cli_abort("the session export needs the owner's publication request", class = "saved_entity_scope")
    step <- function(amount, detail) if (is.function(advance)) advance(amount, detail)
    prefix <- export$prefix
    step(0.3, "Saving to file...")
    session_filename <- sprintf("%sfiltered_session_data_%s.rds", prefix, publicationRequest$timestamp)
    session_filepath <- file.path(sourceDir, session_filename)
    latest_filename <- paste0(prefix, "filtered_session_data_latest.rds")
    latest_filepath <- file.path(sourceDir, latest_filename)
    publication <- runWorkflowLegacyExport(sessionData, sourceDir, publicationRequest$request_id, publicationRequest$timestamp,
        serializeFn = saveRdsFn, prefix = prefix)
    logInfoFn(sprintf("*** EXPORT: Session data saved to: %s ***", session_filepath))
    step(0.1, "Creating latest version...")
    logInfoFn(sprintf("*** EXPORT: Latest version saved to: %s ***", latest_filepath))

    step(0.1, "Saving metadata files...")
    tryCatch({
        save_metadata <- function(value, name) {
            saveRdsFn(value, file.path(sourceDir, paste0(prefix, name, ".RDS")))
            logInfoFn(sprintf("*** EXPORT: Saved %s%s.RDS ***", prefix, name))
        }
        if (!is.null(sessionData$ruv_optimization_results) && length(sessionData$ruv_optimization_results) > 0) {
            save_metadata(sessionData$ruv_optimization_results, "ruv_optimization_results")
        }
        if (!is.null(sessionData$itsd_selections) && length(sessionData$itsd_selections) > 0) {
            save_metadata(sessionData$itsd_selections, "itsd_selections")
        }
        if (!is.null(sessionData$qc_params)) save_metadata(sessionData$qc_params, "qc_params")
    }, error = function(e) {
        logWarnFn(sprintf("*** WARNING: Some metadata files could not be saved: %s ***", e$message))
    })

    step(0.2, "Creating summary...")
    ruv_summary_lines <- omicsRuvSessionSummaryLines(sessionData)
    feature_summary_lines <- ""
    for (assay_name in names(sessionData$feature_counts)) {
        counts <- sessionData$feature_counts[[assay_name]]
        feature_summary_lines <- paste0(feature_summary_lines, sprintf("\n  %s: %d features, %d samples", assay_name, counts$features,
            counts$samples))
    }
    title <- paste0(toupper(substr(binding$omic_type, 1L, 1L)), substring(binding$omic_type, 2L))
    summary_content <- sprintf(
        "%s Normalised Session Data Export Summary\n===================================================\n\nExport Timestamp: %s\nSession File: %s\n\nData Summary:%s\n\nNormalisation Parameters:\n- Method: %s\n- ITSD applied: %s\n- ITSD aggregation: %s\n- Log2 offset: %s\n- RUV mode: %s\n- RUV grouping variable: %s\n- Correlation threshold: %s\n\nRUV Optimisation Results (per-assay):%s\n\nContrasts:\n%s\n\nThis data is ready for differential abundance analysis.\nUse 'Load Filtered Session' in the Differential abundance tab to import.\n",
        title, format(summaryTime, "%Y-%m-%d %H:%M:%S"), session_filename, feature_summary_lines, sessionData$normalization_method,
        omicsItsdSummaryText(sessionData),
        ifelse(is.na(sessionData$itsd_aggregation), "N/A", sessionData$itsd_aggregation),
        sessionData$log_offset, sessionData$ruv_mode, sessionData$ruv_grouping_variable,
        if (isTRUE(sessionData$correlation_skipped)) "not applied (the filter was skipped)" else
            ifelse(is.null(sessionData$correlation_threshold), "N/A", sessionData$correlation_threshold), ruv_summary_lines,
        if (!is.null(sessionData$contrasts_tbl)) paste(sessionData$contrasts_tbl$friendly_names, collapse = "\n") else "None defined")
    summary_filepath <- file.path(sourceDir, paste0(prefix, "filtered_session_summary.txt"))
    writeLinesFn(summary_content, summary_filepath)
    logInfoFn(sprintf("*** EXPORT: Summary saved to: %s ***", summary_filepath))

    list(session_filename = session_filename, session_filepath = session_filepath, sessionFilename = session_filename,
        sessionFilepath = session_filepath, latestFilename = latest_filename, latestFilepath = latest_filepath,
        summaryFilepath = summary_filepath, publication = publication)
}

#' DIA name of `runWorkflowOwnedSessionExport` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `runWorkflowOwnedSessionExport`.
#' @return What `runWorkflowOwnedSessionExport` returns.
#' @noRd
runDIAOwnedSessionExport <- runWorkflowOwnedSessionExport

#' Serialize a complete DIA history without returning it to publication callers.
#' @param manager Active DIA adapter.
#' @param request Owned generation and destination metadata.
#' @param workflowData,normData,input Existing module inputs.
#' @param collectFn,serializeFn Existing session collector and legacy RDS writer.
#' @param prefix The omic's file-name prefix (see `runDIAOwnedSessionExport`).
#' @return Metadata-only legacy view; all full-history call-frame roots expire here.
#' @noRd
serializeDIAOwnedSessionExport <- function(manager, request, workflowData, normData,
    input, collectFn, serializeFn, prefix = "") {
    context <- manager$.context
    on.exit({ context$working <- new.env(parent = emptyenv()) }, add = TRUE)
    session_data <- collectFn(workflowData = workflowData, normData = normData, input = input)
    # The proteomics session carries the whole history; a lipidomics or metabolomics session (KIT-071) carries the
    # head's state only, so the history check applies to the proteomics owner.
    proteomics <- identical(context$omic_type %||% "proteomics", "proteomics")
    if (!is.list(session_data) || proteomics &&
        !identical(names(session_data$r6_complete_states), names(context$snapshot$states))) {
        cli::cli_abort("DIA export history is incomplete", class = "saved_entity_corrupt")
    }
    request$correlation_reference <- saveDIAOwnedValue(session_data$correlation_filtered_s4,
        "export-correlation", manager)
    metadata <- workflowExportMetadata(session_data)
    request$metadata_reference <- saveDIAStateValue(context, metadata, "export-metadata")
    context$export_pending <- request
    paths <- workflowExportPaths(request$root, request$request_id)
    stageWorkflowLegacyExport(session_data, paths, request$request_id, request$timestamp,
        serializeFn = serializeFn, serialize_only = TRUE, prefix = prefix)
    metadata
}

#' Refuse dependent work until the current export has finished publication.
#' @param manager Existing state owner, possibly NULL or native.
#' @return NULL invisibly, or a pending-output condition.
#' @noRd
assertWorkflowExportReady <- function(manager, allow_action = NULL) {
    if (usesDIAReferenceStates(manager)) {
        reference <- getDIAStateReference(manager)
        request <- manager$.context$snapshot$action_outputs[[reference$entity_id]]
        completed <- !is.null(request) && isTRUE(manager$.context$snapshot$completed_outputs[[reference$entity_id]][[request$label]])
        if (!is.null(request) && !completed && !identical(request$label, allow_action)) {
            paths <- workflowExportPaths(request$root, request$request_id)
            journal <- if (file.exists(file.path(paths$request_dir, "journal.json")))
                jsonlite::read_json(file.path(paths$request_dir, "journal.json")) else NULL
            # The correlation filter's step and its two buttons are named (DRAFT wording).
            unwritable <- workflowPathPendingReason()
            if (!identical(journal$status, "complete")) cli::cli_abort(
                if (!is.null(unwritable)) unwritable else if (identical(request$label, "correlation")) paste("the correlation filter did not finish. Apply or skip",
                    "the correlation filter again on the Normalisation tab.") else
                    paste0(request$label, " outputs are pending; retry that action"),
                class = "saved_entity_outputs_pending")
        }
    }
    if (usesDIAReferenceStates(manager) && manager$current_state %in% c("qvalue_filtered",
        "protein_peptide_filtered", "precursor_rollup", "intensity_filtered", "sample_filtered",
        "replicate_filtered", "imputed", "protein_s4_created", "protein_accession_cleaned",
        "protein_intensity_filtered", "duplicates_removed", "protein_replicate_filtered") &&
        !is.null(resumeDIAQvalueOutput(manager, readDIAStateMetadata(manager), hydrate = FALSE))) {
        cli::cli_abort(workflowPathPendingReason() %||% "QC outputs are pending; retry Apply to publish them",
            class = "saved_entity_outputs_pending")
    }
    if (inherits(manager, "DIAStateAdapter") && !is.null(manager$.context$export_pending) &&
        !identical(allow_action, "session-export")) {
        cli::cli_abort(workflowPathPendingReason() %||% "session outputs are pending; retry export before dependent actions",
            class = "saved_entity_outputs_pending")
    }
    invisible(NULL)
}

#' DIA name of `assertWorkflowExportReady` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `assertWorkflowExportReady`.
#' @return What `assertWorkflowExportReady` returns.
#' @noRd
assertDIAExportReady <- assertWorkflowExportReady

#' Publish included DIA action files separately from their accepted science.
#' @param manager,reference Owner and accepted scientific checkpoint.
#' @param label Existing action name used by its retry boundary.
#' @param destinations Named existing output directories.
#' @param produce Function writing only to corresponding staged directories.
#' @return Bounded display handoff after all files have been acknowledged.
#' @noRd
publishWorkflowActionOutputs <- function(manager, reference, label, destinations, produce, identity = NULL) {
    clearWorkflowPathFailure()
    context <- manager$.context
    destinations <- destinations[!vapply(destinations, is.null, logical(1))]
    root <- context$experiment_paths$source_dir %||% destinations[[1L]]
    request_key <- digest::digest(list(state = reference$entity_id, action = label, identity = identity), algo = "sha256")
    staging <- workflowStagedRequest(root, "action", request_key, label)
    request_id <- staging$request_id
    paths <- workflowExportPaths(root, request_id)
    journal_path <- file.path(paths$request_dir, "journal.json")
    owner <- function() {
        checkWorkflowEntityStore(context$store)
        if (!identical(getDIAStateReference(manager), reference)) {
            cli::cli_abort("action publication was superseded", class = "saved_entity_scope")
        }
    }
    owner()
    snapshot <- context$snapshot
    snapshot$action_outputs[[reference$entity_id]] <- list(root = root, request_id = request_id, label = label)
    snapshot$completed_outputs[[reference$entity_id]][[label]] <- FALSE
    publishDIAStateHead(context, snapshot)
    journal <- if (file.exists(journal_path)) jsonlite::read_json(journal_path) else list(
        schema = "multischolar.dia_qc_publication.v1", status = "outputs_pending",
        request_id = request_id, state_id = reference$entity_id,
        incarnation = context$store$identity$incarnation, files = NULL)
    if (!identical(journal$state_id, reference$entity_id) ||
        !identical(journal$incarnation, context$store$identity$incarnation)) {
        cli::cli_abort("action publication identity differs", class = "saved_entity_scope")
    }
    was_complete <- identical(journal$status, "complete")
    writeWorkflowExportJournal(paths, journal)
    staged_root <- file.path(paths$request_dir, staging$staged)
    # Until an inventory is journaled, staged files belong to no accepted attempt.
    if (is.null(journal$files)) unlink(path.expand(staged_root), recursive = TRUE, expand = FALSE)
    staged <- stats::setNames(lapply(names(destinations), function(role) {
        checkSavedEntityString(role, "output role")
        path <- file.path(staged_root, role)
        dir.create(path, recursive = TRUE, showWarnings = FALSE)
        path
    }), names(destinations))
    display_path <- file.path(paths$request_dir, "display.rds")
    if (is.null(journal$files)) {
        workflowExportBoundary("before_action_outputs")
        display <- produce(staged)
        if (as.numeric(object.size(display)) > 67108864) cli::cli_abort(
            "action display handoff exceeds limits", class = "saved_entity_limit")
        saveRDS(display, display_path, version = 3)
        members <- list.files(staged_root, recursive = TRUE, full.names = FALSE)
        if (!length(members) || length(members) > 10000L) cli::cli_abort(
            "action output inventory is empty or oversized", class = "saved_entity_outputs_pending")
        journal$files <- stats::setNames(lapply(members, function(member) {
            checkSavedEntityPath(context$store, member)
            path <- file.path(staged_root, member)
            if (file.size(path) <= 0) cli::cli_abort("action output is empty", class = "saved_entity_outputs_pending")
            list(sha256 = digest::digest(file = path, algo = "sha256"), bytes = file.size(path))
        }), members)
        journal$display_sha256 <- digest::digest(file = display_path, algo = "sha256")
        syncWorkflowExportPaths(c(file.path(staged_root, members), display_path, staged_root), paths$root)
        journal$status <- "staged"
        writeWorkflowExportJournal(paths, journal)
    }
    previous <- file.path(paths$request_dir, "previous")
    for (member in names(journal$files)) {
        owner()
        fields <- strsplit(member, "/", fixed = TRUE)[[1L]]
        if (length(fields) < 2L || !fields[[1L]] %in% names(destinations)) {
            cli::cli_abort("action output path differs", class = "saved_entity_corrupt")
        }
        source <- file.path(staged_root, member)
        expected <- journal$files[[member]]
        if (!file.exists(source) || !isTRUE(file.size(source) == expected$bytes) ||
            !identical(digest::digest(file = source, algo = "sha256"), expected$sha256)) {
            cli::cli_abort("staged action output changed", class = "saved_entity_corrupt")
        }
        destination <- file.path(destinations[[fields[[1L]]]], paste(fields[-1L], collapse = "/"))
        if (!dir.exists(dirname(destination))) dir.create(dirname(destination), recursive = TRUE)
        backup <- file.path(previous, member)
        # KIT-052: a copy into a path longer than 259 characters fails on Windows with long paths disabled; it is named.
        if (file.exists(destination) && !file.exists(backup)) {
            dir.create(dirname(backup), recursive = TRUE, showWarnings = FALSE)
            copied <- file.copy(destination, backup)
            checkWorkflowFigureFiles(backup, "cannot retain previous action output", copied = copied)
        }
        temporary <- tempfile(".publish-", tmpdir = dirname(destination))
        copied <- file.copy(source, temporary)
        checkWorkflowFigureFiles(temporary, paste("cannot stage action output publication of",
            gsub("([{}])", "\\1\\1", member)), copied = copied)
        syncWorkflowExportPaths(temporary, dirname(destination))
        if (!file.rename(temporary, destination)) cli::cli_abort("cannot publish action output")
        syncWorkflowExportPaths(c(destination, dirname(destination)), dirname(destination))
        workflowExportBoundary("between_action_publications")
    }
    if (!identical(digest::digest(file = display_path, algo = "sha256"), journal$display_sha256)) {
        cli::cli_abort("action display changed", class = "saved_entity_corrupt")
    }
    workflowExportBoundary("before_action_acknowledgement")
    journal$status <- "complete"
    writeWorkflowExportJournal(paths, journal)
    acknowledgeDIAOutputs(manager, reference, label)
    if (!was_complete) requestDIAReclamation(manager, reference, request_id, label)
    readRDS(display_path)
}

#' DIA name of `publishWorkflowActionOutputs` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `publishWorkflowActionOutputs`.
#' @return What `publishWorkflowActionOutputs` returns.
#' @noRd
publishDIAActionOutputs <- publishWorkflowActionOutputs

#' Record portable completion independently of local publication-journal paths.
#' @param manager,reference Accepted state owner and descriptor.
#' @param label Completed output group.
#' @return NULL invisibly; this publishes metadata, never a scientific checkpoint.
#' @noRd
acknowledgeDIAOutputs <- function(manager, reference, label) {
    snapshot <- manager$.context$snapshot
    snapshot$completed_outputs[[reference$entity_id]][[label]] <- TRUE
    publishDIAStateHead(manager$.context, snapshot)
    invisible(NULL)
}

#' Reuse only the unchanged completed export belonging to the current DIA head.
#' @param manager Current state owner, possibly the ordinary native manager.
#' @param path Selected session file; external or changed files return NULL.
#' @return Minimal legacy session view, or NULL for the existing full restore path.
#' @noRd
resolveDIAOwnedExport <- function(manager, path) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    context <- manager$.context
    checkWorkflowEntityStore(context$store)
    assertDIAExportReady(manager)
    request <- context$owned_export
    # an export as a session archive has no `.rds` path: a chosen `.rds` is then another file
    if (is.null(request$path) || !file.exists(path) ||
        !identical(request$identity, context$store$identity) ||
        !identical(request$generation, context$head$entity_id) ||
        !identical(normalizePath(path, winslash = "/"), normalizePath(request$path, winslash = "/")) ||
        !identical(as.numeric(file.size(path)), as.numeric(request$bytes)) ||
        !file.exists(request$completion)) return(NULL)
    completion <- jsonlite::read_json(request$completion)
    if (!identical(completion$status, "complete") ||
        !identical(completion$request_id, request$request_id) ||
        !identical(completion$session_sha256, request$sha256) ||
        !identical(digest::digest(file = path, algo = "sha256"), request$sha256)) return(NULL)
    session <- resolveDIAStateValue(context, request$metadata_reference)
    session$current_s4_object <- resolveDIAStateValue(context, request$state_reference)$data
    session$correlation_filtered_s4 <- resolveDIAOwnedValue(request$correlation_reference, manager)
    session
}

#' Identify one immutable descriptor accepted by the shared saved-entity store.
#' @param value Candidate value.
#' @return TRUE for descriptor-shaped references.
#' @noRd
isSavedWorkflowReference <- function(value) {
    is.list(value) && !is.data.frame(value) && identical(value[["schema", exact = TRUE]], 1L) &&
        is.character(value$entity_id) && length(value$entity_id) == 1L &&
        grepl("^[a-f0-9]{64}$", value$entity_id) && is.list(value$payload)
}

#' Create one export-scoped decoder owner with identity de-duplication.
#' @param store Open shared saved-entity store.
#' @return Mutable scope; call releaseWorkflowExportHydrationScope when finished.
#' @noRd
newWorkflowExportHydrationScope <- function(store) {
    checkWorkflowEntityStore(store)
    scope <- new.env(parent = emptyenv())
    scope$store <- store
    scope$values <- new.env(hash = TRUE, parent = emptyenv())
    scope$unique_decodes <- 0L
    scope$reference_uses <- 0L
    scope$mutable_clones <- 0L
    scope$released <- FALSE
    scope
}

#' Decode one reference once within an active export scope.
#' @param scope Export hydration scope.
#' @param reference Accepted saved descriptor.
#' @return Hydrated value; mutable-reference payloads receive an isolated clone.
#' @noRd
hydrateWorkflowExportReference <- function(scope, reference) {
    if (!is.environment(scope) || isTRUE(scope$released) ||
        !isSavedWorkflowReference(reference)) {
        cli::cli_abort("invalid export hydration request", class = "saved_entity_invalid")
    }
    scope$reference_uses <- scope$reference_uses + 1L
    id <- reference$entity_id
    if (!exists(id, envir = scope$values, inherits = FALSE)) {
        value <- hydrateSavedWorkflowEntity(scope$store, reference)
        assign(id, value, envir = scope$values)
        scope$unique_decodes <- scope$unique_decodes + 1L
    }
    value <- get(id, envir = scope$values, inherits = FALSE)
    if (hasMutableWorkflowEntityOwner(value)) {
        scope$mutable_clones <- scope$mutable_clones + 1L
        value <- unserialize(serialize(value, NULL, version = 3))
    }
    value
}

#' Hydrate the existing complete legacy session fields within one scope.
#' @param scope Active export hydration scope.
#' @param session_template Existing self-contained session shape with optional refs.
#' @return Complete resident legacy session; no reference-only substitution.
#' @noRd
hydrateWorkflowExportSession <- function(scope, session_template) {
    if (!is.list(session_template) || !is.list(session_template$r6_complete_states)) {
        cli::cli_abort("invalid legacy session template", class = "saved_entity_invalid")
    }
    session <- session_template
    states <- session$r6_complete_states
    for (name in names(states)) {
        state <- states[[name]]
        if (!is.list(state) || is.null(names(state))) {
            cli::cli_abort("invalid legacy history record", class = "saved_entity_invalid")
        }
        if (isSavedWorkflowReference(state$data)) {
            state$data <- hydrateWorkflowExportReference(scope, state$data)
        }
        states[[name]] <- state
    }
    session$r6_complete_states <- states
    for (field in c("current_s4_object", "correlation_filtered_s4")) {
        if (isSavedWorkflowReference(session[[field]])) {
            session[[field]] <- hydrateWorkflowExportReference(scope, session[[field]])
        }
    }
    session
}

#' Report export-scope counters without hydrating another value.
#' @param scope Active export hydration scope.
#' @return Decode/use/clone and resident-entry counters.
#' @noRd
workflowExportHydrationInfo <- function(scope) {
    if (!is.environment(scope)) {
        cli::cli_abort("invalid export hydration scope", class = "saved_entity_invalid")
    }
    list(unique_decodes = scope$unique_decodes,
        reference_uses = scope$reference_uses,
        mutable_clones = scope$mutable_clones,
        resident_entries = if (isTRUE(scope$released)) 0L else
            length(ls(scope$values, all.names = TRUE)))
}

#' Release every export-owned hydrated value.
#' @param scope Export hydration scope.
#' @return TRUE invisibly; repeated release is harmless.
#' @noRd
releaseWorkflowExportHydrationScope <- function(scope) {
    if (!is.environment(scope)) {
        cli::cli_abort("invalid export hydration scope", class = "saved_entity_invalid")
    }
    if (isTRUE(scope$released)) return(invisible(TRUE))
    scope$values <- new.env(hash = TRUE, parent = emptyenv())
    scope$store <- NULL
    scope$released <- TRUE
    invisible(TRUE)
}

#' Named publication boundaries for deterministic failure injection.
#' @param phase Publication phase.
#' @return NULL invisibly.
#' @noRd
workflowExportBoundary <- function(phase) invisible(NULL)

#' Validate a request-owned export directory and token.
#' @param output_dir Existing destination directory.
#' @param request_id Idempotent request token.
#' @return Canonical root and request staging paths.
#' @noRd
workflowExportPaths <- function(output_dir, request_id) {
    if (!is.character(output_dir) || length(output_dir) != 1L ||
        !dir.exists(output_dir) || !is.character(request_id) ||
        length(request_id) != 1L || is.na(request_id) ||
        !grepl("^[A-Za-z0-9_-]{1,80}$", request_id)) {
        cli::cli_abort("invalid export publication request", class = "saved_entity_invalid")
    }
    root <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
    staging_root <- file.path(root, ".workflow-export")
    if (!dir.exists(staging_root) && !dir.create(staging_root)) {
        cli::cli_abort("cannot create export staging root", class = "saved_entity_write")
    }
    request_dir <- file.path(staging_root, request_id)
    if (!dir.exists(request_dir) && !dir.create(request_dir)) {
        cli::cli_abort("cannot create export request directory", class = "saved_entity_write")
    }
    list(root = root, staging_root = normalizePath(staging_root, winslash = "/"),
        request_dir = normalizePath(request_dir, winslash = "/"))
}

#' Name the staging folder of one figure or action publication under `<root>/.workflow-export` (KIT-052,
#' decision M18). The names are short because the staged path counts against the 259 characters a Windows
#' path may have; a publication journaled under the earlier long name keeps that name and its inner
#' folder, so one left pending is still found. Every caller that builds a staged path asks here.
#' @param root Publication root holding `.workflow-export`.
#' @param kind "qvalue" (key: the state's entity id) or "action" (key: the request digest).
#' @param key Hexadecimal identity of the publication.
#' @param label Action label, part of the earlier action name only.
#' @return `request_id` (the folder under `.workflow-export`) and `staged` (the folder of files inside it).
#' @noRd
workflowStagedRequest <- function(root, kind = c("qvalue", "action"), key, label = NULL) {
    kind <- match.arg(kind)
    earlier <- if (kind == "qvalue") paste0("qvalue-", substr(key, 1L, 40L)) else
        paste0("dia-", label, "-", substr(key, 1L, 32L))
    if (file.exists(file.path(root, ".workflow-export", earlier, "journal.json"))) {
        return(list(request_id = earlier, staged = if (kind == "qvalue") "figures" else "files"))
    }
    list(request_id = paste0(if (kind == "qvalue") "q-" else "a-", substr(key, 1L, 16L)), staged = "f")
}

#' Abort when an expected figure is missing or empty after rendering (KIT-052). A graphics device can
#' fail with a warning only (the PNG device on Windows cannot write a path longer than 259 characters),
#' so the files are checked and the condition names them and, on Windows, the over-long path.
#' @param files Expected figure paths.
#' @param message First line of the condition.
#' @param class Further condition classes, after `workflow_figure_unwritten`.
#' @param windows Whether the Windows path limit applies; an argument so the wording is testable.
#' @param copied For copies, `file.copy`'s result per file: a file is unwritten when its copy failed or it is missing (a
#'   copy may carry an empty file), and the Windows hint names the limit a copy has (long paths disabled).
#' @return `files` invisibly when every one exists with content.
#' @noRd
checkWorkflowFigureFiles <- function(files, message = "required figures were not written", class = NULL,
    windows = identical(.Platform$OS.type, "windows"), copied = NULL) {
    size <- file.size(files)
    unwritten <- files[if (is.null(copied)) is.na(size) | size <= 0 else !copied | is.na(size)]
    if (!length(unwritten)) return(invisible(files))
    lengths <- nchar(enc2utf8(unwritten), type = "chars")
    # KIT-052 (KIT-134 run 44241609555): ggsave's PNG device (ragg) writes no file from 260 characters even with Windows
    # long paths enabled; a copy and every other writer fail from 260 only with them disabled, Windows' default.
    hint <- if (is.null(copied)) paste("the longest of these paths is {max(lengths)} characters; Windows cannot write a",
        "figure whose path is longer than 259 characters. Move the project to a folder with a shorter path.") else
        paste("the longest of these paths is {max(lengths)} characters: the project folder's path is too long for Windows",
            "with long paths disabled, where a path may have at most 259 characters. Move the project to a folder with a",
            "shorter path, or enable Windows long paths.")
    if (windows && any(lengths > (if (is.null(copied)) 259L else workflowPathLimit()))) {
        workflowPathFailureSeen$longest <- max(lengths)
    }
    # The reason comes first: a worker's error is cut at 1024 characters.
    cli::cli_abort(c(message,
        # ggsave's PNG device stops at 259 whatever the system's setting; a copy only where a limit is found by writing.
        if (windows && any(lengths > (if (is.null(copied)) 259L else workflowPathLimit()))) c("x" = hint),
        "x" = "missing or empty: {.file {basename(unwritten)}}",
        "i" = "in {.path {unique(dirname(unwritten))}}"),
        class = c("workflow_figure_unwritten", class))
}

#' KIT-257 (VAL-250): remove a run's own earlier files before the run, by exact path. The present files that are not
#' directories are removed with `unlink(expand = FALSE)`, so a bracket or star in the project's path is never read as a
#' pattern (KIT-243 I02); a path that is a directory is never deleted and counts as not removed. One logger line names
#' the files removed. A leading `~` is expanded first (AUDIT-KIT-257-impl I02): `unlink(expand = FALSE)` does not.
#' @param files The paths to remove; absent ones are skipped.
#' @param message The refusal's text, `%s` the paths still present.
#' @return The removed paths, invisibly; a condition of class `workflow_figure_unwritten` when any is still present.
#' @noRd
removeWorkflowOwnFiles <- function(files, message) {
    files <- path.expand(files) # a leading `~` only; wildcards stay literal (`expand = FALSE` below)
    present <- files[file.exists(files)]
    removable <- present[!dir.exists(present)]
    unlink(removable, expand = FALSE)
    left <- present[file.exists(present)]
    if (length(left)) rlang::abort(sprintf(message, paste(left, collapse = ", ")), class = "workflow_figure_unwritten")
    if (length(removable)) logger::log_info(paste("Removed the earlier run's files:", paste(removable, collapse = ", ")))
    invisible(removable)
}

#' Copy every file under one folder into another, keeping the relative layout and the folders, and check that each
#' arrived (KIT-052): a copy into a path longer than 259 characters fails on Windows with long paths disabled, with a
#' warning only.
#' @param from Folder to copy from.
#' @param to Folder to copy into; created when `from` holds anything.
#' @param message,class The condition's first line and further classes (`checkWorkflowFigureFiles`).
#' @return The copied files' paths under `to`, invisibly.
#' @noRd
copyWorkflowFolder <- function(from, to, message, class = NULL) {
    folders <- list.dirs(from, full.names = FALSE, recursive = TRUE)
    files <- list.files(from, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    if (!length(files) && !any(nzchar(folders))) return(invisible(character()))
    for (folder in c(to, file.path(to, folders[nzchar(folders)]))) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    target <- file.path(to, files)
    copied <- file.copy(file.path(from, files), target, overwrite = TRUE)
    checkWorkflowFigureFiles(target, message, class, copied = copied)
    invisible(target)
}

#' The folder a short scratch folder is made in (KIT-131): `tempdir()`, except in a worker, whose `tempdir()` is under its
#' request-owned `TMPDIR` (`workflowUnitScratch`: deep in the project, unless its path holds white space): there the
#' system's temporary folder (`TMP`, else `TEMP`) when one is set and exists. A worker on Windows always has one, so a
#' figure drawn there stays well under 260 characters; a worker without one keeps `tempdir()`.
#' @return A folder.
#' @noRd
workflowShortScratchRoot <- function() {
    if (!identical(Sys.getenv("MULTISCHOLAR_WORKFLOW_WORKER"), "1")) return(tempdir())
    for (name in c("TMP", "TEMP")) {
        folder <- Sys.getenv(name)
        if (nzchar(folder) && dir.exists(folder)) return(folder)
    }
    tempdir()
}

#' Draw a publication's files in a short scratch folder (`workflowShortScratchRoot`) and copy them into `target`
#' (KIT-052): the worker's request folder lies deep in the project, and ggsave's PNG device on Windows writes nothing, and
#' says nothing, at a path of 260 characters or more. A file whose copy fails stops the step by name (`copyWorkflowFolder`).
#' @param target The folder the files belong in.
#' @param produce `function(scratch)` writing into `scratch`.
#' @param message First line of the condition when a copy fails (the in-process DA publication names its own folder).
#' @param folders Named folder names: each top-level folder of `scratch` named here arrives in `target` under the given
#'   name (a role's short folder in a worker's request folder, `workflowRequestPublication`); the others keep theirs.
#' @return What `produce` returns.
#' @noRd
withWorkflowShortFigureFolder <- function(target, produce,
    message = "the worker's publication files could not be copied into its request folder", folders = character()) {
    scratch <- tempfile("wfx-", tmpdir = workflowShortScratchRoot())
    dir.create(scratch)
    on.exit(unlink(path.expand(as.character(scratch)), recursive = TRUE, expand = FALSE), add = TRUE)
    value <- produce(scratch)
    for (role in intersect(names(folders), list.files(scratch, all.files = TRUE, no.. = TRUE))) {
        if (!file.rename(file.path(scratch, role), file.path(scratch, folders[[role]])))
            cli::cli_abort("cannot name the publication folder of {role}", class = "saved_entity_write")
    }
    copyWorkflowFolder(scratch, target, message, class = "saved_entity_outputs_pending")
    value
}

#' Run an in-process action publication's `produce` (`publishWorkflowActionOutputs`) with its staged folders in a short
#' folder under `tempdir()` and copy them into the staging folder (KIT-052, KIT-134 run 44275615462): drawn in the staging
#' folder, ggsave's PNG device on Windows wrote nothing, and said nothing, from 260 characters; a copy that fails is named.
#' @param staged The staged folders by role, all in one folder.
#' @param produce `function(staged)` writing only into the folders it is given.
#' @param message First line of the condition when a copy fails.
#' @return What `produce` returns.
#' @noRd
withWorkflowShortStaging <- function(staged, produce, message) {
    withWorkflowShortFigureFolder(dirname(staged[[1L]]), function(scratch) {
        short <- lapply(staged, function(path) {
            path <- file.path(scratch, basename(path))
            dir.create(path)
            path
        })
        produce(short)
    }, message)
}

#' The request ids a controller accepts: 12 hexadecimal characters, or the 32 of earlier releases (a project may still
#' hold one pending).
#' @noRd
WORKFLOW_REQUEST_ID_PATTERN <- "^wfx-[a-f0-9]{12}([a-f0-9]{20})?$"

#' A new request id. Short: it is a folder name in the store's working paths (Windows stops at 259 characters), and
#' the unit names already read these 12 characters.
#' @param generation The controller's generation.
#' @param directory The store's folder: an id it already holds a request under is drawn again.
#' @param draw The draw, for tests.
#' @noRd
workflowNewRequestId <- function(generation, directory = NULL,
    draw = function() paste0("wfx-", substr(digest::digest(list(Sys.time(), tempfile(), generation), algo = "sha256"), 1L, 12L))) {
    repeat {
        id <- draw()
        if (is.null(directory) || !file.exists(file.path(directory, ".workflow-export", id))) return(id)
    }
}

#' Delete the short publication folders (`workflowShortPublicationFolder`) whose request's journal says complete: the
#' results are in the project, and nothing reads the copies again. A folder of a pending request, or of a request that
#' is not found, is kept.
#' @param request_dir The request just published.
#' @noRd
removePublishedWorkflowCopies <- function(request_dir) {
    current <- workflowShortPublicationFolder(request_dir)
    if (is.null(current)) return(invisible(NULL))
    exports <- dirname(current)
    stores <- list.files(dirname(exports), pattern = "^[.]dia-(native|gui-adoption)", all.files = TRUE, full.names = TRUE)
    for (folder in list.files(exports, pattern = "^p-[a-f0-9]{12}$", full.names = TRUE)) {
        requests <- file.path(stores, ".workflow-entities", ".workflow-export", sub("^p-", "wfx-", basename(folder)))
        requests <- requests[dir.exists(requests)]
        complete <- length(requests) > 0L && all(vapply(requests, function(request) identical(tryCatch(
            readWorkflowExecutionJournal(list(request_dir = request))$status, error = function(error) NULL), "complete"),
            logical(1)))
        if (complete) unlink(path.expand(folder), recursive = TRUE, expand = FALSE)
    }
    invisible(NULL)
}

#' The folder a worker's publication is copied into inside its request folder, and the folder of each role there (KIT-052,
#' decision of 2026-11-19, option A). The request folder lies deep in the project
#' (`<root>/scripts/<omic>/.dia-native-<14>/.workflow-entities/.workflow-export/wfx-<32>`, names the profiling harness
#' reads), and a copy into a path longer than 259 characters fails on Windows with long paths disabled; so the
#' publication folder and its role folders have one-letter names. A request staged under the earlier names (`earlier`,
#' each role in its own name) is read there: one left pending in a project from before is published as before.
#' @param request_dir The request folder.
#' @param earlier The earlier publication folder: `da-publication` or `omics-publication`.
#' @return `path`, the publication folder, and `roles`, the role folders by role (none under the earlier name).
#' @noRd
workflowRequestPublication <- function(request_dir, earlier) {
    if (dir.exists(file.path(request_dir, earlier))) return(list(path = file.path(request_dir, earlier), roles = character()))
    path <- file.path(request_dir, "p")
    if (!dir.exists(path)) path <- workflowShortPublicationFolder(request_dir) %||% path
    list(path = path, roles = c(da_output_dir = "d", publication_graphs_dir = "g",
        gene_qc_dir = "t", lipid_qc_dir = "l", metabolite_qc_dir = "m"))
}

#' The short publication folder of a request made in a session's own store: `<source_dir>/.workflow-export/p-<12>`, two
#' levels up from the request folder's store (`<source_dir>/.dia-native-*/.workflow-entities/.workflow-export/<id>`), which
#' takes about 70 characters off every file the worker writes there. Still inside the project's scripts folder. A request
#' folder of any other shape keeps its own `p`.
#' @param request_dir The request folder.
#' @return The folder, or NULL.
#' @noRd
workflowShortPublicationFolder <- function(request_dir) {
    entities <- dirname(dirname(request_dir))
    state_root <- dirname(entities)
    if (!identical(basename(entities), ".workflow-entities") || !grepl("^[.]dia-(native|gui-adoption)", basename(state_root)))
        return(NULL)
    file.path(dirname(state_root), ".workflow-export", paste0("p-", substr(sub("^wfx-", "", basename(request_dir)), 1L, 12L)))
}

#' The folders of roles in a request's publication folder (`workflowRequestPublication`), or with `role = FALSE` the
#' roles of folders; a role without a short folder keeps its name.
#' @param x Roles, or folders.
#' @param roles The `roles` of `workflowRequestPublication`.
#' @param role TRUE: `x` are roles and their folders are returned; FALSE: the reverse.
#' @return A character vector as long as `x`.
#' @noRd
workflowRequestRoleFolder <- function(x, roles, role = TRUE) {
    from <- if (role) names(roles) else unname(roles)
    to <- if (role) unname(roles) else names(roles)
    ifelse(x %in% from, to[match(x, from)], x)
}

#' Flush explicit export-owned files and directories.
#' @param paths Existing paths.
#' @param root Export destination root.
#' @return TRUE invisibly.
#' @noRd
syncWorkflowExportPaths <- function(paths, root) {
    if (!length(paths) || any(!file.exists(paths) & !dir.exists(paths))) {
        cli::cli_abort("durable export sync is unavailable", class = "saved_entity_unsupported")
    }
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    paths <- unique(normalizePath(paths, winslash = "/", mustWork = TRUE))
    if (!all(paths == root | startsWith(paths, paste0(root, "/")))) {
        cli::cli_abort("export sync path escapes destination", class = "saved_entity_path")
    }
    command <- workflowToolPath("sync")
    if (!nzchar(command)) return(invisible(TRUE)) # KIT-044: no sync; durability "not guaranteed"
    if (!identical(system2(command, c("--", shQuote(paths))), 0L)) {
        cli::cli_abort("durable export sync failed", class = "saved_entity_write")
    }
    invisible(TRUE)
}

#' Atomically persist metadata for an already durable owned export stage.
#' @param paths Existing request paths.
#' @param journal Existing v1 publication metadata; never scientific objects.
#' @return Journal invisibly, after its file and directory are durable.
#' @noRd
writeWorkflowExportJournal <- function(paths, journal) {
    temporary <- tempfile("journal-", tmpdir = paths$request_dir)
    tryCatch(jsonlite::write_json(journal, temporary, auto_unbox = TRUE, pretty = TRUE, null = "null"),
        error = function(error) {
            unlink(path.expand(temporary), expand = FALSE)
            stop(error)
        })
    syncWorkflowExportPaths(temporary, paths$root)
    journal_path <- file.path(paths$request_dir, "journal.json")
    if (!file.rename(temporary, journal_path)) {
        cli::cli_abort("export journal publication failed", class = "saved_entity_write")
    }
    syncWorkflowExportPaths(c(journal_path, paths$request_dir, paths$staging_root, paths$root), paths$root)
    invisible(journal)
}

#' Finish a DIA latest-file copy using only a durable serialized-session journal.
#' @param paths Existing request paths.
#' @param copyFn,boundaryFn Existing copy operation and failure-injection boundary.
#' @return Outputs-pending journal with an independently verified latest checksum.
#' @noRd
completeWorkflowLegacyCopy <- function(paths, copyFn = file.copy,
    boundaryFn = workflowExportBoundary) {
    journal <- jsonlite::read_json(file.path(paths$request_dir, "journal.json"))
    if (!identical(journal$schema, "multischolar.workflow_export.v1") ||
        !identical(journal$status, "outputs_pending") ||
        !identical(journal$request_id, basename(paths$request_dir)) ||
        !is.null(journal$latest_sha256) || length(journal$additional) ||
        !identical(journal$staged_session, file.path(paths$request_dir, "session.rds")) ||
        !identical(journal$staged_latest, file.path(paths$request_dir, "latest.rds")) ||
        !isTRUE(as.numeric(file.size(journal$staged_session)) == journal$session_bytes)) {
        cli::cli_abort("serialized export journal is invalid", class = "saved_entity_corrupt")
    }
    boundaryFn("before_latest_copy")
    if (!isTRUE(copyFn(journal$staged_session, journal$staged_latest, overwrite = TRUE))) {
        cli::cli_abort("latest legacy copy failed", class = "saved_entity_write")
    }
    latest_hash <- digest::digest(file = journal$staged_latest, algo = "sha256")
    if (!identical(latest_hash, journal$session_sha256)) {
        cli::cli_abort("latest legacy copy differs", class = "saved_entity_corrupt")
    }
    syncWorkflowExportPaths(journal$staged_latest, paths$root)
    journal$latest_sha256 <- latest_hash
    writeWorkflowExportJournal(paths, journal)
    boundaryFn("after_latest_copy")
    journal
}

#' Stage one complete legacy serialization and independently verified copies.
#' @param session_data Complete self-contained legacy session.
#' @param paths Request paths from workflowExportPaths.
#' @param request_id Request token.
#' @param timestamp Fixed YYYYmmdd_HHMMSS string.
#' @param additional_files Named list of source and relative destination entries.
#' @param serializeFn,copyFn Injectable file operations for failure tests.
#' @param boundaryFn Failure-injection boundary.
#' @param serialize_only Internal DIA phase: journal serialization before any copies.
#' @param prefix The omic's file-name prefix (KIT-071); the journal records both published names.
#' @return Outputs-pending journal.
#' @noRd
stageWorkflowLegacyExport <- function(session_data, paths, request_id, timestamp,
    additional_files = list(), serializeFn = saveRDS, copyFn = file.copy,
    boundaryFn = workflowExportBoundary, serialize_only = FALSE, prefix = "") {
    if (!is.list(session_data) || !grepl("^[0-9]{8}_[0-9]{6}$", timestamp) ||
        !is.logical(serialize_only) || length(serialize_only) != 1L || is.na(serialize_only) ||
        isTRUE(serialize_only) && length(additional_files) ||
        !is.list(additional_files) ||
        length(additional_files) && (is.null(names(additional_files)) ||
            anyDuplicated(names(additional_files)))) {
        cli::cli_abort("invalid staged legacy export", class = "saved_entity_invalid")
    }
    if (!is.character(prefix) || length(prefix) != 1L || !grepl("^[a-z]*_?$", prefix)) {
        cli::cli_abort("invalid staged legacy export", class = "saved_entity_invalid")
    }
    session_name <- paste0(prefix, "filtered_session_data_", timestamp, ".rds")
    latest_name <- paste0(prefix, "filtered_session_data_latest.rds")
    staged_session <- file.path(paths$request_dir, "session.rds")
    staged_latest <- file.path(paths$request_dir, "latest.rds")
    boundaryFn("before_serialization")
    serializeFn(session_data, staged_session)
    boundaryFn("after_serialization")
    if (!file.exists(staged_session) || file.size(staged_session) <= 0) {
        cli::cli_abort("legacy session serialization produced no file",
            class = "saved_entity_write")
    }
    session_hash <- digest::digest(file = staged_session, algo = "sha256")
    if (serialize_only) {
        journal <- list(schema = "multischolar.workflow_export.v1",
            request_id = request_id, status = "outputs_pending",
            session_name = session_name, latest_name = latest_name, session_sha256 = session_hash,
            session_bytes = file.size(staged_session), staged_session = staged_session,
            staged_latest = staged_latest, latest_sha256 = NULL,
            additional = list(), serialization_count = 1L,
            scientific_checkpoint_count = 0L, promotion_authorized = FALSE)
        syncWorkflowExportPaths(c(staged_session, paths$request_dir), paths$root)
        writeWorkflowExportJournal(paths, journal)
        boundaryFn("after_serialized_checkpoint")
        return(journal)
    }
    if (!isTRUE(copyFn(staged_session, staged_latest, overwrite = TRUE))) {
        cli::cli_abort("latest legacy copy failed", class = "saved_entity_write")
    }
    latest_hash <- digest::digest(file = staged_latest, algo = "sha256")
    if (!identical(latest_hash, session_hash)) {
        cli::cli_abort("latest legacy copy differs", class = "saved_entity_corrupt")
    }
    additions <- list()
    if (length(additional_files)) {
        additions_dir <- file.path(paths$request_dir, "additional")
        if (!dir.exists(additions_dir) && !dir.create(additions_dir)) {
            cli::cli_abort("cannot create additional-output staging",
                class = "saved_entity_write")
        }
        for (index in seq_along(additional_files)) {
            spec <- additional_files[[index]]
            destination <- spec$destination
            if (!is.list(spec) || !is.character(spec$source) ||
                length(spec$source) != 1L || !file.exists(spec$source) ||
                !is.character(destination) || length(destination) != 1L ||
                grepl("(^/|\\\\|(^|/)\\.\\.(/|$))", destination)) {
                cli::cli_abort("invalid additional export file", class = "saved_entity_path")
            }
            staged <- file.path(additions_dir, sprintf("%04d", index))
            if (!isTRUE(copyFn(spec$source, staged, overwrite = TRUE))) {
                cli::cli_abort("additional export copy failed", class = "saved_entity_write")
            }
            source_hash <- digest::digest(file = spec$source, algo = "sha256")
            copy_hash <- digest::digest(file = staged, algo = "sha256")
            if (!identical(source_hash, copy_hash)) {
                cli::cli_abort("additional export copy differs", class = "saved_entity_corrupt")
            }
            additions[[names(additional_files)[[index]]]] <- list(staged = staged,
                destination = destination, source_sha256 = source_hash,
                copy_sha256 = copy_hash, bytes = file.size(staged))
        }
    }
    journal <- list(schema = "multischolar.workflow_export.v1",
        request_id = request_id, status = "outputs_pending",
        session_name = session_name, latest_name = latest_name, session_sha256 = session_hash,
        session_bytes = file.size(staged_session), staged_session = staged_session,
        staged_latest = staged_latest, latest_sha256 = latest_hash,
        additional = additions, serialization_count = 1L,
        scientific_checkpoint_count = 0L, promotion_authorized = FALSE)
    # Staged bytes are durable before the journal that names them is published.
    syncWorkflowExportPaths(c(staged_session, staged_latest,
        paths$request_dir, paths$staging_root, paths$root,
        unlist(lapply(additions, `[[`, "staged"), use.names = FALSE)), paths$root)
    writeWorkflowExportJournal(paths, journal)
}

#' Publish or recover one staged export, with latest and completion last.
#' @param paths Request paths.
#' @param boundaryFn Failure-injection boundary.
#' @param renameFn Injectable owned-file rename.
#' @return Complete publication receipt.
#' @noRd
publishWorkflowLegacyExport <- function(paths, boundaryFn = workflowExportBoundary,
    renameFn = file.rename) {
    journal_path <- file.path(paths$request_dir, "journal.json")
    if (!file.exists(journal_path)) {
        cli::cli_abort("export journal is missing", class = "saved_entity_missing")
    }
    journal <- jsonlite::read_json(journal_path, simplifyVector = FALSE)
    if (!identical(journal$schema, "multischolar.workflow_export.v1") ||
        !journal$status %in% c("outputs_pending", "complete")) {
        cli::cli_abort("export journal is invalid", class = "saved_entity_corrupt")
    }
    if (is.null(journal$latest_sha256)) {
        cli::cli_abort("latest export copy is pending", class = "saved_entity_outputs_pending")
    }
    session_destination <- file.path(paths$root, journal$session_name)
    if (!file.exists(session_destination)) {
        if (!file.exists(journal$staged_session) ||
            !isTRUE(renameFn(journal$staged_session, session_destination))) {
            cli::cli_abort("timestamped session publication failed",
                class = "saved_entity_write")
        }
    }
    if (!identical(digest::digest(file = session_destination, algo = "sha256"),
        journal$session_sha256)) {
        cli::cli_abort("timestamped session publication differs",
            class = "saved_entity_corrupt")
    }
    boundaryFn("after_timestamped_publication")
    for (name in names(journal$additional)) {
        spec <- journal$additional[[name]]
        destination <- file.path(paths$root, spec$destination)
        parent <- dirname(destination)
        if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE)) {
            cli::cli_abort("cannot create additional-output destination",
                class = "saved_entity_write")
        }
        if (!file.exists(destination)) {
            if (!file.exists(spec$staged) || !isTRUE(renameFn(spec$staged, destination))) {
                cli::cli_abort("additional-output publication failed",
                    class = "saved_entity_write")
            }
        }
        if (!identical(digest::digest(file = destination, algo = "sha256"),
            spec$copy_sha256)) {
            cli::cli_abort("published additional output differs",
                class = "saved_entity_corrupt")
        }
    }
    boundaryFn("before_latest_publication")
    # KIT-071: a journal written before the omics prefixes names no latest file; the proteomics name stands.
    latest_destination <- file.path(paths$root, journal$latest_name %||% "filtered_session_data_latest.rds")
    replacement <- file.path(paths$request_dir, "latest.replacement")
    if (file.exists(journal$staged_latest) &&
        !isTRUE(renameFn(journal$staged_latest, replacement))) {
        cli::cli_abort("latest session publication failed", class = "saved_entity_write")
    }
    # A retry after loss between the two renames finds only the replacement.
    if (file.exists(replacement) && !isTRUE(renameFn(replacement, latest_destination))) {
        cli::cli_abort("latest session publication failed", class = "saved_entity_write")
    }
    if (!file.exists(latest_destination) ||
        !identical(digest::digest(file = latest_destination, algo = "sha256"),
            journal$latest_sha256)) {
        cli::cli_abort("published latest session differs", class = "saved_entity_corrupt")
    }
    boundaryFn("before_completion_acknowledgement")
    journal$status <- "complete"
    journal$timestamped_path <- session_destination
    journal$latest_path <- latest_destination
    journal$completed_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    syncWorkflowExportPaths(c(session_destination, latest_destination), paths$root)
    writeWorkflowExportJournal(paths, journal)
    completion <- file.path(paths$root, paste0("export_complete_",
        journal$request_id, ".json"))
    temporary <- tempfile(".export-complete-", tmpdir = paths$root)
    tryCatch(jsonlite::write_json(journal, temporary, auto_unbox = TRUE, pretty = TRUE, null = "null"),
        error = function(error) {
            unlink(path.expand(temporary), expand = FALSE)
            stop(error)
        })
    syncWorkflowExportPaths(temporary, paths$root)
    if (!file.rename(temporary, completion)) {
        cli::cli_abort("export completion publication failed", class = "saved_entity_write")
    }
    syncWorkflowExportPaths(c(completion, paths$root), paths$root)
    journal
}

#' Serialize once or resume output-only publication for one request.
#' @param session_data Complete legacy session, required only before journal creation.
#' @param output_dir Existing output directory.
#' @param request_id Idempotent request token.
#' @param timestamp Fixed export timestamp.
#' @param additional_files Required owned copies.
#' @param serializeFn,copyFn,renameFn,boundaryFn Injectable test operations.
#' @param prefix The omic's file-name prefix (KIT-071).
#' @return Complete publication receipt.
#' @noRd
runWorkflowLegacyExport <- function(session_data = NULL, output_dir, request_id,
    timestamp, additional_files = list(), serializeFn = saveRDS,
    copyFn = file.copy, renameFn = file.rename,
    boundaryFn = workflowExportBoundary, prefix = "") {
    paths <- workflowExportPaths(output_dir, request_id)
    journal_path <- file.path(paths$request_dir, "journal.json")
    if (!file.exists(journal_path)) {
        if (is.null(session_data)) {
            cli::cli_abort("session data is required before staging",
                class = "saved_entity_missing")
        }
        stageWorkflowLegacyExport(session_data, paths, request_id, timestamp,
            additional_files, serializeFn, copyFn, boundaryFn, prefix = prefix)
    }
    journal <- jsonlite::read_json(journal_path)
    if (is.null(journal$latest_sha256)) completeWorkflowLegacyCopy(paths, copyFn, boundaryFn)
    publishWorkflowLegacyExport(paths, boundaryFn, renameFn)
}

#' Fully validate an externally restored legacy session file.
#' @param path Existing session RDS.
#' @param expected_state_names Ordered expected states.
#' @return Decoded externally validated session.
#' @noRd
validateExternalWorkflowLegacySession <- function(path, expected_state_names) {
    if (!file.exists(path) || is.na(file.size(path)) || file.size(path) <= 0) {
        cli::cli_abort("external legacy session is missing", class = "saved_entity_missing")
    }
    session <- tryCatch(readRDS(path), error = function(error) {
        cli::cli_abort("external legacy session cannot be decoded",
            class = "saved_entity_corrupt", parent = error)
    })
    history <- if (is.list(session))
        unlist(session$r6_state_history, use.names = FALSE) else NULL
    if (!is.list(session) || !is.list(session$r6_complete_states) ||
        !identical(names(session$r6_complete_states), expected_state_names) ||
        !is.character(history) || !length(history) || anyNA(history) ||
        !all(history %in% expected_state_names)) {
        cli::cli_abort("external legacy session structure is invalid",
            class = "saved_entity_corrupt")
    }
    for (state in session$r6_complete_states) {
        if (!is.list(state) || isSavedWorkflowReference(state$data)) {
            cli::cli_abort("external legacy session is not self-contained",
                class = "saved_entity_corrupt")
        }
        if (isS4(state$data)) methods::validObject(state$data)
    }
    for (field in c("current_s4_object", "correlation_filtered_s4")) {
        if (isSavedWorkflowReference(session[[field]])) {
            cli::cli_abort("external legacy session contains a live reference",
                class = "saved_entity_corrupt")
        }
        if (isS4(session[[field]])) methods::validObject(session[[field]])
    }
    session
}

#' Resolve a committed Q-value result whose required figures are still pending.
#' @param manager Current component-state owner.
#' @param record Its already-read bounded checkpoint metadata.
#' @param hydrate FALSE checks pending status without decoding the display product.
#' @return Saved output inputs or NULL; never evaluates the scientific producer.
#' @noRd
resumeDIAQvalueOutput <- function(manager, record, hydrate = TRUE) {
    if (!manager$current_state %in% c("qvalue_filtered", "protein_peptide_filtered", "precursor_rollup",
        "intensity_filtered", "sample_filtered", "replicate_filtered", "imputed", "protein_s4_created",
        "protein_accession_cleaned", "protein_intensity_filtered", "duplicates_removed",
        "protein_replicate_filtered")) return(NULL)
    selected_reference <- getDIAStateReference(manager)
    if (isTRUE(manager$.context$snapshot$completed_outputs[[selected_reference$entity_id]]$qc)) return(NULL)
    product <- if (manager$current_state == "qvalue_filtered") record$data$products$qvalue_progress else
        record$data$products$qc_progress
    reference <- getDIAStateReference(manager)
    product <- manager$.context$snapshot$output_products[[reference$entity_id]] %||% product
    root <- manager$.context$experiment_paths$time_dir
    if (is.null(product) || is.null(root)) return(NULL)
    path <- file.path(root, ".workflow-export",
        workflowStagedRequest(root, "qvalue", reference$entity_id)$request_id, "journal.json")
    if (file.exists(path)) {
        if (file.size(path) > 65536) cli::cli_abort("oversized Q-value journal", class = "saved_entity_corrupt")
        journal <- jsonlite::read_json(path)
        if (!identical(journal$schema, "multischolar.dia_qc_publication.v1") ||
            !identical(journal$state_id, reference$entity_id) ||
            !identical(journal$incarnation, manager$.context$store$identity$incarnation)) {
            cli::cli_abort("Q-value publication identity differs", class = "saved_entity_scope")
        }
        if (identical(journal$status, "complete")) return(NULL)
    }
    if (!hydrate) return(TRUE)
    value <- hydrateSavedWorkflowEntity(manager$.context$store, product)
    checkSavedWorkflowConsumerPayload("scientific_product", value)
    c(list(stateReference = reference), value$value[setdiff(names(value$value), "stateReference")])
}

#' Publish required Q-value figures through the existing durable journal paths.
#' @param manager Current state owner.
#' @param result Accepted references and bounded display inputs.
#' @param arguments Existing filtering-plot arguments with concrete project paths.
#' @param render_fn Existing plot producer; numerical QC is already committed.
#' @return Bounded plot grid after publication acknowledgement.
#' @noRd
publishDIAQvalueOutput <- function(manager, result, arguments, render_fn) {
    clearWorkflowPathFailure()
    reference <- result$stateReference
    context <- manager$.context
    check_owner <- function() {
        checkWorkflowEntityStore(context$store)
        if (!identical(getDIAStateReference(manager), reference)) {
            cli::cli_abort("Q-value publication was superseded", class = "saved_entity_scope")
        }
    }
    check_owner()
    owner <- arguments$progress_owner
    if (is.null(owner)) owner <- arguments$progress_owner <- workflowFilteringProgressOwner()
    key <- paste(arguments$omic_type, arguments$experiment_label, sep = "_")
    directories <- arguments$project_dirs[[key]]
    root <- directories$time_dir
    staging <- workflowStagedRequest(root, "qvalue", reference$entity_id)
    paths <- workflowExportPaths(root, staging$request_id)
    journal_path <- file.path(paths$request_dir, "journal.json")
    journal <- if (file.exists(journal_path)) {
        if (file.size(journal_path) > 65536) cli::cli_abort("oversized Q-value journal", class = "saved_entity_corrupt")
        jsonlite::read_json(journal_path)
    } else {
        journal <- list(schema = "multischolar.dia_qc_publication.v1", status = "outputs_pending",
            request_id = basename(paths$request_dir), state_id = reference$entity_id,
            incarnation = context$store$identity$incarnation, files = NULL,
            scientific_checkpoint_count = 0L)
        writeWorkflowExportJournal(paths, journal)
        journal
    }
    if (!identical(journal$schema, "multischolar.dia_qc_publication.v1") ||
        !identical(journal$state_id, reference$entity_id) ||
        !identical(journal$incarnation, context$store$identity$incarnation)) {
        cli::cli_abort("Q-value publication identity differs", class = "saved_entity_scope")
    }
    was_complete <- identical(journal$status, "complete")
    staged <- file.path(paths$request_dir, staging$staged)
    grid_path <- file.path(paths$request_dir, "display.rds")
    expected <- as.vector(outer(paste0(arguments$step_name, "_", c("proteins_total",
        "proteins_per_run", "peptides_total", "peptides_per_protein", "peptides_per_run",
        "combined_plots")), c("png", "pdf"), paste, sep = "."))
    if (is.null(journal$files)) {
        if (!dir.exists(staged)) dir.create(staged)
        # KIT-052: the figures are rendered in a short scratch folder and copied into the staged one: the
        # staged path is longer than the project's, and the PNG device on Windows fails with
        # a warning only on a path longer than 259 characters.
        scratch <- tempfile("qvalue-")
        dir.create(scratch)
        on.exit(unlink(path.expand(as.character(scratch)), recursive = TRUE, expand = FALSE), add = TRUE)
        arguments$project_dirs[[key]]$time_dir <- scratch
        # The renderer accumulates its filtering_progress on the owner the caller named (the
        # proteomics bus, or the session default); a failed render restores what the owner held.
        previous <- shiny::isolate(owner$filtering_progress)
        succeeded <- FALSE
        on.exit(if (!succeeded) writeWorkflowFilteringProgress(owner, previous), add = TRUE)
        prior <- if (is.null(result$priorProgress)) methods::new("FilteringProgress") else
            do.call(methods::new, c(list(Class = "FilteringProgress"), result$priorProgress))
        writeWorkflowFilteringProgress(owner, prior)
        workflowExportBoundary("before_qvalue_figures")
        grid <- do.call(render_fn, arguments)
        files <- file.path(staged, expected)
        if (is.null(grid)) {
            cli::cli_abort("required Q-value figures are incomplete", class = "saved_entity_outputs_pending")
        }
        checkWorkflowFigureFiles(file.path(scratch, expected), "required Q-value figures are incomplete",
            class = "saved_entity_outputs_pending")
        copied <- file.copy(file.path(scratch, expected), files, overwrite = TRUE)
        checkWorkflowFigureFiles(files, "required Q-value figures are incomplete",
            class = "saved_entity_outputs_pending", copied = copied)
        saveRDS(list(grid = grid, progress = shiny::isolate(owner$filtering_progress)), grid_path)
        journal$files <- stats::setNames(lapply(files, \(path) list(
            sha256 = digest::digest(file = path, algo = "sha256"), bytes = file.size(path))), expected)
        journal$display_sha256 <- digest::digest(file = grid_path, algo = "sha256")
        syncWorkflowExportPaths(c(files, grid_path, staged), paths$root)
        writeWorkflowExportJournal(paths, journal)
        succeeded <- TRUE
    }
    if (!identical(sort(names(journal$files)), sort(expected)) ||
        any(grepl("[/\\\\]", names(journal$files)))) {
        cli::cli_abort("Q-value publication inventory differs", class = "saved_entity_corrupt")
    }
    previous_dir <- file.path(paths$request_dir, "previous")
    if (!dir.exists(previous_dir)) dir.create(previous_dir)
    for (name in names(journal$files)) {
        check_owner()
        source <- file.path(staged, name)
        destination <- file.path(paths$root, name)
        spec <- journal$files[[name]]
        valid <- file.exists(destination) && identical(digest::digest(file = destination, algo = "sha256"), spec$sha256)
        if (!valid) {
            if (!file.exists(source) || !identical(digest::digest(file = source, algo = "sha256"), spec$sha256)) {
                cli::cli_abort("staged Q-value figure differs", class = "saved_entity_corrupt")
            }
            backup <- file.path(previous_dir, name)
            if (file.exists(destination) && !file.exists(backup)) {
                # A copy too long for Windows is recorded as the cause, as for the action outputs.
                copied <- file.copy(destination, backup)
                checkWorkflowFigureFiles(backup, "cannot retain prior Q-value figure", class = "saved_entity_write",
                    copied = copied)
                syncWorkflowExportPaths(c(backup, previous_dir), paths$root)
            }
            if (!file.rename(source, destination)) cli::cli_abort("cannot publish Q-value figure", class = "saved_entity_write")
            syncWorkflowExportPaths(c(destination, paths$root), paths$root)
        }
        workflowExportBoundary("after_qvalue_figure_publication")
    }
    check_owner()
    workflowExportBoundary("before_qvalue_acknowledgement")
    if (!file.exists(grid_path) || !identical(digest::digest(file = grid_path, algo = "sha256"), journal$display_sha256)) {
        cli::cli_abort("saved Q-value display differs", class = "saved_entity_corrupt")
    }
    display <- readRDS(grid_path)
    writeWorkflowFilteringProgress(owner, display$progress)
    journal$status <- "complete"
    writeWorkflowExportJournal(paths, journal)
    acknowledgeDIAOutputs(manager, reference, "qc")
    if (!was_complete) requestDIAReclamation(manager, reference, journal$request_id, "qc")
    display$grid
}

#' Whether the correlation filter's state of the active history was made by Skip.
#' @param manager The session owner.
#' @param state The correlation filter's state name.
#' @return TRUE or FALSE.
#' @noRd
workflowCorrelationWasSkipped <- function(manager, state) {
    if (!usesDIAReferenceStates(manager)) return(FALSE)
    withDIAStateScope(manager, function() state %in% diaStateHistory(manager) &&
        isTRUE(readComponentMetadata(manager, getDIAStateReference(manager, state))$config$skipped))
}

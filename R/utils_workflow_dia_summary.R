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

# KIT-108 W4 (D3): proteomics' route pieces for the shared Summary & Export tab (mod_omic_summary.R, the core in
# utils_workflow_summary.R), named by `omicGuiConfig("proteomics")$summary`. The copy's gate, the integration file's
# name and its in-process writer are today's (mod_prot_summary_publication_helpers.R:104;
# mod_prot_summary_session_helpers.R:82-98 at 1cb2a79b), and the session-state payload's adapter calls today's
# `prepareProtSummarySessionStateExport` with the core's arguments. Below them, the seven functions D3's map moves here
# unchanged by name and body (mod_prot_summary_report_helpers.R:1-248, mod_prot_summary_session_helpers.R:144-215; the
# files are deleted by W4): the final state, the four-template status, the route's template resolver family and the
# session-state payload. F104-01 (D5): the native export's metadata (`collectDIANativeSessionMetadata`) and the
# summary's archive refresh (`refreshDIANativeSummaryArchive`) name the template `resolveProtSummaryReportTemplate`
# resolves, as the report step does. KIT-061: the integration file is the integration input's folder
# (utils_workflow_integration_input.R), written from the route's final matrix; the native archive and the S4 RDS are no
# longer written to the integration folder (KIT-060 D2).

#' The copy's gate: the session's owner has no export pending (today's `assertDIAExportReady(getDIAActiveManager())`).
#' @noRd
protSummaryCopyGate <- function() {
  manager <- getDIAActiveManager()
  tryCatch(assertDIAExportReady(manager), saved_entity_outputs_pending = function(e) {
    # An export the user started did not finish: said in the page's words (the other pending outputs keep theirs).
    if (!inherits(manager, "DIAStateAdapter") || is.null(manager$.context$export_pending)) stop(e)
    rlang::abort(paste("the last session export did not finish, so nothing was copied. Press 'Export Filtered Data",
      "Session' on the Normalisation tab, then 'Copy to Publication Directory' again."),
      class = "saved_entity_outputs_pending")
  })
}

#' The integration input's manifest (KIT-061, D1 and D2): `<omic>/integration_input.json` under the project's
#' integration folder, a fixed name with no label.
#' @noRd
protSummaryIntegrationFilename <- function(workflowData, omicType, label) {
  file.path(omicType, INTEGRATION_INPUT_MANIFEST)
}

#' The integration input, written in process (KIT-061): the contract's folder (`writeIntegrationInput`) from the
#' route's final matrix (`protIntegrationInputSource`). On a native session the summary's archive in the source
#' directory is still refreshed (the session export, which the publication copy carries), but no longer copied to the
#' integration folder (D2); no S4 object is written.
#' @param path The manifest's path (`protSummaryIntegrationFilename`'s); its folder is the omic's input.
#' @param object,saveRDSFn Unused: the route writer's arguments in the core's call.
#' @param sourceDir The project's source directory (the native archive's and the UniProt annotation's).
#' @return The notice the save shows, or FALSE when the owner holds no final matrix (K061-3: an earlier save's input
#'   is then removed). KIT-216 (SD-2, SD-4; VAL-179): when the session file was not refreshed (no normalisation export
#'   in this application session, or the last one does not hold the current table) the notice carries the reason as
#'   its attribute `notice_after`, shown after the success notice; the integration input is written all the same.
#' @noRd
protSummaryIntegrationWrite <- function(workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS) {
  manager <- workflowData$state_manager
  written <- FALSE
  skipped <- NULL
  if (inherits(manager, "DIAStateAdapter")) {
    if (isDIANativeSession(manager)) skipped <- protSummaryRefreshArchive(workflowData, sourceDir)
    annotation <- workflowData$uniprot_dat_cln
    annotationFile <- if (!is.null(sourceDir)) file.path(sourceDir, "uniprot_dat_cln.RDS") else ""
    if (is.null(annotation) && file.exists(annotationFile)) annotation <- readRDS(annotationFile)
    written <- withDIAStateScope(manager, function() {
      source <- protIntegrationInputSource(manager)
      if (is.null(source)) return(FALSE)
      stored <- if (referenceMappingEnabled()) readReferenceMapping(manager)
      writeIntegrationInput(dirname(path), source$manifest, source$samples,
        matrices = list(proteomics = source$matrix),
        features = list(proteomics = protIntegrationInputFeatures(source$matrix$feature_id, annotation,
          mapping = stored$mapping, upid = referenceMappingUpid(stored$record),
          settings = referenceMappingSettings(stored$record))),
        corrected = if (!is.null(source$corrected)) list(proteomics = source$corrected) else list(),
        differential = protIntegrationInputDifferential(manager, source))
      TRUE
    })
  }
  if (isTRUE(written)) return(structure("Saved Integration input", notice_after = skipped))
  removeIntegrationInput(dirname(path))
  FALSE
}

#' The proteomics differential analysis as an item of the integration input (KIT-436): the store's DA when it was run on
#' the current table (`workflowDaResultStatus`), per comparison the protein group's log2 fold change, raw p-value and
#' Benjamini-Hochberg adjusted p-value (`fdr_value_bh_adjustment`, in every route's table) from its saved table. Tau
#' (`treat_lfc`) is the requested cutoff only where the model records TREAT as applied (the classic limma path), else 0;
#' the requested cutoff is kept as `treat_lfc_requested`. Inside the owner's state scope.
#' @param manager The session's owner.
#' @param source `protIntegrationInputSource()`'s value.
#' @return `list(block, tables)` for `writeIntegrationInput(differential =)`.
#' @noRd
protIntegrationInputDifferential <- function(manager, source) {
  integrationInputDifferentialFor(manager, "proteomics", function() {
    context <- manager$.context
    reference <- context$snapshot$da_results
    da <- resolveWorkflowStateValue(context, reference)
    if (!isDIAResultManifest(da)) stop("the stored differential analysis is not a proteomics result", call. = FALSE)
    contrasts <- as.data.frame(da$contrasts, stringsAsFactors = FALSE)
    id_column <- da$protein_id_column
    comparisons <- lapply(seq_len(nrow(contrasts)), function(i) {
      key <- as.character(contrasts$contrasts[[i]])
      name <- as.character(contrasts$friendly_names[[i]] %||% key)
      expression <- sub("^[^=]*=", "", key)
      # VAL-1206 APP-09: the id is `name=expression`, the form every omic's manifest uses.
      list(id = integrationInputComparisonId(name, expression), name = name, expression = expression,
        table = protIntegrationInputDaTable(manager, da$results[[key]], id_column))
    })
    parameters <- da$parameters
    applied <- isTRUE(da$model$treat_applied)
    requested <- as.numeric(parameters$lfc %||% 0)
    list(ids = source$matrix$feature_id, comparisons = comparisons,
      source = list(entity_id = reference$entity_id, sha256 = reference$payload$sha256, schema = da$schema,
        state_entity_id = da$source$entity_id),
      model = list(model = da$model$model %||% NA_character_, formula = parameters$formula %||% NA_character_,
        treat_lfc = if (applied && is.finite(requested)) requested else 0,
        treat_lfc_requested = if (is.finite(requested)) requested else 0,
        threshold = as.numeric(parameters$qvalue %||% NA_real_),
        significance_method = daResultsSignificanceMethod(da), adjustment = "BH"),
      samples = source$samples, group_column = source$manifest$group_column,
      biological_column = source$manifest$biological_sample_column)
  })
}

#' One proteomics comparison's saved table as the item's columns (KIT-436): the protein group, `log2FC`, `raw_pvalue` and
#' `fdr_value_bh_adjustment`; a result without the Benjamini-Hochberg column cannot be written.
#' @param manager The session's owner. @param result The comparison's `dia.contrast_reference.v1`. @param id_column The
#'   protein id column.
#' @return `data.frame(feature_id, log2fc, p_value, p_adjusted_bh)`.
#' @noRd
protIntegrationInputDaTable <- function(manager, result, id_column) {
  reference <- result$tables$da_proteins_long
  columns <- c(id_column, "log2FC", "raw_pvalue", "fdr_value_bh_adjustment")
  if (is.null(reference) || !all(columns %in% result$columns)) {
    stop("a comparison's saved table lacks its Benjamini-Hochberg adjusted p-values", call. = FALSE)
  }
  table <- materializeDIATable(manager$.context, reference, columns)
  data.frame(feature_id = as.character(table[[id_column]]), log2fc = as.numeric(table$log2FC),
    p_value = as.numeric(table$raw_pvalue), p_adjusted_bh = as.numeric(table$fdr_value_bh_adjustment),
    stringsAsFactors = FALSE)
}

#' KIT-216 (D1 (b), (d); SD-2, SD-4; VAL-179): the Summary's refresh of the session file, only from a normalisation
#' export of this application session (its metadata carries `output_policy = "native_first_v1"`; a peptide checkpoint's
#' does not). With none, or when KIT-206's guard finds that the export does not hold the current table (the Summary's
#' guard has already accepted the head as a normalisation state), nothing is refreshed and the reason is returned.
#' @return NULL after a refresh; otherwise the text the Save shows (T2, T2b).
#' @noRd
protSummaryRefreshArchive <- function(workflowData, sourceDir, force = FALSE) {
  context <- workflowData$state_manager$.context
  owned <- context$owned_export
  texts <- protSessionAfterEnrichmentTexts()
  if (isDIASessionOwnerPending(workflowData$state_manager)) return(texts$export_design)
  policy <- if (!is.null(owned$metadata_reference)) tryCatch(resolveDIAStateValue(context, owned$metadata_reference)$output_policy,
    error = function(e) NULL)
  if (!identical(policy, "native_first_v1")) return(texts$export_missing)
  tryCatch({
    refreshDIANativeSummaryArchive(workflowData, sourceDir, force = force)
    NULL
  }, prot_norm_correlation_input_stale = function(e) texts$export_stale)
}

#' Before the publication copy: the session file is made, or brought up to date, when the project has none for the
#' current table, so that the copy does not depend on the optional export button. The Summary's refresh is tried first
#' (an earlier export of this application session), then the normalisation tab's own export
#' (`export_session_for_copy`). A record that cannot be read is left as it is, so that the copy reports it. A failure is
#' logged and the pending export the attempt made is dropped, so that it blocks neither the copy nor the analysis; the
#' copy then names the session file as not copied.
#' @param workflowData The workflow bus.
#' @param sourceDir The project's source directory.
#' @param renew TRUE makes a current session file again, once: after older result files were moved out of the project,
#'   so that the file no longer holds them.
#' @return Invisibly, one sentence for the user where the file is still out of date after the attempts, or with `renew`
#'   where the earlier file is still the one in the project; else NULL.
#' @noRd
protSummaryEnsureSessionFile <- function(workflowData, sourceDir, renew = FALSE) {
  manager <- workflowData$state_manager
  # A project started with "Import Existing Design" has a pending owner, for which no session file can be made: an
  # export is not attempted, as a failed one would block the differential analysis.
  if (!isDIANativeSession(manager) || isDIASessionOwnerPending(manager) || is.null(sourceDir)) return(invisible(NULL))
  wanted <- function() {
    state <- diaNativeSessionFileState(manager, sourceDir)
    state %in% c("missing", "older") || identical(state, "current") && diaSessionComparisonsMoved(workflowData)
  }
  requests <- function() list.dirs(file.path(sourceDir, ".workflow-export"), recursive = FALSE)
  published <- function() list.files(sourceDir, pattern = "[.]msdia[.]tar$|^native_export_complete_.*[.]json$")
  attempt <- function(make) {
    context <- manager$.context
    pending <- context$export_pending
    before <- requests()
    earlier <- published()
    tryCatch(make(), error = function(e) {
      context$export_pending <- pending
      unlink(path.expand(as.character(setdiff(requests(), before))), recursive = TRUE, expand = FALSE)
      # An archive published before the failure that the latest pointer does not name would only be left behind.
      new <- setdiff(published(), earlier)
      latest <- tryCatch(jsonlite::read_json(file.path(sourceDir, "filtered_session_latest.json"))$archive,
        error = function(e) "", warning = function(w) "")
      if (length(new) && !any(new %in% latest)) unlink(path.expand(as.character(file.path(sourceDir, new))), expand = FALSE)
      logger::log_warn(logger::skip_formatter(paste("Session file not made:", cli::ansi_strip(conditionMessage(e)))))
    })
  }
  export <- workflowData$export_session_for_copy
  if (renew && identical(diaNativeSessionFileState(manager, sourceDir), "current")) {
    renewed <- FALSE
    attempt(function() renewed <<- is.null(protSummaryRefreshArchive(workflowData, sourceDir, force = TRUE)))
    if (!renewed && is.function(export)) attempt(function() {
      export()
      renewed <<- TRUE
    })
    if (renewed) return(invisible(NULL))
  } else {
    if (wanted()) attempt(function() protSummaryRefreshArchive(workflowData, sourceDir))
    if (wanted() && is.function(export)) attempt(export)
    # a file that does not exist is named by the copy itself
    if (!wanted() || identical(diaNativeSessionFileState(manager, sourceDir), "missing")) return(invisible(NULL))
  }
  # DRAFT wording for the owner.
  invisible(if (renew) paste("The session file could not be made again and may still hold the moved files. Press",
    "'Export Filtered Data Session' on the Normalisation tab.") else
    paste("The session file could not be brought up to date: before closing, export the session again",
      "on the Normalisation tab."))
}

#' The head's lineage (K061-1): the current state, then each record's `previous_state`, until a state without a
#' reference, a repeated name (a state committed again on itself is stepped past, U-1), a state stored as a whole
#' legacy object (its record NULL) or one of `until`.
#' @param manager The session's owner, inside its state scope.
#' @param until The state names that end the walk (included).
#' @return Named list of the states' records, head first.
#' @noRd
protIntegrationInputLineage <- function(manager, until) {
  lineage <- list()
  state <- manager$current_state
  while (is.character(state) && length(state) == 1L && !is.na(state) && !state %in% names(lineage)) {
    reference <- getDIAStateReference(manager, state)
    if (is.null(reference)) break
    # Every declared class, as the analysis record reads the lineage (KIT-101 F-15): a result-class head (the
    # proteomics `enrichment_completed`) is walked through.
    record <- tryCatch(readComponentMetadata(manager, reference), saved_entity_unsupported = function(error) NULL)
    lineage[state] <- list(record)
    if (is.null(record) || state %in% until) break
    next_state <- record$previous_state
    # A Reset (lipidomics, metabolomics, transcriptomics) is not a step: the walk goes on from the table it brought back.
    if (isTRUE(grepl("_reset$", next_state))) next_state <- workflowResetSource(manager, next_state) %||% next_state
    omics <- toupper(vapply(omicsDeclarationBindings(), function(binding) binding$omic_type, character(1)))
    # The head can be the Reset itself (after "Undo last step"): the steps it undid did not make its table.
    if (grepl("_reset$", state) && isTRUE(manager$.context$snapshot$workflow_type %in% omics)) {
      state <- workflowResetSource(manager, state)
      next
    }
    if (identical(record$previous_state, state) && isTRUE(manager$.context$snapshot$workflow_type %in% omics)) {
      state <- workflowParentState(manager, state, record)
      next
    }
    # U-1: a state the differential analysis (or the formula box) committed again on itself names itself as its
    # previous state, and its own earlier record is gone. The state before it in the active history, which holds the
    # steps that produced the current table in order (`workflowHistoryAfterCommit`), is the one it was committed on.
    if (identical(next_state, state)) {
      history <- diaStateHistory(manager)
      position <- match(state, history)
      # A history that holds both classic normalisation modes (written before KIT-279) cannot say which run produced
      # the table: the walk stops there, as before.
      ambiguous <- all(c("normalized", "ruv_corrected") %in% history)
      next_state <- if (!ambiguous && !is.na(position) && position > 1L) history[[position - 1L]] else NULL
    }
    state <- next_state
  }
  lineage
}

#' The proteomics integration input's matrix and manifest fields (KIT-061; KIT-060 audit 4.3, D14): the route's final
#' state nearest the head in the head's own lineage (K061-1: the current state when it is one; `normalized` or
#' `ruv_corrected`, then `correlation_filtered` on DIA, LFQ and TMT; `correlation_filtered`, then `ruv_covariates` or
#' `ruv_corrected` on DIA_LIMPA), never a name kept in the history from an earlier run. Its matrix is the state's
#' protein table, except on `ruv_covariates`, whose table is uncorrected: there the RUV-adjusted product. The role is
#' `corrected` when the lineage's normalisation or RUV state is an RUV state with RUV applied, else `normalised`; on
#' DIA_LIMPA a `correlation_filtered` final is always `normalised` (its input is the pre-RUV matrix). KIT-153 (INT-23):
#' where RUV was applied, that matrix is the `corrected` one, and `matrix` is the normalised matrix the RUV step read
#' (`protIntegrationInputRuvInput`) on its proteins and samples; the manifest's role is always `normalised`.
#' @param manager The session's owner, inside its state scope.
#' @return `list(manifest, samples, matrix, corrected)` (each matrix's first column `feature_id`, its samples in the
#'   design's order; `corrected` NULL without RUV), or NULL when the lineage has no final state or it is stored as a
#'   whole legacy object.
#' @noRd
protIntegrationInputSource <- function(manager) {
  ruvStates <- c("ruv_corrected", "ruv_covariates")
  # The walk ends at the first normalisation or RUV state: it decides the role.
  lineage <- protIntegrationInputLineage(manager, until = c("normalized", ruvStates))
  final <- utils::head(intersect(names(lineage), c("normalized", "ruv_corrected", "correlation_filtered", "ruv_covariates")), 1L)
  if (!length(final)) return(NULL)
  reference <- getDIAStateReference(manager, final)
  # A state stored as a whole legacy object has no component record; it is not hydrated here (as the analysis
  # record leaves it), so no input is written for it.
  record <- lineage[[final]]$data
  if (is.null(record)) return(NULL)
  workflow <- manager$workflow_type %||% manager$.context$snapshot$workflow_type %||% NA_character_
  decider <- utils::tail(names(lineage), 1L)
  ruvState <- if (decider %in% ruvStates && !identical(lineage[[decider]]$config$ruv_applied, FALSE)) decider else character()
  # A record's previous state is the head at its commit, not its input, and no checkpoint records its source. On
  # DIA_LIMPA the correlation filter always reads the pre-RUV input (`diaCorrelationSource`), and the route corrects
  # only in ruv_covariates' adjusted product or ruv_corrected, so its correlation_filtered table is normalised. The
  # classic routes' correlation reads the RUV output, so there it stays corrected after RUV.
  if (identical(workflow, "DIA_LIMPA") && identical(final, "correlation_filtered")) ruvState <- character()
  slots <- record$slots
  matrixSource <- reference
  product <- NULL
  # KIT-129 (audit F2): a `ruv_covariates` state committed without RUV has no adjusted product; its own table is
  # the matrix.
  if (identical(final, "ruv_covariates") && length(ruvState)) {
    science <- hydrateSavedWorkflowEntity(manager$.context$store, record$products$ruv_covariates_science)$value
    matrixSource <- science$adjusted
    product <- list(type = "ruv-adjusted-science", entity_id = matrixSource$entity_id,
      sha256 = matrixSource$payload$sha256)
  }
  table <- readDIAStateMetadata(manager, matrixSource)$data$components$protein_quant_table
  # The class's validity needs the design beside the table.
  matrix <- readDIAExecutionComponents(manager, matrixSource,
    fields = c("protein_quant_table", "design_matrix"))@protein_quant_table
  design <- readDIAExecutionComponents(manager, reference, fields = "design_matrix")@design_matrix
  all_runs <- setdiff(names(matrix), slots$protein_id_column)
  samples <- omicsOrdinarySamples(all_runs, design, slots$sample_id)
  whole_design <- design
  design <- design[match(samples, as.character(design[[slots$sample_id]])), , drop = FALSE]
  rownames(design) <- NULL
  matrix <- data.frame(feature_id = as.character(matrix[[slots$protein_id_column]]), matrix[samples],
    check.names = FALSE, stringsAsFactors = FALSE)
  # KIT-153 (INT-23): after RUV the matrix above is the corrected one; the matrix written as the data set's own is the
  # normalised matrix the RUV step read (`protIntegrationInputRuvInput`), on the corrected matrix's proteins and samples.
  corrected <- NULL
  normalised <- list(name = final, entity_id = reference$entity_id, sha256 = reference$payload$sha256)
  if (length(ruvState)) {
    input <- protIntegrationInputRuvInput(manager, lineage[[ruvState]])
    uncorrected <- readDIAExecutionComponents(manager, input$reference,
      fields = c("protein_quant_table", "design_matrix"))@protein_quant_table
    uncorrected <- data.frame(feature_id = as.character(uncorrected[[slots$protein_id_column]]),
      uncorrected[setdiff(names(uncorrected), slots$protein_id_column)], check.names = FALSE, stringsAsFactors = FALSE)
    corrected <- matrix
    matrix <- integrationInputUncorrectedOn(uncorrected, corrected, "proteomics")
    uncorrected <- NULL
    normalised <- list(name = input$name, entity_id = input$reference$entity_id, sha256 = input$reference$payload$sha256)
  }
  manifest <- list(omic_type = "proteomics", workflow = workflow,
    matrix_role = "normalised", scale = "log2",
    normalisation = list(method = protIntegrationInputNormMethod(manager), source = normalised),
    correction = if (length(ruvState)) protIntegrationInputCorrection(manager, ruvState, design) else NULL,
    source_state = list(name = final, entity_id = reference$entity_id, sha256 = reference$payload$sha256,
      protein_id_column = slots$protein_id_column,
      matrix = list(entity_id = table$entity_id, sha256 = table$payload$sha256), product = product),
    sample_id_column = slots$sample_id, group_column = slots$group_id,
    technical_replicate_column = slots$technical_replicate_id %||% NA_character_,
    # KIT-062: the biological sample's column, by the rule the other omics' writers use (INT-2).
    biological_sample_column = integrationInputBiologicalSampleColumn(design,
      slots$technical_replicate_id %||% NA_character_, slots$sample_id))
  manifest$left_out_samples <- omicsLeftOutSamples(all_runs, whole_design, slots$sample_id, manifest$biological_sample_column)
  list(manifest = manifest, samples = design, matrix = matrix, corrected = corrected)
}

#' The normalised matrix a proteomics RUV step read (KIT-153, INT-23), from the RUV state's own product: the classic
#' route's normalisation and RUV-III-C (`normalization_science`, its `normalized` checkpoint: the between-sample
#' normalisation the RUV kernel corrected), or DIA_LIMPA's RUV-III fit (`ruv_covariates_science`, its `covariates`
#' checkpoint: the step's input table, with W1..Wk in the design only). Refused in words when the product does not
#' record it.
#' @param manager The session's owner, inside its state scope.
#' @param record The RUV state's record (the lineage's).
#' @return `list(name, reference)`.
#' @noRd
protIntegrationInputRuvInput <- function(manager, record) {
  products <- record$data$products
  covariates <- !is.null(products$ruv_covariates_science)
  product <- if (covariates) products$ruv_covariates_science else products$normalization_science
  # As `protIntegrationInputCorrection` reads it: a product hydrates as an entity whose `value` is the kernel's result; a
  # plain saved value is the list itself.
  hydrated <- if (!is.null(product)) hydrateSavedWorkflowEntity(manager$.context$store, product)
  value <- if (is.list(hydrated$value)) hydrated$value else hydrated
  input <- if (is.list(value)) (if (covariates) value$covariates else value$normalized)
  if (!isSavedWorkflowReference(input)) {
    abortIntegrationInput(paste("the normalised matrix that entered RUV is not recorded with the RUV step; run the",
      "normalisation again, then save"))
  }
  list(name = if (covariates) "ruv_step_input" else "normalized", reference = input)
}

#' The between-sample normalisation of a proteomics input (KIT-153): the `norm_method` of the state nearest the head
#' in its lineage that records one; else the one method the normalisation steps' provenance agrees on; else NA.
#' @param manager The session's owner, inside its state scope.
#' @noRd
protIntegrationInputNormMethod <- function(manager) {
  for (record in protIntegrationInputLineage(manager, until = character())) {
    method <- record$config$norm_method
    if (is.character(method) && length(method) == 1L && !is.na(method)) return(method)
  }
  # VAL-1206 APP-09 (IR-02): a step after normalisation run on the final table (the differential analysis) re-commits onto the
  # head, whose previous state is then itself, so the walk stops before the normalisation step's own record. The method that step
  # recorded in its provenance is read instead, and only when every candidate state that has one agrees.
  methods <- character()
  for (state in c("protein_normalised", "normalized", "ruv_corrected")) {
    method <- manager$.context$snapshot$step_provenance[[state]]$values$norm_method
    if (is.character(method) && length(method) == 1L && !is.na(method)) methods <- c(methods, method)
  }
  if (length(methods) && length(unique(methods)) == 1L) return(methods[[1L]])
  NA_character_
}

#' The RUV design that produced a corrected proteomics matrix: the classic route's RUV-III-C (KIT-060 audit row C1:
#' the normalisation's commit and product), or DIA_LIMPA's RUV-III fit (row C2: the covariates step's commit, in either
#' mode).
#' @param state The RUV state's name.
#' @param design The samples' design (for the grouping variable's levels).
#' @return A list for the manifest's `correction`.
#' @noRd
protIntegrationInputCorrection <- function(manager, state, design) {
  record <- readDIAStateMetadata(manager, getDIAStateReference(manager, state))
  config <- record$config
  products <- record$data$products
  science <- function(product) {
    # As the record reads it: a product hydrates as an entity whose `value` is the kernel's result; a plain saved value
    # is the list itself.
    hydrated <- hydrateSavedWorkflowEntity(manager$.context$store, product)
    if (is.list(hydrated$value)) hydrated$value else hydrated
  }
  correction <- if (!is.null(products$ruv_covariates_science)) {
    list(id = "C2", method = "RUVIII", ruv_mode = config$ruv_mode, k = config$ruv_k,
      percentage_as_neg_ctrl = config$percentage_as_neg_ctrl, control_count = config$control_count,
      replicate_structure = config$replicate_structure, grouping_variable = config$ruv_grouping_variable)
  } else {
    value <- if (!is.null(products$normalization_science)) science(products$normalization_science) else list()
    list(id = "C1", method = "RUVIII_C_Varying", ruv_mode = config$ruv_mode, k = config$ruv_k,
      percentage_as_neg_ctrl = config$percentage_as_neg_ctrl,
      control_count = if (is.logical(value$controls)) sum(value$controls, na.rm = TRUE) else NA_integer_,
      replicate_structure = record$data$slots$args$ruvIII_C_Varying$ruv_replicate_structure,
      grouping_variable = value$parameters$grouping)
  }
  # KIT-129 seventh pass item 3: a new design's run also names its design, the k applied, the replicate structure and
  # the rest of the step record's fields (`RUV_DESIGN_RECORD_FIELDS`, as the analysis record reads them). A legacy run
  # records none, and its correction is as before.
  operation <- if (!is.null(products$ruv_covariates_science)) "protein_ruv_covariates" else "normalization-ruv"
  outcomes <- workflowRecordStepOutcomes(manager$.context, state, operation, record, list())
  if (!is.null(ruvDesignRecordOutcomes(outcomes))) correction <- c(correction, ruvDesignRecordOutcomes(outcomes))
  correction <- lapply(correction, function(value) if (is.null(value)) NA else value)
  grouping <- correction$grouping_variable
  correction$grouping_levels <- I(if (is.character(grouping) && grouping %in% names(design))
    unique(as.character(design[[grouping]])) else character())
  c(list(state = state), correction)
}

#' The proteomics feature annotation (D11: the omic's own): the UniProt accession (K061-4: the group's first member,
#' without a trailing isoform suffix `-<digits>`) and its `gene_names`; the display name is the first gene name, else
#' the feature id, which stays the key.
#' @param ids The matrix's feature ids.
#' @param annotation The UniProt table (`uniprot_dat_cln`, keyed by `Entry`), or NULL.
#' @param mapping NULL, or the project's reference mapping table (KIT-167): the features then gain
#'   `reference_accession_used` (by the protein-group rule, 8.3 items 1 and 8), `reference_gene`, `locus_tag` (NA: the
#'   mapping holds no strain locus tag) and `map_status` (`mapped`, `ambiguous_group` or `unmapped`); without a mapping
#'   the table is unchanged.
#'   KIT-436: `group_gene_names` follows `gene_names`: each member's `gene_names` as the annotation holds them (isoform
#'   suffix removed), members separated by `;` in group order, empty where the annotation has no row for a member.
#'   The parts are not aligned one per member: a member's own `gene_names` may hold several genes joined by `; ` (UniProt's
#'   form), so the number of parts can exceed the number of members; consumers split on `;` and trim, and do not index by member.
#' @param upid KIT-433: the reference's UniProt proteome id (`referenceMappingUpid()`), written as the constant column
#'   `reference_upid` beside the mapping columns; NA when the mapping's record is not available.
#' @param settings KIT-433: `referenceMappingSettings()`'s value (the mapping's identity checksum, coverage, e-value and
#'   minimum identity), written as constant columns `reference_<name>`, or NULL.
#' @return `data.frame(feature_id, display_name, uniprot_accession, gene_names, group_gene_names)`, and the four mapping
#'   columns and `reference_upid` when a mapping is given.
#' @noRd
protIntegrationInputFeatures <- function(ids, annotation, mapping = NULL, upid = NA_character_, settings = NULL) {
  accession <- sub("-[0-9]+$", "", sub(";.*$", "", ids))
  genes <- rep(NA_character_, length(ids))
  if (is.data.frame(annotation) && all(c("Entry", "gene_names") %in% names(annotation))) {
    genes <- as.character(annotation$gene_names)[match(accession, as.character(annotation$Entry))]
  }
  first <- vapply(strsplit(ifelse(is.na(genes), "", genes), " |:"), function(parts) {
    if (length(parts)) parts[[1L]] else ""
  }, "")
  # KIT-436 (D2): every member's gene names, so that a group of several genes is seen without the reference mapping.
  group_genes <- vapply(strsplit(as.character(ids), ";", fixed = TRUE), function(members) {
    members <- sub("-[0-9]+$", "", trimws(members))
    found <- if (is.data.frame(annotation) && all(c("Entry", "gene_names") %in% names(annotation))) {
      as.character(annotation$gene_names)[match(members, as.character(annotation$Entry))]
    } else rep(NA_character_, length(members))
    paste(ifelse(is.na(found), "", found), collapse = ";")
  }, "")
  features <- data.frame(feature_id = ids, display_name = ifelse(nzchar(first), first, ids), uniprot_accession = accession,
    gene_names = genes, group_gene_names = group_genes, stringsAsFactors = FALSE)
  if (is.null(mapping)) return(features)
  groups <- referenceAccessionForGroups(ids, mapping)
  features$reference_accession_used <- groups$reference_accession_used
  gene <- if ("reference_gene" %in% names(mapping)) mapping$reference_gene else rep(NA_character_, nrow(mapping))
  features$reference_gene <- gene[match(groups$reference_accession_used, mapping$reference_accession_used)]
  features$locus_tag <- rep(NA_character_, length(ids))
  features$map_status <- groups$group_class
  features$reference_upid <- rep(as.character(upid)[[1L]], length(ids))
  referenceMappingSettingColumns(features, settings)
}

#' The session-state payload in the core's shape (`session_state`): today's `prepareProtSummarySessionStateExport`'s
#' state (the core writes it at the same path).
#' @noRd
protSummarySessionState <- function(inputValues, projectDirs, omicType, values, timestamp, workflowData = NULL) {
  prepareProtSummarySessionStateExport(projectDirs = projectDirs, omicType = omicType,
    experimentLabel = inputValues$experiment_label, description = inputValues$description,
    workflowArgsSaved = values$workflow_args_saved, filesCopied = values$files_copied,
    reportGenerated = values$report_generated, reportPath = values$report_path, workflowData = workflowData,
    timestamp = timestamp)$sessionState
}

# ------------------------------------------------------------------------------------------------
# Moved unchanged (D3's map): mod_prot_summary_report_helpers.R:1-248 and mod_prot_summary_session_helpers.R:144-215.
# ------------------------------------------------------------------------------------------------

#' KIT-216 (I10): the proteomics DA's states (`R/mod_prot_da_handlers_init.R`, `invalidateDIAVisibleResults`).
#' @noRd
protSummaryDaStates <- c("ruv_covariates", "normalized", "ruv_corrected", "correlation_filtered")

resolveProtSummaryFinalS4State <- function(workflowData,
                                           logPrefix = "SESSION SUMMARY",
                                           catFn = cat) {
  finalS4Object <- NULL
  dataStateUsed <- NULL
  stateManager <- workflowData$state_manager

  if (is.null(stateManager)) {
    catFn(sprintf("%s: No state manager available\n", logPrefix))
    return(list(finalS4Object = NULL, dataStateUsed = NULL))
  }

  dataStates <- c(
    "ruv_covariates",
    "correlation_filtered",
    "ruv_corrected",
    "protein_replicate_filtered",
    "imputed"
  )
  availableStates <- diaStateHistory(stateManager)
  dataStateUsed <- purrr::detect(dataStates, ~ .x %in% availableStates)
  # KIT-216 (E-8, P06): on a reference-state owner the final table is the head when it is one of the proteomics DA's
  # states (the Summary's guard refuses another head first), as the other omics take the head (KIT-071).
  head <- tryCatch(stateManager$current_state, error = function(e) NULL)
  if (usesDIAReferenceStates(stateManager) && isTRUE(head %in% protSummaryDaStates)) dataStateUsed <- head

  if (!is.null(dataStateUsed)) return(list(
    finalS4Object = getDIAStateReference(stateManager, dataStateUsed), dataStateUsed = dataStateUsed))
  catFn(sprintf("%s: No data S4 object found in any valid state\n", logPrefix))
  list(finalS4Object = NULL, dataStateUsed = NULL)
}

# Whether the app ships any of the report templates (the report step copies the one it needs into the project).
packagedTemplatesPresent <- function(omicType, templateMap) {
  packagedDir <- system.file("reports", omicType, package = "MultiScholaR")
  nzchar(packagedDir) && any(file.exists(file.path(packagedDir, templateMap)))
}

buildProtSummaryTemplateStatus <- function(projectDirs,
                                           omicType = "proteomics") {
  if (!omicType %in% names(projectDirs)) {
    return("[WARNING] Project directories not available")
  }

  templateDir <- file.path(
    projectDirs[[omicType]]$base_dir,
    "scripts",
    omicType
  )

  templateMap <- c(
    "DIA-NN" = "DIANN_report.rmd",
    "DIA-NN limpa" = "DIANN_limpa_report.rmd",
    "TMT" = "TMT_report.rmd",
    "LFQ" = "LFQ_report.rmd"
  )
  templatesStatus <- vapply(names(templateMap), function(label) {
    templatePath <- file.path(templateDir, templateMap[[label]])
    if (file.exists(templatePath)) {
      paste(label, "[found]")
    } else {
      paste(label, "[missing]")
    }
  }, character(1))

  if (any(grepl("\\[found\\]", templatesStatus))) {
    paste("Templates:", paste(templatesStatus, collapse = ", "))
  } else if (packagedTemplatesPresent(omicType, templateMap)) {
    # The templates ship with the app; the report step copies the one it needs into the project.
    "[WARNING] The report template is not in your project yet; it will be added when you create the report."
  } else {
    "[WARNING] Report templates will be downloaded when generating report"
  }
}

resolveProtSummaryExpectedTemplate <- function(workflowType,
                                               limpaRequested = FALSE) {
  if (is.null(workflowType) || !nzchar(as.character(workflowType))) {
    workflowType <- "DIA"
  }
  workflowType <- tolower(as.character(workflowType))

  # KIT-046: the limpa report belongs to the DIA_LIMPA workflow type (`limpaRequested` is kept for callers that
  # already resolved the type to that flag).
  if (workflowType == "dia_limpa" || isTRUE(limpaRequested)) {
    return("DIANN_limpa_report.rmd")
  }

  if (workflowType %in% c("tmt", "tmt_pd")) {
    return("TMT_report.rmd")
  }

  if (workflowType == "lfq") {
    return("LFQ_report.rmd")
  }

  "DIANN_report.rmd"
}

resolveProtSummaryTemplateSelection <- function(workflowType,
                                                requestedTemplate = NULL,
                                                limpaRequested = FALSE) {
  expectedTemplate <- resolveProtSummaryExpectedTemplate(
    workflowType = workflowType,
    limpaRequested = limpaRequested
  )
  requestedTemplate <- if (!is.null(requestedTemplate) && nzchar(requestedTemplate)) {
    basename(requestedTemplate)
  } else {
    NULL
  }

  if (is.null(workflowType) || !nzchar(as.character(workflowType))) {
    workflowType <- "DIA"
  }
  compatibleTemplates <- switch(tolower(as.character(workflowType)),
    tmt = "TMT_report.rmd",
    tmt_pd = "TMT_report.rmd",
    lfq = "LFQ_report.rmd",
    dia = if (isTRUE(limpaRequested)) "DIANN_limpa_report.rmd" else "DIANN_report.rmd",
    dia_limpa = "DIANN_limpa_report.rmd",
    expectedTemplate
  )

  if (!is.null(requestedTemplate) && requestedTemplate %in% compatibleTemplates) {
    return(list(
      templateFilename = requestedTemplate,
      expectedTemplate = expectedTemplate,
      requestedTemplate = requestedTemplate,
      requestHonoured = TRUE,
      staleTemplateIgnored = FALSE
    ))
  }

  list(
    templateFilename = expectedTemplate,
    expectedTemplate = expectedTemplate,
    requestedTemplate = requestedTemplate,
    requestHonoured = FALSE,
    staleTemplateIgnored = !is.null(requestedTemplate)
  )
}

resolveProtSummaryReportTemplate <- function(workflowData,
                                             logPrefix = "REPORT",
                                             catFn = cat) {
  workflowTypeDetected <- NULL
  dataStateUsed <- NULL
  reportTemplateRequested <- NULL
  limpaRequested <- FALSE

  if (!is.null(workflowData) &&
      !is.null(workflowData$config_list) &&
      !is.null(workflowData$config_list$globalParameters)) {
    workflowTypeDetected <- workflowData$config_list$globalParameters$workflow_type
    reportTemplateRequested <- workflowData$config_list$globalParameters$report_template
    if (!is.null(reportTemplateRequested) && nzchar(reportTemplateRequested)) {
      reportTemplateRequested <- basename(reportTemplateRequested)
      catFn(sprintf(
        "   %s: Detected report_template from workflow_data: %s\n",
        logPrefix,
        reportTemplateRequested
      ))
    }
  }

  if (!is.null(workflowTypeDetected) && nzchar(workflowTypeDetected)) {
    catFn(sprintf(
      "   %s: Detected workflow_type from workflow_data: %s\n",
      logPrefix,
      workflowTypeDetected
    ))
  }

  if ((is.null(workflowTypeDetected) || !nzchar(workflowTypeDetected)) &&
      !is.null(workflowData) &&
      !is.null(workflowData$state_manager)) {
    finalS4State <- resolveProtSummaryFinalS4State(
      workflowData,
      logPrefix = logPrefix,
      catFn = catFn
    )
    currentS4 <- finalS4State$finalS4Object
    dataStateUsed <- finalS4State$dataStateUsed
    summaryArgs <- if (isSavedWorkflowReference(currentS4))
      readDIAStateMetadata(workflowData$state_manager, currentS4)$data$slots$args else
      tryCatch(currentS4@args, error = function(e) NULL)
    workflowTypeFromS4 <- tryCatch(
      summaryArgs$globalParameters$workflow_type,
      error = function(e) NULL
    )
    reportTemplateFromS4 <- tryCatch(
      summaryArgs$globalParameters$report_template,
      error = function(e) NULL
    )

    if ((is.null(reportTemplateRequested) || !nzchar(reportTemplateRequested)) &&
        !is.null(reportTemplateFromS4) &&
        nzchar(reportTemplateFromS4)) {
      reportTemplateRequested <- basename(reportTemplateFromS4)
      catFn(sprintf(
        "   %s: Detected report_template from S4 object (state: %s): %s\n",
        logPrefix,
        dataStateUsed,
        reportTemplateRequested
      ))
    }
    if (!is.null(workflowTypeFromS4) && nzchar(workflowTypeFromS4)) {
      workflowTypeDetected <- workflowTypeFromS4
      catFn(sprintf(
        "   %s: Detected workflow_type from S4 object (state: %s): %s\n",
        logPrefix,
        dataStateUsed,
        workflowTypeDetected
      ))
    }
  }

  # The workflow bus is the only configuration source (KIT-013); the global config_list is gone.
  if (is.null(workflowTypeDetected) || !nzchar(workflowTypeDetected)) {
    workflowTypeDetected <- "DIA"
    catFn(sprintf(
      "   %s: Using default workflow_type: DIA (no workflow type found)\n",
      logPrefix
    ))
  }
  # KIT-046: the limpa report follows the workflow type alone (never a flag or the presence of limpa arguments).
  limpaRequested <- identical(toupper(as.character(workflowTypeDetected)), "DIA_LIMPA")

  templateSelection <- resolveProtSummaryTemplateSelection(
    workflowType = workflowTypeDetected,
    requestedTemplate = reportTemplateRequested,
    limpaRequested = limpaRequested
  )
  templateFilename <- templateSelection$templateFilename

  if (isTRUE(templateSelection$staleTemplateIgnored)) {
    catFn(sprintf(
      "   %s: Ignoring stale report_template '%s' for workflow_type: %s; using %s\n",
      logPrefix,
      templateSelection$requestedTemplate,
      workflowTypeDetected,
      templateFilename
    ))
  }

  catFn(sprintf(
    "   %s: Selected template: %s for workflow_type: %s\n",
    logPrefix,
    templateFilename,
    workflowTypeDetected
  ))

  list(
    workflowTypeDetected = workflowTypeDetected,
    templateFilename = templateFilename,
    dataStateUsed = dataStateUsed,
    requestedTemplate = templateSelection$requestedTemplate,
    staleTemplateIgnored = templateSelection$staleTemplateIgnored
  )
}

summariseProtSummaryWorkflowMetadata <- function(workflowData,
                                                resolveReportTemplateFn = resolveProtSummaryReportTemplate) {
  globalParameters <- tryCatch(
    workflowData$config_list$globalParameters,
    error = function(e) NULL
  )
  workflowType <- globalParameters$workflow_type
  reportTemplate <- globalParameters$report_template

  if (!is.null(workflowData)) {
    templateInfo <- tryCatch(
      resolveReportTemplateFn(
        workflowData = workflowData,
        catFn = function(...) invisible(NULL)
      ),
      error = function(e) NULL
    )
    if (!is.null(templateInfo)) {
      workflowType <- templateInfo$workflowTypeDetected
      reportTemplate <- templateInfo$templateFilename
    }
  }

  list(
    workflow_type = workflowType,
    report_template = reportTemplate,
    parameters = list(
      globalParameters = globalParameters,
      da_ui_params = tryCatch(workflowData$da_ui_params, error = function(e) NULL),
      enrichment_ui_params = tryCatch(workflowData$enrichment_ui_params, error = function(e) NULL),
      # KIT-018: the accepted normalisation product first; the module copy for in-memory owners.
      ruv_optimization_result = tryCatch(resolveDIARuvOptimizationResult(workflowData$state_manager), error = function(e) NULL) %||%
        tryCatch(workflowData$ruv_optimization_result, error = function(e) NULL)
    )
  )
}

prepareProtSummarySessionStateExport <- function(projectDirs,
                                                 omicType = "proteomics",
                                                 experimentLabel,
                                                 description,
                                                 workflowArgsSaved,
                                                 filesCopied,
                                                 reportGenerated,
                                                 reportPath,
                                                 workflowData = NULL,
                                                 exportDate = Sys.Date(),
                                                 timestamp = Sys.time(),
                                                 summariseWorkflowMetadataFn = summariseProtSummaryWorkflowMetadata) {
  sessionExportPath <- file.path(
    projectDirs[[omicType]]$source_dir,
    paste0("session_state_", exportDate, ".RDS")
  )
  workflowMetadata <- summariseWorkflowMetadataFn(workflowData)

  sessionState <- list(
    experiment_label = experimentLabel,
    description = description,
    timestamp = timestamp,
    omic_type = omicType,
    workflow_args_saved = workflowArgsSaved,
    files_copied = filesCopied,
    report_generated = reportGenerated,
    report_path = reportPath,
    workflow_type = workflowMetadata$workflow_type,
    report_template = workflowMetadata$report_template,
    parameter_payload = workflowMetadata$parameters,
    project_dirs = projectDirs
  )

  list(sessionExportPath = sessionExportPath, sessionState = sessionState)
}

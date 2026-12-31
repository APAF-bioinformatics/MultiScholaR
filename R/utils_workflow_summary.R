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

# KIT-108 W3 (D3, D4): the Summary & Export tab's core (kit-101 design 4.10). Each entry takes an omic's `summary` group
# (`omicGuiConfig(<omic>)$summary`) and returns plain values; it reports through `notify(message, type, duration)` and
# `progress(value, detail)` callbacks and calls no Shiny UI function (the frame, mod_omic_summary.R, renders). The flow
# is the lipid, metab and trx handlers' at 5be34ee5 (mod_lipid_summary_{workflow,state}_helpers.R,
# mod_metab_summary_observer_helpers.R, mod_trx_summary.R; deleted by W3), with their per-omic differences read from the
# group: the final state, the record's owner class, the copy's required artifacts and `project_dirs` lookup, the
# integration file, its managed operation, its in-process writer and its gate, the report's template, directory and
# flow order, the session-state payload and the texts. The functions a test mocks (`copyToResultsSummary`,
# `RenderReport`, `createWorkflowArgsFromConfig`, `omicsManagedProduct`, `writeWorkflowAnalysisRecord`,
# `exportWorkflowAnalysisRecordBundle`, `utils::download.file`) are looked up by name when called. The copy and the
# render stay in process (D3). Transcriptomics' RUVIII export is an export step run by `runWorkflowSummaryExportStep`
# (D4). F108-03 (the lead's decision): a save whose integration write is refused by the gate shows no "Saved
# Integration" notice. The lipid, metab and trx functions below the entries are moved unchanged (D3's map).

# ------------------------------------------------------------------------------------------------
# The entries.
# ------------------------------------------------------------------------------------------------

#' A per-omic text of the group (`texts`), or the shared default.
#' @noRd
workflowSummaryText <- function(config, name, default) {
    value <- unname(config$texts[name])
    if (length(value) != 1L || is.na(value)) default else value
}

#' The summary's final state (D1's `final_state`): the omic's `context` (a reference, no object), or the first of its
#' data states found, head first, read as ids on a managed session (`read_ids`), else the state itself.
#' @param omicType The omic, for its managed runner.
#' @return `list(finalS4Object, contrastsTbl, dataStateUsed)`.
#' @noRd
workflowSummaryFinalState <- function(config, workflowData, omicType, catFn = cat) {
    final <- config$final_state
    if (!is.null(final$context)) {
        state <- final$context(workflowData, catFn = catFn)
        # KIT-108 W4: proteomics' context (`resolveProtSummaryFinalS4State`) names no contrasts; its save reads the bus's.
        if (!"contrastsTbl" %in% names(state)) state["contrastsTbl"] <- list(workflowData$contrasts_tbl)
        return(state)
    }
    finalS4Object <- NULL
    dataStateUsed <- NULL
    manager <- workflowData$state_manager
    if (!is.null(manager)) {
        # KIT-071: the final state is the head's (the owner's current state when it is a data state).
        dataStateUsed <- workflowSummaryFinalStateName(manager, final$states, detectFn = purrr::detect)
        if (!is.null(dataStateUsed)) {
            # KIT-082: on a managed session the worker writes the integration object, and the parameters read the ids.
            finalS4Object <- if (!is.null(workflowOmicsManagedActions(omicType))) final$read_ids(manager, dataStateUsed) else
                manager$getState(dataStateUsed)
            catFn(sprintf("SESSION SUMMARY: Retrieved DATA S4 object from state '%s'\n", dataStateUsed))
        } else {
            catFn("SESSION SUMMARY: No data S4 object found in any valid state\n")
        }
    } else {
        catFn("SESSION SUMMARY: No state manager available\n")
    }
    list(finalS4Object = finalS4Object, contrastsTbl = workflowData$contrasts_tbl, dataStateUsed = dataStateUsed)
}

#' KIT-207 (VAL-105 (2), VAL-148): whether the Summary may write from the head (its final object, study parameters,
#' analysis record, integration file, report bundle and session state). Lipidomics and metabolomics accept the heads the
#' DA's head rule accepts (KIT-194: `omicDaFallbackHeadNormalised`; a head adopted from a session file unless
#' `omicDaLoadedStateRefused` names it), without the DA's precondition on the normalisation status; transcriptomics
#' accepts a normalised state (`trxDaReadMetadata`). Every other omic, and a manager that is not a session owner, as
#' before. Recorded divergence: the refusals use plain words for non-specialists, not conventions/R.md's "state the
#' offending value" (as KIT-194).
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @return TRUE, invisibly; otherwise a condition of class `omic_norm_correlation_input_stale` whose text names the case.
#' @noRd
assertWorkflowSummaryHeadFinal <- function(workflowData, omicType) {
    manager <- workflowData$state_manager
    # KIT-216 (I10, VAL-158 parity): the proteomics rule by name, for a reference-state owner only.
    if (identical(omicType, "proteomics")) {
        # KIT-306 (VAL-498, VAL-504): a failed RUV covariates request on DIA with limpa (the marker on the bus, set by the
        # proteomics normalisation tab) refuses the saves, before the head rule.
        if (protNormRuvFailed(workflowData)) rlang::abort(protNormRuvFailedTexts()$summary, class = "omic_norm_correlation_input_stale")
        return(assertProtSummaryHeadFinal(manager))
    }
    if (!isTRUE(omicType %in% c("lipidomics", "metabolomics", "transcriptomics")) || !inherits(manager, "DIAStateAdapter")) {
        return(invisible(TRUE))
    }
    binding <- omicGuiConfig(omicType)$binding$binding
    texts <- omicNormGuardTexts()
    # KIT-305 (VAL-497): a run that asked for RUV stopped, and no run has succeeded since (the tab's marker on the bus).
    if (!omicNormIsTrx(binding) && isTRUE(workflowData$ruv_run_failed)) {
        rlang::abort(omicsRuvFailedSummaryText(), class = "omic_norm_correlation_input_stale")
    }
    refusal <- withWorkflowStateScope(manager, function() {
        if (omicNormIsTrx(binding)) {
            if (!is.null(trxDaReadMetadata(workflowData))) return(NULL)
            never <- is.null(getWorkflowStateReference(manager, "trx_ruvs")) && !isTRUE(manager$.context$normalisation_undone)
            return(if (never) texts$summary_none else texts$summary_trx)
        }
        head <- manager$current_state
        if (is.character(head) && length(head) == 1L && omicNormAdopted(manager, head)) {
            return(if (omicDaLoadedStateRefused(binding, head)) sprintf(texts$summary_loaded, head))
        }
        if (omicDaFallbackHeadNormalised(workflowData, binding)) return(NULL)
        never <- is.null(getWorkflowStateReference(manager, paste0(binding$prefix, "_normalized"))) &&
            !isTRUE(manager$.context$normalisation_undone)
        if (never) texts$summary_none else texts$summary
    })
    if (is.null(refusal)) return(invisible(TRUE))
    rlang::abort(refusal, class = "omic_norm_correlation_input_stale")
}

#' KIT-216 (I10; P05, P11; VAL-158, VAL-179 SD-1): the proteomics Summary's head rule, KIT-207's in proteomics words.
#' The head's table (the head; a result head, which only an unconverted store holds, by KIT-212's
#' `workflowDaTableState`) must be one of the proteomics DA's states, by name; no comparison with an export (KIT-206's
#' guard stays in the archive refresh). Refused with `summary_none` when no normalisation state is in the store,
#' otherwise with the proteomics text. Other owners (in-memory, test fakes, another omic's owner) pass.
#' @param manager The bus's state manager.
#' @return TRUE, invisibly; otherwise a condition of class `omic_norm_correlation_input_stale`.
#' @noRd
assertProtSummaryHeadFinal <- function(manager) {
    if (!usesDIAReferenceStates(manager)) return(invisible(TRUE))
    # r1.4 (audit F04): fail-safe; only an owner of another omic's binding (lipidomics, metabolomics, transcriptomics)
    # is skipped, so every proteomics owner of any route stays guarded.
    if (isTRUE(toupper(manager$workflow_type) %in% toupper(omicsWorkflowTypes()))) return(invisible(TRUE))
    texts <- omicNormGuardTexts()
    refusal <- withWorkflowStateScope(manager, function() {
        head <- manager$current_state
        table <- tryCatch({
            reference <- workflowDaTableState(manager)$reference
            snapshot <- manager$.context$snapshot
            found <- names(snapshot$states)[vapply(snapshot$states, function(state) identical(state$entity_id,
                reference$entity_id), logical(1))]
            if (head %in% found) head else utils::tail(intersect(diaStateHistory(manager), found), 1L)
        }, error = function(e) head)
        if (isTRUE(table %in% protSummaryDaStates)) return(NULL)
        normalised <- any(vapply(c("normalized", "ruv_corrected", "ruv_covariates"), function(state)
            !is.null(getDIAStateReference(manager, state)), logical(1)))
        # After an Undo the undone states are gone from the store, but a normalisation was run.
        if (normalised || isTRUE(manager$.context$normalisation_undone)) texts$summary_prot else texts$summary_prot_none
    })
    if (is.null(refusal)) return(invisible(TRUE))
    # Where a path too long stopped the last publication, running the normalisation and saving again cannot help: the
    # recorded length is given instead. `detail` is what `workflowSummarySaveFailureText` reads.
    reason <- workflowPathPendingReason()
    if (!is.null(reason)) rlang::abort(reason, class = "omic_norm_correlation_input_stale", detail = sprintf(
        "the longest of these paths is %d characters: the project folder's path is too long for Windows",
        as.integer(workflowPathFailureSeen$longest)))
    rlang::abort(refusal, class = "omic_norm_correlation_input_stale")
}

#' KIT-212 (VAL-172 (1), (5)): whether the Summary may present the store's differential analysis: refused when it was run
#' on another table than the current one (`workflowDaResultStatus`), for every omic; with `files` (Copy and Report) also
#' when the omic's DA folders hold DA files no DA of this session made (`workflowDaFilesUnmade`), up to three named.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param paths The omic's project paths.
#' @param files Whether the DA files on disk are checked.
#' @return TRUE, invisibly; otherwise a condition of class `workflow_summary_da_stale`. The files refusal also has class
#'   `workflow_summary_da_files_unmade` and, when the store holds a current DA, carries the files as `unmade`, which the
#'   Summary then offers to move aside (`setAsideWorkflowDaFiles`).
#' @noRd
assertWorkflowSummaryDaCurrent <- function(workflowData, omicType, paths, files = FALSE) {
    manager <- workflowData$state_manager
    texts <- omicNormGuardTexts()
    # A report of a table whose normalisation steps are not all known would say that a step was not applied.
    if (workflowLineUnknown(manager)) rlang::abort(texts$summary_line_unknown,
        class = c("workflow_line_unknown", "workflow_summary_da_stale"))
    if (identical(workflowDaResultStatus(manager), "stale")) rlang::abort(texts$summary_da_stale, class = "workflow_summary_da_stale")
    if (isTRUE(files)) {
        unmade <- workflowDaFilesUnmade(manager, paths, omicType)
        if (length(unmade)) {
            offered <- identical(workflowDaResultStatus(manager), "current")
            # without a current analysis there is nothing to offer yet: the advice leads to the dialog
            if (!offered && usesWorkflowReferenceStates(manager)) {
                texts$summary_da_files_unmade <- texts$summary_da_files_rerun
                texts$summary_da_file_unmade <- texts$summary_da_file_rerun
            }
            # where the dialog offers the move, the notice does not ask for the files to be removed by hand
            if (offered) {
                texts$summary_da_files_unmade <- texts$summary_da_files_offered
                texts$summary_da_file_unmade <- texts$summary_da_file_offered
            }
            rlang::abort(workflowDaUnmadeText(unmade, texts),
                class = c("workflow_summary_da_files_unmade", "workflow_summary_da_stale"),
                unmade = if (offered) unmade)
        }
    }
    invisible(TRUE)
}

#' KIT-243 (part D): refused while the newest DA's publication has not completed (its marker,
#' `removeWorkflowDaOwnFigures`, is still in the publication folder), for every omic.
#' @param paths The omic's project paths.
#' @return TRUE, invisibly; otherwise a condition of class `workflow_da_publication_pending`.
#' @noRd
assertWorkflowDaPublicationComplete <- function(paths) {
    marker <- workflowDaPublicationMarker(paths)
    if (!is.null(marker) && file.exists(marker)) {
        # A reason kept in the marker (the folder's path is too long) replaces "run it again", which could not help.
        kept <- tryCatch(readLines(marker, warn = FALSE), error = function(error) character())
        # `folder, head, reason`; a moved project keeps the head only.
        reason <- if (length(kept) != 3L) paste(kept, collapse = " ") else
            if (identical(kept[[1L]], workflowProjectFolder(paths))) paste(kept[[2L]], kept[[3L]]) else
                paste(kept[[2L]], "The project has been moved since then: run the differential analysis again.")
        rlang::abort(if (nzchar(reason)) reason else omicNormGuardTexts()$da_publication_pending,
            class = "workflow_da_publication_pending")
    }
    invisible(TRUE)
}

#' KIT-243: what part B compares of an analysis record: its steps as (state, result entity) pairs in order, and its
#' differential-analysis block, after one JSON round trip with the record writer's options (`writeWorkflowAnalysisRecord`,
#' which is not called), so a fresh record and one read from disk are compared in the same form.
#' @param record An analysis record, built or read with `jsonlite::read_json(simplifyVector = FALSE)`.
#' @return A list.
#' @noRd
workflowSummarySaveIdentity <- function(record) {
    identity <- list(steps = lapply(record$steps, function(step) list(state = step$state, result_entity_id = step$result_entity_id)),
        differential_abundance = record$analyses$differential_abundance)
    jsonlite::fromJSON(jsonlite::toJSON(identity, auto_unbox = TRUE, digits = I(17), null = "null", na = "null"),
        simplifyVector = FALSE)
}

#' KIT-243 (VAL-212 (2)): whether the last "Save Workflow Arguments" describes the current table and analysis: the
#' on-disk `analysis_record.json`'s steps and DA block against the record the owner's store gives now
#' (`buildWorkflowAnalysisRecord`, the builder Save uses; no assay hydrated). "none" for a manager that is not a
#' reference-state session owner, when no record was saved, or when one cannot be read or compared (logged; KIT-212
#' E-5's fail-open rule, the recorded divergence over conventions/R.md's specific conditions).
#' @param manager The bus's state manager.
#' @param sourceDir The omic's source directory (where Save writes the record).
#' @return `"none"`, `"current"` or `"changed"`.
#' @noRd
workflowSummarySaveStatus <- function(manager, sourceDir) {
    if (!usesWorkflowReferenceStates(manager) || is.null(sourceDir)) return("none")
    path <- file.path(sourceDir, "analysis_record.json")
    if (!file.exists(path)) return("none")
    tryCatch({
        saved <- workflowSummarySaveIdentity(jsonlite::read_json(path, simplifyVector = FALSE))
        current <- workflowSummarySaveIdentity(withWorkflowStateScope(manager, function() buildWorkflowAnalysisRecord(manager)))
        if (identical(saved, current)) "current" else "changed"
    }, error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The saved analysis record could not be compared with the session:",
            conditionMessage(error))))
        "none"
    })
}

#' KIT-243 (VAL-212 (2)): Copy and the Report refuse until "Save Workflow Arguments" is pressed again when the last Save
#' does not describe the current table and analysis (`workflowSummarySaveStatus`). Save itself is not guarded.
#' @param workflowData The workflow bus.
#' @param paths The omic's project paths.
#' @return TRUE, invisibly; otherwise a condition of class `workflow_summary_save_stale`.
#' @noRd
assertWorkflowSummarySaveCurrent <- function(workflowData, paths) {
    if (identical(workflowSummarySaveStatus(workflowData$state_manager, paths$source_dir), "changed")) {
        rlang::abort(omicNormGuardTexts()$summary_save_stale, class = "workflow_summary_save_stale")
    }
    invisible(TRUE)
}

#' KIT-219 (VAL-187; drafts for the owner's wording pass): the texts of the enrichment files' notice and refusal.
#' @return A list of `sprintf` formats.
#' @noRd
workflowEnrichmentTexts <- function() {
    list(
        not_copied = paste("%d enrichment file(s) in the pathway_enrichment folder were not copied, because the current",
            "enrichment did not make them (they come from an earlier enrichment or an earlier analysis). They are still",
            "on disk: %s."),
        not_copied_no_analysis = paste("%d enrichment file(s) in the pathway_enrichment folder were not copied: this",
            "application has no enrichment analysis for %s, so they were not made by this analysis. They are still on",
            "disk: %s."),
        report_not_current = paste("The report was not generated: the publication folder holds enrichment results that",
            "the current enrichment did not make. Press 'Copy to Publication Directory' again, then generate the report."))
}

#' KIT-219: the sentence of the Copy notice about the enrichment files left out, up to three names.
#' @param record The copy's `enrichment_not_current` record (`files`).
#' @param omicType The omic.
#' @return A string.
#' @noRd
workflowEnrichmentNotCopiedText <- function(record, omicType) {
    texts <- workflowEnrichmentTexts()
    files <- record$files
    listed <- paste(utils::head(files, 3L), collapse = ", ")
    if (length(files) > 3L) listed <- sprintf("%s and %d more", listed, length(files) - 3L)
    if (identical(omicType, "proteomics")) sprintf(texts$not_copied, length(files), listed) else
        sprintf(texts$not_copied_no_analysis, length(files), omicType, listed)
}

#' The names one enrichment result's files have in `pathway_dir`: per contrast and direction with a result, the table with
#' the contrast as written (`<contrast>_<direction>_enrichment_results.tsv`) and the interactive and static plot with the
#' contrast sanitised as the kernel sanitises it (`<contrast>_<direction>_enrichment_plot.html` and `.png`). A direction
#' with a result but no terms writes no file; the names are those a run can write, never fewer.
#' @param results An `EnrichmentResults`.
#' @return Character vector of file names.
#' @noRd
workflowEnrichmentResultFileNames <- function(results) {
    data <- methods::slot(results, "enrichment_data")
    as.character(unlist(lapply(names(data), function(contrast) {
        directions <- intersect(c("up", "down"), names(Filter(Negate(is.null), data[[contrast]])))
        safe <- gsub("[^A-Za-z0-9_.-]", "_", contrast)
        lapply(directions, function(direction) c(paste0(contrast, "_", direction, "_enrichment_results.tsv"),
            paste0(safe, "_", direction, "_enrichment_plot.", c("html", "png"))))
    })))
}

#' KIT-219 (VAL-187): the files of `pathway_dir` that the current enrichment made, for Copy and the Report. A
#' reference-state session owner of proteomics: the files of the store's current enrichment product (`diaEnrichmentProduct`)
#' by `workflowEnrichmentResultFileNames`; `character()` when there is no current product, or when the record cannot be
#' read (logged; the divergence from `conventions/R.md`'s specific conditions is KIT-212 E-5's fail-open form, here the
#' safe side: nothing is presented). Another omic has no enrichment analysis, so none of its files is current:
#' `character()`. A manager that is not a reference-state session owner (a test fake, the legacy staging state) is not
#' checked: `NULL`.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @return `NULL` (unchecked), or a character vector of file names.
#' @noRd
workflowEnrichmentCurrentFiles <- function(workflowData, omicType) {
    manager <- workflowData$state_manager
    if (!usesWorkflowReferenceStates(manager)) return(NULL)
    if (!identical(omicType, "proteomics")) return(character())
    tryCatch(withWorkflowStateScope(manager, function() {
        marker <- diaEnrichmentProduct(manager)
        if (is.null(marker)) return(character())
        workflowEnrichmentResultFileNames(readDIAStateObject(manager, marker$state))
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The current enrichment's files could not be read:",
            conditionMessage(error))))
        character()
    })
}

#' The terms of a stored result or of a written table, one row per term and p-value, in a fixed order; `NULL` when the
#' columns that name them are not there, and then nothing is judged.
#' @param table A result's data frame. @noRd
workflowEnrichmentTerms <- function(table) {
    id <- intersect(c("ID", "term_id"), names(table))
    p <- intersect(c("pvalue", "p_value"), names(table))
    if (!length(id) || !length(p)) return(NULL)
    terms <- unique(data.frame(id = as.character(table[[id[[1L]]]]), p = as.numeric(table[[p[[1L]]]])))
    terms <- terms[order(terms$id, terms$p), , drop = FALSE]
    rownames(terms) <- NULL
    terms
}

#' The files of the current enrichment that its folder does not hold. `missing`: the table of a comparison and direction
#' with a term is absent, or holds other terms or p-values (a later run that the loaded session does not have). `other`:
#' the files in the folder under this enrichment's names that such a later run wrote; they are not copied.
#' @param workflowData The workflow bus. @param omicType The omic. @param pathwayDir The enrichment's folder.
#' @noRd
workflowEnrichmentUnheld <- function(workflowData, omicType, pathwayDir) {
    none <- list(missing = character(), other = character())
    manager <- workflowData$state_manager
    if (!identical(omicType, "proteomics") || !usesWorkflowReferenceStates(manager) || !length(pathwayDir)) return(none)
    tryCatch(withWorkflowStateScope(manager, function() {
        marker <- diaEnrichmentProduct(manager)
        if (is.null(marker)) return(none)
        data <- methods::slot(readDIAStateObject(manager, marker$state), "enrichment_data")
        missing <- other <- character()
        for (contrast in names(data)) for (direction in c("up", "down")) {
            result <- data[[contrast]][[direction]]
            if (is.null(result)) next
            if (is.list(result) && !is.data.frame(result)) result <- result$result
            # The writer's rule: a clusterProfiler object's rows are all of `@result`; its NROW drops those above the cutoffs.
            if (methods::is(result, "enrichResult")) result <- result@result
            table <- paste0(contrast, "_", direction, "_enrichment_results.tsv")
            path <- file.path(pathwayDir, table)
            held <- file.exists(path)
            rows <- NROW(result)
            same <- held && rows > 0L && {
                stored <- workflowEnrichmentTerms(result)
                written <- workflowEnrichmentTerms(as.data.frame(readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)))
                is.null(stored) || is.null(written) || isTRUE(all.equal(stored, written, tolerance = 1e-8))
            }
            if (rows > 0L && !same) missing <- c(missing, table)
            if (held && !same) other <- c(other, table, paste0(gsub("[^A-Za-z0-9_.-]", "_", contrast), "_", direction,
                "_enrichment_plot.", c("html", "png")))
        }
        list(missing = missing, other = other)
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The enrichment's files could not be checked:", conditionMessage(error))))
        none
    })
}

#' The `missing` tables of `workflowEnrichmentUnheld`. @noRd
workflowEnrichmentMissingFiles <- function(workflowData, omicType, pathwayDir) {
    workflowEnrichmentUnheld(workflowData, omicType, pathwayDir)$missing
}

#' KIT-219 (VAL-187): the Report is refused when the publication folder's `Enrichment_Plots` holds a file (listed
#' recursively) that the current enrichment did not make, or whose bytes differ from the same-named file in `pathway_dir`
#' (a missing source counts as different); "Copy again" then clears the folder and copies the current files only. A
#' second form beside KIT-212's refusal of DA files, stated as such: Copy omits and says, the Report refuses on what Copy
#' left in the folder. Not checked for a manager that is not a reference-state session owner.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param paths The omic's project paths (`results_summary_dir`, `pathway_dir`).
#' @return TRUE, invisibly; otherwise a condition of class `workflow_summary_enrichment_not_current`.
#' @noRd
assertWorkflowSummaryEnrichmentCurrent <- function(workflowData, omicType, paths) {
    current <- workflowEnrichmentCurrentFiles(workflowData, omicType)
    if (is.null(current)) return(invisible(TRUE))
    folder <- file.path(paths$results_summary_dir %||% "", "Publication_figures", "Enrichment_Plots")
    shown <- if (dir.exists(folder)) list.files(folder, recursive = TRUE) else character()
    if (!length(shown)) return(invisible(TRUE))
    copied <- unname(tools::md5sum(file.path(folder, shown)))
    source <- unname(tools::md5sum(file.path(paths$pathway_dir %||% "", shown)))
    same <- shown %in% current & !is.na(copied) & !is.na(source) & copied == source
    if (!all(same)) {
        rlang::abort(workflowEnrichmentTexts()$report_not_current, class = "workflow_summary_enrichment_not_current")
    }
    invisible(TRUE)
}

#' Move the files a refusal listed into a new dated folder of the omic's scripts folder, with the list of where they were
#' (`moved_files.txt`). Only files the check still lists are moved, and only when the store holds a current DA; all are
#' moved or none, and nothing is deleted.
#' @param shown The files the refusal listed.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param paths The omic's project paths.
#' @return `list(folder, count)`; `folder` is NULL when there is nothing left to move. A failed move is raised.
#' @noRd
setAsideWorkflowDaFiles <- function(shown, workflowData, omicType, paths) {
    manager <- workflowData$state_manager
    if (!identical(workflowDaResultStatus(manager), "current")) {
        cli::cli_abort("the differential analysis is no longer current: run it again", class = "workflow_summary_da_stale")
    }
    files <- intersect(shown, workflowDaFilesUnmade(manager, paths, omicType))
    if (!length(files)) return(list(folder = NULL, count = 0L))
    in_da <- dirname(files) == dirname(file.path(paths$da_output_dir %||% "", "."))
    labels <- ifelse(in_da, file.path("da", basename(files)),
        file.path("publication_graphs", basename(dirname(files)), basename(files)))
    aside <- setAsideOmicsSessionFiles(stats::setNames(labels, files), paths$source_dir, prefix = "set_aside_before_copy_")
    listed <- tryCatch({
        writeWorkflowSummaryMovedList(files, file.path(aside$folder, "moved_files.txt"))
        TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!listed) {
        # a part-written list would keep the folder after the files are put back
        unlink(path.expand(as.character(file.path(aside$folder, "moved_files.txt"))), expand = FALSE)
        aside$rollback()
        cli::cli_abort("the list of the moved files could not be written in {.file {aside$folder}}",
            class = "saved_entity_write")
    }
    list(folder = aside$folder, count = length(files))
}

#' Write the list of the moved files.
#' @noRd
writeWorkflowSummaryMovedList <- function(files, path) writeLines(files, path)

#' The files refusal's text: the folder that holds every listed file, and up to three of them relative to it.
#' @param files Paths.
#' @param texts `omicNormGuardTexts()`.
#' @noRd
workflowDaUnmadeText <- function(files, texts) {
    folder <- dirname(files[[1L]])
    while (!all(startsWith(files, paste0(folder, "/"))) && !identical(dirname(folder), folder)) folder <- dirname(folder)
    shown <- substring(files, nchar(folder) + 2L)
    listed <- paste(utils::head(shown, 3L), collapse = ", ")
    if (length(shown) > 3L) listed <- sprintf("%s and %d more", listed, length(shown) - 3L)
    sprintf(if (length(shown) == 1L) texts$summary_da_file_unmade else texts$summary_da_files_unmade, folder, listed)
}

#' Whether the analysis record (and its bundle) is written for this bus: always with a bus, or only for the group's
#' `record_class` owner.
#' @noRd
workflowSummaryRecords <- function(config, workflowData) {
    !is.null(workflowData) && (is.null(config$record_class) || inherits(workflowData$state_manager, config$record_class))
}

#' KIT-228 (VAL-201; DRAFT wording, VAL-41): what the user is told when the omic's earlier integration input was removed
#' and this Save wrote no new one. `kind`: "failed" (an error or refusal, whose message is above it), "failed_unnamed" (an
#' error whose reason the Summary did not show), "gate" (the transcriptomics RUVIII export is missing) or "no_table" (a
#' writer or worker that wrote no input).
#' @param omicType The omic.
#' @param kind One of the three.
#' @return A string.
#' @noRd
workflowSummaryInputRemovedText <- function(omicType, kind) {
    folder <- sprintf("integration/%s/", omicType)
    switch(kind,
        gate = sprintf(paste("This omic's earlier integration input (%s) was removed because this save did not write a new",
            "one: the RUVIII export is missing. Run the RUVIII export, then save again before integrating."), folder),
        no_table = sprintf(paste("This omic's earlier integration input (%s) was removed, and this save did not write a new",
            "one. Save this Summary again before integrating; if this message returns, finish the analysis first (the",
            "integration input is written from the final normalised table)."), folder),
        failed_unnamed = sprintf(paste("This omic's earlier integration input (%s) was removed because this save did not write a",
            "new one. The integration cannot use %s until this Summary is saved without errors."), folder, omicType),
        sprintf(paste("This omic's earlier integration input (%s) was removed because this save did not write a new one (the",
            "reason is in the message above). The integration cannot use %s until this Summary is saved without errors."),
            folder, omicType))
}

#' KIT-228 (VAL-393; DRAFT wording, VAL-41): said once when a Save that removed the omic's earlier integration input is
#' handed to a runner that is retrying a failed publication.
#' @param omicType The omic.
#' @return A string.
#' @noRd
workflowSummaryInputRetryText <- function(omicType) {
    sprintf(paste("This omic's earlier integration input (integration/%s/) was removed by this save. If this save only finishes",
        "an earlier save's publication, that does not write it again: save once more before integrating."), omicType)
}

#' KIT-228 (DRAFT wording, VAL-41): the earlier integration input could not be removed at the start of the Save, and this
#' Save wrote no new one.
#' @param folder The omic's input folder.
#' @return A string.
#' @noRd
workflowSummaryInputNotRemovedText <- function(folder) {
    sprintf(paste("The earlier integration input at %s could not be removed. The integration may still read it, although",
        "this save did not write it: delete that folder, or save again once it can be removed."), folder)
}

#' G1-42: the refusal of a Save in a session that never held a normalised table while an earlier integration file is on
#' disk: the file is kept, and the message says that it is the earlier one, from when, and that this Save wrote none.
#' A session whose analysis was started again may have held a table, so it is not counted.
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param inputFolder The omic's integration input folder.
#' @return The condition (`workflow_summary_input_kept`), or NULL where the Save goes on as before.
#' @noRd
workflowSummaryKeptInput <- function(workflowData, omicType, inputFolder) {
    manifest <- file.path(inputFolder, INTEGRATION_INPUT_MANIFEST)
    if (!file.exists(manifest) || isTRUE(workflowData$analysis_restart > 0L)) return(NULL)
    texts <- omicNormGuardTexts()
    error <- tryCatch({
        assertWorkflowSummaryHeadFinal(workflowData, omicType)
        NULL
    }, error = identity)
    if (is.null(error) || !conditionMessage(error) %in% c(texts$summary_none, texts$summary_prot_none)) return(NULL)
    written <- tryCatch(as.character(jsonlite::read_json(manifest)$written_at), error = function(e) character())
    when <- if (length(written) == 1L) integrationSavedAtText(written) else format(file.mtime(manifest), "%Y-%m-%d %H:%M %Z")
    # Data open in a session that never normalised them came after the file was written.
    manager <- workflowData$state_manager
    opened <- inherits(manager, "DIAStateAdapter") &&
        !identical(withWorkflowStateScope(manager, function() manager$current_state), "initial")
    # DRAFT wording for the owner: the refusal as it was, and what is on disk.
    structure(class = c("workflow_summary_input_kept", class(error)), list(message = paste(c(conditionMessage(error),
        "The file for the integration on disk is the earlier one, written", paste0(when, "."),
        if (opened) "It was written before the data now open were imported or loaded, so it belongs to the earlier data.",
        "This Save wrote none."), collapse = " "), call = NULL))
}

#' The files for combining with other omics that have no manifest beside them (version 0.4.1.2 wrote a finished table and
#' none): top-level `<omic>_` files while `<omic>/integration_input.json` is absent. A Save never deletes them.
#' @param integrationDir The project's integration directory. @param omicType The omic.
#' @return Their paths.
#' @noRd
workflowSummaryOlderInput <- function(integrationDir, omicType) {
    if (is.null(integrationDir) || !dir.exists(integrationDir) ||
        file.exists(file.path(integrationDir, omicType, INTEGRATION_INPUT_MANIFEST))) return(character())
    files <- list.files(integrationDir, pattern = paste0("^", omicType, "_"), full.names = TRUE)
    files <- files[!dir.exists(files)]
    files[!workflowSummaryNoInput(files)]
}

#' The mark of a file this version's Save wrote without an input beside it: the file's digest, so that another file put
#' under its name is not taken for it.
#' @noRd
workflowSummaryNoInputMark <- function(path) file.path(dirname(path), paste0(".no-input-", basename(path), recycle0 = TRUE))

#' Whether each file is that one: not an older file, so a Save neither sets it aside nor copies it.
#' @noRd
workflowSummaryNoInput <- function(files) {
    vapply(files, function(file) {
        mark <- workflowSummaryNoInputMark(file)
        file.exists(mark) && identical(readLines(mark, warn = FALSE), unname(tools::md5sum(file)))
    }, logical(1), USE.NAMES = FALSE)
}

#' The mark a Save puts beside a file it is about to make and takes away when it has finished.
#' @noRd
workflowSummaryUnfinishedMark <- function(path) file.path(dirname(path), paste0(".unfinished-", basename(path), recycle0 = TRUE))

#' Set such files aside as `earlier_<name>` (numbered when taken), before a Save writes: no later Save removes or
#' overwrites a file under that name.
#' @return The new paths.
#' @noRd
workflowSummarySetOlderAside <- function(files) {
    done <- character()
    # a marked file may be half-written: it is set aside like any other (never deleted) and said to be so
    unfinished <- logical()
    for (file in files) {
        marked <- file.exists(workflowSummaryUnfinishedMark(file))
        aside <- file.path(dirname(file), paste0("earlier_", basename(file)))
        number <- 1L
        while (file.exists(aside)) {
            number <- number + 1L
            aside <- file.path(dirname(file), paste0("earlier_", number, "_", basename(file)))
        }
        if (!file.rename(file, aside)) abortIntegrationInput(paste(c(sprintf(paste("not set aside, still under the old",
            "name: %s. Close the file if it is open in another program, then save again."),
            paste(basename(files[file.exists(files)]), collapse = ", ")),
            if (length(done)) workflowSummaryOlderInputText(done, TRUE)), collapse = " "))
        if (marked) unlink(path.expand(workflowSummaryUnfinishedMark(file)), expand = FALSE)
        done <- c(done, aside)
        unfinished <- c(unfinished, marked)
    }
    if (any(unfinished)) attr(done, "unfinished") <- done[unfinished]
    done
}

#' DRAFT wording for the owner. @param files The older files. @param aside Whether they were renamed.
#' @noRd
workflowSummaryOlderInputText <- function(files, aside = FALSE) {
    unfinished <- if (aside) attr(files, "unfinished") else files[file.exists(workflowSummaryUnfinishedMark(files))]
    paste(c(sprintf("An older file for combining with other omics %s in %s: %s. The Integration page cannot read this older file.",
        if (aside) "was set aside" else "is kept", dirname(files[[1L]]), paste(basename(files), collapse = ", ")),
        if (length(unfinished)) sprintf("A Save stopped while writing %s, which may be incomplete.",
            paste(basename(unfinished), collapse = ", "))), collapse = " ")
}

#' Save the workflow's parameters: first the omic's earlier integration input is removed (KIT-228: one removal for every
#' way the Save can end without a new input, so the integration cannot import an input this Save did not write; a removal
#' that fails is named and the Save goes on; G1-42: a session that never held a normalised table saves and removes
#' nothing), then the final state, `study_parameters.txt` (`createWorkflowArgsFromConfig`),
#' the analysis record and the integration export. On an error the fallback `study_parameters.txt` is written (when absent).
#' @param label,description The experiment label and description.
#' @param notify `function(message, type, duration)`.
#' @param done `function(saved)` after the integration export: `saved` is `list(studyParamsFile, integrationFile,
#' integrationWritten)`.
#' @param failed `function(error)` after the fallback.
#' @noRd
saveWorkflowSummaryParameters <- function(config, workflowData, projectDirs, omicType, label, description, notify, done,
    failed, createWorkflowArgsFn = createWorkflowArgsFromConfig, writeAnalysisRecordFn = writeWorkflowAnalysisRecord,
    saveRDSFn = saveRDS, catFn = cat) {
    paths <- projectDirs[[omicType]]
    catFn("SESSION SUMMARY: Starting workflow args save process\n")
    # KIT-228: the omic's input folder (`integration/<omic>/`, where every writer puts it), whether one existed before this
    # Save and whether its removal failed.
    earlierDir <- paths$integration_dir %||% if (!is.null(paths$base_dir)) file.path(paths$base_dir, "integration")
    inputFolder <- if (!is.null(earlierDir)) file.path(earlierDir, omicType)
    earlier <- FALSE
    removalFailed <- FALSE
    # Files without a manifest: kept by a Save that writes none, set aside by one that writes.
    older <- character()
    setAside <- FALSE
    # The file beside the folder that this Save is making (NULL: none of its own).
    making <- NULL
    finished <- function() {
        if (!is.null(making)) file.remove(workflowSummaryUnfinishedMark(making)[file.exists(workflowSummaryUnfinishedMark(making))])
    }
    olderText <- function() {
        there <- if (length(older)) older[file.exists(older)]
        if (length(there)) workflowSummaryOlderInputText(structure(there, unfinished = attr(older, "unfinished")), setAside)
    }
    # Whether a failure's reason was shown to the user: the managed step's own notice carries it (a failure from the runner).
    reasonShown <- FALSE
    # KIT-228 (E-5; audit I06): said only when an earlier input existed and this Save ends without a new one, chosen from
    # the state at the END of the Save: "could not be removed" only when the start removal failed and the folder is still
    # there, else that it was removed. `kind`: "failed" (an error or refusal), "failed_unnamed", "gate", "no_table".
    notifyInputRemoved <- function(kind) {
        if (!earlier) return(invisible(NULL))
        text <- if (removalFailed && dir.exists(inputFolder)) workflowSummaryInputNotRemovedText(inputFolder) else
            if (!file.exists(file.path(inputFolder, INTEGRATION_INPUT_MANIFEST))) workflowSummaryInputRemovedText(omicType, kind)
        if (!is.null(text)) notify(text, "warning", NULL)
        invisible(text)
    }
    # Every failure ends here, so that the page can say what this Save left on disk (`integration_note`).
    endFailed <- function(error, removed = NULL) {
        half <- NULL
        if (!is.null(making)) {
            if (file.exists(making) && !file.remove(making)) {
                half <- sprintf("A half-written file could not be removed: %s. Do not use it.", making)
            } else finished()
        }
        note <- c(half, olderText())
        for (text in note) notify(text, "warning", NULL)
        error$integration_note <- c(removed, note)
        failed(error)
    }
    summaryFailed <- function(error) {
        catFn("SESSION SUMMARY ERROR:", conditionMessage(error), "\n")
        # KIT-207: the head is not the normalisation's result. Refused before anything was written: no fallback file, no
        # "saved with warnings"; the omic's earlier integration input was removed at the start of the Save (SD-5 (b), K061-3;
        # KIT-228) and the user is told.
        # KIT-212 (VAL-172 (1)): the DA shown was run on another table; refused the same way.
        if (inherits(error, c("omic_norm_correlation_input_stale", "workflow_summary_da_stale"))) {
            notify(workflowSummarySaveFailureText(error), "error", NULL)
            endFailed(error, notifyInputRemoved("failed"))
            return(invisible(NULL))
        }
        # KIT-052 (KIT-134 run 44379470655): a file the save could not write (the session archive's, on Windows with long
        # paths disabled) is named to the user, not only logged; the copy and the report stay refused until it is written.
        # KIT-052, KIT-206; KIT-207 (SD-4): a file the save could not write, or refused, is named to the user.
        named <- inherits(error, c("workflow_figure_unwritten", "prot_norm_correlation_input_stale", "workflow_export_dependency_missing",
            "integration_input_invalid", "workflow_summary_file_unwritten"))
        if (named) {
            notify(workflowSummarySaveFailureText(error), "error", NULL)
        }
        basicParamsFile <- file.path(paths$source_dir, "study_parameters.txt")
        if (!file.exists(basicParamsFile)) {
            writeLines(c("Study Parameters", "================", "", paste("Workflow Name:", label),
                paste("Description:", description), paste("Timestamp:", Sys.time()),
                paste("Error:", conditionMessage(error))), basicParamsFile)
        }
        # Not said when the settings file itself is what could not be written.
        if (!inherits(error, "workflow_summary_file_unwritten")) notify("Study parameters saved with warnings", "warning", 5)
        endFailed(error, notifyInputRemoved(if (named || reasonShown) "failed" else "failed_unnamed"))
        invisible(basicParamsFile)
    }
    tryCatch({
        # KIT-228 (VAL-201): the omic's earlier integration input is removed once, here, before anything is written: every
        # Save then either publishes a new input or leaves none, whatever ends it (a refusal, an error, the gate, a worker
        # failure whose class is lost, an interrupted Save). A removal that fails is named and the Save goes on.
        # Also a Save pressed again while the runner retries a failed publication (VAL-393, audit C01 and C02): the runner
        # reports a retry for ANY step of the omic with a publication pending, and a resumed request can be dropped as
        # superseded, so the input is removed here as on every Save; the retry path says so (below).
        # A loaded analysis that cannot have integration files leaves the earlier ones as they are.
        refusal <- omicsSummaryInputRefusal(workflowData, omicType)
        # G1-42: so does a session that never held a normalised table: the earlier file, of the same or of earlier data,
        # is kept.
        kept <- if (!is.null(inputFolder)) workflowSummaryKeptInput(workflowData, omicType, inputFolder)
        if (!is.null(kept)) {
            notify(conditionMessage(kept), "error", NULL)
            failed(kept)
            return(invisible(NULL))
        }
        if (!is.null(inputFolder) && is.null(refusal)) {
            earlier <- dir.exists(inputFolder)
            older <- workflowSummaryOlderInput(earlierDir, omicType)
            tryCatch(if (length(older)) removeIntegrationInput(inputFolder) else
                removeOmicIntegrationInput(earlierDir, omicType),
                error = function(e) notify(cli::ansi_strip(conditionMessage(e)), "warning", NULL))
            removalFailed <- dir.exists(inputFolder)
        }
        assertWorkflowSummaryHeadFinal(workflowData, omicType)
        assertWorkflowSummaryDaCurrent(workflowData, omicType, paths)
        state <- workflowSummaryFinalState(config, workflowData, omicType, catFn)
        # A settings file another program holds open is named; the raw error does not say which file it was.
        studyParamsFile <- tryCatch(createWorkflowArgsFn(workflow_name = label, description = description,
            source_dir_path = paths$source_dir, final_s4_object = state$finalS4Object, contrasts_tbl = state$contrastsTbl,
            workflow_data = workflowData,
            omic_type = omicType), error = function(e) {
            # Asked of the file itself, not of R's message, which is in the session's language.
            if (workflowSummaryFileWritable(file.path(paths$source_dir, "study_parameters.txt"))) stop(e)
            rlang::abort(sprintf(paste("the settings file study_parameters.txt in %s was not written. If it is open in",
                "another program, close it, then press 'Save Workflow Arguments' again."), paths$source_dir),
                class = "workflow_summary_file_unwritten")
        })
        # KIT-031: the analysis record, derived from the owner's head, beside study_parameters.txt.
        if (workflowSummaryRecords(config, workflowData)) {
            recordFile <- file.path(paths$source_dir, "analysis_record.json")
            tryCatch(writeAnalysisRecordFn(workflowData$state_manager, recordFile), error = function(e) {
                notify(paste("The analysis record (analysis_record.json) was not written:", conditionMessage(e)), "warning",
                    NULL)
            })
        }
        integrationDir <- paths$integration_dir %||% file.path(paths$base_dir, "integration")
        if (!dir.exists(integrationDir)) dir.create(integrationDir, recursive = TRUE, showWarnings = FALSE)
        filename <- config$integration$filename
        filename <- if (is.function(filename)) filename(workflowData, omicType, label) else
            if (grepl("%", filename, fixed = TRUE)) sprintf(filename, omicType, label) else filename
        object <- state$finalS4Object
        stateName <- state$dataStateUsed
        state <- NULL # KIT-075: the object leaves this frame once written
        startWorkflowSummaryIntegrationExport(config, workflowData, omicType, file.path(integrationDir, filename),
            stateName, object, notify = notify, saveRDSFn = saveRDSFn, refusal = refusal,
            beforeWrite = function(managed) {
                if (length(older)) {
                    older <<- workflowSummarySetOlderAside(older)
                    setAside <<- TRUE
                }
                path <- file.path(integrationDir, filename)
                if (!managed && identical(basename(filename), filename) && !file.exists(path)) {
                    making <<- path
                    file.create(workflowSummaryUnfinishedMark(path))
                }
            },
            failed = function(error) {
                reasonShown <<- TRUE # the managed step's own notice names the reason
                summaryFailed(error)
            },
            sourceDir = paths$source_dir, inputRemoved = earlier && !dir.exists(inputFolder), done = function(written) {
                finished()
                making <<- NULL
                # F108-03: a write the gate refused shows no "Saved Integration" notice. KIT-108 W4: a route writer's
                # notice is its own (proteomics': the native archive's, or the S4 RDS's).
                # A second press that only finishes an earlier publication removes what that one wrote and writes
                # nothing: it is said to be saved only when its manifest is there.
                present <- !isFALSE(written) && !is.null(inputFolder) &&
                    file.exists(file.path(inputFolder, INTEGRATION_INPUT_MANIFEST))
                # A file written with no input: another press cannot make one from the same table.
                alone <- !isFALSE(written) && !present && file.exists(file.path(integrationDir, filename))
                if (alone) writeLines(unname(tools::md5sum(file.path(integrationDir, filename))),
                    workflowSummaryNoInputMark(file.path(integrationDir, filename)))
                if (present) {
                    notify(if (is.character(written)) written else
                        workflowSummaryText(config, "integration_saved", "Saved the analysis file for combining with other omics."), "message", 5)
                }
                # KIT-228: no new input (the gate, a writer with no source, or a worker that wrote none): the earlier one
                # was removed at the start; a writer that reported TRUE is judged by its manifest.
                if (isFALSE(written)) notifyInputRemoved(if (isTRUE(attr(written, "gate"))) "gate" else "no_table") else
                    if (!file.exists(file.path(inputFolder %||% "", INTEGRATION_INPUT_MANIFEST))) notifyInputRemoved("no_table")
                notify("Study parameters saved successfully", "message", 5)
                note <- olderText()
                if (!is.null(note)) notify(note, "warning", NULL)
                # KIT-216 (SD-2, SD-4): a route writer's reason the session file was not refreshed, after the success.
                if (!is.null(attr(written, "notice_after"))) notify(attr(written, "notice_after"), "warning", NULL)
                # The page names a file only when this Save wrote it.
                done(list(studyParamsFile = studyParamsFile, integrationFile = if (!is.null(refusal))
                    paste("not written:", refusal, "Files from an earlier Save are unchanged.") else
                    if (present) filename else if (alone) paste0(filename, ". The Integration page cannot use it: no input ",
                        "for the integration could be made from the current table. Run the normalisation and the correlation ",
                        "filter (or its Skip) again, then press 'Save Workflow Arguments'.") else if (!isFALSE(written))
                    "not written. Press 'Save Workflow Arguments' once more." else
                    workflowSummaryText(config, "integration_not_written", "not written"), integrationWritten = present,
                    integrationNote = note))
            })
    }, error = summaryFailed)
}

#' The integration export: refused (with the group's message) while its required export is not accepted on the head;
#' else the omic's managed product on its runner (the worker's `computeWorkflowOmicsIntegrationExportAction`), else the
#' in-process writer (`integration$write`, or the final object's RDS).
#' @param stateName The final state's name (the managed product's).
#' @param object The final object (the in-process RDS's content).
#' @param done `function(written)`: `written` is FALSE when the gate refused the write (with the attribute `gate`, KIT-228:
#'   the Save's notice names the missing export), else TRUE, or a route writer's notice.
#' @param sourceDir The project's source directory, for a route writer (KIT-108 W4: proteomics' native archive).
#' @param beforeWrite `function(managed)`, called once it is certain that this Save goes on to write.
#' @param inputRemoved Whether this Save removed the omic's earlier integration input at its start (KIT-228).
#' @param refusal Why this analysis cannot have integration files (`omicsSummaryInputRefusal`), or NULL: nothing is
#'   written and the reason is shown after the Save.
#' @noRd
startWorkflowSummaryIntegrationExport <- function(config, workflowData, omicType, path, stateName, object, notify, done,
    failed, saveRDSFn = saveRDS, sourceDir = NULL, inputRemoved = FALSE, refusal = NULL,
    beforeWrite = function(managed) invisible(NULL)) {
    integration <- config$integration
    requires <- integration$requires
    # KIT-136: a requirement that depends on the session (transcriptomics: the RUVIII export only when RUV was applied).
    if (is.function(requires)) requires <- requires(workflowData)
    if (!is.null(requires) && is.null(workflowData$state_manager$.context$snapshot$exports[[requires]])) {
        notify(integration$missing_message, "warning", 10)
        return(done(structure(FALSE, gate = TRUE)))
    }
    if (!is.null(refusal)) {
        return(done(structure(FALSE, notice_after = paste("The files for combining with other omics were not written:",
            refusal, "Files from an earlier save are unchanged."))))
    }
    # KIT-082: the integration object is the whole state, so a managed session's worker writes it.
    runner <- if (!is.null(integration$operation)) workflowOmicsManagedActions(omicType)
    beforeWrite(!is.null(runner) && !is.null(stateName))
    if (!is.null(runner) && !is.null(stateName)) {
        # VAL-393: handed to a runner that is retrying a publication, this Save may only finish the earlier request, which
        # does not write the input again: said once.
        if (isTRUE(inputRemoved) && is.function(runner$retrying) && isTRUE(runner$retrying())) {
            notify(workflowSummaryInputRetryText(omicType), "warning", NULL)
        }
        runner$run(list(omicsManagedProduct(integration$operation, list(path = path, state_name = stateName),
            function(result) invisible(NULL))), done = function() done(TRUE), failed = failed)
        return(invisible(path))
    }
    write <- integration$write
    # KIT-108 W4: a route writer (proteomics' `protSummaryIntegrationWrite`) also takes the final object, the source
    # directory and the RDS writer, and returns the notice the save shows.
    route <- !is.null(write) && "sourceDir" %in% names(formals(write))
    notice <- if (route) write(workflowData, path, object = object, sourceDir = sourceDir, saveRDSFn = saveRDSFn) else
        if (is.null(write)) saveRDSFn(object, path) else write(workflowData, path)
    object <- NULL
    done(if (route) notice else TRUE)
}

#' Whether a file can be opened for writing; nothing is written and a file the check made is removed.
#' @param path The file.
#' @return TRUE or FALSE.
#' @noRd
workflowSummaryFileWritable <- function(path) {
    existed <- file.exists(path)
    closed <- function() FALSE
    writable <- tryCatch({
        close(file(path, "a"))
        TRUE
    }, error = function(e) closed(), warning = function(w) closed())
    if (writable && !existed) unlink(path.expand(as.character(path)), expand = FALSE)
    writable
}

#' Sentences of earlier report templates that are withdrawn because they were not taken from the analysis. A project's
#' own copy of a template that holds one is replaced by the current template (`workflowReportReplaceWithdrawn`).
#' @return Character vector of fixed sentences, none of which a current template holds.
#' @noRd
workflowReportWithdrawnSentences <- function() c(
    "Key findings from the GO enrichment analysis are summarised",
    "Upregulated processes included cellular stress response",
    # lipidomics and metabolomics: findings that were never filled in (spelled as the earlier templates spell it)
    "Key findings from the pathway enrichment analysis are summarized",
    # LFQ and TMT, DIA-NN, DIA with limpa: removals stated whether or not anything was removed
    "Duplicate protein entries were removed to prevent redundancy",
    "were identified and removed to ensure data quality",
    "Samples with fewer than {min_peptides_sample} peptides were removed to",
    # transcriptomics: a filter described whether or not it was applied
    "genes with zero variance across the samples were removed (`r")

#' Replace a project's report template that holds a withdrawn sentence by the packaged one. The earlier file is kept
#' under a name no file has.
#' @param templatePath The project's template. @param packageFile The packaged template. @param notify The page's notices.
#' @return TRUE when replaced, FALSE when nothing was to be replaced.
#' @noRd
workflowReportReplaceWithdrawn <- function(templatePath, packageFile, notify) {
    if (!file.exists(templatePath) || !nzchar(packageFile) || !file.exists(packageFile)) return(FALSE)
    text <- paste(readLines(templatePath, warn = FALSE), collapse = "\n")
    held <- vapply(workflowReportWithdrawnSentences(), grepl, logical(1), x = text, fixed = TRUE, useBytes = TRUE)
    if (!any(held)) return(FALSE)
    stem <- paste0(tools::file_path_sans_ext(templatePath), "_earlier")
    kept <- paste0(stem, ".rmd")
    number <- 1L
    while (file.exists(kept)) {
        number <- number + 1L
        kept <- paste0(stem, "_", number, ".rmd")
    }
    failed <- sprintf(paste("the report template %s holds withdrawn sentences and could not be replaced. Close it if it",
        "is open in another program, then press 'Generate Report' again."), templatePath)
    if (!file.rename(templatePath, kept)) rlang::abort(failed, class = "workflow_report_template_kept")
    if (!file.copy(packageFile, templatePath)) {
        file.rename(kept, templatePath)
        rlang::abort(failed, class = "workflow_report_template_kept")
    }
    notify(sprintf(paste("This project's report template held fixed sentences that did not come from your analysis, so",
        "the current template is used. Your earlier file is kept as %s in %s; if you had changed it, copy your changes",
        "into %s."), basename(kept), dirname(kept), basename(templatePath)), "warning", NULL)
    TRUE
}

#' Whether the project holds differential analysis result tables (the files the copy reads).
#' @param paths The omic's project folders.
#' @param omicType The omic.
#' @return TRUE or FALSE.
#' @noRd
workflowSummaryHasDaResults <- function(paths, omicType) {
    pattern <- if (identical(omicType, "transcriptomics")) "^de_results_.+[.]csv$" else "^(da|de)_.+_long_annot[.]xlsx$"
    length(list.files(paths$da_output_dir %||% character(), pattern = pattern)) > 0L
}

#' What a copy lacks because it was never made: no differential analysis, or no heat map (`Heatmap/` is written by 'Save
#' Heatmap', lipidomics' and metabolomics' `Heatmaps/` by the differential analysis; the copy takes both).
#' @param paths The omic's project folders.
#' @param omicType The omic.
#' @return One sentence, or NULL.
#' @noRd
workflowSummaryNotMadeText <- function(paths, omicType) {
    if (!workflowSummaryHasDaResults(paths, omicType)) {
        return("No differential analysis has been run, so the copy holds no differential results.")
    }
    folders <- switch(omicType, proteomics = , transcriptomics = "Heatmap", lipidomics = , metabolomics = c("Heatmaps", "Heatmap"), NULL)
    graphs <- paths$publication_graphs_dir
    if (is.null(folders) || is.null(graphs)) return(NULL)
    if (length(list.files(file.path(graphs, folders), recursive = TRUE))) return(NULL)
    "No heat map was saved, so the copy holds none."
}

#' How a contrasts table says that the design held no comparisons when the analysis compared every pair of groups.
#' @noRd
WORKFLOW_ALL_PAIRS_MARK <- "every pair of groups (the design was saved without comparisons)"

#' The comparisons of the current differential analysis (every omic), as it was run; marked when the run generated every
#' pair because the design held none. An analysis that does not record that is written without the mark.
#' @return A data frame (`contrasts`, `friendly_names`, `chosen_by` when generated), or NULL without an analysis.
#' @noRd
workflowDaComparisons <- function(workflowData) {
    manager <- workflowData$state_manager
    if (!usesWorkflowReferenceStates(manager)) return(NULL)
    manifest <- withWorkflowStateScope(manager, function() {
        reference <- manager$.context$snapshot$da_results
        if (isSavedWorkflowReference(reference)) resolveWorkflowStateValue(manager$.context, reference)
    })
    contrasts <- manifest$contrasts
    if (!NROW(contrasts)) return(NULL)
    # the RNA manifest holds each comparison as its entry, "name=expression"
    raw <- sub("^[^=]*=", "", as.character(contrasts$contrasts))
    table <- data.frame(contrasts = raw, friendly_names = as.character(contrasts$friendly_names %||% raw),
        stringsAsFactors = FALSE)
    if (isTRUE(manifest$comparisons_generated)) table$chosen_by <- WORKFLOW_ALL_PAIRS_MARK
    # only proteomics can run a design without comparisons
    if (identical(manifest$schema, "dia.da_results.v1")) attr(table, "proteomics") <- TRUE
    # asked for and not tested because the model cannot estimate it: still a comparison of this run. Only its shown name
    # is kept (with "(assay x)" where one assay of several left it out).
    refused <- c(manifest$not_estimable, manifest$model$not_estimable)
    if (length(refused)) attr(table, "not_estimable") <- unique(sub(" \\(assay [^)]*\\)$", "", vapply(refused,
        function(item) as.character(item$comparison)[[1L]], "")))
    table
}

#' A comparison as its expression alone, so that the design's and a run's forms of one comparison are equal: without
#' "name=", spaces and the "group" prefix of a coefficient.
#' @noRd
workflowComparisonKeys <- function(contrasts) {
    gsub("(^|[-+*/(])group", "\\1", gsub("\\s+", "", sub("^[^=]*=", "", as.character(contrasts))))
}

#' Whether the design's comparisons are other than those the run was asked for: one added, removed or edited, or a run
#' that generated every pair. A comparison the run could not estimate was asked for and is no change.
#' @param design The design's contrasts table; without rows, only a run that generated every pair is no change. @param analysed `workflowDaComparisons()`'s value.
#' @noRd
workflowComparisonsDiffer <- function(design, analysed) {
    if (!NROW(design)) return(is.null(analysed$chosen_by))
    if (!is.null(analysed$chosen_by)) return(TRUE)
    design <- normaliseProtDaContrastsTable(design)
    wanted <- workflowComparisonKeys(design$contrasts)
    tested <- workflowComparisonKeys(analysed$contrasts)
    refused <- attr(analysed, "not_estimable")
    !all(tested %in% wanted) || !all(wanted %in% tested | design$friendly_names %in% refused) ||
        !all(refused %in% design$friendly_names)
}

#' The table the copy writes, which lists only what the run tested: the design's own when its comparisons are those,
#' else the run's in the design's columns (a comparison both hold keeps its design row). Unlike the page
#' (`workflowComparisonsDiffer`: was it asked for), a comparison the run could not estimate is left out here.
#' @noRd
workflowAnalysedContrasts <- function(contrastsTbl, workflowData) {
    analysed <- workflowDaComparisons(workflowData)
    if (is.null(analysed)) return(contrastsTbl)
    attr(analysed, "not_estimable") <- NULL
    attr(analysed, "proteomics") <- NULL
    if (!NROW(contrastsTbl)) return(analysed)
    if (is.null(analysed$chosen_by) && setequal(
            workflowComparisonKeys(normaliseProtDaContrastsTable(contrastsTbl)$contrasts),
            workflowComparisonKeys(analysed$contrasts))) return(contrastsTbl)
    design <- as.data.frame(contrastsTbl, stringsAsFactors = FALSE)
    known <- normaliseProtDaContrastsTable(design)
    row <- match(paste(workflowComparisonKeys(analysed$contrasts), analysed$friendly_names),
        paste(workflowComparisonKeys(known$contrasts), known$friendly_names))
    columns <- union(names(design), names(analysed))
    written <- design[row, , drop = FALSE]
    for (column in setdiff(columns, names(design))) written[[column]] <- NA
    new <- is.na(row)
    for (column in names(analysed)) written[[column]][new] <- analysed[[column]][new]
    if ("full_format" %in% names(design)) {
        written$full_format[new] <- paste0(analysed$friendly_names[new], "=", analysed$contrasts[new])
    }
    if (!is.null(analysed$chosen_by)) written$chosen_by <- analysed$chosen_by
    rownames(written) <- NULL
    written[, columns, drop = FALSE]
}

#' The comparisons as the report's differential-analysis sentence names them, read from the copied contrasts table.
#' @param summaryDir The omic's results summary folder, or NULL.
#' @noRd
reportComparisonsText <- function(summaryDir) {
    path <- if (length(summaryDir)) file.path(summaryDir, "Study_report", "contrasts_tbl.tab") else ""
    table <- if (file.exists(path)) utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"chosen_by" %in% names(table) || !identical(table$chosen_by[[1L]], WORKFLOW_ALL_PAIRS_MARK)) {
        return("for the comparisons defined in the contrast table")
    }
    sprintf("for every pair of groups, because the design was saved without comparisons (%d comparison%s: %s)",
        nrow(table), if (nrow(table) == 1L) "" else "s", paste(table$friendly_names, collapse = ", "))
}

#' Whether the session holds no differential result. FALSE when that cannot be read, so that the copy then keeps the
#' table of comparisons.
#' @noRd
workflowSummaryNothingTested <- function(manager) {
    tryCatch(withWorkflowStateScope(manager, function() !isSavedWorkflowReference(manager$.context$snapshot$da_results)),
        error = function(error) FALSE)
}

#' Copy the results to the publication directory: the fallback `study_parameters.txt` when the parameters were not
#' saved; the contrasts and design from the bus, else the source directory's tables; the `project_dirs` global, assigned
#' only when absent (`copy$inherits`); the gate (`copy$gate`); the exported `copyToResultsSummary(..., force = TRUE)`;
#' its failures classified by `copy$required` (a required one stops the copy). A combined workbook that could not be
#' read into or saved (A108-04) is reported as `failed` for every omic, whatever `copy$required` names.
#' @param argsSaved Whether the parameters were saved.
#' @return `list(fallbackWritten, required, optional, failed, contrastsTbl, designMatrix, error)`; `error` is the
#'   failure's message, or NULL.
#' @noRd
copyWorkflowSummaryResults <- function(config, workflowData, projectDirs, omicType, label, description, argsSaved, notify,
    copyFn = copyToResultsSummary, catFn = cat) {
    paths <- projectDirs[[omicType]]
    # KIT-212 (VAL-172 (1), (5); E-4): refused first, before the fallback file, when the DA was run on another table or
    # the DA folders hold files no DA of this session made; nothing is written or copied. A catch-all at a press site, as
    # the Report's guard. KIT-243: then refused while the newest DA's publication has not completed (part D), and while the
    # last Save does not describe the current history and DA (VAL-212 (2)).
    refused <- tryCatch({
        assertWorkflowSummaryDaCurrent(workflowData, omicType, paths, files = TRUE)
        assertWorkflowDaPublicationComplete(paths)
        assertWorkflowSummarySaveCurrent(workflowData, paths)
    }, error = function(e) e)
    if (inherits(refused, "error")) {
        notify(paste("Copy error:", cli::ansi_strip(conditionMessage(refused))), "error", 10)
        logger::log_error(logger::skip_formatter(paste("Copy refused:", conditionMessage(refused))))
        return(c(list(fallbackWritten = FALSE, required = list(), optional = list(), failed = list(), contrastsTbl = NULL,
            designMatrix = NULL, error = conditionMessage(refused)), if (!is.null(refused$unmade)) list(unmade = refused$unmade)))
    }
    fallbackWritten <- FALSE
    tryCatch({
        contrastsTbl <- workflowData$contrasts_tbl
        designMatrix <- workflowData$design_matrix
        if (is.null(designMatrix) && file.exists(file.path(paths$source_dir, "design_matrix.tab"))) {
            designMatrix <- readr::read_tsv(file.path(paths$source_dir, "design_matrix.tab"), show_col_types = FALSE)
        }
        if (is.null(contrastsTbl) && file.exists(file.path(paths$source_dir, "contrasts_tbl.tab"))) {
            contrastsTbl <- readr::read_tsv(file.path(paths$source_dir, "contrasts_tbl.tab"), show_col_types = FALSE)
        }
        # After an analysis the table is what it compared, whatever the design holds now; before one, a design saved
        # without comparisons has no table.
        owned <- usesWorkflowReferenceStates(workflowData$state_manager)
        proteomics <- identical(omicType, "proteomics") && owned
        if (owned) contrastsTbl <- workflowAnalysedContrasts(contrastsTbl, workflowData)
        noComparisons <- owned && !NROW(contrastsTbl)
        if (identical(omicType, "proteomics")) {
            behind <- protSummaryEnsureSessionFile(workflowData, paths$source_dir)
            if (!is.null(behind)) notify(behind, "warning", NULL)
        }
        correlationPlot <- if (proteomics) protCorrelationFigureSource(workflowData$state_manager, paths)
        # G3-16: what the copy requires is looked for before anything is written, so a refusal writes nothing.
        lacking <- workflowSummaryMissingRequired(config$copy$required, paths, contrastsTbl, designMatrix, noComparisons,
            argsSaved)
        if (length(lacking)) stop(workflowSummaryMissingText(lacking))
        # After the session file: it then never holds this placeholder.
        basicParamsFile <- file.path(paths$source_dir, "study_parameters.txt")
        if (!isTRUE(argsSaved) && !file.exists(basicParamsFile)) {
            fallbackWritten <- tryCatch({
                writeLines(paste("Study Parameters", "================", "", paste("Workflow Name:", label),
                    paste("Description:", description), paste("Timestamp:", Sys.time()),
                    "Note: the settings are not listed here because 'Save Workflow Arguments' was not pressed.", sep = "\n"),
                    basicParamsFile)
                TRUE
            }, error = function(e) {
                logger::log_error(logger::skip_formatter(paste("Failed to create basic study_parameters.txt:", conditionMessage(e))))
                FALSE
            })
        }
        if (!is.null(config$copy$gate)) config$copy$gate()
        useWorkflowProjectDirs(config, projectDirs, catFn)
        # P-30 route B: the copy's workbook transients are freed by R but kept by the allocator, so its free pages are
        # returned once the copy has returned or failed. `copyToResultsSummary` itself is unchanged for notebook callers.
        # KIT-219 (VAL-187): only the files the current enrichment made are copied; NULL (a manager that is not a
        # reference-state session owner) leaves the copy as it was.
        enrichmentFiles <- workflowEnrichmentCurrentFiles(workflowData, omicType)
        # The list changes the copy only when the folder holds a file outside it; with none, the argument is left out and
        # the copy is the unchanged one (R2: the recorded copy calls of the W1 fixtures carry the argument list).
        unheld <- workflowEnrichmentUnheld(workflowData, omicType, paths$pathway_dir)
        if (!is.null(enrichmentFiles)) {
            enrichmentFiles <- setdiff(enrichmentFiles, unheld$other)
            onDisk <- if (isTRUE(dir.exists(paths$pathway_dir %||% ""))) list.files(paths$pathway_dir, recursive = TRUE)
            if (!length(setdiff(onDisk, enrichmentFiles))) enrichmentFiles <- NULL
        }
        # A report's settings in the publication folder that are of this analysis stay: the placeholder says less.
        ownReport <- if (!isTRUE(argsSaved)) workflowSummaryHeldReportSettings(workflowData$state_manager, paths)
        notMade <- c(workflowSummaryNotDue(workflowData, omicType), if (noComparisons && is.null(contrastsTbl)) "Contrasts Table")
        copy <- function(...) copyFn(omic_type = omicType, experiment_label = label, contrasts_tbl = contrastsTbl,
            design_matrix = designMatrix, force = TRUE, ...)
        earlierCopies <- workflowSummaryEarlierCopies(paths, omicType, label)
        failures <- tryCatch(do.call(copy, c(list(), if (!is.null(enrichmentFiles)) list(enrichment_files = enrichmentFiles),
            if (!is.null(correlationPlot)) list(correlation_plot = correlationPlot),
            if (length(notMade)) list(not_made = notMade))), finally = {
                reclaimWorkflowSummaryCopyMemory()
                if (!is.null(ownReport)) ownReport()
            })
        # Earlier results that could not be backed up or moved: nothing was copied, so the copy is refused.
        kept <- Filter(function(failure) is.list(failure) &&
            isTRUE(failure$type %in% c("backup_dir_creation", "backup_content_copy", "dir_clear_failure")),
            if (is.list(failures)) failures else list())
        if (length(kept)) stop(kept[[1L]]$error)
        failures <- workflowSummaryDueFailures(failures, workflowData, omicType)
        # Before an analysis no comparison has been tested, so the copy holds no table of them; the report and a session
        # load do not read it then.
        if (owned && workflowSummaryNothingTested(workflowData$state_manager)) {
            unlink(path.expand(file.path(paths$results_summary_dir, "Study_report", "contrasts_tbl.tab")), expand = FALSE)
        }
        # Before an analysis a design without comparisons has no contrasts table to lack.
        if (noComparisons && is.null(contrastsTbl) && is.list(failures)) failures <- Filter(function(failure)
            !identical(failure$display_name, "Contrasts Table"), failures)
        required <- list()
        optional <- list()
        failed <- list()
        notCurrent <- NULL
        if (is.list(failures) && length(failures) > 0L) {
            # The record of the enrichment files left out is not a failure: it is taken out before the classification.
            left <- vapply(failures, function(failure) is.list(failure) && identical(failure$type, "enrichment_not_current"),
                logical(1))
            if (any(left)) notCurrent <- failures[left][[1L]]
            failures <- failures[!left]
        }
        if (is.list(failures) && length(failures) > 0L) {
            workbook <- vapply(failures, workflowSummaryIsWorkbookFailure, logical(1))
            failed <- failures[workbook]
            failures <- failures[!workbook]
        }
        # A project without the figure's note: the page says why the figure is left out, not to filter again.
        if (!is.null(correlationPlot) && is.list(failures)) failures <- lapply(failures, function(failure) {
            if (identical(failure$display_name, "Correlation Filtered Plots") &&
                    isTRUE(startsWith(as.character(failure$error)[1L], "Source file not found"))) {
                failure$unrecorded_in <- protCorrelationFigureUnrecorded(workflowData$state_manager, paths)
            }
            failure
        })
        if (!is.null(config$copy$required) && length(failures) > 0L && !isTRUE(failures)) {
            isRequired <- vapply(failures, function(failure) {
                !is.null(failure$display_name) && failure$display_name %in% config$copy$required
            }, logical(1))
            required <- failures[isRequired]
            optional <- failures[!isRequired]
        }
        # An enrichment whose tables are not in the project is not copied: named, and noted for the report.
        unheld <- unheld$missing
        tables <- file.path(paths$results_summary_dir %||% "", "Publication_tables")
        if (dir.exists(tables)) {
            note <- file.path(tables, reportEnrichmentNotHeldName(omicType))
            if (length(unheld)) writeLines(unheld, note) else if (file.exists(note)) unlink(path.expand(note), expand = FALSE)
        }
        if (length(unheld)) optional <- c(optional, list(list(type = "enrichment_missing",
            display_name = sprintf("Enrichment results (%s)", paste(unheld, collapse = ", ")), missing_files = unheld)))
        optional <- c(optional, workflowSummaryEarlierFigures(paths, omicType))
        if (length(required) > 0L) {
            stop(sprintf(paste("The copy is incomplete: %s could not be copied. Check the design on the Design step, press",
                "'Save Workflow Arguments', then 'Copy to Publication Directory' again."),
                paste(vapply(required, function(failure) failure$display_name, character(1)), collapse = ", ")))
        }
        # KIT-219: what was left out of the enrichment files, stated after the notice (T1, T1b).
        left <- if (!is.null(notCurrent)) paste0(" ", workflowEnrichmentNotCopiedText(notCurrent, omicType))
        if (length(failed) > 0L) {
            notify(paste0("The copy is incomplete: the combined results workbook failed: ",
                workflowSummaryWorkbookFailureText(failed),
                if (length(optional) > 0L) paste0(". ", omicSummaryNotCopiedText(optional)), left), "error", 10)
            logger::log_error(logger::skip_formatter(paste("Combined results workbook failed:",
                workflowSummaryWorkbookFailureText(failed))))
        } else if (!is.null(notCurrent)) {
            notify(paste0(if (length(optional) > 0L) paste("The copy is incomplete.", omicSummaryNotCopiedText(optional)) else
                "Publication files copied.", left), "warning", 10)
        } else if (length(optional) > 0L) {
            notify(paste("The copy is incomplete.", omicSummaryNotCopiedText(optional)), "warning", 10)
        } else {
            notify("Publication files copied", "message", 5)
        }
        # G3-15: an earlier copy that this one moved to its backup folder
        earlier <- setdiff(workflowSummaryEarlierCopies(paths, omicType, label), earlierCopies)
        c(list(fallbackWritten = fallbackWritten, required = required, optional = optional, failed = failed,
            contrastsTbl = contrastsTbl, designMatrix = designMatrix, error = NULL),
            if (length(earlier)) list(earlier = earlier[[1L]]))
    }, error = function(e) {
        notify(paste("Copy error:", conditionMessage(e)), "error", 10)
        logger::log_error(logger::skip_formatter(paste("Failed to copy files:", conditionMessage(e))))
        list(fallbackWritten = fallbackWritten, required = list(), optional = list(), failed = list(), contrastsTbl = NULL,
            designMatrix = NULL, error = conditionMessage(e))
    })
}

#' The backup folders `copyToResultsSummary` has moved earlier copies of this omic and label into.
#' @noRd
workflowSummaryEarlierCopies <- function(paths, omicType, label) {
    if (is.null(paths$results_summary_dir)) return(character())
    folders <- list.dirs(dirname(paths$results_summary_dir), recursive = FALSE)
    folders[startsWith(basename(folders), paste0(omicType, "_", label, "_backup_"))]
}

#' Which required artifacts `copyToResultsSummary` would find nowhere: not passed to it, not among the tables it reads
#' in their place, and (the settings) not written before the copy.
#' @param required `config$copy$required`, or NULL.
#' @return The missing artifacts' display names.
#' @noRd
workflowSummaryMissingRequired <- function(required, paths, contrastsTbl, designMatrix, noComparisons, argsSaved) {
    there <- function(...) any(file.exists(file.path(paths$source_dir, c(...))))
    found <- c(
        "Contrasts Table" = !is.null(contrastsTbl) || noComparisons || there("contrast_strings.tab", "contrasts.tab") ||
            exists("contrasts_tbl", envir = .GlobalEnv),
        "Design Matrix" = !is.null(designMatrix) || exists("design_matrix", envir = .GlobalEnv),
        "Study Parameters" = !isTRUE(argsSaved) || there("study_parameters.txt"))
    intersect(as.character(required), names(found)[!found])
}

#' The refusal of a copy that lacks required artifacts: one sentence names them, one says what to do (DRAFT wording).
#' @noRd
workflowSummaryMissingText <- function(lacking) {
    named <- c("Contrasts Table" = "the comparisons", "Design Matrix" = "the design matrix",
        "Study Parameters" = "the saved settings (study_parameters.txt)")[lacking]
    named <- if (length(named) > 1L) paste(paste(utils::head(named, -1L), collapse = ", "), "and", utils::tail(named, 1L)) else
        named
    step <- c(if (any(c("Contrasts Table", "Design Matrix") %in% lacking)) "save the design on the Design page",
        if ("Study Parameters" %in% lacking) "press 'Save Workflow Arguments'")
    sprintf("Nothing was copied, because %s %s missing. To copy, %s, then press 'Copy to Publication Directory' again.",
        unname(named), if (identical(as.character(lacking), "Design Matrix")) "is" else "are", paste(step, collapse = ", "))
}

#' The files the analysis never asked for: the transcriptomics RUVIII before-and-after figure is made by the RUVIII
#' export, so it is missing only when that export of a RUV-corrected analysis was run.
#' @return Display-name prefixes of `copyToResultsSummary`'s files; none for another omic.
#' @noRd
workflowSummaryNotDue <- function(workflowData, omicType) {
    manager <- workflowData$state_manager
    if (!identical(omicType, "transcriptomics") || !usesWorkflowReferenceStates(manager)) return(character(0))
    requires <- trxSummaryIntegrationRequires(workflowData)
    export <- if (!is.null(requires)) manager$.context$snapshot$exports[[requires]]
    if (!is.null(export) && workflowRecordExportIsCurrent(manager$.context$snapshot, export)) return(character(0))
    "RUVIII Before and After"
}

#' The copy's failures without the files that were never due (`workflowSummaryNotDue`).
#' @noRd
workflowSummaryDueFailures <- function(failures, workflowData, omicType) {
    notDue <- workflowSummaryNotDue(workflowData, omicType)
    if (!length(notDue) || !is.list(failures)) return(failures)
    Filter(function(failure) !any(startsWith(as.character(failure$display_name %||% "")[1L], notDue)), failures)
}

#' The filtering grid figures of earlier app runs that the copy leaves out. It takes the grids of this run's time folder
#' only, and the project does not record which analysis an older grid belongs to, so they are named and not copied.
#' Lipids and metabolites only: no other omic's copy takes grids from the time folder.
#' @param paths `project_dirs[[omicType]]` (`qc_dir`, `time_dir`).
#' @param omicType The omic.
#' @return No record, or a list holding one `earlier_run_figures` record (`files`, `display_name`).
#' @noRd
workflowSummaryEarlierFigures <- function(paths, omicType) {
    if (!omicType %in% c("lipidomics", "metabolomics") || !length(paths$qc_dir) || !length(paths$time_dir)) {
        return(list())
    }
    grids <- function(folders) list.files(folders, pattern = "_combined_plots\\.png$", full.names = TRUE)
    older <- sort(list.dirs(paths$qc_dir, recursive = FALSE))
    older <- older[basename(older) != basename(paths$time_dir)]
    files <- grids(older)
    files <- files[!basename(files) %in% basename(grids(paths$time_dir))]
    if (!length(files)) return(list())
    list(list(type = "earlier_run_figures", files = files, display_name = "Figures of an earlier run"))
}

#' Whether one of the copy's failure records concerns a combined results workbook (A108-04): a DA or enrichment table
#' that could not be read into it, or a workbook that could not be saved (`copyToResultsSummary`'s `da_excel_read`,
#' `enrichment_tsv_read` and `workbook_save` records).
#' @param failure One element of `copyToResultsSummary`'s return value.
#' @return TRUE or FALSE.
#' @noRd
workflowSummaryIsWorkbookFailure <- function(failure) {
    is.list(failure) && isTRUE(failure$type %in% c("workbook_save", "da_excel_read", "enrichment_tsv_read"))
}

#' The workbook failures as one line: each file's name and its error.
#' @param failed The copy's workbook failure records.
#' @return A string.
#' @noRd
workflowSummaryWorkbookFailureText <- function(failed) {
    paste(vapply(failed, function(failure) {
        file <- failure$path %||% failure$source %||% "?"
        folder <- if (!identical(dirname(file), ".")) paste(" in", dirname(file)) else ""
        sprintf("%s%s (%s)", basename(file), folder, failure$error %||% "failed")
    }, character(1)), collapse = "; ")
}

#' Return the allocator's free pages to the system after the publication copy (P-30 route B): the package's
#' `reclaimWorkflowMemory()` (a full collection, then glibc's `malloc_trim(0)`; the collection alone elsewhere). Optional: a
#' failure is logged and the copy's outcome stands.
#' @return The reclaim's status list, invisibly.
#' @noRd
reclaimWorkflowSummaryCopyMemory <- function() {
    invisible(tryCatch(reclaimWorkflowMemory(), workflow_reclaim_error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("Optional memory reclamation failed:", conditionMessage(error))))
        list(status = "failed")
    }))
}

#' The global `project_dirs`, which the copy and the report templates read, set to this project's folders at every
#' press: it can be left over from before an omic was added, or from an earlier project of this R session.
#' @param config The omic's summary configuration (`copy$inherits` as in the lookup it replaces).
#' @param projectDirs The current project's folders by omic.
#' @return NULL invisibly.
#' @noRd
useWorkflowProjectDirs <- function(config, projectDirs, catFn = cat) {
    if (!identical(get0("project_dirs", envir = .GlobalEnv, inherits = config$copy$inherits), projectDirs)) {
        catFn("SESSION SUMMARY: Setting project_dirs in global environment\n")
        assign("project_dirs", projectDirs, envir = .GlobalEnv)
    }
    invisible(NULL)
}

#' Generate the report: the template (`report$template`, a file name or the route's resolver), ensured in the project's
#' `scripts/<omic>/` (copied from the package's `reports/<dir>/`, else downloaded from GitHub), then the exported
#' `RenderReport`, then the analysis record bundle (before or after the success notice, `report$record_after_success`).
#' A failed template retrieval stops the report unless `report$render_after_failed_template`.
#' @param progress `function(value, detail)`.
#' @param within `function(message, code)`: runs the report under the frame's progress display.
#' @return `list(path, template, templateSource, bundleError)`; `path` is the rendered report, or NULL.
#' @noRd
renderWorkflowSummaryReport <- function(config, workflowData, projectDirs, omicType, label, notify, progress,
    within = function(message, code) code, renderFn = RenderReport, exportRecordFn = exportWorkflowAnalysisRecordBundle,
    downloadFileFn = utils::download.file, catFn = cat, description = "") {
    paths <- projectDirs[[omicType]]
    if (!omicType %in% names(projectDirs) || is.null(paths$base_dir)) {
        notify("Error: Project directories not properly initialised", "error", 10)
        return(invisible(list(path = NULL, template = NULL, templateSource = NULL, bundleError = NULL)))
    }
    # KIT-207 (SD-2 (b)): refused, before the template is looked up, when the head is not the normalisation's result.
    # Recorded divergence: a catch-all at a press site (as KIT-194 A05), over conventions/R.md's specific conditions, so
    # that an unexpected error of the guard's reads is shown rather than escaping the observer.
    # KIT-212 (VAL-172 (1), (5)): then refused when the DA was run on another table or the DA folders hold files no DA of
    # this session made. KIT-243: then while the newest DA's publication has not completed, and while the last Save does
    # not describe the current history and DA.
    refused <- tryCatch({
        assertWorkflowSummaryHeadFinal(workflowData, omicType)
        assertWorkflowSummaryDaCurrent(workflowData, omicType, paths, files = TRUE)
        assertWorkflowDaPublicationComplete(paths)
        assertWorkflowSummarySaveCurrent(workflowData, paths)
        assertWorkflowSummaryEnrichmentCurrent(workflowData, omicType, paths)
    }, error = function(e) e)
    if (inherits(refused, "error")) {
        logger::log_error(logger::skip_formatter(paste("Report refused:", conditionMessage(refused))))
        notify(paste("Report generation failed:", cli::ansi_strip(conditionMessage(refused))), "error", 15)
        return(invisible(c(list(path = NULL, template = NULL, templateSource = NULL, bundleError = NULL),
            if (!is.null(refused$unmade)) list(unmade = refused$unmade))))
    }
    report <- config$report
    useWorkflowProjectDirs(config, projectDirs, catFn)
    within("Generating report...", {
        # KIT-108 W4: proteomics shows the route's detection first; its resolver returns the template with the route's
        # details (`templateFilename`).
        detect <- workflowSummaryText(config, "progress_detect", NA_character_)
        if (!is.na(detect)) progress(0.1, detect)
        template <- if (is.function(report$template)) report$template(workflowData) else report$template
        if (is.list(template)) template <- template$templateFilename
        catFn(sprintf("REPORT: Selected template: %s\n", template))
        templatePath <- file.path(paths$base_dir, "scripts", omicType, template)
        templateSource <- "existing"
        # the report is rendered beside its template, which a folder that takes no new file does not allow
        if (dir.exists(dirname(templatePath)) && !workflowSummaryFolderWritable(dirname(templatePath))) {
            notify(paste0("The report was not made: the folder ", dirname(templatePath), " cannot be written to. ",
                "Give your account write access to it, then press 'Generate Report' again."), "error", NULL)
            return(list(path = NULL, template = template, templateSource = NULL, bundleError = NULL))
        }
        replaced <- tryCatch(workflowReportReplaceWithdrawn(templatePath,
            system.file("reports", report$dir, template, package = "MultiScholaR"), notify),
            workflow_report_template_kept = function(e) e)
        if (inherits(replaced, "error")) {
            notify(paste("Report generation failed:", cli::ansi_strip(conditionMessage(replaced))), "error", 15)
            return(list(path = NULL, template = template, templateSource = NULL, bundleError = NULL))
        }
        if (replaced) templateSource <- "package"
        missing <- !file.exists(templatePath)
        if (missing || isTRUE(report$checking_progress_always)) {
            progress(0.2, paste("Checking for", template, "template..."))
        }
        if (missing) {
            dir.create(dirname(templatePath), recursive = TRUE, showWarnings = FALSE)
            templateSource <- tryCatch({
                packageFile <- system.file("reports", report$dir, template, package = "MultiScholaR")
                if (file.exists(packageFile) && packageFile != "") {
                    file.copy(packageFile, templatePath)
                    notify(paste("A copy of the", template, "report template was added to your project."), "message", 5)
                    "package"
                } else {
                    url <- paste0("https://raw.githubusercontent.com/APAF-bioinformatics/MultiScholaR/main/inst/reports/",
                        report$dir, "/", template)
                    downloadFileFn(url, destfile = templatePath, quiet = TRUE)
                    notify(paste(template, "template downloaded"), "message", 5)
                    "github"
                }
            }, error = function(e) {
                notify(paste("Template retrieval failed:", conditionMessage(e)), "error", 10)
                NULL
            })
        }
        if (missing && is.null(templateSource) && !isTRUE(report$render_after_failed_template)) {
            list(path = NULL, template = template, templateSource = NULL, bundleError = NULL)
        } else {
            # a report another program holds open cannot be replaced: said before the long rendering, not after it
            target <- workflowSummaryReportFile(paths, omicType, label, template)
            if (!is.null(target) && file.exists(target) && !workflowSummaryFileWritable(target)) {
                notify(workflowSummaryReportHeldText(target), "error", NULL)
                return(list(path = NULL, template = template, templateSource = templateSource, bundleError = NULL))
            }
            progress(0.5, "Rendering report...")
            done <- workflowSummaryReportSettings(config, workflowData, paths, omicType, label, description, catFn = catFn,
                notify = notify)
            if (is.null(done)) {
                return(list(path = NULL, template = template, templateSource = templateSource, bundleError = NULL))
            }
            on.exit(done(), add = TRUE)
            # asked once the record the report will read is in place
            behind <- tryCatch(assertWorkflowDesignFilesNotRead(workflowData, paths, omicType), error = function(e) e)
            if (inherits(behind, "error")) {
                logger::log_error(logger::skip_formatter(paste("Report refused:", conditionMessage(behind))))
                notify(paste("Report generation failed:", cli::ansi_strip(conditionMessage(behind))), "error", 15)
                return(list(path = NULL, template = template, templateSource = templateSource, bundleError = NULL))
            }
            workflowSummaryRenderReport(config, workflowData, paths, omicType, label, template, templateSource, notify,
                progress, renderFn, exportRecordFn, noRecord = isTRUE(attr(done, "noRecord")))
        }
    })
}

#' The reports state the design and the comparisons from the analysis record, and read the project's design files only
#' where the record does not hold one of them (`ReportRecordFacts`, source "file"). A report that would read them while
#' they are behind the session is refused (DRAFT wording). The transcriptomics report reads neither file.
#' @return TRUE, invisibly; otherwise a condition of class `workflow_design_files_behind`.
#' @noRd
assertWorkflowDesignFilesNotRead <- function(workflowData, paths, omicType) {
    if (identical(omicType, "transcriptomics") ||
            !omicsDesignFilesAreBehind(workflowData$state_manager)) {
        return(invisible(TRUE))
    }
    path <- file.path(paths$source_dir, "analysis_record.json")
    record <- if (file.exists(path)) tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL)
    if (!length(record$design$rows) || !length(record$analyses$differential_abundance$contrasts)) {
        rlang::abort(paste("This project's design files were not updated, and this report would have to read them,",
            "because the analysis record does not hold both the design and the comparisons. Press Save on the Design",
            "page, then generate the report again."), class = "workflow_design_files_behind")
    }
    invisible(TRUE)
}

#' The Word file `RenderReport` writes for a template, or NULL without a results folder.
#' @noRd
workflowSummaryReportFile <- function(paths, omicType, label, template) {
    if (is.null(paths$results_summary_dir)) return(NULL)
    file.path(paths$results_summary_dir, paste0(tools::file_path_sans_ext(template), "_", omicType, "_", label, ".docx"))
}

#' DRAFT WORDING FOR THE OWNER.
#' @noRd
workflowSummaryReportHeldText <- function(target) sprintf(paste("Report generation failed: %s could not be written.",
    "It is probably open in another program, such as Word. Close it, then press 'Generate Report' again."), target)

#' The settings and the analysis record of the current analysis for a report made without "Save Workflow Arguments". After
#' the report the record is removed again, so that it does not count as a Save, and the settings file in the source folder
#' is put back as it was (or removed, when there was none), so that a later copy does not publish the settings of an
#' earlier analysis; the publication folder keeps the report's copy. When the settings could not be written, the page
#' says so and no report is made: it would be made without the current settings. When only the analysis record could not
#' be made, the report is made without it: the marker `.report_without_record` tells the templates, and the returned
#' function carries the attribute `noRecord`.
#' @return A function that removes what was only there for the report, or NULL when the report must not be made.
#' @noRd
workflowSummaryReportSettings <- function(config, workflowData, paths, omicType, label, description,
    createFn = createWorkflowArgsFromConfig, recordFn = writeWorkflowAnalysisRecord, catFn = cat,
    notify = function(...) NULL) {
    nothing <- function() invisible(NULL)
    manager <- workflowData$state_manager
    # a marker left by a report during which R stopped does not speak for this one
    if (!is.null(paths$source_dir)) unlink(path.expand(as.character(file.path(paths$source_dir, ".report_without_record"))), expand = FALSE)
    if (!usesWorkflowReferenceStates(manager) || is.null(paths$source_dir)) return(nothing)
    record <- file.path(paths$source_dir, "analysis_record.json")
    # A record here is a Save's, and the guards above have accepted it as current.
    if (file.exists(record)) return(nothing)
    own <- file.path(paths$source_dir, "study_parameters.txt")
    earlier <- if (file.exists(own)) tempfile("study-parameters-")
    if (!is.null(earlier) && !file.copy(own, earlier, copy.date = TRUE)) earlier <- NA_character_
    written <- FALSE
    noRecord <- FALSE
    marker <- file.path(paths$source_dir, ".report_without_record")
    tryCatch({
        state <- workflowSummaryFinalState(config, workflowData, omicType, catFn)
        settings <- createFn(workflow_name = label, description = description, source_dir_path = paths$source_dir,
            final_s4_object = state$finalS4Object, contrasts_tbl = state$contrastsTbl, workflow_data = workflowData,
            omic_type = omicType)
        if (workflowSummaryRecords(config, workflowData)) {
            tryCatch(recordFn(manager, record), error = function(e) {
                logger::log_warn(logger::skip_formatter(paste("The analysis record for the report was not made:",
                    cli::ansi_strip(conditionMessage(e)))))
                unlink(path.expand(as.character(record)), expand = FALSE) # a part-written record is not a record
                noRecord <<- TRUE
                file.create(marker)
            })
        }
        written <- TRUE
        # The copy of the settings in the publication folder is the one of the report.
        copied <- paths$study_report_dir %||% file.path(paths$results_summary_dir %||% "", "Study_report")
        if (is.character(settings) && file.exists(settings) && dir.exists(copied)) {
            if (isTRUE(file.copy(settings, file.path(copied, "study_parameters.txt"), overwrite = TRUE))) {
                workflowSummaryNoteReportSettings(manager, paths$source_dir, file.path(copied, "study_parameters.txt"))
            } else {
                notify(paste0("The copy of study_parameters.txt in ", copied, " could not be replaced and still holds ",
                    "earlier settings. If it is open in another program, close it and make the report again."),
                    "warning", NULL)
            }
        }
    }, error = function(e) {
        logger::log_warn(logger::skip_formatter(paste("Settings for the report not written:",
            cli::ansi_strip(conditionMessage(e)))))
    })
    restore <- function() {
        unlink(path.expand(as.character(c(record, marker))), expand = FALSE)
        if (is.null(earlier)) {
            unlink(path.expand(as.character(own)), expand = FALSE)
        } else if (!is.na(earlier)) {
            if (!identical(unname(tools::md5sum(earlier)), unname(tools::md5sum(own)))) {
                suppressWarnings(file.copy(earlier, own, overwrite = TRUE, copy.date = TRUE))
            }
            unlink(path.expand(as.character(earlier)), expand = FALSE)
        }
        invisible(NULL)
    }
    if (written && (!file.exists(own) || workflowSummaryFileWritable(own))) {
        if (noRecord) attr(restore, "noRecord") <- TRUE
        return(restore)
    }
    restore()
    # R's message is in the session's language: the file itself is asked whether it can be written. The message itself
    # is in the log.
    notify(paste("The report was not made:", if (!workflowSummaryFileWritable(own)) {
        paste0("the settings file study_parameters.txt in ", paths$source_dir, " could not be written. If it is open ",
            "in another program, close it and make the report again.")
    } else {
        paste("the current settings could not be written.", workflowSummaryFailureHint())
    }), "error", NULL)
    NULL
}

#' The line a report made without its analysis record carries at its top, and the page shows. DRAFT WORDING FOR THE OWNER.
#' @noRd
workflowSummaryNoRecordText <- function() paste("This report was made without the analysis record, because the record",
    "could not be made. Some settings are given as not recorded: check them against study_parameters.txt.")

#' Whether a new file can be written in a folder (a test file, removed at once).
#' @noRd
workflowSummaryFolderWritable <- function(folder) {
    probe <- tempfile(".write-test-", tmpdir = folder)
    written <- suppressWarnings(file.create(probe))
    if (written) unlink(path.expand(as.character(probe)), expand = FALSE)
    written
}

#' Put one bold line at the top of a Word report. Whatever the template, also a project's own copy of an older one.
#' @param path The report. @param note The line.
#' @return TRUE when added; FALSE for a file that is not a Word report.
#' @noRd
workflowSummaryAddReportNote <- function(path, note) {
    if (!grepl("[.]docx$", path, ignore.case = TRUE)) return(FALSE)
    folder <- tempfile("report-note-")
    on.exit(unlink(path.expand(as.character(folder)), recursive = TRUE, expand = FALSE), add = TRUE)
    utils::unzip(path, exdir = folder)
    part <- file.path(folder, "word", "document.xml")
    if (!file.exists(part)) return(FALSE)
    text <- paste(readLines(part, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    escaped <- gsub("<", "&lt;", gsub("&", "&amp;", note, fixed = TRUE), fixed = TRUE)
    paragraph <- paste0('<w:p><w:r><w:rPr><w:b/></w:rPr><w:t xml:space="preserve">', escaped, "</w:t></w:r></w:p>")
    added <- sub("(<w:body>)", paste0("\\1", paragraph), text)
    if (identical(added, text)) return(FALSE)
    writeLines(enc2utf8(added), part, useBytes = TRUE)
    # written beside the report and then put in its place, so a failed write leaves the report whole
    whole <- tempfile(".report-note-", tmpdir = dirname(normalizePath(path)), fileext = ".docx")
    on.exit(unlink(path.expand(as.character(whole)), expand = FALSE), add = TRUE)
    zip::zip(whole, list.files(folder, recursive = TRUE, all.files = TRUE), root = folder)
    file.rename(whole, path)
}

#' Note which analysis the settings a report put in the publication folder belong to.
#' @noRd
workflowSummaryNoteReportSettings <- function(manager, sourceDir, published) {
    tryCatch(jsonlite::write_json(list(md5 = unname(tools::md5sum(published)),
        identity = workflowSummaryCurrentIdentity(manager)), file.path(sourceDir, ".report_settings.json"),
        auto_unbox = TRUE, digits = I(17), null = "null"), error = function(e) logger::log_warn(logger::skip_formatter(
            paste("The report's settings could not be noted:", conditionMessage(e)))))
}

#' The current analysis as `workflowSummarySaveStatus` compares it.
#' @noRd
workflowSummaryCurrentIdentity <- function(manager) workflowSummarySaveIdentity(withWorkflowStateScope(manager,
    function() buildWorkflowAnalysisRecord(manager)))

#' A report's settings held in the publication folder for the current analysis.
#' @return A function that puts them back after a copy, or NULL when the folder holds none of this analysis.
#' @noRd
workflowSummaryHeldReportSettings <- function(manager, paths) {
    if (!usesWorkflowReferenceStates(manager) || is.null(paths$source_dir)) return(NULL)
    note <- file.path(paths$source_dir, ".report_settings.json")
    published <- file.path(paths$study_report_dir %||% file.path(paths$results_summary_dir %||% "", "Study_report"),
        "study_parameters.txt")
    if (!file.exists(note) || !file.exists(published)) return(NULL)
    same <- tryCatch({
        noted <- jsonlite::read_json(note, simplifyVector = FALSE)
        identical(noted$md5, unname(tools::md5sum(published))) && identical(workflowSummarySaveIdentity(list(
            steps = noted$identity$steps, analyses = list(differential_abundance = noted$identity$differential_abundance))),
            workflowSummaryCurrentIdentity(manager))
    }, error = function(e) FALSE)
    if (!same) return(NULL)
    held <- readBin(published, "raw", file.size(published))
    function() {
        dir.create(dirname(published), recursive = TRUE, showWarnings = FALSE)
        # A file another program holds cannot be put back: the copy's own list of files not copied says so.
        tryCatch(suppressWarnings(writeBin(held, published)), error = function(e) logger::log_warn(logger::skip_formatter(
            paste("The report's settings could not be put back in the publication folder:", conditionMessage(e)))))
    }
}

#' Whether a rendered report holds the note a template writes in place of a part that failed.
#' @param path The report (Word).
#' @return TRUE or FALSE (FALSE for a file that cannot be read as a Word file).
#' @noRd
workflowSummaryReportHasError <- function(path) {
    if (!grepl("[.]docx$", path, ignore.case = TRUE)) return(FALSE)
    text <- tryCatch({
        connection <- unz(path, "word/document.xml")
        on.exit(close(connection), add = TRUE)
        paste(readLines(connection, warn = FALSE, encoding = "UTF-8"), collapse = "")
    }, error = function(e) "", warning = function(w) "")
    grepl("Error running Main function", gsub("<[^>]+>", "", text), fixed = TRUE)
}

#' The render and the record bundle (`renderWorkflowSummaryReport`'s second half).
#' @noRd
workflowSummaryRenderReport <- function(config, workflowData, paths, omicType, label, template, templateSource, notify,
    progress, renderFn, exportRecordFn, noRecord = FALSE) {
    bundleError <- NULL
    # the templates render in this R session
    if (noRecord) {
        old <- options(MultiScholaR.report_without_record = paths$source_dir)
        on.exit(options(old), add = TRUE)
    }
    exportBundle <- function() {
        # Without a record there is nothing to export; the report says so itself.
        if (noRecord || !workflowSummaryRecords(config, workflowData)) return(invisible(NULL))
        # KIT-031: the analysis record bundle (JSON, Word, Excel) beside the report; a failure is shown and leaves the
        # report as generated (the KIT-029 pattern).
        progress(0.9, "Exporting the analysis record...")
        tryCatch(exportRecordFn(workflowData$state_manager, paths$study_report_dir %||% paths$results_summary_dir),
            error = function(e) {
                bundleError <<- conditionMessage(e)
                notify(paste("The analysis record bundle was not exported:", conditionMessage(e)), "warning", NULL)
            })
    }
    failure <- NULL
    tryCatch({
        rendered <- withCallingHandlers(renderFn(omic_type = omicType, experiment_label = label, rmd_filename = template),
            multischolar_report_render_failed = function(e) failure <<- e)
        if (!is.null(rendered) && file.exists(rendered) && workflowSummaryReportHasError(rendered)) {
            notify(sprintf(paste("The report is not complete: part of it could not be written, and the file says which.",
                "Press 'Save Workflow Arguments', then 'Generate Report' again. The incomplete file is %s."), rendered),
                "error", NULL)
            rendered <- NULL
        } else if (!is.null(rendered) && file.exists(rendered)) {
            if (noRecord) {
                added <- tryCatch(workflowSummaryAddReportNote(rendered, workflowSummaryNoRecordText()), error = function(e) {
                    logger::log_warn(logger::skip_formatter(paste("The note on the missing analysis record was not added:",
                        conditionMessage(e))))
                    FALSE
                })
                notify(paste0(workflowSummaryNoRecordText(), if (!added) " The report file does not carry this line.",
                    if (!workflowSummaryFolderWritable(paths$source_dir)) paste0(" The folder ", paths$source_dir,
                        " could not be written to.")), "warning", NULL)
            }
            if (!isTRUE(config$report$record_after_success)) exportBundle()
            notify("Report generated successfully!", "message", 5)
            if (isTRUE(config$report$record_after_success)) exportBundle()
        } else {
            # DRAFT WORDING FOR THE OWNER; the message stays until closed
            if (is.null(failure)) {
                notify("Report generation failed: no report file was written.", "error", NULL)
            } else if (file.exists(failure$output_file) && !workflowSummaryFileWritable(failure$output_file)) {
                notify(workflowSummaryReportHeldText(failure$output_file), "error", NULL)
            } else {
                notify(paste("Report generation failed: the report could not be written. Error:",
                    cli::ansi_strip(conditionMessage(failure))), "error", NULL)
                notify(workflowSummaryFailureHint(), "warning", NULL) # read at the user's pace: it holds an address
            }
            rendered <- NULL
        }
        list(path = rendered, template = template, templateSource = templateSource, bundleError = bundleError)
    }, error = function(e) {
        notify(paste("Report generation failed:", conditionMessage(e)), "error", 15)
        notify(workflowSummaryFailureHint(), "warning", NULL)
        list(path = NULL, template = template, templateSource = templateSource, bundleError = bundleError)
    })
}

#' What Save Workflow Arguments says about a file it could not write: in plain words where the path is too long.
#' @noRd
workflowSummarySaveFailureText <- function(error) {
    # A retried publication's error keeps the worker's account, with the length and the files, in `detail`.
    message <- cli::ansi_strip(error$detail %||% conditionMessage(error))
    plain <- workflowPathFailureSentence(message)
    paste(c("The session could not be saved:", plain %||% message, if (!is.null(plain)) workflowUnwrittenNames(message)),
        collapse = " ")
}

#' What the page says a Save failed of; the worker's internal status in plain words (DRAFT wording for the owner).
#' @noRd
workflowSummaryFailureSentence <- function(error) {
    message <- cli::ansi_strip(conditionMessage(error))
    if (grepl("managed action ended: worker_failed", message, fixed = TRUE)) {
        return("The analysis engine stopped before the Save had finished.")
    }
    message
}

#' Where to look after a failed report (A41): the installed application writes its log in the folder the Help menu opens;
#' a session started from R has the R console. DRAFT WORDING FOR THE OWNER.
#' @noRd
workflowSummaryFailureHint <- function() {
    if (nzchar(Sys.getenv("MSR_BUNDLE"))) {
        paste("If this keeps failing, report it.", reportProblemText())
    } else {
        "Debug info: Check R console for detailed error trace"
    }
}

#' Export the session state: `session_state_<date>.RDS` in the source directory, from the omic's payload
#' (`session_state`).
#' @param values The tab's reactive values, as a list.
#' @return The file written, or NULL after a failure (shown).
#' @noRd
writeWorkflowSummarySessionState <- function(config, workflowData, projectDirs, omicType, label, description, values,
    notify) {
    tryCatch({
        # KIT-207 (SD-2 (b)): refused when the head is not the normalisation's result ("Export failed: <text>").
        assertWorkflowSummaryHeadFinal(workflowData, omicType)
        path <- file.path(projectDirs[[omicType]]$source_dir, paste0("session_state_", Sys.Date(), ".RDS"))
        state <- config$session_state(inputValues = list(experiment_label = label, description = description),
            projectDirs = projectDirs, omicType = omicType, values = values, timestamp = Sys.time(),
            workflowData = workflowData)
        saveRDS(state, path)
        notify(paste("Session state exported to:", path), "message", 5)
        path
    }, error = function(e) {
        notify(paste("Export failed:", conditionMessage(e)), "error", 10)
        logger::log_error(logger::skip_formatter(paste("Failed to export session state:", conditionMessage(e))))
        NULL
    })
}

#' The report template's status: the omic's (`report$status`), else the one template's.
#' @noRd
workflowSummaryTemplateStatus <- function(config, projectDirs, omicType) {
    if (is.function(config$report$status)) return(config$report$status(projectDirs, omicType))
    if (!omicType %in% names(projectDirs)) return("[WARNING] Project directories not available")
    template <- file.path(projectDirs[[omicType]]$base_dir, "scripts", omicType, config$report$template)
    if (file.exists(template)) sprintf("Template: %s Report [OK]", config$report$label) else
        "[WARNING] The report template is not in your project yet; it will be added when you create the report."
}

#' Run an export step (D4; trx's RUVIII export, `runTrxRuviiiExport` at 5be34ee5 made generic over the step). On the
#' omic's runner: the step's product, accepted on the head by `accept`, then its publications as products. In process:
#' `run_reference`, then each publication (`runWorkflowOmicsPublicationInProcess`).
#' @param step One of the group's `export_steps`.
#' @param choice The step's choice (the input's value).
#' @param done `function(shown)`: `shown` is `list(text = status$text(value), at)`.
#' @param failed `function(error)`.
#' @param binding The omic's declaration binding.
#' @noRd
runWorkflowSummaryExportStep <- function(step, workflowData, experimentPaths, choice, done, failed, binding) {
    manager <- workflowData$state_manager
    runner <- workflowOmicsManagedActions(binding$omic_type)
    if (!is.null(runner)) {
        held <- new.env(parent = emptyenv())
        # KIT-274: the request's setup (the head's reference and the step's parameters, which may refuse) runs inside the
        # failure handler, as the in-process branch's run does.
        actions <- tryCatch({
            source <- getWorkflowStateReference(manager)
            export <- omicsManagedProduct(step$operation, step$parameters(manager, source, choice), function(result) {
                step$accept(manager, source, list(reference = result$reference, value = result$value))
                held$value <- result$value
            })
            c(list(export), lapply(step$publications, function(publication) {
                omicsManagedProduct(publication$operation, publication$parameters, function(result) invisible(NULL))
            }))
        }, error = function(error) {
            failed(error)
            NULL
        })
        if (is.null(actions)) return(invisible(FALSE))
        runner$run(actions, done = function() done(list(text = step$status$text(held$value), at = Sys.time())),
            failed = failed)
        return(invisible(TRUE))
    }
    tryCatch({
        run <- step$run_reference(manager, choice)
        for (publication in step$publications) {
            runWorkflowOmicsPublicationInProcess(binding, manager, publication$operation, publication$parameters,
                experimentPaths)
        }
        done(list(text = step$status$text(run$value), at = Sys.time()))
    }, error = failed)
}

# ------------------------------------------------------------------------------------------------
# Transcriptomics' functions (moved unchanged from mod_trx_summary.R, D3; and the export step's parameters, D4).
# ------------------------------------------------------------------------------------------------

#' The M sources the export offers: the group, and the technical replicates only when the design has them.
#' @noRd
trxRuviiiMChoices <- function(has_replicates) {
    choices <- c(`Group` = "group")
    if (isTRUE(has_replicates)) choices <- c(choices, `Technical replicates` = "technical_replicate")
    choices
}

#' Whether the head's design has technical replicates (a technical-replicate set with more than one run); metadata only.
#' @noRd
trxHeadHasTechnicalReplicates <- function(manager) {
    meta <- tryCatch(readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager), error = function(error) NULL)
    column <- meta$slots$technical_replicate_id
    if (is.null(meta) || length(column) != 1L || is.na(column) || !column %in% names(meta$design_matrix)) return(FALSE)
    sets <- meta$design_matrix[[column]]
    any(duplicated(sets[!is.na(sets)]))
}

#' The status text of an accepted export.
#' @noRd
trxRuviiiStatusText <- function(value) {
    paste(c("RUVIII export complete (integration only; differential expression results unchanged).", sprintf("M = %s", value$m_source),
        sprintf("k = %d, %d inferred negative controls", as.integer(value$k), as.integer(value$control_count %||% sum(value$ctl_mask)))), collapse = "\n")
}

#' The summary's final state: the head's reference (its arguments are read from the record) and name; no object.
#' @noRd
trxSummaryContext <- function(workflowData, catFn = cat, ...) {
    manager <- workflowData$state_manager
    if (is.null(manager)) return(list(finalS4Object = NULL, contrastsTbl = workflowData$contrasts_tbl, dataStateUsed = NULL))
    catFn(sprintf("SESSION SUMMARY: final transcriptomics state '%s'\n", manager$current_state))
    list(finalS4Object = getWorkflowStateReference(manager), contrastsTbl = workflowData$contrasts_tbl, dataStateUsed = manager$current_state)
}

#' The head's metadata for the session export.
#' @noRd
trxSummaryStateObject <- function(workflowData) {
    tryCatch(readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, workflowData$state_manager), error = function(error) NULL)
}

#' The integration export in process: KIT-095's writer of the accepted RUVIII matrix (KIT-136: the TMM logCPM when RUV
#' was not applied), then the declared integration input (KIT-136) beside it, at `integration/transcriptomics/`.
#' @noRd
trxSummaryIntegrationWrite <- function(workflowData, path) {
    manager <- workflowData$state_manager
    withWorkflowStateScope(manager, function() trxWriteIntegrationExport(manager, list(), path))
    trxWriteIntegrationInput(transcriptomicsDeclarationBinding, manager, file.path(dirname(path), "transcriptomics"))
}

#' The export the transcriptomics integration needs (the Summary's `integration$requires`, KIT-136): the accepted RUVIII
#' export (INT-1: the corrected matrix), unless the head's RUV step applied no RUV (design `none`, or k of 0), whose
#' input is the TMM logCPM and needs none.
#' @return `"trx_ruviii_export"` or NULL.
#' @noRd
trxSummaryIntegrationRequires <- function(workflowData) {
    manager <- workflowData$state_manager
    if (!inherits(manager, "DIAStateAdapter")) return("trx_ruviii_export")
    state <- withWorkflowStateScope(manager, function() trxIntegrationRuvState(manager))
    if (!is.null(state) && !state$applied) NULL else "trx_ruviii_export"
}

#' The RUVIII export's parameters (D4; `runTrxRuviiiExport`'s at 5be34ee5, mod_trx_summary.R:76-78): the head's RUVs
#' logCPM and grid entities, and M.
#' @param source The head's reference.
#' @noRd
trxRuviiiExportParameters <- function(manager, source, m_source) {
    ruvs <- withWorkflowStateScope(manager, function() {
        # KIT-274: a head that applied no RUV refuses the managed request before anything is sent to the worker.
        trxAssertRuviiiExportApplied(manager)
        trxStateRuvs(manager, source)
    })
    list(logcpm = ruvs$logcpm$entity_id, grid = ruvs$grid$entity_id, ruviii_m_source = m_source)
}

#' The session-state payload: lipid's, with the head's metadata (`trxSummaryStateObject`), the omic and its template
#' (`prepareLipidSummarySessionState` under the transcriptomics profile's entries at 5be34ee5, mod_transcriptomics.R:39,
#' :45-57; KIT-109 passes them as arguments).
#' @noRd
trxSummarySessionState <- function(inputValues, projectDirs, omicType, values, timestamp, workflowData = NULL) {
    prepareLipidSummarySessionState(inputValues = inputValues, projectDirs = projectDirs, omicType = omicType,
        values = values, timestamp = timestamp, workflowData = workflowData, stateObject = trxSummaryStateObject,
        workflowType = "transcriptomics", reportTemplate = "transcriptomics_report.rmd")
}

# ------------------------------------------------------------------------------------------------
# Lipidomics' session-state functions (moved unchanged from mod_lipid_summary_state_helpers.R, D3).
# ------------------------------------------------------------------------------------------------

lipidSummaryFirstNonNull <- function(...) {
    values <- list(...)
    for (value in values) {
        if (!is.null(value)) {
            return(value)
        }
    }
    NULL
}

getLipidSummaryWorkflowValue <- function(workflowData, name) {
    if (is.null(workflowData)) {
        return(NULL)
    }

    tryCatch(workflowData[[name]], error = function(e) NULL)
}

getLipidSummaryStateObject <- function(workflowData) {
    stateManager <- getLipidSummaryWorkflowValue(workflowData, "state_manager")
    if (is.null(stateManager)) {
        return(NULL)
    }

    dataStates <- c(
        "lipid_correlation_filtered",
        "lipid_norm_complete",
        "lipid_ruv_corrected",
        "lipid_normalized",
        "loaded_for_de",
        "lipid_qc_complete"
    )

    # KIT-071: the final state is the head's (the owner's current state when it is a data state).
    stateName <- workflowSummaryFinalStateName(stateManager, dataStates)
    if (is.null(stateName) || is.na(stateName)) {
        stateName <- tryCatch(stateManager$current_state, error = function(e) NULL)
    }
    if (is.null(stateName) || is.na(stateName)) {
        return(NULL)
    }

    # KIT-075: the state's metadata (its slots, assay names and row counts, design), not the object.
    tryCatch(readLipidWorkflowMetadata(stateManager, stateName), error = function(e) NULL)
}

getLipidSummaryObjectArgs <- function(object) {
    if (is.list(object) && !isS4(object)) {
        return(object$slots$args) # KIT-075: the state's metadata
    }
    if (is.null(object) || !isS4(object) || !"args" %in% methods::slotNames(object)) {
        return(NULL)
    }

    tryCatch(object@args, error = function(e) NULL)
}

buildLipidSummaryParameterPayload <- function(workflowData, finalS4Object = NULL) {
    payload <- list(
        config_list = getLipidSummaryWorkflowValue(workflowData, "config_list"),
        contrasts_tbl = getLipidSummaryWorkflowValue(workflowData, "contrasts_tbl"),
        da_ui_params = getLipidSummaryWorkflowValue(workflowData, "da_ui_params"),
        normalization_ui_params = getLipidSummaryWorkflowValue(workflowData, "normalization_ui_params"),
        itsd_ui_params = getLipidSummaryWorkflowValue(workflowData, "itsd_ui_params"),
        ruv_optimization_result = getLipidSummaryWorkflowValue(workflowData, "ruv_optimization_result"),
        s4_args = getLipidSummaryObjectArgs(finalS4Object)
    )

    payload[!vapply(payload, is.null, logical(1))]
}

prepareLipidSummarySessionState <- function(
    inputValues,
    projectDirs,
    omicType,
    values,
    timestamp,
    workflowData = NULL,
    stateObject = getLipidSummaryStateObject,
    workflowType = "lipidomics",
    reportTemplate = "lipidomics_report.rmd"
) {
    sessionState <- list(
        experiment_label = inputValues$experiment_label,
        description = inputValues$description,
        timestamp = timestamp,
        omic_type = omicType,
        workflow_args_saved = values$workflow_args_saved,
        files_copied = values$files_copied,
        report_generated = values$report_generated,
        report_path = values$report_path,
        project_dirs = projectDirs
    )

    if (is.null(workflowData)) {
        return(sessionState)
    }

    finalS4Object <- stateObject(workflowData)
    parameterPayload <- buildLipidSummaryParameterPayload(workflowData, finalS4Object)
    globalParameters <- lipidSummaryFirstNonNull(
        parameterPayload$config_list$globalParameters,
        parameterPayload$s4_args$globalParameters,
        list()
    )

    sessionState$workflow_type <- lipidSummaryFirstNonNull(
        globalParameters$workflow_type,
        workflowType
    )
    sessionState$report_template <- lipidSummaryFirstNonNull(
        globalParameters$report_template,
        reportTemplate
    )
    sessionState$parameter_payload <- parameterPayload

    if (is.list(finalS4Object) && !isS4(finalS4Object)) {
        # KIT-075: the state's metadata.
        sessionState$assay_names <- finalS4Object$assay_names
        sessionState$feature_counts <- finalS4Object$assay_rows
        sampleIdCol <- finalS4Object$slots$sample_id
        designMatrix <- finalS4Object$design_matrix
        if (is.data.frame(designMatrix) && length(sampleIdCol) == 1L && sampleIdCol %in% names(designMatrix)) {
            sessionState$sample_count <- length(unique(designMatrix[[sampleIdCol]]))
        }
    } else if (!is.null(finalS4Object) && isS4(finalS4Object)) {
        slotNames <- methods::slotNames(finalS4Object)
        if ("lipid_data" %in% slotNames) {
            assayData <- tryCatch(finalS4Object@lipid_data, error = function(e) NULL)
            if (is.list(assayData)) {
                sessionState$assay_names <- names(assayData)
                sessionState$feature_counts <- vapply(assayData, nrow, integer(1))
            }
        }
        if (all(c("design_matrix", "sample_id") %in% slotNames)) {
            designMatrix <- tryCatch(finalS4Object@design_matrix, error = function(e) NULL)
            sampleIdCol <- tryCatch(finalS4Object@sample_id, error = function(e) NULL)
            if (is.data.frame(designMatrix) && length(sampleIdCol) == 1L && sampleIdCol %in% names(designMatrix)) {
                sessionState$sample_count <- length(unique(designMatrix[[sampleIdCol]]))
            }
        }
    }

    contrastsTbl <- getLipidSummaryWorkflowValue(workflowData, "contrasts_tbl")
    if (is.data.frame(contrastsTbl)) {
        sessionState$contrast_count <- nrow(contrastsTbl)
    }

    sessionState
}

# ------------------------------------------------------------------------------------------------
# Metabolomics' session-state functions (moved unchanged from mod_metab_summary_observer_helpers.R, D3).
# ------------------------------------------------------------------------------------------------

metabSummaryFirstNonNull <- function(...) {
    values <- list(...)
    for (value in values) {
        if (!is.null(value)) {
            return(value)
        }
    }
    NULL
}

getMetabSummaryWorkflowValue <- function(workflowData, name) {
    if (is.null(workflowData)) {
        return(NULL)
    }

    tryCatch(workflowData[[name]], error = function(e) NULL)
}

getMetabSummaryStateObject <- function(workflowData) {
    state_manager <- getMetabSummaryWorkflowValue(workflowData, "state_manager")
    if (is.null(state_manager)) {
        return(NULL)
    }

    data_states <- c(
        "metab_correlation_filtered", "metab_norm_complete",
        "metab_ruv_corrected", "metab_normalized", "loaded_for_de",
        "metab_qc_complete"
    )

    # KIT-071: the final state is the head's (the owner's current state when it is a data state).
    state_name <- workflowSummaryFinalStateName(state_manager, data_states)
    if (is.null(state_name) || is.na(state_name)) {
        state_name <- tryCatch(state_manager$current_state, error = function(e) NULL)
    }
    if (is.null(state_name) || is.na(state_name)) {
        return(NULL)
    }

    # KIT-075: the state's metadata (its slots, assay names and row counts, design), not the object.
    tryCatch(readMetabWorkflowMetadata(state_manager, state_name), error = function(e) NULL)
}

getMetabSummaryObjectArgs <- function(object) {
    if (is.list(object) && !isS4(object)) {
        return(object$slots$args) # KIT-075: the state's metadata
    }
    if (is.null(object) || !isS4(object) || !"args" %in% methods::slotNames(object)) {
        return(NULL)
    }

    tryCatch(object@args, error = function(e) NULL)
}

buildMetabSummaryParameterPayload <- function(workflowData, finalS4Object = NULL) {
    payload <- list(
        config_list = getMetabSummaryWorkflowValue(workflowData, "config_list"),
        contrasts_tbl = getMetabSummaryWorkflowValue(workflowData, "contrasts_tbl"),
        da_ui_params = getMetabSummaryWorkflowValue(workflowData, "da_ui_params"),
        normalization_ui_params = getMetabSummaryWorkflowValue(workflowData, "normalization_ui_params"),
        itsd_ui_params = getMetabSummaryWorkflowValue(workflowData, "itsd_ui_params"),
        ruv_optimization_result = getMetabSummaryWorkflowValue(workflowData, "ruv_optimization_result"),
        enrichment_ui_params = getMetabSummaryWorkflowValue(workflowData, "enrichment_ui_params"),
        s4_args = getMetabSummaryObjectArgs(finalS4Object)
    )

    payload[!vapply(payload, is.null, logical(1))]
}

prepareMetabSummarySessionState <- function(
    inputValues,
    projectDirs,
    omicType,
    values,
    timestamp,
    workflowData = NULL
) {
    session_state <- list(
        experiment_label = inputValues$experiment_label,
        description = inputValues$description,
        timestamp = timestamp,
        omic_type = omicType,
        workflow_args_saved = values$workflow_args_saved,
        files_copied = values$files_copied,
        report_generated = values$report_generated,
        report_path = values$report_path,
        project_dirs = projectDirs
    )

    if (is.null(workflowData)) {
        return(session_state)
    }

    final_s4_object <- getMetabSummaryStateObject(workflowData)
    parameter_payload <- buildMetabSummaryParameterPayload(workflowData, final_s4_object)
    global_parameters <- metabSummaryFirstNonNull(
        parameter_payload$config_list$globalParameters,
        parameter_payload$s4_args$globalParameters,
        list()
    )

    session_state$workflow_type <- metabSummaryFirstNonNull(
        global_parameters$workflow_type,
        "metabolomics"
    )
    session_state$report_template <- metabSummaryFirstNonNull(
        global_parameters$report_template,
        "metabolomics_report.rmd"
    )
    session_state$parameter_payload <- parameter_payload

    if (is.list(final_s4_object) && !isS4(final_s4_object)) {
        # KIT-075: the state's metadata.
        session_state$assay_names <- final_s4_object$assay_names
        session_state$feature_counts <- final_s4_object$assay_rows
        sample_id_col <- final_s4_object$slots$sample_id
        design_matrix <- final_s4_object$design_matrix
        if (is.data.frame(design_matrix) && length(sample_id_col) == 1L && sample_id_col %in% names(design_matrix)) {
            session_state$sample_count <- length(unique(design_matrix[[sample_id_col]]))
        }
    } else if (!is.null(final_s4_object) && isS4(final_s4_object)) {
        slot_names <- methods::slotNames(final_s4_object)
        if ("metabolite_data" %in% slot_names) {
            assay_data <- tryCatch(final_s4_object@metabolite_data, error = function(e) NULL)
            if (is.list(assay_data)) {
                session_state$assay_names <- names(assay_data)
                session_state$feature_counts <- vapply(assay_data, nrow, integer(1))
            }
        }
        if (all(c("design_matrix", "sample_id") %in% slot_names)) {
            design_matrix <- tryCatch(final_s4_object@design_matrix, error = function(e) NULL)
            sample_id_col <- tryCatch(final_s4_object@sample_id, error = function(e) NULL)
            if (is.data.frame(design_matrix) && length(sample_id_col) == 1L && sample_id_col %in% names(design_matrix)) {
                session_state$sample_count <- length(unique(design_matrix[[sample_id_col]]))
            }
        }
    }

    contrasts_tbl <- getMetabSummaryWorkflowValue(workflowData, "contrasts_tbl")
    if (is.data.frame(contrasts_tbl)) {
        session_state$contrast_count <- nrow(contrasts_tbl)
    }

    session_state
}

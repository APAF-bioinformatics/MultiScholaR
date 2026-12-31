#' The software that produced a state (KIT-025, analysis-record audit AR-01/AR-16)
#'
#' `build` is the sha256 of the installed package binary, the same value the worker request carries
#' (`workflowExecutionBuildIdentity()`); `source_commit` is the commit the install was made from, written into
#' the installed DESCRIPTION by the harness install (`Config/MultiScholaR/SourceCommit`), with `RemoteSha` (a
#' `remotes` install from GitHub) as the fallback and `NA` otherwise; never the working directory. The loaded
#' namespace versions are the record's environment table, keyed by `build`.
#' @return List `build`, `version`, `source_commit`, `r_version`, `platform`, `packages` (named character).
#' @noRd
.workflowSoftwareIdentityCache <- new.env(parent = emptyenv())

workflowSoftwareIdentity <- function() {
    # Constant per process (KIT-025 audit PH-04): computed once, 155 package reads otherwise at every commit.
    # KIT-047: a namespace loaded after the first commit (an engine a later step loads) is added by name, so the
    # record's software block names every package the session ran; nothing already listed is re-read.
    if (!is.null(.workflowSoftwareIdentityCache$value)) {
        cached <- .workflowSoftwareIdentityCache$value
        added <- setdiff(loadedNamespaces(), names(cached$packages))
        if (length(added)) {
            versions <- vapply(sort(added), function(name) tryCatch(as.character(utils::packageVersion(name)),
                error = function(error) NA_character_), character(1))
            cached$packages <- c(cached$packages, versions)[sort(c(names(cached$packages), names(versions)))]
            .workflowSoftwareIdentityCache$value <- cached
        }
        return(cached)
    }
    description <- utils::packageDescription("MultiScholaR")
    field <- function(name) {
        value <- description[[name]]
        if (is.character(value) && length(value) == 1L && !is.na(value) && nzchar(trimws(value))) trimws(value) else NA_character_
    }
    source_commit <- field("Config/MultiScholaR/SourceCommit")
    if (is.na(source_commit)) source_commit <- field("RemoteSha")
    loaded <- sort(loadedNamespaces())
    packages <- vapply(loaded, function(name) tryCatch(as.character(utils::packageVersion(name)),
        error = function(error) NA_character_), character(1))
    # Under a source load (tests, scripts) there is no installed binary; the build is then named from the
    # version and the loaded source, as the adapter's own software digest does.
    build <- tryCatch(workflowExecutionBuildIdentity(), error = function(error)
        digest::digest(list(source_load = TRUE, version = field("Version")), algo = "sha256"))
    # KIT-038 (IM-09): the numerical environment a second host needs to match a result.
    ext <- tryCatch(extSoftVersion(), error = function(error) character())
    blas_threads <- if (requireNamespace("RhpcBLASctl", quietly = TRUE))
        tryCatch(as.integer(RhpcBLASctl::blas_get_num_procs()), error = function(error) NA_integer_) else NA_integer_
    os_release <- unname(Sys.info()[["release"]])
    if (file.exists("/etc/os-release")) {
        pretty <- grep("^PRETTY_NAME=", readLines("/etc/os-release", warn = FALSE), value = TRUE)
        if (length(pretty)) os_release <- paste(os_release, gsub('^PRETTY_NAME=|"', "", pretty[[1L]]), sep = "; ")
    }
    .workflowSoftwareIdentityCache$value <- list(build = build, version = field("Version"), source_commit = source_commit,
        r_version = R.version.string, platform = R.version$platform, packages = packages,
        blas = unname(ext["BLAS"]) %||% NA_character_, lapack = unname(ext["LAPACK"]) %||% NA_character_,
        omp_threads = Sys.getenv("OMP_NUM_THREADS", unset = NA_character_), blas_threads = blas_threads,
        # The declared DuckDB thread constants (utils_workflow_dia_relational_rollup.R, utils_workflow_saved_table_codec.R).
        duckdb_threads = list(rollup = 8L, codec_read = 2L, codec_bulk = 8L),
        os_release = os_release, locale = Sys.getlocale("LC_COLLATE"))
    .workflowSoftwareIdentityCache$value
}

resolveWorkflowGitInfo <- function() {
    tryCatch(
        {
            pkg_path <- tryCatch(
                {
                    pkg_ns_path <- system.file(package = "MultiScholaR")
                    if (nzchar(pkg_ns_path) && dir.exists(file.path(dirname(pkg_ns_path), ".git"))) {
                        dirname(pkg_ns_path)
                    } else {
                        # KIT-115 (F108-04): only the package's own checkout or the path the user names. The working
                        # directory and `~/Documents/MultiScholaR` may be another repository.
                        dev_paths <- Sys.getenv("MULTISCHOLAR_PATH", unset = NA)
                        found_path <- NA_character_
                        for (p in dev_paths) {
                            if (!is.na(p) && nzchar(p) && dir.exists(file.path(p, ".git"))) {
                                found_path <- p
                                break
                            }
                        }
                        found_path
                    }
                },
                error = function(e) NA_character_
            )

            if (!is.na(pkg_path) && dir.exists(file.path(pkg_path, ".git"))) {
                cat(sprintf("WORKFLOW ARGS: Found local git repo at %s\n", pkg_path))

                branch <- tryCatch(
                    {
                        result <- system2("git",
                            args = c("-C", pkg_path, "branch", "--show-current"),
                            stdout = TRUE, stderr = FALSE
                        )
                        if (length(result) > 0 && nzchar(result[1])) result[1] else NA_character_
                    },
                    error = function(e) NA_character_
                )

                commit_sha <- tryCatch(
                    {
                        result <- system2("git",
                            args = c("-C", pkg_path, "rev-parse", "HEAD"),
                            stdout = TRUE, stderr = FALSE
                        )
                        if (length(result) > 0 && nzchar(result[1])) result[1] else NA_character_
                    },
                    error = function(e) NA_character_
                )

                timestamp <- tryCatch(
                    {
                        result <- system2("git",
                            args = c("-C", pkg_path, "log", "-1", "--format=%cI"),
                            stdout = TRUE, stderr = FALSE
                        )
                        if (length(result) > 0 && nzchar(result[1])) result[1] else NA_character_
                    },
                    error = function(e) NA_character_
                )

                repo_name <- tryCatch(
                    {
                        remote <- system2("git",
                            args = c("-C", pkg_path, "remote", "get-url", "origin"),
                            stdout = TRUE, stderr = FALSE
                        )
                        if (length(remote) > 0 && nzchar(remote[1])) {
                            basename(gsub("\\.git$", "", remote[1]))
                        } else {
                            basename(pkg_path)
                        }
                    },
                    error = function(e) basename(pkg_path)
                )

                list(
                    commit_sha = commit_sha,
                    branch = branch,
                    repo = repo_name,
                    timestamp = timestamp,
                    source = "local_git"
                )
            } else {
                cat("WORKFLOW ARGS: No local git repo found, using package info\n")
                pkg_version <- tryCatch(
                    {
                        as.character(utils::packageVersion("MultiScholaR"))
                    },
                    error = function(e) "unknown"
                )

                list(
                    commit_sha = NA_character_,
                    branch = NA_character_,
                    repo = "MultiScholaR",
                    timestamp = NA_character_,
                    package_version = pkg_version,
                    source = "package_info"
                )
            }
        },
        error = function(e) {
            cat(sprintf("WORKFLOW ARGS: Error getting git info: %s\n", e$message))
            list(commit_sha = NA_character_, branch = NA_character_, repo = NA_character_, timestamp = NA_character_)
        }
    )
}

formatWorkflowParameterValue <- function(param_value) {
    tryCatch(
        {
            if (is.null(param_value)) {
                "NULL"
            } else if (is.data.frame(param_value)) {
                sprintf(
                    "[Data frame: %d rows x %d cols - omitted for brevity]",
                    nrow(param_value), ncol(param_value)
                )
            } else if (is.logical(param_value)) {
                if (length(param_value) == 1) {
                    ifelse(param_value, "TRUE", "FALSE")
                } else if (length(param_value) > 50) {
                    true_count <- sum(param_value, na.rm = TRUE)
                    total_count <- length(param_value)
                    sprintf(
                        "logical vector [%d TRUE, %d FALSE out of %d total]",
                        true_count, total_count - true_count, total_count
                    )
                } else {
                    preview <- ifelse(utils::head(param_value, 5), "TRUE", "FALSE")
                    if (length(param_value) > 5) {
                        paste0("c(", paste(preview, collapse = ", "), ", ...)")
                    } else {
                        paste0("c(", paste(preview, collapse = ", "), ")")
                    }
                }
            } else if (is.numeric(param_value)) {
                if (length(param_value) == 1) {
                    as.character(param_value)
                } else if (length(param_value) > 5) {
                    sprintf(
                        "numeric vector [%d values: %s, ...]",
                        length(param_value),
                        paste(as.character(utils::head(param_value, 3)), collapse = ", ")
                    )
                } else {
                    paste0("c(", paste(as.character(param_value), collapse = ", "), ")")
                }
            } else if (is.character(param_value)) {
                if (length(param_value) == 1) {
                    param_value
                } else if (length(param_value) > 5) {
                    sprintf(
                        "character vector [%d values: %s, ...]",
                        length(param_value),
                        paste(shQuote(utils::head(param_value, 3)), collapse = ", ")
                    )
                } else {
                    paste0("c(", paste(shQuote(param_value), collapse = ", "), ")")
                }
            } else {
                paste0("[", class(param_value)[1], " object]")
            }
        },
        error = function(e) {
            "[SERIALIZATION ERROR]"
        }
    )
}

buildWorkflowRuvOptimizationLines <- function(ruv_optimization_result, s4_params) {
    # KIT-324: a RUV-III covariates or correction run whose result holds no percentage, k or control genes has no
    # search to report (every value would print as N/A); the "Unwanted variation (RUV)" section states what was used.
    # A result that carries values (a declared factors design, the legacy sweep) keeps its block.
    carries_value <- function(x) length(x) > 0L && !all(is.na(x))
    if (isTRUE(s4_params$ruvCovariates$ruv_mode %in% c("covariates", "correction")) &&
        !any(vapply(ruv_optimization_result[c("best_percentage", "best_k", "best_control_genes_index")], carries_value, logical(1)))) {
        return(character(0))
    }
    if (isTRUE(ruv_optimization_result$ruv_skipped)) {
        cat("WORKFLOW ARGS: RUV was skipped - writing skip section\n")
        return(c(
            "RUV-III Batch Correction:",
            "-------------------------",
            "* Status: Not Applied",
            "* Reason: User determined RUV was not appropriate due to dataset constraints",
            ""
        ))
    }

    cat("WORKFLOW ARGS: Formatting RUV optimization results\n")
    ruv_lines <- c(
        "Automatic RUV Optimization Results:",
        "-----------------------------------"
    )

    tryCatch(
        {
            best_percentage <- if (!is.null(ruv_optimization_result$best_percentage)) {
                sprintf("%.1f%%", ruv_optimization_result$best_percentage)
            } else {
                "N/A"
            }
            best_k <- if (!is.null(ruv_optimization_result$best_k)) {
                as.character(ruv_optimization_result$best_k)
            } else {
                "N/A"
            }
            separation_score <- if (!is.null(ruv_optimization_result$best_separation_score)) {
                sprintf("%.4f", ruv_optimization_result$best_separation_score)
            } else {
                "N/A"
            }
            composite_score <- if (!is.null(ruv_optimization_result$best_composite_score)) {
                sprintf("%.4f", ruv_optimization_result$best_composite_score)
            } else {
                "N/A"
            }
            control_genes_count <- if (!is.null(ruv_optimization_result$best_control_genes_index)) {
                as.character(sum(ruv_optimization_result$best_control_genes_index, na.rm = TRUE))
            } else {
                "N/A"
            }
            separation_metric <- if (!is.null(ruv_optimization_result$separation_metric_used)) {
                as.character(ruv_optimization_result$separation_metric_used)
            } else {
                "N/A"
            }
            k_penalty_weight <- if (!is.null(ruv_optimization_result$k_penalty_weight)) {
                sprintf("%.1f", ruv_optimization_result$k_penalty_weight)
            } else {
                "N/A"
            }
            adaptive_penalty <- if (!is.null(ruv_optimization_result$adaptive_k_penalty_used)) {
                ifelse(ruv_optimization_result$adaptive_k_penalty_used, "TRUE", "FALSE")
            } else {
                "N/A"
            }
            sample_size <- if (!is.null(ruv_optimization_result$sample_size)) {
                as.character(ruv_optimization_result$sample_size)
            } else {
                "N/A"
            }

            ruv_grouping_variable <- "N/A"
            if (!is.null(s4_params$ruvIII_C_Varying$ruv_grouping_variable)) {
                ruv_grouping_variable <- s4_params$ruvIII_C_Varying$ruv_grouping_variable
            } else if (!is.null(s4_params$getNegCtrlProtAnova$ruv_grouping_variable)) {
                ruv_grouping_variable <- s4_params$getNegCtrlProtAnova$ruv_grouping_variable
            }

            ruv_lines <- c(
                ruv_lines,
                paste("* Best percentage:", best_percentage),
                paste("* Best k value:", best_k),
                paste("* Separation score:", separation_score),
                paste("* Composite score:", composite_score),
                paste("* Control genes:", control_genes_count),
                paste("* RUV grouping variable:", ruv_grouping_variable),
                paste("* Separation metric:", separation_metric),
                paste("* K penalty weight:", k_penalty_weight),
                paste("* Adaptive penalty:", adaptive_penalty),
                paste("* Sample size:", sample_size),
                ""
            )
            cat("WORKFLOW ARGS: Successfully formatted RUV optimization results\n")
        },
        error = function(e) {
            cat(sprintf("WORKFLOW ARGS: Error formatting RUV results: %s\n", e$message))
            ruv_lines <- c(
                ruv_lines,
                paste("* [Error formatting RUV optimisation results:", e$message, "]"),
                ""
            )
        }
    )

    ruv_lines
}

# KIT-324: configuration sections of steps the DIA with limpa route does not run and that its report does not read.
# They are in every project's configuration copy and in the object's arguments; the printed blocks leave them out so
# that the file shows only settings that were used. The sections the report reads (the filters, `normaliseBetweenSamples`,
# `ruvIII_C_Varying`, `deAnalysisParameters`) stay: the report takes its method values from them.
#' @noRd
studyParameterUnusedSections <- list(DIA_LIMPA = c("removePeptidesWithOnlyOneReplicate", "peptideMissingValueImputation",
    "removeProteinsWithOnlyOneReplicate", "ruvParameters"), DIA = c("limpaDpcQuant", "limpaProteinNormalisation"),
    LFQ = c("limpaDpcQuant", "limpaProteinNormalisation"), TMT = c("limpaDpcQuant", "limpaProteinNormalisation"))

#' The configuration holds a default normalisation method and RUV-III k, also for steps a run did not run or ran with
#' other values. The printed blocks state what the step recorded, or no line.
#' @param sections Sections to print (the object's arguments or the bus configuration).
#' @param recorded The sections that hold what the steps recorded, the object's arguments first.
#' @param limpa_method The method the `protein_between_sample_normalisation` step recorded, NULL when it did not run;
#'   the Normalization tab's method is not this step's.
#' @return `sections`.
#' @noRd
studyParameterUsedValues <- function(sections, recorded, limpa_method = NULL) {
    method <- recorded$normaliseBetweenSamplesFn$normalisation_method %||%
        recorded$normaliseBetweenSamples$normalisation_method
    if ("normaliseBetweenSamples" %in% names(sections)) sections$normaliseBetweenSamples$method <- method
    if ("limpaProteinNormalisation" %in% names(sections)) sections$limpaProteinNormalisation$method <- limpa_method
    if ("ruvIII_C_Varying" %in% names(sections)) {
        sections$ruvIII_C_Varying$ruv_number_k <- recorded$ruvIII_C_VaryingFn$ruv_number_k %||%
            recorded$ruv_correction_applied$k
    }
    sections
}

#' The route's workflow type as the configuration records it.
#' @param ... Lists that may hold a `globalParameters` section (the object's arguments, the bus configuration).
#' @return A string, or `NA_character_`.
#' @noRd
studyParameterWorkflowType <- function(...) {
    for (sections in list(...)) {
        value <- sections$globalParameters$workflow_type
        if (is.character(value) && length(value) == 1L && !is.na(value)) return(value)
    }
    NA_character_
}

#' The differential analysis sections with the comparisons, thresholds and significance column of the analysis record;
#' unchanged without a recorded analysis.
#' @param sections The object's argument sections.
#' @param analysis_record The analysis record or NULL.
#' @return The sections.
#' @noRd
studyParameterAnalysedValues <- function(sections, analysis_record) {
    analysis <- analysis_record$analyses$differential_abundance
    tested <- unlist(lapply(analysis$contrasts, function(entry) as.character(entry$full_format %||% entry$contrasts)))
    if (!length(tested)) return(sections)
    value <- function(name) {
        entry <- Find(function(parameter) identical(parameter$name, name), analysis$parameters)
        if (!is.null(entry)) decodeWorkflowRecordValue(entry$value)
    }
    method <- value("significance_method")
    used <- list(contrasts_tbl = data.frame(contrasts = tested, stringsAsFactors = FALSE),
        da_q_val_thresh = value("qvalue"), treat_lfc_cutoff = value("lfc"),
        qvalue_column = if (!is.null(method)) daSignificanceColumn(method))
    for (name in intersect(names(sections), c("differentialAbundanceAnalysis", "differentialAbundanceAnalysisHelper"))) {
        for (field in intersect(names(sections[[name]]), names(used))) {
            if (!is.null(used[[field]])) sections[[name]][[field]] <- used[[field]]
        }
    }
    sections
}

#' `deAnalysisParameters` with the q-value threshold, fold-change cutoff and significance method analysed; without a
#' recorded differential analysis those lines are left out.
#' @param sections Argument or configuration sections.
#' @param analysis_record The analysis record or NULL.
#' @param omic_type The omic, or NULL.
#' @return The sections.
#' @noRd
studyParameterDeValues <- function(sections, analysis_record, omic_type = NULL) {
    section <- sections$deAnalysisParameters
    if (is.null(section)) return(sections)
    analysis <- analysis_record$analyses$differential_abundance
    value <- function(name) {
        entry <- Find(function(parameter) identical(parameter$name, name), analysis$parameters)
        if (!is.null(entry)) decodeWorkflowRecordValue(entry$value)
    }
    method <- value("significance_method")
    # A proteomics, lipidomics or metabolomics analysis records its method only where it is not the earlier rule's.
    if (is.null(method) && !is.null(analysis) && !identical(omic_type, "transcriptomics")) method <- "storey"
    used <- list(de_q_val_thresh = value("qvalue"), da_q_val_thresh = value("qvalue"), treat_lfc_cutoff = value("lfc"),
        lfc_cutoff = NULL, da_significance_method = method)
    for (field in intersect(names(section), names(used))) section[[field]] <- used[[field]]
    sections$deAnalysisParameters <- section
    sections
}

#' The DIA-NN quantity analysed, as one line of study_parameters.txt (DIA routes only; the quantity differs by route).
#' @param workflow_type The route's workflow type.
#' @param record The analysis record, or NULL: on iq MaxLFQ it says what the imputation did (`reportImputationState`).
#' @return A character vector: the line, or none.
#' @noRd
studyParameterQuantityLines <- function(workflow_type, record = NULL) {
    quantity <- switch(workflow_type %||% "",
        DIA = paste("DIA-NN Precursor.Quantity (the report's raw precursor quantity);",
            switch(reportImputationState(reportRecordFacts(record)),
                imputed = "missing peptide values were imputed from technical replicates;",
                none_filled = "the imputation from technical replicates was run and filled no missing value;",
                count_not_recorded = paste("the imputation from technical replicates was run and the number of values",
                    "filled is not recorded;"),
                skipped = "the imputation from technical replicates was skipped, so no missing value was imputed;",
                not_recorded = "whether missing values were imputed is not recorded for this analysis;"),
            "the peptide values are rolled up to protein values with the IQ MaxLFQ method."),
        DIA_LIMPA = paste("DIA-NN Precursor.Normalised (the report's normalised precursor quantity), summed over the charge",
            "states and modified forms of each stripped peptide sequence; protein values are made from the peptide values."),
        return(character(0)))
    c("Quantity Analysed:", "------------------", paste("*", quantity), "")
}

#' A step's outcome from the analysis record (the last step of the operation).
#' @param record The analysis record or NULL.
#' @param operation The step's operation name.
#' @param field The outcome field.
#' @return The value, or NULL.
#' @noRd
studyParameterRecordOutcome <- function(record, operation, field) {
    steps <- Filter(function(step) identical(step$operation, operation), record$steps %||% list())
    if (!length(steps)) return(NULL)
    steps[[length(steps)]]$outcomes[[field]]
}

#' The RUV result of the run a DIA with limpa table was made with, from the table's own record.
#' @param manager The reference-backed session owner.
#' @return The result, or NULL for a table made without RUV-III.
#' @noRd
studyParameterTableRuvResult <- function(manager) {
    withDIAStateScope(manager, function() {
        product <- workflowDaTableState(manager)$record$data$products$ruv_covariates_science
        if (!is.null(product)) hydrateSavedWorkflowEntity(manager$.context$store, product)$value$ruv_result
    })
}

#' The number of proteins the differential analysis tests. After an analysis of the current table: its own record
#' (`tested_proteins`, else the rows of its result tables). Before one: the matrix that would be tested
#' (`studyParameterTestedProteins`). NULL while there is no such table (not normalised, or the correlation filter neither
#' applied nor skipped), for another omic and for a session without a reference-state owner.
#' @param manager The session owner, or NULL.
#' @param record The analysis record, or NULL.
#' @return The count, or NULL.
#' @noRd
studyParameterAnalysedProteins <- function(manager, record) {
    # A proteomics count: the other omics' files state none (as `assertProtSummaryHeadFinal` tells them apart).
    if (!usesDIAReferenceStates(manager) ||
        isTRUE(toupper(manager$workflow_type) %in% toupper(omicsWorkflowTypes()))) return(NULL)
    tryCatch(withDIAStateScope(manager, function() {
        if (identical(workflowDaResultStatus(manager), "current")) {
            analysis <- record$analyses$differential_abundance
            rows <- unique(unlist(lapply(analysis$results, `[[`, "rows")))
            return(analysis$model$tested_proteins %||% if (length(rows) == 1L) rows)
        }
        if (protDaNotNormalised(manager) || protDaCorrelationPending(manager)) return(NULL)
        studyParameterTestedProteins(readWorkflowExecutionComponents(manager, workflowDaTableState(manager)$reference))
    }), error = function(e) {
        cat(sprintf("WORKFLOW ARGS: analysed protein count unavailable: %s\n", conditionMessage(e)))
        NULL
    })
}

#' Whether the saved data hold an enrichment of the current table and analysis
#'
#' Writing the parameters never fails on this question: where it cannot be answered (the project's saved data are closed
#' or no longer there) the answer is FALSE and what depends on it is left out.
#' @param manager A reference-state session owner.
#' @return TRUE or FALSE.
#' @noRd
studyParameterEnrichmentIsCurrent <- function(manager) {
    tryCatch(!is.null(withDIAStateScope(manager, function() diaEnrichmentProduct(manager))), error = function(e) {
        cat(sprintf("WORKFLOW ARGS: enrichment status unavailable: %s\n", conditionMessage(e)))
        FALSE
    })
}

#' The proteins of the matrix `differentialAbundanceAnalysis` would test on a protein object, chosen as it chooses: the
#' quantified EList (DIA with limpa), else the matrix `resolveProtRuvModelInput` names (RUV factors in the model), else
#' the object's own table. The formula given to the resolver does not change which proteins the matrix holds.
#' @param object A `ProteinQuantitativeData`.
#' @return The count.
#' @noRd
studyParameterTestedProteins <- function(object) {
    elist <- object@args$limpa_dpc_quant_results$quantified_elist
    if (!is.null(elist)) return(nrow(elist$E))
    nrow(resolveProtRuvModelInput(object, paste("~ 0 +", object@group_id))$matrix %||% object@protein_quant_table)
}

#' The "Protein Filtering Summary" lines: the proteins after the peptide-count filter and after RUV from the steps in the
#' table's own analysis record, and the number of proteins tested (or to be tested). The workflow's tracked `protein_counts` are not used (a
#' Reset, an Undo or a skipped RUV leaves them behind). A count that is not known is left out (KIT-324: not N/A).
#' @param final The number of proteins tested, or to be tested, or NULL.
#' @param record The analysis record, or NULL.
#' @return A character vector, none when no count is known.
#' @noRd
studyParameterProteinCountLines <- function(final, record) {
    after_qc <- studyParameterRecordOutcome(record, "protein_peptide_count_filter", "proteins_after")
    ruv <- Filter(function(step) isTRUE(step$operation %in% c("normalization-ruv", "protein_ruv_covariates")) &&
        !isFALSE(step$outcomes$ruv_applied), record$steps %||% list())
    after_ruv <- if (length(ruv)) ruv[[length(ruv)]]$outcomes$rows %||% ruv[[length(ruv)]]$dimensions$rows
    known <- function(x) length(x) == 1L && !is.na(x)
    lines <- c(
        if (known(after_qc)) paste("* Proteins after QC filtering:", after_qc),
        if (known(after_ruv)) paste("* Proteins after RUV filtering:", after_ruv),
        if (known(final)) paste("* Final proteins for DE analysis:", final))
    if (!length(lines)) return(character(0))
    c("Protein Filtering Summary:", "-------------------------", lines, "")
}

#' The accession cleanup as the analysis record holds it, for a run whose results did not reach the writer (the
#' worker's peptide cleanup): the last cleanup step's outcome, parameters and counts.
#' @param record The analysis record, or NULL.
#' @return A list shaped as the cleanup results, or NULL without a cleanup step that says whether it was applied.
#' @noRd
studyParameterRecordCleanup <- function(record) {
    steps <- Filter(function(step) isTRUE(step$state %in% c("protein_accession_cleaned", "peptide_accession_cleaned")),
        record$steps %||% list())
    if (!length(steps)) return(NULL)
    step <- steps[[length(steps)]]
    applied <- reportAccessionApplied(list(step = step))
    if (is.na(applied)) return(NULL)
    parameter <- function(name) reportStepParameter(list(step = step), name) %||% "N/A"
    list(cleanup_applied = applied, aggregation_method = parameter("aggregation_method"),
        delimiter_used = parameter("delimiter"), proteins_before = step$outcomes$protein_groups_before,
        proteins_after = step$outcomes$protein_groups_after)
}

#' A cleanup count of the accession cleanup (KIT-324): the results' `proteins_*` (the protein-level cleanup), else the
#' peptide-level cleanup's `protein_groups_*` as its step in the analysis record states them (the results carry none).
#' @param results The accession cleanup results.
#' @param which `"before"` or `"after"`.
#' @param record The analysis record, or NULL.
#' @return The count, or `"N/A"`.
#' @noRd
studyParameterCleanupCount <- function(results, which, record = NULL) {
    results[[paste0("proteins_", which)]] %||%
        studyParameterRecordOutcome(record, "peptide_accession_cleanup", paste0("protein_groups_", which)) %||% "N/A"
}

#' The record's facts for study_parameters.txt: of the record; in the application with no record to be had, facts that
#' say nothing (every step "not recorded"); for a scripted call with no record, NULL (the file is as before).
#' @noRd
studyParameterFacts <- function(analysis_record, manager) {
    if (!is.null(analysis_record)) return(reportRecordFacts(analysis_record))
    if (!inherits(manager, "DIAStateAdapter") || !usesDIAReferenceStates(manager)) return(NULL)
    list(complete = FALSE, steps = list(), states = character(), unnamed = NULL)
}

#' The proteomics filter, imputation and normalisation sections, each with its step's name on the pages and the states
#' that say it ran. Argument records of functions and general settings are not steps and are not listed.
#' @noRd
studyParameterSteps <- function(workflow_type) {
    step <- function(name, ...) list(name = name, states = c(...))
    between <- step("Between-Sample Normalisation", "normalized", "ruv_corrected", "protein_normalised")
    correlation <- step("Correlation filter", "correlation_filtered")
    # RUV is read from the outcomes, not from a state
    ruv <- step("RUV-III")
    list(srlQvalueProteotypicPeptideClean = step("Q-Value Filter", "qvalue_filtered"),
        filterMinNumPeptidesPerProtein = if (identical(workflow_type, "DIA_LIMPA"))
            step("Peptide Count Filter", "peptide_count_filtered", "protein_peptide_filtered") else
            step("Protein Evidence", "protein_peptide_filtered"),
        rollUpPrecursorToPeptide = step("Precursor Rollup", "precursor_rollup"),
        peptideIntensityFiltering = step("Intensity Filter", "intensity_filtered"),
        filterMinNumPeptidesPerSample = step("Sample Quality", "sample_filtered"),
        removePeptidesWithOnlyOneReplicate = step("Replicate Filter", "replicate_filtered"),
        peptideMissingValueImputation = step("Imputation", "imputed"),
        chooseBestProteinAccession = step("Accession Cleanup", "protein_accession_cleaned", "peptide_accession_cleaned"),
        removeRowsWithMissingValuesPercent = step("Protein Intensity Filter", "protein_intensity_filtered"),
        removeProteinsWithOnlyOneReplicate = step("Protein Replicate Filter", "protein_replicate_filtered"),
        limpaDpcQuant = step("DPC Quantification", "protein_dpc_quant"),
        limpaProteinNormalisation = step("Between-Sample Normalisation", "protein_normalised"),
        normaliseBetweenSamples = between, pearsonCorForSamplePairs = correlation, proteinTechRepCorrelation = correlation,
        ruvCovariates = ruv, ruvIII_C_Varying = ruv)
}

#' Whether one of these steps is in the analysed table's line: TRUE, FALSE, or NA where the record does not say.
#' @noRd
studyParameterStepApplied <- function(facts, states) {
    if (!length(states)) {
        steps <- Filter(function(step) isTRUE(step$operation %in% c("normalization-ruv", "protein_ruv_covariates")), facts$steps)
        applied <- vapply(steps, function(step) isTRUE(step$outcomes$ruv_applied), logical(1))
        if (any(applied)) return(TRUE)
        recorded <- any(vapply(steps, function(step) isFALSE(step$outcomes$ruv_applied), logical(1)))
        return(if (recorded || isTRUE(facts$complete)) FALSE else NA)
    }
    applied <- vapply(states, function(state) reportStep(facts, state)$applied, logical(1))
    if (any(applied %in% TRUE)) TRUE else if (anyNA(applied)) NA else FALSE
}

#' Keep study_parameters.txt to the analysed table's own line (DRAFT wording, VAL-41): a section whose step was not
#' applied is replaced by one line; where the record does not say, it keeps its settings and is marked.
#' @param s4_params,config_list The two sets of sections.
#' @param facts `studyParameterFacts()`, or NULL (nothing changes).
#' @param workflow_type The route's workflow type.
#' @return `list(s4_params, config_list, lines, unknown)`: the lines for the steps not applied, and the step's name of
#'   each section the record does not speak of.
#' @noRd
studyParameterStepSections <- function(s4_params, config_list, facts, workflow_type) {
    out <- list(s4_params = s4_params, config_list = config_list, lines = character(), unknown = character())
    if (is.null(facts)) return(out)
    steps <- studyParameterSteps(workflow_type)
    present <- intersect(names(steps), c(names(s4_params), names(config_list)))
    applied <- vapply(present, function(section) studyParameterStepApplied(facts, steps[[section]]$states), logical(1))
    left <- present[applied %in% FALSE]
    out$s4_params <- s4_params[!names(s4_params) %in% left]
    out$config_list <- config_list[!names(config_list) %in% left]
    names_of <- function(sections) vapply(sections, function(section) steps[[section]]$name, "")
    if (length(left)) out$lines <- paste0(unique(unname(names_of(left))), ": not applied in this analysis")
    out$unknown <- stats::setNames(unname(names_of(present[is.na(applied)])), present[is.na(applied)])
    out
}

#' Put above the settings of a step the record does not speak of the line that says so. The line starts with "#", which
#' the reports' reader of the file passes over, so they read the settings as before.
#' @param lines The "Workflow Parameters" block.
#' @param unknown Step names by section name.
#' @noRd
studyParameterMarkUnknown <- function(lines, unknown) {
    for (section in names(unknown)) {
        note <- paste0("  # ", unknown[[section]],
            ": not recorded whether this step was applied. Settings of the project:")
        headers <- c(sprintf("[%s]", section), paste0(section, ":"),
            paste0(tools::toTitleCase(gsub("[._]", " ", section)), ":"))
        for (at in rev(which(lines %in% headers))) lines <- append(lines, note, after = at)
    }
    lines
}

#' The lipidomics and metabolomics status blocks, from the record. A step the record does not speak of is "not
#' recorded", never "No" or "Not Applied"; RUV factors that are in the model are said so (DRAFT wording). "* Whether
#' applied" is not a key the reports read; the RUV line keeps the "* Status" key they read.
#' @param lines The file's lines.
#' @param facts `studyParameterFacts()`, or NULL (nothing changes).
#' @return `lines`.
#' @noRd
studyParameterOmicsStatus <- function(lines, facts) {
    if (is.null(facts)) return(lines)
    operations <- vapply(facts$steps, function(step) as.character(step$operation %||% ""), "")
    replace_in <- function(heading, old, new) {
        start <- match(heading, lines)
        if (is.na(start) || is.null(new)) return()
        at <- start + 2L
        if (identical(lines[[at]], old)) lines[[at]] <<- new
    }
    unrecorded <- function(pattern) if (!isTRUE(facts$complete) && !any(grepl(pattern, operations))) "* Whether applied: not recorded"
    replace_in("ITSD Normalization:", "* Applied: No", unrecorded("_itsd_normalisation$"))
    replace_in("Log Transformation:", "* Applied: No", unrecorded("_log2$"))
    ruv <- facts$steps[grepl("_ruv$", operations)]
    outcomes <- if (length(ruv)) ruv[[length(ruv)]]$outcomes
    # The lipid and metabolite steps record `k_per_assay`; an assay recorded as not corrected had no factor.
    k <- unlist(outcomes$ruv_k_per_assay %||% outcomes$k_per_assay)
    k[names(k) %in% names(Filter(isFALSE, outcomes$ruv_applied_per_assay))] <- 0
    applied <- unlist(outcomes$ruv_applied_per_assay %||% outcomes$ruv_applied)
    # One answer, from the record; the reports read this "* Status" line.
    words <- if (length(unlist(outcomes$ruv_design)) && any(k > 0, na.rm = TRUE)) {
        paste0("RUV factors in the model: ",
            if (length(k) == 1L) k else paste0(k, " (assay ", names(k), ")", collapse = ", "), "; values tested not corrected")
    } else if (any(applied)) "Applied" else if (length(applied) || (length(k) && all(k %in% 0))) "Not Applied"
    heading <- match("RUV-III Batch Correction:", lines)
    if (!is.na(heading)) {
        at <- heading + 2L
        # A silent record leaves what the table says, and cannot make "Not Applied" out of nothing.
        if (is.null(words) && identical(lines[[at]], "* Status: Not Applied") &&
            (length(ruv) || !isTRUE(facts$complete))) words <- "not recorded"
        if (!is.null(words)) lines[[at]] <- paste("* Status:", words)
    }
    lines
}

#' The "* Applied:" line of a setting read from the table: a value that could not be read (NA) is not "No".
#' @noRd
studyParameterAppliedLine <- function(applied) {
    if (isTRUE(is.na(applied))) return("* Whether applied: not recorded")
    paste("* Applied:", ifelse(isTRUE(applied), "Yes", "No"))
}

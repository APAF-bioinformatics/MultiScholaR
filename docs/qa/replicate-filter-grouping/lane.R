# D13 measurement (no package code changed): the classic DIA route in process, by the application's own step functions in
# the application's order. Adapted from .github/k437/k209-journey.R (the paper's Figure 3 lane). The only settings that
# vary between arms are the peptide Replicate Filter's column and, in the supplementary arms, "Min Groups Required".
lane_ns <- asNamespace("MultiScholaR")
lane_env <- new.env(parent = lane_ns)
quiet <- function(...) invisible(NULL)

lane_run <- function(report, fasta, design, contrasts, column, min_groups, work, organism = "Homo sapiens", taxon = 9606) {
    label <- "d13"
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    dirs <- setupDirectories(base_dir = file.path(work, "project"), omic_types = "proteomics", label = label, force = TRUE, reuse_existing = TRUE)
    assign("project_dirs", dirs, envir = globalenv())
    paths <- dirs[[1L]]
    paths$time_dir <- paths$time_dir %||% file.path(paths$publication_graphs_dir, "filtering_qc")
    dir.create(paths$time_dir, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv()); session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    w <- new.env(parent = emptyenv())
    w$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    w$tab_status <- list(); w$processing_log <- list(); w$qc_params <- list()
    initializeDIANativeImport(w, paths, session, "diann", "DIA")
    m <- w$state_manager
    scoped <- function(code) withDIAStateScope(m, function() force(code))
    scoped({
        inputs <- c(diann_report = report, fasta = fasta)
        registerDIAInputFiles(m, inputs)
        imported <- importDIANNData(report)
        applyProtImportResultToWorkflow(w, imported, "diann", fasta, sanitizeNames = TRUE, logInfo = quiet, showNotification = quiet)
        imported <- NULL
        releaseDIAWorkingReference(m, w$data_tbl)
        processProtImportFastaData(workflowData = w, fastaPath = fasta, organismName = organism, experimentPaths = paths, logInfo = quiet, logWarn = quiet)
        loadProtImportConfigurationResources(workflowData = w, experimentPaths = paths, useShinyFiles = FALSE, readConfig = readProtGuiConfig,
            updateStatus = quiet, messageFn = quiet, showNotification = quiet, logInfo = quiet, logError = quiet)
        finalizeProtImportSetupState(w, getDIAImportMetadata(m), "diann", basename(report), basename(fasta), taxon, organism)
        completeDIAInputFiles(m)
    })
    scoped({
        runs <- gtools::mixedsort(as.character(getDIAImportMetadata(m)$samples$Run))
        raw <- tibble::tibble(Run = runs, group = NA_character_, factor1 = NA_character_, factor2 = NA_character_,
            factor3 = NA_character_, batch = NA_character_, replicates = NA_integer_, tech_reps = NA_integer_)
        # the builder's own assignment, one condition at a time, starting number 1 (its default)
        for (g in unique(design$group)) {
            stopifnot(all(design$sample[design$group == g] %in% raw$Run))
            raw <- applyOmicsDesignMetadataAssignment(raw, design$sample[design$group == g], g, "", "", 1L)
        }
        contrast_data <- data.frame(contrast_name = paste0(contrasts[, 1L], ".vs.", contrasts[, 2L]), numerator = contrasts[, 1L],
            denominator = contrasts[, 2L], stringsAsFactors = FALSE)
        formula <- w$config_list$deAnalysisParameters$formula_string
        saved <- buildProtDesignSaveResultsPayload(designMatrix = raw, currentRemovedSamples = character(0), dataCln = w$data_cln,
            contrastData = contrast_data, configList = w$config_list, formulaString = formula)
        saved$data_reference <- saveDIAOwnedValue(saved$data_cln, "design-assigned")
        saved["data_cln"] <- list(NULL)
        hydrateProtDesignBuilderResults(saved, w)
        persistProtDesignBuilderArtifacts(results = saved, workflowData = w, sourceDir = paths$source_dir)
        buildProtDesignStateCheckpoint(workflowData = w, workflowType = m$workflow_type, actionLabel = "Save Design")
    })
    cfg <- w$config_list
    cutoff_sample <- as.numeric(cfg$filterMinNumPeptidesPerSample$peptides_per_sample_cutoff)
    kept <- list()
    pep <- function(step) {
        d <- lane_peptides(m)
        keys <- unique(paste(d$Protein.Ids, d$Stripped.Sequence, sep = "|"))
        kept[[step]] <<- list(peptides = keys, proteins = unique(as.character(d$Protein.Ids)))
    }
    prot <- function(step) {
        o <- readDIAExecutionComponents(m, getDIAStateReference(m), fields = c("protein_quant_table", "design_matrix"))
        kept[[step]] <<- list(proteins = unique(as.character(o@protein_quant_table[[o@protein_id_column]])))
        o
    }
    cut <- .diaNnIdentificationQvalueCutoff
    # each step's progress figure is published as the tab does: a later step refuses while one is pending
    showp <- function(result, step) scoped(publishDIAQvalueOutput(m, result, list(data = result$filteringSummary %||% result$filteredS4@peptide_data,
        step_name = step, omic_type = "proteomics", experiment_label = label, return_grid = TRUE, overwrite = TRUE, project_dirs = dirs), updateProteinFiltering))
    showp(scoped(runPeptideQvalueApplyStep(w, cut, cut, TRUE)), "2_qval_filtered"); scoped(pep("qvalue"))
    showp(scoped(runProteinPeptideApplyStep(w, 1, 2)), "3_protein_peptide_filtered"); scoped(pep("evidence"))
    showp(scoped(runDIAReferencePrecursorRollup(w)), "4_precursor_rollup"); scoped(pep("rollup"))
    # Presence by condition after the rollup, before any filter that counts runs
    presence <- scoped({
        d <- lane_peptides(m)
        d <- unique(data.frame(protein = as.character(d$Protein.Ids), peptide = as.character(d$Stripped.Sequence), run = as.character(d$Run)))
        d$group <- w$design_matrix$group[match(d$run, w$design_matrix$Run)]
        d
    })
    showp(scoped(runPeptideIntensityApplyStep(w, FALSE, 2, min_groups, 1)), "5_intensity_filtered"); scoped(pep("intensity"))
    showp(scoped(runPeptideSampleApplyStep(w, cutoff_sample)), "6_sample_filtered"); scoped(pep("sample"))
    showp(scoped(runPeptideReplicateApplyStep(w, column)), "7_replicate_filtered"); scoped(pep("replicate"))
    showp(scoped(runPeptideImputationStep(w, as.numeric(cfg$peptideMissingValueImputation$proportion_missing_values))), "8_imputed")
    show <- function(result, step, object = NULL) scoped(publishDIAProteinProgress(result, step, "proteomics", label, updateProteinFiltering, object))
    iq <- scoped(runProteinIqRollupApplyStep(w, paths, showNotificationFn = quiet)); show(iq, "9_protein_s4_created", iq$proteinObj); scoped(prot("iq"))
    show(scoped(runProteinAccessionCleanupStep(w, ";", "mean")), "10_protein_accession_cleaned"); scoped(prot("accession"))
    show(scoped(runProteinIntensityFilterApplyStep(w, FALSE, 2, min_groups, 1)), "11_protein_intensity_filtered"); scoped(prot("protein_intensity"))
    show(scoped(runProteinDuplicateRemovalStep(w, "mean")), "12_duplicates_removed")
    show(scoped(runProteinReplicateFilterApplyStep(w, paths, "group", 4)), "13_protein_replicate_filtered"); final <- scoped(prot("protein_replicate"))
    nd <- new.env(parent = emptyenv())
    grouping <- function() "group"
    settings <- list(norm_method = cfg$normaliseBetweenSamples$method, ruv_mode = "skip", auto_percentage_min = 1, auto_percentage_max = 20,
        separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE, ruv_percentage = 5, ruv_k = NA,
        color_variable = NULL, shape_variable = NULL)
    runDIAReferenceNormalization(settings, w, nd, paths, "proteomics", label, quiet, quiet, grouping)
    runDIAReferenceCorrelation(w, nd, paths, 0.5, FALSE, "proteomics", label, grouping, function() list(color_var = "group", shape_var = "group"))
    da <- scoped({
        dd <- new.env(parent = emptyenv())
        dd$current_s4_object <- getDIAStateReference(m)
        dd$contrasts_available <- w$contrasts_tbl$contrasts
        ds <- list(formula_string = cfg$deAnalysisParameters$formula_string, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0,
            da_significance_method = "bh")
        manifest <- runDIAReferenceDaAnalysis(ds, dd, w, paths, contrasts = w$contrasts_tbl, annotations = w$uniprot_dat_cln, publish = FALSE)
        lane_da_tables(m, manifest)
    })
    params <- list(formula = cfg$deAnalysisParameters$formula_string, norm = settings$norm_method, ruv = "none", sample_cutoff = cutoff_sample,
        design = w$design_matrix[, c("Run", "group", "replicates")])
    list(kept = kept, presence = presence, da = da, params = params, final = final@protein_quant_table)
}
lane_peptides <- function(m) {
    o <- readDIAExecutionComponents(m, getDIAStateReference(m), fields = "peptide_data")
    d <- o@peptide_data
    data.frame(Run = as.character(d[[o@sample_id]]), Protein.Ids = as.character(d[[o@protein_id_column]]),
        Stripped.Sequence = as.character(d[[o@peptide_sequence_column]]))
}
lane_da_tables <- function(m, manifest) {
    do.call(rbind, lapply(names(manifest$results), function(name) {
        d <- as.data.frame(readDIAContrastOutput(manifest$results[[name]], "da_proteins_long")$da_proteins_long)
        id <- manifest$protein_id_column
        data.frame(contrast = name, protein = as.character(d[[id]]), lfc = d$log2FC, p = d$raw_pvalue, adj = d$fdr_value_bh_adjustment)
    }))
}
environment(lane_run) <- environment(lane_peptides) <- environment(lane_da_tables) <- lane_env
assign("lane_peptides", lane_peptides, envir = lane_env); assign("lane_da_tables", lane_da_tables, envir = lane_env)
assign("quiet", quiet, envir = lane_env)

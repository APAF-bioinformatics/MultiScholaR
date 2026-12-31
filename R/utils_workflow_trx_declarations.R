# KIT-095: the transcriptomics binding of the shared omics declaration core (utils_workflow_omics_declarations.R), the
# step map `kit-001/step-map-trx.json`. KIT-093's kernels (R/func_trx_*.R) are called unchanged; only the DE kernel is
# taken as its two halves, the fit and the test, so that one saved fit serves one declaration per contrast (the step map's
# kernel_observations). States hold the count table and the design; logCPM, the grid, the RUVs display matrix, the DE
# results and the RUVIII matrix are products. Nothing here reads GUI inputs, the global environment or a Shiny session.

transcriptomicsOperationFields <- c("count_data", "design_matrix")

#' The merge rules of a partitioned transcriptomics declaration: the count table concatenates, the design is kept.
#' @noRd
transcriptomicsPartitionMerge <- c(count_data = "concatenate", design_matrix = "design")

#' The grid's declared parameters after its dependency `logcpm`.
#' @noRd
trxRuvGridParameterNames <- c("ruv_mode", "percentage_min", "percentage_max", "percentage_step", "k_penalty_weight", "manual_k",
    "manual_percentage")

#' The counts the legacy RUVs step may estimate its factors on (KIT-318, VAL-643): the default first, `raw` the earlier rule.
#' @noRd
TRX_RUV_ESTIMATION_COUNTS <- c("upper_quartile", "raw")

#' The grid's parameters with the notebook's values as defaults (rmd:248-298; KIT-093's trxRuvGrid defaults).
#' @param ruv_mode `automatic` (the notebook) or `manual`; there is no skip mode.
#' @return The named list `trx_ruv_grid` takes after `logcpm`.
#' @noRd
trxRuvGridParameters <- function(ruv_mode = "automatic", percentage_min = 5, percentage_max = 30, percentage_step = 5,
                                 k_penalty_weight = 0.05, manual_k = NA_integer_, manual_percentage = NA_real_) {
    list(ruv_mode = ruv_mode, percentage_min = percentage_min, percentage_max = percentage_max, percentage_step = percentage_step,
        k_penalty_weight = k_penalty_weight, manual_k = manual_k, manual_percentage = manual_percentage)
}

#' The declared parameters of a RUV design other than today's grid (KIT-129 W4), after the dependency `logcpm`.
#' @noRd
trxRuvDesignParameterNames <- c("ruv_design", "ruv_k", "ruv_k_rule", "ruv_control_ids", "ruv_k_seed")

#' The parameters of a declared RUV design (KIT-129 W4).
#' @param ruv_design One of `TRX_RUV_DESIGNS`.
#' @param ruv_k The number of factors, already resolved: a whole number, 0 when the rule found no factor. Not given for
#'   `none`.
#' @param ruv_k_rule The rule that gave `ruv_k`, recorded with it: `num_sv_be` (the estimated count), `sweep_bounded`
#'   (today's grid estimate) or `user`.
#' @param ruv_control_ids The supplied control gene ids, for `supplied_controls`; kept sorted and unique, so one list
#'   is one identity whatever its order.
#' @param ruv_k_seed KIT-129 item 3: the seed of the estimated count, read only when the kernel estimates k (`ruv_k_rule
#'   = "num_sv_be"` with no `ruv_k`); NA there is the default seed.
#' @return The named list the declared `trx_ruv_grid` takes after `logcpm`, in its canonical form
#'   (`trxCanonicalRuvDesignParameters`).
#' @noRd
trxRuvDesignParameters <- function(ruv_design, ruv_k = NA_integer_, ruv_k_rule = NA_character_, ruv_control_ids = character(),
                                   ruv_k_seed = NA_integer_) {
    trxCanonicalRuvDesignParameters(list(ruv_design = ruv_design, ruv_k = ruv_k, ruv_k_rule = ruv_k_rule, ruv_control_ids = ruv_control_ids,
        ruv_k_seed = ruv_k_seed))
}

#' The declared parameters in one form (KIT-129 audit F-07), so a product's identity and its recorded settings do not
#' depend on how the parameters were passed: `ruv_k` an integer (2 and 2L are one k; NA when absent, and for the design
#' `none`, which takes no k), `ruv_k_rule` NA when absent, `ruv_control_ids` `trxCanonicalControlIds`' list,
#' `ruv_k_seed` an integer when the kernel estimates k (the default seed when absent) and NA otherwise. The
#' design and the rule are checked by `trxChooseRuvDesign`, not here.
#' @param parameters A list with the names of `trxRuvDesignParameterNames`; other elements are not returned.
#' @return The five parameters. Refuses `trx_ruv_design_invalid` when `ruv_k` is given and is not one whole number of
#'   0 or more: a fractional k is never rounded.
#' @noRd
trxCanonicalRuvDesignParameters <- function(parameters) {
    k <- parameters$ruv_k
    absent <- is.null(k) || (length(k) == 1L && is.na(k))
    if (!absent && !checkmate::test_count(k)) {
        trxAbort(sprintf("ruv_k must be one whole number of 0 or more, not %s", substr(deparse1(k), 1L, 40L)), c("trx_ruv_design_invalid", "trx_error"))
    }
    none <- parameters$ruv_design %in% TRX_RUV_DESIGNS_WITHOUT_FACTORS
    rule <- parameters$ruv_k_rule %||% NA_character_
    # KIT-129 item 3: the seed is part of the identity only when the kernel estimates k.
    estimated <- !none && absent && identical(rule, "num_sv_be")
    seed <- parameters$ruv_k_seed
    seed_absent <- is.null(seed) || (length(seed) == 1L && is.na(seed))
    if (!seed_absent && (!estimated || !checkmate::test_int(seed))) {
        trxAbort("ruv_k_seed is one whole number, given only when the kernel estimates k (ruv_k_rule num_sv_be with no ruv_k)",
            c("trx_ruv_design_invalid", "trx_error"))
    }
    c(list(ruv_design = parameters$ruv_design, ruv_k = if (absent || (none && k == 0)) NA_integer_ else as.integer(round(k)),
        ruv_k_rule = rule, ruv_control_ids = trxCanonicalControlIds(parameters$ruv_control_ids),
        ruv_k_seed = if (estimated) as.integer(if (seed_absent) RUV_FACTOR_COUNT_SEED else seed) else NA_integer_),
        # KIT-314: the batch designs name the design's batch column (absent for every other design).
        if (!is.null(parameters$ruv_batch_column)) list(ruv_batch_column = parameters$ruv_batch_column))
}

#' Refuse today's grid when its request carries a declared design's parameter (KIT-129 audit F-02). The declared
#' choice shares the operation's name, so a request with both parameter sets would otherwise run today's grid and drop
#' the declared design without a word. `ruv_k_seed` is the seed parameter of the shared k rule (KIT-129 W6).
#' The guard is the kernel's: a request whose today's product is already saved on the source is a hit of
#' `runSavedOperation` (the identity reads the declared names alone) and is returned without reaching it. Refusing
#' that too is the registration's parameter validation (the later wiring's). The class is the tab's
#' (`trx_ruv_grid_declared_parameters`, first, so its text is unchanged), then `trx_error` and the legacy refusal of
#' every omic, `workflow_execution_invalid` (KIT-129 item 1).
#' @noRd
trxRefuseDeclaredRuvParameters <- function(parameters) {
    declared <- intersect(c(trxRuvDesignParameterNames, "ruv_k_seed"), names(parameters))
    if (!length(declared)) return(invisible(NULL))
    trxAbort(sprintf("today's RUV grid was asked with the declared-design parameter(s) %s: it runs no declared design and does not ignore one",
        paste(declared, collapse = ", ")), c("trx_ruv_grid_declared_parameters", "trx_error", "workflow_execution_invalid"))
}

# ---------------------------------------------------------------------------------------------------------------
# Tables, products and the template.
# ---------------------------------------------------------------------------------------------------------------

#' A genes-by-runs matrix as a saved table's frame: `GeneID`, then one column per run.
#' @noRd
trxMatrixTable <- function(m) data.frame(GeneID = rownames(m) %||% character(), m, check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)

#' A saved matrix table read back as the genes-by-runs matrix it was written from.
#' @param reference The saved table's reference.
#' @noRd
trxSavedMatrix <- function(manager, reference) {
    table <- materializeWorkflowTable(manager$.context, reference)
    m <- as.matrix(table[, setdiff(names(table), "GeneID"), drop = FALSE])
    rownames(m) <- table$GeneID
    m
}

#' The reference of a product the session roots, by its entity id (a declared dependency parameter).
#' @noRd
trxProductReference <- function(manager, entity_id) {
    reference <- if (is.character(entity_id) && length(entity_id) == 1L) manager$.context$snapshot$products[[entity_id]]
    if (is.null(reference)) cli::cli_abort("the transcriptomics product {.val {entity_id}} is not in the session", class = "workflow_operation_parameters")
    reference
}

#' The value of a product the session roots, by its entity id or its reference.
#' @noRd
trxProductValue <- function(manager, product) {
    reference <- if (isSavedWorkflowReference(product)) product else trxProductReference(manager, product)
    hydrateSavedWorkflowEntity(manager$.context$store, reference)$value
}

#' The RUVs step's product of a state (the corrected matrix, W, k and the logCPM and grid it used).
#' @noRd
trxStateRuvs <- function(manager, reference) {
    product <- readWorkflowStateMetadata(manager, reference)$data$products$trx_ruvs_science
    if (!isSavedWorkflowReference(product)) cli::cli_abort("the state has no RUVs result", class = "workflow_execution_invalid")
    hydrateSavedWorkflowEntity(manager$.context$store, product)$value
}

#' The supplied controls a RUVs state removed at the end of its step (KIT-312, VAL-553), from the step's recorded outcome:
#' empty for a state made without the marker (a 0.9.1 product) or without a list, so those readers see what they saw.
#' @param ruvs The RUVs step's product value (`trxStateRuvs`).
#' @noRd
trxRemovedControls <- function(ruvs) as.character(ruvs$outcomes$ruv_controls_removed %||% character())

#' A genes-by-runs matrix without the removed controls (KIT-312).
#' @noRd
trxWithoutRemovedControls <- function(matrix, removed) {
    if (!length(removed)) return(matrix)
    matrix[!rownames(matrix) %in% removed, , drop = FALSE]
}

#' The template of a partitioned variant (KIT095-F05): the stored design and slots with each count table as its zero-row
#' prototype. The class's validity refuses an object with empty counts (a zero library), so the object is built without
#' it, and nothing here calls edgeR (DGEList refuses zero rows).
#' @noRd
trxReadTemplate <- function(manager, source) {
    context <- manager$.context
    spec <- readWorkflowStateMetadata(manager, source)$data
    prototype <- function(component) {
        scope <- newWorkflowTableReadScope(context$store, component, metadata_only = TRUE)
        on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
        readSavedWorkflowTablePrototype(scope)
    }
    object <- methods::new("TranscriptomicsAssayData")
    for (slot in intersect(names(spec$slots), methods::slotNames(object))) methods::slot(object, slot, check = FALSE) <- spec$slots[[slot]]
    methods::slot(object, "design_matrix", check = FALSE) <- materializeWorkflowTable(context, spec$components$design_matrix)
    methods::slot(object, "count_data", check = FALSE) <- lapply(spec$components$count_data, prototype)
    attr(object, "dia_component_source") <- source
    attr(object, "dia_execution_fields") <- "design_matrix"
    object
}

#' The design-ordered counts of a page of the count table.
#' @noRd
trxPageCounts <- function(page, runs, id_column) {
    m <- as.matrix(page[, runs, drop = FALSE])
    # as.matrix of a frame with no rows is logical; the template's output types are the counts'.
    if (!nrow(m)) storage.mode(m) <- "double"
    rownames(m) <- omicsIdsAsText(page[[id_column]])
    m
}

#' The whole read a partitioned variant's pre-pass makes: the validated inputs of the source state.
#' @noRd
trxSourceInputs <- function(binding, store) {
    object <- readWorkflowExecutionComponents(store$manager, store$source, fields = binding$fields)
    c(trxAssayInputs(object), list(id_column = object@gene_id_column))
}

# ---------------------------------------------------------------------------------------------------------------
# The expression filter (row, given the pre-pass statistics).
# ---------------------------------------------------------------------------------------------------------------

#' The filter's value: the gene counts at each stage and its global statistics.
#' @noRd
trxFilterValue <- function(before, after_expr, after_var, statistics) {
    list(counts = list(before = before, after_filter_by_expr = after_expr, after_zero_variance = after_var),
        effective_lib_size = statistics$effective_lib_size, min_sample_size = statistics$min_sample_size,
        median_lib_size = statistics$median_lib_size)
}

#' The expression filter (rmd:166-175): `filterByExpr` on TMM-scaled library sizes, then the zero-variance rows.
#' @noRd
trxExpressionFilterOperation <- function(binding, protected = FALSE) {
    label <- "trx-expression-filtered"
    declaration <- newOmicsOperation(binding, "trx_expression_filter", "row",
        parameters = if (protected) QC_PROTECTED_IDENTITY_PARAMETERS else character(),
        product_type = "trx.expression_filter_result",
        global_statistics = c(effective_lib_size = "lib.size x the TMM factors of the unfiltered counts (a whole read)",
            median_lib_size = "the median effective library size; the CPM cutoff is min.count / median x 1e6",
            min_sample_size = "the smallest group size with filterByExpr's large.n / min.prop adjustment",
            filter_defaults = "filterByExpr's min.count 10, min.total.count 15, large.n 10, min.prop 0.7"),
        kernel = function(object, parameters, store) {
            x <- trxAssayInputs(object)
            listed <- qcProtectedFeatures(parameters)
            f <- trxExpressionFilter(x$counts, x$design$group, protected = listed,
                excluded = colnames(x$counts) %in% omicsExcludedRuns(x$design, object@sample_id))
            kept <- which(f$keep_expr)[f$keep_var]
            table <- object@count_data[[1L]][kept, , drop = FALSE]
            rownames(table) <- NULL
            object@count_data[[1L]] <- table
            # KIT-312: the controls the filter protected stay in the state for the RUV step's consistency check.
            if (length(listed)) {
                object@args[[QC_PROTECTED_ARGS_KEY]] <- listed
                survivors <- which(f$keep_expr)[f$keep_var]
                rescued <- survivors[f$rescued_expr[survivors]]
                object <- qcSetKeptByExemption(object, "trx_expression_filter", qcKeptByExemption(rownames(x$counts)[rescued],
                    rownames(x$counts)[rescued][rowSums(is.finite(x$counts[rescued, , drop = FALSE])) == ncol(x$counts)]))
            }
            c(list(final = store$checkpoint(object, label)), trxFilterValue(nrow(x$counts), sum(f$keep_expr), length(kept), f))
        })
    declaration$partitioned <- function(parameters, store) trxPartitionedFilter(binding, store, label, qcProtectedFeatures(parameters))
    declaration
}

#' The filter's partitioned variant: the pre-pass reads the counts once for the effective library sizes (TMM is a whole
#' read); each page is then `filterByExpr` with those sizes fixed, and its zero-variance rows (step map: exact).
#' @noRd
trxPartitionedFilter <- function(binding, store, label, protected = character()) {
    requireOptionalPackage("edgeR", "the transcriptomics expression filter")
    x <- trxSourceInputs(binding, store)
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = x$counts, group = x$design$group), method = "TMM")
    effective <- dge$samples$lib.size * dge$samples$norm.factors
    statistics <- list(effective_lib_size = effective, min_sample_size = trxFilterMinSampleSize(x$design$group),
        median_lib_size = stats::median(effective))
    runs <- colnames(x$counts)
    group <- x$design$group
    excluded <- runs %in% omicsExcludedRuns(x$design, "Run")
    if (any(excluded)) statistics$min_sample_size <- trxFilterMinSampleSize(group[!excluded])
    if (any(excluded)) statistics$median_lib_size <- stats::median(effective[!excluded])
    id_column <- x$id_column
    x <- dge <- NULL
    kept_expr <- 0L
    exempt <- list()
    page_filter <- function(page) {
        if (!nrow(page)) return(page)
        m <- as.matrix(page[, runs, drop = FALSE])
        keep <- if (!any(excluded)) edgeR::filterByExpr(m, group = group, lib.size = effective) else
            trxFilterKeepCounted(m, excluded, effective, statistics)
        # KIT-312: the supplied controls are exempt from this mask only (the zero-variance rule below still applies).
        passed <- keep
        if (length(protected)) keep <- keep | as.character(page[[id_column]]) %in% protected
        kept_expr <<- kept_expr + sum(keep)
        variable <- if (any(keep)) apply(m[keep, !excluded, drop = FALSE], 1, stats::var) > 0 else logical()
        out <- page[which(keep)[variable], , drop = FALSE]
        if (length(protected)) {
            rescued <- which(keep & !passed)
            rescued <- rescued[rescued %in% which(keep)[variable]]
            exempt[[length(exempt) + 1L]] <<- qcKeptByExemption(as.character(page[[id_column]])[rescued],
                as.character(page[[id_column]])[rescued][rowSums(is.finite(m[rescued, , drop = FALSE])) == ncol(m)])
        }
        rownames(out) <- NULL
        out
    }
    run <- omicsRunPartitioned(binding, store, function(template) {
        if (length(protected)) template@args[[QC_PROTECTED_ARGS_KEY]] <- protected
        template
    }, label,
        write_assay = function(assay, component, prototype, template, partition) partition$write_rows(partition$prototype, page_filter),
        finish = function(result) qcSetKeptByExemption(result, "trx_expression_filter", qcCombineKeptByExemption(exempt)))
    rows <- function(tables) as.integer(tables[[1L]]$metadata$shape[[1L]])
    c(list(final = run$final), trxFilterValue(rows(run$source_tables), kept_expr, rows(run$tables), statistics))
}

# ---------------------------------------------------------------------------------------------------------------
# TMM and logCPM, the RUV grid, RUVs (products and the RUVs state).
# ---------------------------------------------------------------------------------------------------------------

#' TMM factors and the TMM logCPM of the filtered counts (rmd:178-180), a product: the logCPM as a saved table and edgeR's
#' samples table. The raw logCPM is not stored (trx_qc_figures computes it for stage raw).
#' @noRd
trxTmmLogCpmOperation <- function(binding) {
    declaration <- newOmicsOperation(binding, "trx_tmm_logcpm", "whole_matrix", parameters = character(),
        product_type = "trx.tmm_logcpm", output_class = NULL, fixed = list(method = "TMM", prior_count = 2),
        global_statistics = c(lib_size = "the filtered library sizes x the filtered TMM factors (a whole read), prior.count 2"),
        kernel = function(object, parameters, store) {
            x <- trxAssayInputs(object)
            n <- trxTmmLogCpm(x$counts, x$design$group)
            list(log_cpm = store$table(trxMatrixTable(n$log_cpm_tmm)), samples = n$norm_factors_filtered)
        })
    declaration$partitioned <- function(parameters, store) trxPartitionedLogCpm(binding, store)
    declaration
}

#' The logCPM's partitioned variant: the TMM factors in the pre-pass, then the logCPM table written page by page with the
#' library sizes fixed (cpm.default is per cell given them; step map).
#' @noRd
trxPartitionedLogCpm <- function(binding, store) {
    manager <- store$manager
    context <- manager$.context
    x <- trxSourceInputs(binding, store)
    samples <- trxFilteredDge(x$counts, x$design$group)$samples
    lib_size <- samples$lib.size * samples$norm.factors
    runs <- colnames(x$counts)
    id_column <- x$id_column
    x <- NULL
    tables <- readWorkflowStateMetadata(manager, store$source)$data$components$count_data
    component <- tables[[1L]]
    scope <- newWorkflowTableReadScope(context$store, component, reader = if (component$metadata$shape[[2L]] > 64L) "duckdb" else "arrow")
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    partition <- omicsAssayPartition(scope, context, component, "trx-logcpm", names(tables)[[1L]], store$worker_cap %||% (12 * 1024^3))
    page_cpm <- function(page) trxMatrixTable(edgeR::cpm(trxPageCounts(page, runs, id_column), lib.size = lib_size, log = TRUE, prior.count = 2))
    table <- store$remember(partition$write_rows(suppressWarnings(page_cpm(partition$prototype)), page_cpm))
    list(log_cpm = table, samples = samples)
}

#' The RUV grid (rmd:195-298): automatic, the notebook's grid and its first winner; manual, the controls ranked at
#' `manual_percentage` with `manual_k`. A product: the grid, its winner and the chosen k, percentage and controls.
#' @param ruv_design KIT-129 W4. `"legacy"` (the default): today's declaration and kernel, unchanged. `"declared"`: the
#'   same product chosen by a declared design instead of the grid (`trxRuvDesignParameterNames`, `trxChooseRuvDesign`);
#'   the RUVs step reads either.
#' @noRd
trxRuvGridOperation <- function(binding, ruv_design = c("legacy", "declared"), first_pass = FALSE, batch = FALSE, estimation = FALSE) {
    if (identical(match.arg(ruv_design), "declared")) return(trxRuvDesignOperation(binding, first_pass = first_pass, batch = batch))
    # KIT-318 (VAL-643): the variant that declares `ruv_estimation_counts` (`workflowRequestOperation` selects it when the request
    # names the counts the factors are estimated on); a request without it runs today's declaration, whose default is upper quartile.
    newOmicsOperation(binding, "trx_ruv_grid", "whole_matrix",
        parameters = c("logcpm", trxRuvGridParameterNames, if (isTRUE(estimation)) "ruv_estimation_counts"),
        product_type = "trx.ruv_grid", output_class = NULL,
        fixed = list(max_k = "3 below 15 samples, else 4 (the kernel's rule)",
            controls = "inferred: the least significant genes of the preliminary ~ group QL GLM, coefficient 2"),
        kernel = function(object, parameters, store) {
            trxRefuseDeclaredRuvParameters(parameters)
            # KIT-312: no supplied list here, so the filters kept none.
            assertRuvProtectedListMatches(object@args[[QC_PROTECTED_ARGS_KEY]], NULL)
            x <- trxAssayInputs(object)
            trxChooseRuv(x, trxSavedMatrix(store$manager, trxProductValue(store$manager, parameters$logcpm)$log_cpm), parameters)
        })
}

#' The choice of a declared RUV design (KIT-129 W4), the product the RUVs step reads in place of the grid's: the
#' controls by the design's rule and the k it was given. `logcpm` stays a declared dependency: the shared rule for k
#' (KIT-129 W6) estimates the count on the TMM logCPM when it is called here.
#' @noRd
trxRuvDesignOperation <- function(binding, first_pass = FALSE, batch = FALSE) {
    first_pass <- isTRUE(first_pass)
    newOmicsOperation(binding, "trx_ruv_grid", "whole_matrix",
        parameters = c("logcpm", trxRuvDesignParameterNames, if (first_pass) RUV_FIRST_PASS_PARAMETERS, if (isTRUE(batch)) "ruv_batch_column"),
        product_type = "trx.ruv_grid", output_class = NULL,
        # KIT-313: the first-pass variant declares the share and the floor (`workflowRequestOperation` selects it when the
        # request carries the share).
        fixed = list(factors_estimated_on = "upper-quartile normalised counts (EDASeq::betweenLaneNormalization, which = upper)",
            replicate_sets = "the groups (RUVs)", first_pass = "the preliminary ~ group QL GLM, every group coefficient; the controls are the genes with the largest p-values, at most the declared share of them",
            test = "the filtered counts with W_1..W_k in the edgeR model"),
        kernel = function(object, parameters, store) {
            trxProductReference(store$manager, parameters$logcpm)
            # KIT-129 item 3: the estimated count (`ruv_k_rule = "num_sv_be"` with no `ruv_k`) is computed here, by the
            # shared resolver, on the TMM logCPM (as simulator S3 computes E). KIT-129 integration item 3: this is the run
            # path's one resolution of k, so a request that gives a k under the count is refused (the kernel would take
            # it as resolved); under the user's k the count is recorded beside it.
            canonical <- trxCanonicalRuvDesignParameters(parameters)
            # KIT-314: the batch designs run under their own declaration, with the one batch column the builders write.
            batch_design <- isTRUE(canonical$ruv_design %in% RUV_BATCH_DESIGNS)
            if (batch_design != isTRUE(batch) || (batch_design && !identical(canonical$ruv_batch_column, "batch"))) {
                trxAbort("the batch designs run under their own declaration, with ruv_batch_column = \"batch\"",
                    c("trx_ruv_design_invalid", "trx_error", "workflow_execution_invalid"))
            }
            # KIT-312: the controls the quality filters kept are this step's supplied list, or none.
            assertRuvProtectedListMatches(object@args[[QC_PROTECTED_ARGS_KEY]],
                if (identical(canonical$ruv_design, "supplied_controls")) canonical$ruv_control_ids)
            none <- canonical$ruv_design %in% TRX_RUV_DESIGNS_WITHOUT_FACTORS
            if (!none && !is.na(canonical$ruv_k) && identical(canonical$ruv_k_rule, "num_sv_be")) {
                trxAbort("a k is not given with ruv_k_rule num_sv_be: the estimated count gives k on the run path",
                    c("trx_ruv_design_invalid", "trx_error"))
            }
            estimated <- !none && is.na(canonical$ruv_k) && identical(canonical$ruv_k_rule, "num_sv_be")
            user <- !none && identical(canonical$ruv_k_rule, "user")
            # KIT-129 fifth pass item 4: the separation rule (`ruv_k_rule = "sweep_bounded"` with no `ruv_k`) is computed
            # here too, on the design's own controls (`trxSeparationRuleK`; arms 22 and 24 of simulator S3).
            separation <- !none && is.na(canonical$ruv_k) && identical(canonical$ruv_k_rule, "sweep_bounded")
            x <- trxAssayInputs(object)
            log_cpm <- if (estimated || user || separation) trxSavedMatrix(store$manager, trxProductValue(store$manager, parameters$logcpm)$log_cpm)
            separated <- if (separation) trxSeparationRuleK(x, log_cpm, canonical, ruvFirstPassParameters(parameters,
                identical(canonical$ruv_design, "first_pass_nulls")))
            choice <- trxChooseRuvDesign(x, parameters, k_record = separated$k_record, log_cpm = if (estimated) log_cpm,
                batch_column = if (batch_design) canonical$ruv_batch_column)
            # the plot the rule read, as the classic sweep keeps its own (a grob, without its owners)
            if (separation && inherits(separated$plot, c("gg", "ggplot"))) {
                choice$separation_plot <- ggplot2::ggplotGrob(stripProtNormQcPlotOwners(separated$plot))
            }
            if (user) {
                # VAL-1257: the count is made, as the factors are, on the ordinary samples.
                ordinary <- trxOrdinary(x$counts, x$design)
                beside <- recordRuvFactorCountBesideUserK(log_cpm[, ordinary$columns, drop = FALSE], as.character(ordinary$design$group))
                choice$k_record[c("k_estimate", "k_estimate_reason")] <- beside[c("k_estimate", "k_estimate_reason")]
                choice$k_record$k_seed <- beside$seed
                choice$k_estimate <- beside$estimate
            }
            choice
        })
}

#' The separation rule for k on a declared design's own controls (KIT-129 fifth pass item 4), as simulator S3's arms 22
#' (a supplied list) and 24 (the first pass's controls) compute it: `trxCancor` of the TMM logCPM against the group
#' columns of `~ group` with those controls, then `trxFindBestK` up to the grid's cap (3 below 15 runs, else 4), and the
#' shared resolver's limit (`resolveRuvFactorCount`; undefined, and refused, with all genes as controls).
#' @param x The validated inputs (`counts`, `design`). @param log_cpm Their TMM logCPM.
#' @param parameters `trxCanonicalRuvDesignParameters`' list.
#' @return `list(k_record, plot)`: the resolver's record (the `k_record` of `trxChooseRuvDesign`) and the
#'   canonical-correlation plot the rule read.
#' @noRd
trxSeparationRuleK <- function(x, log_cpm, parameters, first_pass = list(share = NULL, min = NULL)) {
    trxRuvCheckAlignment(x$counts, x$design, log_cpm)
    controls <- trxRuvDesignControls(x$counts, x$design, parameters$ruv_design, parameters$ruv_control_ids, first_pass$share,
        first_pass$min)
    # VAL-1257: k is chosen on the ordinary samples.
    ordinary <- trxOrdinary(x$counts, x$design)
    log_cpm <- log_cpm[, ordinary$columns, drop = FALSE]
    x$counts <- ordinary$counts
    x$design <- ordinary$design
    groups <- as.character(x$design$group)
    limit <- ruvFactorCountLimit(ncol(x$counts), length(unique(groups)), length(unique(groups)), length(controls$control_genes),
        batch_residual_df = if (!is.null(parameters$ruv_batch_column)) assertProtRuvBatchEstimable(x$design, "group")$residual_df)
    plot <- NULL
    k_record <- resolveRuvFactorCount("sweep_bounded", controls$control_rule, limit, separation_rule = function() {
        plot <<- trxCancor(Y = t(log_cpm), X = stats::model.matrix(~ group, data = x$design)[, -1, drop = FALSE],
            ctl = rownames(log_cpm) %in% controls$control_genes)
        trxFindBestK(plot, max_k = if (ncol(x$counts) < 15) 3L else 4L)
    })
    list(k_record = k_record, plot = plot)
}

#' Run the grid in the parameters' mode and choose k, the percentage and the controls.
#' @return trxRuvGrid's list with `mode`, `settings` and `chosen`.
#' @noRd
trxChooseRuv <- function(x, log_cpm, parameters) {
    mode <- parameters$ruv_mode
    if (!identical(mode, "automatic") && !identical(mode, "manual")) {
        trxAbort(sprintf("RUV mode '%s' is not supported (automatic or manual)", paste(mode, collapse = ",")), c("trx_ruv_mode_unsupported", "trx_error"))
    }
    manual <- identical(mode, "manual")
    if (manual && (!is.numeric(parameters$manual_k) || length(parameters$manual_k) != 1L || is.na(parameters$manual_k) || parameters$manual_k < 1 ||
        !is.numeric(parameters$manual_percentage) || length(parameters$manual_percentage) != 1L || is.na(parameters$manual_percentage))) {
        trxAbort("the manual mode needs one manual_k of at least 1 and one manual_percentage", c("trx_ruv_manual_invalid", "trx_error"))
    }
    range <- if (manual) as.numeric(parameters$manual_percentage) else
        seq(as.numeric(parameters$percentage_min), as.numeric(parameters$percentage_max), by = as.numeric(parameters$percentage_step))
    grid <- trxRuvGrid(x$counts, log_cpm, x$design, list(percentage_range = range, k_penalty_weight = parameters$k_penalty_weight))
    k <- if (manual) as.integer(parameters$manual_k) else grid$best$best_k
    if (k > grid$max_acceptable_k) {
        trxAbort(sprintf("manual k %d is above the cap of %d for %d samples", k, grid$max_acceptable_k,
            sum(omicsDesignSampleRoles(x$design) == "sample")),
            c("trx_ruv_k_above_cap", "trx_error"))
    }
    # KIT-318 (VAL-643): the counts the legacy RUVs step estimates its factors on; absent = the default (upper quartile).
    estimation <- parameters[["ruv_estimation_counts", exact = TRUE]]
    if (!is.null(estimation) && !(is.character(estimation) && length(estimation) == 1L && estimation %in% TRX_RUV_ESTIMATION_COUNTS)) {
        trxAbort(sprintf("ruv_estimation_counts must be one of %s, not %s", paste(TRX_RUV_ESTIMATION_COUNTS, collapse = " or "),
            substr(deparse1(estimation), 1L, 40L)), c("trx_ruv_estimation_invalid", "trx_error"))
    }
    c(grid, list(mode = mode, settings = parameters[trxRuvGridParameterNames],
        chosen = list(k = k, percentage = grid$best$percentage, n_controls = grid$best$n_controls, control_genes = grid$control_genes)),
        if (!is.null(estimation)) list(ruv_estimation_counts = estimation))
}

#' The record's RUV outcomes from the grid product (KIT095-F11): the names KIT-097's template and report read.
#' @noRd
trxRuvOutcomes <- function(grid) {
    list(ruv_mode = grid$mode, percentage_min = grid$settings$percentage_min, percentage_max = grid$settings$percentage_max,
        percentage_step = grid$settings$percentage_step, k_penalty_weight = grid$settings$k_penalty_weight,
        max_acceptable_k = grid$max_acceptable_k, k = grid$chosen$k, negative_control_percentage = grid$chosen$percentage,
        negative_control_count = grid$chosen$n_controls, controls = "inferred",
        control_rule = "least significant genes in the preliminary ~ group QL GLM, coefficient 2",
        separation_score = grid$best$separation_score, composite_score = grid$best$composite_score,
        failed_members = as.numeric(grid$grid_failures$percentage), ruv_applied = TRUE)
}

#' The k rules a declared design records with its k (KIT-129 section 1e; the shared resolver's names).
#' @noRd
TRX_RUV_K_RULES <- c("num_sv_be", "sweep_bounded", "user")

#' The choice of a declared RUV design (KIT-129 W4): its controls, and the k it is given with the rule that gave it.
#' @param x The validated inputs (`counts`, `design`).
#' @param parameters `trxRuvDesignParameters`' list.
#' @param k_record The number of factors and its source: a list with `k` (a whole number; 0 when the rule found no
#'   factor) and `k_rule` (one of `TRX_RUV_K_RULES`), as the shared resolver returns it; its other fields (`reason`,
#'   `k_estimate`, `k_max`, `estimate`, ...) are kept with the product. Not read for `none`. NULL (the default): the
#'   parameters' `ruv_k` and `ruv_k_rule`, or, with `ruv_k_rule = "num_sv_be"` and no `ruv_k`, the shared resolver's
#'   estimated count on `log_cpm` under the limit `ruvFactorCountLimit` gives (KIT-129 item 3; a k above it is refused,
#'   `ruv_k_above_limit`).
#' @param log_cpm The TMM logCPM of the counts, for the estimated count.
#' @return The product the RUVs step reads: `chosen` (`k`, `percentage`, `n_controls`, `control_genes`, the grid
#'   product's names), `ruv_design` (`id`, `method`, `control_rule`, `unmatched`, `list_sha256`, `k`, `k_rule`, `applied`, `reason`,
#'   `test_form`), `k_record`, `k_estimate` (the count's record for `plotRuvFactorCount`, when the count ran), `control_genes`, `control_source`, `mode` (`"declared"`) and `settings`. A k of 0 and
#'   `none` give a choice without factors, with the reason. Refuses `trx_ruv_design_unsupported` and
#'   `trx_ruv_design_invalid` (parameters that do not fit the design), `trx_ruv_controls_invalid`.
#' @noRd
trxChooseRuvDesign <- function(x, parameters, k_record = NULL, log_cpm = NULL, batch_column = NULL) {
    ruv_design <- parameters$ruv_design
    invalid <- function(message) trxAbort(message, c("trx_ruv_design_invalid", "trx_error"))
    if (!checkmate::test_choice(ruv_design, TRX_RUV_DESIGNS)) {
        trxAbort(sprintf("RUV design '%s' is not one of %s", paste(ruv_design, collapse = ","), paste(TRX_RUV_DESIGNS, collapse = ", ")),
            c("trx_ruv_design_unsupported", "trx_error"))
    }
    # KIT-313: the first-pass variant's share and floor, read before the canonical form drops them.
    first_pass <- ruvFirstPassParameters(parameters, identical(ruv_design, "first_pass_nulls"))
    # Audit F-07: the canonical form, before `k_record`'s default reads the parameters.
    parameters <- trxCanonicalRuvDesignParameters(parameters)
    none <- ruv_design %in% TRX_RUV_DESIGNS_WITHOUT_FACTORS
    # KIT-314: the batch designs carry the declared batch; it must be estimable beside the groups.
    batch_declaration <- if (!is.null(batch_column)) assertProtRuvBatchEstimable(omicsOrdinaryRows(x$design), "group")
    supplied <- parameters$ruv_control_ids
    estimated <- !none && is.null(k_record) && is.na(parameters$ruv_k) && identical(parameters$ruv_k_rule, "num_sv_be")
    if (is.null(k_record)) k_record <- list(k = parameters$ruv_k, k_rule = parameters$ruv_k_rule)
    k <- k_record$k
    k_rule <- k_record$k_rule
    if (none) {
        if (!(is.null(k) || identical(length(k), 1L) && (is.na(k) || k == 0)) || !(is.null(k_rule) || all(is.na(k_rule)))) {
            invalid("the design none takes no k and no k rule")
        }
        k <- 0L
        k_rule <- NA_character_
    } else if (!estimated && (!checkmate::test_count(k) || !checkmate::test_choice(k_rule, TRX_RUV_K_RULES) || (identical(k_rule, "user") && k < 1))) {
        invalid(sprintf("the design %s needs k (a whole number; 1 or more when the user chose it) and its rule (%s)", ruv_design,
            paste(TRX_RUV_K_RULES, collapse = ", ")))
    }
    if (identical(ruv_design, "supplied_controls") != checkmate::test_character(supplied, min.len = 1L)) {
        invalid("ruv_control_ids names the control genes of the design supplied_controls, and is given for no other design")
    }
    controls <- trxRuvDesignControls(x$counts, x$design, ruv_design, supplied, first_pass$share, first_pass$min)
    if (estimated) {
        if (!is.matrix(log_cpm)) invalid("the estimated count (ruv_k_rule num_sv_be with no ruv_k) needs the TMM logCPM")
        trxRuvCheckAlignment(x$counts, x$design, log_cpm)
        ordinary <- trxOrdinary(x$counts, x$design)
        groups <- as.character(ordinary$design$group)
        limit <- ruvFactorCountLimit(ncol(ordinary$counts), length(unique(groups)), length(unique(groups)), length(controls$control_genes),
            batch_residual_df = batch_declaration$residual_df)
        k_record <- resolveRuvFactorCount("num_sv_be", controls$control_rule, limit,
            estimate_count = \() estimateRuvFactorCount(log_cpm[, ordinary$columns, drop = FALSE], groups, seed = parameters$ruv_k_seed))
        k <- k_record$k
        k_rule <- k_record$k_rule
    }
    k <- as.integer(round(k))
    applied <- k > 0L
    reason <- if (identical(ruv_design, "batch_in_model")) {
        "the design batch_in_model: the batch is in the model, no factors"
    } else if (none) {
        "the design none: no correction for unwanted variation"
    } else if (!applied) {
        k_record$reason %||% "the k rule found no unwanted factor (k = 0)"
    } else {
        NA_character_
    }
    n_controls <- length(controls$control_genes)
    list(chosen = list(k = k, percentage = 100 * n_controls / nrow(x$counts), n_controls = n_controls, control_genes = controls$control_genes),
        # KIT-313: the share and floor only where the first-pass variant is declared, so that any other step, and a record made
        # before the change, keep the product 0.9.1 wrote
        ruv_design = c(list(id = ruv_design, method = controls$method, control_rule = controls$control_rule, unmatched = controls$unmatched,
            list_sha256 = controls$list_sha256, k = k, k_rule = k_rule, applied = applied, reason = reason, test_form = if (applied) "factors_in_model" else "none"),
            # KIT-314: the batch names only where a batch is declared
            if (!is.null(batch_declaration)) list(batch_column = batch_column, batch_levels = ruvBatchLevelsText(x$design)),
            if (!is.null(first_pass$share)) list(first_pass_share = first_pass$share, first_pass_min = first_pass$min)),
        k_record = if (!none) k_record, k_estimate = if (estimated) k_record$estimate, control_genes = controls$control_genes, control_source = controls$control_rule, mode = "declared",
        settings = c(parameters[trxRuvDesignParameterNames], if (!is.null(batch_column)) list(ruv_batch_column = batch_column)))
}

#' The record's RUV outcomes of a declared design (KIT-129 W4), by the names of KIT-129 section 1e where the kernel
#' knows the value, and the names today's record reads (`k`, the control count and percentage, `ruv_applied`).
#' @param choice `trxChooseRuvDesign`'s value.
#' @noRd
trxRuvDesignOutcomes <- function(choice) {
    d <- choice$ruv_design
    list(ruv_design = d$id, ruv_method = d$method, ruv_replicate_structure = if (identical(d$method, "RUVs")) "group" else NA_character_,
        ruv_control_rule = d$control_rule, ruv_control_count = choice$chosen$n_controls, ruv_control_list_sha256 = d$list_sha256, ruv_control_list_unmatched = d$unmatched,
        ruv_k = d$k, ruv_k_rule = d$k_rule, ruv_test_form = d$test_form, ruv_applied = d$applied, ruv_not_applied_reason = d$reason,
        k = d$k, negative_control_percentage = choice$chosen$percentage, negative_control_count = choice$chosen$n_controls,
        # KIT-129 integration item 3: the estimate (the count's k, or the count beside the user's k) and its seed.
        ruv_batch_column = d$batch_column %||% NA_character_, ruv_batch_levels = d$batch_levels %||% NA_character_,
        ruv_k_estimate = choice$k_record$k_estimate %||% NA_integer_,
        ruv_k_seed = choice$k_record$k_seed %||% (if (identical(d$k_rule, "num_sv_be")) choice$settings$ruv_k_seed) %||% NA_integer_)
}

#' RUVs (rmd:406-426): the state keeps the counts and gains W_1..W_k in its design (the notebook's `ruvs_pdata`); the
#' removeBatchEffect display matrix is a saved table of the step's product. KIT-129 W4: a `grid` product that carries a
#' declared design (`trxChooseRuvDesign`) is run by `trxRuvFactors` (the factors on upper-quartile counts, by RUVs or
#' RUVg; no factor when k is 0); today's grid product takes today's path, unchanged.
#' @noRd
trxRuvsOperation <- function(binding, raw = FALSE) {
    # KIT-313: the replay markers of the first-pass rule are this step's (the replay reads the step's own declaration).
    newOmicsOperation(binding, "trx_ruvs", "whole_matrix", parameters = c("logcpm", "grid"), product_type = "trx.ruvs_result",
        # KIT-312: the rule marker of the supplied controls' removal at the end of the step (`workflowReplayRuleMarkers`).
        fixed = c(list(ruv_supplied_controls = "removed"), ruvFirstPassMarkerFixed(TRUE),
            # KIT-318: the replay marker of the counts the factors are estimated on (every design; a record without it is raw).
            # A step run on raw counts (`workflowRequestOperation` selects `raw`) records the counts it used, "raw".
            list(trx_ruv_estimation_counts = if (isTRUE(raw)) "raw" else "upper_quartile")),
        kernel = function(object, parameters, store) {
            x <- trxAssayInputs(object)
            grid <- trxProductValue(store$manager, parameters$grid)
            log_cpm <- trxSavedMatrix(store$manager, trxProductValue(store$manager, parameters$logcpm)$log_cpm)
            declared <- grid[["ruv_design", exact = TRUE]]
            raw_counts <- identical(grid[["ruv_estimation_counts", exact = TRUE]], "raw")
            s <- if (is.null(declared) && (!trxRuvEstimationCurrent() || raw_counts)) {
                trxRuvs(x$counts, log_cpm, x$design, grid$chosen$control_genes, grid$chosen$k)
            } else if (is.null(declared)) {
                # KIT-318 (VAL-597, VAL-643): the legacy step estimates its factors on upper-quartile counts, as the declared designs do,
                # unless the request chose raw counts (`ruv_estimation_counts`); the DE still fits the raw counts. A record made before
                # (no marker) replays on raw counts (`trxRuvs`, above).
                c(trxRuvFactors(x$counts, log_cpm, x$design, grid$chosen$control_genes, grid$chosen$k, "RUVs"),
                    list(control_source = grid$control_source))
            } else {
                # Audit F-01: a source that already carries factors (a second RUV run on a head) gives them up, so the
                # state's design, and the formula the DA realises from it, hold this design's factors and no other.
                object@design_matrix <- object@design_matrix[, !startsWith(names(object@design_matrix), "W_"), drop = FALSE]
                # KIT-314: a state of the batch designs declares the batch its DA carries as a fixed term (cleared otherwise).
                object@args$ruvBatchDeclaration <- if (!is.null(declared$batch_column)) list(ruv_batch_column = declared$batch_column)
                c(trxRuvFactors(x$counts, log_cpm, x$design, grid$chosen$control_genes, grid$chosen$k, declared$method,
                    batch_column = declared$batch_column), list(control_source = grid$control_source))
            }
            # KIT-313: the joint check of W against the groups under the design first_pass_nulls at the current rule only
            # (VAL-592: the earlier rule runs no check and records none of its fields); a refusal stops the step before anything is saved.
            first_pass_check <- if (!is.null(declared) && identical(declared$id, "first_pass_nulls") && ruvFirstPassCurrent()) {
                # VAL-1257: the factors are tested against the groups of the ordinary samples.
                tested <- omicsDesignSampleRoles(x$design) == "sample"
                check <- ruvDesignCorrelationCheck(if (length(s$W)) s$W[tested, , drop = FALSE], as.character(x$design$group)[tested],
                    "transcriptomics", declared$method)
                ruvSignalDesignCorrelation(check, "transcriptomics", declared$first_pass_share %||% NA_real_, grid$chosen$k)
            }
            for (w in names(s$W)) object@design_matrix[[w]] <- unname(s$W[[w]])
            # KIT-312 (VAL-553): the supplied controls are never tested and no later consumer holds them: they leave the
            # counts the DA tests and the corrected table here, after the factors are estimated.
            removed <- NULL
            if (!is.null(declared) && identical(declared$control_rule, "supplied_list") && ruvSuppliedControlsRemovedInForce()) {
                removed <- intersect(trxCanonicalControlIds(grid$settings$ruv_control_ids), rownames(x$counts))
                counts_table <- object@count_data[[1L]]
                counts_table <- counts_table[!as.character(counts_table[[object@gene_id_column]]) %in% removed, , drop = FALSE]
                rownames(counts_table) <- NULL
                object@count_data[[1L]] <- counts_table
                s$log_cpm_ruvs <- s$log_cpm_ruvs[!rownames(s$log_cpm_ruvs) %in% removed, , drop = FALSE]
            }
            final <- store$checkpoint(object, "trx-ruvs")
            # The products it used are kept as references: an entity id is run-specific, a reference is compared by content.
            list(final = final, corrected = store$table(trxMatrixTable(s$log_cpm_ruvs)), W = s$W, k = grid$chosen$k,
                control_source = s$control_source, logcpm = trxProductReference(store$manager, parameters$logcpm),
                grid = trxProductReference(store$manager, parameters$grid),
                outcomes = if (is.null(declared)) trxRuvOutcomes(grid) else c(trxRuvDesignOutcomes(grid),
                    # KIT-312: the controls removed at the end of the step and their digest
                    if (!is.null(removed)) list(ruv_controls_removed = removed, ruv_controls_removed_sha256 = trxControlListSha256(removed)),
                    # KIT-312: the listed controls the quality filters kept although they failed a rule (a held list only)
                    if (identical(declared$control_rule, "supplied_list") && !is.null(qcKeptByExemptionIds(object@args)))
                        list(ruv_control_count_kept_by_exemption = length(qcKeptByExemptionIds(object@args))),
                    # KIT-129 fourth pass item 4: the factor-tied-to-groups check on this run's W (statistic, threshold, outcome).
                    # VAL-1257: pooled samples are not in the statistic.
                    ruvGroupAssociationCheck(if (length(s$W)) s$W[omicsDesignSampleRoles(x$design) == "sample", , drop = FALSE],
                        as.character(x$design$group)[omicsDesignSampleRoles(x$design) == "sample"], "transcriptomics",
                        declared$id, declared$k_rule, grid$chosen$k, grid$k_record$k_estimate %||% NA_integer_)[ruvGroupAssociationRecordFields],
                    if (!is.null(first_pass_check)) ruvFirstPassRecordFields(first_pass_check, declared$first_pass_share,
                        declared$first_pass_min, declared$method)))
        })
}

# ---------------------------------------------------------------------------------------------------------------
# Differential expression: the shared contrast declaration on KIT-093's fit and test halves.
# ---------------------------------------------------------------------------------------------------------------

#' The DE kernel's sample table: the validated design (Run, group, W_1..W_k) with the runs as row names, as `pData`.
#' @noRd
trxDaDesign <- function(object) {
    x <- trxAssayInputs(object)
    data.frame(x$design, row.names = x$design$Run, check.names = FALSE)
}

#' The realised DE formula of a design (rmd:529-533): `~ 0 + group + W_1 + ... + W_k`.
#' @param design A design (its column names are read).
#' @noRd
trxDaFormula <- function(design, batch_column = NULL) {
    w_terms <- colnames(design)[startsWith(colnames(design), "W_")]
    # KIT-314: a state that declares a batch carries it as a fixed term after the factors, never as a W.
    batch_term <- if (!is.null(batch_column)) {
        if (!batch_column %in% colnames(design)) trxAbort("the declared batch is not a column of the design", c("trx_da_rank_deficient", "trx_error"))
        batch_column
    }
    # KIT-129 W4: a state without factors (the design none, or a k of 0) is tested on the groups alone.
    paste(c("~ 0 + group", w_terms, batch_term), collapse = " + ")
}

#' The realised formula of a state, from its design alone.
#' @noRd
trxRealisedFormula <- function(manager, source) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the transcriptomics DA needs the session's state owner", class = "saved_entity_scope")
    batch <- readWorkflowStateMetadata(manager, source)$data$slots$args[["ruvBatchDeclaration", exact = TRUE]]
    trxDaFormula(readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager, source)$design_matrix, batch$ruv_batch_column)
}

#' The DE design (rmd:532-536) with its rank check.
#' @noRd
trxDaModelMatrix <- function(pdata, formula) {
    assertOmicsDaDesignValues(pdata, formula)
    if ("batch" %in% all.vars(stats::as.formula(formula))) pdata <- ruvBatchFactorDesign(pdata, "batch")
    design_final <- stats::model.matrix(stats::as.formula(formula), data = pdata)
    colnames(design_final) <- make.names(colnames(design_final))
    if (qr(design_final)$rank < ncol(design_final)) {
        trxAbort("the final design is not of full column rank (W confounded with group)", c("trx_da_rank_deficient", "trx_error"))
    }
    design_final
}

#' The fit half of trxDaContrast (R/func_trx_da.R:50-61): TMM, the realised design, the robust dispersion and QL fit.
#' @noRd
trxDaFit <- function(counts, pdata, formula, da_test = NULL) {
    # KIT-407 (VAL-925): the test the DA runs; NULL or the default leaves the fit exactly as it was.
    da_test <- daTestMethod(da_test)
    validateTrxCounts(counts)
    requireOptionalPackage("edgeR", "the transcriptomics differential expression")
    dge_final <- edgeR::DGEList(counts = counts, group = pdata$group)
    dge_final <- edgeR::calcNormFactors(dge_final, method = "TMM")
    # VAL-1253: pooled and QC samples take part in the TMM factors, as before, and not in the model.
    modelled <- omicsDesignSampleRoles(pdata) == "sample"
    if (!all(modelled)) {
        dge_final <- dge_final[, modelled]
        counts <- counts[, modelled, drop = FALSE]
        pdata <- droplevels(pdata[modelled, , drop = FALSE])
    }
    design_final <- trxDaModelMatrix(pdata, formula)
    # KIT-331 (VAL-814): with no residual degree of freedom there is no dispersion and no test. The fold changes come
    # from the Poisson fit (dispersion 0; for a model of group means alone the maximum-likelihood coefficients are the
    # group means of the normalised counts, whatever the dispersion), and nothing is tested.
    if (daFitHasNoResidualDf(list(design = design_final))) {
        poisson_fit <- edgeR::glmFit(dge_final, design_final, dispersion = 0)
        return(c(list(no_test = TRUE, design = design_final, coefficients = poisson_fit$coefficients,
            logCPM = as.numeric(edgeR::aveLogCPM(dge_final, dispersion = 0)), genes = rownames(counts)),
            # KIT-407: voom needs residual degrees of freedom too; the same table, with its statistic column named `t`.
            if (!identical(da_test, "edgeR_QL")) list(statistic = if (identical(da_test, "limma_voom")) "t" else "W")))
    }
    if (identical(da_test, "wilcoxon")) {
        # KIT-407 (VAL-925, VAL-936): the rank test works on the TMM-normalised CPM of the whole object (its factors and its
        # filter, as the default's); the contrast ranks only its two groups' columns. The fit is a plain list of a class of its
        # own, which `omicsDaAssayFit` does not save (about 2.5 s to compute): nothing here is an `MArrayLM` or a `DGEGLM`.
        return(structure(list(cpm = edgeR::cpm(dge_final), log_cpm = edgeR::cpm(dge_final, log = TRUE, prior.count = 2),
            group = as.character(pdata$group), levels = levels(factor(pdata$group)), design = design_final, da_test = "wilcoxon"),
            class = "multischolar_rank_fit"))
    }
    if (identical(da_test, "limma_voom")) {
        # KIT-407 (VAL-925): the same TMM factors and design, voom precision weights, the linear model; the contrast and
        # the moderation are the apply half's. The test is on the fit, so that the apply half needs nothing else.
        fit <- limma::lmFit(limma::voom(dge_final, design_final), design_final)
        fit$da_test <- "limma_voom"
        return(fit)
    }
    dge_final <- edgeR::estimateDisp(dge_final, design_final, robust = TRUE)
    edgeR::glmQLFit(dge_final, design_final, robust = TRUE)
}

#' The test half of trxDaContrast (R/func_trx_da.R:62-63) for one contrast entry, in the shape the shared declaration reads.
#' @noRd
trxDaApply <- function(fit, contrast_entry) {
    parsed <- trxParseContrastEntry(contrast_entry)
    contrasts_matrix <- trxContrastMatrix(parsed, fit$design)
    if (isTRUE(fit$no_test)) {
        # KIT-331 (VAL-814): the fold change (log2) and the mean are kept; the statistics are missing.
        top_genes <- data.frame(logFC = as.numeric(fit$coefficients %*% contrasts_matrix[, parsed$name]) / log(2),
            logCPM = fit$logCPM, F = NA_real_, PValue = NA_real_, FDR = NA_real_, row.names = fit$genes)
        if (!is.null(fit$statistic)) names(top_genes)[names(top_genes) == "F"] <- fit$statistic
        return(list(results = stats::setNames(list(list(top_table = top_genes, qlf = NULL, contrasts_matrix = contrasts_matrix)), contrast_entry),
            fit.eb = NULL, qvalue_warnings = list()))
    }
    if (inherits(fit, "multischolar_rank_fit")) return(trxDaApplyRank(fit, contrast_entry, parsed, contrasts_matrix))
    if (identical(fit$da_test, "limma_voom")) return(trxDaApplyVoom(fit, contrast_entry, parsed, contrasts_matrix))
    lrt <- edgeR::glmQLFTest(fit, contrast = contrasts_matrix[, parsed$name])
    top_genes <- edgeR::topTags(lrt, n = Inf, sort.by = "PValue")$table
    list(results = stats::setNames(list(list(top_table = top_genes, qlf = lrt, contrasts_matrix = contrasts_matrix)), contrast_entry),
        fit.eb = lrt, qvalue_warnings = list())
}

#' The limma-voom test of one contrast (KIT-407, VAL-925): the contrast on the voom fit, the empirical Bayes moderation, and the
#' table in the shape of the default's (`logFC`, `logCPM` = limma's `AveExpr`, the statistic `t` in place of `F`, `PValue`,
#' `FDR` = Benjamini-Hochberg), sorted by p-value as the default's top table is.
#' @noRd
trxDaApplyVoom <- function(fit, contrast_entry, parsed, contrasts_matrix) {
    # KIT-445 (VAL-1102): trend and robust on, as every other limma path of the package; a record made before replays with
    # eBayes' defaults (`workflowVoomModerationCurrent`, K445P-02).
    moderation <- workflowVoomModerationCurrent()
    moderated <- limma::eBayes(limma::contrasts.fit(fit, contrasts_matrix[, parsed$name, drop = FALSE]), trend = moderation,
        robust = moderation)
    tested <- limma::topTable(moderated, coef = 1L, number = Inf, sort.by = "P", adjust.method = "BH")
    top_genes <- data.frame(logFC = tested$logFC, logCPM = tested$AveExpr, t = tested$t, PValue = tested$P.Value,
        FDR = tested$adj.P.Val, row.names = rownames(tested))
    list(results = stats::setNames(list(list(top_table = top_genes, qlf = moderated, contrasts_matrix = contrasts_matrix)), contrast_entry),
        fit.eb = moderated, qvalue_warnings = list())
}

#' The Wilcoxon rank-sum statistic and p-value of each row, two-sided, by the normal approximation with the tie and continuity
#' corrections (`stats::wilcox.test(exact = FALSE, correct = TRUE)`'s own formulas; KIT-362's `wilcox_rows`), whatever the sizes.
#' @param x Matrix of rows by samples. @param in_first Logical per column: the first group.
#' @return `list(w, p)`: the first group's rank sum less its minimum, and the p-value, per row.
#' @noRd
trxWilcoxRows <- function(x, in_first) {
    n1 <- sum(in_first)
    n2 <- sum(!in_first)
    N <- n1 + n2
    stats_by_row <- t(apply(x, 1L, function(v) {
        r <- rank(v)
        ties <- tabulate(match(r, unique(r)))
        c(sum(r[in_first]), sum(ties^3 - ties))
    }))
    w <- stats_by_row[, 1L] - n1 * (n1 + 1) / 2
    z <- w - n1 * n2 / 2
    sigma <- sqrt((n1 * n2 / 12) * ((N + 1) - stats_by_row[, 2L] / (N * (N - 1))))
    z <- (z - sign(z) * 0.5) / sigma
    list(w = w, p = pmin(1, 2 * pmin(stats::pnorm(z), stats::pnorm(z, lower.tail = FALSE))))
}

#' The Wilcoxon rank-sum test of one contrast of exactly two groups (KIT-407, VAL-925, VAL-936): the ranks of the TMM-normalised CPM
#' in the two groups' columns; the fold change is the difference of the two groups' mean log2 CPM (prior count 2), the first
#' group being the contrast's positive one; `logCPM` the average log CPM of the whole object; `W` the statistic; the table is
#' sorted by p-value, with Benjamini-Hochberg `FDR`.
#' @noRd
trxDaApplyRank <- function(fit, contrast_entry, parsed, contrasts_matrix) {
    weights <- contrasts_matrix[, parsed$name]
    nonzero <- weights[weights != 0]
    involved <- fit$levels[match(names(nonzero), make.names(paste0("group", fit$levels)))]
    if (length(involved) != 2L || anyNA(involved)) {
        trxAbort(sprintf("the Wilcoxon rank-sum test needs a contrast of exactly two groups ('%s')", contrast_entry),
            c("trx_da_rank_contrast", "trx_error"))
    }
    involved <- involved[order(-nonzero)]
    in_two <- fit$group %in% involved
    in_first <- fit$group[in_two] == involved[[1L]]
    tested <- trxWilcoxRows(fit$cpm[, in_two, drop = FALSE], in_first)
    mean_of <- function(group) rowMeans(fit$log_cpm[, fit$group == group, drop = FALSE])
    log_fc <- mean_of(involved[[1L]]) - mean_of(involved[[2L]])
    top_genes <- data.frame(logFC = as.numeric(log_fc), logCPM = rowMeans(fit$log_cpm), W = tested$w, PValue = tested$p,
        FDR = stats::p.adjust(tested$p, method = "BH"), row.names = rownames(fit$cpm))
    top_genes <- top_genes[order(top_genes$PValue), , drop = FALSE]
    list(results = stats::setNames(list(list(top_table = top_genes, qlf = NULL, contrasts_matrix = contrasts_matrix)), contrast_entry),
        fit.eb = NULL, qvalue_warnings = list())
}

#' The preflight: the formula is the head's realised one, the design has full rank and the contrast is estimable.
#' @noRd
trxDaPreflight <- function(object, contrasts, formula) {
    pdata <- trxDaDesign(object)
    if (!identical(formula, trxDaFormula(pdata, object@args$ruvBatchDeclaration$ruv_batch_column))) {
        trxAbort(sprintf("the formula '%s' is not the head's realised one", formula), c("trx_da_formula_mismatch", "trx_error"))
    }
    # KIT-093 revision 1.2 (any number of groups, pairwise contrasts): every contrast line is checked, not only the first.
    model <- trxDaModelMatrix(pdata, formula)
    for (entry in as.character(unlist(contrasts$contrasts))) trxContrastMatrix(trxParseContrastEntry(entry), model)
    invisible(NULL)
}

#' The contrast's long table: the annotated topTags table (rmd:558-562) with the comparison and the significance class.
#' @noRd
trxDaFormat <- function(results, contrast, assay, friendly_name, annotation_info, expr_matrix, design, sample_id, group_id, qvalue, lfc) {
    table <- trxAnnotateDe(results$top_table, annotation_info, friendly_name)$de_annotated
    table$comparison <- friendly_name
    table$significant <- ifelse(!is.na(table$FDR) & table$FDR < qvalue, ifelse(table$logFC > 0, "Up", "Down"), "NS")
    table
}

#' The significant counts of a long table.
#' @noRd
trxDaCount <- function(table) {
    if (is.null(table) || !nrow(table)) return(list(up = 0L, down = 0L, ns = 0L))
    list(up = sum(table$significant == "Up"), down = sum(table$significant == "Down"), ns = sum(table$significant == "NS"))
}

#' The limma-voom record's test text (KIT-445): the moderation as it ran.
#' @param moderated Whether trend and robust were on.
#' @noRd
trxVoomTestText <- function(moderated) {
    setting <- if (isTRUE(moderated)) "TRUE" else "FALSE"
    sprintf("moderated t-test (eBayes, trend = %s, robust = %s)", setting, setting)
}

#' The model record of the manifest (decision 2): edgeR QL, as the kernel runs it (limma-voom when chosen, KIT-407).
#' @noRd
trxDaModel <- function(parameters) {
    # KIT-407 (VAL-925): the record names the test that was run; the default's record is as it was.
    if (identical(daTestMethod(parameters$da_test), "limma_voom")) {
        return(c(list(model = "limma_voom", dispersion = "voom precision weights (TMM factors)", fit = "lmFit",
            test = trxVoomTestText(workflowVoomModerationCurrent()), adjust = "BH", formula_used = parameters$formula,
            w_columns = regmatches(parameters$formula, gregexpr("W_[0-9]+", parameters$formula))[[1L]], treat_applied = FALSE),
            workflowVoomModerationRecord()))
    }
    if (identical(daTestMethod(parameters$da_test), "wilcoxon")) {
        return(list(model = "wilcoxon", dispersion = "none", fit = "TMM-normalised CPM, ranks (log2 CPM, prior count 2, for the fold change)",
            test = "Wilcoxon rank-sum (normal approximation, tie and continuity corrections)", adjust = "BH",
            formula_used = parameters$formula, w_columns = character(), treat_applied = FALSE))
    }
    list(model = "edgeR_QL", dispersion = "estimateDisp(robust = TRUE)", fit = "glmQLFit(robust = TRUE)", test = "QL F-test (glmQLFTest)",
        adjust = "BH", formula_used = parameters$formula,
        w_columns = regmatches(parameters$formula, gregexpr("W_[0-9]+", parameters$formula))[[1L]], treat_applied = FALSE)
}

#' The contrasts table of contrast entries (`name = expression`, trxParseContrastFile's).
#' @noRd
trxContrastsTable <- function(entries) {
    data.frame(contrasts = entries, friendly_names = vapply(entries, function(entry) trxParseContrastEntry(entry)$name, ""),
        stringsAsFactors = FALSE, row.names = NULL)
}

# ---------------------------------------------------------------------------------------------------------------
# The RUVIII export after DA (decision 4): a product, accepted on the head as the DA manifest is.
# ---------------------------------------------------------------------------------------------------------------

#' RUVIII on the TMM logCPM (rmd:704-712) with `M` from the group or the technical replicates.
#' @noRd
trxRuviiiExportOperation <- function(binding) {
    newOmicsOperation(binding, "trx_ruviii_export", "whole_matrix", parameters = c("logcpm", "grid", "ruviii_m_source"),
        product_type = "trx.ruviii", output_class = NULL,
        kernel = function(object, parameters, store) {
            x <- trxAssayInputs(object)
            grid <- trxProductValue(store$manager, parameters$grid)
            log_cpm <- trxSavedMatrix(store$manager, trxProductValue(store$manager, parameters$logcpm)$log_cpm)
            r <- trxRuviii(log_cpm, x$design, grid$chosen$control_genes, grid$chosen$k, m_source = parameters$ruviii_m_source,
                technical_replicate_id = object@technical_replicate_id)
            # KIT-312 (VAL-553): RUV-III used the supplied controls as `ctl`; the RUVs state no longer holds them (its counts
            # lost them under the marker), so the matrix the export keeps does not either. Without the marker none differs.
            r$newY <- r$newY[, !colnames(r$newY) %in% setdiff(rownames(log_cpm), rownames(x$counts)), drop = FALSE]
            c(r, list(control_count = sum(r$ctl_mask)))
        })
}

#' Whether the head lineage's RUVs state applied no correction for unwanted variation (KIT-274): the integration's own
#' condition (`trxIntegrationRuvState`), so the refusal of the RUVIII export and the integration input never disagree. A
#' lineage with no RUVs state passes (the export's own read refuses it).
#' @param manager The session's owner, inside its state scope.
#' @return The state (`trxIntegrationRuvState`) when RUV was not applied, else NULL.
#' @noRd
trxRuvNotApplied <- function(manager) {
    state <- trxIntegrationRuvState(manager)
    if (is.null(state) || state$applied) NULL else state
}

#' Refuse the RUVIII export when the head's RUVs state applied no RUV (KIT-274, VAL-318, VAL-332): with k = 0 RUVIII would
#' return the TMM logCPM unchanged, which is also what the integration then uses.
#' @param manager The session's owner, inside its state scope.
#' @return Invisibly NULL; an error of class `trx_ruviii_no_ruv` when no RUV was applied.
#' @noRd
trxAssertRuviiiExportApplied <- function(manager) {
    state <- trxRuvNotApplied(manager)
    if (is.null(state)) return(invisible(NULL))
    reason <- state$ruvs$outcomes$ruv_not_applied_reason
    if (!checkmate::test_string(reason, min.chars = 1L)) reason <- "no reason was recorded"
    trxAbort(sprintf(paste0("no RUVIII export is made: this analysis applied no correction for unwanted variation (k = 0; %s), ",
        "so RUVIII would return the TMM logCPM unchanged; the integration uses the TMM logCPM."), reason),
        c("trx_ruviii_no_ruv", "trx_error"))
}

#' Accept a RUVIII export on the head (the worker's or the wrapper's run): the product rooted, the step's provenance cleared
#' (it commits no state) and the export recorded under `snapshot$exports`, which the analysis record lists. KIT-274: a head
#' that applied no RUV refuses it (the backstop every route ends in).
#' @param run The operation's run (`reference`, `value`).
#' @noRd
acceptTrxRuviiiExport <- function(manager, source, run) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the RUVIII export needs the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        trxAssertRuviiiExportApplied(manager)
        context <- manager$.context
        clearWorkflowStepProvenance(manager)
        if (is.null(context$snapshot$products[[run$reference$entity_id]])) rootWorkflowProduct(manager, run$reference, list(source))
        snapshot <- context$snapshot
        snapshot$exports$trx_ruviii_export <- list(operation = "trx_ruviii_export", source = source, reference = run$reference,
            parameters = list(ruviii_m_source = run$value$m_source))
        publishWorkflowStateHead(context, snapshot)
        invisible(run)
    })
}

# ---------------------------------------------------------------------------------------------------------------
# The steps, the record and the replay.
# ---------------------------------------------------------------------------------------------------------------

#' The transcriptomics steps (the binding's `steps`, KIT-094), in registry order.
#' @noRd
trxRouteSteps <- function(binding) {
    list(trxExpressionFilterOperation(binding), trxDuplicateResolutionOperation(binding), omicsSampleRemovalOperation(binding),
        omicsStoreOperation(binding, "trx_qc_finalize"), trxTmmLogCpmOperation(binding),
        trxRuvGridOperation(binding), trxRuvsOperation(binding), omicsDaContrastOperation(binding), trxRuviiiExportOperation(binding),
        omicsStoreOperation(binding, "trx_reset"))
}

#' The realised outcomes the record keeps for a transcriptomics step or export (the binding's `record_outcomes`): the
#' filter's gene counts, the RUV outcomes, and the RUVIII export's M source, k and control count.
#' @noRd
trxRouteRecordOutcomes <- function(binding, context, operation, record, outcomes) {
    outcomes <- omicsSampleRemovalRecordOutcomes(binding, operation, record, outcomes) # KIT-341
    product <- record$data$products[[paste0(operation, "_science")]]
    if (!isSavedWorkflowReference(product)) return(outcomes)
    value <- tryCatch(hydrateSavedWorkflowEntity(context$store, product)$value, error = function(error) NULL)
    if (is.null(value)) return(outcomes)
    if (identical(operation, "trx_expression_filter")) {
        outcomes[c("genes_before", "genes_after_filter_by_expr", "genes_after_zero_variance")] <- unname(value$counts)
    } else if (identical(operation, "trx_ruvs")) {
        outcomes[names(value$outcomes)] <- value$outcomes
        # KIT-129 sixth pass item 4: a declared design's fields, one set in every omic (today's grid records none).
        o <- value$outcomes
        if (!is.null(o$ruv_design) && isSavedWorkflowReference(value$grid)) {
            choice <- tryCatch(hydrateSavedWorkflowEntity(context$store, value$grid)$value, error = function(error) NULL)
            listed <- if (identical(o$ruv_control_rule, "supplied_list")) length(unique(choice$settings$ruv_control_ids %||% character()))
            outcomes[RUV_DESIGN_RECORD_FIELDS] <- ruvDesignRecordFields(ruv_design = o$ruv_design,
                ruv_replicate_structure = o$ruv_replicate_structure,
                ruv_grouping_variable = if (identical(o$ruv_replicate_structure, "group")) "group",
                ruv_k_rule = o$ruv_k_rule, ruv_k_typed = if (identical(o$ruv_k_rule, "user")) choice$settings$ruv_k, ruv_k = o$ruv_k,
                ruv_k_estimate = o$ruv_k_estimate, ruv_k_seed = o$ruv_k_seed, ruv_k_permutations = choice$k_estimate$permutations,
                ruv_control_rule = o$ruv_control_rule, ruv_control_list_sha256 = o$ruv_control_list_sha256, ruv_control_list_count = listed,
                ruv_control_list_found = if (length(listed)) listed - length(o$ruv_control_list_unmatched %||% character()),
                ruv_control_count = o$ruv_control_count,
                ruv_first_pass_rule = if (identical(o$ruv_design, "first_pass_nulls")) "edger_qlf_f_test_groups",
                ruv_da_method = if (!is.na(o$ruv_batch_column %||% NA_character_)) {
                    if (isTRUE(o$ruv_applied)) "edger_qlf_factors_batch_in_model" else "edger_qlf_batch"
                } else if (isTRUE(o$ruv_applied)) "edger_qlf_factors_in_model" else "edger_qlf_none",
                ruv_batch_column = o$ruv_batch_column %||% NA_character_, ruv_batch_levels = o$ruv_batch_levels %||% NA_character_)
        }
    } else if (identical(operation, "trx_ruviii_export")) {
        outcomes[c("ruviii_m_source", "k", "negative_control_count")] <- list(value$m_source, value$k, value$control_count)
    }
    outcomes
}

#' The replay of the transcriptomics steps and export (the binding's `replay`), by the name after the prefix.
#' @noRd
trxRouteReplay <- local({
    store_step <- function(binding, manager, step, parameters, config, description) {
        commitWorkflowOmicsStoreStep(manager, step$operation, step$state, config, description)
    }
    list(
        expression_filter = function(binding, manager, step, parameters, config, description) {
            runTrxReferenceExpressionFilter(manager, config, description, state_name = step$state,
                protected_features = parameters[["protected_features", exact = TRUE]])
        },
        duplicate_resolution = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceDuplicateResolution(binding, manager, config, description, state_name = step$state, hydrate = FALSE)
        },
        sample_removal = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceSampleRemoval(binding, manager, parameters$samples, config, description, state_name = step$state,
                hydrate = FALSE)
        },
        qc_finalize = store_step,
        reset = store_step,
        ruvs = function(binding, manager, step, parameters, config, description) {
            # The grid that ran last before the commit is the one the state used.
            previous <- Filter(function(p) identical(p$operation, "trx_ruv_grid"), step$preceded_by %||% list())
            if (!length(previous)) omicsReplayUnsupported(step)
            # KIT-129 sixth pass item 5: a declared design's grid replays from its recorded declaration (the supplied
            # list is a declared parameter of the transcriptomics design, so the record holds it).
            recorded <- previous[[length(previous)]]$parameters
            if ("ruv_design" %in% vapply(recorded, function(parameter) parameter$name, character(1))) {
                design <- workflowReplayParameters(recorded, c(trxRuvDesignParameterNames, RUV_FIRST_PASS_PARAMETERS,
                    intersect("ruv_batch_column", vapply(recorded, function(parameter) parameter$name, character(1)))))
                return(runTrxReferenceRuvs(manager, NULL, config, description, state_name = step$state, design_parameters = design))
            }
            grid <- workflowReplayParameters(previous[[length(previous)]]$parameters,
                c(workflowOperationEntry("trx_ruv_grid")$parameters, "ruv_estimation_counts"))
            runTrxReferenceRuvs(manager, grid[intersect(c(trxRuvGridParameterNames, "ruv_estimation_counts"), names(grid))], config, description,
                state_name = step$state)
        },
        ruviii_export = function(binding, manager, step, parameters, config, description) {
            runTrxReferenceRuviiiExport(manager, parameters$ruviii_m_source)
        })
})

#' The replay's check of a recorded DA formula against the replayed head's (the binding's `da_replay_check`).
#' @noRd
trxDaReplayCheck <- function(manager, settings) {
    derived <- trxRealisedFormula(manager, getWorkflowStateReference(manager))
    if (!identical(settings$formula_string, derived)) {
        cli::cli_abort("the record's DA formula {.val {settings$formula_string}} is not the replayed head's {.val {derived}}",
            class = "workflow_replay_formula_mismatch")
    }
    invisible(NULL)
}

# ---------------------------------------------------------------------------------------------------------------
# The worker's publication operations: KIT-093's renderers on the products, the notebook's file names.
# ---------------------------------------------------------------------------------------------------------------

#' The design without the RUVs covariates: the figures join the notebook's design (Run, group and its own columns).
#' @noRd
trxFigureDesign <- function(x) {
    omicsApplyFigureLevels(x$design[, !startsWith(names(x$design), "W_"), drop = FALSE], x$figure_levels)
}

#' The RUVs display matrix from a RUVs state's inputs (rmd:421-426): the same removeBatchEffect call on the same TMM logCPM
#' and W, for the shared final PCA, which reads the state alone.
#' @noRd
trxStateCorrectedLogCpm <- function(x) {
    pdata <- data.frame(x$design, row.names = x$design$Run, check.names = FALSE)
    w_matrix <- pdata[, startsWith(names(pdata), "W_"), drop = FALSE]
    log_cpm_tmm <- trxTmmLogCpm(x$counts, x$design$group)$log_cpm_tmm
    trxRemoveFactors(log_cpm_tmm, w_matrix, pdata)
}

#' One normalisation stage's matrix (genes by runs) for a RUVs state: raw and TMM logCPM, the RUVs display matrix, the
#' RUVIII matrix of the accepted export.
#' @noRd
trxStageMatrix <- function(manager, source, stage, x) {
    switch(stage,
        raw = trxTmmLogCpm(x$counts, x$design$group)$log_cpm_raw,
        # KIT-312: the stages after RUV hold the feature set the RUVs step left, so the comparison has one
        tmm = {
            ruvs_state <- trxStateRuvs(manager, source)
            trxWithoutRemovedControls(trxSavedMatrix(manager, trxProductValue(manager, ruvs_state$logcpm)$log_cpm), trxRemovedControls(ruvs_state))
        },
        ruvs = trxSavedMatrix(manager, trxStateRuvs(manager, source)$corrected),
        ruviii = {
            export <- manager$.context$snapshot$exports$trx_ruviii_export
            if (is.null(export)) cli::cli_abort("no accepted RUVIII export", class = "workflow_execution_invalid")
            trxWithoutRemovedControls(t(hydrateSavedWorkflowEntity(manager$.context$store, export$reference)$value$newY),
                trxRemovedControls(trxStateRuvs(manager, source)))
        },
        cli::cli_abort("unknown normalisation stage {.val {stage}}", class = "workflow_execution_invalid"))
}

#' Save a figure as the notebook does (ggsave, PNG and PDF).
#' @noRd
trxSaveFigure <- function(plot, directory, name, width, height) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    for (extension in c(".png", ".pdf")) {
        saveFigureFile(file.path(directory, paste0(name, extension)), plot, width = width, height = height, dpi = 300)
    }
    # KIT-131: the PNG device on Windows writes nothing, and says nothing, from 260 characters.
    checkWorkflowFigureFiles(file.path(directory, paste0(name, c(".png", ".pdf"))), "a figure was drawn but its file was not written")
    invisible(NULL)
}

#' A publication's completion value: the source's checkpoint, the display; a failure is the display's message, except a
#' figure drawn but not written (`workflow_figure_unwritten`, KIT-131), which stops the step.
#' @noRd
trxPublicationResult <- function(manager, request, produce) {
    source <- request$input_references$state
    display <- tryCatch(produce(source), error = function(error) {
        if (inherits(error, "workflow_figure_unwritten")) stop(error)
        list(saved = FALSE, message = substr(conditionMessage(error), 1L, 1024L))
    })
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source, display = display)
}

#' The grid's publication (rmd:283-305, 373-393, 429-432): the CCA panels, the workbook, the RUVs display matrix TSV.
#' @noRd
computeWorkflowTrxRuvPublicationAction <- function(manager, request, variant) {
    trxPublicationResult(manager, request, function(source) {
        ruvs <- trxStateRuvs(manager, source)
        grid <- trxProductValue(manager, ruvs$grid)
        # KIT-129 fourth pass item 5: a declared design has no grid, so no canonical-correlation panels or grid workbook;
        # its corrected display matrix is published as today's.
        if (!is.null(grid[["ruv_design", exact = TRUE]])) {
            # T-4: where no RUV ran (the design none, or k = 0) the table is not named or labelled as RUV-corrected. An
            # earlier run's table under the other name is removed once this one is in the project (trxRemoveOtherDisplayTable).
            names <- trxDisplayLogCpmFiles(isTRUE(grid$ruv_design$applied))
            vroom::vroom_write(as.data.frame(trxSavedMatrix(manager, ruvs$corrected)) |> tibble::rownames_to_column("GeneID"),
                file.path(omicsStagedPublicationDir(request, "gene_qc_dir"), names[[1L]]))
            return(list(saved = TRUE, ruv_design = grid$ruv_design$id))
        }
        panels <- trxCcaPanels(grid$best, grid$grid_summary, length(grid$prelim_order))
        graphs <- omicsStagedPublicationDir(request, "publication_graphs_dir")
        trxSaveFigure(panels$grid$plot, graphs, "canonical_correlation_panels", 12, 5)
        wb <- openxlsx::createWorkbook()
        for (sheet in names(panels$workbook)) {
            openxlsx::addWorksheet(wb, sheet)
            openxlsx::writeData(wb, sheet, panels$workbook[[sheet]])
        }
        openxlsx::saveWorkbook(wb, file.path(graphs, "canonical_correlation_optimization_summary.xlsx"), overwrite = TRUE)
        vroom::vroom_write(as.data.frame(trxSavedMatrix(manager, ruvs$corrected)) |> tibble::rownames_to_column("GeneID"),
            file.path(omicsStagedPublicationDir(request, "gene_qc_dir"), "ruv_normalised_log_values.tsv"))
        list(saved = TRUE)
    })
}

#' The display table's file name, then the other name (of an earlier run, or of earlier versions).
#' @noRd
trxDisplayLogCpmFiles <- function(applied) {
    names <- c("ruv_normalised_log_values.tsv", "normalised_log_values.tsv")
    if (applied) names else rev(names)
}

#' Once a run's display table is in the project, the table of the other name (an earlier run's) is removed, so the folder
#' holds one of the two. Nothing is removed before the new table is there.
#' @param published The publication's staged gene QC folder.
#' @param project The project's gene QC folder.
#' @noRd
trxRemoveOtherDisplayTable <- function(published, project) {
    for (applied in c(TRUE, FALSE)) {
        names <- trxDisplayLogCpmFiles(applied)
        if (file.exists(file.path(published, names[[1L]])) && file.exists(file.path(project, names[[1L]])) &&
            !file.exists(file.path(published, names[[2L]]))) {
            unlink(path.expand(file.path(project, names[[2L]])), expand = FALSE)
        }
    }
    invisible(NULL)
}

#' One stage's PCA and RLE (rmd:441-498): the statistics saved for the tab, the two figures staged.
#' @noRd
computeWorkflowTrxQcFiguresAction <- function(manager, request, variant) {
    trxPublicationResult(manager, request, function(source) {
        stage <- request$parameters$stage
        x <- trxAssayInputs(readWorkflowOmicsState(transcriptomicsDeclarationBinding, manager, source))
        mat <- trxStageMatrix(manager, source, stage, x)
        design <- trxFigureDesign(x)
        stats <- list(pca = trxPcaStats(mat, design), rle = trxRleStats(mat, design))
        directory <- omicsStagedPublicationDir(request, "gene_qc_dir")
        # The last stage of a run without an unwanted factor removed nothing; its title says so (the file name is unchanged).
        shown <- if (identical(stage, "ruvs") && !any(startsWith(names(x$design), "W_"))) "after TMM (no unwanted variation removed)" else stage
        note <- if (identical(stage, "ruvs") && identical(shown, stage)) trxCorrectedNote else identity
        save <- function(name, figure, width) saveFigureFile(file.path(directory, paste0("trx_", stage, "_", name, ".png")),
            omicsFitFigureTitle(note(figure), width, 6, dpi = 150), width = width, height = 6, dpi = 150)
        save("pca", trxPcaPlot(stats$pca, paste("PCA:", shown)), 7)
        save("rle", trxRlePlot(stats$rle, paste("RLE:", shown)), 9)
        save("correlation", trxPearsonPlot(trxPearsonPairs(mat, design), paste("Sample correlation:", shown)), 7)
        checkWorkflowFigureFiles(file.path(directory, paste0("trx_", stage, c("_pca.png", "_rle.png", "_correlation.png"))),
            "a figure was drawn but its file was not written")
        list(saved = TRUE, stats = saveWorkflowStateValue(manager$.context, stats, "trx-qc-stats", codec = "rds"))
    })
}

#' The notebook's composite figures: the normalisation-stage grid (rmd:490-511) or the RUVIII before and after (rmd:730-745).
#' @noRd
computeWorkflowTrxCompositeFigureAction <- function(manager, request, variant) {
    trxPublicationResult(manager, request, function(source) {
        object <- readWorkflowOmicsState(transcriptomicsDeclarationBinding, manager, source)
        x <- trxAssayInputs(object)
        stage <- function(name) trxStageMatrix(manager, source, name, x)
        graphs <- omicsStagedPublicationDir(request, "publication_graphs_dir")
        if (identical(request$parameters$figure, "ruviii_before_and_after")) {
            grid <- trxRuviiiGrid(stage("tmm"), t(stage("ruviii")), trxFigureDesign(x))
            trxSaveFigure(grid$grid$plot, graphs, "ruviii_before_and_after", 11, 8)
        } else {
            ruvs <- trxStateRuvs(manager, source)
            grid <- trxNormStageGrid(stage("raw"), stage("tmm"), stage("ruvs"), trxFigureDesign(x), ruvs$k)
            # KIT-327: the figure of the RUV factors against the design, as its own file and, where there is one, below
            # the grid: each is placed as one whole element, so the grid keeps its title and caption and the factor
            # figure its own. Without a factor (or on a failure of the figure) the grid is saved as before.
            factors <- tryCatch({
                d6 <- trxRuvFactorsDesignValue(manager, object, ruvs)
                texts <- omicNormRuvRunTable("transcriptomics")$texts
                if (!is.null(writeRuvFactorsDesignFigure(d6, texts, file.path(graphs, ruvFactorsDesignFileName())))) {
                    list(plot = plotRuvFactorsDesign(d6, texts), height = ruvFactorsDesignSize(d6)$height)
                }
            }, error = function(e) {
                logger::log_warn(paste("The figure of the RUV factors against the design could not be drawn:", conditionMessage(e)))
                unlink(path.expand(file.path(graphs, ruvFactorsDesignFileName())), expand = FALSE)
                NULL
            })
            if (is.null(factors)) {
                trxSaveFigure(grid$grid$plot, graphs, "normalization_comparison_grid", 15, 9)
            } else {
                stacked <- patchwork::wrap_plots(list(patchwork::wrap_elements(full = grid$grid$plot),
                    patchwork::wrap_elements(full = factors$plot)), ncol = 1L, heights = c(9, factors$height))
                trxSaveFigure(stacked, graphs, "normalization_comparison_grid", 15, 9 + factors$height)
            }
        }
        list(saved = TRUE)
    })
}

#' The DE publication (rmd:558-583, 597-664, 755-775) from the accepted manifest: per contrast the DE CSV, the volcano and
#' the significance bar; the top genes of every contrast; the summary text of the first contrast, the dataset line the
#' project's (`parameters$dataset`): the grid summary only for a run of the legacy grid (KIT-192).
#' @noRd
computeWorkflowTrxDaPublicationAction <- function(manager, request, variant) {
    trxPublicationResult(manager, request, function(source) {
        context <- manager$.context
        if (is.null(context$snapshot$da_results)) cli::cli_abort("no accepted DA manifest", class = "workflow_execution_invalid")
        manifest <- resolveWorkflowStateValue(context, context$snapshot$da_results)
        object <- readWorkflowOmicsState(transcriptomicsDeclarationBinding, manager, manifest$source)
        da_dir <- omicsStagedPublicationDir(request, "da_output_dir")
        graphs <- omicsStagedPublicationDir(request, "publication_graphs_dir")
        # KIT-220 (VAL-191 (1)): the figures, the top genes and the summary line at the run's threshold.
        qvalue <- manifest$parameters$qvalue
        annotated <- list()
        for (contrast in names(manifest$results)) {
            entry <- manifest$results[[contrast]]
            # a comparison that was not tested has a product without tables
            if (is.null(entry$products$da_contrast) || !length(entry$assays)) next
            results <- hydrateSavedWorkflowEntity(context$store, entry$products$da_contrast)$value$assays[[1L]]$results
            name <- entry$comparison
            de <- trxAnnotateDe(results$top_table, object@count_data[[1L]], name, object@gene_id_column, object@annotation_id_column,
                fdr_thresh = qvalue)
            files <- trxDaPublicationNames(name)
            utils::write.csv(de$de_annotated, file.path(da_dir, files$table), row.names = FALSE)
            trxSaveFigure(omicsFitFigureTitle(trxVolcano(de$de_annotated, contrast, fdr_thresh = qvalue)$plot, 8, 7),
                file.path(graphs, "Volcano_Plots"), files$volcano, 8, 7)
            trxSaveFigure(omicsFitFigureTitle(trxSignificanceBar(de$de_annotated, contrast, fdr_thresh = qvalue)$plot, 7, 5),
                file.path(graphs, "NumSigDeMolecules"), files$bar, 7, 5)
            annotated[[contrast]] <- de
        }
        if (!length(annotated)) cli::cli_abort("no contrast has a result", class = "workflow_execution_invalid")
        vroom::vroom_write(dplyr::bind_rows(lapply(annotated, `[[`, "top_de")), file.path(da_dir, "top_de_genes.tsv"))
        grid <- trxProductValue(manager, trxStateRuvs(manager, manifest$source)$grid)
        # KIT-192: a declared RUV design (none, a k of 0, or factors) ran no grid search, so there is no grid summary to
        # write (as the RUV publication, above); its choices are in the analysis record and the report.
        if (is.null(grid[["ruv_design", exact = TRUE]])) {
            trxWriteSummaryText(trxSummaryText(grid$best, length(grid$prelim_order), manifest$parameters$formula, names(annotated)[[1L]],
                annotated[[1L]]$de_annotated, grid$grid_summary, fdr_thresh = qvalue), request$parameters$dataset,
                file.path(da_dir, "ruv_optimization_summary.txt"))
        }
        list(saved = TRUE)
    })
}

#' The names the DE publication writes for one contrast (KIT-212: made callable so the Summary can list the files a DA
#' made; the names are unchanged): the DE CSV in the DA folder, and the bases of the volcano (`Volcano_Plots`) and the
#' significance bar (`NumSigDeMolecules`), each written as `.png` and `.pdf`.
#' @param name The contrast's comparison name (the manifest entry's `comparison`).
#' @return `list(table, volcano, bar)`.
#' @noRd
trxDaPublicationNames <- function(name) {
    list(table = paste0("de_results_", name, ".csv"), volcano = paste0("volcano_plot_", name), bar = paste0("summary_barplot_", name))
}

#' Write the summary text as the notebook does (rmd:756-775), the dataset line the project's.
#' @noRd
trxWriteSummaryText <- function(summary, dataset, path) {
    lines <- summary$lines
    lines[[4L]] <- paste("Dataset:", dataset %||% "not recorded")
    writeLines(lines, path)
    utils::write.table(summary$grid_table, file = path, append = TRUE, sep = "\t", row.names = FALSE, quote = FALSE)
    invisible(path)
}

#' The integration export's writer (the binding's `integration_export`): the accepted RUVIII matrix, samples by genes with
#' a `Run` column, as the notebook writes it for MOFA (rmd:714-724). KIT-136: when the head's RUV step applied no RUV
#' (design `none`, or k of 0; KIT-129), the TMM logCPM it read, in the same layout.
#' @noRd
trxWriteIntegrationExport <- function(manager, parameters, path) {
    invisible(withWorkflowLineTables(manager, function() trxWriteIntegrationExportRead(manager, path)) %||%
        abortIntegrationInput("the tables behind this one are no longer open in this session: run the normalisation again"))
}

#' `trxWriteIntegrationExport`, over the tables of the head's line.
#' @noRd
trxWriteIntegrationExportRead <- function(manager, path) {
    state <- trxIntegrationRuvState(manager)
    if (!is.null(state) && !state$applied) {
        # KIT-312: the supplied controls the RUVs step removed are not in the file
        log_cpm <- trxWithoutRemovedControls(trxSavedMatrix(manager, trxProductValue(manager, state$ruvs$logcpm)$log_cpm),
            trxRemovedControls(state$ruvs))
        vroom::vroom_write(as.data.frame(t(log_cpm)) |> tibble::rownames_to_column("Run"), path)
        return(invisible(path))
    }
    export <- manager$.context$snapshot$exports$trx_ruviii_export
    if (is.null(export)) cli::cli_abort("no accepted RUVIII export", class = "workflow_execution_invalid")
    # KIT-207 (SD-4 (a)): the export must have been made from the lineage's RUVs state, as `trxIntegrationInputSource`
    # requires; an earlier run's matrix is refused before the file is written.
    if (!is.null(state) && !identical(export$source$entity_id, state$reference$entity_id)) {
        abortIntegrationInput("the accepted RUVIII export was made from an earlier RUV step: run the export again, then save again")
    }
    newY <- hydrateSavedWorkflowEntity(manager$.context$store, export$reference)$value$newY
    # KIT-224 (OD-2): each gene keeps its TMM logCPM level in the file.
    newY <- trxRuviiiExportRestoredValues(manager, export, newY)
    vroom::vroom_write(as.data.frame(newY) |> tibble::rownames_to_column("Run"), path)
    invisible(path)
}

#' The accepted RUVIII export's values with each gene's level restored (KIT-224, the owner's decision OD-2 of
#' 2026-11-25): RUV-III estimates W from the controls' uncentred logCPM, so every gene is shifted by a constant; the
#' export file and the integration input add it back (`restoreRuvFeatureLevels`), so that each gene's mean over the runs
#' is its TMM logCPM mean there and differences between runs are RUV-III's. The reference is the logCPM the export read,
#' from the export's own source state (the export records no `logcpm`). The product `newY` is not changed.
#' @param export The accepted export (`snapshot$exports$trx_ruviii_export`).
#' @param newY The export's `newY`, samples by genes.
#' @return `newY` with each gene's level restored, samples by genes.
#' @noRd
trxRuviiiExportRestoredValues <- function(manager, export, newY) {
    log_cpm <- trxSavedMatrix(manager, trxProductValue(manager, trxStateRuvs(manager, export$source)$logcpm)$log_cpm)
    t(restoreRuvFeatureLevels(t(newY), log_cpm[colnames(newY), rownames(newY), drop = FALSE]))
}

#' The head lineage's RUVs state (KIT-136): its reference, record and product, and whether it applied RUV (the
#' product's `ruv_applied` with k above 0; today's grid always does, a declared design `none` or a k of 0 does not).
#' @param manager The session's owner, inside its state scope.
#' @return `list(reference, record, ruvs, applied)`, or NULL when the head's lineage has no RUVs state.
#' @noRd
trxIntegrationRuvState <- function(manager) {
    lineage <- protIntegrationInputLineage(manager, until = "trx_ruvs")
    if (!"trx_ruvs" %in% names(lineage) || is.null(lineage$trx_ruvs) || workflowNewerTable(manager, "trx_ruvs")) return(NULL)
    reference <- getWorkflowStateReference(manager, "trx_ruvs")
    ruvs <- trxStateRuvs(manager, reference)
    list(reference = reference, record = lineage$trx_ruvs, ruvs = ruvs,
        applied = isTRUE(ruvs$outcomes$ruv_applied) && isTRUE(as.integer(ruvs$k) > 0L))
}

#' Write the transcriptomics integration input (KIT-136; KIT-061's contract): one view, `transcriptomics`, from the head
#' lineage's RUVs state (`trxIntegrationInputSource`); with no such state, or a manager that is not an owner, none is
#' written and an earlier one is removed (K061-3).
#' @param binding The binding (the shared writers' signature).
#' @param dir The omic's folder, `<project>/integration/transcriptomics/`.
#' @return TRUE when an input was written, else FALSE, invisibly.
#' @noRd
trxWriteIntegrationInput <- function(binding, manager, dir) {
    # KIT-436: the differential analysis is read in the same scope as the source (an item of the input, or its status).
    source <- if (inherits(manager, "DIAStateAdapter")) withWorkflowStateScope(manager, function() {
        input <- trxIntegrationInputSource(manager)
        if (!is.null(input)) input$differential <- trxIntegrationInputDifferential(manager, input)
        input
    })
    if (is.null(source)) {
        removeIntegrationInput(dir)
        return(invisible(FALSE))
    }
    writeIntegrationInput(dir, source$manifest, source$samples, list(transcriptomics = source$matrix),
        list(transcriptomics = source$features),
        corrected = if (!is.null(source$corrected)) list(transcriptomics = source$corrected) else list(),
        differential = source$differential)
    invisible(TRUE)
}

#' The transcriptomics differential analysis as an item of the integration input (KIT-436): the store's DA when it was run
#' on the current table (`workflowDaResultStatus`), per comparison the gene's `logFC`, `PValue` and `FDR` (edgeR's and the
#' other tests' Benjamini-Hochberg adjusted p-value) from the contrast's saved table. No transcriptomics test applies TREAT
#' (`treat_applied` is FALSE for every one), so tau (`treat_lfc`) is 0 and the requested cutoff is kept as
#' `treat_lfc_requested`. Inside the owner's state scope.
#' @param manager The session's owner. @param source `trxIntegrationInputSource()`'s value.
#' @return `list(block, tables)` for `writeIntegrationInput(differential =)`.
#' @noRd
trxIntegrationInputDifferential <- function(manager, source) {
    integrationInputDifferentialFor(manager, "transcriptomics", function() {
        context <- manager$.context
        reference <- context$snapshot$da_results
        da <- resolveWorkflowStateValue(context, reference)
        if (!identical(da$schema, "trx.da_results.v2") || length(da$assays) != 1L) {
            stop("the stored differential analysis is not a single-assay transcriptomics result", call. = FALSE)
        }
        contrasts <- as.data.frame(da$contrasts, stringsAsFactors = FALSE)
        # A comparison that was not tested (a group of one sample) has no table: the others are saved for integration.
        refused <- vapply(as.character(contrasts$contrasts), function(key) {
            entry <- da$results[[key]]
            !is.null(entry) && !length(entry$assays) && length(entry$errors) > 0L
        }, logical(1L), USE.NAMES = FALSE)
        comparisons <- lapply(which(!refused), function(i) {
            key <- as.character(contrasts$contrasts[[i]])
            parsed <- trxParseContrastEntry(key)
            product <- da$results[[key]]$products$da_contrast
            if (is.null(product)) stop(sprintf("the comparison %s has no saved result", parsed$name), call. = FALSE)
            table <- hydrateSavedWorkflowEntity(context$store, product)$value$assays[[da$assays]]$table
            if (!all(c("GeneID", "logFC", "PValue", "FDR") %in% names(table))) {
                stop(sprintf("the comparison %s lacks its Benjamini-Hochberg adjusted p-values", parsed$name), call. = FALSE)
            }
            list(id = key, name = parsed$name, expression = parsed$expr,
                table = data.frame(feature_id = as.character(table$GeneID), log2fc = as.numeric(table$logFC),
                    p_value = as.numeric(table$PValue), p_adjusted_bh = as.numeric(table$FDR), stringsAsFactors = FALSE))
        })
        requested <- as.numeric(da$parameters$lfc %||% 0)
        list(ids = source$matrix$feature_id, comparisons = comparisons,
            source = list(entity_id = reference$entity_id, sha256 = reference$payload$sha256, schema = da$schema,
                state_entity_id = da$source$entity_id),
            model = list(model = da$model$model %||% NA_character_, formula = da$parameters$formula %||% NA_character_,
                treat_lfc = if (isTRUE(da$model$treat_applied) && is.finite(requested)) requested else 0,
                treat_lfc_requested = if (is.finite(requested)) requested else 0,
                threshold = as.numeric(da$parameters$qvalue %||% NA_real_), significance_method = "bh", adjustment = "BH"),
            samples = source$samples, group_column = source$manifest$group_column,
            biological_column = source$manifest$biological_sample_column)
    })
}

#' The transcriptomics integration input (KIT-136; KIT-060 audit rows C3a, C3b). Where the head's RUVs state applied RUV
#' the matrix is the accepted RUVIII export (INT-1, audit row C3b: RUV-III on the TMM logCPM with the RUV step's controls
#' and k, `newY`), genes by runs, role `corrected`; the export must have been made from that state. Where it applied
#' none (design `none` or k of 0) the matrix is the TMM logCPM the step read (no file held it before), role
#' `normalised`. Never the removeBatchEffect display matrix (C3a). The samples are the state's design without the RUVs
#' factors `W_1..W_k` (they are the DA model's, not the export's); the features are the gene id and name.
#' @param manager The session's owner, inside its state scope.
#' @return `list(manifest, samples, matrix, features)`, or NULL when the head's lineage has no RUVs state.
#' @noRd
trxIntegrationInputSource <- function(manager) {
    withWorkflowLineTables(manager, function() trxIntegrationInputRead(manager))
}

#' `trxIntegrationInputSource`, over the tables of the head's line.
#' @noRd
trxIntegrationInputRead <- function(manager) {
    state <- trxIntegrationRuvState(manager)
    if (is.null(state)) return(NULL)
    reference <- state$reference
    spec <- readWorkflowStateMetadata(manager, reference)$data
    slots <- spec$slots
    design <- as.data.frame(materializeWorkflowTable(manager$.context, spec$components$design_matrix))
    design <- design[, !startsWith(names(design), "W_"), drop = FALSE]
    export <- NULL
    if (state$applied) {
        export <- manager$.context$snapshot$exports$trx_ruviii_export
        if (is.null(export)) {
            abortIntegrationInput("the corrected transcriptomics matrix is the RUVIII export: run the export, then save again")
        }
        if (!identical(export$source$entity_id, reference$entity_id)) {
            abortIntegrationInput("the accepted RUVIII export was made from an earlier RUV step: run the export again, then save again")
        }
        export$value <- hydrateSavedWorkflowEntity(manager$.context$store, export$reference)$value
        # KIT-224 (OD-2): each gene keeps its TMM logCPM level (the manifest's `correction$levels`).
        values <- t(trxRuviiiExportRestoredValues(manager, export, export$value$newY))
        product <- list(type = "trx.ruviii", entity_id = export$reference$entity_id, sha256 = export$reference$payload$sha256)
    } else {
        # KIT-312: the supplied controls the RUVs step removed are not in the input (k of 0 included)
        values <- trxWithoutRemovedControls(trxSavedMatrix(manager, trxProductValue(manager, state$ruvs$logcpm)$log_cpm),
            trxRemovedControls(state$ruvs))
        product <- list(type = "trx.tmm_logcpm", entity_id = state$ruvs$logcpm$entity_id, sha256 = state$ruvs$logcpm$payload$sha256)
    }
    sample_ids <- as.character(design[[slots$sample_id]])
    all_runs <- intersect(sample_ids, colnames(values))
    runs <- omicsOrdinarySamples(all_runs, design, slots$sample_id)
    samples <- design[match(runs, sample_ids), , drop = FALSE]
    rownames(samples) <- NULL
    ids <- rownames(values)
    matrix <- data.frame(feature_id = ids, values[, runs, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE,
        row.names = NULL)
    values <- NULL
    # KIT-153 (INT-23): with RUV applied the matrix above is the RUVIII export (corrected); the data set's own matrix is
    # the TMM logCPM the export's RUV-III read (`trx_ruviii_export`'s `logcpm`, the RUVs state's), on its genes and runs.
    corrected <- NULL
    if (state$applied) {
        log_cpm <- trxSavedMatrix(manager, trxProductValue(manager, state$ruvs$logcpm)$log_cpm)
        uncorrected <- data.frame(feature_id = rownames(log_cpm), log_cpm, check.names = FALSE, stringsAsFactors = FALSE,
            row.names = NULL)
        log_cpm <- NULL
        corrected <- matrix
        matrix <- integrationInputUncorrectedOn(uncorrected, corrected, "transcriptomics")
        uncorrected <- NULL
    }
    gene_column <- slots$gene_id_column
    name_column <- slots$annotation_id_column
    genes <- materializeWorkflowTable(manager$.context, spec$components$count_data[[1L]], selected_columns = c(gene_column, name_column))
    gene_names <- as.character(genes[[name_column]])[match(ids, as.character(genes[[gene_column]]))]
    features <- data.frame(feature_id = ids, display_name = ifelse(is.na(gene_names) | !nzchar(gene_names), ids, gene_names),
        stringsAsFactors = FALSE)
    if (!name_column %in% names(features)) features[[name_column]] <- gene_names
    # KIT-167: with the gate on and a gene table saved at count import, the gene-level mapping columns and the gene
    # length (counts unchanged); without one the features are as before.
    if (referenceMappingEnabled()) {
        stored <- readReferenceMapping(manager)
        features <- trxReferenceMappingFeatures(features, readReferenceGenes(manager),
            upid = referenceMappingUpid(stored$record), settings = referenceMappingSettings(stored$record))
    }
    technical <- slots$technical_replicate_id
    if (!is.character(technical) || length(technical) != 1L || !isTRUE(technical %in% names(samples))) technical <- NA_character_
    manifest <- list(omic_type = "transcriptomics",
        workflow = manager$workflow_type %||% manager$.context$snapshot$workflow_type %||% NA_character_,
        matrix_role = "normalised", scale = "log2_cpm",
        normalisation = list(method = "TMM, log2 counts per million", source = list(name = "trx_tmm_logcpm",
            entity_id = state$ruvs$logcpm$entity_id, sha256 = state$ruvs$logcpm$payload$sha256)),
        correction = if (state$applied) trxIntegrationInputCorrection(manager, state, export, samples, technical) else NULL,
        source_state = list(name = "trx_ruvs", entity_id = reference$entity_id, sha256 = reference$payload$sha256,
            gene_id_column = gene_column, annotation_id_column = name_column, product = product),
        sample_id_column = slots$sample_id, group_column = slots$group_id, technical_replicate_column = technical,
        biological_sample_column = integrationInputBiologicalSampleColumn(samples, technical, slots$sample_id))
    manifest$left_out_samples <- omicsLeftOutSamples(all_runs, design, slots$sample_id, manifest$biological_sample_column)
    list(manifest = manifest, samples = samples, matrix = matrix, features = features, corrected = corrected)
}

#' The correction behind a corrected transcriptomics input (KIT-136; audit row C3b): the RUVIII export's replicate
#' structure M, k and controls, and the RUV step that chose them (a new design's every field of
#' `RUV_DESIGN_RECORD_FIELDS`, as the analysis record reads them; today's grid names none).
#' @param state `trxIntegrationRuvState`'s value.
#' @param export The accepted export with its hydrated `value`.
#' @param samples The input's samples (for the replicate sets' levels).
#' @param technical The design's technical-replicate column, or NA.
#' @return The manifest's `correction`.
#' @noRd
trxIntegrationInputCorrection <- function(manager, state, export, samples, technical) {
    value <- export$value
    by_technical <- identical(value$m_source, "technical_replicate")
    grouping <- if (by_technical) technical else "group"
    correction <- list(id = "C3b", method = "RUVIII", m_source = value$m_source, k = value$k,
        control_count = value$control_count %||% sum(value$ctl_mask), control_source = value$control_source,
        replicate_structure = if (by_technical) "technical_replicates" else "group", grouping_variable = grouping,
        matrix = "ruviii_export_values", levels = "restored_to_tmm_logcpm", da_tests = "counts_with_ruvs_factors_in_model")
    outcomes <- workflowRecordStepOutcomes(manager$.context, "trx_ruvs", "trx_ruvs", state$record, list())
    if (!is.null(ruvDesignRecordOutcomes(outcomes))) correction <- c(correction, ruvDesignRecordOutcomes(outcomes))
    correction <- lapply(correction, function(value) if (is.null(value)) NA else value)
    correction$grouping_levels <- I(if (is.character(grouping) && length(grouping) == 1L && isTRUE(grouping %in% names(samples)))
        unique(as.character(samples[[grouping]])) else character())
    c(list(state = "trx_ruvs"), correction)
}

#' The interactive volcano of one contrast (rmd:673-693; the binding's `volcano_widget`): Glimma on the contrast's DGELRT
#' with the annotation aligned to its order. A failure is the page action's recorded message.
#' KIT-220 (VAL-191 (1)): the status is Glimma's documented default (`edgeR::decideTests.DGEExact`, BH) at the given
#' threshold, not at its fixed 0.05.
#' KIT-344 (T23): the table shows the gene id and one name column (DisplaySymbol, not GeneName as well) and the adjusted p-value, with readable labels.
#' @noRd
trxVolcanoWidget <- function(da_results_list, selected_contrast, selected_assay, da_q_val_thresh = 0.05) {
    # The results are read by what was tested: after the comparisons are edited on the design, the entry of today's design
    # can differ in its expression while the name is the same, or be only the name.
    results <- da_results_list$contrasts_results[[selected_assay]]$results
    if (!selected_contrast %in% names(results)) {
        same <- names(results)[sub("=.*$", "", names(results)) == sub("=.*$", "", selected_contrast)]
        if (length(same)) selected_contrast <- same[[1L]]
    }
    entry <- results[[selected_contrast]]
    # KIT-407 (R-02): the rank test has no per-gene model to draw; the interactive volcano is refused with a plain notice
    # (the page action shows the message). A model with no residual degree of freedom has no test either (KIT-331): nothing.
    if (!is.null(entry) && is.null(entry$qlf) && !is.null(entry$top_table$W) && any(!is.na(entry$top_table$PValue))) {
        # DRAFT WORDING FOR THE OWNER (the message; WORDING-093).
        trxAbort("The interactive volcano plot is not available for the Wilcoxon rank-sum test; the volcano plot and the results table show this comparison.",
            c("trx_volcano_unavailable", "trx_error"))
    }
    if (is.null(entry) || is.null(entry$qlf)) return(NULL) # KIT-331: a model with no residual degree of freedom has no test
    name <- trxParseContrastEntry(selected_contrast)$name
    object <- da_results_list$theObject
    de <- trxAnnotateDe(entry$top_table, object@count_data[[1L]], name, object@gene_id_column, object@annotation_id_column,
        fdr_thresh = da_q_val_thresh)$de_annotated
    inputs <- trxGlimmaInputs(de, entry$qlf, selected_contrast)
    # KIT-407 (VAL-925): the limma-voom fit is limma's moderated fit of one coefficient, drawn with Glimma's limma method
    # and limma's own BH status; the default's DGELRT is drawn as before.
    if (inherits(entry$qlf, "MArrayLM")) {
        return(glimmaReadableLabels(Glimma::glimmaVolcano(entry$qlf, coef = 1L, main = inputs$main,
            anno = inputs$anno, display.columns = c("DisplaySymbol", "AdjPValue"),
            status = limma::decideTests(entry$qlf, adjust.method = "BH", p.value = da_q_val_thresh)[, 1L])))
    }
    glimmaReadableLabels(Glimma::glimmaVolcano(entry$qlf, main = inputs$main, anno = inputs$anno, display.columns = c("DisplaySymbol", "AdjPValue"),
        status = edgeR::decideTests.DGEExact(entry$qlf, adjust.method = "BH", p.value = da_q_val_thresh)))
}

#' The tab's final PCA (the binding's `final_pca`) on the RUVs display matrix.
#' @noRd
trxFinalPca <- function(object, color = "group", shape = NULL) {
    x <- trxAssayInputs(object)
    k <- sum(startsWith(names(x$design), "W_"))
    title <- if (k > 0L) sprintf("PCA: After RUVs (k=%d)", k) else "PCA: After TMM normalisation (no unwanted variation removed)"
    plot <- trxPcaPlot(trxPcaStats(trxStateCorrectedLogCpm(x), trxFigureDesign(x)), title, group_col = color %||% "group")
    if (k > 0L) trxCorrectedNote(plot) else plot
}

#' The filtering metrics of a state (the binding's `filtering_metrics`): genes, and per run the library size and the genes
#' detected.
#' @noRd
trxFilteringMetrics <- function(object) {
    x <- trxAssayInputs(object)
    list(genes = nrow(x$counts), library_size = colSums(x$counts), detected_genes = colSums(x$counts > 0))
}

#' The DE kernel's inputs from the count table: the counts in the design's run order and the gene annotation.
#' @noRd
trxDaAssayInput <- function(table, assay, design, sample_id, id_column, annotation_id_column) {
    list(expr_matrix = trxPageCounts(table, design$Run, id_column),
        annotation_info = data.frame(GeneID = table[[id_column]], GeneName = table[[annotation_id_column]], stringsAsFactors = FALSE))
}

#' KIT-316: what the after stage reads of a transcriptomics RUV state: the TMM logCPM the count of factors read (the
#' step's saved product, supplied controls included), the run's factors, k and saved estimate, and as the values of the
#' test the logCPM of the genes the state keeps (the test itself is a count model with the factors in it, on every
#' option, so no option is a legacy one here). With supplied controls the kernel is the run's own (`trxRuvFactors`) on
#' the counts of the state before the step.
#' @return The `inputs` of `buildRuvDiagnosticsProduct`.
#' @noRd
trxRuvDiagnosticsRunInputs <- function(binding, manager, source) {
    object <- readWorkflowOmicsState(binding, manager, source)
    ruvs <- trxStateRuvs(manager, source)
    grid <- trxProductValue(manager, ruvs$grid)
    log_cpm <- trxSavedMatrix(manager, trxProductValue(manager, ruvs$logcpm)$log_cpm)
    declared <- grid[["ruv_design", exact = TRUE]]
    design <- as.data.frame(object@design_matrix)
    # VAL-1257: the diagnostics read the ordinary samples.
    runs <- omicsOrdinarySamples(colnames(log_cpm), design, object@sample_id)
    rows <- design[match(runs, as.character(design[[object@sample_id]])), , drop = FALSE]
    technical <- resolveProtTechnicalReplicateBlock(rows, object@group_id, object@technical_replicate_id, check = FALSE)
    W <- as.matrix(ruvs$W)
    k <- as.integer(ruvs$k %||% 0L)
    supplied <- identical(declared$control_rule, "supplied_list")
    entered <- if (supplied) ruvDiagnosticsEnteredState(manager, source)
    kernel <- if (!is.null(entered)) {
        x <- trxAssayInputs(readWorkflowOmicsState(binding, manager, entered))
        function(control_ids, excluded_ids) {
            keep <- !rownames(x$counts) %in% excluded_ids
            tryCatch({
                fit <- trxRuvFactors(x$counts[keep, , drop = FALSE], log_cpm[rownames(x$counts)[keep], , drop = FALSE], x$design,
                    rownames(x$counts)[keep & rownames(x$counts) %in% control_ids], k, declared$method)
                estimated <- as.matrix(fit$W)
                if (nrow(estimated) == ncol(x$counts)) rownames(estimated) <- colnames(x$counts)
                list(status = "ok", reason = NA_character_, W = estimated)
            }, error = function(e) list(status = "refused", reason = conditionMessage(e), W = NULL))
        }
    } else {
        function(control_ids, excluded_ids) list(status = "refused", reason = "the state before the RUV step was not found", W = NULL)
    }
    run <- list(legacy = FALSE, terms = if (ncol(W) > 0L) W[runs, , drop = FALSE],
        test_values = log_cpm[rownames(log_cpm) %in% rownames(trxAssayInputs(object)$counts), runs, drop = FALSE],
        all_features = identical(declared$control_rule, "all_features"), estimate = grid$k_estimate, supplied = supplied, k = k,
        ruv_values = log_cpm[, runs, drop = FALSE], kernel = kernel,
        # D6: this step's outcomes keep the largest per-factor value of UVR-070 only, so D6 calls UVR-070's function on W
        first_pass_check = "ruv_design_correlation" %in% names(ruvs$outcomes),
        # KIT-314's batch designs: the test carries the declared batch as a model term, which D7 describes
        batch_in_model = !is.null(declared$batch_column),
        # KIT-327: the recorded check (the declared designs only; the earlier RUV grid records none) and the setting's
        # ids, for D6's limit. A grid without a declared design is the approach of earlier versions (`trxRuvDesignResult`).
        association = if (!is.null(ruvs$outcomes$ruv_group_association_outcome)) ruvs$outcomes[ruvGroupAssociationRecordFields],
        setting = list(omic = "transcriptomics", ruv_design = declared$id, ruv_k_rule = declared$k_rule,
            earlier_approach = is.null(declared)))
    list(scale = "tmm_log_cpm", group_column = object@group_id, sample_column = object@sample_id,
        technical_replicate_column = object@technical_replicate_id, assays = list(genes = list(values = log_cpm[, runs, drop = FALSE], design = rows,
        units = if (isTRUE(technical$technical)) technical$block, offset = 0, estimate = grid$k_estimate, run = run)))
}

#' KIT-327 (3.5): D6 of a RUVs state for the figure of the factors against the design, from the step's factors, the
#' state's design rows and the recorded check only, as `trxRuvDiagnosticsRunInputs` reads them (no matrix).
#' @param manager The state manager. @param object The RUVs state's object. @param ruvs Its product value (`trxStateRuvs`).
#' @return D6's value.
#' @noRd
trxRuvFactorsDesignValue <- function(manager, object, ruvs) {
    if (is.null(ruvs$W) || NCOL(ruvs$W) == 0L) return(list(status = "no_terms"))
    declared <- trxProductValue(manager, ruvs$grid)[["ruv_design", exact = TRUE]]
    W <- as.matrix(ruvs$W)
    ruvFactorsDesignValue(W, object@design_matrix, object@group_id, object@sample_id, object@technical_replicate_id,
        association = if (!is.null(ruvs$outcomes$ruv_group_association_outcome)) ruvs$outcomes[ruvGroupAssociationRecordFields],
        setting = list(omic = "transcriptomics", ruv_design = declared$id, ruv_k_rule = declared$k_rule,
            earlier_approach = is.null(declared)),
        first_pass_check = "ruv_design_correlation" %in% names(ruvs$outcomes))
}

#' The worker's publication operations of the transcriptomics route (the binding's `publications`).
#' @noRd
trxRoutePublications <- list(c("filtering_metrics", "computeWorkflowOmicsFilteringMetricsAction"),
    c("ruv_publication", "computeWorkflowTrxRuvPublicationAction"), c("qc_figures", "computeWorkflowTrxQcFiguresAction"),
    c("ruv_diagnostics", "computeWorkflowOmicsRuvDiagnosticsAction"),
    c("composite_figure", "computeWorkflowTrxCompositeFigureAction"), c("da_publication", "computeWorkflowTrxDaPublicationAction"),
    c("da_tab_results", "computeWorkflowOmicsDaTabResultsAction"), c("final_pca", "computeWorkflowOmicsFinalPcaAction"),
    c("volcano_page", "computeWorkflowOmicsVolcanoPageAction"), c("session_export", "computeWorkflowOmicsSessionExportAction"),
    c("integration_export", "computeWorkflowOmicsIntegrationExportAction"))

# ---------------------------------------------------------------------------------------------------------------
# The binding.
# ---------------------------------------------------------------------------------------------------------------

#' The transcriptomics binding of the omics declaration core.
#' @noRd
transcriptomicsDeclarationBinding <- list(
    omic_type = "transcriptomics", prefix = "trx", class = "TranscriptomicsAssayData", data_slot = "count_data",
    id_slot = "gene_id_column", fields = transcriptomicsOperationFields, merge = transcriptomicsPartitionMerge,
    design_field = "design_matrix", feature_noun = "gene", long_table = "da_genes_long", design_input_prefix = "trx_counts_",
    step_scope = "the transcriptomics step", da_scope = "the transcriptomics DA",
    step_labels = c(trx_expression_filter = "2_Expression_Filtered", trx_duplicate_resolution = "2a_Duplicates_Resolved",
        trx_sample_removal = "2b_Samples_Removed", trx_qc_finalize = "3_QC_Complete", trx_ruvs = "4_RUVs",
        trx_reset = "0_Reset"),
    steps = trxRouteSteps,
    worker_steps = c("trx_expression_filter", "trx_duplicate_resolution", "trx_sample_removal", "trx_tmm_logcpm", "trx_ruv_grid", "trx_ruvs", "trx_da_contrast", "trx_ruviii_export"),
    # KIT-100: the filter and TMM/logCPM default to `partitioned` (user, 2026-11-07, on KIT-099's large pairs: exact, peak
    # .941 and .979 of `whole`); every other step to `whole`.
    default_variants = c(trx_expression_filter = "partitioned", trx_tmm_logcpm = "partitioned"),
    publications = trxRoutePublications,
    filtering_steps = c("trx_expression_filter", "trx_duplicate_resolution"),
    native_steps = "trx_da_contrast",
    dependency_parameters = c("logcpm", "grid"),
    replay = trxRouteReplay,
    record_outcomes = trxRouteRecordOutcomes,
    read_template = trxReadTemplate,
    # KIT-341: the duplicate gene IDs, read from the ID column only (the shell read would build a zero-row count table).
    detect_duplicates = trxDetectDuplicates,
    # The shared DA declaration's edgeR QL settings, design, halves and model record (decision 2).
    da_fixed = list(model = "edgeR_QL", dispersion_robust = TRUE, fit_robust = TRUE, adjust = "BH", treat = FALSE),
    da_design = trxDaDesign,
    da_fit_takes_pooled = TRUE, # VAL-1253: `trxDaFit` takes them out after its TMM factors
    da_preflight = trxDaPreflight,
    da_assay_input = trxDaAssayInput,
    da_fit = function(data, design, formula_string, sample_id, ..., da_test = NULL) trxDaFit(data, design, formula_string, da_test = da_test),
    # KIT-407 (VAL-925): the DA declaration takes a `da_test` parameter and the screen offers the test (limma-voom beside the default).
    test_choice = TRUE,
    da_apply = function(fit, contrast, ...) trxDaApply(fit, contrast),
    # KIT-407 (VAL-936): the rank test is refused before the run, per contrast, naming the contrasts that fail (`trxDaTestRefusal`).
    da_test_refusal = function(manager, source, settings, contrasts) trxDaTestRefusal(manager, source, settings, contrasts),
    da_format = trxDaFormat,
    da_count = trxDaCount,
    da_model = trxDaModel,
    da_replay_check = trxDaReplayCheck,
    qc_dir_role = "gene_qc_dir",
    filtering_metrics = trxFilteringMetrics,
    final_pca = trxFinalPca,
    volcano_widget = trxVolcanoWidget,
    heatmap_values = function(manager, state, ids) trxDaHeatmapValues(manager, state, ids),
    integration_export = trxWriteIntegrationExport,
    # KIT-136: the declared integration input, written beside the integration export (`trxWriteIntegrationInput`).
    integration_input = trxWriteIntegrationInput
)

#' Identify the transcriptomics DA manifest.
#' @noRd
isTrxResultManifest <- function(value) is.list(value) && isTRUE(value[["schema", exact = TRUE]] %in% "trx.da_results.v2")

# ---------------------------------------------------------------------------------------------------------------
# The wrappers: what KIT-096/097's tabs and the record's replay call.
# ---------------------------------------------------------------------------------------------------------------

#' The transcriptomics state read for one action (KIT-075).
#' @noRd
readTrxWorkflowState <- function(manager, reference = NULL) readWorkflowOmicsState(transcriptomicsDeclarationBinding, manager, reference)

#' The design step on the owner: the `design_builder` provenance and the inputs (`trx_counts_<n>`, `design_file`).
#' @noRd
recordTrxDesignProvenance <- function(manager, object, source_dir = NULL, design_file = NULL) {
    recordWorkflowOmicsDesignProvenance(transcriptomicsDeclarationBinding, manager, object, source_dir, design_file)
}

#' The expression filter's tab step.
#' @noRd
trxExpressionFilterStep <- function(description = NULL, state_name = NULL, protected_features = NULL) {
    list(operation = "trx_expression_filter", parameters = if (length(protected_features)) list(protected_features = protected_features) else list(),
        state_name = state_name %||% "trx_expression_filtered",
        description = description %||% "Applied the expression filter (filterByExpr) and removed zero-variance genes")
}

#' Run the expression filter on the head and commit it.
#' @param variant `whole` or `partitioned`; NULL runs the registry default (`partitioned`, KIT-100).
#' @noRd
runTrxReferenceExpressionFilter <- function(manager, config, description = NULL, state_name = NULL, variant = NULL,
    protected_features = NULL) {
    step <- trxExpressionFilterStep(description, state_name, protected_features)
    if (!is.null(variant)) step$parameters$variant <- variant
    runWorkflowOmicsReferenceStep(manager, step, config)
}

#' A product-only step on a source, rooted in the head (a hit from a store whose head does not root it).
#' @noRd
trxRunProduct <- function(manager, operation, source, parameters, dependencies = list()) {
    entry <- workflowOperationEntry(operation)
    # KIT-100: a product whose default is not `whole` runs that variant in process too, as in the worker (KIT-089's rule in
    # runWorkflowOmicsReferenceStep), so the provenance names what ran.
    if (is.null(parameters$variant) && !identical(entry$default_variant %||% "whole", "whole")) parameters$variant <- entry$default_variant
    # KIT-129 integration item 1: the declared design's choice when the request names it, as on the worker.
    chosen <- workflowRequestOperation(manager, entry, source, parameters)
    run <- runSavedOperation(manager, chosen$declaration, source, chosen$parameters, dependencies)
    if (is.null(manager$.context$snapshot$products[[run$reference$entity_id]])) rootWorkflowProduct(manager, run$reference, c(list(source), dependencies))
    run
}

#' The RUV step's request from the tab's settings (KIT-129 integration item 1), in process and on the worker: today's
#' grid parameters, or, with the gate on and a new design named (`ruv_design`), that design's canonical parameters.
#' @param settings The grid's parameters (`trxNormGridParameters`), with the design's when the tab names one.
#' @return `list(grid, design)`: the grid's parameters, or NULL; the design's, or NULL.
#' @noRd
trxNormRuvRequest <- function(settings) {
    design <- settings[["ruv_design", exact = TRUE]]
    if (!omicGuiRuvDesignEnabled("transcriptomics") || !is.character(design) || identical(design, "legacy")) return(list(grid = settings, design = NULL))
    canonical <- trxCanonicalRuvDesignParameters(settings)
    list(grid = NULL, design = canonical[c(trxRuvDesignParameterNames, intersect("ruv_batch_column", names(canonical)))])
}

#' The choice of a declared RUV design on a source (KIT-129 W4), rooted in the head as `trxRunProduct` roots the grid.
#' The declaration is not the registry's (`trxRuvGridOperation(binding, "declared")`): nothing selects it by default.
#' @noRd
trxRunRuvDesign <- function(manager, source, logcpm, design_parameters) {
    # Audit F-07: the identity is taken from the canonical parameters.
    given <- design_parameters[intersect(RUV_FIRST_PASS_PARAMETERS, names(design_parameters))]
    design_parameters <- trxCanonicalRuvDesignParameters(design_parameters)
    # KIT-313: a first-pass design carries the variant's share and floor (the omic's default unless a record made before
    # replays), as `workflowRequestOperation` does on the worker.
    request <- ruvFirstPassRequest("trx_ruv_grid", c(design_parameters[trxRuvDesignParameterNames], given))
    first_pass <- request[intersect(RUV_FIRST_PASS_PARAMETERS, names(request))]
    batch_parameters <- design_parameters[intersect("ruv_batch_column", names(design_parameters))]
    run <- runSavedOperation(manager, trxRuvGridOperation(transcriptomicsDeclarationBinding, "declared", first_pass = length(first_pass) > 0L,
            batch = length(batch_parameters) > 0L),
        source, c(list(logcpm = logcpm$entity_id), design_parameters[trxRuvDesignParameterNames], first_pass, batch_parameters), list(logcpm))
    if (is.null(manager$.context$snapshot$products[[run$reference$entity_id]])) rootWorkflowProduct(manager, run$reference, list(source, logcpm))
    run
}

#' What the RUVs step added to the design, for its description and the log.
#' @noRd
trxRuvsAddedText <- function(k) {
    if (isTRUE(k == 0)) return("RUVs: no factor added to the design (k = 0)")
    sprintf("RUVs: W_1..W_%d added to the design", k)
}

#' The RUVs state's description: today's words for today's grid; the design and what it did for a declared one.
#' @noRd
trxRuvsDescription <- function(choice) {
    declared <- choice[["ruv_design", exact = TRUE]]
    if (is.null(declared)) return(trxRuvsAddedText(choice$chosen$k))
    if (!declared$applied) return(sprintf("RUV design %s: no factor added to the design (%s)", declared$id, declared$reason))
    sprintf("RUV design %s (%s): W_1..W_%d added to the design", declared$id, declared$method, declared$k)
}

#' TMM/logCPM, the grid and RUVs on the head, the RUVs state committed (the products before it are its `preceded_by`).
#' @param grid_parameters trxRuvGridParameters' list.
#' @param design_parameters KIT-129 W4. NULL (the default): today's grid with `grid_parameters`. `trxRuvDesignParameters`'
#'   list: the declared design's choice in the grid's place; `grid_parameters` is not read.
#' @return The RUVs step's run, reference and value, with `logcpm` and `grid`, the products' runs.
#' @noRd
runTrxReferenceRuvs <- function(manager, grid_parameters, config, description = NULL, state_name = NULL, design_parameters = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the transcriptomics RUVs needs the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager)
        logcpm <- trxRunProduct(manager, "trx_tmm_logcpm", source, list())
        grid <- if (is.null(design_parameters)) {
            trxRunProduct(manager, "trx_ruv_grid", source, c(list(logcpm = logcpm$reference$entity_id),
                grid_parameters[intersect(c(trxRuvGridParameterNames, "ruv_estimation_counts"), names(grid_parameters))]),
                list(logcpm$reference))
        } else {
            trxRunRuvDesign(manager, source, logcpm$reference, design_parameters)
        }
        step <- list(operation = "trx_ruvs", parameters = list(logcpm = logcpm$reference$entity_id, grid = grid$reference$entity_id),
            state_name = state_name %||% "trx_ruvs", description = description %||% trxRuvsDescription(grid$value))
        result <- runWorkflowOmicsReferenceStep(manager, step, config, source = source, dependencies = list(logcpm$reference, grid$reference))
        c(result, list(logcpm = logcpm, grid = grid))
    })
}

#' The DA on a RUVs state, the formula realised from its design (one declaration per contrast on one saved fit).
#' @param settings `da_q_val_thresh` (FDR threshold) and `treat_lfc_cutoff` (the display threshold; no treat).
#' @noRd
runTrxReferenceDaAnalysis <- function(manager, source, settings, contrasts) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the transcriptomics DA needs the session's state owner", class = "saved_entity_scope")
    settings$formula_string <- withWorkflowStateScope(manager, function() trxRealisedFormula(manager, source))
    runWorkflowOmicsReferenceDaAnalysis(transcriptomicsDeclarationBinding, manager, source, settings, contrasts)
}

#' The RUVIII export on the head after DA, on the logCPM and grid its RUVs step used, accepted on the head.
#' @param m_source `group` (the notebook) or `technical_replicate`.
#' @noRd
runTrxReferenceRuviiiExport <- function(manager, m_source = "group") {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the RUVIII export needs the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        trxAssertRuviiiExportApplied(manager)
        source <- getWorkflowStateReference(manager)
        ruvs <- trxStateRuvs(manager, source)
        run <- runSavedOperation(manager, workflowOperationEntry("trx_ruviii_export")$declaration, source,
            list(logcpm = ruvs$logcpm$entity_id, grid = ruvs$grid$entity_id, ruviii_m_source = m_source), list(ruvs$logcpm, ruvs$grid))
        acceptTrxRuviiiExport(manager, source, run)
        run
    })
}

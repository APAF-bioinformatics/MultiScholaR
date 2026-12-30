# Operation runner for the workflow kit (KIT-004): identity, cache, projected hydrate, unchanged
# kernel, checkpoint through the class declaration, release. A declaration binds storage and
# placement only; the scientific kernels are called unchanged inside its `kernel` function. Nothing
# here reads GUI inputs, the global environment or a Shiny session.

#' The readable start of a saved product's id: the operation name (and product name) cut short, because the id is a folder
#' name twice in the store's working paths and Windows stops at 259 characters. The id's random part keeps it unique, and
#' products saved under full names are read by their stored paths.
#' @noRd
workflowProductIdPrefix <- function(operation, product = NULL) {
    paste(c(substr(operation, 1L, 12L), if (!is.null(product)) substr(product, 1L, 8L), ""), collapse = "-")
}

#' Declare one workflow operation.
#' @param name Operation name used verbatim by the scientific identity (`normalization-ruv`,
#'   `pearson-pairs`, `pearson-selection`, `DA-contrast-output`), so saved products keep hitting.
#' @param input_class Declared class of the source checkpoint (KIT-002 registry).
#' @param fields,columns Components hydrated for the kernel and an optional column projection per table.
#' @param unit Independence unit: `row`, `complete_sample`, `feature_group`, `whole_matrix` or `store`.
#' @param kernel `function(object, parameters, store)` composing the unchanged scientific kernels.
#'   `store$source` is the source reference and `store$manager` the state owner (for kernels that run a
#'   reference entry point, KIT-006); `store$checkpoint(value, label, from)` saves an S4 of
#'   `output_class` as an owned reference (`from` defaults to the operation source);
#'   `store$table(table)` saves a table component; `store$product(value, name, product_type)` saves a
#'   derived product under the operation identity. The kernel's return value is the product saved
#'   under the identity (references in place of any S4 it checkpointed).
#' @param output_class Declared class of S4 values the kernel checkpoints, or NULL for a product-only
#'   operation.
#' @param parameters Names of the population-affecting parameters, in identity order.
#' @param product_type Product type of the value saved under the identity.
#' @param global_statistics Named character vector (statistic = reason) of pre-pass statistics a
#'   partitioned run computes once over the whole input before any batch; NULL when none.
#' @param merge Named character vector (component = rule) for the non-assay components a partitioned
#'   kernel writes: `design`, `concatenate` or `sum`. Required for a partitioned unit, NULL otherwise.
#' @param factors Store factors applied to the product identity.
#' @return Validated declaration.
#' @noRd
newWorkflowOperation <- function(name, input_class, fields, columns = list(), unit, kernel, output_class = NULL,
                                 parameters, product_type, global_statistics = NULL, merge = NULL, factors = list(),
                                 fixed = NULL) {
    validateWorkflowOperation(list(name = name, input_class = input_class, fields = fields, columns = columns,
        unit = unit, kernel = kernel, output_class = output_class, parameters = parameters,
        product_type = product_type, global_statistics = global_statistics, merge = merge, factors = factors,
        fixed = fixed))
}

#' The registered operation behind a kernel section (KIT-025 audit PH-02): the in-process finishing steps name
#' their state's operation from the section the compute recorded, so a registered step run without a managed
#' application is attributed to its declaration rather than recorded as `legacy`.
#' @noRd
workflowSectionOperations <- c(srlQvalueProteotypicPeptideClean = "peptide_qvalue_filter",
    filterMinNumPeptidesPerProtein = "peptide_protein_evidence_filter", rollUpPrecursorToPeptide = "precursor_rollup",
    peptideIntensityFiltering = "peptide_intensity_filter", filterMinNumPeptidesPerSample = "minimum_peptides_per_sample",
    removePeptidesWithOnlyOneReplicate = "peptide_replicate_filter", peptideMissingValueImputation = "peptide_imputation",
    protein_rollup = "protein_iq_rollup", chooseBestProteinAccession = "protein_accession_cleanup",
    removeRowsWithMissingValuesPercent = "protein_intensity_filter", resolveProteinDuplicateRows = "protein_duplicate_removal",
    removeProteinsWithOnlyOneReplicate = "protein_replicate_filter")

#' The sections a route's own declarations record (KIT-047, B-23): on `DIA_LIMPA` the accession cleanup runs at the
#' peptide level and its section names the route's declaration, not the DIA protein cleanup; the log2 matrix and
#' the DPC quantification are the route's alone.
#' @noRd
workflowSectionOperationsByType <- list(DIA_LIMPA = c(log2TransformPeptideMatrix = "peptide_log2_matrix",
    chooseBestProteinAccession = "peptide_accession_cleanup", limpaDpcQuant = "protein_dpc_quant",
    # KIT-041: the route's protein stage (the peptide-count section is the DIA peptide-level filter's on that route).
    limpaProteinNormalisation = "protein_between_sample_normalisation", filterMinNumPeptidesPerProtein = "protein_peptide_count_filter",
    ruvCovariates = "protein_ruv_covariates"),
    # KIT-031: the lipidomics route's sections are the `@args` keys its kernels write (the call-site alias for the
    # intensity filter, the ITSD and RUV kernels' own names); the log2 and between-sample kernels write scalars, so
    # those steps' parameters come from the head's provenance values.
    LIPIDOMICS = c(lipidIntensityFilteringFn = "lipid_intensity_filter", ITSDNormalization = "lipid_itsd_normalisation",
        ruvIII_C_Varying = "lipid_ruv"),
    # KIT-032: the metabolomics route's `@args` sections (the module calls its intensity filter by the method's own name).
    METABOLOMICS = c(metaboliteIntensityFiltering = "metab_intensity_filter", ITSDNormalization = "metab_itsd_normalisation",
        ruvIII_C_Varying = "metab_ruv"))

#' @param workflow_type The owner's workflow type; a route's own map is consulted before the shared one.
#' @noRd
workflowOperationForSection <- function(section, workflow_type = NULL) {
    if (!is.character(section) || length(section) != 1L || is.na(section)) return(NULL)
    typed <- if (is.character(workflow_type) && length(workflow_type) == 1L && !is.na(workflow_type))
        workflowSectionOperationsByType[[workflow_type]] else NULL
    if (!is.null(typed) && section %in% names(typed)) return(unname(typed[section]))
    unname(workflowSectionOperations[section])[!is.na(workflowSectionOperations[section])]
}

#' Every section-to-operation pair, the shared map and the routes' own (operation names are unique, so the
#' reverse map the analysis record reads is unambiguous).
#' @noRd
workflowAllSectionOperations <- function() c(workflowSectionOperations,
    do.call(c, unname(workflowSectionOperationsByType)))

#' Check an operation declaration against the class registry.
#' @return The declaration, unchanged.
#' @noRd
validateWorkflowOperation <- function(declaration) {
    scalar <- function(value) is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)
    named <- function(value, allowed = NULL) is.null(value) || (is.character(value) && !is.null(names(value)) &&
        all(nzchar(names(value))) && (is.null(allowed) || all(value %in% allowed)))
    units <- c("row", "complete_sample", "feature_group", "whole_matrix", "store")
    valid <- is.list(declaration) && scalar(declaration$name) && scalar(declaration$input_class) &&
        scalar(declaration$unit) && declaration$unit %in% units &&
        is.character(declaration$fields) && length(declaration$fields) > 0L &&
        is.list(declaration$columns) && is.function(declaration$kernel) && length(formals(declaration$kernel)) == 3L &&
        is.character(declaration$parameters) && !anyDuplicated(declaration$parameters) &&
        scalar(declaration$product_type) && is.list(declaration$factors) &&
        (is.null(declaration$output_class) || scalar(declaration$output_class)) &&
        # KIT-025: a declaration may fix parameter values the kernel always uses; they are recorded on the head.
        (is.null(declaration$fixed) || (is.list(declaration$fixed) && !is.null(names(declaration$fixed)) &&
            all(nzchar(names(declaration$fixed))) && !anyDuplicated(names(declaration$fixed)))) &&
        named(declaration$global_statistics) && named(declaration$merge, c("design", "concatenate", "sum"))
    if (!isTRUE(valid)) {
        cli::cli_abort("workflow operation declaration is invalid", class = "workflow_operation_invalid")
    }
    partitioned <- declaration$unit %in% c("row", "complete_sample", "feature_group")
    if (partitioned != !is.null(declaration$merge)) {
        cli::cli_abort("operation {.val {declaration$name}} needs merge rules exactly when its unit is partitioned",
            class = "workflow_operation_invalid")
    }
    input <- workflowClassDeclaration(declaration$input_class)
    storage <- unlist(input[c("tables", "lists", "matrices", "nested", "opaque")], use.names = FALSE)
    if (!all(declaration$fields %in% storage) || !all(names(declaration$columns) %in% declaration$fields)) {
        cli::cli_abort("operation {.val {declaration$name}} hydrates fields that {.cls {declaration$input_class}} does not store",
            class = "workflow_operation_invalid")
    }
    if (!is.null(declaration$output_class)) workflowClassDeclaration(declaration$output_class)
    declaration
}

#' Run a declared operation on a saved source: identity, cache, projected hydrate, kernel, checkpoint.
#' @param manager Current DIA state owner.
#' @param declaration Declaration from `newWorkflowOperation`.
#' @param source Saved reference of the input checkpoint.
#' @param parameters Named list holding every declared parameter (identity) and any extra values
#'   the kernel needs; the identity uses the declared names in declared order.
#' @param dependencies Further references the product depends on (rooted with the source).
#' @return `list(status, value, reference)`: `hit` reuses the saved product without computing;
#'   `computed` ran the kernel on one projected object and saved the product.
#' @noRd
runSavedOperation <- function(manager, declaration, source, parameters, dependencies = list()) {
    validateWorkflowOperation(declaration)
    if (!isSavedWorkflowReference(source)) {
        cli::cli_abort("operation {.val {declaration$name}} needs a saved source reference",
            class = "workflow_operation_source")
    }
    missing <- setdiff(declaration$parameters, names(parameters))
    if (!is.list(parameters) || length(missing)) {
        cli::cli_abort("operation {.val {declaration$name}} is missing parameter{?s} {.val {missing}}",
            class = "workflow_operation_parameters")
    }
    # KIT-129 B1: today's declaration of a step that also has a new-design declaration refuses the new design's
    # parameters here, before the identity (which reads the declared names only) can return today's saved product.
    refuse <- workflowLegacyDesignRefusal(declaration)
    if (!is.null(refuse)) refuse(parameters)
    # KIT-025: the state the wrapper commits after this operation carries the declaration's provenance.
    # KIT-129 sixth pass item 5: a supplied list whose identity is its digest is kept beside the declared names.
    recorded <- declaration$parameters
    if (all(RUV_SUPPLIED_LIST_PARAMETERS %in% recorded) && !is.null(parameters[["ruv_control_ids", exact = TRUE]])) {
        recorded <- c(recorded, "ruv_control_ids")
    }
    # KIT-312: the list of a protected quality filter is kept whole beside its hash and count.
    if (all(RUV_SUPPLIED_LIST_PARAMETERS %in% recorded) && !is.null(parameters[["protected_features", exact = TRUE]])) {
        recorded <- c(recorded, "protected_features")
    }
    setWorkflowStepProvenance(manager, declaration$name, parameters$variant %||% "whole", recorded, declaration$fixed,
        values = parameters)
    spec <- readComponentMetadata(manager, source)$data
    if (!identical(spec$class, declaration$input_class)) {
        cli::cli_abort("operation {.val {declaration$name}} expects {.cls {declaration$input_class}}, the source is {.cls {spec$class}}",
            class = "workflow_operation_input")
    }
    identity <- workflowComponentScientificIdentity(manager, source, declaration$name, parameters[declaration$parameters])
    hit <- resolveSavedWorkflowEntity(manager$.context$store, "scientific_product", identity, factors = declaration$factors)
    if (identical(hit$status, "hit")) {
        return(list(status = "hit", value = hit$value$value, reference = hit$reference))
    }
    store <- newWorkflowOperationStore(manager, declaration, source, identity, parameters$worker_cap)
    value <- runProjected(manager, declaration, source, parameters, store)
    reference <- saveWorkflowConsumerEntity(manager$.context$store,
        newSavedWorkflowScientificProduct(value, declaration$product_type),
        basename(tempfile(workflowProductIdPrefix(declaration$name))), identity, "scientific_product", factors = declaration$factors)
    rootWorkflowProduct(manager, reference, c(list(source), dependencies, store$created()))
    list(status = "computed", value = value, reference = reference)
}

#' The refusal today's declaration applies to a new design's parameters (KIT-129 B1). Today's declaration and the
#' new design's declaration of one step share the operation name, and the identity reads the declared parameter names
#' only, so a request that mixes the two would otherwise be a hit on today's saved product. Keyed by operation name and
#' looked up here rather than held on the declaration, so that every declaration's fields stay as they are. A
#' declaration that declares the new design's parameters is the new design's and gets no refusal.
#' @param declaration A declaration from `newWorkflowOperation`.
#' @return The kernel's own refusal, `function(parameters)`, or NULL.
#' @noRd
workflowLegacyDesignRefusal <- function(declaration) {
    guard <- switch(declaration$name,
        # Classic proteomics normalisation (KIT-126): the new design's parameter is `ruv_design`.
        "normalization-ruv" = list(names = c("ruv_design", PROT_NORM_RUV_K_PARAMETERS), refuse = assertProtNormLegacyRuvParameters),
        # DIA with limpa, the RUV covariates (KIT-129 W3): the control rule and the k rule.
        protein_ruv_covariates = list(names = diaRuvCovariatesRuleParameters, refuse = assertDiaRuvSweepParameters),
        # Transcriptomics, the RUV grid (KIT-129 W4): the declared design.
        trx_ruv_grid = list(names = trxRuvDesignParameterNames, refuse = trxRefuseDeclaredRuvParameters),
        # KIT-129 integration item 1: lipidomics and metabolomics RUV, the new design's parameters.
        lipid_ruv = , metab_ruv = list(names = omicsRuvDesignOnlyParameterNames, refuse = assertOmicsLegacyRuvParameters),
        # The DA steps: the method a new-design source is tested by.
        `DA-contrast-output` = , lipid_da_contrast = , metab_da_contrast = list(names = "ruv_da_method", refuse = assertLegacyDaParameters),
        NULL)
    if (is.null(guard) || any(guard$names %in% declaration$parameters)) return(NULL)
    guard$refuse
}

#' The declaration a request runs, and its parameters (KIT-129 integration item 1). Every compute half, in process and on
#' the managed worker, takes its declaration here, so the two paths run the same one. A RUV step's request that names the
#' new design (its selector: `ruv_design`, or `ruv_control_rule` on DIA with limpa) and carries no parameter of today's
#' design that the new design does not declare runs the new design's declaration; every other request runs the
#' registry's (today's) declaration, which refuses the new design's parameters (`workflowLegacyDesignRefusal`). A DA step
#' on a source that declares a new design (`workflowSourceRuvDaMethod`) runs the DA declaration that names the method,
#' with `ruv_da_method` added to its parameters (and so to its identity). With neither, the entry's declaration and the
#' parameters are returned as they came. A classic proteomics or lipid/metab request of the design `supplied_controls`
#' runs that design's declaration, and its parameters gain the list's identity (`ruvSuppliedListIdentity`; KIT-129
#' fifth pass item 3).
#' @param manager The state owner (the session's, or the worker's reopened owner).
#' @param entry The registry entry (`workflowOperationEntry`).
#' @param source Saved reference of the step's source state.
#' @param parameters The request's parameters.
#' @return `list(declaration, parameters)`.
#' @noRd
workflowRequestOperation <- function(manager, entry, source, parameters) {
    given <- function(name) !is.null(parameters[[name, exact = TRUE]])
    selected <- function(selector, declared) {
        if (!given(selector)) return(NULL)
        legacy_only <- setdiff(entry$declaration$parameters, declared$parameters)
        if (any(vapply(legacy_only, given, logical(1)))) return(NULL)
        declared
    }
    binding <- if (entry$omic_type %in% names(omicsDeclarationBindings())) omicsDeclarationBindings()[[entry$omic_type]]
    # KIT-312: a quality filter that carries supplied controls runs its protected variant (the KIT-129 precedent: the
    # variant is selected only for a non-empty list, so no-list identities and every earlier record are untouched).
    if (length(qcProtectedFeatures(parameters)) && !is.null(protectedFilterOperation(entry$name, binding))) {
        return(list(declaration = protectedFilterOperation(entry$name, binding), parameters = qcProtectedIdentity(parameters)))
    }
    supplied <- identical(parameters[["ruv_design", exact = TRUE]], "supplied_controls")
    # KIT-313: a first-pass request carries the share and the floor (the omic's default unless a record made before
    # replays) and runs the first-pass variant of the declaration, the KIT-129 `supplied` precedent: a request without
    # the share runs today's declaration and the earlier rule.
    parameters <- ruvFirstPassRequest(entry$name, parameters)
    first_pass <- given("ruv_first_pass_control_share")
    # KIT-314: a request of the batch designs runs the variant that declares `ruv_batch_column`.
    batch <- parameters[["ruv_design", exact = TRUE]] %in% RUV_BATCH_DESIGNS
    declared <- switch(entry$name,
        # KIT-129 fifth pass item 3: the design supplied_controls has its own declaration (the list's identity).
        `normalization-ruv` = selected("ruv_design", diaNormalizationOperation("declared", supplied = supplied, first_pass = first_pass, batch = batch)),
        protein_ruv_covariates = selected("ruv_control_rule", diaRuvCovariatesOperation("declared", first_pass = first_pass, batch = batch)),
        # KIT-318 (VAL-643): a legacy request that names the counts runs the variant that declares `ruv_estimation_counts`.
        trx_ruv_grid = selected("ruv_design", trxRuvGridOperation(binding, "declared", first_pass = first_pass, batch = batch)) %||%
            if (given("ruv_estimation_counts") && !given("ruv_design")) trxRuvGridOperation(binding, "legacy", estimation = TRUE),
        # KIT-318 (VAL-643, audit S05): a legacy RUVs step whose grid chose raw counts runs the variant that records "raw".
        trx_ruvs = if (given("grid") && identical(trxProductValue(manager, parameters$grid)[["ruv_estimation_counts", exact = TRUE]], "raw"))
            trxRuvsOperation(binding, raw = TRUE),
        lipid_ruv = , metab_ruv = selected("ruv_design", omicsRuvOperation(binding, "declared", supplied = supplied,
            first_pass = first_pass, batch = batch)),
        NULL)
    if (!is.null(declared)) {
        # the identity of a supplied list (its hash and count), from the list the request carries
        if (all(RUV_SUPPLIED_LIST_PARAMETERS %in% declared$parameters)) parameters <- ruvSuppliedListIdentity(parameters)
        return(list(declaration = declared, parameters = parameters))
    }
    if (entry$name %in% c("lipid_da_contrast", "metab_da_contrast")) {
        method <- workflowSourceRuvDaMethod(manager, source)
        if (!is.null(method)) return(list(declaration = omicsDaContrastOperation(binding, "declared"),
            parameters = c(parameters, list(ruv_da_method = method))))
    }
    list(declaration = entry$declaration, parameters = parameters)
}

#' The protected variant of a quality filter's declaration (KIT-312), or NULL for a step that has none.
#' @param name The operation's name. @param binding The omic's declaration binding, or NULL.
#' @noRd
protectedFilterOperation <- function(name, binding) {
    switch(name,
        lipid_intensity_filter = , metab_intensity_filter = omicsIntensityFilterOperation(binding, protected = TRUE),
        trx_expression_filter = trxExpressionFilterOperation(binding, protected = TRUE),
        peptide_intensity_filter = diaPeptideIntensityFilterOperation(protected = TRUE),
        peptide_replicate_filter = diaPeptideReplicateFilterOperation(protected = TRUE),
        protein_intensity_filter = diaProteinIntensityFilterOperation(protected = TRUE),
        protein_replicate_filter = diaProteinReplicateFilterOperation(protected = TRUE),
        # KIT-322: the accession clean-up carries the supplied controls so that its key map is recorded for them.
        protein_accession_cleanup = diaProteinAccessionCleanupOperation(protected = TRUE),
        NULL)
}

#' The DA method a source's RUV declaration names (KIT-129 integration items 1 and 2), read from its record without
#' hydrating it: classic proteomics `args$ruvCovariates$ruv_design` (`ruv_factors_exact_se_trend_robust`, or
#' `ruv_none_trend_robust` for a new-design state without factors, M29, M30), DIA with limpa a declared-rules state
#' (`args$ruvCovariates$ruv_k_rule`: `dpcde_ruv_factors_exact_se`, or `dpcde_ruv_none` without factors), lipidomics and
#' metabolomics `args$ruvFactorsDeclaration` (`limma_ruv_factors_exact_se`). NULL for every other state (today's design,
#' or no RUV step).
#' @param manager,source The owner and the source's saved reference.
#' @return One string, or NULL.
#' @noRd
workflowSourceRuvDaMethod <- function(manager, source) {
    workflowRuvDaMethodOfArgs(readWorkflowStateMetadata(manager, source)$data$slots$args)
}

#' `workflowSourceRuvDaMethod`'s rule on an `args` slot (a state record's or a hydrated object's).
#' @param args The `args` slot.
#' @return One string, or NULL.
#' @noRd
workflowRuvDaMethodOfArgs <- function(args) {
    omics <- args[["ruvFactorsDeclaration", exact = TRUE]]
    if (is.list(omics)) {
        if (!is.null(omics[["ruv_batch_column", exact = TRUE]])) {
            # KIT-320: the declaration's field, written when any assay has no W (absent under the earlier rule)
            if (identical(omics[["ruv_batch_se", exact = TRUE]], "exact_per_comparison")) return("limma_ruv_batch_exact_se")
            return(if (isTRUE(any(unlist(omics$k) > 0L))) "limma_ruv_factors_batch_exact_se" else "limma_ruv_batch")
        }
        return("limma_ruv_factors_exact_se")
    }
    declaration <- args[["ruvCovariates", exact = TRUE]]
    if (!is.list(declaration)) return(NULL)
    factors <- isTRUE(declaration$k > 0) && identical(declaration$ruv_mode, "covariates")
    if (!is.null(declaration[["ruv_design", exact = TRUE]])) {
        if (!is.null(declaration[["ruv_batch_column", exact = TRUE]])) {
            return(if (factors) "ruv_factors_batch_exact_se_trend_robust" else
                if (identical(declaration[["ruv_batch_se", exact = TRUE]], "exact_per_comparison")) "ruv_batch_exact_se_trend_robust" else "ruv_batch_trend_robust")
        }
        return(if (factors) "ruv_factors_exact_se_trend_robust" else "ruv_none_trend_robust")
    }
    if (!is.null(declaration[["ruv_k_rule", exact = TRUE]])) {
        if (!is.null(declaration[["ruv_batch_column", exact = TRUE]])) return(if (factors) "dpcde_ruv_factors_batch_exact_se" else
            if (identical(declaration[["ruv_batch_se", exact = TRUE]], "exact_per_comparison")) "dpcde_ruv_batch_exact_se" else "dpcde_ruv_batch")
        return(if (factors) "dpcde_ruv_factors_exact_se" else "dpcde_ruv_none")
    }
    NULL
}

#' Today's DA declarations take no method parameter (KIT-129 integration item 1): `ruv_da_method` is the new design's,
#' added by `workflowRequestOperation` from the source.
#' @param parameters A request's parameters.
#' @return `parameters`, invisibly; an error of class `workflow_execution_invalid` otherwise.
#' @noRd
assertLegacyDaParameters <- function(parameters) {
    if (!is.null(parameters[["ruv_da_method", exact = TRUE]])) {
        cli::cli_abort(c("today's DA declaration was handed ruv_da_method = {.val {parameters$ruv_da_method}}",
            i = "a source of a new RUV design is tested by the DA declaration that names the method"),
            class = "workflow_execution_invalid", call = NULL)
    }
    invisible(parameters)
}

#' Whole-matrix placement: one projected object, the kernel, nothing else resident.
#' @inheritParams runSavedOperation
#' @param store Operation store handle, or NULL for a kernel that saves nothing.
#' @return The kernel's value.
#' @noRd
runProjected <- function(manager, declaration, source, parameters, store = NULL) {
    if (is.null(store)) store <- newWorkflowOperationStore(manager, declaration, source, NULL)
    # KIT-079: a declaration's partitioned variant reads its own pages; it never hydrates the object.
    if (identical(parameters$variant, "partitioned") && is.function(declaration$partitioned)) return(declaration$partitioned(parameters, store))
    object <- readWorkflowExecutionComponents(manager, source, fields = declaration$fields, columns = declaration$columns)
    declaration$kernel(object, parameters, store)
}

#' Store handle handed to a kernel: checkpoints through the output class declaration and records
#' every reference it creates so the product can be rooted on them.
#' @noRd
newWorkflowOperationStore <- function(manager, declaration, source, identity, parameters_worker_cap = NULL) {
    created <- list()
    remember <- function(reference) {
        created[[length(created) + 1L]] <<- reference
        reference
    }
    list(
        source = source,
        manager = manager,
        # KIT-079: the admitted worker capacity, for a partitioned variant's admission (the request's; NULL in process).
        worker_cap = parameters_worker_cap,
        checkpoint = function(value, label, from = NULL) {
            if (is.null(declaration$output_class) || !methods::is(value, declaration$output_class)) {
                cli::cli_abort("operation {.val {declaration$name}} may only checkpoint {.cls {declaration$output_class}}",
                    class = "workflow_operation_output")
            }
            value <- inheritWorkflowExecutionSource(value, manager, from %||% source)
            remember(saveWorkflowOwnedValue(value, label, manager))
        },
        table = function(table) remember(saveWorkflowOwnedTable(manager$.context, table)),
        # KIT-079: a partitioned step's result, already a component checkpoint.
        checkpoint_record = function(checkpoint, label) remember(saveWorkflowOwnedCheckpoint(checkpoint, label, manager)),
        # KIT-095: a table a partitioned product wrote itself, rooted with the product.
        remember = remember,
        product = function(value, name, product_type) {
            if (is.null(identity)) {
                cli::cli_abort("derived products need the operation identity", class = "workflow_operation_output")
            }
            product_identity <- identity
            product_identity$selectors <- digest::digest(list(identity$selectors, name), algo = "sha256")
            remember(saveWorkflowConsumerEntity(manager$.context$store,
                newSavedWorkflowScientificProduct(value, product_type),
                basename(tempfile(workflowProductIdPrefix(declaration$name, name))), product_identity, "scientific_product"))
        },
        created = function() created)
}

# Operation registry (KIT-007). One process-level registry, keyed by operation name, carries every
# per-operation fact the execution layer used to name by hand: the input role and class, the
# parameter validator, resolver and byte limit, the compute handler, the completion and
# publication roles, the step label, the allowed qualification variants and the diagnostic-only
# flag. Entries hold handler *names*, never closures: handlers never travel in requests, and the
# execution layer resolves a name in its own environment at the call site. The registry is filled
# at namespace load (`.onLoad`) and on first use, so the controller and every fresh worker
# `Rscript` resolve the same entries from `request$operation`.

.workflowOperationRegistry <- new.env(parent = emptyenv())

#' Validate one registry entry.
#' @noRd
validateWorkflowOperationEntry <- function(entry) {
    scalar <- function(value) is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)
    flag <- function(value) is.logical(value) && length(value) == 1L && !is.na(value)
    valid <- is.list(entry) && scalar(entry$name) && scalar(entry$input) && entry$input %in% c("checkpoint", "peptide") &&
        scalar(entry$input_class) && scalar(entry$compute) && entry$compute %in% c("fixture", "peptide", "protein", "omics", "in_process") &&
        # KIT-024: an in-process declaration names no worker handler; every other role must.
        (if (identical(entry$compute, "in_process")) is.null(entry$handler) && !is.null(entry$declaration) else scalar(entry$handler)) &&
        scalar(entry$validate) && (is.null(entry$resolve) || scalar(entry$resolve)) &&
        is.numeric(entry$parameter_limit) && length(entry$parameter_limit) == 1L && entry$parameter_limit > 0 &&
        is.character(entry$parameters) && !anyDuplicated(entry$parameters) &&
        scalar(entry$completion) && entry$completion %in% c("fixture", "peptide", "protein", "da", "omics", "in_process") &&
        scalar(entry$publication) && entry$publication %in% c("fixture", "peptide", "protein", "da", "omics", "in_process") &&
        (is.null(entry$step_label) || scalar(entry$step_label)) && scalar(entry$omic_type) &&
        is.character(entry$variants) &&
        (is.null(entry$default_variant) || (scalar(entry$default_variant) && entry$default_variant %in% entry$variants)) &&
        flag(entry$diagnostic_only) && flag(entry$inclusion_absence) &&
        # KIT-111 F111-03: a step whose source is a named checkpoint, not the head, says so.
        (is.null(entry$named_input) || flag(entry$named_input)) &&
        (is.null(entry$declaration) || is.list(entry$declaration)) &&
        # KIT-053: a worker step whose kernel needs longer than the policy's worker deadline names its own,
        # within the journey ceiling (60 s to 4 h); every other step keeps the policy's.
        (is.null(entry$worker_deadline) || (is.numeric(entry$worker_deadline) && length(entry$worker_deadline) == 1L &&
            is.finite(entry$worker_deadline) && entry$worker_deadline >= 60 && entry$worker_deadline <= 14400))
    if (!isTRUE(valid)) cli::cli_abort("workflow operation registry entry is invalid", class = "workflow_operation_invalid")
    if (!is.null(entry$declaration)) {
        validateWorkflowOperation(entry$declaration)
        if (!identical(entry$declaration$name, entry$name) || !identical(entry$declaration$input_class, entry$input_class))
            cli::cli_abort("registry entry {.val {entry$name}} does not match its declaration", class = "workflow_operation_invalid")
    }
    entry
}

#' Where each declared parameter's shipped default lives (KIT-027): `list(section, key)` in `config.ini` (the
#' parameter and key names differ, so provenance is never inferred by name), `"fixed"` for a kernel constant,
#' `"input"` for a value taken from the data or an earlier step (a list, a table, a hash) and `"no_shipped_default"` for
#' a setting `config.ini` does not ship (the module's own default applies). Attached to each registry entry as
#' `defaults`; a registry test asserts every declared parameter is mapped.
#' @noRd
workflowOperationDefaults <- local({
    key <- function(section, key) list(section = section, key = key)
    list(
        wfx_fixture = list(mode = "input", seconds = "input", bytes = "input"),
        precursor_rollup = list(),
        minimum_peptides_per_sample = list(
            peptides_per_sample_cutoff = key("filterMinNumPeptidesPerSample", "peptides_per_sample_cutoff"),
            inclusion_list = key("filterMinNumPeptidesPerSample", "inclusion_list")),
        peptide_imputation = list(
            proportion_missing_values = key("peptideMissingValueImputation", "proportion_missing_values"),
            exclusion_column = key("peptideMissingValueImputation", "exclusion_column"),
            skip = key("peptideMissingValueImputation", "skip")),
        peptide_qvalue_filter = list(
            qvalue_threshold = key("srlQvalueProteotypicPeptideClean", "qvalue_threshold"),
            global_qvalue_threshold = key("srlQvalueProteotypicPeptideClean", "global_qvalue_threshold"),
            global_pg_qvalue_threshold = key("srlQvalueProteotypicPeptideClean", "global_pg_qvalue_threshold"),
            proteotypic_only = key("srlQvalueProteotypicPeptideClean", "choose_only_proteotypic_peptide"),
            confidence_provenance_mode = key("srlQvalueProteotypicPeptideClean", "confidence_provenance_mode")),
        peptide_protein_evidence_filter = list(
            num_peptides_per_protein_thresh = key("filterMinNumPeptidesPerProtein", "peptides_per_protein_cutoff"),
            num_peptidoforms_per_protein_thresh = key("filterMinNumPeptidesPerProtein", "peptidoforms_per_protein_cutoff")),
        peptide_intensity_filter = list(
            strict_mode = key("peptideIntensityFiltering", "strict_mode"),
            min_reps_per_group = key("peptideIntensityFiltering", "min_reps_per_group"),
            min_groups = key("peptideIntensityFiltering", "min_groups"),
            peptides_intensity_cutoff_percentile = key("peptideIntensityFiltering", "peptides_intensity_cutoff_percentile"),
            grouping_variable = key("peptideIntensityFiltering", "grouping_variable")),
        peptide_replicate_filter = list(
            replicate_group_column = key("removePeptidesWithOnlyOneReplicate", "replicate_group_column")),
        protein_iq_rollup = list(),
        protein_accession_cleanup = list(delimiter = key("chooseBestProteinAccession", "delim"),
            aggregation_method = "no_shipped_default", fasta_sha256 = "input"),
        # KIT-047: the DIA_LIMPA peptide stage.
        peptide_log2_matrix = list(),
        peptide_accession_cleanup = list(delimiter = key("chooseBestProteinAccession", "delim"),
            aggregation_method = "no_shipped_default",
            seqinr_accession_column = key("chooseBestProteinAccession", "seqinr_accession_column"), fasta_sha256 = "input"),
        protein_dpc_quant = list(engine = key("limpaDpcQuant", "engine"), dpc_slope = key("limpaDpcQuant", "dpc_slope"),
            chunk = key("limpaDpcQuant", "chunk")),
        # KIT-041: the DIA_LIMPA protein stage.
        protein_between_sample_normalisation = list(norm_method = key("limpaProteinNormalisation", "method")),
        protein_peptide_count_filter = list(
            num_peptides_per_protein_thresh = key("filterMinNumPeptidesPerProtein", "peptides_per_protein_cutoff"),
            num_peptidoforms_per_protein_thresh = key("filterMinNumPeptidesPerProtein", "peptidoforms_per_protein_cutoff")),
        protein_ruv_covariates = list(percentage_min = key("ruvCovariates", "percentage_min"), percentage_max = key("ruvCovariates", "percentage_max"),
            num_components_to_impute = key("ruvCovariates", "num_components_to_impute"), ruv_grouping_variable = key("ruvCovariates", "ruv_grouping_variable"),
            ruv_qval_cutoff = key("ruvCovariates", "ruv_qval_cutoff"), ruv_fdr_method = key("ruvCovariates", "ruv_fdr_method"),
            separation_metric = key("ruvCovariates", "separation_metric"), k_penalty_weight = key("ruvCovariates", "k_penalty_weight"),
            adaptive_k_penalty = key("ruvCovariates", "adaptive_k_penalty"),
            # KIT-056: the tab's choice (covariates or correction), no config.ini key, as normalization-ruv's ruv_mode.
            ruv_mode = "no_shipped_default"),
        protein_intensity_filter = list(strict_mode = "no_shipped_default", min_reps_per_group = "no_shipped_default",
            min_groups = "no_shipped_default",
            proteins_intensity_cutoff_percentile = key("removeRowsWithMissingValuesPercent", "proteins_intensity_cutoff_percentile")),
        protein_duplicate_removal = list(aggregation_method = "no_shipped_default"),
        protein_replicate_filter = list(grouping_variable = key("removeProteinsWithOnlyOneReplicate", "grouping_variable"),
            parallel_cores = "no_shipped_default"),
        `normalization-ruv` = list(norm_method = key("normaliseBetweenSamples", "method"), ruv_mode = "no_shipped_default",
            auto_percentage_min = "no_shipped_default", auto_percentage_max = "no_shipped_default", separation_metric = "no_shipped_default",
            k_penalty_weight = "no_shipped_default", adaptive_k_penalty = "no_shipped_default", ruv_percentage = "no_shipped_default",
            ruv_k = key("ruvIII_C_Varying", "ruv_number_k"), grouping = key("ruvIII_C_Varying", "ruv_grouping_variable")),
        `pearson-pairs` = list(group = "no_shipped_default", tech_rep_remove_regex = key("pearsonCorForSamplePairs", "tech_rep_remove_regex")),
        `pearson-selection` = list(pairs = "input", threshold = "no_shipped_default"),
        `pearson-skip` = list(), # KIT-248: no parameters (the fixed constant skipped = TRUE)
        `DA-contrast-output` = list(formula = key("deAnalysisParameters", "formula_string"),
            qvalue = key("deAnalysisParameters", "de_q_val_thresh"), lfc = key("deAnalysisParameters", "treat_lfc_cutoff"),
            weights = "no_shipped_default", contrast = "input", annotations = "input",
            significance_method = key("deAnalysisParameters", "da_significance_method")), # KIT-325
        da_publication = list(annotations = "input"),
        enrichment = list(taxon_id = "input", up_cutoff = "no_shipped_default", down_cutoff = "no_shipped_default", q_cutoff = "no_shipped_default",
            exclude_iea = "no_shipped_default", correction_method = "no_shipped_default", protein_id_column = "input",
            contrast_names = "input", results = "input",
            organism_filter_enabled = "no_shipped_default", organism_filter_taxon = "input", # GUI audit R3, P-28
            species_taxon_id = "input", # S-13
            go_propagation = "no_shipped_default", # KIT-173
            significance_rule = "no_shipped_default"), # KIT-203
        # KIT-031: the lipidomics declarations. `config.ini` ships no lipid filter section (the module's defaults
        # apply); the between-sample method, the RUV grouping/k and the DA settings share the proteomics keys.
        lipid_intensity_filter = list(lipids_intensity_cutoff_percentile = "no_shipped_default",
            lipids_proportion_of_samples_below_cutoff = "no_shipped_default",
            # KIT-217: the per-group count's settings (the module's and the method's defaults 2 and 1 apply).
            lipids_min_values_per_group = "no_shipped_default", lipids_min_groups = "no_shipped_default"),
        lipid_duplicate_resolution = list(), lipid_sample_removal = list(samples = "input"),
        lipid_qc_finalize = list(), lipid_norm_complete = list(), lipid_reset = list(),
        lipid_itsd_normalisation = list(itsd_aggregation = "no_shipped_default", itsd_feature_ids = "input"),
        lipid_log2 = list(offset = "no_shipped_default"),
        lipid_between_sample_normalisation = list(normalisation_method = key("normaliseBetweenSamples", "method")),
        lipid_ruv = list(ruv_mode = "no_shipped_default", ruv_grouping_variable = key("ruvIII_C_Varying", "ruv_grouping_variable"),
            percentage_min = "no_shipped_default", percentage_max = "no_shipped_default", separation_metric = "no_shipped_default",
            k_penalty_weight = "no_shipped_default", adaptive_k_penalty = "no_shipped_default",
            manual_k = key("ruvIII_C_Varying", "ruv_number_k"), manual_percentage = "no_shipped_default"),
        lipid_pearson_pairs = list(correlation_group = "no_shipped_default"),
        lipid_pearson_selection = list(pairs = "input", min_pearson_correlation_threshold = "no_shipped_default"),
        lipid_da_output = list(formula = key("deAnalysisParameters", "formula_string"),
            qvalue = key("deAnalysisParameters", "de_q_val_thresh"), lfc = key("deAnalysisParameters", "treat_lfc_cutoff"),
            contrasts = "input", significance_method = key("deAnalysisParameters", "da_significance_method")),
        lipid_da_contrast = list(formula = key("deAnalysisParameters", "formula_string"),
            qvalue = key("deAnalysisParameters", "de_q_val_thresh"), lfc = key("deAnalysisParameters", "treat_lfc_cutoff"),
            contrast = "input", friendly_name = "input", significance_method = key("deAnalysisParameters", "da_significance_method")),
        # KIT-032: the metabolomics declarations; `config.ini` ships the intensity filter's section.
        metab_intensity_filter = list(
            metabolites_intensity_cutoff_percentile = key("metaboliteIntensityFiltering", "metabolites_intensity_cutoff_percentile"),
            metabolites_proportion_of_samples_below_cutoff = key("metaboliteIntensityFiltering", "metabolites_proportion_of_samples_below_cutoff"),
            # KIT-217: the per-group count's settings, shipped in the same section (2 and 1).
            metabolites_min_values_per_group = key("metaboliteIntensityFiltering", "metabolites_min_values_per_group"),
            metabolites_min_groups = key("metaboliteIntensityFiltering", "metabolites_min_groups")),
        metab_duplicate_resolution = list(), metab_sample_removal = list(samples = "input"),
        metab_qc_finalize = list(), metab_norm_complete = list(), metab_reset = list(),
        metab_itsd_normalisation = list(itsd_aggregation = "no_shipped_default", itsd_feature_ids = "input"),
        metab_log2 = list(offset = "no_shipped_default"),
        metab_between_sample_normalisation = list(normalisation_method = key("normaliseBetweenSamples", "method")),
        metab_ruv = list(ruv_mode = "no_shipped_default", ruv_grouping_variable = key("ruvIII_C_Varying", "ruv_grouping_variable"),
            percentage_min = "no_shipped_default", percentage_max = "no_shipped_default", separation_metric = "no_shipped_default",
            k_penalty_weight = "no_shipped_default", adaptive_k_penalty = "no_shipped_default",
            manual_k = key("ruvIII_C_Varying", "ruv_number_k"), manual_percentage = "no_shipped_default"),
        metab_pearson_pairs = list(correlation_group = "no_shipped_default"),
        metab_pearson_selection = list(pairs = "input", min_pearson_correlation_threshold = "no_shipped_default"),
        metab_da_output = list(formula = key("deAnalysisParameters", "formula_string"),
            qvalue = key("deAnalysisParameters", "de_q_val_thresh"), lfc = key("deAnalysisParameters", "treat_lfc_cutoff"),
            contrasts = "input", significance_method = key("deAnalysisParameters", "da_significance_method")),
        metab_da_contrast = list(formula = key("deAnalysisParameters", "formula_string"),
            qvalue = key("deAnalysisParameters", "de_q_val_thresh"), lfc = key("deAnalysisParameters", "treat_lfc_cutoff"),
            contrast = "input", friendly_name = "input", significance_method = key("deAnalysisParameters", "da_significance_method")),
        # KIT-095: the transcriptomics declarations. `config.ini` is not edited and its legacy transcriptomics sections are
        # not reused: the notebook's values are the module's defaults (`no_shipped_default`); the products a step depends
        # on and the realised DA formula are taken from earlier steps (`input`).
        trx_expression_filter = list(), trx_duplicate_resolution = list(), trx_sample_removal = list(samples = "input"),
        trx_qc_finalize = list(), trx_reset = list(), trx_tmm_logcpm = list(),
        trx_ruv_grid = list(logcpm = "input", ruv_mode = "no_shipped_default", percentage_min = "no_shipped_default",
            percentage_max = "no_shipped_default", percentage_step = "no_shipped_default", k_penalty_weight = "no_shipped_default",
            manual_k = "no_shipped_default", manual_percentage = "no_shipped_default"),
        trx_ruvs = list(logcpm = "input", grid = "input"),
        trx_da_contrast = list(formula = "input", qvalue = "no_shipped_default", lfc = "no_shipped_default", contrast = "input",
            friendly_name = "input", da_test = "no_shipped_default"), # KIT-407 (VAL-925)
        trx_ruviii_export = list(logcpm = "input", grid = "input", ruviii_m_source = "no_shipped_default"),
        # KIT-062: the integration model. The inputs come from the import; every method parameter's default is the
        # model's own (`integrationMofaParameterSpec`, with the decision behind each), not config.ini's.
        integration_mofa_model = list(input_manifests = "input", views = "input",
            # KIT-153 (INT-23): the decided default of `integrationMofaParameterSpec`, not config.ini's.
            input_matrix = "no_shipped_default", technical_replicates = "no_shipped_default",
            internal_standards = "no_shipped_default", missing_samples = "no_shipped_default", feature_selection = "no_shipped_default",
            features_per_view = "no_shipped_default", min_observed_fraction = "no_shipped_default",
            scaling = "no_shipped_default", scale_views = "no_shipped_default",
            center_groups = "no_shipped_default", num_factors = "no_shipped_default", convergence_mode = "no_shipped_default",
            maxiter = "no_shipped_default", seed = "no_shipped_default", training_seeds = "no_shipped_default",
            precision = "no_shipped_default",
            # KIT-349 (VAL-853, VAL-855).
            min_expression = "no_shipped_default", remove_before_training = "no_shipped_default", support_check = "no_shipped_default"))
})

#' A reader's label for every declared parameter (KIT-039, IM-07): one line per parameter, keyed by operation.
#' The registry test asserts both directions: every declared parameter has a label and no label names an
#' undeclared parameter.
#' @noRd
workflowParameterLabels <- local({
    list(
        wfx_fixture = list(mode = "Fixture mode", seconds = "Fixture duration (s)", bytes = "Fixture allocation (bytes)"),
        precursor_rollup = list(),
        minimum_peptides_per_sample = list(peptides_per_sample_cutoff = "Minimum peptides per sample",
            inclusion_list = "Samples kept regardless of the cutoff"),
        peptide_imputation = list(proportion_missing_values = "Maximum proportion of missing values imputed within a replicate group",
            exclusion_column = "Column excluded from imputation", skip = "Skip imputation from technical replicates"),
        peptide_qvalue_filter = list(qvalue_threshold = "Run-level q-value threshold",
            global_qvalue_threshold = "Global precursor q-value threshold", global_pg_qvalue_threshold = "Global protein-group q-value threshold",
            proteotypic_only = "Keep proteotypic peptides only", confidence_provenance_mode = "Source of the confidence columns"),
        peptide_protein_evidence_filter = list(num_peptides_per_protein_thresh = "Minimum unique peptides per protein",
            num_peptidoforms_per_protein_thresh = "Minimum peptidoforms per protein"),
        peptide_intensity_filter = list(strict_mode = "Strict mode (all groups must pass)",
            min_reps_per_group = "Minimum replicates per group above the cutoff", min_groups = "Minimum groups passing",
            peptides_intensity_cutoff_percentile = "Intensity cutoff percentile", grouping_variable = "Grouping variable"),
        peptide_replicate_filter = list(replicate_group_column = "Replicate group column"),
        protein_iq_rollup = list(),
        protein_accession_cleanup = list(delimiter = "Protein group delimiter", aggregation_method = "Aggregation of duplicate accessions",
            fasta_sha256 = "FASTA database (sha256)"),
        peptide_log2_matrix = list(),
        peptide_accession_cleanup = list(delimiter = "Protein group delimiter", aggregation_method = "Aggregation of duplicate peptides",
            seqinr_accession_column = "FASTA accession column matched", fasta_sha256 = "FASTA database (sha256)"),
        protein_dpc_quant = list(engine = "DPC engine (limpa or fastlimpadpc)", dpc_slope = "DPC slope assumed when the fit fails",
            chunk = "Proteins per quantification chunk"),
        protein_between_sample_normalisation = list(norm_method = "Between-sample normalisation of the quantified matrix"),
        protein_peptide_count_filter = list(num_peptides_per_protein_thresh = "Minimum unique peptides per protein",
            num_peptidoforms_per_protein_thresh = "Minimum peptidoforms per protein"),
        protein_ruv_covariates = list(percentage_min = "Negative-control percentage sweep, minimum", percentage_max = "Negative-control percentage sweep, maximum",
            num_components_to_impute = "NIPALS components for the canonical-correlation input", ruv_grouping_variable = "RUV grouping variable",
            ruv_qval_cutoff = "Negative-control q-value cutoff", ruv_fdr_method = "Negative-control FDR method",
            separation_metric = "Separation metric for choosing k", k_penalty_weight = "Penalty weight on k", adaptive_k_penalty = "Adaptive maximum k",
            ruv_mode = "RUV-III mode (covariates or correction)"),
        protein_intensity_filter = list(strict_mode = "Strict mode (all groups must pass)",
            min_reps_per_group = "Minimum replicates per group above the cutoff", min_groups = "Minimum groups passing",
            proteins_intensity_cutoff_percentile = "Low-intensity marking percentile"),
        protein_duplicate_removal = list(aggregation_method = "Aggregation of duplicate proteins"),
        protein_replicate_filter = list(grouping_variable = "Grouping variable", parallel_cores = "Parallel cores"),
        `normalization-ruv` = list(norm_method = "Between-sample normalisation method", ruv_mode = "RUV-III mode",
            auto_percentage_min = "Negative-control percentage sweep, minimum", auto_percentage_max = "Negative-control percentage sweep, maximum",
            separation_metric = "Separation metric for choosing k", k_penalty_weight = "Penalty weight on k",
            adaptive_k_penalty = "Adaptive maximum k", ruv_percentage = "Negative-control percentage (manual mode)",
            ruv_k = "Number of unwanted factors k (requested)", grouping = "RUV grouping variable"),
        `pearson-pairs` = list(group = "Correlation grouping variable", tech_rep_remove_regex = "Pattern of samples excluded from correlation"),
        `pearson-selection` = list(pairs = "Sample-pair correlations (input)", threshold = "Minimum Pearson correlation to keep a sample"),
        # KIT-325 (VAL-714): the threshold and significance_method labels are DRAFT WORDING FOR THE OWNER.
        `DA-contrast-output` = list(formula = "Model formula", qvalue = "Differential abundance significance threshold",
            lfc = "Log fold-change cutoff (treat)", weights = "Observation weights", contrast = "Contrast (input)", annotations = "Annotations (input)",
            significance_method = "What decides significance (Benjamini-Hochberg adjusted p-value or Storey q-value)"),
        da_publication = list(annotations = "Annotations (input)"),
        enrichment = list(taxon_id = "Taxon id", up_cutoff = "Up-regulation cutoff", down_cutoff = "Down-regulation cutoff",
            q_cutoff = "Enrichment cutoff (differential-abundance q-value of the listed proteins; significance value of a term)",
            exclude_iea = "Exclude electronic GO annotations",
            correction_method = "Multiple-testing correction", protein_id_column = "Protein id column (input)",
            contrast_names = "Contrasts (input)", results = "Differential results (input)",
            organism_filter_enabled = "Organism filter enabled", organism_filter_taxon = "Organism filter target taxon",
            species_taxon_id = "Species taxonomy ID used for the number entered", # DRAFT
            go_propagation = "Gene Ontology sets include parent terms (relations followed)", # KIT-173
            significance_rule = "Significance rule for Gene Ontology terms (clusterProfiler route)"), # KIT-203
        # KIT-031: the lipidomics declarations.
        lipid_intensity_filter = list(lipids_intensity_cutoff_percentile = "Intensity cutoff percentile (per assay)",
            lipids_proportion_of_samples_below_cutoff = "Maximum proportion of samples below the cutoff",
            lipids_min_values_per_group = "Values required per group (missing values)",
            lipids_min_groups = "Groups required (missing values)"),
        lipid_duplicate_resolution = list(), lipid_sample_removal = list(samples = "Samples removed (your choice)"),
        lipid_qc_finalize = list(), lipid_norm_complete = list(), lipid_reset = list(),
        lipid_itsd_normalisation = list(itsd_aggregation = "Internal-standard aggregation (sum, mean or median)",
            itsd_feature_ids = "Internal-standard features selected per assay (input)"),
        lipid_log2 = list(offset = "Log2 offset (0 = plain log2)"),
        lipid_between_sample_normalisation = list(normalisation_method = "Between-sample normalisation method"),
        lipid_ruv = list(ruv_mode = "RUV-III mode (automatic or manual)", ruv_grouping_variable = "RUV grouping variable",
            percentage_min = "Negative-control percentage sweep, minimum", percentage_max = "Negative-control percentage sweep, maximum",
            separation_metric = "Separation metric for choosing k", k_penalty_weight = "Penalty weight on k",
            adaptive_k_penalty = "Adaptive maximum k", manual_k = "Number of unwanted factors k (manual mode)",
            manual_percentage = "Negative-control percentage (manual mode)"),
        lipid_pearson_pairs = list(correlation_group = "Correlation grouping variable"),
        lipid_pearson_selection = list(pairs = "Sample-pair correlations (input)",
            min_pearson_correlation_threshold = "Minimum Pearson correlation to keep a sample"),
        # KIT-325 (VAL-714): the threshold and significance_method labels are DRAFT WORDING FOR THE OWNER.
        lipid_da_output = list(formula = "Model formula", qvalue = "Differential abundance significance threshold",
            lfc = "Log fold-change cutoff (treat)", contrasts = "Contrasts (input)",
            significance_method = "What decides significance (Benjamini-Hochberg adjusted p-value or Storey q-value)"),
        # KIT-325 (VAL-714): the threshold and significance_method labels are DRAFT WORDING FOR THE OWNER.
        lipid_da_contrast = list(formula = "Model formula", qvalue = "Differential abundance significance threshold",
            lfc = "Log fold-change cutoff (treat)", contrast = "Contrast (input)", friendly_name = "Contrast name (input)",
            significance_method = "What decides significance (Benjamini-Hochberg adjusted p-value or Storey q-value)"),
        # KIT-032: the metabolomics declarations.
        metab_intensity_filter = list(metabolites_intensity_cutoff_percentile = "Intensity cutoff percentile (per assay)",
            metabolites_proportion_of_samples_below_cutoff = "Maximum proportion of samples below the cutoff",
            metabolites_min_values_per_group = "Values required per group (missing values)",
            metabolites_min_groups = "Groups required (missing values)"),
        metab_duplicate_resolution = list(), metab_sample_removal = list(samples = "Samples removed (your choice)"),
        metab_qc_finalize = list(), metab_norm_complete = list(), metab_reset = list(),
        metab_itsd_normalisation = list(itsd_aggregation = "Internal-standard aggregation (sum, mean or median)",
            itsd_feature_ids = "Internal-standard features selected per assay (input)"),
        metab_log2 = list(offset = "Log2 offset (0 = plain log2)"),
        metab_between_sample_normalisation = list(normalisation_method = "Between-sample normalisation method"),
        metab_ruv = list(ruv_mode = "RUV-III mode (automatic or manual)", ruv_grouping_variable = "RUV grouping variable",
            percentage_min = "Negative-control percentage sweep, minimum", percentage_max = "Negative-control percentage sweep, maximum",
            separation_metric = "Separation metric for choosing k", k_penalty_weight = "Penalty weight on k",
            adaptive_k_penalty = "Adaptive maximum k", manual_k = "Number of unwanted factors k (manual mode)",
            manual_percentage = "Negative-control percentage (manual mode)"),
        metab_pearson_pairs = list(correlation_group = "Correlation grouping variable"),
        metab_pearson_selection = list(pairs = "Sample-pair correlations (input)",
            min_pearson_correlation_threshold = "Minimum Pearson correlation to keep a sample"),
        # KIT-325 (VAL-714): the threshold and significance_method labels are DRAFT WORDING FOR THE OWNER.
        metab_da_output = list(formula = "Model formula", qvalue = "Differential abundance significance threshold",
            lfc = "Log fold-change cutoff (treat)", contrasts = "Contrasts (input)",
            significance_method = "What decides significance (Benjamini-Hochberg adjusted p-value or Storey q-value)"),
        # KIT-325 (VAL-714): the threshold and significance_method labels are DRAFT WORDING FOR THE OWNER.
        metab_da_contrast = list(formula = "Model formula", qvalue = "Differential abundance significance threshold",
            lfc = "Log fold-change cutoff (treat)", contrast = "Contrast (input)", friendly_name = "Contrast name (input)",
            significance_method = "What decides significance (Benjamini-Hochberg adjusted p-value or Storey q-value)"),
        # KIT-095: the transcriptomics declarations.
        trx_expression_filter = list(), trx_duplicate_resolution = list(),
        trx_sample_removal = list(samples = "Samples removed (your choice)"),
        trx_qc_finalize = list(), trx_reset = list(), trx_tmm_logcpm = list(),
        trx_ruv_grid = list(logcpm = "TMM logCPM (input)", ruv_mode = "RUV mode (automatic or manual)",
            percentage_min = "Negative-control percentage grid, minimum", percentage_max = "Negative-control percentage grid, maximum",
            percentage_step = "Negative-control percentage grid, step", k_penalty_weight = "Penalty weight on k",
            manual_k = "Number of unwanted factors k (manual mode)", manual_percentage = "Negative-control percentage (manual mode)"),
        trx_ruvs = list(logcpm = "TMM logCPM (input)", grid = "RUV grid result (input)"),
        trx_da_contrast = list(formula = "Model formula (realised from the RUVs design)", qvalue = "FDR (BH) threshold",
            lfc = "Log fold-change display threshold (no treat)", contrast = "Contrast (input)", friendly_name = "Contrast name (input)",
            # KIT-407 (VAL-925): DRAFT WORDING FOR THE OWNER.
            da_test = "Test (edgeR quasi-likelihood F-test, limma-voom or Wilcoxon rank-sum test)"),
        trx_ruviii_export = list(logcpm = "TMM logCPM (input)", grid = "RUV grid result (input)",
            ruviii_m_source = "RUVIII replicate matrix M (group or technical_replicate)"),
        # KIT-062: the integration model (MOFA2).
        integration_mofa_model = list(input_manifests = "Integration inputs, the sha256 of each omic's manifest (input)",
            views = "Views in the model (input)",
            # KIT-153.
            input_matrix = "Matrix each view enters with (uncorrected: normalised before RUV; ruv_corrected: after RUV)",
            technical_replicates = "Technical replicates (averaged per biological sample)",
            internal_standards = "Internal standards (drop or keep)", missing_samples = "Samples missing in a view (keep as missing, or drop incomplete samples)",
            feature_selection = "Feature selection per view (variance above the mean-variance trend, raw variance, or none)",
            features_per_view = "Features kept per view (a smaller view keeps all)",
            min_observed_fraction = "Smallest share of the biological samples a selected feature is observed in",
            scaling = "Per-feature scaling (none, or Z-score within its view)", scale_views = "Divide each view by its overall standard deviation (MOFA2 scale_views)",
            center_groups = "Centre the features (MOFA2 center_groups)", num_factors = "Number of factors",
            convergence_mode = "Convergence mode (fast, medium or slow)", maxiter = "Maximum iterations", seed = "Training seed",
            training_seeds = "Models trained, one per seed (the training seed and the next whole numbers)",
            min_expression = "Minimum expression of a transcriptomics gene before the feature selection",
            remove_before_training = "Group means, or group means and declared batch, removed from every feature before training",
            support_check = "Check which factors the data support by training the model again with part left out",
            precision = paste("Numeric precision: double (identical on the same computer and software, close but not",
                "guaranteed identical across processors); single uses less memory for very large studies, and its results",
                "differ more between computers")))
})

#' Register one operation.
#' @param entry Entry list (see `validateWorkflowOperationEntry`); an existing name is replaced only
#'   when `replace = TRUE`.
#' @return The entry, invisibly.
#' @noRd
registerWorkflowOperation <- function(entry, replace = FALSE) {
    entry <- validateWorkflowOperationEntry(entry)
    if (is.null(entry$defaults)) entry$defaults <- workflowOperationDefaults[[entry$name]]
    if (length(setdiff(names(entry$defaults), entry$parameters)))
        cli::cli_abort("registry entry {.val {entry$name}} maps an undeclared parameter", class = "workflow_operation_invalid")
    if (!replace && exists(entry$name, envir = .workflowOperationRegistry, inherits = FALSE))
        cli::cli_abort("operation {.val {entry$name}} is already registered", class = "workflow_operation_invalid")
    assign(entry$name, entry, envir = .workflowOperationRegistry)
    invisible(entry)
}

#' Names of the registered operations (built-ins registered on first use).
#' @noRd
workflowOperationNames <- function() {
    if (!length(ls(.workflowOperationRegistry))) registerBuiltinWorkflowOperations()
    sort(ls(.workflowOperationRegistry))
}

#' Look up one registered operation; an unregistered or malformed name refuses with the
#' execution layer's class.
#' @noRd
workflowOperationEntry <- function(operation) {
    if (!is.character(operation) || length(operation) != 1L || is.na(operation))
        cli::cli_abort("operation adapter is not qualified", class = "workflow_execution_unsupported")
    if (!length(ls(.workflowOperationRegistry))) registerBuiltinWorkflowOperations()
    entry <- get0(operation, envir = .workflowOperationRegistry, inherits = FALSE)
    if (is.null(entry)) cli::cli_abort("operation adapter is not qualified", class = "workflow_execution_unsupported")
    entry
}

#' Register the built-in operations: the diagnostic fixture, the two DIA declarations of KIT-006, the
#' imputation declaration of KIT-009, the protein replicate filter of KIT-010, the four remaining peptide
#' QC declarations of KIT-014 and the four protein QC declarations of KIT-015.
#' `default_variant` (KIT-008) is the variant an unqualified launch runs, in the worker and in process.
#' Called from `.onLoad` and from the first lookup in a process that bypassed it.
#' @noRd
registerBuiltinWorkflowOperations <- function() {
    rm(list = ls(.workflowOperationRegistry), envir = .workflowOperationRegistry)
    registerWorkflowOperation(list(name = "wfx_fixture", input = "checkpoint", input_class = "PeptideQuantitativeData",
        compute = "fixture", handler = "computeWorkflowFixture", validate = "validateWorkflowFixtureParameters", resolve = NULL,
        parameter_limit = 65536, parameters = c("mode", "seconds", "bytes"), completion = "fixture", publication = "fixture",
        step_label = NULL, omic_type = "proteomics", variants = character(), default_variant = NULL,
        diagnostic_only = TRUE, inclusion_absence = FALSE, declaration = NULL))
    registerWorkflowOperation(list(name = "precursor_rollup", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPrecursorRollupAction", validate = "validateWorkflowPrecursorRollupParameters",
        resolve = NULL, parameter_limit = 65536, parameters = character(), completion = "peptide", publication = "peptide",
        step_label = "4_precursor_rollup", omic_type = "proteomics", variants = "p14", default_variant = "p14",
        diagnostic_only = FALSE, inclusion_absence = FALSE, declaration = diaPrecursorRollupOperation()))
    # The frozen 4,000-sample filter includes duplicate/whitespace-bearing inclusion arguments: its
    # parameter bytes keep the larger finite cap.
    registerWorkflowOperation(list(name = "minimum_peptides_per_sample", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowSampleFilterAction", validate = "validateWorkflowSampleFilterParameters",
        resolve = "resolveWorkflowSampleFilterParameters", parameter_limit = 262144,
        parameters = c("peptides_per_sample_cutoff", "inclusion_list"), completion = "peptide", publication = "peptide",
        step_label = "6_sample_filtered", omic_type = "proteomics", variants = c("native", "physical", "selection"),
        # KIT-008: production runs the KIT-006 mechanism (adaptive complete-sample batches); the native R
        # control and the selection arm stay reachable through an explicit adapters qualification.
        default_variant = "physical", diagnostic_only = FALSE, inclusion_absence = TRUE,
        declaration = diaSampleFilterOperation()))
    # KIT-009: the imputation step on the feature-group partitioner; `grouped` is the per-group loop as it
    # stood before KIT-009 (the control arm of the measurement), `partitioned` the production variant.
    registerWorkflowOperation(list(name = "peptide_imputation", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideImputationAction", validate = "validateWorkflowPeptideImputationParameters",
        resolve = NULL, parameter_limit = 65536, parameters = c("proportion_missing_values", "exclusion_column", "skip"),
        completion = "peptide", publication = "peptide", step_label = "8_imputed", omic_type = "proteomics",
        variants = c("grouped", "partitioned"), default_variant = "partitioned", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideImputationOperation()))
    # KIT-014: the remaining peptide QC steps. The three feature-group sections share the family's variants
    # (`grouped`: the per-group loop before KIT-009, the adapters-only control arm; `partitioned`: production);
    # the Q-value step has one path, `streamed` (the evidence pre-pass over whole protein groups, then the
    # ordered row stream).
    registerWorkflowOperation(list(name = "peptide_qvalue_filter", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideQvalueAction", validate = "validateWorkflowPeptideQvalueParameters",
        resolve = NULL, parameter_limit = 65536,
        parameters = c("qvalue_threshold", "global_qvalue_threshold", "global_pg_qvalue_threshold", "proteotypic_only",
            "confidence_provenance_mode"),
        completion = "peptide", publication = "peptide", step_label = "2_qval_filtered", omic_type = "proteomics",
        variants = "streamed", default_variant = "streamed", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaQvalueFilterOperation()))
    registerWorkflowOperation(list(name = "peptide_protein_evidence_filter", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideProteinEvidenceAction",
        validate = "validateWorkflowPeptideProteinEvidenceParameters", resolve = NULL, parameter_limit = 65536,
        parameters = c("num_peptides_per_protein_thresh", "num_peptidoforms_per_protein_thresh"),
        completion = "peptide", publication = "peptide", step_label = "3_protein_peptide_filtered", omic_type = "proteomics",
        variants = c("grouped", "partitioned"), default_variant = "partitioned", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideProteinEvidenceOperation()))
    registerWorkflowOperation(list(name = "peptide_intensity_filter", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideIntensityAction", validate = "validateWorkflowPeptideIntensityParameters",
        resolve = NULL, parameter_limit = 65536,
        parameters = c("strict_mode", "min_reps_per_group", "min_groups", "peptides_intensity_cutoff_percentile", "grouping_variable"),
        completion = "peptide", publication = "peptide", step_label = "5_intensity_filtered", omic_type = "proteomics",
        variants = c("grouped", "partitioned"), default_variant = "partitioned", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideIntensityFilterOperation()))
    registerWorkflowOperation(list(name = "peptide_replicate_filter", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideReplicateAction", validate = "validateWorkflowPeptideReplicateParameters",
        resolve = NULL, parameter_limit = 65536, parameters = "replicate_group_column",
        completion = "peptide", publication = "peptide", step_label = "7_replicate_filtered", omic_type = "proteomics",
        variants = c("grouped", "partitioned"), default_variant = "partitioned", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideReplicateFilterOperation()))
    # KIT-015: the protein QC steps, each placed whole (2,500 proteins wide); `whole` is their one variant.
    registerWorkflowOperation(list(name = "protein_iq_rollup", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinIQRollupAction", validate = "validateWorkflowProteinIQRollupParameters",
        resolve = NULL, parameter_limit = 65536, parameters = character(),
        completion = "protein", publication = "protein", step_label = "9_protein_s4_created", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinIQRollupOperation()))
    registerWorkflowOperation(list(name = "protein_accession_cleanup", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinAccessionAction", validate = "validateWorkflowProteinAccessionParameters",
        resolve = NULL, parameter_limit = 65536, parameters = c("delimiter", "aggregation_method", "fasta_sha256"),
        completion = "protein", publication = "protein", step_label = "10_protein_accession_cleaned", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinAccessionCleanupOperation()))
    registerWorkflowOperation(list(name = "protein_intensity_filter", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinIntensityAction", validate = "validateWorkflowProteinIntensityParameters",
        resolve = NULL, parameter_limit = 65536,
        parameters = c("strict_mode", "min_reps_per_group", "min_groups", "proteins_intensity_cutoff_percentile"),
        completion = "protein", publication = "protein", step_label = "11_protein_intensity_filtered", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinIntensityFilterOperation()))
    registerWorkflowOperation(list(name = "protein_duplicate_removal", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinDuplicateAction", validate = "validateWorkflowProteinDuplicateParameters",
        resolve = NULL, parameter_limit = 65536, parameters = "aggregation_method",
        completion = "protein", publication = "protein", step_label = "12_duplicates_removed", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinDuplicateRemovalOperation()))
    # KIT-010: the protein replicate filter on the row partitioner; `whole` is the GUI's in-process path (the
    # object hydrated, the kernel once; the control arm of the measurement), `rows` the production variant.
    registerWorkflowOperation(list(name = "protein_replicate_filter", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinReplicateAction", validate = "validateWorkflowProteinReplicateParameters",
        resolve = NULL, parameter_limit = 65536, parameters = c("grouping_variable", "parallel_cores"),
        completion = "protein", publication = "protein", step_label = "13_protein_replicate_filtered", omic_type = "proteomics",
        variants = c("whole", "rows"), default_variant = "rows", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinReplicateFilterOperation()))
    # KIT-047: the DIA_LIMPA peptide stage (the limpa script's chunks 13, 16 and 17): the log2 peptide matrix and the
    # peptide-level accession cleanup on the peptide completion role, the DPC quantification (peptide in, protein out)
    # on the protein role; each placed whole.
    registerWorkflowOperation(list(name = "peptide_log2_matrix", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideLog2Action", validate = "validateWorkflowPeptideLog2Parameters",
        resolve = NULL, parameter_limit = 65536, parameters = character(),
        completion = "peptide", publication = "peptide", step_label = "4_log2_matrix", omic_type = "proteomics",
        variants = c("whole", "streamed"), default_variant = "streamed", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideLog2MatrixOperation()))
    registerWorkflowOperation(list(name = "peptide_accession_cleanup", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "peptide", handler = "computeWorkflowPeptideAccessionAction", validate = "validateWorkflowPeptideAccessionParameters",
        resolve = NULL, parameter_limit = 65536,
        parameters = c("delimiter", "aggregation_method", "seqinr_accession_column", "fasta_sha256"),
        completion = "peptide", publication = "peptide", step_label = "7_annotation_cleanup", omic_type = "proteomics",
        variants = c("whole", "partitioned"), default_variant = "partitioned", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaPeptideAccessionCleanupOperation()))
    registerWorkflowOperation(list(name = "protein_dpc_quant", input = "peptide", input_class = "PeptideQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinDpcQuantAction", validate = "validateWorkflowProteinDpcQuantParameters",
        resolve = NULL, parameter_limit = 65536, parameters = c("engine", "dpc_slope", "chunk"),
        completion = "protein", publication = "protein", step_label = "9_protein_dpc_quant", omic_type = "proteomics",
        # KIT-057: `bounded` hydrates the matrix and the design and streams the identity columns; `whole` the control arm.
        variants = c("whole", "bounded"), default_variant = "bounded", diagnostic_only = FALSE,
        # KIT-053 gave this step its own 10,800 s worker deadline for limpa's fit and quantification (5,000-6,300 s
        # on a 300-sample corpus). KIT-057 (user decision 2026-10-24): the shipped engine is fastlimpadpc, whose whole
        # kernel on the same corpus takes 168 s at 3.69 GiB, so the step keeps the policy's deadline; the per-step
        # `worker_deadline` entry remains available to the registry (validated 60-14,400 s) for a step that needs it.
        inclusion_absence = FALSE, declaration = diaProteinDpcQuantOperation()))
    # KIT-041: the DIA_LIMPA protein stage (chunks 17b and 18), each placed whole on the protein role.
    registerWorkflowOperation(list(name = "protein_between_sample_normalisation", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinNormalisationAction", validate = "validateWorkflowProteinNormalisationParameters",
        resolve = NULL, parameter_limit = 65536, parameters = "norm_method",
        completion = "protein", publication = "protein", step_label = "10_protein_normalised", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinBetweenSampleNormalisationOperation()))
    registerWorkflowOperation(list(name = "protein_peptide_count_filter", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowProteinPeptideCountAction", validate = "validateWorkflowProteinPeptideCountParameters",
        resolve = NULL, parameter_limit = 65536, parameters = c("num_peptides_per_protein_thresh", "num_peptidoforms_per_protein_thresh"),
        completion = "protein", publication = "protein", step_label = "11_peptide_count_filtered", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE,
        inclusion_absence = FALSE, declaration = diaProteinPeptideCountFilterOperation()))
    # KIT-019: the DA publication phase (the annotated exports, the static volcano and NumSig figures and the
    # interactive Glimma pages) as a worker operation on the accepted DA manifest; the DA kernel (limma) is its own
    # operation (KIT-112 D3, the omics one below). Completion records nothing new (the manifest is already committed); publication moves the worker's
    # staged files into the project and saves the pages as the KIT-016 rendered assets.
    registerWorkflowOperation(list(name = "da_publication", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "protein", handler = "computeWorkflowDaPublicationAction", validate = "validateWorkflowDaPublicationParameters",
        resolve = NULL, parameter_limit = 65536, parameters = "annotations",
        completion = "da", publication = "da", step_label = "14_da_published", omic_type = "proteomics",
        variants = "whole", default_variant = "whole", diagnostic_only = FALSE, inclusion_absence = FALSE))
    # KIT-024: the whole-matrix declarations that run in process only (KIT-004, KIT-016) are registered too, so the
    # registry is the one place an operation is named (KIT-007); a dispatch of one to the worker is refused.
    # KIT-112 D3: the DA contrast left this loop for the omics one below; the enrichment stays in process (KIT-113).
    # KIT-248 (VAL-238): the correlation filter's Skip, a controller step with no parameters and one fixed constant.
    for (declaration in list(diaEnrichmentOperation(), diaPearsonSkipOperation())) {
        registerWorkflowOperation(list(name = declaration$name, input = "checkpoint", input_class = declaration$input_class,
            compute = "in_process", handler = NULL, validate = "validateWorkflowInProcessParameters", resolve = NULL,
            parameter_limit = 65536, parameters = declaration$parameters %||% character(),
            completion = "in_process", publication = "in_process", step_label = NULL, omic_type = "proteomics",
            variants = "whole", default_variant = "whole", diagnostic_only = FALSE, inclusion_absence = FALSE,
            declaration = declaration))
    }
    # KIT-111 D3: the normalisation tab's four on the managed worker's `omics` role, each with its DIA handler; the
    # completion commits the handler's commit description. A step whose kernel writes no `@args` section the route maps
    # declares `section = NULL` (the RUV covariates map `ruvCovariates`). F111-03: each takes a named input (the
    # normalisation's source, its final for the correlation, the selection for the covariates), which is not the head.
    # KIT-112 D3: the DA contrast (one action per contrast, its source named as in process) joins them; its handler
    # builds the route's declaration from the request, and the controller's accept half clears its provenance.
    handlers <- c(`normalization-ruv` = "computeWorkflowDiaNormalizationAction", `pearson-pairs` = "computeWorkflowDiaPearsonPairsAction",
        `pearson-selection` = "computeWorkflowDiaPearsonSelectionAction", protein_ruv_covariates = "computeWorkflowDiaRuvCovariatesAction",
        `DA-contrast-output` = "computeWorkflowDiaContrastAction")
    for (declaration in list(diaNormalizationOperation(), diaPearsonPairsOperation(), diaPearsonSelectionOperation(),
        diaRuvCovariatesOperation(), diaContrastOperation())) {
        registerWorkflowOperation(c(list(name = declaration$name, input = "checkpoint", input_class = declaration$input_class,
            compute = "omics", handler = handlers[[declaration$name]], validate = "validateWorkflowOmicsParameters", resolve = NULL,
            parameter_limit = 65536, parameters = declaration$parameters %||% character(),
            completion = "omics", publication = "omics", step_label = NULL, omic_type = "proteomics",
            variants = "whole", default_variant = "whole", diagnostic_only = FALSE, inclusion_absence = FALSE,
            named_input = TRUE, declaration = declaration),
            if (!declaration$name %in% workflowAllSectionOperations()) list(section = NULL)))
    }
    # KIT-122: the normalisation tab's QC figures on the same role, a publication that commits nothing (as the lipid,
    # metab and trx `qc_figures` below: no declaration, free-form named parameters); its input is a named checkpoint.
    registerWorkflowOperation(list(name = "normalization-qc-figures", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "omics", handler = "computeWorkflowDiaQcFiguresAction", validate = "validateWorkflowOmicsParameters",
        resolve = NULL, parameter_limit = 65536, parameters = character(), completion = "omics", publication = "omics",
        step_label = NULL, omic_type = "proteomics", variants = "whole", default_variant = "whole",
        diagnostic_only = FALSE, inclusion_absence = FALSE, named_input = TRUE, section = NULL))
    # KIT-316: the RUV choice diagnostics of the proteomics routes, a product that commits nothing, registered as the QC
    # figures above are (the frame omics' are among their bindings' publications).
    registerWorkflowOperation(list(name = "normalization-ruv-diagnostics", input = "checkpoint", input_class = "ProteinQuantitativeData",
        compute = "omics", handler = "computeWorkflowDiaRuvDiagnosticsAction", validate = "validateWorkflowOmicsParameters",
        resolve = NULL, parameter_limit = 65536, parameters = character(), completion = "omics", publication = "omics",
        step_label = NULL, omic_type = "proteomics", variants = "whole", default_variant = "whole",
        diagnostic_only = FALSE, inclusion_absence = FALSE, named_input = TRUE, section = NULL))
    # KIT-031/032: the lipidomics and metabolomics declarations (the kit's rule that a new workflow adds declarations,
    # registry entries and module code only). KIT-073: both omics from the shared declaration core. KIT-078: the compute
    # declarations on the worker's `omics` role; the store steps (QC finalise, norm complete, reset) and the v1 DA stay
    # in process. A worker step with no `@args` section declares `section = NULL`: its parameters come from the
    # provenance values the completion records. KIT-094: each binding's own steps, worker steps, default variants and
    # publications.
    for (binding in omicsDeclarationBindings()) {
        sections <- workflowSectionOperationsByType[[toupper(binding$omic_type)]]
        for (declaration in omicsWorkflowOperations(binding)) {
            label <- binding$step_labels[declaration$name]
            worker <- declaration$name %in% binding$worker_steps
            # KIT-079: `whole` is the default, except where the binding names another.
            default_variant <- if (declaration$name %in% names(binding$default_variants)) binding$default_variants[[declaration$name]] else "whole"
            registerWorkflowOperation(c(list(name = declaration$name, input = "checkpoint", input_class = declaration$input_class,
                compute = if (worker) "omics" else "in_process", handler = if (worker) "computeWorkflowOmicsOperationAction",
                validate = if (worker) "validateWorkflowOmicsParameters" else "validateWorkflowInProcessParameters", resolve = NULL,
                parameter_limit = 65536, parameters = declaration$parameters %||% character(),
                completion = if (worker) "omics" else "in_process", publication = if (worker) "omics" else "in_process",
                step_label = if (is.na(label)) NULL else unname(label),
                omic_type = binding$omic_type, variants = if (is.function(declaration$partitioned)) c("whole", "partitioned") else "whole",
                default_variant = default_variant,
                diagnostic_only = FALSE, inclusion_absence = FALSE, declaration = declaration),
                if (worker && !declaration$name %in% sections) list(section = NULL)))
        }
        # KIT-078/082: the worker's publication operations; they commit nothing.
        for (publication in binding$publications) {
            registerWorkflowOperation(list(name = paste0(binding$prefix, "_", publication[[1L]]), input = "checkpoint",
                input_class = binding$class, compute = "omics", handler = publication[[2L]], validate = "validateWorkflowOmicsParameters",
                resolve = NULL, parameter_limit = 65536, parameters = character(), completion = "omics", publication = "omics",
                step_label = NULL, omic_type = binding$omic_type, variants = "whole", default_variant = "whole",
                diagnostic_only = FALSE, inclusion_absence = FALSE, section = NULL))
        }
    }
    # The Normalisation page's correlation-filter preview, of every omic with the filter: a picture that saves nothing.
    previews <- c(list(list("normalization", "ProteinQuantitativeData", "proteomics")),
        lapply(Filter(function(binding) !identical(binding$omic_type, "transcriptomics"), omicsDeclarationBindings()),
            function(binding) list(binding$prefix, binding$class, binding$omic_type)))
    for (preview in previews) {
        registerWorkflowOperation(list(name = paste0(preview[[1L]], "_filter_preview"), input = "checkpoint",
            input_class = preview[[2L]], compute = "omics", handler = "computeWorkflowFilterPreviewAction",
            validate = "validateWorkflowOmicsParameters", resolve = NULL, parameter_limit = 65536, parameters = character(),
            completion = "omics", publication = "omics", step_label = NULL, omic_type = preview[[3L]], variants = "whole",
            default_variant = "whole", diagnostic_only = FALSE, inclusion_absence = FALSE, section = NULL))
    }
    # KIT-062: the integration model (MOFA2) on the integration owner's inputs state: whole matrix, product only
    # (accepted on the head as the transcriptomics RUVIII export is). KIT-140: on the managed worker's `omics` role (its
    # own handler; no `@args` section, `section = NULL`); `runIntegrationModel` runs the same declaration in process.
    # KIT-149: `partitioned` aligns the data sets in row pages, identical to `whole` (run-tests 44668558288); the default.
    model <- integrationMofaOperation()
    registerWorkflowOperation(list(name = model$name, input = "checkpoint", input_class = model$input_class,
        compute = "omics", handler = "computeWorkflowIntegrationModelAction", validate = "validateWorkflowOmicsParameters",
        resolve = NULL, parameter_limit = 65536, parameters = model$parameters, completion = "omics", publication = "omics",
        step_label = NULL, omic_type = "integration", variants = c("whole", "partitioned"), default_variant = "partitioned",
        diagnostic_only = FALSE, inclusion_absence = FALSE, declaration = model, section = NULL))
    invisible(workflowOperationNames())
}

#' Refuse to dispatch an in-process declaration to the worker (KIT-024).
#' @noRd
assertWorkflowOperationDispatchable <- function(operation) {
    entry <- workflowActionSpec(operation)
    if (identical(entry$compute, "in_process")) cli::cli_abort(
        "operation {.val {operation}} runs in process only (whole-matrix declaration); it cannot be dispatched to a worker",
        class = "workflow_execution_unsupported")
    invisible(entry)
}

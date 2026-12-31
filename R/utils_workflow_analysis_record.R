#' The analysis record (KIT-027): a versioned JSON description of one DIA analysis, derived on demand from the
#' state head and each state's metadata record. Nothing is written incrementally and no assay is hydrated; the
#' store is the source and the record is a view of it.
#' @noRd
NULL

#' Encode one argument value for the record without truncation: atomic vectors in full with their type (and
#' names, levels or class when present) so a JSON round trip restores them `identical()`; data frames as a
#' reference-sized summary; lists recursed.
#' @noRd
encodeWorkflowRecordValue <- function(value) {
    if (is.null(value)) return(NULL)
    if (is.data.frame(value)) {
        return(list(type = "data.frame", rows = nrow(value), columns = names(value),
            sha256 = digest::digest(value, algo = "sha256")))
    }
    if (is.atomic(value)) {
        out <- list(type = typeof(value), value = if (is.factor(value)) as.integer(value) else as.vector(unclass(value)))
        if (!is.null(names(value))) out$names <- names(value)
        if (is.factor(value)) out$levels <- levels(value)
        # KIT-326: a matrix or array is recorded with its dimensions, not with the class "matrix" alone, which cannot be set
        # on a plain vector (the decoder failed on every RUV-III factor matrix, which the study parameters then showed as an error).
        if (!is.null(dim(value))) out$dim <- as.integer(dim(value))
        if (!is.null(dim(value)) && !is.null(dimnames(value))) {
            out$dimnames <- lapply(dimnames(value), function(x) if (is.null(x)) list() else as.character(x))
        }
        extra <- setdiff(class(value), c(class(as.vector(unclass(value))), "factor", if (!is.null(dim(value))) c("matrix", "array")))
        if (!is.factor(value) && length(extra) && !identical(class(value), class(as.vector(unclass(value)))))
            out$class <- class(value)
        out$length <- length(value)
        return(out)
    }
    if (is.list(value)) {
        out <- list(type = "list", value = lapply(value, encodeWorkflowRecordValue), length = length(value))
        if (!is.null(names(value))) out$names <- names(value)
        return(out)
    }
    list(type = "opaque", class = class(value))
}

#' Restore an encoded atomic or list value from a parsed record (the inverse of `encodeWorkflowRecordValue`
#' for atomic vectors and lists; data frames stay summaries).
#' @noRd
decodeWorkflowRecordValue <- function(encoded) {
    if (is.null(encoded)) return(NULL)
    type <- encoded$type
    if (identical(type, "list")) {
        value <- lapply(encoded$value, decodeWorkflowRecordValue)
        if (!length(value)) value <- list()
        if (!is.null(encoded$names)) names(value) <- unlist(encoded$names) else names(value) <- NULL
        return(value)
    }
    if (!type %in% c("logical", "integer", "double", "character", "complex")) return(encoded)
    raw <- encoded$value
    raw <- if (is.list(raw)) lapply(raw, function(x) if (is.null(x)) NA else x) else raw
    value <- unlist(raw, use.names = FALSE)
    if (is.null(value)) value <- vector(type, 0L)
    value <- switch(type, logical = as.logical(value), integer = as.integer(value), double = as.double(value),
        character = as.character(value), complex = as.complex(value))
    if (length(value) != (encoded$length %||% length(value))) value <- rep_len(value, encoded$length)
    if (!is.null(encoded$levels)) value <- factor(unlist(encoded$levels)[value], levels = unlist(encoded$levels))
    if (!is.null(encoded$names)) names(value) <- unlist(encoded$names)
    if (!is.null(encoded$dim)) dim(value) <- as.integer(unlist(encoded$dim))
    if (!is.null(encoded$dimnames)) {
        dimnames(value) <- lapply(unname(encoded$dimnames), function(x) if (length(x)) as.character(unlist(x)))
    }
    # A record written before KIT-326 holds the class "matrix" or "array" with no dimensions; it decodes as the plain vector.
    if (!is.null(encoded$class) && is.null(encoded$dim)) encoded$class <- setdiff(unlist(encoded$class), c("matrix", "array"))
    if (length(encoded$class)) class(value) <- unlist(encoded$class)
    value
}

#' Compare a recorded parameter value with the shipped `config.ini` string for its mapped key.
#' @noRd
workflowParameterMatchesDefault <- function(value, shipped) {
    if (is.null(shipped)) shipped <- ""
    shipped <- trimws(as.character(shipped))
    if (is.null(value) || !length(value) || all(is.na(value))) return(!nzchar(paste(shipped, collapse = "")))
    shipped <- paste(shipped, collapse = ",")
    # KIT-027 audit PH-07: a shipped list is split on commas only for a multi-valued recorded value, so a single
    # value containing a comma (a regex, a formula) is compared whole; numbers compare exactly.
    parts <- if (length(value) > 1L) trimws(strsplit(shipped, ",", fixed = TRUE)[[1L]]) else shipped
    if (length(parts) != length(value)) return(FALSE)
    if (is.logical(value)) return(identical(as.logical(value), as.logical(suppressWarnings(as.numeric(parts)))) ||
        identical(as.logical(value), as.logical(toupper(parts))))
    if (is.numeric(value)) {
        numbers <- suppressWarnings(as.numeric(parts))
        return(!anyNA(numbers) && all(as.numeric(value) == numbers))
    }
    identical(as.character(value), parts)
}

#' One step's declared parameters: each value from the kernel's `slots$args` section, else the values the
#' operation received (head provenance, KIT-027 audit PH-01), else the state's `config`, with its source named.
#' @noRd
workflowRecordDeclaredParameters <- function(names_declared, entry, section, args, config, values, shipped) {
    lapply(names_declared, function(name) {
        in_args <- !is.null(section) && is.list(args[[section]]) && name %in% names(args[[section]])
        in_values <- is.list(values) && name %in% names(values)
        in_config <- is.list(config) && name %in% names(config)
        value <- if (in_args) args[[section]][[name]] else if (in_values) values[[name]] else if (in_config) config[[name]] else NULL
        source <- if (in_args) "args" else if (in_values) "provenance" else if (in_config) "config" else "missing"
        list(name = name, source = source, value = encodeWorkflowRecordValue(value),
            provenance = if (identical(source, "missing")) "unknown" else workflowParameterProvenance(entry$defaults[[name]], value, shipped))
    })
}

#' Provenance of one declared parameter through its registry `defaults` mapping, never by name.
#' @noRd
workflowParameterProvenance <- function(mapping, value, shipped_config) {
    if (is.null(mapping)) return("unknown")
    if (is.character(mapping)) return(switch(mapping, fixed = "fixed", input = "input",
        no_shipped_default = "no_shipped_default", no_default = "no_shipped_default", "unknown"))
    shipped <- shipped_config[[mapping$section]][[mapping$key]]
    if (is.null(shipped)) return("unknown")
    # KIT-038 (IM-02): a requested value that is NULL or NA was not set; it is neither the default nor a user value.
    if (is.null(value) || !length(value) || all(is.na(value))) return("not_set")
    if (workflowParameterMatchesDefault(value, shipped)) "default" else "user_set"
}

#' The closed provenance vocabulary of a record parameter (KIT-038, IM-03). `no_default` is the KIT-027 spelling of
#' `no_shipped_default`, accepted on read and never written.
#' @noRd
workflowRecordProvenanceValues <- c("default", "user_set", "not_set", "no_shipped_default", "fixed", "input", "unknown")
workflowRecordProvenanceAliases <- c(no_default = "no_shipped_default")

#' The correlation selection step's own outcomes (KIT-255, VAL-283): per assay and sample the best replicate correlation (three
#' decimals) and the threshold of each sample set missing in one assay while it stayed in the design (`correlation_excluded_per_assay`),
#' and the samples the step removed from the design, from the design difference (`correlation_removed_from_design`). Added only when a
#' sample was set missing or removed, so a press that changed nothing records what it recorded before.
#' @noRd
workflowRecordCorrelationOutcomes <- function(outcomes, operation, args, record, records, context) {
    selection <- vapply(omicsDeclarationBindings(), function(binding) identical(operation, paste0(binding$prefix, "_pearson_selection")),
        logical(1))
    proteomics <- identical(operation, "pearson-selection")
    if (!any(selection) && !proteomics) return(outcomes)
    runs <- function(entry) {
        reference <- entry$data$components$design_matrix
        if (is.null(reference)) return(NULL)
        as.character(as.data.frame(materializeWorkflowTable(context, reference))[[entry$data$slots$sample_id %||% "Run"]])
    }
    previous <- record$previous_state
    # A proteomics filter applied over an earlier one reads the normalisation's table again and replaces that filter, but
    # the state's record names what was in use at the press: itself, or a RUV step run after the earlier filter and no
    # longer in the history. The removed samples are then counted against the step before the filter in the history.
    if (proteomics) {
        history <- as.character(unlist(context$snapshot$state_history))
        earlier <- history[seq_len(match("correlation_filtered", history, nomatch = 1L) - 1L)]
        if (length(earlier) && !isTRUE(previous %in% earlier)) previous <- earlier[[length(earlier)]]
    }
    before <- if (is.character(previous) && length(previous) == 1L && !is.na(previous)) runs(records[[previous]] %||% list())
    removed <- if (is.null(before)) character() else setdiff(before, runs(record))
    # Proteomics removes whole samples only: their names, and nothing for a step that removed none.
    if (proteomics) {
        if (length(removed)) outcomes$correlation_removed_from_design <- as.list(removed)
        return(outcomes)
    }
    excluded <- args$correlation_exclusions
    if (is.null(excluded) && !length(removed)) return(outcomes)
    outcomes$correlation_excluded_per_assay <- stats::setNames(lapply(names(excluded$excluded), function(assay) {
        best <- excluded$excluded[[assay]]
        stats::setNames(lapply(names(best), function(sample) {
            list(best_correlation = if (is.na(best[[sample]])) NA_real_ else round(best[[sample]], 3),
                threshold = omicsCorrelationExclusionThreshold(excluded, assay, sample))
        }), names(best))
    }), names(excluded$excluded))
    # KIT-255 (I01): the groups left without a value in an assay: their comparisons there are recorded as not tested.
    if (length(excluded$not_tested)) outcomes$correlation_not_tested_per_assay <- lapply(excluded$not_tested, as.list)
    outcomes$correlation_removed_from_design <- as.list(removed)
    outcomes
}

#' Realised outcomes of one step (KIT-038, IM-02): the dimensions every step has, whatever the commit put under
#' `config$outcomes` or `config$skipped`, and for the normalisation step the realised RUV result.
#' @noRd
workflowRecordStepOutcomes <- function(context, state, operation, record, sizes) {
    config <- record$config
    outcomes <- list(rows = sizes$rows %||% NA_integer_, columns = sizes$columns %||% NA_integer_)
    if (is.list(config$outcomes)) outcomes[names(config$outcomes)] <- config$outcomes
    if (!is.null(config$skipped)) outcomes$skipped <- isTRUE(config$skipped)
    # G1-32: an imputation the step skipped by itself (no technical replicates) is recorded as skipped, as the user's skip is.
    if (identical(state, "imputed") && identical(config$imputation_summary$status, "skipped")) outcomes$skipped <- TRUE
    if (identical(operation, "normalization-ruv")) {
        applied <- identical(state, "ruv_corrected")
        count <- NA_integer_
        product <- record$data$products$normalization_science
        if (applied && isSavedWorkflowReference(product)) {
            hydrated <- tryCatch(hydrateSavedWorkflowEntity(context$store, product), error = function(error) NULL)
            # A product hydrates as an entity whose `value` is the kernel's result; a plain saved value is the list itself.
            saved <- if (is.list(hydrated$value)) hydrated$value else hydrated
            controls <- saved$controls
            if (is.logical(controls)) count <- sum(controls, na.rm = TRUE)
            else if (is.numeric(controls) && !all(is.na(controls))) count <- length(controls[!is.na(controls)])
        }
        outcomes$ruv_applied <- applied
        outcomes$k <- if (applied) config$ruv_k %||% NA_real_ else NA_real_
        outcomes$negative_control_percentage <- if (applied) config$percentage_as_neg_ctrl %||% NA_real_ else NA_real_
        outcomes$negative_control_count <- if (applied) count else NA_integer_
        # KIT-129 integration item 3: a new design's product records its design and its k: the rule, the estimate and
        # the seed (today's product names none, and its outcomes are as before).
        saved <- if (isSavedWorkflowReference(product)) tryCatch(hydrateSavedWorkflowEntity(context$store, product)$value,
            error = function(error) NULL)
        if (!is.null(saved$parameters$ruv_design)) {
            outcomes[c("ruv_design", "ruv_k_rule", "ruv_k_estimate", "ruv_k_seed", "ruv_applied", "ruv_not_applied_reason")] <- list(
                saved$parameters$ruv_design, saved$ruv_result$ruv_k_rule %||% NA_character_,
                saved$ruv_result$ruv_k_estimate %||% NA_integer_, saved$ruv_result$ruv_k_seed %||% NA_integer_,
                isTRUE(saved$ruv_result$ruv_applied), saved$ruv_result$ruv_not_applied_reason %||% NA_character_)
            if (isTRUE(saved$ruv_result$ruv_applied)) outcomes$k <- saved$best_k
            # KIT-129 fourth pass item 4: the factor-tied-to-groups check (statistic, threshold, outcome).
            association <- saved$ruv_result$ruv_group_association
            if (!is.null(association)) outcomes[ruvGroupAssociationRecordFields] <- association[ruvGroupAssociationRecordFields]
            # KIT-129 sixth pass item 4: the new design's fields, one set in every omic.
            model <- saved$ruv_model
            result <- saved$ruv_result
            listed <- result$ruv_control_list_count %||% NA_integer_
            outcomes[RUV_DESIGN_RECORD_FIELDS] <- ruvDesignRecordFields(ruv_design = saved$parameters$ruv_design,
                ruv_replicate_structure = model$replicate_structure, ruv_grouping_variable = model$ruv_grouping_variable,
                ruv_k_rule = result$ruv_k_rule, ruv_k_typed = if (identical(result$ruv_k_rule, "user")) saved$parameters$ruv_k,
                ruv_k = if (isTRUE(result$ruv_applied)) saved$best_k else 0L, ruv_k_estimate = result$ruv_k_estimate,
                ruv_k_seed = result$ruv_k_seed, ruv_k_permutations = result$k_estimate$permutations,
                ruv_control_rule = switch(model$ruv_controls %||% "", all = "all_features", supplied = "supplied_list",
                    first_pass = if (is.null(result$ruv_first_pass$ruv_first_pass_variant) ||
                        !identical(result$ruv_first_pass$ruv_first_pass_variant, "least_changed")) "first_pass_drop_top_25" else
                        RUV_FIRST_PASS_RULE, NULL),
                ruv_control_list_sha256 = saved$parameters$ruv_control_list_sha256, ruv_control_list_count = listed,
                ruv_control_list_found = listed - length(result$ruv_control_list_unmatched), ruv_control_count = model$control_count,
                ruv_first_pass_rule = if (identical(saved$parameters$ruv_design, "first_pass_nulls")) "limma_f_test_groups",
                ruv_da_method = workflowRuvDaMethodOfArgs(record$data$slots$args),
                ruv_batch_column = saved$parameters$ruv_batch_column, ruv_batch_levels = saved$parameters$ruv_batch_levels)
            # KIT-322: what the accession clean-up's key map did to a supplied list (written only when the map was in force).
            translated <- result[intersect(names(result), RUV_TRANSLATION_RECORD_FIELDS)]
            if (length(translated)) outcomes[names(translated)] <- translated
            # KIT-313: the first-pass rule's share, floor and estimator as their own fields, and the joint check (this design only).
            if (!is.null(result$ruv_first_pass)) outcomes[names(result$ruv_first_pass)] <- result$ruv_first_pass
        }
    }
    # KIT-129 sixth pass item 4: DIA with limpa's declared rules, the same fields (today's product names no k rule).
    if (identical(operation, "protein_ruv_covariates")) {
        product <- record$data$products$ruv_covariates_science
        saved <- if (isSavedWorkflowReference(product)) tryCatch(hydrateSavedWorkflowEntity(context$store, product)$value,
            error = function(error) NULL)
        result <- saved$ruv_result
        if (!is.null(saved$ruv_k_rule)) {
            control_rule <- saved$ruv_control_rule
            listed <- if (identical(control_rule, "supplied_list")) length(unique(saved$parameters$ruv_control_ids %||% character()))
            outcomes[RUV_DESIGN_RECORD_FIELDS] <- ruvDesignRecordFields(
                ruv_design = saved$parameters$ruv_design %||% switch(control_rule %||% "", supplied_list = "supplied_controls", first_pass_drop_top_25 = ,
                    first_pass_least_changed = "first_pass_nulls",
                    all_features = if (identical(saved$replicate_structure, "technical_replicates")) "technical_replicates" else
                        "groups_all_features", NULL),
                ruv_replicate_structure = saved$replicate_structure, ruv_grouping_variable = saved$parameters$ruv_grouping_variable,
                ruv_k_rule = saved$ruv_k_rule, ruv_k_typed = if (identical(saved$ruv_k_rule, "user")) saved$parameters$ruv_k,
                ruv_k = saved$best_k, ruv_k_estimate = saved$ruv_k_estimate, ruv_k_seed = result$k_estimate$seed %||% saved$parameters$ruv_k_seed,
                ruv_k_permutations = result$k_estimate$permutations, ruv_control_rule = control_rule,
                ruv_control_list_sha256 = if (length(listed)) trxControlListSha256(trxCanonicalControlIds(saved$parameters$ruv_control_ids)),
                ruv_control_list_count = listed, ruv_control_list_found = if (length(listed)) listed - length(result$controls_unmatched),
                ruv_control_count = saved$control_count,
                ruv_first_pass_rule = if (control_rule %in% c("first_pass_drop_top_25", RUV_FIRST_PASS_RULE)) "dpcde_f_test_groups",
                ruv_da_method = workflowRuvDaMethodOfArgs(record$data$slots$args),
                ruv_batch_column = saved$parameters$ruv_batch_column, ruv_batch_levels = saved$parameters$ruv_batch_levels)
            outcomes$ruv_applied <- isTRUE(saved$ruv_applied)
            outcomes$ruv_not_applied_reason <- saved$ruv_not_applied_reason %||% NA_character_
            association <- result$ruv_group_association
            if (!is.null(association)) outcomes[ruvGroupAssociationRecordFields] <- association[ruvGroupAssociationRecordFields]
            # KIT-313: the first-pass rule's share, floor and estimator as their own fields, and the joint check.
            if (!is.null(result$ruv_first_pass)) outcomes[names(result$ruv_first_pass)] <- result$ruv_first_pass
        }
    }
    # KIT-031/032 (KIT-094: the binding's hook): an omics step's own outcomes, from the binding whose prefix it carries.
    for (binding in omicsDeclarationBindings()) {
        if (isTRUE(startsWith(operation, paste0(binding$prefix, "_")))) outcomes <- binding$record_outcomes(binding, context, operation, record, outcomes)
    }
    # KIT-312: a quality filter run with supplied controls records the controls it kept although they failed its rule
    # (count and hash), and with and without a value in every sample; nothing for a run without a list.
    kept <- if (operation %in% QC_PROTECTED_OPERATIONS) record$data$slots$args[[QC_PROTECTED_KEPT_KEY]][[operation]]
    if (!is.null(kept)) outcomes[names(qcKeptByExemptionOutcomes(kept))] <- qcKeptByExemptionOutcomes(kept)
    # The RUV step states how many of its supplied controls the filters kept so (one count over every filter).
    if (identical(unlist(outcomes[["ruv_control_rule", exact = TRUE]]), "supplied_list")) {
        exempt <- qcKeptByExemptionIds(record$data$slots$args)
        if (!is.null(exempt)) outcomes$ruv_control_count_kept_by_exemption <- length(exempt)
    }
    outcomes
}

#' The new RUV design of a record's last RUV step in words (KIT-129 sixth pass items 4 and 6): one row per field of
#' `RUV_DESIGN_RECORD_FIELDS` that the step recorded, the check of the factors against the groups, and the methods
#' sentence, in the words of `omicGuiRuvRecordTexts()`. Read by the saved study parameters, the reports' methods
#' paragraph (through them) and the record's workbook.
#' @param record An analysis record (as built, or read from JSON).
#' @return NULL for a record whose last RUV step is today's design (or that has none); else `list(rows, methods)`:
#'   `rows` a data frame (`field`, `value`), `methods` one string.
#' @noRd
workflowRuvDesignSummary <- function(record) {
    operations <- c("normalization-ruv", "protein_ruv_covariates", "trx_ruvs", "lipid_ruv", "metab_ruv")
    steps <- Filter(function(step) isTRUE(step$operation %in% operations), record$steps)
    if (!length(steps)) return(NULL)
    o <- steps[[length(steps)]]$outcomes
    one <- function(x) {
        x <- unlist(x)
        if (!length(x) || all(is.na(x))) NULL else x[[1L]]
    }
    design <- one(o$ruv_design)
    if (!checkmate::test_string(design, min.chars = 1L)) return(NULL)
    t <- omicGuiRuvRecordTexts()
    # KIT-407 (R-01): a transcriptomics record whose DA ran limma-voom or the rank test names that test in the "Standard
    # errors" and "Test" rows and the methods sentence; a record with no recorded test, or the default's, is as before.
    da_test <- if (identical(record$omic_type, "transcriptomics")) one(record$analyses$differential_abundance$model$model)
    da_test <- if (isTRUE(da_test %in% c("limma_voom", "wilcoxon"))) da_test
    word <- function(prefix, code) {
        code <- one(code)
        if (is.null(code)) return(NULL)
        key <- paste0(prefix, if (!is.null(da_test) && prefix %in% c("se_", "test_")) paste0("da_", da_test) else code)
        if (key %in% names(t)) t[[key]] else as.character(code)
    }
    features <- switch(record$omic_type %||% "", proteomics = "proteins", transcriptomics = "genes", lipidomics = "lipids",
        metabolomics = "metabolites", "features")
    # per assay in lipid/metab: "1 (assay pos), 2 (assay neg)"
    per_assay <- function(values) {
        values <- Filter(function(v) length(v) && !all(is.na(unlist(v))), values %||% list())
        if (!length(values)) return(NULL)
        if (length(values) == 1L && is.null(names(values))) return(as.character(unlist(values)))
        paste(sprintf("%s (%s)", vapply(values, function(v) as.character(unlist(v)[[1L]]), ""), sprintf(t[["assay"]], names(values))),
            collapse = ", ")
    }
    k <- per_assay(o$ruv_k_per_assay) %||% one(o$ruv_k)
    estimate <- if (!is.null(o$ruv_k_estimate_per_assay)) per_assay(o$ruv_k_estimate_per_assay) else one(o$ruv_k_estimate)
    permutations <- one(o$ruv_k_permutations) %||% one(o$ruv_k_permutations_per_assay)
    controls <- per_assay(o$ruv_control_count_per_assay) %||% one(o$ruv_control_count)
    listed <- one(o$ruv_control_list_count)
    kept <- one(o$ruv_control_count_kept_by_exemption) # KIT-312
    association <- function(a) {
        value <- one(a$ruv_group_association)
        outcome <- one(a$ruv_group_association_outcome)
        if (is.null(value) || is.null(outcome) || !outcome %in% c("detectable", "not_detectable", "no_limit")) return(NULL)
        limit <- one(a$ruv_group_association_threshold)
        words <- if (identical(outcome, "no_limit")) t[["outcome_no_limit"]] else sprintf(t[[paste0("outcome_", outcome)]], sprintf("%.3f", limit))
        sprintf(t[["association_value"]], sprintf("%.3f", value), words)
    }
    assays <- names(o$ruv_group_association_per_assay %||% list())
    association_text <- if (length(assays)) {
        parts <- lapply(assays, function(assay) {
            words <- association(lapply(stats::setNames(paste0(ruvGroupAssociationRecordFields, "_per_assay"), ruvGroupAssociationRecordFields),
                function(field) o[[field]][[assay]]))
            if (!is.null(words)) sprintf("%s: %s", sprintf(t[["assay"]], assay), words)
        })
        parts <- unlist(parts)
        if (length(parts)) paste(parts, collapse = "; ")
    } else association(o)
    reasons <- unique(stats::na.omit(unlist(c(o$ruv_not_applied_reason_per_assay, o$ruv_not_applied_reason))))
    none <- identical(design, "none")
    batch_only <- identical(design, "batch_in_model")
    batch <- design %in% RUV_BATCH_DESIGNS
    rows <- list(
        list(t[["approach"]], word("design_", if (identical(design, "first_pass_nulls") &&
            identical(one(o$ruv_control_rule), "first_pass_drop_top_25")) "first_pass_nulls_earlier" else design)),
        list(t[["replicates"]], if (!none && !is.null(one(o$ruv_replicate_structure)))
            sprintf(word("replicates_", o$ruv_replicate_structure), one(o$ruv_grouping_variable) %||% "not recorded")),
        list(t[["k_rule"]], if (!none) word("rule_", o$ruv_k_rule)),
        list(t[["k_typed"]], one(o$ruv_k_typed)),
        list(t[["k"]], if (!none) k),
        list(t[["k_estimate"]], if (!is.null(estimate)) if (is.null(permutations)) sprintf(t[["k_estimate_value_uncounted"]],
            estimate, one(o$ruv_k_seed) %||% "not recorded") else sprintf(t[["k_estimate_value"]], estimate,
            one(o$ruv_k_seed) %||% "not recorded", permutations)),
        list(t[["controls"]], controls),
        list(t[["list"]], if (!is.null(listed)) sprintf(t[["list_value"]], listed, one(o$ruv_control_list_found) %||% "not recorded",
            one(o$ruv_control_list_sha256) %||% "not recorded")),
        list(t[["list_kept"]], kept),
        list(t[["first_pass"]], word("first_", o$ruv_first_pass_rule)),
        # KIT-313: the first-pass rule's share and floor, and the joint check of the factors against the groups
        list(t[["first_pass_share"]], if (identical(one(o$ruv_control_rule), RUV_FIRST_PASS_RULE) && !is.null(one(o$ruv_first_pass_control_share)))
            sprintf(t[["first_pass_share_value"]], 100 * one(o$ruv_first_pass_control_share), features, one(o$ruv_first_pass_control_min) %||% 0)),
        list(t[["design_correlation"]], if (!is.null(o$ruv_design_correlation_per_assay) || !is.null(one(o$ruv_design_correlation)))
            sprintf("%s (%s)", per_assay(lapply(o$ruv_design_correlation_per_assay, function(v) round(unlist(v), 3))) %||%
                as.character(round(one(o$ruv_design_correlation), 3)), one(o$ruv_design_correlation_outcome) %||%
                paste(unique(unlist(o$ruv_design_correlation_outcome_per_assay)), collapse = ", "))),
        list(t[["se"]], word("se_", o$ruv_se_method)),
        list(t[["test"]], word("test_", o$ruv_test_method)),
        list(t[["not_applied"]], if (!batch_only && length(reasons)) paste(reasons, collapse = "; ")),
        list(t[["association"]], association_text))
    rows <- Filter(function(row) !is.null(row[[2L]]) && length(row[[2L]]), rows)
    method <- if (identical(record$omic_type, "transcriptomics")) word("method_", tolower(one(o$ruv_method) %||% "ruvs")) else t[["method_ruviii"]]
    k_values <- suppressWarnings(as.numeric(unlist(o$ruv_k_per_assay %||% o$ruv_k)))
    methods <- if (none) {
        t[["methods_none"]]
    } else if (batch_only) {
        t[["methods_batch_only"]]
    } else if (!length(k_values) || all(is.na(k_values) | k_values == 0)) {
        sprintf(t[["methods_not_applied"]], method, if (length(reasons)) paste(reasons, collapse = "; ") else "no factor was estimated")
    } else {
        control_words <- switch(one(o$ruv_control_rule) %||% "", supplied_list = sprintf(t[["controls_supplied"]], controls %||% listed, features),
            first_pass_drop_top_25 = sprintf(t[["controls_first_pass_earlier"]], features),
            first_pass_least_changed = sprintf(t[["controls_first_pass"]], features),
            sprintf(t[["controls_all"]], features))
        tail <- list(k, word("rule_", o$ruv_k_rule) %||% "not recorded", word("se_", o$ruv_se_method) %||% "not recorded",
            word("test_", o$ruv_test_method) %||% "not recorded")
        sentence <- if (identical(one(o$ruv_method), "RUVg")) do.call(sprintf, c(list(t[["methods_applied_ruvg"]], method, control_words), tail)) else
            do.call(sprintf, c(list(t[["methods_applied"]], method, word("sets_", o$ruv_replicate_structure) %||% t[["sets_group"]], control_words), tail))
        detected <- if (length(assays)) {
            hits <- Filter(function(assay) ruvAssociationIsAssociated(one(o$ruv_group_association_outcome_per_assay[[assay]]),
                one(o$ruv_group_association_per_assay[[assay]]), o$ruv_group_association_reference_per_assay[[assay]]), assays)
            if (length(hits)) list(value = max(unlist(o$ruv_group_association_per_assay[hits])),
                limit = one(o$ruv_group_association_threshold_per_assay[[hits[[1L]]]]))
        } else if (ruvAssociationIsAssociated(one(o$ruv_group_association_outcome), one(o$ruv_group_association),
            o$ruv_group_association_reference)) {
            list(value = one(o$ruv_group_association), limit = one(o$ruv_group_association_threshold))
        }
        paste(c(sentence, if (!is.null(kept) && kept > 0) sprintf(t[["methods_kept"]], kept),
            if (!is.null(detected)) sprintf(t[["methods_association"]], sprintf("%.3f", detected$value),
            sprintf("%.3f", detected$limit))), collapse = " ")
    }
    if (batch) methods <- paste(methods, t[["methods_batch_term"]])
    rows[[length(rows) + 1L]] <- list(t[["methods"]], methods)
    no_equals <- function(x) gsub("\\s*=\\s*", " is ", as.character(x))
    list(rows = data.frame(field = vapply(rows, function(row) row[[1L]], ""), value = vapply(rows, function(row) no_equals(row[[2L]]), ""),
        stringsAsFactors = FALSE), methods = no_equals(methods))
}

#' The new RUV design's section of the saved study parameters (KIT-129 sixth pass item 4): "Unwanted variation (RUV):"
#' with one "* field: value" line per row of `workflowRuvDesignSummary`, the methods sentence last. No line for a
#' record of today's design (the file is then as before, byte for byte).
#' @param record An analysis record, or NULL.
#' @return A character vector.
#' @noRd
workflowRuvDesignStudyLines <- function(record) {
    summary <- if (!is.null(record)) workflowRuvDesignSummary(record)
    if (is.null(summary)) return(character())
    # With no differential analysis yet: no standard errors or test of one, the model is named as to come, and the
    # methods sentence says nothing of it (the report's rule).
    if (is.null(record$analyses$differential_abundance)) {
        texts <- omicGuiRuvRecordTexts()
        summary$rows <- summary$rows[!summary$rows$field %in% c(texts[["se"]], texts[["test"]]), , drop = FALSE]
        at <- summary$rows$field == texts[["approach"]]
        summary$rows$value[at] <- sub("is (also )?in the differential model", "will \\1be in the differential model",
            summary$rows$value[at])
        at <- summary$rows$field == texts[["methods"]]
        summary$rows$value[at] <- reportRuvDesignWithoutDa(summary$rows$value[at])
    }
    heading <- paste0(omicGuiRuvRecordTexts()[["section"]], ":")
    c(heading, strrep("-", nchar(heading)), sprintf("* %s: %s", summary$rows$field, summary$rows$value), "")
}

#' The samples the analyst removed in the sample quality check (KIT-341, VAL-834), in words: one row per removed sample
#' (the step, the sample and its group) and one methods sentence. DRAFT wording; the owner sets the final text.
#' @param record An analysis record (as built, or read from JSON).
#' @return NULL for a record without a sample removal; else `list(rows, methods)`.
#' @noRd
workflowSampleRemovalSummary <- function(record) {
    steps <- Filter(function(step) isTRUE(grepl("_sample_removal$", step$operation %||% "")), record$steps)
    if (!length(steps)) return(NULL)
    rows <- list()
    sentences <- character()
    for (step in steps) {
        samples <- as.character(unlist(step$outcomes$sample_removal_samples))
        if (!length(samples)) {
            hit <- Filter(function(parameter) identical(parameter$name, "samples"), step$parameters)
            samples <- if (length(hit)) as.character(unlist(decodeWorkflowRecordValue(hit[[1L]]$value))) else character()
        }
        if (!length(samples)) next
        groups <- as.character(unlist(step$outcomes$sample_removal_groups))
        if (length(groups) != length(samples)) groups <- rep("", length(samples))
        label <- as.character(step$step_label %||% step$state %||% "")
        for (i in seq_along(samples)) rows[[length(rows) + 1L]] <- list(step = label, sample = samples[[i]], group = groups[[i]])
        named <- ifelse(nzchar(groups), sprintf("%s (group %s)", samples, groups), samples)
        sentences <- c(sentences, sprintf("At the sample quality check (step %s) the analyst removed %d sample(s) before normalisation, namely %s.",
            label, length(samples), paste(named, collapse = ", ")))
    }
    if (!length(rows)) return(NULL)
    list(rows = data.frame(step = vapply(rows, `[[`, "", "step"), sample = vapply(rows, `[[`, "", "sample"),
        group = vapply(rows, `[[`, "", "group"), stringsAsFactors = FALSE), methods = paste(sentences, collapse = " "))
}

#' The saved study parameters' section for the removed samples (KIT-341): "Sample removal:" with the samples and the methods
#' sentence. No line for a record without a removal (the file is then as before, byte for byte).
#' @param record An analysis record, or NULL.
#' @return A character vector.
#' @noRd
workflowSampleRemovalStudyLines <- function(record) {
    summary <- if (!is.null(record)) workflowSampleRemovalSummary(record)
    if (is.null(summary)) return(character())
    named <- ifelse(nzchar(summary$rows$group), sprintf("%s (group %s)", summary$rows$sample, summary$rows$group), summary$rows$sample)
    c("Sample removal:", strrep("-", nchar("Sample removal:")), sprintf("* Samples removed: %s", paste(named, collapse = ", ")),
        sprintf("* Methods text: %s", summary$methods), "")
}

#' Read the shipped `config.ini` as strings, section by key.
#' @noRd
readWorkflowShippedDefaults <- function(path = system.file("config", "config.ini", package = "MultiScholaR")) {
    if (!nzchar(path) || !file.exists(path)) return(list())
    lines <- readLines(path, warn = FALSE)
    out <- list()
    section <- NULL
    for (line in lines) {
        line <- trimws(line)
        if (!nzchar(line) || startsWith(line, ";") || startsWith(line, "#")) next
        if (grepl("^\\[.*\\]$", line)) { section <- sub("^\\[(.*)\\]$", "\\1", line); next }
        if (is.null(section) || !grepl("=", line, fixed = TRUE)) next
        key <- trimws(sub("=.*$", "", line))
        out[[section]][[key]] <- trimws(sub("^[^=]*=", "", line))
    }
    out
}

#' The states that led to the table at the head, oldest first: what the record, its report, the study parameters and the
#' integration input describe. Lipidomics', metabolomics' and transcriptomics' Reset (`<prefix>_reset`) commits the
#' run's start again and leaves the steps it undid in the history, so the history alone can name steps that did not make
#' the table. The history is not changed. Without a Reset in the session, or when the head cannot be read, the history
#' is returned as it is; where the line cannot be followed past a Reset, only what can be shown to belong to it.
#' @param manager The session owner.
#' @param history The head's state history.
#' @return State names.
#' @noRd
workflowLineHistory <- function(manager, history = unlist(manager$.context$snapshot$state_history)) {
    history <- as.character(history)
    stored <- workflowStoredLine(manager$.context$snapshot)
    if (!is.null(stored)) {
        states <- vapply(stored, function(step) step$state, "")
        return(c(intersect("initial", history), rev(unique(rev(states)))))
    }
    walk <- workflowLineWalk(manager)
    if (is.null(walk) || !length(walk$resets)) return(history)
    # However the walk ended, only what can be shown is added to it, never the plain history.
    records <- c(if (!is.null(walk$unfound)) list(walk$unfound),
        lapply(walk$line, function(name) workflowLineRecord(manager, name)))
    c(workflowLineShown(manager, records, c(walk$line, walk$resets)), walk$line)
}

#' The stored line of the table at the head: the facts of each press that made it, oldest first, kept by
#' `workflowAppendStoredLine`. A line is used whole or not at all. NULL for proteomics, for a table saved by an earlier
#' version, for a line that describes another table, and where one of its presses is missing.
#' @param snapshot The head.
#' @return A list of the record's steps without `order`, or NULL.
#' @noRd
workflowStoredLine <- function(snapshot) {
    state <- snapshot$current_state
    if (!is.character(state) || length(state) != 1L || is.na(state)) return(NULL)
    entry <- snapshot$step_provenance[[state]]
    ids <- as.character(entry$line)
    if (!length(ids) || !identical(entry$line_table, snapshot$states[[state]]$entity_id) ||
        !all(ids %in% names(snapshot$line_steps)) || !all(vapply(snapshot$line_steps[ids], is.list, logical(1)))) return(NULL)
    unname(snapshot$line_steps[ids])
}

#' Run `read` with each table of the stored line under its own name. After a later run used the same names, "Undo last
#' step" leaves a name holding that run's table, and what reads states by name must read the press that made the table in
#' use. The view is in this process only, for the length of `read`: nothing is published.
#' @param manager The session's owner. @param read `function()`; it must not publish a head.
#' @return `read()`'s value, or NULL where a table of the line is no longer open in this session.
#' @noRd
withWorkflowLineTables <- function(manager, read) {
    snapshot <- manager$.context$snapshot
    view <- snapshot
    seen <- character()
    for (step in rev(workflowStoredLine(snapshot))) {
        state <- step$state
        if (state %in% seen) next
        seen <- c(seen, state)
        if (identical(snapshot$states[[state]]$entity_id, step$result_entity_id)) next
        reference <- describeSavedWorkflowEntity(manager$.context$store, step$result_entity_id)
        if (is.null(reference)) return(NULL)
        view$states[[state]] <- reference
        view$step_provenance[[state]] <- list(operation = step$operation, variant = step$variant,
            committed_at = step$committed_at, parameter_names = vapply(step$parameters, function(p) p$name, ""),
            values = stats::setNames(lapply(step$parameters, function(p) decodeWorkflowRecordValue(p$value)),
                vapply(step$parameters, function(p) p$name, "")))
    }
    if (identical(view, snapshot)) return(read())
    manager$.context$snapshot <- view
    on.exit(manager$.context$snapshot <- snapshot)
    read()
}

#' Without a stored line: whether a name holds a table saved after `than`'s, so it belongs to another run and did not make
#' `than`'s table. Lipidomics, metabolomics and transcriptomics only.
#' @noRd
workflowNewerTable <- function(manager, state, than = manager$current_state) {
    snapshot <- manager$.context$snapshot
    is.null(workflowStoredLine(snapshot)) && isTRUE(snapshot$workflow_type %in% toupper(omicsWorkflowTypes())) &&
        isTRUE(workflowStateCommittedAt(snapshot, state) > workflowStateCommittedAt(snapshot, than))
}

#' Plain values only, as the head holds them: a factor as its labels, a saved reference as its id.
#' @noRd
workflowPlainFacts <- function(value) {
    if (isSavedWorkflowReference(value)) return(value$entity_id)
    if (is.factor(value)) return(stats::setNames(as.character(value), names(value)))
    if (is.list(value)) return(lapply(value, workflowPlainFacts))
    if (is.object(value)) return(unclass(value))
    value
}

#' Keep with the table being committed the steps that made it (lipidomics, metabolomics, transcriptomics): the facts of
#' this press go to `snapshot$line_steps`, and the state's provenance entry lists the ids of the presses that made its
#' table, oldest first (`line`, `line_table`). A saved design starts a line, a Reset takes the line of the table it
#' brings back and adds no step. No line is written where the input's steps are not known; a failure to make the facts
#' never fails the step, which is then saved without a line (the record walks the state names, as before).
#' @param context The owner's context, its head still the one before this commit.
#' @param snapshot The head being written, with the new state, its sizes and its provenance.
#' @param state_name The committed state. @param record Its record.
#' @param source The saved reference the step read, when it is not the head.
#' @param again TRUE when the state is committed again with no step of its own: its own press is described anew.
#' @return `snapshot`.
#' @noRd
workflowAppendStoredLine <- function(context, snapshot, state_name, record, source = NULL, again = FALSE) {
    if (!isTRUE(snapshot$workflow_type %in% toupper(omicsWorkflowTypes()))) return(snapshot)
    before <- context$snapshot
    kept <- snapshot$step_provenance[[state_name]]
    snapshot$step_provenance[[state_name]][c("line", "line_table")] <- NULL
    tryCatch({
        reference <- snapshot$states[[state_name]]
        design <- grepl("_raw_data_s4$", state_name)
        parent <- character()
        if (again && !design) {
            parent <- utils::head(as.character(kept$line), -1L)
            if (!length(kept$line)) return(snapshot)
        } else if (!design) {
            name <- if (is.null(source)) before$current_state else
                Find(function(name) identical(before$states[[name]]$entity_id, source$entity_id), names(before$states))
            entry <- if (length(name) == 1L) before$step_provenance[[name]]
            parent <- as.character(entry$line)
            if (!length(parent) || !identical(entry$line_table, before$states[[name]]$entity_id) ||
                !all(parent %in% names(before$line_steps))) return(snapshot)
        }
        ids <- parent
        if (!grepl("_reset$", state_name)) {
            previous <- record$previous_state
            input <- if (length(parent)) before$line_steps[[parent[[length(parent)]]]]$result_entity_id else
                if (is.character(previous) && length(previous) == 1L && !is.na(previous)) snapshot$states[[previous]]$entity_id
            # The correlation selection names the samples it removed against the table it read.
            records <- list()
            if (grepl("_pearson_selection$", kept$operation)) {
                read <- source %||% before$states[[before$current_state]]
                records[[previous]] <- resolveWorkflowStateValue(context, read)
            }
            item <- workflowPlainFacts(workflowRecordStep(context, snapshot, state_name, record, records, input,
                readWorkflowShippedDefaults()))
            snapshot$line_steps[[reference$entity_id]] <- item
            ids <- c(parent, reference$entity_id)
        }
        snapshot$step_provenance[[state_name]]$line <- ids
        snapshot$step_provenance[[state_name]]$line_table <- reference$entity_id
        # Presses that no table lists any more are dropped, so the head does not grow with every run that was undone.
        listed <- unlist(lapply(snapshot$step_provenance, function(entry) entry$line), use.names = FALSE)
        snapshot$line_steps <- snapshot$line_steps[intersect(names(snapshot$line_steps), listed)]
        snapshot
    }, error = function(error) {
        logger::log_warn(logger::skip_formatter(paste0("The steps that made '", state_name, "' could not be kept with it: ",
            conditionMessage(error))))
        snapshot
    })
}

#' The head's line, walked parent by parent: `line` (oldest first), `unfound` (the record of a Reset whose source is no
#' longer held, else NULL), `resets` and `again` (TRUE where the walk ended because a source's name was saved again after
#' the state made from it). NULL for proteomics, whose history is its line.
#' @noRd
workflowLineWalk <- function(manager) {
    snapshot <- manager$.context$snapshot
    resets <- intersect(vapply(omicsDeclarationBindings(), function(binding) paste0(binding$prefix, "_reset"), character(1)),
        names(snapshot$states))
    if (!length(resets) && !isTRUE(snapshot$workflow_type %in% toupper(omicsWorkflowTypes()))) return(NULL)
    again <- FALSE
    line <- character()
    state <- snapshot$current_state
    seen <- character()
    unfound <- NULL
    while (is.character(state) && length(state) == 1L && !is.na(state) && !state %in% seen) {
        seen <- c(seen, state)
        if (state %in% resets) {
            source <- workflowResetSource(manager, state)
            if (is.null(source)) {
                unfound <- workflowLineRecord(manager, state)
                break
            }
            state <- source
            next
        }
        record <- workflowLineRecord(manager, state)
        if (is.null(record)) break
        line <- c(state, line)
        # A saved design starts from the imported table: what it was saved over did not make it.
        if (grepl("_raw_data_s4$", state)) break
        parent <- workflowParentState(manager, state, record)
        # A name committed again after this state holds another table: the walk cannot be followed through it.
        if (length(parent) == 1L && isTRUE(workflowStateCommittedAt(snapshot, parent) >
            workflowStateCommittedAt(snapshot, state))) {
            again <- !omicNormAdopted(manager, state)
            break
        }
        state <- parent
    }
    list(line = line, unfound = unfound, resets = resets, again = again)
}

#' The quality-control steps that may have made the table in use and are not listed: saved in this project since the
#' current design, and before a line that reaches neither the design nor a table adopted from a session file. Where the
#' line does reach one, an unlisted step was undone, unless the line's records were made from its table: a step pressed
#' again onto itself hides what was between from the walk. So does a "Finalize QC" saved onto itself: a step holding the
#' same data as it (one that removed no rows) may be what it copied. "Finalize QC" only copies and is not counted.
#' @return State names; none for a route whose history is its line, or for a table that keeps its steps.
#' @noRd
workflowLineUnrecorded <- function(manager) {
    # A table that keeps its steps names them all.
    if (!inherits(manager, "DIAStateAdapter") || !is.null(workflowStoredLine(manager$.context$snapshot))) return(character())
    walk <- workflowLineWalk(manager)
    if (is.null(walk)) return(character())
    snapshot <- manager$.context$snapshot
    steps <- c(unlist(lapply(c("lipidomics", "metabolomics", "transcriptomics"), function(omic) names(qcStepTitles(omic)))),
        paste0(vapply(omicsDeclarationBindings(), function(binding) binding$prefix, character(1)), "_samples_removed"))
    unlisted <- setdiff(intersect(steps, names(snapshot$states)), workflowLineHistory(manager))
    design <- grep("_raw_data_s4$", names(snapshot$states), value = TRUE)
    if (length(design)) {
        since <- max(vapply(design, function(state) workflowStateCommittedAt(snapshot, state), character(1)))
        unlisted <- Filter(function(state) !isTRUE(workflowStateCommittedAt(snapshot, state) < since), unlisted)
    }
    line <- walk$line
    if (!length(line) || !grepl("_raw_data_s4$", line[[1L]]) && !omicNormAdopted(manager, line[[1L]])) return(unlisted)
    if (omicNormAdopted(manager, line[[length(line)]])) return(character())
    made_from <- unlist(lapply(line, function(name) vapply(workflowLineRecord(manager, name)$data$dependencies,
        function(reference) as.character(reference$identity$parameters %||% NA_character_)[[1L]], "")))
    held <- function(state) workflowLineRecord(manager, state)$data$components
    copies <- Filter(function(state) grepl("_qc_complete$", state) &&
        identical(workflowLineRecord(manager, state)$previous_state, state), line)
    copied <- lapply(copies, held)
    same <- Filter(function(state) any(vapply(copied, identical, logical(1), held(state))), unlisted)
    union(intersect(unlisted, made_from), same)
}

#' Whether a normalisation step that made the table in use can no longer be identified: the walk stopped at a
#' normalisation state other than a run's first one, so its input, a normalisation's table, is no longer held under its
#' name. Stopping at a run's first state leaves out quality-control steps only.
#' @noRd
workflowLineUnknown <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter") || !is.null(workflowStoredLine(manager$.context$snapshot))) return(FALSE)
    walk <- workflowLineWalk(manager)
    if (is.null(walk) || !is.null(walk$unfound) || !length(walk$line) || !length(walk$resets) && !walk$again) return(FALSE)
    walk$line[[1L]] %in% unlist(lapply(omicsDeclarationBindings(), function(binding) omicNormStates(binding)[-1L]),
        use.names = FALSE)
}

#' The states outside the walked line that can be shown to belong to it (the walk ends early where a state's name holds a
#' newer table, or a Reset's source is no longer held): `initial`, and each state whose table one of `records` names among
#' what it was made from, in the order they were committed. Nothing else is listed.
#' @noRd
workflowLineShown <- function(manager, records, excluded) {
    snapshot <- manager$.context$snapshot
    made_from <- unlist(lapply(records, function(record) vapply(record$data$dependencies,
        function(reference) as.character(reference$entity_id %||% NA_character_), character(1))))
    names <- setdiff(names(snapshot$states), c(excluded, "initial"))
    names <- names[vapply(names, function(name) isTRUE(snapshot$states[[name]]$entity_id %in% made_from), logical(1))]
    at <- vapply(names, function(name) workflowStateCommittedAt(snapshot, name), character(1))
    c(intersect("initial", as.character(unlist(snapshot$state_history))), names[order(at, method = "radix")])
}

#' A state's record without its data payload, or NULL.
#' @noRd
workflowLineRecord <- function(manager, state) {
    reference <- manager$.context$snapshot$states[[state]]
    if (is.null(reference)) return(NULL)
    tryCatch(readComponentMetadata(manager, reference), saved_entity_unsupported = function(error) NULL)
}

#' When the step that made a state was committed (its provenance entry), or NA.
#' @noRd
workflowStateCommittedAt <- function(snapshot, state) {
    as.character(snapshot$step_provenance[[state]]$committed_at %||% NA_character_)
}

#' The state a state was made from: its record's `previous_state`. A state committed again onto itself (the DA
#' arguments, a second Skip) lost that name; its input is then the step of the history committed last before it, if it can
#' be shown to be its input, else NULL.
#' @noRd
workflowParentState <- function(manager, state, record) {
    if (!identical(record$previous_state, state)) return(record$previous_state)
    snapshot <- manager$.context$snapshot
    names <- setdiff(as.character(unlist(snapshot$state_history)), c(state, "initial"))
    at <- vapply(names, function(name) workflowStateCommittedAt(snapshot, name), character(1))
    own <- workflowStateCommittedAt(snapshot, state)
    earlier <- at[!is.na(at) & at < own]
    if (is.na(own) || !length(earlier)) return(NULL)
    name <- names(earlier)[[which.max(xtfrm(earlier))]]
    # It is taken only if the state was made from its table, or holds the same data (a copy), or names no source at all
    # (a project saved by an earlier version). "Finalize QC" copies its input with the input's "made from" list, which
    # does not name that input: only the same data counts for it.
    made_from <- unlist(lapply(record$data$dependencies, function(reference) reference$entity_id))
    if (!length(made_from) || !grepl("_qc_complete$", state) && isTRUE(snapshot$states[[name]]$entity_id %in% made_from) ||
        identical(workflowLineRecord(manager, name)$data$components, record$data$components)) name
}

#' The state a Reset brought back: the run's start, which holds the same data as the Reset. A normalisation state is never
#' a start; of the others, no later than the Reset, the one committed last (quality control ends on the same data twice).
#' @noRd
workflowResetSource <- function(manager, reset) {
    snapshot <- manager$.context$snapshot
    data <- workflowLineRecord(manager, reset)$data
    if (is.null(data)) return(NULL)
    normalised <- unlist(lapply(omicsDeclarationBindings(), omicNormStates), use.names = FALSE)
    names <- setdiff(names(snapshot$states), c(reset, "initial", normalised))
    names <- names[!grepl("_reset$", names)]
    at <- vapply(names, function(name) workflowStateCommittedAt(snapshot, name), character(1))
    until <- workflowStateCommittedAt(snapshot, reset)
    kept <- if (is.na(until)) seq_along(names) else which(is.na(at) | at <= until)
    names <- names[kept][order(at[kept], decreasing = TRUE, method = "radix")]
    for (name in names) if (identical(workflowLineRecord(manager, name)$data, data)) return(name)
    NULL
}

#' The state of the head's line a diagnostics entry belongs to, or NULL: the diagnostics of a step a Reset undid are not
#' those of the table. Diagnostics computed on the Reset state belong to the state it brought back.
#' @param entry The head's `ruv_diagnostics` entry (`source`, `reference`).
#' @noRd
workflowRuvDiagnosticsState <- function(manager, entry) {
    snapshot <- manager$.context$snapshot
    line <- workflowLineHistory(manager)
    # A table that keeps its steps: the diagnostics are of one of the presses that made it, whatever holds its name now.
    stored <- workflowStoredLine(snapshot)
    made <- vapply(stored, function(step) step$result_entity_id, "")
    at <- match(entry$source$entity_id, made)
    if (length(at) && !is.na(at)) return(stored[[at]]$state)
    for (state in names(snapshot$states)) {
        if (!identical(snapshot$states[[state]]$entity_id, entry$source$entity_id)) next
        reset <- isTRUE(grepl("_reset$", state))
        if (reset) state <- workflowResetSource(manager, state)
        if (!length(state) || !state %in% line) next
        if (!is.null(stored) && !(reset && snapshot$states[[state]]$entity_id %in% made)) next
        if (!workflowNewerTable(manager, state)) return(state)
    }
    NULL
}

#' Whether an export's source is a state of the head's history (KIT-264): compared by the state's entity, never by its name,
#' because a later run keeps the name `trx_ruvs` for a new entity. An export without a source entity is not current.
#' @noRd
workflowRecordExportIsCurrent <- function(snapshot, export) {
    entity <- export$source$entity_id
    if (is.null(entity)) return(FALSE)
    history <- as.character(unlist(snapshot$state_history))
    any(vapply(history, function(state) identical(snapshot$states[[state]]$entity_id, entity), logical(1)))
}

#' Whether the record being built shows RUV applied (KIT-274, VAL-318): its own last `trx_ruvs` step has `ruv_applied` TRUE
#' and a k above 0 (the report template's `no_ruv` rule; no state is read). A RUVIII export made when this is FALSE returns
#' the TMM logCPM unchanged and is not listed.
#' @param steps The record's steps, as `buildWorkflowAnalysisRecord` built them.
#' @noRd
workflowRecordTrxRuvApplied <- function(steps) {
    ruvs <- Filter(function(step) identical(step$operation, "trx_ruvs"), steps)
    if (!length(ruvs)) return(FALSE)
    outcomes <- ruvs[[length(ruvs)]]$outcomes
    isTRUE(outcomes$ruv_applied) && isTRUE(as.integer(outcomes$k) > 0L)
}

#' One accepted export of the head as a record analysis (KIT-095): its operation, source, parameters with their provenance,
#' product and the outcomes its omic binding records.
#' @noRd
workflowRecordExportAnalysis <- function(context, snapshot, export, shipped) {
    entry <- tryCatch(workflowOperationEntry(export$operation), error = function(e) NULL)
    binding <- Find(function(b) isTRUE(startsWith(export$operation, paste0(b$prefix, "_"))), omicsDeclarationBindings())
    source_state <- names(snapshot$states)[vapply(snapshot$states, function(reference)
        identical(reference$entity_id, export$source$entity_id), logical(1))]
    product <- stats::setNames(list(export$reference), paste0(export$operation, "_science"))
    list(operation = export$operation, source_state = if (length(source_state)) source_state[[1L]] else NA_character_,
        source_entity_id = export$source$entity_id %||% NA_character_, product_entity_id = export$reference$entity_id,
        parameters = lapply(names(export$parameters), function(name) list(name = name, source = "export",
            value = encodeWorkflowRecordValue(export$parameters[[name]]),
            provenance = workflowParameterProvenance(entry$defaults[[name]], export$parameters[[name]], shipped))),
        # KIT-062: the integration model's outcomes are its own (it has no omics binding).
        outcomes = if (identical(export$operation, INTEGRATION_MODEL_OPERATION)) integrationModelRecordOutcomes(context, export) else
            if (is.null(binding)) list() else binding$record_outcomes(binding, context, export$operation,
            list(data = list(products = product)), list()))
}

#' The multiple-testing method one proteomics contrast's `fdr_qvalue` column holds (GUI audit A112-03, F112-01)
#'
#' The proteomics kernels (limma and dpcDE, through `adjustProtDaResultTable`) fill `fdr_qvalue` from `qvalue()` and
#' fall back to Benjamini-Hochberg when it cannot be used; the contrast's saved record says so in `qvalue_warnings`.
#' The kernel does not record which of its three fallback conditions applied, so the reason lists them.
#' @param operation The manifest's producing operation.
#' @param result One contrast's saved record (`dia.contrast_reference.v1`).
#' @return `list(fdr_method)`, with `fdr_fallback_reason` after a fallback; NULL for another omic's operation, whose
#'   result entries are unchanged.
#' @noRd
workflowRecordDaFdrMethod <- function(operation, result, significance_method = "storey") {
    if (!identical(operation, "DA-contrast-output")) return(NULL)
    # KIT-325 (VAL-714): with Benjamini-Hochberg deciding (the default) the fallback changed no call, but the record keeps
    # it: for such a contrast the q-value column holds Benjamini-Hochberg values. DRAFT WORDING FOR THE OWNER.
    if (identical(significance_method, "bh")) {
        decided <- list(fdr_method = "BH_decides",
            fdr_decides = "Benjamini-Hochberg adjusted p-values decided significance; the Storey q-value is reported beside them.")
        if (length(result$qvalue_warnings)) decided$fdr_fallback_reason <- paste("For this contrast qvalue() could not be used,",
            "so the q-value column holds Benjamini-Hochberg adjusted p-values (the decision is unaffected).")
        return(decided)
    }
    if (!length(result$qvalue_warnings)) return(list(fdr_method = "qvalue"))
    list(fdr_method = "BH", fdr_fallback_reason = paste("qvalue() could not be used for this contrast (it failed, or",
        "fewer than 3 p-values were valid, or every p-value was 0 or 1); fdr_qvalue holds Benjamini-Hochberg adjusted",
        "p-values.", daQvalueFallbackSentence()))
}

#' One step of the analysis record, without its `order`: what the step of `state` did, from its record, its provenance
#' entry and its sizes. Called when the record is built, and when a step is committed, so that the step's facts are
#' kept with the tables it made (`workflowAppendStoredLine`).
#' @param context The owner's context. @param snapshot The head the step belongs to.
#' @param state The state name. @param record Its record. @param records The records by state name (the correlation
#'   step reads the one it was made from).
#' @param input The entity id of the table the step read, or NULL.
#' @param shipped The shipped defaults.
#' @return The step as a list.
#' @noRd
workflowRecordStep <- function(context, snapshot, state, record, records, input, shipped) {
    all_sections <- workflowAllSectionOperations() # KIT-047: the routes' own sections beside the shared map
    sections <- stats::setNames(names(all_sections), unname(all_sections))
    provenance <- snapshot$step_provenance[[state]] %||% list(operation = "legacy", variant = NA_character_, parameter_names = character())
    operation <- provenance$operation
    entry <- tryCatch(workflowOperationEntry(operation), error = function(e) NULL)
    args <- omicsAnalysisArgs(record$data$slots$args)
    config <- record$config
    section <- unname(sections[operation])
    if (!length(section) || is.na(section)) section <- NULL
    names_declared <- as.character(provenance$parameter_names %||% character())
    parameters <- list()
    if (length(names_declared))
        parameters <- workflowRecordDeclaredParameters(names_declared, entry, section, args, config, provenance$values, shipped)
    # KIT-038 (IM-01): fixed constants are listed for every registered step, declared parameters or not; only a
    # `legacy` step (no provenance) lists its recorded arguments whole.
    fixed <- provenance$fixed
    fixed_source <- "fixed"
    if (!length(fixed) && !is.null(entry$declaration$fixed)) {
        # The head entry predates the constant's declaration (a store written before KIT-038 declared the P14
        # backend); the kernel passed it then as now, so the registry's constant is listed with its source named.
        # KIT-187: a rule marker is never back-filled; its absence records the earlier rule.
        fixed <- entry$declaration$fixed[setdiff(names(entry$declaration$fixed), names(workflowReplayRuleMarkers))]
        fixed_source <- "registry"
    }
    for (name in names(fixed)) parameters[[length(parameters) + 1L]] <- list(name = name, source = fixed_source,
        value = encodeWorkflowRecordValue(fixed[[name]]), provenance = "fixed")
    if (identical(operation, "legacy") && !is.null(args)) {
        for (name in names(args)) parameters[[length(parameters) + 1L]] <- list(name = name, source = "args",
            value = encodeWorkflowRecordValue(args[[name]]), provenance = "unknown")
    }
    # A step adopted from a session file (or a very old store) holds no provenance: Duplicate Removal's method, and its
    # rule marker when it has one, are read from the step's saved settings, so that the report can name an earlier run.
    if (identical(operation, "legacy") && identical(state, "duplicates_removed")) {
        saved <- intersect(c("aggregation_method", "duplicate_removal_missing"), names(config))
        parameters <- c(lapply(saved, function(name) {
            marker <- name == "duplicate_removal_missing"
            list(name = name, source = if (marker) "fixed" else "config",
                value = encodeWorkflowRecordValue(config[[name]]), provenance = if (marker) "fixed" else "unknown")
        }), Filter(function(parameter) !parameter$name %in% saved, parameters))
    }
    parameters <- workflowRecordIntensityFilterEarlier(operation, parameters)
    parameters <- workflowRecordReplicateColumnEarlier(state, parameters, args, config)
    products <- lapply(unname(record$data$products %||% list()), function(product) {
        if (!isSavedWorkflowReference(product)) return(NULL)
        list(entity_id = product$entity_id, kind = product$kind,
            product_type = product$identity$selectors %||% NA_character_,
            identity_sha256 = digest::digest(product$identity, algo = "sha256"))
    })
    software <- snapshot$software_environments[[provenance$build %||% ""]]
    sizes <- snapshot$sizes[[state]]
    # KIT-027 audit PH-04: a `legacy` entry written by the reopen backfill carries the reopening build, defaults
    # and time; such a step is dated by its state record and its software is unknown.
    committed_at <- provenance$committed_at %||% NA_character_
    if (identical(operation, "legacy")) {
        stamped <- if (inherits(record$timestamp, "POSIXt")) format(record$timestamp, "%Y-%m-%dT%H:%M:%OS3%z") else NA_character_
        entry_time <- suppressWarnings(as.POSIXct(committed_at, format = "%Y-%m-%dT%H:%M:%OS%z"))
        # KIT-042 audit F-01: an `adopted` entry (written at ingest) is treated as a backfill: the step's software is unknown.
        backfilled <- isTRUE(provenance$backfilled) || isTRUE(provenance$adopted) || inherits(record$timestamp, "POSIXt") && !is.na(entry_time) &&
            abs(as.numeric(difftime(entry_time, record$timestamp, units = "secs"))) > 60
        if (!is.na(stamped)) committed_at <- stamped
        if (backfilled) { software <- NULL; provenance$source_commit <- NA_character_; provenance$defaults_sha256 <- NA_character_ }
    }
    preceded_by <- lapply(provenance$preceded_by %||% list(), function(previous) {
        previous_entry <- tryCatch(workflowOperationEntry(previous$operation), error = function(e) NULL)
        previous_section <- unname(sections[previous$operation])
        if (!length(previous_section) || is.na(previous_section)) previous_section <- NULL
        list(operation = previous$operation, variant = previous$variant %||% NA_character_,
            parameters = workflowRecordDeclaredParameters(as.character(previous$parameter_names %||% character()),
                previous_entry, previous_section, args, NULL, previous$values, shipped))
    })
    list(state = state, operation = operation, variant = provenance$variant %||% NA_character_,
        preceded_by = preceded_by,
        step_label = entry$step_label %||% state, committed_at = committed_at,
        seed = provenance$seed %||% NA_real_, result_entity_id = snapshot$states[[state]]$entity_id,
        input_entity_ids = if (is.null(input)) list() else list(input),
        software = list(version = software$version %||% NA_character_, sha = provenance$source_commit %||% NA_character_,
            build = provenance$build %||% NA_character_),
        defaults_sha256 = provenance$defaults_sha256 %||% NA_character_,
        dimensions = list(rows = sizes$rows %||% NA_integer_, columns = sizes$columns %||% NA_integer_),
        outcomes = workflowRecordCorrelationOutcomes(workflowRecordStepOutcomes(context, state, operation, record, sizes), operation, args,
            record, records, context),
        description = record$description %||% NA_character_,
        parameters = parameters, products = Filter(Negate(is.null), products),
        stored_as_object = isTRUE(record$legacy_object))
}

#' The DIA peptide Replicate Filter's design column, listed also for a step that did not list it: the recorded one,
#' else "replicates", the start value of the versions that did not record it.
#' @param state The state name. @param parameters The step's record parameters. @param args,config The state's.
#' @return The parameters.
#' @noRd
workflowRecordReplicateColumnEarlier <- function(state, parameters, args, config) {
    name <- "replicate_group_column"
    listed <- any(vapply(parameters, function(p) identical(p$name, name), logical(1)))
    if (!identical(state, "replicate_filtered") || listed) return(parameters)
    held <- args$removePeptidesWithOnlyOneReplicate[[name]] %||% config[[name]]
    c(parameters, list(list(name = name, source = if (is.null(held)) "registry" else "args",
        value = encodeWorkflowRecordValue(held %||% "replicates"), provenance = "unknown")))
}

#' Build the analysis record from head metadata (schema `multischolar.analysis_record.v1`).
#' @param manager On-disk DIA owner (`DIAStateAdapter`).
#' @param now Generation time.
#' @return The record as a list; no state assay is hydrated (`full_s4_reads` unchanged).
#' @noRd
buildWorkflowAnalysisRecord <- function(manager, now = Sys.time()) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the analysis record needs an on-disk DIA owner", class = "saved_entity_scope")
    context <- manager$.context
    snapshot <- context$snapshot
    # The steps kept with the table at the head, as each was committed; else the states that led to it (a Reset leaves
    # the steps it undid in the history).
    line <- workflowStoredLine(snapshot)
    if (is.null(line)) {
        history <- workflowLineHistory(manager)
        facts <- list()
    } else {
        initial <- intersect("initial", as.character(unlist(snapshot$state_history)))
        history <- c(initial, vapply(line, function(step) step$state, ""))
        facts <- c(vector("list", length(initial)), line)
    }
    # KIT-216 (VAL-175): the current enrichment product, kept outside the history, is the last step, as when it was the
    # last history step; its input is the table it was made from. Its build joins the software block's builds.
    product <- diaEnrichmentProduct(manager)
    if (!is.null(product) && !product$state %in% history) history <- c(history, product$state)
    shipped <- readWorkflowShippedDefaults()
    defaults_path <- system.file("config", "config.ini", package = "MultiScholaR")
    installed_defaults <- if (nzchar(defaults_path)) digest::digest(file = defaults_path, algo = "sha256") else NA_character_
    records <- lapply(stats::setNames(nm = unique(history)), function(state) {
        reference <- snapshot$states[[state]]
        if (is.null(reference)) return(NULL)
        # KIT-101 F-15: every declared class, so a result-class state (the proteomics `enrichment_completed`) is read too.
        tryCatch(readComponentMetadata(manager, reference), saved_entity_unsupported = function(e) {
            # The `initial` placeholder is a small record with no data; a state stored as a whole legacy object is
            # not hydrated here and is listed without its arguments.
            if (identical(state, "initial")) resolveWorkflowStateValue(context, reference) else list(legacy_object = TRUE)
        })
    })
    steps <- list()
    for (i in seq_along(history)) {
        # A stored line holds the facts of each press as it was committed: a state name may stand in it twice.
        if (i <= length(facts) && !is.null(facts[[i]])) {
            steps[[i]] <- c(list(order = i), facts[[i]])
            next
        }
        state <- history[[i]]
        record <- records[[state]]
        previous <- record$previous_state
        # F-4: a proteomics state committed again onto itself (the formula box, the DA arguments, a second correlation
        # Apply or Skip) names itself as its previous state; its input is the step before it in the history. Not when the
        # history holds both modes (as U-1), and never for lipidomics or metabolomics, whose self-reference KIT-254 reads.
        if (identical(previous, state) && i > 1L && snapshot$workflow_type %in% c("DIA", "DIA_LIMPA", "LFQ", "TMT") &&
            !all(c("normalized", "ruv_corrected") %in% history)) previous <- history[[i - 1L]]
        input <- if (is.character(previous) && length(previous) == 1L && !is.na(previous)) snapshot$states[[previous]]$entity_id else NULL
        # A step run after a Reset reads the table the Reset brought back.
        if (isTRUE(grepl("_reset$", previous)) && !is.null(source <- workflowResetSource(manager, previous)))
            input <- snapshot$states[[source]]$entity_id
        if (!is.null(product) && identical(state, product$state)) input <- product$source$entity_id
        steps[[i]] <- c(list(order = i), workflowRecordStep(context, snapshot, state, record, records, input, shipped))
    }
    # KIT-101 F-15: the design is the last assay state's; a result-class state after it (the enrichment) carries none.
    assay_history <- Filter(function(state) !isTRUE(records[[state]]$data$class %in% workflowDeclaredClassNames("result")), history)
    # A session loaded from an `.rds`: the RUV design its object records is a step of the record, after the loaded state,
    # while that state is the last assay state: an import or a processing step after the load is another analysis.
    for (binding in omicsDeclarationBindings()) {
        if (!identical(snapshot$workflow_type, toupper(binding$omic_type))) next
        for (i in rev(which(vapply(steps, function(step) identical(step$operation, "legacy"), logical(1))))) {
            if (!identical(history[[i]], assay_history[[length(assay_history)]])) next
            loaded <- omicsLoadedRuvStep(binding, records[[history[[i]]]], context)
            if (is.null(loaded)) next
            step <- utils::modifyList(steps[[i]], list(operation = loaded$operation, outcomes = loaded$outcomes,
                step_label = workflowOperationEntry(loaded$operation)$step_label %||% steps[[i]]$step_label))
            step$parameters <- step$products <- step$preceded_by <- list()
            steps <- append(steps, list(step), after = i)
            steps <- lapply(seq_along(steps), function(order) utils::modifyList(steps[[order]], list(order = order)))
            break
        }
    }
    last <- if (length(assay_history)) records[[assay_history[[length(assay_history)]]]] else NULL
    design <- NULL
    if (!is.null(last$data$components$design_matrix)) {
        rows <- materializeWorkflowTable(context, last$data$components$design_matrix)
        slots <- last$data$slots
        design <- list(entity_id = last$data$components$design_matrix$entity_id, sample_id = slots$sample_id %||% NA_character_,
            group_id = slots$group_id %||% NA_character_, technical_replicate_id = slots$technical_replicate_id %||% NA_character_,
            rows = rows)
        # VAL-1257: what the marked samples are left out of; no field without marks.
        left_out <- omicsExcludedRuns(as.data.frame(rows), slots$sample_id %||% "Run")
        if (length(left_out)) {
            design$left_out <- sprintf("Pooled or QC samples: %s. They are %s", paste(left_out, collapse = ", "),
                omicsLeftOutSentence(context$omic_type))
        }
    }
    # KIT-027 audit PH-02: the DA step commits no state of its own; its settings are the accepted result manifest's.
    analyses <- list()
    if (isSavedWorkflowReference(snapshot$da_results)) {
        manifest <- resolveWorkflowStateValue(context, snapshot$da_results)
        # KIT-031: the manifest's declaration names its producing operation and its long result table (the proteomics
        # contrast references and the lipidomics per-assay references alike); a manifest without a declared schema is
        # the proteomics one.
        output <- tryCatch(workflowOutputDeclaration(manifest$schema %||% "dia.da_results.v1"), error = function(e) NULL)
        da_operation <- output$operation %||% "DA-contrast-output"
        long_table <- output$long_table %||% "da_proteins_long"
        da_entry <- tryCatch(workflowOperationEntry(da_operation), error = function(e) NULL)
        source_state <- names(snapshot$states)[vapply(snapshot$states, function(reference)
            identical(reference$entity_id, manifest$source$entity_id), logical(1))]
        analyses$differential_abundance <- list(operation = da_operation,
            source_state = if (length(source_state)) source_state[[1L]] else NA_character_,
            source_entity_id = manifest$source$entity_id %||% NA_character_,
            parameters = lapply(names(manifest$parameters), function(name) list(name = name, source = "manifest",
                value = encodeWorkflowRecordValue(manifest$parameters[[name]]),
                provenance = workflowParameterProvenance(da_entry$defaults[[name]], manifest$parameters[[name]], shipped))),
            contrasts = lapply(seq_len(nrow(manifest$contrasts %||% data.frame())), function(j) as.list(manifest$contrasts[j, , drop = FALSE])),
            model = manifest$model,
            # KIT-076: a v2 manifest is keyed by contrast, one entry per contrast and assay; a v1 entry keeps its reading
            # (the omics v1 manifests put the assay names under `contrast`).
            results = if (identical(output$version, 2L)) unlist(lapply(names(manifest$results), function(name) {
                lapply(manifest$results[[name]]$assays, function(entry) c(list(contrast = name, assay = entry$assay,
                    entity_id = entry$tables[[long_table]]$entity_id %||% NA_character_, rows = entry$rows %||% NA_integer_),
                    # KIT-242 (outcome 7): the lipid and metabolite entries name the FDR method per comparison and assay, by
                    # proteomics' rule (`workflowRecordDaFdrMethod`), from the contrast's q-value fallbacks.
                    if (da_operation %in% c("lipid_da_contrast", "metab_da_contrast")) workflowRecordDaFdrMethod("DA-contrast-output",
                        list(qvalue_warnings = manifest$results[[name]]$qvalue_warnings[[entry$assay]]),
                        daSignificanceMethod(manifest$parameters$significance_method %||% "storey"))))
            }), recursive = FALSE, use.names = FALSE) else lapply(names(manifest$results), function(name) c(list(contrast = name,
                entity_id = manifest$results[[name]]$tables[[long_table]]$entity_id %||% NA_character_,
                rows = manifest$results[[name]]$rows %||% NA_integer_),
                workflowRecordDaFdrMethod(da_operation, manifest$results[[name]],
                    daSignificanceMethod(manifest$parameters$significance_method %||% "storey")))))
        # results fitted before a column of numbers was read as labels say so (page, reports and record)
        if (!identical(context$omic_type, "transcriptomics")) {
            fitted <- tryCatch(materializeWorkflowTable(context,
                records[[analyses$differential_abundance$source_state]]$data$components$design_matrix),
                error = function(e) NULL)
            earlier <- daEarlierNumberColumns(manifest$model, fitted,
                manifest$model$formula_used %||% manifest$parameters$formula_string)
            if (length(earlier)) analyses$differential_abundance$model <- c(manifest$model, earlier)
        }
        if (identical(output$version, 2L)) {
            analyses$differential_abundance$failures <- unlist(lapply(names(manifest$results), function(name) {
                errors <- manifest$results[[name]]$errors
                lapply(names(errors), function(assay) list(contrast = name, assay = assay, error = errors[[assay]]))
            }), recursive = FALSE, use.names = FALSE)
        }
    }
    # KIT-095: a product-only export accepted on the head after the DA (the transcriptomics RUVIII matrix) is listed as an
    # analysis with its parameters and the outcomes its binding records.
    # KIT-264 (VAL-286): an omic's export stays in the state head after a later normalisation, so it is listed only while its
    # source state is a state of the head's history (the test `workflowDaResultStatus` applies to the DA). The integration
    # model's export has its own inputs state and is listed as before.
    for (name in names(snapshot$exports)) {
        if (!identical(name, INTEGRATION_MODEL_OPERATION) && !workflowRecordExportIsCurrent(snapshot, snapshot$exports[[name]])) next
        # KIT-274 (VAL-318): a RUVIII export made when no RUV was applied (an earlier build accepted it) is not listed.
        if (identical(name, "trx_ruviii_export") && !workflowRecordTrxRuvApplied(steps)) next
        analyses[[name]] <- workflowRecordExportAnalysis(context, snapshot, snapshot$exports[[name]], shipped)
    }
    # KIT-142: an integration store's model analysis carries what the integration adds (inputs, the confirmed match, each
    # setting's status, the model's identity, the saved results, the claim limit); an omic's record is as before.
    if (identical(context$omic_type, "integration") && !is.null(analyses[[INTEGRATION_MODEL_OPERATION]])) {
        analyses[[INTEGRATION_MODEL_OPERATION]] <- integrationRecordAnalysis(manager, analyses[[INTEGRATION_MODEL_OPERATION]],
            snapshot$exports[[INTEGRATION_MODEL_OPERATION]])
    }
    inputs <- list()
    for (name in names(snapshot$file_dependencies)) {
        dependency <- snapshot$file_dependencies[[name]]
        # The commit also keys each execution input by its state's entity id; the role entry is listed once.
        if (grepl("_[0-9a-f]{16}$", name)) next
        inputs[[length(inputs) + 1L]] <- list(role = dependency$role %||% NA_character_,
            basename = dependency$name %||% if (!is.null(dependency$source)) basename(dependency$source) else NA_character_,
            bytes = dependency$bytes %||% NA_real_, sha256 = dependency$sha256 %||% NA_character_,
            entity_id = dependency$entity_id %||% NA_character_)
    }
    builds <- unique(vapply(steps, function(step) step$software$build %||% NA_character_, character(1)))
    builds <- builds[!is.na(builds)]
    current <- snapshot$software_environments[[if (length(builds)) builds[[length(builds)]] else ""]]
    # KIT-038 (IM-09): the numerical environment of the build that wrote the last step; an environment entry written
    # by an earlier build carries none of these fields and reads "not recorded".
    environment_field <- function(name) {
        value <- current[[name]]
        if (is.null(value)) "not recorded" else value
    }
    step_defaults <- unique(vapply(steps, function(step) step$defaults_sha256, character(1)))
    record <- list(schema = "multischolar.analysis_record.v1", generated_at = format(now, "%Y-%m-%dT%H:%M:%OS3%z"),
        # VAL-1206 APP-04: an integration store never sets a data-type workflow, so the state class's "LFQ" default is not
        # recorded for it; the record says it is an integration record (the field is read by nothing).
        workflow = if (identical(context$omic_type, "integration")) "integration" else snapshot$workflow_type %||% NA_character_,
        omic_type = context$omic_type %||% "proteomics", # KIT-070: the owner's omic (the replay's directories)
        store_identity = list(project_id = context$store$identity$project_id %||% NA_character_,
            workflow_id = context$store$identity$workflow_id %||% NA_character_),
        software = list(package = "MultiScholaR", version = current$version %||% NA_character_,
            sha = current$source_commit %||% NA_character_,
            build = if (length(builds)) builds[[length(builds)]] else NA_character_,
            r_version = current$r_version %||% NA_character_,
            platform = current$platform %||% NA_character_,
            blas = environment_field("blas"), lapack = environment_field("lapack"),
            omp_threads = environment_field("omp_threads"), blas_threads = environment_field("blas_threads"),
            duckdb_threads = environment_field("duckdb_threads"),
            os_release = environment_field("os_release"), locale = environment_field("locale"),
            packages = lapply(names(current$packages %||% list()), function(name)
                list(name = name, version = as.character(current$packages[[name]])))),
        defaults_sha256 = installed_defaults,
        defaults_changed = any(!is.na(step_defaults) & step_defaults != installed_defaults),
        inputs = inputs, design = design, steps = steps, analyses = analyses,
        external_resources = lapply(snapshot$external_resources %||% list(), function(resource)
            resource[c("service", "release", "release_kind", "query_date", "query_summary")]),
        limits = list(
            external_resources = "services queried inside a worker process are not recorded; the list covers queries made by the controlling process",
            legacy_steps = "a step saved before the app recorded how each step was run has the operation `legacy`, and its arguments are listed without saying where they came from"))
    # KIT-316: the RUV choice diagnostics computed for states of the history; a record without any has no such section.
    diagnostics <- workflowRecordRuvDiagnostics(manager, snapshot)
    if (length(diagnostics)) record$ruv_diagnostics <- diagnostics
    # KIT-302: the options and step counts of a PSM roll-up at import, present only for a store that had one (a record
    # without it is unchanged; never a NULL element, the record is written with null = "null").
    psm_rollup <- workflowRecordPsmRollup(manager)
    if (length(psm_rollup)) record$psm_rollup <- psm_rollup
    # KIT-409: the LFQ import choices as the reader applied them (FragPipe, MaxQuant); absent for any other import and
    # for a store written before this element, never a NULL element.
    import_options <- workflowRecordImportOptions(manager)
    if (length(import_options)) record$import_options <- import_options
    # VAL-1184 D4: the organism set on the import screen, only for a store that recorded one (never a NULL element).
    organism <- manager$.context$snapshot$organism
    if (length(organism)) record$organism <- organism
    # A quality-control step that is not listed may still have been applied: it is named here and read as not recorded.
    # The list is also there, empty, where the design is held but not listed: any other step was then not applied.
    unrecorded <- workflowLineUnrecorded(manager)
    if (length(unrecorded)) record$quality_control_note <- reportEarlierStepsNote()
    if (length(unrecorded) || !any(grepl("_raw_data_s4$", history)) && !is.null(workflowLineWalk(manager)) &&
        any(grepl("_raw_data_s4$", names(snapshot$states)))) {
        record$quality_control_unrecorded <- as.list(unrecorded)
    }
    record
}

#' VAL-1203: the sources an organism is recorded with.
#' @noRd
WORKFLOW_ORGANISM_SOURCES <- c("user", "fasta", "default")

#' VAL-1184 D4: record the organism of the import screen (UniProt taxon and name) on the head, so the analysis record
#' names it. A bus that holds no reference-state owner records nothing. An organism equal to the recorded one writes
#' nothing.
#' @param manager Current DIA owner; other owners are unchanged.
#' @param taxon_id,organism_name The taxon and the organism name; an unset value is not recorded.
#' @param publish When FALSE the head is only updated in memory, for a caller whose own head write follows at once (the
#'   import's: the input-file record), so the import adds no store entry.
#' @param source VAL-1203: where the organism came from, `user` (chosen or edited by the user), `fasta` (read from the
#'   FASTA) or `default` (the unchanged default); NULL or anything else records no source ("not recorded").
#' @return NULL invisibly.
#' @noRd
recordWorkflowOrganism <- function(manager, taxon_id, organism_name, publish = TRUE, source = NULL) {
    if (!usesDIAReferenceStates(manager)) return(invisible(NULL))
    organism <- list(taxon_id = if (length(taxon_id) == 1L && !is.na(taxon_id))
            format(taxon_id, scientific = FALSE, trim = TRUE),
        organism_name = if (length(organism_name) == 1L && !is.na(organism_name) && nzchar(organism_name)) as.character(organism_name))
    organism <- Filter(Negate(is.null), organism)
    if (length(organism) && length(source) == 1L && !is.na(source) && source %in% WORKFLOW_ORGANISM_SOURCES)
        organism$source <- as.character(source)
    if (!length(organism) || identical(organism, manager$.context$snapshot$organism)) return(invisible(NULL))
    snapshot <- manager$.context$snapshot
    snapshot$organism <- organism
    if (publish) publishDIAStateHead(manager$.context, snapshot) else manager$.context$snapshot <- snapshot
    invisible(NULL)
}

#' VAL-1184 D4: put back the organism a failed Save had changed (`kept` is the head's `organism` before it).
#' @param manager Current DIA owner.
#' @param kept The recorded organism (a list) or NULL.
#' @return NULL invisibly.
#' @noRd
restoreWorkflowOrganism <- function(manager, kept) {
    if (!usesDIAReferenceStates(manager) || identical(kept, manager$.context$snapshot$organism)) return(invisible(NULL))
    snapshot <- manager$.context$snapshot
    snapshot$organism <- kept
    publishDIAStateHead(manager$.context, snapshot)
    invisible(NULL)
}

#' The import options (quantity columns, contaminant and decoy filter) stored with the import, or NULL.
#' @param manager On-disk DIA owner.
#' @noRd
workflowRecordImportOptions <- function(manager) {
    if (is.null(manager$.context)) return(NULL)
    getDIAImportMetadata(manager)$import_summary$import_options
}

#' The PSM roll-up (options and step counts) stored with the import, or NULL when the import had none.
#' @param manager On-disk DIA owner.
#' @noRd
workflowRecordPsmRollup <- function(manager) {
    if (is.null(manager$.context)) return(NULL)
    getDIAImportMetadata(manager)$import_summary$psm_rollup
}

#' KIT-316: the record's section `ruv_diagnostics` (ticket section 7): per stage (`before`, `after`) and part (`cheap`,
#' `shuffle`) what `ruvDiagnosticsRecordSection` keeps of the product accepted on the head, with the name of the state
#' the values belong to. An entry whose state has left the history (a later normalisation, a changed design) is not
#' listed, by the rule of the exports (`workflowRecordExportIsCurrent`). It is no step's parameter and no analysis.
#' @return A list by stage and part; empty when the head holds no current entry.
#' @noRd
workflowRecordRuvDiagnostics <- function(manager, snapshot) {
    section <- list()
    for (stage in c("before", "after")) for (part in c("cheap", "shuffle")) {
        entry <- snapshot$ruv_diagnostics[[stage]][[part]]
        name <- if (!is.null(entry)) workflowRuvDiagnosticsState(manager, entry)
        if (is.null(name)) next
        product <- withWorkflowStateScope(manager, function() resolveWorkflowStateValue(manager$.context, entry$reference))
        kept <- ruvDiagnosticsRecordSection(product)
        kept$state_name <- name
        section[[stage]][[part]] <- kept
    }
    section
}

#' KIT-316: the control list the record's diagnostics read, for their replay. The section keeps the list's count and
#' hash only (KIT-312's masking rule), so the list is taken from the step of the record that holds it (a RUV step run
#' with supplied controls, or a quality filter that protected the listed features), by its hash. A record whose
#' diagnostics read a list that no step holds replays them without the list, and says so.
#' @return The list, or NULL.
#' @noRd
workflowReplayRuvControlList <- function(record) {
    wanted <- unique(unlist(lapply(record$ruv_diagnostics, function(stage) lapply(stage, function(part) part$control_list$sha256))))
    if (!length(wanted)) return(NULL)
    for (step in record$steps) {
        held <- workflowReplayParameters(step$parameters, c("ruv_control_ids", "protected_features"))
        for (ids in held) {
            ids <- as.character(unlist(ids))
            if (length(ids) && identical(trxControlListSha256(ids), wanted[[1L]])) return(ids)
        }
    }
    cli::cli_warn(paste("The record's RUV diagnostics read a control list that no step of the record holds; the replay",
        "computes them without the list."), class = "workflow_replay_ruv_diagnostics_list")
    NULL
}

#' KIT-316: the record's `ruv_diagnostics` section as rows, one per recorded value (the workbook's sheet).
#' @return A data frame (`stage`, `part`, `assay`, `diagnostic`, `field`, `value`), or NULL without the section.
#' @noRd
workflowRuvDiagnosticsRows <- function(record) {
    if (!length(record$ruv_diagnostics)) return(NULL)
    rows <- list()
    add <- function(stage, part, assay, diagnostic, values) {
        flat <- unlist(values)
        if (!length(flat)) return(invisible(NULL))
        rows[[length(rows) + 1L]] <<- data.frame(stage = stage, part = part, assay = assay, diagnostic = diagnostic,
            field = names(flat) %||% rep("", length(flat)), value = as.character(flat), stringsAsFactors = FALSE)
    }
    for (stage in names(record$ruv_diagnostics)) for (part in names(record$ruv_diagnostics[[stage]])) {
        entry <- record$ruv_diagnostics[[stage]][[part]]
        add(stage, part, NA_character_, NA_character_, entry[setdiff(names(entry), "assays")])
        for (assay in names(entry$assays)) for (diagnostic in names(entry$assays[[assay]])) {
            add(stage, part, assay, diagnostic, entry$assays[[assay]][[diagnostic]])
        }
    }
    do.call(rbind, rows)
}

#' KIT-316: regenerate the record's `ruv_diagnostics` section on the replayed states (ticket section 7): each recorded
#' stage and part is computed again on the state of the recorded name by the omic's action, with the recorded request
#' (`requested`, and the control list of the replayed design step), without the automatic deadline; a recorded timeout
#' stays that status. A record without the section replays as before.
#' @param control_ids The design's control list as the replay holds it, or NULL.
#' @noRd
replayWorkflowRuvDiagnostics <- function(manager, record, control_ids = NULL) {
    omic_type <- record$omic_type %||% "proteomics"
    binding <- omicsDeclarationBindings()[[omic_type]]
    operation <- if (is.null(binding)) "normalization-ruv-diagnostics" else paste0(binding$prefix, "_ruv_diagnostics")
    handler <- get(workflowOperationEntry(operation)$handler, mode = "function")
    for (stage in names(record$ruv_diagnostics)) for (part in names(record$ruv_diagnostics[[stage]])) {
        recorded <- record$ruv_diagnostics[[stage]][[part]]
        statuses <- unlist(lapply(recorded$assays, function(assay) lapply(assay[intersect(c("d3", "d3_batch", "d4"), names(assay))],
            function(d) if (identical(d$status, "timed_out")) d$seconds)))
        offset <- unlist(recorded$scale$offset)
        parameters <- list(stage = stage, part = part, requested = isTRUE(unlist(recorded$requested)), control_ids = control_ids,
            offset = if (length(offset) && is.finite(offset)) offset else 0, state = unlist(recorded$state_name),
            no_deadline = TRUE, recorded_timeout = if (length(statuses)) as.numeric(statuses[[1L]]))
        display <- withWorkflowStateScope(manager, function() handler(manager, list(operation = operation,
            parameters = parameters, input_references = list(state = getWorkflowStateReference(manager))), NULL)$display)
        if (!is.null(display$message)) {
            cli::cli_abort("the record's RUV diagnostics ({stage}, {part}) could not be computed again: {display$message}",
                class = "workflow_replay_invalid")
        }
        acceptRuvDiagnosticsProduct(manager, display)
    }
    invisible(NULL)
}

#' Write the analysis record as JSON. Doubles are written with 17 significant digits so every value restores
#' exactly.
#' @param manager On-disk DIA owner.
#' @param path Output file.
#' @return The path, invisibly.
#' @noRd
writeWorkflowAnalysisRecord <- function(manager, path, now = Sys.time()) {
    record <- buildWorkflowAnalysisRecord(manager, now)
    jsonlite::write_json(record, path, auto_unbox = TRUE, digits = I(17), null = "null", na = "null", pretty = TRUE)
    invisible(path)
}

#' Check an analysis record's fields and types, and report what is incomplete without failing.
#' @param record Record list, as built or as read with `jsonlite::read_json(simplifyVector = FALSE)`.
#' @return `list(valid, errors, incomplete)`: `valid` is FALSE only for a malformed record; legacy steps, steps
#'   with a missing declared parameter, absent inputs and the external-resources limit are listed in `incomplete`.
#' @noRd
validateWorkflowAnalysisRecord <- function(record) {
    errors <- character()
    incomplete <- character()
    need <- function(condition, message) if (!isTRUE(condition)) errors <<- c(errors, message)
    scalar <- function(x) (is.character(x) || is.numeric(x) || is.logical(x)) && length(x) == 1L
    # KIT-038 (IM-03): the vocabulary is closed; `no_default` is read as the KIT-027 spelling of `no_shipped_default`.
    provenance_known <- function(x) is.character(x) && length(x) == 1L &&
        x %in% c(workflowRecordProvenanceValues, names(workflowRecordProvenanceAliases))
    need(is.list(record), "record is not a list")
    if (!is.list(record)) return(list(valid = FALSE, errors = errors, incomplete = incomplete))
    need(identical(record$schema, "multischolar.analysis_record.v1"), "schema")
    need(scalar(record$generated_at), "generated_at")
    need(is.list(record$store_identity) && scalar(record$store_identity$project_id), "store_identity")
    need(is.list(record$software) && scalar(record$software$package), "software")
    need(is.list(record$inputs), "inputs")
    need(is.list(record$steps), "steps")
    need(is.list(record$external_resources), "external_resources")
    need(is.list(record$limits) && scalar(record$limits$external_resources), "limits")
    for (step in record$steps) {
        need(is.list(step) && is.numeric(step$order) && scalar(step$state) && scalar(step$operation) &&
            scalar(step$step_label) && nzchar(step$step_label) && is.list(step$parameters) && is.list(step$products),
            paste0("step ", step$state %||% "?"))
        if (identical(step$operation, "legacy")) incomplete <- c(incomplete, paste0("legacy step: ", step$state))
        if (isTRUE(step$stored_as_object)) incomplete <- c(incomplete, paste0("state stored as a whole object, arguments not read: ", step$state))
        for (parameter in step$parameters) {
            need(is.list(parameter) && scalar(parameter$name) && scalar(parameter$source) && scalar(parameter$provenance),
                paste0("parameter in ", step$state))
            need(provenance_known(parameter$provenance), paste0("provenance vocabulary in ", step$state, "/", parameter$name %||% "?"))
            if (identical(parameter$source, "missing"))
                incomplete <- c(incomplete, paste0("declared parameter not recorded: ", step$state, "/", parameter$name))
        }
        for (previous in step$preceded_by %||% list()) for (parameter in previous$parameters %||% list())
            need(provenance_known(parameter$provenance), paste0("provenance vocabulary in ", step$state, " (preceded_by)"))
    }
    for (analysis in record$analyses %||% list()) for (parameter in analysis$parameters %||% list())
        need(provenance_known(parameter$provenance), "provenance vocabulary in analyses")
    if (!length(record$inputs)) incomplete <- c(incomplete, "no inputs recorded")
    incomplete <- c(incomplete, "external resources: controller-process queries only")
    list(valid = !length(errors), errors = errors, incomplete = incomplete)
}

#' Replay rule markers (KIT-187, VAL-71; KIT-190 adds two rows, `ruv_control_grouping` and `ruv_k_bound`; KIT-205,
#' VAL-129 (2), adds `enrichment_background`; KIT-202 adds `intensity_filter_samples`; KIT-214 adds `duplicate_resolution_samples`; KIT-224 adds `ruv_feature_levels`;
#' KIT-201 adds `treat_moderation`, which no declaration fixes: it is read from the DA model record by the DA's
#' replay, `workflowDaReplayRuleOptions`; G1-18 adds `enrichment_cutoff_sign`, which no declaration fixes either: a record
#' that holds a negative cutoff was made before, and the enrichment's replay reads that from the recorded values; KIT-217 adds `intensity_filter_missing`; KIT-258 adds `duplicate_resolution_rank`; KIT-255 adds `correlation_exclusion`; KIT-242 adds `normalisation_fallback`, `protein_normalisation_fallback`, `itsd_outcome` and `ruv_fallback`; KIT-280 adds `threshold_values_in_filter`): for
#' each marker that a step's declaration may fix, the option that selects the rule inside the package, its current
#' token (the declaration's fixed value) and its earlier token. A step lists the marker, with source `fixed`, only when
#' it was computed under the current rule: the record builder never back-fills it, `setWorkflowStepProvenance` omits it
#' while the option holds the earlier token (`workflowFixedInForce`), and the replay runs each step whose declaration
#' fixes it with the step's own rule (`workflowReplayRuleOptions`). The option is internal and set nowhere else.
#' @noRd
workflowReplayRuleMarkers <- list(
    # A batch, group or factor column that looks like numbers or dates is a label in the model ("labels"); differential
    # analyses recorded before took it as read ("as_read"). DA-level: read from the DA's model record.
    design_columns = list(option = "MultiScholaR.design_columns", current = "labels", earlier = "as_read"),
    # VAL-1258: a comparison the fitted model cannot estimate is refused ("refused"); analyses recorded before tested it
    # ("tested"). DA-level, in the DA's model record, written when a comparison was refused (a run that refused none gives
    # the same numbers under both rules).
    estimability = list(option = "MultiScholaR.estimability_rule", current = "refused", earlier = "tested"),
    # Owner decision of 29 Dec 2026: a comparison that uses a group of one biological sample is refused ("refused"); analyses
    # recorded before tested it ("tested"). DA-level, in the DA's model record, written as `estimability` is.
    one_sample_group = list(option = "MultiScholaR.one_sample_group_rule", current = "refused", earlier = "tested"),
    missing_value_comparison = list(option = "MultiScholaR.missing_filter_rule", current = "counts",
        earlier = "rounded_percentage"),
    # KIT-205: the enrichment background is each comparison's tested rows (`enrichmentTestedRows`); earlier, every row.
    enrichment_background = list(option = "MultiScholaR.enrichment_background", current = "tested",
        earlier = "all_rows"),
    # KIT-432 (VAL-1041, VAL-1043): the clusterProfiler route shows each comparison's annotated share, warns below 50
    # percent and refuses below 10 percent ("floors_50_10"); records made before replay without the rule ("none").
    enrichment_coverage = list(option = "MultiScholaR.enrichment_coverage", current = "floors_50_10", earlier = "none"),
    # G1-18: a negative fold-change cutoff is refused ("non_negative"); records made before could hold one ("signed").
    enrichment_cutoff_sign = list(option = "MultiScholaR.enrichment_cutoff_sign", current = "non_negative",
        earlier = "signed"),
    # KIT-202 (VAL-118 (1)): the lipid and metabolite intensity filter counts the design's samples ("design"); records
    # made before counted every numeric column of the assay ("numeric_columns").
    intensity_filter_samples = list(option = "MultiScholaR.intensity_filter_samples", current = "design",
        earlier = "numeric_columns"),
    # KIT-214 (VAL-173 (1)): lipid and metabolite duplicate resolution averages the design's samples ("design"); records
    # made before averaged every numeric column of the assay ("numeric_columns").
    duplicate_resolution_samples = list(option = "MultiScholaR.duplicate_resolution_samples", current = "design",
        earlier = "numeric_columns"),
    # KIT-224 (decision M8): the lipidomics and metabolomics legacy RUV-III-C correction keeps each feature's level
    # ("restored"); records made before kept the shift by a constant per feature ("shifted").
    ruv_feature_levels = list(option = "MultiScholaR.ruv_feature_levels", current = "restored", earlier = "shifted"),
    # KIT-201 (VAL-131, D3): TREAT takes the moderated test's trend and robust settings ("as_main_test"); a DA made before
    # used treat()'s own defaults, one prior variance without the robust step ("constant"). The DA is not a record step:
    # the token is written in the DA manifest's model record (`model$treat_moderation`) and read by the DA's replay.
    treat_moderation = list(option = "MultiScholaR.treat_moderation_rule", current = "as_main_test", earlier = "constant"),
    # KIT-445 (VAL-1102, K445P-02): transcriptomics limma-voom moderates the variances with eBayes(trend = TRUE, robust = TRUE)
    # ("trend_robust"); a DA made before used eBayes' defaults, trend and robust off ("defaults"). As `treat_moderation`, no
    # declaration fixes it: the token is written in the DA manifest's model record (`model$voom_moderation`) and read by the DA's replay.
    voom_moderation = list(option = "MultiScholaR.voom_moderation_rule", current = "trend_robust", earlier = "defaults"),
    # KIT-190 (VAL-82): lipidomics and metabolomics legacy RUV choose controls by the ANOVA on the grouping column
    # ("kept"); records made before chose the first rows ("dropped").
    ruv_control_grouping = list(option = "MultiScholaR.ruv_control_grouping", current = "kept", earlier = "dropped"),
    # KIT-190 (VAL-182, VAL-235): the legacy lipidomics and metabolomics Automatic k is bounded by the sample-size cap
    # ("sample_size"); records made before used the sweep's k unbounded ("none").
    ruv_k_bound = list(option = "MultiScholaR.ruv_k_bound", current = "sample_size", earlier = "none"),
    # KIT-217 (VAL-173 (2); owner 2026-11-25): the lipid and metabolite intensity filter counts present values per
    # group (default: 2 values in at least 1 group; pool groups not counted) and so removes a feature with no value
    # ("group_counts"); records made before did not count missing values ("not_counted").
    intensity_filter_missing = list(option = "MultiScholaR.intensity_filter_missing", current = "group_counts",
        earlier = "not_counted"),
    # KIT-258 (VAL-254, VAL-284): among the rows of one duplicated id, the most measured row (a value neither missing nor
    # zero), then the highest mean of its measured values ("measured_then_mean"); records made before ranked by the mean
    # of the non-missing values alone ("mean").
    duplicate_resolution_rank = list(option = "MultiScholaR.duplicate_resolution_rank", current = "measured_then_mean",
        earlier = "mean"),
    # KIT-255 (VAL-283, OD-2): the lipid and metabolomics sample-correlation filter judges each sample within each assay
    # ("within_assay": a sample below the threshold in one assay is set missing there and stays in the design); records
    # made before pooled the decision ("design_pooled": the column left only the assay where the sample failed, the design
    # lost the sample if it failed in any assay).
    correlation_exclusion = list(option = "MultiScholaR.correlation_exclusion", current = "within_assay",
        earlier = "design_pooled"),
    # KIT-242 (VAL-242 OD-1 (c), OD-4 (c)): lipid and metabolite between-sample normalisation leaves a sample with no value
    # out of the method and keeps it empty in that assay only, and stops on a method failure or a malformed assay
    # ("exclude"); records made before skipped such an assay with a warning ("warn").
    normalisation_fallback = list(option = "MultiScholaR.normalisation_fallback", current = "exclude", earlier = "warn"),
    # KIT-242 Part C: proteomics between-sample normalisation removes a sample with no value from the protein table, the
    # DPC EList and the design ("remove"); records made before kept it, so scale emptied the whole table ("keep").
    protein_normalisation_fallback = list(option = "MultiScholaR.protein_normalisation_fallback", current = "remove",
        earlier = "keep"),
    # KIT-242 (OD-4 (c)) and KIT-260 (VAL-276): one marker for both tickets' internal-standard fields. A step recorded with
    # it ("per_assay") writes the per-assay fields (KIT-260: the rows used, their identifier column and the rows matched
    # through the removed alternatives, in the ITSD product); a record made before replays with the earlier ITSD product
    # ("applied_flag": none of these fields), so that it replays exactly. Same name, option and tokens as KIT-242's row.
    itsd_outcome = list(option = "MultiScholaR.itsd_outcome", current = "per_assay", earlier = "applied_flag"),
    # Owner decision S-5 (VAL-1252): the lipid and metabolite internal-standard step searches the identifier column where
    # there is no annotation column ("annotation_then_id"); records made before did not apply it there ("annotation_only").
    itsd_search = list(option = "MultiScholaR.itsd_search", current = "annotation_then_id", earlier = "annotation_only"),
    # KIT-242 (VAL-242 OD-1 (c), Q6.1, Q6.2 (c), OD-4 (c); VAL-290): lipid and metabolite RUV (legacy and declared) leaves a
    # sample or feature with no value out of the search and the correction and puts it back as missing, keeps an assay
    # with no usable controls or no supported number of factors without RUV, and stops on a failed computation
    # ("by_cause"); records made before dropped an assay whose correction failed ("drop").
    ruv_fallback = list(option = "MultiScholaR.ruv_fallback", current = "by_cause", earlier = "drop"),
    # KIT-280 (VAL-354, VAL-365): the proteomics missing-value filter counts a value at or below the intensity threshold as
    # present, so that only an absent value is missing, as the differential analysis that follows uses such a value
    # ("present"), and the filter step marks the proteins kept with one (`low_intensity_groups`); records made before
    # counted such a value as missing and wrote no mark ("missing"). The row is the last one at the time of writing.
    threshold_values_in_filter = list(option = "MultiScholaR.missing_filter_threshold_rule", current = "present",
        earlier = "missing"),
    # G1-29 (VAL-1248): the protein replicate filter requires values in as many groups as the Protein Intensity Filter's
    # "Min Groups Required" ("intensity_filter"); records made before required 2 whatever it was ("two").
    replicate_filter_groups = list(option = "MultiScholaR.replicate_filter_groups", current = "intensity_filter",
        earlier = "two"),
    # G1-15 (VAL-1249): "sum" in the protein accession clean-up adds on the original scale and takes log2 again
    # ("linear"); records made before added the log2 values ("log2").
    accession_sum_scale = list(option = "MultiScholaR.accession_sum_scale", current = "linear", earlier = "log2"),
    # Protein Duplicate Removal keeps a sample with no value missing ("missing"); records made before hold what the method
    # gave for no value: -Inf with "max", Inf with "min", 0 with "sum" ("no_value_result").
    duplicate_removal_missing = list(option = "MultiScholaR.duplicate_removal_missing", current = "missing",
        earlier = "no_value_result"),
    # KIT-313 (VAL-550, VAL-554 O-5): the first-pass controls of the design first_pass_nulls are the features that changed
    # least, at most the declared share of them, and the joint check of the factors against the groups may refuse
    # ("least_changed_share"); records made before kept the 75 percent outside the 25 percent most significant and never
    # refused ("drop_top_25"). Listed by every RUV step's base declaration; the first-pass variant carries the parameters.
    ruv_first_pass_controls = list(option = "MultiScholaR.ruv_first_pass_controls", current = "least_changed_share",
        earlier = "drop_top_25"),
    # KIT-313 (VAL-554 O-1): transcriptomics estimates the first-pass factors by RUVs with the groups as replicate sets
    # ("ruvs_groups"); records made before used RUVg with the controls alone ("ruvg"). Transcriptomics only.
    ruv_first_pass_estimator = list(option = "MultiScholaR.ruv_first_pass_estimator", current = "ruvs_groups",
        earlier = "ruvg"),
    # KIT-312 (VAL-547, VAL-553): a RUV step under the design supplied_controls removes the listed controls from the
    # tables that go to the DA and to every other consumer, and refuses a protected list other than its own ("removed");
    # records made before tested them in transcriptomics and proteomics and checked nothing ("tested").
    ruv_supplied_controls = list(option = "MultiScholaR.ruv_supplied_controls", current = "removed", earlier = "tested"),
    # KIT-318 (VAL-597, VAL-600 (3)): the legacy transcriptomics RUV step estimates its factors on upper-quartile counts
    # ("upper_quartile", as the declared designs do); records made before estimated them on the raw filtered counts ("raw").
    # Listed by the `trx_ruvs` declaration, declared designs included; there is no outcome field. A step run on raw counts (the
    # request chose them, VAL-643) lists the marker with the value "raw", which replays as the earlier rule too.
    trx_ruv_estimation_counts = list(option = "MultiScholaR.trx_ruv_estimation", current = "upper_quartile", earlier = "raw"),
    # KIT-320 (VAL-651 (3)): a RUV step of a batch design without factors declares the exact per-comparison standard
    # error in the state ("exact_per_comparison"); records made before tested the batch alone with contrasts.fit
    # ("contrasts_fit"). Classic, limpa, lipidomics and metabolomics RUV steps (not transcriptomics: edgeR is exact).
    ruv_batch_se = list(option = "MultiScholaR.ruv_batch_se", current = "exact_per_comparison", earlier = "contrasts_fit"),
    # KIT-335 (VAL-822, A-19): the lipid and metabolite intensity filter keeps a feature when, in at least one counted
    # group, its share of values below the cutoff is under the proportion ("group_aware"); records made before took that
    # share over all the design's samples at once ("all_samples"), which removed a feature low in one group only.
    intensity_filter_share = list(option = "MultiScholaR.intensity_filter_share", current = "group_aware",
        earlier = "all_samples"),
    # KIT-434 (VAL-998, B1): declared technical replicates whose consensus correlation is at or below t = 0.05 are averaged per
    # biological unit and the unit means are tested; the token names the rule version and t. A DA made before used the
    # estimate as the block's correlation whatever it was ("always_blocked"). Written in the DA model record.
    replicate_averaging = list(option = "MultiScholaR.replicate_averaging_rule", current = "unit_average_le_0.05",
        earlier = "always_blocked"),
    # VAL-1262: a feature that does not vary at all does not enter the estimate of the correlation between technical
    # replicates ("varying_features_only"); a DA made before used every feature ("all_features"). Written in the DA model
    # record only when features were left out, and both rules compute the same where none is.
    replicate_estimate = list(option = "MultiScholaR.replicate_estimate_rule", current = "varying_features_only",
        earlier = "all_features"))

#' Whether TREAT takes the moderated test's trend and robust settings (KIT-201, VAL-131): TRUE under the current rule,
#' FALSE only while a DA recorded before the change replays (`workflowReplayRuleMarkers$treat_moderation`).
#' @return One logical.
#' @noRd
workflowTreatModerationCurrent <- function() {
    marker <- workflowReplayRuleMarkers$treat_moderation
    !identical(getOption(marker$option), marker$earlier)
}

#' The DA model record's marker field (KIT-201): `list(treat_moderation = "as_main_test")` under the current rule, an
#' empty list under the earlier one (a DA made before the change records none).
#' @return A list to append to a DA model record.
#' @noRd
workflowTreatModerationRecord <- function() {
    if (workflowTreatModerationCurrent()) list(treat_moderation = workflowReplayRuleMarkers$treat_moderation$current) else list()
}

#' Whether transcriptomics limma-voom moderates with trend and robust on (KIT-445, VAL-1102): TRUE under the current rule,
#' FALSE only while a DA recorded before the change replays (`workflowReplayRuleMarkers$voom_moderation`).
#' @return One logical.
#' @noRd
workflowVoomModerationCurrent <- function() {
    marker <- workflowReplayRuleMarkers$voom_moderation
    !identical(getOption(marker$option), marker$earlier)
}

#' The DA model record's marker field (KIT-445): `list(voom_moderation = "trend_robust")` under the current rule, an empty
#' list under the earlier one (a DA made before the change records none).
#' @return A list to append to a DA model record.
#' @noRd
workflowVoomModerationRecord <- function() {
    if (workflowVoomModerationCurrent()) list(voom_moderation = workflowReplayRuleMarkers$voom_moderation$current) else list()
}

#' Say a sentence about a replay once: one replay fits a model several times (each assay, the check before the fit).
#' @noRd
sayWorkflowReplayOnce <- function(text) {
    said <- getOption("MultiScholaR.replay_said")
    if (is.environment(said)) {
        if (!is.null(said[[text]])) return(invisible(NULL))
        said[[text]] <- TRUE
    }
    cli::cli_inform("{text}")
    invisible(NULL)
}

#' Say that a DA replayed under the earlier design-column rule, when that rule changes its model, and which samples with
#' no value in a column of the formula are not in that model (a new run stops and asks for the value).
#' @param binding The omic's declaration binding, or NULL for proteomics.
#' @noRd
sayWorkflowReplayDesignColumns <- function(manager, binding, formula) {
    design <- withWorkflowStateScope(manager, function() {
        reference <- getWorkflowStateReference(manager)
        if (is.null(binding)) readDIAExecutionComponents(manager, reference, fields = "design_matrix")@design_matrix else
            readWorkflowOmicsMetadata(binding, manager, reference)$design_matrix
    })
    # Transcriptomics has always read these columns as labels.
    columns <- if (identical(binding$omic_type, "transcriptomics")) character() else
        omicsDesignNumberLabelColumns(design, formula)
    if (length(columns)) sayWorkflowReplayOnce(cli::format_inline(paste("The differential analysis was replayed with the",
        "rule it was recorded under: the design column{?s} {.val {columns}} entered the model as numbers. A new run reads",
        "them as labels.")))
    used <- intersect(all.vars(stats::as.formula(formula)), names(design))
    assigned <- is.na(design$group) | design$group != ""
    for (column in used) {
        empty <- assigned & (is.na(design[[column]]) | !nzchar(trimws(as.character(design[[column]]))))
        samples <- as.character(design[[intersect(c("Run", "Sample", names(design)), names(design))[[1L]]]])[empty]
        if (length(samples)) sayWorkflowReplayOnce(cli::format_inline(paste("Replayed as recorded: {cli::qty(samples)}",
            "sample{?s} {.val {samples}} {?has/have} no value in {.val {column}} and {?is/are} not in the model.",
            "A new run stops and asks for the value.")))
    }
    invisible(columns)
}

#' The options a recorded DA replays under (KIT-201, D3; KIT-445): for each DA-level rule, the current one when its model
#' record names it, else the earlier.
#' @param model The record's DA model (`record$analyses$differential_abundance$model`).
#' @return Named list for `withr::with_options()`.
#' @noRd
workflowDaReplayRuleOptions <- function(model) {
    options <- list()
    for (name in c("treat_moderation", "voom_moderation", "design_columns", "estimability", "one_sample_group")) {
        marker <- workflowReplayRuleMarkers[[name]]
        recorded <- unlist(model[[name]])
        options[[marker$option]] <- if (identical(as.character(recorded), marker$current)) marker$current else marker$earlier
    }
    # KIT-434: the replicate-averaging rule is read the same way from the model record's `replicate_averaging_rule`
    averaging <- workflowReplayRuleMarkers$replicate_averaging
    recorded_averaging <- unlist(model$replicate_averaging_rule)
    # KIT-434 (I434-04): a record with no token replays as made before; a token that is not this build's rule is refused, as the
    # decision it recorded cannot be remade
    if (length(recorded_averaging) && !as.character(recorded_averaging)[[1L]] %in% c(averaging$current, averaging$earlier)) {
        cli::cli_abort(c("the record's replicate-averaging rule {.val {as.character(recorded_averaging)[[1L]]}} is not one this version can replay",
            i = "this version replays {.val {averaging$current}} and records made before the rule"), class = "workflow_replay_invalid")
    }
    averaging_rule <- if (identical(as.character(recorded_averaging), averaging$current)) averaging$current else averaging$earlier
    # VAL-1262: the same for the features entering the replicate correlation (`replicate_estimate_rule`)
    estimate <- workflowReplayRuleMarkers$replicate_estimate
    recorded_estimate <- as.character(unlist(model$replicate_estimate_rule))
    if (length(recorded_estimate) && !recorded_estimate[[1L]] %in% c(estimate$current, estimate$earlier)) {
        cli::cli_abort(c("the record's replicate-estimate rule {.val {recorded_estimate[[1L]]}} is not one this version can replay",
            i = "this version replays {.val {estimate$current}} and records made before the rule"), class = "workflow_replay_invalid")
    }
    estimate_rule <- if (identical(recorded_estimate, estimate$current)) estimate$current else estimate$earlier
    c(options, stats::setNames(list(averaging_rule, estimate_rule), c(averaging$option, estimate$option)))
}

#' Whether features that do not vary stay out of the replicate correlation (VAL-1262): TRUE under the current rule, FALSE
#' only while a DA recorded before the change replays.
#' @return One logical.
#' @noRd
workflowReplicateEstimateCurrent <- function() {
    marker <- workflowReplayRuleMarkers$replicate_estimate
    !identical(getOption(marker$option), marker$earlier)
}

#' The DA model record's `replicate_estimate_rule` (VAL-1262): the current token when a fit left features out, else NULL.
#' @param records The model record's `replicate_averaging`.
#' @noRd
workflowReplicateEstimateRule <- function(records) {
    if (length(daReplicateLeftOutCounts(records))) workflowReplayRuleMarkers$replicate_estimate$current
}

#' What a base-fit identity adds under VAL-1262: the rule's token when it would leave features of these data out, so a fit
#' made with every feature is not served; NULL otherwise, which keeps the identity as it was.
#' @param data Feature-by-sample matrix. @param design The model matrix of its columns.
#' @noRd
workflowReplicateEstimateToken <- function(data, design) {
    if (workflowReplicateEstimateCurrent() && !all(replicateCorrelationRows(data, design)))
        workflowReplayRuleMarkers$replicate_estimate$current
}

#' The replicate decision of a replayed DA against the recorded one (KIT-434, I434-04): the record names, per fit (proteomics) or per
#' assay, whether the replicates were averaged; a replay that decides otherwise (an estimate on the other side of t) is refused.
#' @param recorded,replayed The model records' `replicate_averaging` (one record, or one per assay).
#' @return The replayed record, invisibly.
#' @noRd
assertReplayedReplicateDecision <- function(recorded, replayed) {
    flag <- function(entry) {
        if (is.list(entry)) entry[["replicates_averaged", exact = TRUE]] else if ("replicates_averaged" %in% names(entry)) entry[["replicates_averaged"]]
    }
    decided <- function(x) {
        if (is.null(x) || !length(x)) return(NULL)
        if (!is.null(flag(x))) return(c(fit = isTRUE(as.logical(unlist(flag(x))))))
        if (!is.list(x)) return(NULL)
        found <- Filter(Negate(is.null), lapply(x, flag))
        if (!length(found)) return(NULL) # no decision in the record: nothing to compare
        vapply(found, function(value) isTRUE(as.logical(unlist(value))), logical(1))
    }
    before <- decided(recorded)
    if (is.null(before)) return(invisible(replayed))
    after <- decided(replayed)
    if (is.null(after)) return(invisible(replayed)) # a replay that carries no decision is not a different one
    if (!identical(before, after[names(before)]) || length(setdiff(names(after), names(before)))) {
        cli::cli_abort(c("the replayed analysis decided the technical replicates differently from the record",
            i = "recorded averaged: {.val {unname(before)}}; replayed: {.val {unname(after)}}"), class = "workflow_replay_invalid")
    }
    invisible(replayed)
}

#' Whether declared technical replicates are averaged when their consensus correlation is at or below t (KIT-434, B1): TRUE
#' under the current rule, FALSE only while a DA recorded before the change replays (the estimate is then always used).
#' @return One logical.
#' @noRd
workflowReplicateAveragingCurrent <- function() {
    marker <- workflowReplayRuleMarkers$replicate_averaging
    !identical(getOption(marker$option), marker$earlier)
}

#' The DA model record's rule field (KIT-434): the current token as a list to append, or an empty list under the earlier rule (a DA made before records none).
#' @noRd
workflowReplicateAveragingRuleField <- function() {
    if (workflowReplicateAveragingCurrent()) list(replicate_averaging_rule = workflowReplayRuleMarkers$replicate_averaging$current) else list()
}

#' The rule token the replicate decision ran under: written in the DA model record and named in the base-fit identities.
#' @noRd
workflowReplicateAveragingToken <- function() {
    marker <- workflowReplayRuleMarkers$replicate_averaging
    if (workflowReplicateAveragingCurrent()) marker$current else marker$earlier
}

#' The settings the lipid and metabolite intensity filter declares for its per-group count (KIT-217, SD-17): a step
#' made under the earlier rule (no marker `intensity_filter_missing`) lists them with the value "not applicable:
#' earlier rule" and a note, in place of any value (the earlier rule read neither), so they are neither missing nor
#' replayed.
#' @param operation The step's operation.
#' @param parameters The step's record parameters.
#' @return The parameters.
#' @noRd
workflowRecordIntensityFilterEarlier <- function(operation, parameters) {
    names <- switch(operation, lipid_intensity_filter = c("lipids_min_values_per_group", "lipids_min_groups"),
        metab_intensity_filter = c("metabolites_min_values_per_group", "metabolites_min_groups"), NULL)
    if (is.null(names) || identical(workflowReplayRule(list(parameters = parameters), "intensity_filter_missing"),
        workflowReplayRuleMarkers$intensity_filter_missing$current)) return(parameters)
    parameters <- Filter(function(parameter) identical(parameter$source, "fixed") || !isTRUE(parameter$name %in% names),
        parameters)
    c(parameters, lapply(names, function(name) list(name = name, source = "not_applicable",
        value = encodeWorkflowRecordValue("not applicable: earlier rule"), provenance = "unknown",
        note = paste("This step was run before the filter counted missing values per group. It is replayed with the rule",
            "it was run under, which had neither setting."))))
}

#' The rule a recorded step was made with (KIT-187): the marker's current token when the step lists the marker with
#' source `fixed` and that value; its earlier token otherwise (no entry, or an entry of source `registry`).
#' @param step One step of an analysis record.
#' @param marker A name of `workflowReplayRuleMarkers`.
#' @return The token.
#' @noRd
workflowReplayRule <- function(step, marker) {
    spec <- workflowReplayRuleMarkers[[marker]]
    for (parameter in step$parameters %||% list()) {
        if (identical(parameter$name, marker) && identical(parameter$source, "fixed") &&
            identical(decodeWorkflowRecordValue(parameter$value), spec$current)) return(spec$current)
    }
    spec$earlier
}

#' The options a step replays under (KIT-187): one per rule marker its declaration fixes, set to the step's own rule.
#' @param step One step of an analysis record.
#' @param declaration The step's registered declaration.
#' @return Named list for `withr::with_options()` (empty when the declaration fixes no marker).
#' @noRd
workflowReplayRuleOptions <- function(step, declaration) {
    options <- list()
    for (marker in intersect(names(declaration$fixed), names(workflowReplayRuleMarkers)))
        options[[workflowReplayRuleMarkers[[marker]]$option]] <- workflowReplayRule(step, marker)
    # KIT-313: a step recorded under the current first-pass rule replays with the check's bounds it recorded
    if ("ruv_first_pass_controls" %in% names(declaration$fixed) && identical(workflowReplayRule(step, "ruv_first_pass_controls"),
        workflowReplayRuleMarkers$ruv_first_pass_controls$current)) {
        recorded <- ruvFirstPassRecordedCheck(step)
        if (!is.null(recorded)) options[["MultiScholaR.ruv_first_pass_recorded_check"]] <- recorded else if (ruvFirstPassStepCurrent(step))
            rlang::abort(sprintf("the recorded step %s ran the current first-pass rule but holds no check bounds; it is not replayed against the current limits table",
                step$operation %||% "(unnamed)"), class = "ruv_first_pass_recorded_bounds_missing")
    }
    options
}

#' A declaration's fixed constants as a step computed now records them (KIT-187): a rule marker whose option holds
#' its earlier token is omitted, and NULL is returned when nothing is left.
#' @param fixed Named list of fixed constants, or NULL.
#' @return The constants to record.
#' @noRd
workflowFixedInForce <- function(fixed) {
    markers <- intersect(names(fixed), names(workflowReplayRuleMarkers))
    earlier <- Filter(function(marker) identical(getOption(workflowReplayRuleMarkers[[marker]]$option),
        workflowReplayRuleMarkers[[marker]]$earlier), markers)
    if (!length(earlier)) return(fixed)
    fixed <- fixed[setdiff(names(fixed), earlier)]
    if (length(fixed)) fixed else NULL
}

#' Decode a record step's parameters into the named list the operation receives: declared names only (a step
#' without declared parameters lists its arguments, which are not request parameters), fixed constants excluded.
#' @noRd
workflowReplayParameters <- function(parameters, declared) {
    out <- list()
    for (parameter in parameters) {
        # KIT-217: a setting shown as not applicable to a step made before (`workflowRecordIntensityFilterEarlier`).
        if (identical(parameter$source, "fixed") || identical(parameter$source, "not_applicable") ||
            !parameter$name %in% declared) next
        out[parameter$name] <- list(decodeWorkflowRecordValue(parameter$value))
    }
    out
}

#' KIT-212 (VAL-172 (3)): a record's DA replays only when it was run on the record's final table: its `source_state` is
#' the state of one of the record's steps (a precondition state the replay store holds, or a replayed step), and, after
#' the steps are replayed, that state holds the replayed head's table (`workflowDaTablesDiffer`). Refused otherwise
#' (`workflow_replay_invalid`): replaying it would test another table than the one recorded.
#' @param manager The replay's owner, after the steps.
#' @param da The record's `analyses$differential_abundance`.
#' @param steps The record's steps.
#' @noRd
assertWorkflowReplayDaSource <- function(manager, da, steps) {
    text <- paste("This record's differential analysis was run on a table other than the record's final table, so a replay",
        "would test a different table. Open the session, run the differential analysis on the final table, save, and replay",
        "the new record.")
    source_state <- da$source_state
    states <- vapply(steps, function(step) as.character(step$state %||% NA_character_), character(1))
    if (!is.character(source_state) || length(source_state) != 1L || is.na(source_state) || !source_state %in% states) {
        rlang::abort(text, class = "workflow_replay_invalid")
    }
    differ <- withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager, source_state)
        is.null(source) || workflowDaTablesDiffer(manager, source, workflowDaTableState(manager))
    })
    if (differ) rlang::abort(text, class = "workflow_replay_invalid")
    invisible(TRUE)
}

#' Replay an analysis record (KIT-028): the record alone, with hash-checked inputs, re-executes the analysis.
#'
#' The import and the GUI-built design are not registry operations: they are preconditions, verified (the
#' store holds exactly those states, with the record's entity ids) and never re-executed. Every later step
#' runs in process in `state_history` order with its recorded operation, variant and parameters: a worker
#' declaration through its registry handler and the controller's completion, a peptide step's progress
#' advanced as the GUI's display does; normalisation and correlation through `runSavedOperation` and the commit
#' their reference wrappers make; DA through `runDIAReferenceDaAnalysis` with the recorded settings and
#' contrasts (publication deferred). The store must hold nothing else, so no step can reuse a saved result.
#' @param record Analysis record (as built, or read with `jsonlite::read_json(simplifyVector = FALSE)`).
#' @param project_root Store root of the prepared project (the directory holding `.workflow-entities`).
#' @param inputs Named character vector, record input role to the file to check (`diann_report`, `fasta`, ...).
#' @param paths Experiment paths of the prepared project.
#' @param scratch Directory for request and publication scratch.
#' @param on_step Optional `function(step, manager)` called after each replayed step.
#' @return `list(states, project_root)` after closing the owner, with `design_statement` (KIT-222) when the record's design
#'   analysed runs of two biological samples as one.
#' @noRd
replayWorkflowAnalysisRecord <- function(record, project_root, inputs, paths, scratch, worker_cap = 12 * 1024^3,
    on_step = NULL) {
    check <- validateWorkflowAnalysisRecord(record)
    if (!check$valid) cli::cli_abort(c("the analysis record is malformed", check$errors), class = "workflow_replay_invalid")
    # KIT-107 D5 (F-16): a recorded enrichment step replays after the DA, on the replayed DA's manifest.
    enrichment_steps <- Filter(function(step) identical(step$operation, "enrichment"), record$steps)
    if (length(enrichment_steps) && is.null(record$analyses$differential_abundance)) {
        cli::cli_abort("step {.val {enrichment_steps[[1L]]$state}} cannot be replayed without the record's differential abundance analysis",
            class = "workflow_replay_unsupported")
    }
    withr::local_options(MultiScholaR.replay_said = new.env(parent = emptyenv()))
    # Inputs first: a record whose files do not match the project is refused before any step runs.
    # KIT-031: an omics route records one `<input prefix><n>` role per imported assay file (`lipid_assay_<n>`,
    # `metab_assay_<n>`); KIT-094: the roles are the bindings' `design_input_prefix`.
    omics_roles <- sub("_$", "", vapply(omicsDeclarationBindings(), function(binding) binding$design_input_prefix, character(1)))
    omics_role_pattern <- paste0("^(", paste(omics_roles, collapse = "|"), ")(_|$)")
    for (input in record$inputs) {
        # KIT-062: the integration's inputs are the omics' manifests, one role `integration_input_<omic>` each.
        if (is.null(input$sha256) || is.na(input$sha256) || !(input$role %in% c("diann_report", "maxquant_report",
            "fragpipe_report", "pd_tmt_report", "spectronaut_report", "fasta", "design_file", "enrichment_go_annotation", omics_roles) ||
            grepl(omics_role_pattern, input$role) || startsWith(input$role, INTEGRATION_INPUT_ROLE_PREFIX))) next
        path <- if (input$role %in% names(inputs)) inputs[[input$role]] else NULL
        if (is.null(path) || !file.exists(path) || !identical(digest::digest(file = path, algo = "sha256"), input$sha256)) {
            cli::cli_abort("replay input {.val {input$role}} does not match the record's sha256", class = "workflow_replay_inputs")
        }
    }
    # KIT-222 (owner's OD-4, 2026-11-25): a record whose design analysed runs of two biological samples as one replays
    # as recorded; the consumers' refusal is replaced, inside this replay only, by a record of the collisions, and the
    # result states that its numbers are not valid estimates.
    key_collisions <- new.env(parent = emptyenv())
    withr::local_options(list(MultiScholaR.replicate_key_collisions = key_collisions))
    identity <- readSavedStoreIdentity(file.path(project_root, ".workflow-entities", "store.json"))
    manager <- newWorkflowStateOwner(newWorkflowEntityStore(project_root, identity$project_id, identity$workflow_id), reopen = TRUE)
    on.exit(closeWorkflowStateOwner(manager), add = TRUE)
    manager$.context$session_format <- "native_v1"
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- paths
    steps <- record$steps
    operations <- vapply(steps, function(step) step$operation, character(1))
    # KIT-062: the integration import is a precondition too (its state holds the inputs, checked above by sha256).
    preconditions <- seq_len(sum(cumprod(operations %in% c("import", "design_builder", INTEGRATION_IMPORT_OPERATION))))
    history <- unlist(manager$.context$snapshot$state_history)
    expected <- vapply(steps[preconditions], function(step) step$state, character(1))
    if (!length(preconditions) || !identical(history, expected) || !all(vapply(steps[preconditions], function(step)
        identical(manager$.context$snapshot$states[[step$state]]$entity_id, step$result_entity_id), logical(1)))) {
        cli::cli_abort("the replay store does not hold exactly the record's import and design states", class = "workflow_replay_precondition")
    }
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- manager
    workflow$qc_params <- list(peptide_qc = list())
    progress <- new.env(parent = emptyenv())
    omic_type <- record$omic_type %||% "proteomics" # KIT-070: a record made before the field is proteomics'
    directories <- setupDirectories(file.path(scratch, "progress"), omic_type)
    directories[[paste0(omic_type, "_dia_baseline_smoke")]] <- directories[[omic_type]]
    normalization_final <- NULL
    # KIT-279 (VAL-346, VAL-359): every normalisation reads the table before the first one, as the tab's runs do.
    normalization_source <- NULL
    for (step in steps[-preconditions]) {
        operation <- step$operation
        if (identical(operation, "enrichment")) next # KIT-107 D5: after the DA, below
        # KIT-248 (VAL-238, OD-1 (a), (a')): a proteomics correlation step recorded before the Skip recorded itself, as
        # the Apply it followed (`pearson-selection`) or as `legacy`, whose outcome says skipped (only the Skip writes
        # that on this state), replays as the skip it was. An earlier `legacy` step has already been refused by then.
        if (identical(omic_type, "proteomics") && identical(step$state, "correlation_filtered") &&
            operation %in% c("pearson-selection", "legacy") && isTRUE(unlist(step$outcomes$skipped))) operation <- "pearson-skip"
        entry <- if (operation %in% c("legacy", "import", "design_builder")) NULL else
            tryCatch(workflowOperationEntry(operation), error = function(e) NULL)
        if (is.null(entry)) cli::cli_abort("step {.val {step$state}} cannot be replayed: operation {.val {operation}}",
            class = "workflow_replay_unsupported")
        # KIT-129 sixth pass item 5: a new design's recorded request parameters replay with it (a legacy record names none).
        parameters <- workflowReplayParameters(step$parameters, union(entry$parameters, c(RUV_DESIGN_REQUEST_PARAMETERS, RUV_FIRST_PASS_PARAMETERS)))
        assertReplayRuvControlList(parameters, step)
        variant <- if (is.null(step$variant) || is.na(step$variant)) entry$default_variant else step$variant
        # KIT-187: a step whose declaration fixes a rule marker replays, for that step alone, with the rule it was made with.
        withr::with_options(workflowReplayRuleOptions(step, entry$declaration), withWorkflowStateScope(manager, function() {
            if (entry$compute %in% c("peptide", "protein")) {
                directory <- file.path(scratch, "requests", step$state)
                dir.create(directory, recursive = TRUE, showWarnings = FALSE)
                request <- list(operation = operation, input_references = list(state = getWorkflowStateReference(manager)),
                    parameters = parameters, worker_cap = worker_cap, directory = directory)
                value <- get(entry$handler, mode = "function")(manager, request, variant)
                value$operation <- operation
                # KIT-312: a quality filter recorded with supplied controls records them again (the list and its identity).
                names_recorded <- if (length(qcProtectedFeatures(parameters)) && operation %in% QC_PROTECTED_OPERATIONS)
                    union(entry$parameters, c(RUV_SUPPLIED_LIST_PARAMETERS, "protected_features")) else entry$parameters
                setWorkflowStepProvenance(manager, operation, variant, names_recorded, entry$declaration$fixed, values = parameters)
                # The controller's completion (`completeWorkflowAction`) on the replay's one workflow owner.
                workflow$filtering_progress <- progress$filtering_progress
                if (entry$completion == "protein") completeDIAProteinAction(workflow, value)
                else if (identical(value$section, "srlQvalueProteotypicPeptideClean")) finishDIAReferenceQvalueStep(workflow, value)
                else finishDIAReferencePeptideStep(workflow, value$checkpoint, value$state_name, value$description, value$config,
                    value$section, value$counts, observed_inclusion_absence = if (isTRUE(entry$inclusion_absence))
                        value$summary$inclusion_entries_absent_from_data else NULL)
                if (entry$completion == "peptide") {
                    # The GUI's display advances the session's filtering progress with the step's summary; the next
                    # step's progress product records it as prior progress.
                    record_now <- readWorkflowStateMetadata(manager)
                    product <- hydrateSavedWorkflowEntity(manager$.context$store, workflowPeptideProgressProduct(record_now$data))$value
                    grDevices::pdf(NULL)
                    device <- grDevices::dev.cur()
                    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
                    updateProteinFiltering(product$filteringSummary, entry$step_label, omic_type = "proteomics",
                        experiment_label = "dia_baseline_smoke", overwrite = TRUE, return_grid = FALSE,
                        project_dirs = directories, progress_owner = progress)
                }
            } else if (identical(operation, "normalization-ruv") && !is.null(parameters$ruv_design)) {
                # KIT-129 sixth pass item 5: a new design, as the tab runs and commits it (`computeDIAReferenceNormalization`,
                # `diaNormalizationCommit`): the saved declaration with the recorded list.
                normalization_source <<- normalization_source %||% getWorkflowStateReference(manager)
                run <- computeDIAReferenceNormalization(manager, normalization_source, parameters)
                commit <- diaNormalizationCommit(manager, parameters, run)
                if (!is.null(commit)) commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
                normalization_final <<- run$value$final
            } else if (identical(operation, "normalization-ruv")) {
                # As `runDIAReferenceNormalization` commits: the operation's final checkpoint with its product.
                normalization_source <<- normalization_source %||% getWorkflowStateReference(manager)
                run <- runSavedOperation(manager, diaNormalizationOperation(), normalization_source, parameters)
                saved <- run$value
                skipped <- identical(parameters$ruv_mode, "skip")
                final <- readWorkflowStateMetadata(manager, saved$final)$data
                config <- list(norm_method = parameters$norm_method, ruv_mode = parameters$ruv_mode,
                    ruv_k = saved$best_k, percentage_as_neg_ctrl = saved$percentage)
                if (skipped) config$ruv_applied <- FALSE
                final$products$normalization_science <- run$reference
                commitWorkflowReferenceState(manager, if (skipped) "normalized" else "ruv_corrected", final, config,
                    if (skipped) "Post-normalisation complete: RUV-III skipped by user" else
                        "Post-normalisation complete: RUV-III correction and missing value cleanup completed")
                normalization_final <<- saved$final
            } else if (identical(operation, "pearson-selection")) {
                # As `runDIAReferenceCorrelation` commits: pairs, then selection, on the normalisation's final checkpoint
                # (KIT-053: on the DIA_LIMPA route there is no normalisation checkpoint; the source is the head state).
                previous <- Filter(function(p) identical(p$operation, "pearson-pairs"), step$preceded_by %||% list())
                correlation_source <- normalization_final %||% getWorkflowStateReference(manager)
                if (!length(previous) || is.null(correlation_source))
                    cli::cli_abort("step {.val {step$state}} cannot be replayed without its pairs and normalisation", class = "workflow_replay_unsupported")
                pairs_parameters <- workflowReplayParameters(previous[[1L]]$parameters, workflowOperationEntry("pearson-pairs")$parameters)
                pairs <- runSavedOperation(manager, diaPearsonPairsOperation(), correlation_source, pairs_parameters)
                selection <- runSavedOperation(manager, diaPearsonSelectionOperation(), correlation_source,
                    list(pairs = pairs$reference$entity_id, threshold = parameters$threshold, correlations = pairs$value),
                    dependencies = list(pairs$reference))
                spec <- readWorkflowStateMetadata(manager, selection$value)$data
                commitWorkflowReferenceState(manager, "correlation_filtered", spec,
                    list(min_pearson_correlation_threshold = parameters$threshold), "Applied final sample correlation filter (chunk 28)")
            } else if (identical(operation, "pearson-skip")) {
                # KIT-248 (VAL-238): as the tab's Skip commits: the correlation's source, unfiltered (the normalisation's
                # final checkpoint; on the DIA_LIMPA route the head state), with the Skip's config, description and step
                # provenance.
                correlation_source <- normalization_final %||% getWorkflowStateReference(manager)
                spec <- readWorkflowStateMetadata(manager, correlation_source)$data
                clearWorkflowStepProvenance(manager)
                setWorkflowStepProvenance(manager, "pearson-skip", "whole", character(), fixed = list(skipped = TRUE))
                commitWorkflowReferenceState(manager, "correlation_filtered", spec,
                    list(min_pearson_correlation_threshold = 0, skipped = TRUE), "Skipped final sample correlation filter")
            } else if (identical(operation, "protein_ruv_covariates") && !is.null(parameters$ruv_control_rule)) {
                # KIT-129 sixth pass item 5: declared rules, as the tab runs and commits them (`computeDIAReferenceRuvCovariates`,
                # `diaRuvCovariatesCommit`).
                # KIT-276 (VAL-346's replay item, its limpa part): both RUV modes read the recorded pre-RUV table, as the tab does.
                run <- computeDIAReferenceRuvCovariates(manager, getWorkflowStateReference(manager, "correlation_filtered") %||% getWorkflowStateReference(manager), parameters)
                commit <- diaRuvCovariatesCommit(manager, parameters, run)
                if (!is.null(commit)) commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
            } else if (identical(operation, "protein_ruv_covariates")) {
                # KIT-053: as `runDIAReferenceRuvCovariates` commits on the DIA_LIMPA route. KIT-056: the mode is a
                # declared parameter; records written before it carry none and replay as covariates.
                parameters$ruv_mode <- parameters$ruv_mode %||% "covariates"
                run <- runSavedOperation(manager, diaRuvCovariatesOperation(), getWorkflowStateReference(manager, "correlation_filtered") %||% getWorkflowStateReference(manager), parameters)
                saved <- run$value
                correction <- identical(saved$ruv_mode %||% "covariates", "correction")
                final <- readWorkflowStateMetadata(manager, saved$final %||% saved$covariates)$data
                final$products$ruv_covariates_science <- run$reference
                config <- list(ruv_mode = saved$ruv_mode %||% "covariates", ruv_k = saved$best_k, percentage_as_neg_ctrl = saved$percentage,
                    control_count = saved$control_count, separation_score = saved$ruv_result$best_separation_score,
                    composite_score = saved$ruv_result$best_composite_score, max_acceptable_k = saved$ruv_result$max_acceptable_k,
                    replicate_structure = saved$replicate_structure, block_reason = saved$block_reason, replicate_blocks = saved$blocks,
                    ruv_grouping_variable = parameters$ruv_grouping_variable, ruv_applied = TRUE,
                    outcomes = list(k = saved$best_k, percentage_as_neg_ctrl = saved$percentage, control_count = saved$control_count,
                        separation_score = saved$ruv_result$best_separation_score, composite_score = saved$ruv_result$best_composite_score,
                        replicate_structure = saved$replicate_structure, block_reason = saved$block_reason, ruv_mode = saved$ruv_mode %||% "covariates"))
                commitWorkflowReferenceState(manager, if (correction) "ruv_corrected" else "ruv_covariates", final, config, if (correction)
                    sprintf("RUV-III correction applied to the quantified matrix and the DPC EList (k = %d; Y - W alpha); no W terms in the design", saved$best_k) else
                    sprintf("RUV-III factors appended to the design as covariates (W1..W%d); the quantified matrix unchanged", saved$best_k))
            } else if (!is.null(omicsDeclarationBindings()[[entry$omic_type %||% ""]])) {
                # KIT-031/032 (KIT-073: one branch): the omics declarations through the wrappers the modules call, with
                # the recorded values.
                replayWorkflowOmicsStep(omicsDeclarationBindings()[[entry$omic_type]], manager, step, parameters)
            } else {
                cli::cli_abort("step {.val {step$state}} cannot be replayed: operation {.val {operation}}", class = "workflow_replay_unsupported")
            }
        }))
        if (!identical(manager$current_state, step$state))
            cli::cli_abort("replayed step {.val {step$state}} ended in state {.val {manager$current_state}}", class = "workflow_replay_invalid")
        if (is.function(on_step)) on_step(step, manager)
    }
    da <- record$analyses$differential_abundance
    da_manifest <- NULL
    if (!is.null(da)) {
        assertWorkflowReplayDaSource(manager, da, steps)
        # KIT-201 (D3): the DA replays with the TREAT moderation it was made with (the earlier one when its model names none).
        treat_rule <- workflowDaReplayRuleOptions(da$model)
        settings <- list()
        for (parameter in da$parameters) settings[parameter$name] <- list(decodeWorkflowRecordValue(parameter$value))
        contrasts <- do.call(rbind, lapply(da$contrasts, function(row) as.data.frame(lapply(row, unlist), stringsAsFactors = FALSE)))
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getWorkflowStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        da_workflow <- new.env(parent = emptyenv())
        da_workflow$state_manager <- manager
        da_workflow$contrasts_tbl <- contrasts
        # KIT-076: a v1 record's operation too; either way the DA re-runs one declaration per contrast.
        omics_binding <- Find(function(b) isTRUE(da$operation %in% paste0(b$prefix, c("_da_output", "_da_contrast"))), omicsDeclarationBindings())
        if (!is.null(omics_binding)) {
            # KIT-031/032 (KIT-073: one branch): the omics DA from the record's settings and contrasts on the replayed head.
            # KIT-095: a binding that realises its formula from the head checks the record's against it first.
            # KIT-325 (VAL-714): a record that names no significance method was made when Storey's q-value decided
            omics_settings <- list(formula_string = settings$formula, da_q_val_thresh = settings$qvalue, treat_lfc_cutoff = settings$lfc,
                da_significance_method = daReplayMethod(settings$significance_method))
            # KIT-407 (F407-06): a record that names no test replays as the edgeR quasi-likelihood test
            if (isTRUE(omics_binding$test_choice)) omics_settings$da_test <- daReplayTest(settings$da_test)
            if (is.function(omics_binding$da_replay_check)) withWorkflowStateScope(manager, function() omics_binding$da_replay_check(manager, omics_settings))
            omics_replay <- withr::with_options(treat_rule, withWorkflowStateScope(manager, function() runWorkflowOmicsReferenceDaAnalysis(omics_binding,
                manager, getWorkflowStateReference(manager), omics_settings, contrasts)))
            assertReplayedReplicateDecision(da$model$replicate_averaging, omics_replay$manifest$model$replicate_averaging)
        } else {
            da_manifest <- withr::with_options(treat_rule, runDIAReferenceDaAnalysis(list(formula_string = settings$formula,
                da_q_val_thresh = settings$qvalue, treat_lfc_cutoff = settings$lfc,
                da_significance_method = daReplayMethod(settings$significance_method)), da_data, da_workflow, paths,
                contrasts = contrasts, publish = FALSE))
            assertReplayedReplicateDecision(da$model$replicate_averaging, da_manifest$model$replicate_averaging)
        }
        if (is.null(da$model$design_columns)) sayWorkflowReplayDesignColumns(manager, omics_binding, settings$formula)
        if (is.function(on_step)) on_step(list(state = manager$current_state, operation = da$operation %||% "DA-contrast-output"), manager)
        # KIT-107 D5 (F-16): each recorded enrichment step, on the manifest the DA just produced.
        for (step in enrichment_steps) {
            if (is.null(da_manifest))
                cli::cli_abort("step {.val {step$state}} cannot be replayed without a proteomics DA manifest", class = "workflow_replay_unsupported")
            # KIT-432: the values a step records beyond the declaration's list (the reference identifiers' three, KIT-167,
            # and the user's annotation file's three, B4) are read with the declaration's, so the replay receives and
            # checks them; the filter dropped them before.
            parameters <- workflowReplayParameters(step$parameters, c(workflowOperationEntry("enrichment")$parameters,
                referenceEnrichmentNames, userAnnotationEnrichmentNames))
            # KIT-205: the step replays with the background rule it was made with, as the loop's steps do above.
            withr::with_options(workflowReplayRuleOptions(step, workflowOperationEntry("enrichment")$declaration),
                withWorkflowStateScope(manager, function() replayWorkflowEnrichmentStep(manager, step, parameters,
                    da_manifest, contrasts, paths, scratch, recorded_resources = record$external_resources,
                    annotation_path = if ("enrichment_go_annotation" %in% names(inputs)) inputs[["enrichment_go_annotation"]])))
            # KIT-216 (VAL-175, P01): the enrichment is a product of the DA's table; the head stays that table. A record
            # saved before (the enrichment its last history step) and one saved after replay through this same check.
            if (!identical(getDIACurrentReference(manager)$entity_id, da_manifest$source$entity_id) ||
                is.null(diaEnrichmentProduct(manager)))
                cli::cli_abort("replayed step {.val {step$state}} left no current enrichment of the DA's table (head {.val {manager$current_state}})",
                    class = "workflow_replay_invalid")
            if (is.function(on_step)) on_step(step, manager)
        }
    }
    # KIT-095: the exports after the DA, through their binding's replay entry with the recorded parameters.
    export_skipped <- FALSE
    for (analysis in record$analyses[setdiff(names(record$analyses %||% list()), "differential_abundance")]) {
        # KIT-062: the integration model, on the replayed inputs state with the recorded parameters.
        if (identical(analysis$operation, INTEGRATION_MODEL_OPERATION)) {
            replayIntegrationModel(manager, analysis)
            if (is.function(on_step)) on_step(list(state = manager$current_state, operation = analysis$operation), manager)
            next
        }
        # KIT-274 (VAL-318, VAL-332): a RUVIII export is no longer made when the replayed head applied no RUV; it is skipped.
        if (identical(analysis$operation, "trx_ruviii_export") &&
            !is.null(withWorkflowStateScope(manager, function() trxRuvNotApplied(manager)))) {
            export_skipped <- TRUE
            next
        }
        binding <- Find(function(b) isTRUE(startsWith(analysis$operation, paste0(b$prefix, "_"))), omicsDeclarationBindings())
        entry <- tryCatch(workflowOperationEntry(analysis$operation), error = function(e) NULL)
        if (is.null(binding) || is.null(entry)) cli::cli_abort("analysis {.val {analysis$operation}} cannot be replayed", class = "workflow_replay_unsupported")
        parameters <- workflowReplayParameters(analysis$parameters, entry$parameters)
        withWorkflowStateScope(manager, function() replayWorkflowOmicsStep(binding, manager,
            list(operation = analysis$operation, state = manager$current_state, description = analysis$operation), parameters))
        if (is.function(on_step)) on_step(list(state = manager$current_state, operation = analysis$operation), manager)
    }
    # KIT-316: the record's RUV choice diagnostics, computed again on the replayed states (none in an earlier record).
    if (length(record$ruv_diagnostics)) replayWorkflowRuvDiagnostics(manager, record, workflowReplayRuvControlList(record))
    replayed <- list(states = unlist(manager$.context$snapshot$state_history), project_root = project_root)
    # KIT-274 (VAL-332; DRAFT wording, docs/qa/workflow-execution/kit/kit-274/wording.md).
    if (export_skipped) {
        replayed$export_statement <- paste("This record lists a RUVIII export made when no correction for unwanted variation had",
            "been applied (k = 0). The replay does not repeat it: such an export is no longer made, and in this state the",
            "integration uses the TMM logCPM, which the replay writes as before.")
        cli::cli_warn("{replayed$export_statement}", class = "workflow_replay_export_skipped")
    }
    if (!is.null(key_collisions$collisions) && nrow(key_collisions$collisions) > 0L) {
        replayed$design_statement <- workflowReplayKeyCollisionStatement(key_collisions$collisions)
        cli::cli_warn("{replayed$design_statement}", class = "workflow_replay_replicate_key_collision")
    }
    # KIT-254 (owner's OD-1 (a), VAL-247): a lipid or metabolomics record whose correlation filter was applied and then
    # skipped, or applied more than once, replays as recorded, and the result says so.
    correlation_statement <- workflowReplayCorrelationStatement(record, manager)
    if (!is.null(correlation_statement)) {
        replayed$correlation_statement <- as.character(correlation_statement)
        # No warning where the replay does what was run.
        if (!isTRUE(attr(correlation_statement, "replays_as_run")))
            cli::cli_warn("{correlation_statement}", class = "workflow_replay_correlation_skip")
    }
    replayed
}

#' KIT-254 (owner's OD-1 (a), VAL-247): the statement a replay of a lipidomics or metabolomics record carries (DRAFT
#' wording, docs/qa/workflow-execution/kit/kit-254/wording.md). Read from the record's steps, per omic prefix:
#' - two or more `<prefix>_pearson_selection` steps (only a table that keeps its steps lists them): every threshold is
#'   recorded and the replay applies each in the order done, which the statement says;
#' - the filter applied more than once: a `<prefix>_pearson_selection` step whose input is not the result of the step
#'   before it (its own result when pressed again; the skip state after Apply, Skip, Apply), or the skip step before it
#'   reads the selection's own result: the history lists a state saved again at its latest commit, so the skip of the
#'   earlier result stands before the later selection and names the table now held under that result's name. The earlier threshold is
#'   not recorded, so the replay may differ from what was run: the second statement, and no other for that omic;
#' - otherwise the skip step (`<prefix>_norm_complete`) directly after the selection: the skip was recorded on the
#'   filtered table and the replay repeats both, so it names the samples left out of the design (from the replayed states
#'   before and after the selection) with the assays they failed in, and (KIT-255, a step computed under the current rule) the
#'   samples set missing in one assay while they stay in the design (from the replayed state's `correlation_exclusions`); none
#'   when neither happened.
#' Both patterns describe the record, not a version (a script can still call the wrappers in that order).
#' @param record The analysis record.
#' @param manager The replay's owner after the steps were replayed (read only for the first statement).
#' @return The statement, or NULL; its `replays_as_run` attribute is TRUE where the replay does what was run, and then
#'   no warning is raised.
#' @noRd
workflowReplayCorrelationStatement <- function(record, manager) {
    steps <- record$steps
    operations <- vapply(steps, function(step) as.character(step$operation %||% ""), character(1))
    results <- vapply(steps, function(step) as.character(step$result_entity_id %||% NA_character_), character(1))
    texts <- character()
    as_run <- logical()
    for (binding in omicsDeclarationBindings()) {
        selections <- which(operations == paste0(binding$prefix, "_pearson_selection"))
        # Two selections in one record: the kept steps of the table, which lists each press with its threshold.
        if (length(selections) > 1L) {
            texts <- c(texts, paste0("The correlation filter was applied more than once in this record; this replay applies each ",
                "of them in the order done, the last at threshold (",
                workflowReplayCorrelationThreshold(steps[[selections[[length(selections)]]]]), ")."))
            as_run <- c(as_run, TRUE)
            next
        }
        again <- Filter(function(i) {
            input <- as.character(unlist(steps[[i]]$input_entity_ids))
            length(input) == 1L && (i == 1L || !identical(input, results[[i - 1L]]) ||
                identical(operations[[i - 1L]], paste0(binding$prefix, "_norm_complete")) &&
                    identical(as.character(unlist(steps[[i - 1L]]$input_entity_ids)), results[[i]]))
        }, selections)
        if (length(again)) {
            texts <- c(texts, paste0("The correlation filter was applied more than once in this record; only the last threshold (",
                workflowReplayCorrelationThreshold(steps[[again[[length(again)]]]]), ") is recorded, so this replay applies it once ",
                "to the normalised table, and its samples may differ from the analysis that was run."))
            as_run <- c(as_run, FALSE)
            next
        }
        for (i in selections[selections > 1L & selections < length(steps)]) {
            if (!identical(operations[[i + 1L]], paste0(binding$prefix, "_norm_complete"))) next
            before <- workflowReplayDesignSamples(binding, manager, steps[[i - 1L]]$state)
            after <- workflowReplayDesignSamples(binding, manager, steps[[i]]$state)
            left_out <- setdiff(before$runs, after$runs)
            # KIT-255 (VAL-283): under the current rule a sample below the threshold in one assay is set missing there and stays
            # in the design; the exclusions are read from the replayed state. A record made before (the earlier rule) is
            # described as KIT-254 wrote it.
            missing_in <- list()
            if (identical(workflowReplayRule(steps[[i]], "correlation_exclusion"), workflowReplayRuleMarkers$correlation_exclusion$current)) {
                record_excluded <- readWorkflowOmicsMetadata(binding, manager, steps[[i]]$state)$slots$args$correlation_exclusions$excluded
                for (assay in names(record_excluded)) for (sample in names(record_excluded[[assay]]))
                    missing_in[[sample]] <- c(missing_in[[sample]], assay)
            }
            if (!length(left_out) && !length(missing_in)) next
            failed_in <- Filter(function(assay) any(left_out %in% setdiff(before$columns[[assay]], after$columns[[assay]])),
                names(before$columns))
            consequences <- c(
                if (length(left_out)) paste0("leaves out ", paste(left_out, collapse = ", "),
                    if (length(failed_in)) paste0(" (below the threshold in ", paste(failed_in, collapse = ", "), ")")),
                if (length(missing_in)) paste0("sets ", paste(vapply(names(missing_in), function(sample) paste0(sample, " missing in ",
                    paste(missing_in[[sample]], collapse = ", "), if (length(missing_in[[sample]]) == 1L) " only" else "",
                    " (below the threshold there)"), ""), collapse = "; "), " and keeps ",
                    if (length(missing_in) == 1L) "it" else "them", " in the other assays"))
            texts <- c(texts, paste0("This record applies the correlation filter at threshold ", workflowReplayCorrelationThreshold(steps[[i]]),
                " and then a step named 'correlation filtering skipped' on the filtered table. The replay repeats both as recorded, ",
                "so its analysis ", paste(consequences, collapse = " and "),
                ". To analyse every sample, run the normalisation again and press 'Skip the correlation filter (keep all samples)' without ",
                "applying the filter."))
            as_run <- c(as_run, FALSE)
        }
    }
    if (!length(texts)) return(NULL)
    structure(paste(texts, collapse = " "), replays_as_run = all(as_run))
}

#' The recorded threshold of a correlation selection step, as text (KIT-254).
#' @noRd
workflowReplayCorrelationThreshold <- function(step) {
    value <- workflowReplayParameters(step$parameters, "min_pearson_correlation_threshold")$min_pearson_correlation_threshold
    if (is.null(value)) "not recorded" else format(value)
}

#' A replayed omics state's design samples, and each assay's columns as stored (KIT-254). The columns are not limited to
#' the state's design: under the earlier correlation rule (`correlation_exclusion`, KIT-255) a sample that failed in one
#' assay has left the design but keeps its column in the assays where it passed, so the caller can name only the assays
#' it failed in.
#' @return `list(runs, columns)`, `columns` a named list per assay.
#' @noRd
workflowReplayDesignSamples <- function(binding, manager, state) {
    meta <- readWorkflowOmicsMetadata(binding, manager, state)
    runs <- as.character(as.data.frame(meta$design_matrix)[[meta$slots$sample_id %||% "Run"]])
    object <- readWorkflowOmicsState(binding, manager, state)
    list(runs = runs, columns = lapply(methods::slot(object, binding$data_slot), colnames))
}

#' KIT-222 (owner's OD-4): the statement a replay of a record with a merged design carries in its result (DRAFT wording,
#' docs/qa/workflow-execution/kit/kit-222/wording.md).
#' @param collisions `findOmicsDesignReplicateKeyCollisions()`'s rows.
#' @noRd
workflowReplayKeyCollisionStatement <- function(collisions) {
    paste0("This record's design analysed runs of two different biological samples as one (",
        paste(sprintf("'%s': %s", collisions$key, collisions$runs), collapse = "; "), "). The replay repeats that ",
        "analysis as recorded, so its results are not valid estimates. To obtain valid results, correct the design ",
        "(mark the runs of each sample together) and run the analysis again.")
}

#' Text of one encoded record value, in full (KIT-029): atomic values comma-joined, lists as compact JSON,
#' tables as their size and hash.
#' @noRd
workflowRecordValueText <- function(encoded, digits = 17) {
    if (is.null(encoded)) return("NULL")
    if (identical(encoded$type, "data.frame"))
        return(sprintf("table: %s rows, columns %s (sha256 %s)", encoded$rows, paste(unlist(encoded$columns), collapse = ", "), encoded$sha256))
    if (identical(encoded$type, "opaque")) return(paste0("<", paste(unlist(encoded$class), collapse = "/"), ">"))
    value <- decodeWorkflowRecordValue(encoded)
    if (is.list(value)) return(as.character(jsonlite::toJSON(value, auto_unbox = TRUE, digits = I(digits), null = "null", na = "null")))
    if (!length(value)) return("")
    text <- if (!is.double(value)) as.character(value) else if (digits == 17) format(value, digits = 17, trim = TRUE) else
        # each number by itself: a common format would give the larger ones more digits than asked for
        vapply(value, format, character(1), digits = digits)
    text[is.na(value)] <- "NA"
    paste(if (is.null(names(value))) text else paste0(names(value), "=", text), collapse = ", ")
}

#' The record as the tables people read (KIT-029): one source for the rendered document and the workbook.
#' @param record Analysis record (built or read back from JSON).
#' @return Named list of data frames: `software`, `packages`, `inputs`, `design`, `steps`, `parameters`,
#'   `analyses`, `external_resources`.
#' @noRd
workflowAnalysisRecordTables <- function(record) {
    chr <- function(x) if (is.null(x) || !length(x)) NA_character_ else as.character(unlist(x)[[1L]])
    frame <- function(rows, columns) {
        if (!length(rows)) return(stats::setNames(as.data.frame(matrix(character(), 0L, length(columns))), columns))
        out <- do.call(rbind, lapply(rows, function(row) as.data.frame(lapply(row[columns], chr), stringsAsFactors = FALSE)))
        names(out) <- columns
        out
    }
    threads <- record$software$duckdb_threads
    software <- data.frame(field = c("package", "version", "source code id", "build", "R", "platform", "BLAS", "LAPACK",
            "OpenMP threads", "BLAS threads", "DuckDB threads", "OS", "locale", "defaults sha256", "defaults changed", "generated"),
        value = c(chr(record$software$package), chr(record$software$version), chr(record$software$sha), chr(record$software$build),
            chr(record$software$r_version), chr(record$software$platform), chr(record$software$blas), chr(record$software$lapack),
            chr(record$software$omp_threads), chr(record$software$blas_threads),
            if (is.list(threads)) paste(names(threads), unlist(threads), sep = " = ", collapse = "; ") else chr(threads),
            chr(record$software$os_release), chr(record$software$locale),
            chr(record$defaults_sha256), chr(record$defaults_changed), chr(record$generated_at)),
        stringsAsFactors = FALSE)
    packages <- frame(record$software$packages %||% list(), c("name", "version"))
    inputs <- frame(record$inputs, c("role", "basename", "bytes", "sha256", "entity_id"))
    design <- if (length(record$design$rows)) as.data.frame(lapply(as.data.frame(do.call(rbind, lapply(record$design$rows, function(row)
        vapply(row, chr, character(1)))), stringsAsFactors = FALSE), as.character), stringsAsFactors = FALSE) else data.frame()
    steps <- frame(lapply(record$steps, function(step) c(step[c("order", "state", "operation", "variant", "step_label", "committed_at")],
        list(description = step$description, software_sha = step$software$sha, rows = step$dimensions$rows, columns = step$dimensions$columns,
            preceded_by = paste(vapply(step$preceded_by %||% list(), function(p) chr(p$operation), ""), collapse = ", ")))),
        c("order", "state", "description", "operation", "variant", "step_label", "committed_at", "software_sha", "rows", "columns", "preceded_by"))
    # the headings a reader sees; the record file keeps the names
    names(steps)[match(c("committed_at", "software_sha"), names(steps))] <- c("Saved at", "Source code id")
    label_of <- function(operation, name) workflowParameterLabels[[operation]][[name]] %||% name
    parameter_rows <- list()
    for (step in record$steps) {
        add <- function(parameters, operation) for (parameter in parameters) parameter_rows[[length(parameter_rows) + 1L]] <<- list(
            order = step$order, step = step$state, operation = operation, name = parameter$name,
            label = label_of(operation, parameter$name),
            value = workflowRecordValueText(parameter$value), source = parameter$source, provenance = parameter$provenance)
        for (previous in step$preceded_by %||% list()) add(previous$parameters, previous$operation)
        add(step$parameters, step$operation)
    }
    parameters <- frame(parameter_rows, c("order", "step", "operation", "name", "label", "value", "source", "provenance"))
    analyses <- frame(unlist(lapply(names(record$analyses %||% list()), function(name) lapply(record$analyses[[name]]$parameters, function(parameter)
        list(analysis = name, operation = record$analyses[[name]]$operation, source_state = record$analyses[[name]]$source_state,
            name = parameter$name, value = workflowRecordValueText(parameter$value), provenance = parameter$provenance))), recursive = FALSE),
        c("analysis", "operation", "source_state", "name", "value", "provenance"))
    external <- frame(record$external_resources, c("service", "release", "release_kind", "query_date", "query_summary"))
    out <- list(software = software, packages = packages, inputs = inputs, design = design, steps = steps, parameters = parameters,
        analyses = analyses, external_resources = external)
    # VAL-1203: the organism and where it came from (a record written before the source was kept says "not recorded"; no
    # sheet for a record that holds no organism).
    if (length(record$organism)) {
        source_text <- function(x) {
            x <- chr(x)
            if (is.na(x) || !x %in% WORKFLOW_ORGANISM_SOURCES) return("not recorded")
            c(user = "chosen by the user", fasta = "read from the FASTA file", default = "the unchanged default")[[x]] # DRAFT WORDING (VAL-1203)
        }
        out$organism <- data.frame(field = c("organism", "taxon id", "source of the organism"), # DRAFT WORDING (VAL-1203)
            value = c(if (is.na(chr(record$organism$organism_name))) "not recorded" else chr(record$organism$organism_name),
                if (is.na(chr(record$organism$taxon_id))) "not recorded" else chr(record$organism$taxon_id),
                source_text(record$organism$source)), stringsAsFactors = FALSE)
    }
    # KIT-129 sixth pass item 6: a new RUV design in words, as the study parameters state it (none for today's design).
    ruv <- workflowRuvDesignSummary(record)
    if (!is.null(ruv)) out$ruv_design <- ruv$rows
    # KIT-341: the samples the analyst removed (no sheet for a record without a removal).
    removal <- workflowSampleRemovalSummary(record)
    if (!is.null(removal)) out$sample_removal <- removal$rows
    # KIT-316: the RUV choice diagnostics the record holds (no sheet for a record without the section).
    diagnostics <- workflowRuvDiagnosticsRows(record)
    if (!is.null(diagnostics)) out$ruv_diagnostics <- diagnostics
    # KIT-302: the PSM roll-up's step counts, one sheet, only when the record has them.
    psm_counts <- record$psm_rollup$counts
    if (length(psm_counts)) {
        if (is.data.frame(psm_counts)) psm_counts <- lapply(seq_len(nrow(psm_counts)), function(i) as.list(psm_counts[i, , drop = FALSE]))
        out$psm_rollup <- frame(psm_counts, c("plex", "step", "n"))
    }
    # KIT-142: an integration record's own sheets (none for an omic's record).
    if (identical(record$omic_type, "integration")) out <- c(out, integrationRecordTables(record))
    out
}

#' Write the record's workbook (KIT-029): sheets `software`, `inputs`, `design`, `parameters`, `external_resources`
#' (and `steps`, `analyses`, `packages`), one row per step and parameter in `parameters`.
#' @noRd
writeWorkflowAnalysisRecordWorkbook <- function(record, path) {
    tables <- workflowAnalysisRecordTables(record)
    openxlsx::write.xlsx(tables[intersect(c("software", "organism", "inputs", "design", "parameters", "external_resources", "steps", "analyses",
        "packages", "ruv_design", "sample_removal", "ruv_diagnostics", "psm_rollup", INTEGRATION_RECORD_SHEETS, INTEGRATION_RECORD_EVIDENCE_SHEET), names(tables))], path,
        overwrite = TRUE)
    invisible(path)
}

#' Render the record for people (KIT-029) with the shared template, not `RenderReport` (which reads per-omic
#' templates and takes no parameters).
#' @param record_path Analysis record JSON.
#' @param output_dir Output directory.
#' @param format `docx` (the omic reports' `word_document`) or `html`.
#' @return The rendered file.
#' @noRd
renderWorkflowAnalysisRecord <- function(record_path, output_dir, format = c("docx", "html")) {
    format <- match.arg(format)
    # `rmarkdown::render` changes directory before it reads its arguments, so both paths are made absolute here.
    record_path <- normalizePath(record_path, winslash = "/", mustWork = TRUE)
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
    template <- system.file("reports", "shared", "analysis_record_SI.rmd", package = "MultiScholaR")
    if (!nzchar(template)) cli::cli_abort("the analysis record template is not installed")
    work <- tempfile("analysis-record-render-")
    dir.create(work)
    on.exit(unlink(path.expand(as.character(work)), recursive = TRUE, expand = FALSE), add = TRUE)
    file.copy(template, work)
    rmarkdown::render(file.path(work, basename(template)), output_format = if (format == "docx") "word_document" else "html_document",
        output_file = paste0("analysis_record.", format), output_dir = output_dir, intermediates_dir = work,
        params = list(record_path = record_path), envir = new.env(parent = globalenv()), quiet = TRUE)
}

#' Export the record bundle (KIT-029): `analysis_record.json`, `.docx` and `.xlsx` in one directory.
#' @noRd
exportWorkflowAnalysisRecordBundle <- function(manager, directory) {
    if (!dir.exists(directory)) dir.create(directory, recursive = TRUE)
    json <- file.path(directory, "analysis_record.json")
    writeWorkflowAnalysisRecord(manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    writeWorkflowAnalysisRecordWorkbook(record, file.path(directory, "analysis_record.xlsx"))
    docx <- renderWorkflowAnalysisRecord(json, directory, "docx")
    invisible(c(json = json, docx = docx, xlsx = file.path(directory, "analysis_record.xlsx")))
}

#' Where a report variable comes from (KIT-033): the record's step operation and parameter (`DA` names the
#' differential abundance analysis), and the `study_parameters.txt` section and key the parser reads.
#' @noRd
workflowRecordReportSources <- list(
    qvalue_threshold = list(record = c("peptide_qvalue_filter", "qvalue_threshold"), file = c("srlQvalueProteotypicPeptideClean", "qvalue_threshold")),
    proteotypic_peptide_only = list(record = c("peptide_qvalue_filter", "proteotypic_only"), file = c("srlQvalueProteotypicPeptideClean", "choose_only_proteotypic_peptide")),
    # KIT-031: a variable both the proteomics and the lipidomics templates print lists its record sources in order; the
    # first the record carries is taken (a record holds one route's steps).
    intensity_cutoff_percentile = list(record = list(c("peptide_intensity_filter", "peptides_intensity_cutoff_percentile"),
        c("lipid_intensity_filter", "lipids_intensity_cutoff_percentile"), c("metab_intensity_filter", "metabolites_intensity_cutoff_percentile")),
        file = c("peptideIntensityFiltering", "peptides_intensity_cutoff_percentile")),
    proportion_samples_below_cutoff = list(record = list(c("lipid_intensity_filter", "lipids_proportion_of_samples_below_cutoff"),
        c("metab_intensity_filter", "metabolites_proportion_of_samples_below_cutoff")),
        file = c("peptideIntensityFiltering", "peptides_proportion_of_samples_below_cutoff")),
    # KIT-217: the lipid and metabolite intensity filter's per-group count (values required per group, groups required).
    intensity_min_values_per_group = list(record = list(c("lipid_intensity_filter", "lipids_min_values_per_group"),
        c("metab_intensity_filter", "metabolites_min_values_per_group"))),
    intensity_min_groups = list(record = list(c("lipid_intensity_filter", "lipids_min_groups"),
        c("metab_intensity_filter", "metabolites_min_groups"))),
    missing_values_cutoff = list(file = c("removeRowsWithMissingValuesPercent", "groupwise_percentage_cutoff")),
    max_groups_percentage_cutoff = list(file = c("removeRowsWithMissingValuesPercent", "max_groups_percentage_cutoff")),
    min_peptidoforms_per_protein = list(record = c("peptide_protein_evidence_filter", "num_peptidoforms_per_protein_thresh"), file = c("filterMinNumPeptidesPerProtein", "peptidoforms_per_protein_cutoff")),
    min_peptides_per_sample = list(record = c("minimum_peptides_per_sample", "peptides_per_sample_cutoff"), file = c("filterMinNumPeptidesPerSample", "peptides_per_sample_cutoff")),
    normalisation_method = list(record = list(c("normalization-ruv", "norm_method"), c("lipid_between_sample_normalisation", "normalisation_method"),
        c("metab_between_sample_normalisation", "normalisation_method")), file = c("normaliseBetweenSamples", "method")),
    ruv_number_k = list(record = list(c("normalization-ruv", "ruv_k"), c("outcomes", "lipid_ruv", "k"), c("outcomes", "metab_ruv", "k")),
        file = c("ruvIII_C_Varying", "ruv_number_k")),
    s4_de_q_val_thresh = list(record = c("DA", "qvalue"), file = c("deAnalysisParameters", "de_q_val_thresh")),
    s4_de_treat_lfc_cutoff = list(record = c("DA", "lfc"), file = c("deAnalysisParameters", "treat_lfc_cutoff")),
    s4_formula_string = list(record = c("DA", "formula"), file = c("deAnalysisParameters", "formula_string")),
    s4_ebayes_trend = list(file = c("deAnalysisParameters", "eBayes_trend")),
    s4_ebayes_robust = list(file = c("deAnalysisParameters", "eBayes_robust")),
    # KIT-039 (IM-06): the software the record names, and the realised RUV outcome (IM-02) in the words the
    # report's RUV sentence uses (`best_k`, `best_percentage`, `num_neg_ctrl`, `ruv_applied`).
    software_version = list(record = c("software", "version")),
    source_commit = list(record = c("software", "sha")),
    build = list(record = c("software", "build")),
    r_version = list(record = c("software", "r_version")),
    blas = list(record = c("software", "blas")),
    # KIT-095: the transcriptomics RUVs step's outcomes under the same names, and its mode and the RUVIII export's M source.
    ruv_applied = list(record = list(c("outcomes", "normalization-ruv", "ruv_applied"), c("outcomes", "lipid_ruv", "ruv_applied"),
        c("outcomes", "metab_ruv", "ruv_applied"), c("outcomes", "trx_ruvs", "ruv_applied"))),
    best_k = list(record = list(c("outcomes", "normalization-ruv", "k"), c("outcomes", "lipid_ruv", "k"), c("outcomes", "metab_ruv", "k"),
        c("outcomes", "trx_ruvs", "k"))),
    best_percentage = list(record = list(c("outcomes", "normalization-ruv", "negative_control_percentage"), c("outcomes", "lipid_ruv", "negative_control_percentage"),
        c("outcomes", "metab_ruv", "negative_control_percentage"), c("outcomes", "trx_ruvs", "negative_control_percentage"))),
    num_neg_ctrl = list(record = list(c("outcomes", "normalization-ruv", "negative_control_count"), c("outcomes", "lipid_ruv", "negative_control_count"),
        c("outcomes", "metab_ruv", "negative_control_count"), c("outcomes", "trx_ruvs", "negative_control_count"))),
    ruv_mode = list(record = c("outcomes", "trx_ruvs", "ruv_mode")),
    ruviii_m_source = list(record = c("outcomes", "trx_ruviii_export", "ruviii_m_source")),
    # KIT-031: the lipidomics template's variables (`ExtractLipidStudyParameters`): the internal-standard step, the log2
    # offset and the RUV grouping variable; its DA variables are the shared `s4_de_*` / `ui_de_*` entries (`DA`).
    itsd_applied = list(record = list(c("outcomes", "lipid_itsd_normalisation", "itsd_applied"), c("outcomes", "metab_itsd_normalisation", "itsd_applied"))),
    itsd_aggregation = list(record = list(c("lipid_itsd_normalisation", "itsd_aggregation"), c("metab_itsd_normalisation", "itsd_aggregation"))),
    log_transform_offset = list(record = list(c("lipid_log2", "offset"), c("metab_log2", "offset"))),
    ruv_grouping_variable = list(record = list(c("lipid_ruv", "ruv_grouping_variable"), c("metab_ruv", "ruv_grouping_variable"))),
    # KIT-043: the LFQ and TMT templates' variables: the protein intensity cutoff percentile (the registry step
    # `protein_intensity_filter`; the groupwise cutoff is derived in the state's configuration, not declared, so it
    # stays file-only; `max_groups_percentage_cutoff` is listed above) and the DA settings the templates print from
    # the UI section. The DIA-NN template prints the two `ui_de_*` variables too, so with a record its DA text
    # takes the record's q-value and fold-change cutoff (the record is the authority; audit F-02).
    proteins_intensity_cutoff_percentile = list(record = c("protein_intensity_filter", "proteins_intensity_cutoff_percentile"),
        file = c("removeRowsWithMissingValuesPercent", "proteins_intensity_cutoff_percentile")),
    groupwise_percentage_cutoff = list(file = c("removeRowsWithMissingValuesPercent", "groupwise_percentage_cutoff")),
    ui_de_q_value_threshold = list(record = c("DA", "qvalue"), file = c("deAnalysisParameters", "de_q_val_thresh")),
    ui_de_log_fold_change_cutoff = list(record = c("DA", "lfc"), file = c("deAnalysisParameters", "treat_lfc_cutoff")),
    # KIT-053: the DIA_LIMPA route's values the limpa template prints from the record: the DPC quantification, the
    # between-sample normalisation, the peptide-count filter, the RUV covariates and the DA model.
    dpc_engine = list(record = c("outcomes", "protein_dpc_quant", "engine")),
    dpc_engine_version = list(record = c("outcomes", "protein_dpc_quant", "engine_version")),
    dpc_intercept = list(record = c("outcomes", "protein_dpc_quant", "dpc_intercept")),
    dpc_slope = list(record = c("outcomes", "protein_dpc_quant", "dpc_slope")),
    dpc_interpretation = list(record = c("outcomes", "protein_dpc_quant", "slope_interpretation")),
    dpc_proteins_quantified = list(record = c("outcomes", "protein_dpc_quant", "proteins_quantified")),
    limpa_norm_method = list(record = c("outcomes", "protein_between_sample_normalisation", "norm_method")),
    limpa_min_peptides_per_protein = list(record = c("protein_peptide_count_filter", "num_peptides_per_protein_thresh")),
    limpa_min_peptidoforms_per_protein = list(record = c("protein_peptide_count_filter", "num_peptidoforms_per_protein_thresh")),
    ruvcov_k = list(record = c("outcomes", "protein_ruv_covariates", "k")),
    ruvcov_percentage = list(record = c("outcomes", "protein_ruv_covariates", "percentage_as_neg_ctrl")),
    ruvcov_control_count = list(record = c("outcomes", "protein_ruv_covariates", "control_count")),
    ruvcov_replicate_structure = list(record = c("outcomes", "protein_ruv_covariates", "replicate_structure")),
    ruvcov_mode = list(record = c("outcomes", "protein_ruv_covariates", "ruv_mode")),
    # KIT-320: the contrast step the RUV step names (the limpa report's contrast sentence)
    ruvcov_se_method = list(record = c("outcomes", "protein_ruv_covariates", "ruv_se_method")),
    da_ruv_mode = list(record = c("model", "ruv_mode")),
    da_model = list(record = c("model", "model")),
    da_formula_used = list(record = c("model", "formula_used")),
    da_k = list(record = c("model", "k")),
    da_block_reason = list(record = c("model", "block_reason")),
    da_replicate_averaging = list(record = c("model", "replicate_averaging")), # KIT-434: the decision, for the report's numbers
    # KIT-173: the enrichment step's GO parent-term rule and its outcomes (clusterProfiler route, propagated runs),
    # and the declared correction the corrected g:Profiler paragraph names.
    enrichment_go_propagation = list(record = c("enrichment", "go_propagation")),
    enrichment_go_db_version = list(record = c("outcomes", "enrichment", "go_db_version")),
    enrichment_go_source_date = list(record = c("outcomes", "enrichment", "go_source_date")),
    enrichment_go_ids_not_in_go_db_total = list(record = c("outcomes", "enrichment", "go_ids_not_in_go_db_total")),
    enrichment_go_annotation_go_db_version = list(record = c("outcomes", "enrichment", "go_annotation_go_db_version")),
    enrichment_go_annotation_go_source_date = list(record = c("outcomes", "enrichment", "go_annotation_go_source_date")),
    enrichment_go_pairs_direct = list(record = c("outcomes", "enrichment", "go_pairs_direct")),
    enrichment_go_pairs_propagated = list(record = c("outcomes", "enrichment", "go_pairs_propagated")),
    enrichment_go_root_only_proteins = list(record = c("outcomes", "enrichment", "go_root_only_proteins")),
    enrichment_go_unreviewed_share = list(record = c("outcomes", "enrichment", "go_unreviewed_share")),
    enrichment_correction_method = list(record = c("enrichment", "correction_method")),
    # KIT-203: the significance rule of a clusterProfiler run: declared (any rule but the q-value), else the rule the
    # run recorded as applied; a record carrying neither was made with the q-value.
    enrichment_significance_rule = list(record = list(c("enrichment", "significance_rule"),
        c("outcomes", "enrichment", "significance_rule"))),
    # KIT-205: the enrichment background rule, a fixed constant of the step; a record without it was made with every row.
    enrichment_background = list(record = c("enrichment", "enrichment_background")),
    # KIT-215 (VAL-170): the lists not tested, on both routes ("<comparison>: <direction>", joined by "; "); a record
    # without it ("not recorded") was made with every list tested or before KIT-215.
    enrichment_lists_not_tested = list(record = c("outcomes", "enrichment", "enrichment_lists_not_tested")),
    # G3-39: the g:Profiler lists answered with no term, and the directions with no protein to test ("none" when there is
    # no such list); a record without them ("not recorded") was made before they were recorded.
    enrichment_lists_without_terms = list(record = c("outcomes", "enrichment", "enrichment_lists_without_terms")),
    enrichment_lists_no_proteins = list(record = c("outcomes", "enrichment", "enrichment_lists_no_proteins")),
    # KIT-429 (FD-4): the lists of 1 to 4 proteins, tested as they are ("<comparison>: <direction> (<proteins>)", joined
    # by "; "); a record without it ("not recorded") had no such list or was made before KIT-429.
    enrichment_lists_small = list(record = c("outcomes", "enrichment", "enrichment_lists_small")),
    # KIT-280: the rule of the protein filter on a value at or below the intensity threshold, a fixed constant of the step; a
    # record whose filter step lacks it was made with such a value counted as missing.
    threshold_values_rule = list(record = c("protein_intensity_filter", "threshold_values_in_filter")))

#' What a report says about the g:Profiler lists of a run (G3-39; DRAFT wording): which were answered with no
#' significant term, which held no protein. A record without the two outcomes keeps the earlier sentence.
#' @param numbers The report's numbers.
#' @return A string.
#' @noRd
reportGprofilerListsText <- function(numbers) {
    recorded <- function(value) is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value) &&
        !identical(value, "not recorded")
    without <- numbers$enrichment_lists_without_terms
    empty <- numbers$enrichment_lists_no_proteins
    if (!recorded(without) || !recorded(empty)) {
        return(paste("On g:Profiler, a list for which no term is significant cannot be told apart from a list in which",
            "the service recognised none of the gene names."))
    }
    shown <- function(value) gsub("([^;]+): (up|down)(?=;|$)", "\\1 (\\2-regulated)", value, perl = TRUE)
    answered <- if (identical(without, "no list sent")) "No list was sent to g:Profiler." else c(
        "g:Profiler answered every list sent to it; a run in which a list gets no answer stops and saves nothing.",
        if (identical(without, "none")) "Every list it answered has at least one significant term." else
            paste0("Answered with no significant term (or with none of its gene names recognised): ", shown(without), "."))
    paste(c(answered,
        if (!identical(empty, "none")) paste0("Not run, because no protein passed the cut-offs: ", shown(empty), ".")),
        collapse = " ")
}

#' What a report says when a design holds technical replicates and the results do not record how they were modelled.
#' @param ids The design's technical replicate id of each run, NULL when it records none.
#' @noRd
reportTechRepUnrecordedText <- function(ids) {
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (!anyDuplicated(ids)) return("")
    " How technical replicates were modelled was not recorded for these results."
}

#' Was this report made without the analysis record, because the record could not be made? Said by the marker file
#' and, for a folder that takes no new file, by the option the render sets. A marker left beside a record (R stopped
#' during a report) does not count.
#' @noRd
reportMadeWithoutRecord <- function(source_dir) {
    if (length(source_dir) != 1L || file.exists(file.path(source_dir, "analysis_record.json"))) return(FALSE)
    file.exists(file.path(source_dir, ".report_without_record")) ||
        identical(normalizePath(getOption("MultiScholaR.report_without_record", ""), mustWork = FALSE),
            normalizePath(source_dir, mustWork = FALSE))
}

#' The report's settings when the record could not be made: without it, the values of study_parameters.txt for
#' these settings may be defaults, so each is "not recorded" (NA) and `record_missing` says why.
#' @noRd
reportUnknownSettings <- function(params) {
    unknown <- c("ruv_applied", "ruv_number_k", "best_k", "best_percentage", "separation_score", "composite_score",
        "num_neg_ctrl", "ruv_grouping_variable", "ruv_separation_metric",
        "s4_formula_string", "da_formula_used", "s4_ebayes_trend", "s4_ebayes_robust",
        "s4_de_q_val_thresh", "ui_de_q_value_threshold", "s4_de_treat_lfc_cutoff", "ui_de_log_fold_change_cutoff",
        "ui_de_treat_enabled", "ui_enrichment_up_lfc", "ui_enrichment_down_lfc", "ui_enrichment_q_value_cutoff",
        "qvalue_threshold", "proteotypic_peptide_only", "intensity_cutoff_percentile", "proportion_samples_below_cutoff",
        "missing_values_cutoff", "proteins_intensity_cutoff_percentile", "max_groups_percentage_cutoff",
        "min_peptidoforms_per_protein", "min_peptides_per_protein", "min_peptides_per_sample")
    params[unknown] <- list(NA)
    params$record_missing <- TRUE
    params
}

#' In a complete history the record alone says which steps ran: what `study_parameters.txt` still holds for a step
#' that was never applied, or was undone, is not reported.
#' @param params The report's parameters. @param record The analysis record. @param complete Whether the record
#'   starts at the import (`reportStepFacts`).
#' @return `params`.
#' @noRd
workflowRecordUnrunSteps <- function(params, record, complete) {
    if (!isTRUE(complete)) return(params)
    params$record_complete <- TRUE
    ran <- vapply(record$steps, function(step) as.character(step$operation %||% ""), character(1))
    absent <- function(pattern) !any(grepl(pattern, ran))
    if (is.null(workflowSampleRemovalSummary(record))) params$sample_removal_methods <- NULL
    # a proteomics report is made only from a normalised state, whose step records the normalisation and RUV outcome;
    # the limpa route estimates its unwanted-variation factors in a step of its own, which may be left out
    if (!isTRUE(record$omic_type %in% c("lipidomics", "metabolomics"))) {
        if (!absent("^protein_dpc_quant$") && absent("^normalization-ruv$")) {
            factors <- record$steps[ran == "protein_ruv_covariates"]
            if (!length(factors) || isFALSE(factors[[length(factors)]]$outcomes$ruv_applied)) params$ruv_applied <- FALSE
        }
        return(params)
    }
    if (absent("_itsd_normalisation$")) params$itsd_applied <- FALSE
    if (absent("_log2$")) params$log_transform_applied <- FALSE
    if (absent("_between_sample_normalisation$")) params$normalisation_method <- "none"
    if (absent("_ruv$")) params$ruv_applied <- FALSE
    params
}

#' The enrichment settings a report states, from the record's enrichment step (the last of the analysed table's line). It
#' wins over study_parameters.txt, whose block a loaded session does not restore and which can be of an earlier run. A
#' method or cutoff the step does not carry stays as the file gave it, or unknown.
#' @param params The report's parameters. @param record The analysis record.
#' @noRd
workflowRecordEnrichmentSettings <- function(params, record) {
    steps <- Filter(function(step) identical(step$operation, "enrichment"), record$steps)
    if (!length(steps)) return(params)
    step <- steps[[length(steps)]]
    described <- regmatches(as.character(step$description %||% ""),
        regexec("^Enrichment analysis completed using ([A-Za-z0-9_.]+) for contrast:", as.character(step$description %||% "")))[[1L]]
    if (length(described) == 2L) params$ui_enrichment_database_source <- described[[2L]]
    for (name in list(c("up_cutoff", "ui_enrichment_up_lfc"), c("down_cutoff", "ui_enrichment_down_lfc"),
        c("q_cutoff", "ui_enrichment_q_value_cutoff"), c("taxon_id", "ui_enrichment_organism_selected"))) {
        hit <- Filter(function(parameter) identical(parameter$name, name[[1L]]), step$parameters)
        value <- if (length(hit)) decodeWorkflowRecordValue(hit[[1L]]$value)
        if (is.atomic(value) && length(value) == 1L && !is.na(value)) params[[name[[2L]]]] <- as.numeric(value)
    }
    params
}

#' Overlay a report's parameters with the analysis record (KIT-033). Without a record the parameters are
#' returned unchanged. With one, every report variable the record carries takes the record's value, and the
#' variables neither the record nor `study_parameters.txt` carries are named in `record_defaults_note`: the
#' report shows its default for them.
#' @param record_path `analysis_record.json` beside `study_parameters.txt`.
#' @param params The report's extracted parameters (`ExtractStudyParametersNew`).
#' @param study_params The parsed `study_parameters.txt` (`ReadStudyParamsNew`).
#' @noRd
workflowRecordReportParameters <- function(record_path, params, study_params = list()) {
    if (!file.exists(record_path)) {
        if (reportMadeWithoutRecord(dirname(record_path))) return(reportUnknownSettings(params))
        return(params)
    }
    record <- jsonlite::read_json(record_path, simplifyVector = FALSE)
    from_record <- function(operation, name) {
        parameters <- if (identical(operation, "DA")) record$analyses$differential_abundance$parameters else {
            steps <- Filter(function(step) identical(step$operation, operation), record$steps)
            if (length(steps)) steps[[length(steps)]]$parameters else list()
        }
        hit <- Filter(function(parameter) identical(parameter$name, name), parameters)
        if (length(hit)) decodeWorkflowRecordValue(hit[[1L]]$value) else NULL
    }
    from_outcomes <- function(operation, name) {
        steps <- Filter(function(step) identical(step$operation, operation), record$steps)
        # KIT-095: an export's outcomes are its analysis's.
        if (!length(steps)) return(record$analyses[[operation]]$outcomes[[name]])
        steps[[length(steps)]]$outcomes[[name]]
    }
    file_params <- study_params[["Workflow Parameters"]][["Parameters from Final S4 Object"]] %||% list()
    shown <- character()
    source_kind <- function(record_source) if (is.null(record_source)) "file" else if (identical(record_source[[1L]], "software")) "software" else
        if (identical(record_source[[1L]], "outcomes")) "outcomes" else
        if (identical(record_source[[1L]], "model")) "model" else "parameter"
    source_value <- function(record_source) switch(source_kind(record_source),
        software = record$software[[record_source[[2L]]]],
        outcomes = from_outcomes(record_source[[2L]], record_source[[3L]]),
        model = record$analyses$differential_abundance$model[[record_source[[2L]]]], # KIT-053: the DA model that ran
        parameter = from_record(record_source[[1L]], record_source[[2L]]),
        NULL)
    for (variable in names(workflowRecordReportSources)) {
        source <- workflowRecordReportSources[[variable]]
        # KIT-031: a variable may list record sources for more than one route; the first one the record carries wins,
        # and the variable's kind is that source's (the last listed when none resolves).
        candidates <- if (is.list(source$record)) source$record else list(source$record)
        value <- NULL
        kind <- source_kind(candidates[[length(candidates)]])
        for (candidate in candidates) {
            value <- source_value(candidate)
            if (!is.null(value)) { kind <- source_kind(candidate); break }
        }
        if (!is.null(value) && is.atomic(value) && length(value) == 1L && !is.na(value)) {
            current <- params[[variable]]
            # A parameter keeps the type the report's parser gave it (KIT-033); a software field or an outcome is
            # taken as the record has it, because the parser's value for those is often a parse artefact (a
            # logical TRUE for "Best k value" on the real journey) that would coerce the number away.
            params[[variable]] <- if (kind %in% c("software", "outcomes", "model")) value else
                if (is.logical(current)) as.logical(value) else if (is.numeric(current)) as.numeric(value) else value
        } else if (kind %in% c("software", "outcomes", "model")) {
            # A record without the field (written before KIT-038) leaves the report's own value, or "not recorded".
            if (is.null(params[[variable]])) params[[variable]] <- "not recorded"
        } else if (!is.null(source$file) && is.null(file_params[[source$file[[1L]]]][[source$file[[2L]]]]) && !is.null(params[[variable]]) &&
            !all(is.na(params[[variable]]))) {
            shown <- c(shown, sprintf("%s = %s", variable, paste(format(params[[variable]]), collapse = ", ")))
        }
    }
    params <- workflowRecordEnrichmentSettings(params, record)
    # KIT-341: the methods sentence for the samples the analyst removed (none for a record without a removal).
    removal <- workflowSampleRemovalSummary(record)
    if (!is.null(removal)) params$sample_removal_methods <- removal$methods
    params$record_present <- TRUE
    params <- workflowRecordUnrunSteps(params, record, reportStepFacts(dirname(record_path))$complete)
    params$record_defaults_note <- if (length(shown)) paste0(" Parameter not recorded; default shown: ", paste(shown, collapse = "; "), ".") else ""
    params
}

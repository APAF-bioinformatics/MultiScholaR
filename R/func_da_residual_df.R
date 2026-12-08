# KIT-331 (VAL-810): the residual degrees of freedom of the differential model, shown and recorded, never a refusal.
# Residual df = the samples the model is fitted on, minus the parameters it fits (the rank of the model matrix; the
# legacy route's removed RUV factors also leave the df, VAL-499), itemised by term. A design-level number: a feature
# with missing values has fewer, so it is an upper bound per feature. Nothing here raises a condition on account of
# the count, and no DA, RUV or contrast function reads it.

#' Residual degrees of freedom below which the app warns (a judgement, not a standard; VAL-810).
#' @noRd
DA_RESIDUAL_DF_WARN_BELOW <- 4L

#' The chance of a warning that batch is followed, over all k factors together, which the proposed reference level is
#' set for (level 1 - rate / k). KIT-331 OQ-2 is the owner's to answer; the level used is stored with every record.
#' @noRd
DA_RESIDUAL_DF_BATCH_FAMILY_RATE <- 0.05

#' Terms of the model that are the unwanted-variation factors (`W1`, `W_1`).
#' @noRd
DA_RESIDUAL_DF_FACTOR_PATTERN <- "^W_?[0-9]+$"

#' The 95 % range of one feature's true variance as a multiple of its estimate at `df` residual degrees of freedom.
#' @param df A number. @return `c(low, high)`, or NULL below 1 df.
#' @noRd
daResidualDfRange <- function(df) {
    if (!is.finite(df) || df < 1) return(NULL)
    df / stats::qchisq(c(0.975, 0.025), df)
}

#' `none` (no test is possible), `low` (below the warning limit) or `ok`.
#' @noRd
daResidualDfLevel <- function(df) {
    if (!is.finite(df) || df <= 0) "none" else if (df < DA_RESIDUAL_DF_WARN_BELOW) "low" else "ok"
}

#' The term of each model-matrix column: the formula's term label of its `assign` entry, else (a matrix subset drops the
#' attribute) the longest term label the column name starts with, else the column name itself.
#' @noRd
daResidualDfColumnTerms <- function(x, term_labels) {
    columns <- colnames(x)
    assign <- attr(x, "assign")
    by_assign <- if (!is.null(assign) && length(assign) == ncol(x)) {
        ifelse(assign == 0L, "(Intercept)", term_labels[pmax(assign, 1L)])
    } else rep(NA_character_, ncol(x))
    by_name <- vapply(columns, function(column) {
        if (column %in% c("(Intercept)", "X.Intercept.")) return("(Intercept)")
        hits <- term_labels[startsWith(column, term_labels)]
        if (length(hits)) hits[which.max(nchar(hits))] else column
    }, character(1L), USE.NAMES = FALSE)
    ifelse(is.na(by_assign), by_name, by_assign)
}

#' The batch's association with each unwanted-variation factor of the fitted matrix, against the reference at the
#' level 1 - 0.05 / k (the reference of `ruvDiagD6`, redrawn on the fitted samples; D6 itself is not changed).
#' @param W The factors, samples in rows. @param batch The batch label of each row.
#' @return A list of numbers and names only.
#' @noRd
daResidualDfBatchTracking <- function(W, batch, draws = RUV_DIAGNOSTICS_REFERENCE_DRAWS) {
    W <- as.matrix(W)
    k <- ncol(W)
    level <- 1 - DA_RESIDUAL_DF_BATCH_FAMILY_RATE / k
    association <- unname(ruvFactorGroupAssociations(W, batch))
    list(k = k, level = level, draws = as.integer(draws), seed = RUV_DESIGN_REFERENCE_SEED,
        reference = ruvDesignCorrelationReference(batch, 1L, draws = draws, level = level),
        associations = association, largest_factor = which.max(association), largest = max(association))
}

#' The record of one model matrix (the shared core of the exact and the planned count).
#' @param x The model matrix of the fit (samples in rows), with `assign` when it still has it.
#' @param term_labels The formula's term labels.
#' @param group_column,batch_column The columns that are the groups and the declared batch.
#' @param factor_pattern The names of the unwanted-variation factors.
#' @param removed_k The factors the legacy route removed from the corrected values (taken from the df, VAL-499).
#' @param units The biological unit of each row when the design declares technical replicates, else NULL.
#' @param batch_labels The batch label of each row, for the batch tracking.
#' @param planned_k The factors a plan will add to the matrix: counted as that many independent parameters.
#' @return The `da_residual_df` list.
#' @noRd
daModelResidualDfMatrix <- function(x, term_labels = character(), group_column = "group", batch_column = NULL,
                                    factor_pattern = DA_RESIDUAL_DF_FACTOR_PATTERN, removed_k = 0L, units = NULL,
                                    batch_labels = NULL, planned_k = 0L) {
    samples <- nrow(x)
    qr_x <- qr(x)
    rank <- qr_x$rank
    independent <- seq_len(ncol(x)) %in% qr_x$pivot[seq_len(rank)]
    column_terms <- daResidualDfColumnTerms(x, term_labels)
    role_of <- function(term) {
        if (identical(term, "(Intercept)") || identical(term, group_column)) "groups"
        else if (grepl(factor_pattern, term)) "ruv_factors"
        else if (!is.null(batch_column) && identical(term, batch_column)) "batch"
        else "other"
    }
    terms <- unique(column_terms)
    items <- data.frame(role = unname(vapply(terms, role_of, character(1L))), term = terms,
        parameters = unname(vapply(terms, function(term) sum(independent & column_terms == term), integer(1L))),
        row.names = NULL, stringsAsFactors = FALSE)
    planned_k <- as.integer(planned_k)
    if (planned_k > 0L) {
        items <- rbind(items, data.frame(role = "ruv_factors", term = "planned factors", parameters = planned_k,
            stringsAsFactors = FALSE))
    }
    removed_k <- as.integer(removed_k)
    parameters <- as.integer(rank) + planned_k
    residual_df <- as.integer(samples - parameters - removed_k)
    units_df <- if (!is.null(units)) ruvUnitResidualDf(x, units) else NA_integer_
    deciding <- min(residual_df, units_df, na.rm = TRUE)
    # plain lists, not a data frame: the saved DA value admits no classed object (`collectWorkflowNativeReferences`)
    rows <- lapply(seq_len(nrow(items)), \(i) list(role = items$role[[i]], term = items$term[[i]], parameters = items$parameters[[i]]))
    record <- list(status = "ok", samples = as.integer(samples), parameters = parameters, terms = rows,
        removed_k = removed_k, residual_df = residual_df)
    if (!is.na(units_df)) {
        record$residual_df_units <- as.integer(units_df)
        record$units <- length(unique(units))
    }
    record$level <- daResidualDfLevel(deciding)
    record$threshold <- DA_RESIDUAL_DF_WARN_BELOW
    range <- daResidualDfRange(deciding)
    if (!is.null(range)) {
        record$range_low <- range[[1L]]
        record$range_high <- range[[2L]]
    }
    record$redundant_columns <- colnames(x)[!independent]
    record$planned <- planned_k > 0L
    if (planned_k > 0L) record$saturated <- parameters > samples
    batch_terms <- items$parameters[items$role == "batch"]
    factor_columns <- grep(factor_pattern, colnames(x), value = TRUE)
    if (planned_k == 0L && sum(batch_terms) > 0L && length(factor_columns) && length(batch_labels) == samples) {
        tracking <- tryCatch(daResidualDfBatchTracking(x[, factor_columns, drop = FALSE], batch_labels),
            error = function(e) NULL)
        if (!is.null(tracking)) record$batch_tracking <- tracking
    }
    record
}

#' The record of a count that could not be made (a formula term absent from the design): a value, never an error.
#' @noRd
daResidualDfNotComputable <- function(reason) {
    list(status = "not_computable", reason = reason, threshold = DA_RESIDUAL_DF_WARN_BELOW)
}

#' Residual degrees of freedom of a model, from the design and formula the route fits (pure; nothing is raised).
#'
#' Builds the model matrix as the routes do (`model.frame` drops rows with a missing formula variable; the declared
#' batch is a factor of trimmed labels) and counts rows minus rank.
#' @param design The design table (sample names as row names). @param formula The model formula.
#' @param group_column,batch_column,factor_pattern,removed_k As `daModelResidualDfMatrix`.
#' @param technical_replicate_id The declared technical-replicate column, or NULL: with it the biological units are
#'   counted beside the samples.
#' @param samples Restricts the fit to these samples (the columns the data really has), or NULL.
#' @return The `da_residual_df` list; `status` `not_computable` with a `reason` when the matrix cannot be built.
#' @noRd
daModelResidualDf <- function(design, formula, group_column = "group", batch_column = NULL,
                              factor_pattern = DA_RESIDUAL_DF_FACTOR_PATTERN, removed_k = 0L,
                              technical_replicate_id = NULL, samples = NULL, planned_k = 0L) {
    tryCatch({
        design <- as.data.frame(design)
        if (!is.null(batch_column)) design <- ruvBatchFactorDesign(design, batch_column)
        model_formula <- stats::as.formula(formula)
        x <- stats::model.matrix(model_formula, stats::model.frame(model_formula, design))
        if (!is.null(samples)) x <- x[rownames(x) %in% samples, , drop = FALSE]
        term_labels <- attr(stats::terms(model_formula), "term.labels")
        units <- if (!is.null(technical_replicate_id)) {
            replicate <- resolveProtTechnicalReplicateBlock(design[rownames(x), , drop = FALSE], group_column,
                technical_replicate_id, check = FALSE)
            if (isTRUE(replicate$technical)) replicate$block
        }
        batch_labels <- if (!is.null(batch_column) && batch_column %in% names(design)) {
            as.character(design[rownames(x), batch_column])
        }
        daModelResidualDfMatrix(x, term_labels, group_column, batch_column, factor_pattern, removed_k, units,
            batch_labels, planned_k)
    }, error = function(e) daResidualDfNotComputable(conditionMessage(e)))
}

#' The count planned before the run: the formula without the factors, plus `k` factors counted as `k` independent
#' parameters (the estimated factors are generically independent of the design's terms; the run's exact value replaces
#' it). Above the samples the number is what was requested, not a rank capped at the samples (`saturated`).
#' @param k The number of unwanted-variation factors.
#' @inheritParams daModelResidualDf
#' @noRd
daModelResidualDfPlanned <- function(design, formula, k, group_column = "group", batch_column = NULL,
                                     factor_pattern = DA_RESIDUAL_DF_FACTOR_PATTERN, removed_k = 0L,
                                     technical_replicate_id = NULL, samples = NULL) {
    daModelResidualDf(design, formula, group_column, batch_column, factor_pattern, removed_k, technical_replicate_id,
        samples, planned_k = max(0L, as.integer(k)))
}

#' The record of an omics fit's own matrix (lipidomics, metabolomics, transcriptomics: the shared per-contrast kernel):
#' the matrix actually fitted, `fit$design`, after `model.frame` dropped rows and the samples the data shares; the
#' itemisation from the formula's terms. A failure is a `not_computable` value, so the DA never stops on the record.
#' @param fit The uncontrasted fit (`MArrayLM` or `DGEGLM`). @param design The design table the fit read.
#' @param formula_string The formula the fit used. @param sample_id The design's sample column.
#' @param group_id,technical_replicate_id The object's declared columns.
#' @inheritParams daModelResidualDfMatrix
#' @noRd
omicsDaResidualDfRecord <- function(fit, design, formula_string, sample_id, group_id = "group",
                                    technical_replicate_id = NULL, batch_column = NULL, removed_k = 0L) {
    tryCatch({
        x <- fit$design
        design <- as.data.frame(design)
        if (sample_id %in% names(design)) rownames(design) <- as.character(design[[sample_id]])
        term_labels <- attr(stats::terms(stats::as.formula(formula_string)), "term.labels")
        units <- if (!is.null(technical_replicate_id) && !is.null(group_id)) {
            replicate <- resolveProtTechnicalReplicateBlock(design[rownames(x), , drop = FALSE], group_id,
                technical_replicate_id, check = FALSE)
            if (isTRUE(replicate$technical)) replicate$block
        }
        batch_labels <- if (!is.null(batch_column) && batch_column %in% names(design)) {
            trimws(as.character(design[rownames(x), batch_column]))
        }
        daModelResidualDfMatrix(x, term_labels, group_id %||% "group", batch_column, DA_RESIDUAL_DF_FACTOR_PATTERN,
            removed_k, units, batch_labels)
    }, error = function(e) daResidualDfNotComputable(conditionMessage(e)))
}

#' The records of a DA model record, whichever shape it has: one entry (proteomics), or one per assay (lipidomics,
#' metabolomics, transcriptomics); in memory or read back from JSON (`simplifyVector = FALSE`: the `terms` table comes
#' back as row lists and length-one vectors are unboxed). An earlier record has none.
#' @param model The DA model record (`analyses$differential_abundance$model`).
#' @return A named list of normalised entries, empty when the record has none.
#' @noRd
daResidualDfEntries <- function(model) {
    value <- model[["da_residual_df", exact = TRUE]]
    if (is.null(value)) return(list())
    entries <- if (!is.null(value[["status", exact = TRUE]])) list(all = value) else value
    lapply(entries, function(entry) {
        entry$terms <- if (is.data.frame(entry$terms)) entry$terms else if (length(entry$terms)) {
            do.call(rbind, lapply(entry$terms, function(row) as.data.frame(row, stringsAsFactors = FALSE)))
        } else data.frame(role = character(), term = character(), parameters = integer())
        entry
    })
}

#' The lines of one record: the itemised sentence always, then the warning of its level (W1 for 1 to 3 left, W0 for none).
#' Drafts for the owner (VAL-41); numbers go through `formatRuvDiagnosticNumber`, the words are the texts table's.
#' @param entry One normalised entry (`daResidualDfEntries`). @param texts `omicGuiRuvTexts()`. @param features The
#'   omic's features in words (`proteins`, `genes`, `lipids`, `metabolites`).
#' @return A character vector.
#' @noRd
daResidualDfLines <- function(entry, texts, features) {
    number <- function(value, type = "count") formatRuvDiagnosticNumber(as.numeric(value), type)
    if (!identical(entry$status, "ok")) return(sprintf(texts[["da_df_not_computable"]], as.character(entry$reason %||% "unknown")))
    amount <- function(role) sum(as.numeric(entry$terms$parameters[entry$terms$role == role]))
    other <- entry$terms$term[entry$terms$role == "other" & as.numeric(entry$terms$parameters) > 0]
    other_text <- paste0(number(amount("other")), if (length(other)) sprintf(" (%s)", paste(other, collapse = ", ")) else "")
    df <- as.numeric(entry$residual_df)
    itemised <- sprintf(texts[["da_df_itemised"]], number(df), number(entry$samples), number(entry$parameters + entry$removed_k),
        number(amount("groups")), number(amount("ruv_factors") + entry$removed_k), number(amount("batch")), other_text)
    units <- if (!is.null(entry$residual_df_units)) sprintf(texts[["da_df_units"]], number(entry$units),
        number(entry$residual_df_units))
    deciding <- min(df, as.numeric(entry$residual_df_units %||% Inf))
    feature <- sub("s$", "", features)
    range <- daResidualDfRange(deciding)
    warning <- if (identical(entry$level, "none")) {
        sprintf(texts[["da_df_none"]], number(entry$samples - df), number(entry$samples))
    } else if (identical(entry$level, "low")) {
        sprintf(texts[["da_df_low"]], number(deciding), if (deciding == 1) "degree" else "degrees",
            if (deciding == 1) "is" else "are", feature, number(deciding), number(range[[1L]], "ratio"),
            number(range[[2L]]), features)
    }
    c(itemised, units, warning)
}

#' The report paragraph of the DA model's residual degrees of freedom (all seven templates, one call each): empty for a
#' record made before KIT-331. One block per assay where the record has one per assay.
#' @param model The record's DA model. @param texts,features As `daResidualDfLines`.
#' @return One string, empty when there is nothing to say.
#' @noRd
daResidualDfReportText <- function(model, texts, features) {
    entries <- daResidualDfEntries(model)
    if (!length(entries)) return("")
    blocks <- vapply(names(entries), function(name) {
        lines <- paste(daResidualDfLines(entries[[name]], texts, features), collapse = " ")
        if (identical(name, "all")) lines else paste0(name, ": ", lines)
    }, character(1L))
    paste(blocks, collapse = "\n\n")
}

#' The same, from the folder that holds `analysis_record.json` (what a report template has): "" without a readable record.
#' @noRd
daResidualDfReportParagraph <- function(source_dir, features) {
    path <- if (is.null(source_dir)) "" else file.path(source_dir, "analysis_record.json")
    record <- if (nzchar(path) && file.exists(path)) tryCatch(jsonlite::read_json(path, simplifyVector = FALSE),
        error = function(e) NULL)
    model <- record$analyses$differential_abundance$model
    if (is.null(model)) return("")
    text <- daResidualDfReportText(model, omicGuiRuvTexts(features), features)
    if (nzchar(text)) paste0("\n\n", text) else ""
}

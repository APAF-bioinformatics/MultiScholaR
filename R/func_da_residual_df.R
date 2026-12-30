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
                                    batch_labels = NULL, planned_k = 0L, no_replication = FALSE) {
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
    # what the routes do (VAL-814): no test where the samples have no df, or the units have none and the model holds factors
    record$no_test <- residual_df <= 0L || (!is.na(units_df) && units_df < 1L && any(grepl(factor_pattern, colnames(x))))
    if (isTRUE(no_replication)) {
        # every group is one biological unit measured several times: no test, as the replicates are never independent samples
        record$no_test <- TRUE
        record$no_biological_replication <- TRUE
        record$level <- "none"
    }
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
                              technical_replicate_id = NULL, samples = NULL, planned_k = 0L, replicates_averaged = FALSE) {
    tryCatch({
        raw <- as.data.frame(design)
        design <- asOmicsDesignLabels(raw)
        if (!is.null(batch_column)) design <- ruvBatchFactorDesign(design, batch_column)
        model_formula <- stats::as.formula(formula)
        x <- stats::model.matrix(model_formula, stats::model.frame(model_formula, design))
        if (!is.null(samples)) x <- x[rownames(x) %in% samples, , drop = FALSE]
        term_labels <- attr(stats::terms(model_formula), "term.labels")
        no_replication <- FALSE
        units <- if (!is.null(technical_replicate_id)) {
            replicate <- resolveProtTechnicalReplicateBlock(design[rownames(x), , drop = FALSE], group_column,
                technical_replicate_id, check = FALSE)
            no_replication <- identical(replicate$reason, "spanned_by_design")
            if (isTRUE(replicate$technical)) replicate$block
        }
        batch_labels <- if (!is.null(batch_column) && batch_column %in% names(design)) {
            as.character(design[rownames(x), batch_column])
        }
        # KIT-434 (B1): an averaged fit is the model on the unit means (`averageReplicateDesign`), tested on the units: its
        # samples are the units and its residual degrees of freedom those of the unit model, so no separate units count
        if (isTRUE(replicates_averaged) && !is.null(units)) {
            x <- averageReplicateDesign(x, replicateUnitIds(units))
            units <- NULL
            batch_labels <- NULL
        }
        daResidualDfColumnUse(daModelResidualDfMatrix(x, term_labels, group_column, batch_column, factor_pattern,
            removed_k, units, batch_labels, planned_k, no_replication), raw, model_formula, design)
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
    # VAL-1257: pooled and QC samples are not in the differential model, nor are blank and empty ones.
    daModelResidualDf(omicsOrdinaryRows(design), formula, group_column, batch_column, factor_pattern, removed_k,
        technical_replicate_id, samples, planned_k = max(0L, as.integer(k)))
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
        # KIT-434 (B1): an averaged fit's design is the unit-level matrix; it is counted on its units, with no replicate blocks
        averaged <- isTRUE(fit$replicate_averaging$replicates_averaged)
        design <- as.data.frame(design)
        if (sample_id %in% names(design)) rownames(design) <- as.character(design[[sample_id]])
        term_labels <- attr(stats::terms(stats::as.formula(formula_string)), "term.labels")
        no_replication <- FALSE
        units <- if (!averaged && !is.null(technical_replicate_id) && !is.null(group_id)) {
            replicate <- resolveProtTechnicalReplicateBlock(design[rownames(x), , drop = FALSE], group_id,
                technical_replicate_id, check = FALSE)
            no_replication <- identical(replicate$reason, "spanned_by_design")
            if (isTRUE(replicate$technical)) replicate$block
        }
        batch_labels <- if (!averaged && !is.null(batch_column) && batch_column %in% names(design)) {
            trimws(as.character(design[rownames(x), batch_column]))
        }
        daResidualDfColumnUse(daModelResidualDfMatrix(x, term_labels, group_id %||% "group", batch_column,
            DA_RESIDUAL_DF_FACTOR_PATTERN, removed_k, units, batch_labels, no_replication = no_replication),
            design, stats::as.formula(formula_string))
    }, error = function(e) daResidualDfNotComputable(conditionMessage(e)))
}

#' A record with what the model made of each column of the formula that holds numbers: `labels` (one level per value)
#' or `number`. Records without such a column are unchanged.
#' @param record A `daModelResidualDfMatrix` value. @param design The design table as given. @param formula The model
#' formula. @param used The design table as the fit reads it.
#' @noRd
daResidualDfColumnUse <- function(record, design, formula, used = asOmicsDesignLabels(design)) {
    columns <- daFormulaNumberColumns(design, formula)
    if (!length(columns)) return(record)
    record$number_columns <- daNumberColumnUse(columns, used, formula)
    record
}

#' What the model makes of each column, from the classes of the model's own variables: a column is a `number` when a
#' variable of the model that reads it holds numbers (`age`, `log2(age)`, `poly(age, 2)`), and `labels` otherwise
#' (`donor` as text, `factor(plate)`). `form` names the variables that are not the column itself.
#' @noRd
daNumberColumnUse <- function(columns, used, formula) {
    frame <- stats::model.frame(formula, as.data.frame(used), na.action = stats::na.pass)
    variables <- names(frame)
    # the variables as the model's own terms hold them: a name with a space is not read back from its text
    reads <- lapply(as.list(attr(attr(frame, "terms"), "variables"))[-1L], all.vars)
    lapply(columns, function(column) {
        of_column <- variables[vapply(reads, function(read) column %in% read, NA)]
        as_number <- of_column[vapply(of_column, function(variable) is.numeric(frame[[variable]]), NA)]
        plain <- c(column, paste0("`", column, "`"))
        form <- setdiff(as_number, plain)
        direct <- length(form) > 0L && any(as_number %in% plain)
        if (!length(as_number)) {
            # `factor(plate)` is the column as labels; anything else (`cut(age, 2)`, `I(age > 40)`) makes its own groups
            same <- unlist(lapply(c("factor", "as.factor", "as.character", "ordered", "as.ordered"),
                function(wrapper) sprintf("%s(%s)", wrapper, plain)))
            form <- setdiff(of_column, c(plain, same))
        }
        c(list(column = column, use = if (length(as_number)) "number" else "labels"),
            if (length(form)) list(form = paste(form, collapse = ", ")), if (direct) list(direct = TRUE))
    })
}

#' The columns of the formula that hold numbers only. The unwanted-variation factors are the app's own numbers, not a
#' column of the user's: nothing is said about them.
#' @inheritParams daResidualDfColumnUse
#' @noRd
daFormulaNumberColumns <- function(design, formula) {
    holds_numbers <- function(column) {
        values <- trimws(as.character(design[[column]]))
        values <- values[!is.na(values) & nzchar(values)]
        length(values) > 0L && !anyNA(suppressWarnings(as.numeric(values)))
    }
    named <- grep(DA_RESIDUAL_DF_FACTOR_PATTERN, intersect(all.vars(formula), names(design)), value = TRUE, invert = TRUE)
    Filter(holds_numbers, named)
}

#' Before a run: how the next analysis will use each column of numbers in the formula, in the words of the run's own
#' notes. Empty without a design or a formula that can be read.
#' @param design The session's design table. @param formula The formula text.
#' @return A character vector.
#' @noRd
daPlannedColumnUseLines <- function(design, formula) {
    if (!is.data.frame(design) || !nrow(design) || !omicsDesignScalarString(formula)) return(character())
    tryCatch({
        model <- stats::as.formula(formula)
        design <- as.data.frame(design)
        columns <- daFormulaNumberColumns(design, model)
        if (!length(columns)) return(character())
        daModelNoteLines(list(number_columns = daNumberColumnUse(columns, asOmicsDesignLabels(design), model)))
    }, error = function(e) character())
}

#' The plain notes of one record, shown, recorded and reported: model columns left out because they repeat others
#' (VAL-1258), and how each column of numbers was used (VAL-1259). DRAFT wording.
#' @param entry One entry of `daResidualDfEntries`, or a record. @return A character vector.
#' @noRd
daModelNoteLines <- function(entry) {
    repeated <- as.character(unlist(entry$redundant_columns))
    left_out <- if (length(repeated)) {
        sprintf(paste("The model column%s %s repeat%s what the other columns of the model already hold, so %s left out",
            "of the fit."), if (length(repeated) > 1L) "s" else "", paste(sprintf("'%s'", repeated), collapse = ", "),
            if (length(repeated) > 1L) "" else "s", if (length(repeated) > 1L) "they were" else "it was")
    }
    c(left_out, vapply(entry$number_columns, function(item) {
        if (!is.null(item$form) && identical(item$use, "labels")) {
            sprintf("'%s' is used through %s in the model formula, as categories and not as a number.", item$column,
                item$form)
        } else if (!is.null(item$form)) {
            sprintf("'%s' is used as a number, %sthrough %s in the model formula.", item$column,
                if (isTRUE(item$direct)) "as it is and " else "", item$form)
        } else if (identical(item$use, "labels")) {
            sprintf("'%s' holds numbers and is used as labels: each number is its own level.", item$column)
        } else {
            sprintf(paste("'%s' is used as a number: the model fits one straight-line effect of it. To use it as labels",
                "(when its values are names rather than amounts), write them as text (for example donor1, donor2) in the",
                "design file and import the design again."), item$column)
        }
    }, character(1L)))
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
daResidualDfLines <- function(entry, texts, features, batch = TRUE) {
    if (!is.data.frame(entry$terms)) entry <- daResidualDfEntries(list(da_residual_df = entry))[[1L]]
    number <- function(value, type = "count") formatRuvDiagnosticNumber(as.numeric(value), type)
    if (!identical(entry$status, "ok")) return(sprintf(texts[["da_df_not_computable"]], as.character(entry$reason %||% "unknown")))
    amount <- function(role) sum(as.numeric(entry$terms$parameters[entry$terms$role == role]))
    other <- entry$terms$term[entry$terms$role == "other" & as.numeric(entry$terms$parameters) > 0]
    df <- as.numeric(entry$residual_df)
    counts <- c(amount("groups"), amount("ruv_factors") + entry$removed_k, amount("batch"), amount("other"))
    nouns <- c("group mean", "unwanted-variation factor", "batch term", "other term")
    terms <- paste0(vapply(counts, number, character(1)), " ", nouns, ifelse(counts == 1, "", "s"))
    if (length(other)) terms[[4L]] <- sprintf("%s (%s)", terms[[4L]], paste(other, collapse = ", "))
    terms <- terms[counts > 0]
    subtracted <- if (length(terms) > 1L) paste(paste(utils::head(terms, -1L), collapse = ", "), "and", utils::tail(terms, 1L)) else
        if (length(terms)) terms else "no fitted value"
    itemised <- paste(c(sprintf(texts[["da_df_itemised"]], number(df), number(entry$samples), subtracted),
        if (df > 0 && !isTRUE(entry$no_test)) texts[["da_df_advice"]]), collapse = " ")
    units <- if (!is.null(entry$residual_df_units)) sprintf(texts[["da_df_units"]], number(entry$units),
        number(entry$residual_df_units))
    deciding <- min(df, as.numeric(entry$residual_df_units %||% Inf))
    feature <- sub("s$", "", features)
    range <- daResidualDfRange(deciding)
    warning <- if (isTRUE(entry$no_biological_replication)) {
        texts[["da_df_none_replication"]]
    } else if (identical(entry$level, "none") && df > 0 && !is.null(entry$residual_df_units) && isFALSE(entry$no_test)) {
        # the model was tested as before (no factors, or today's sweep): said, not W0
        sprintf(texts[["da_df_units_tested"]], number(entry$samples), number(entry$units))
    } else if (identical(entry$level, "none") && df > 0 && !is.null(entry$residual_df_units)) {
        sprintf(texts[["da_df_none_units"]], number(entry$samples), number(entry$units))
    } else if (identical(entry$level, "none")) {
        sprintf(texts[["da_df_none"]], number(entry$samples - df), number(entry$samples))
    } else if (identical(entry$level, "low")) {
        sprintf(texts[["da_df_low"]], number(deciding), if (deciding == 1) "degree" else "degrees",
            if (deciding == 1) "is" else "are", feature, number(deciding), number(range[[1L]], "ratio"),
            number(range[[2L]]), features)
    }
    c(itemised, units, warning, if (isTRUE(batch)) daResidualDfBatchLines(entry$batch_tracking, texts))
}

#' Warning 2 (VAL-813): one sentence per factor whose association with the batch in the model is above the reference
#' taken at level 1 - 0.05/k. Never acts on the run. Empty without a record of the tracking.
#' @param tracking The record's `batch_tracking` (in memory or read back from JSON). @param texts As `daResidualDfLines`.
#' @noRd
daResidualDfBatchLines <- function(tracking, texts) {
    if (is.null(tracking)) return(character())
    association <- as.numeric(unlist(tracking$associations))
    reference <- as.numeric(tracking$reference)
    k <- as.integer(tracking$k)
    if (!length(association) || length(reference) != 1L || is.na(reference) || is.na(k) || k < 1L) return(character())
    followed <- which(!is.na(association) & association > reference)
    if (!length(followed)) return(character())
    rate <- 100 * (1 - (1 - DA_RESIDUAL_DF_BATCH_FAMILY_RATE / k)^k)
    vapply(followed, function(j) sprintf(texts[["da_df_batch_followed"]], formatRuvDiagnosticNumber(j, "count"),
        formatRuvDiagnosticNumber(association[[j]], "ratio"), formatRuvDiagnosticNumber(reference, "ratio"),
        formatRuvDiagnosticNumber(k, "count"), formatRuvDiagnosticNumber(rate / 100, "percent")), character(1L))
}

#' Stored results fitted before a column of numbers was read as labels (VAL-1259). A DA model record names
#' `design_columns` when the label rule shaped it; one that does not was fitted with such a column as a measurement, which
#' a replay of it does too. With two different numbers both readings give the same model, so nothing is added.
#' @param model The DA model record. @param design The design the results were fitted on, or NULL when it cannot be read.
#' @param formula The formula fitted, or NULL when the record holds none.
#' @return Fields for the model record: `fitted_as_numbers` (column names), `fitted_as_numbers_unknown`, or none.
#' @noRd
daEarlierNumberColumns <- function(model, design, formula = model[["formula_used", exact = TRUE]]) {
    if (identical(as.character(unlist(model[["design_columns", exact = TRUE]])), "labels")) return(list())
    columns <- tryCatch({
        design <- as.data.frame(design)
        stopifnot(nrow(design) > 0L)
        Filter(function(column) length(unique(stats::na.omit(design[[column]]))) > 2L,
            omicsDesignNumberLabelColumns(design, as.character(unlist(formula))[[1L]]))
    }, error = function(e) NULL)
    if (is.null(columns)) return(list(fitted_as_numbers_unknown = TRUE))
    if (length(columns)) list(fitted_as_numbers = columns) else list()
}

#' The sentence that goes with such results, on the analysis page and in the reports; none for any other record.
#' @param model The DA model record, in memory or read back from JSON.
#' @noRd
daEarlierNumberColumnLine <- function(model) {
    if (isTRUE(model[["fitted_as_numbers_unknown", exact = TRUE]])) {
        return("The app cannot tell whether these results used the numbers in the design as measurements or as labels.")
    }
    columns <- as.character(unlist(model[["fitted_as_numbers", exact = TRUE]]))
    if (!length(columns)) return(character())
    sprintf(paste("These results were fitted with the numbers in %s used as a measurement (one straight-line effect).",
        "A new run treats them as labels, so p-values can change."), paste(sprintf("'%s'", columns), collapse = " and "))
}

#' The report paragraph of the DA model's residual degrees of freedom (all seven templates, one call each): empty for a
#' record made before KIT-331. One block per assay where the record has one per assay.
#' @param model The record's DA model. @param texts,features As `daResidualDfLines`.
#' @return One string, empty when there is nothing to say.
#' @noRd
daResidualDfReportText <- function(model, texts, features) {
    entries <- daResidualDfAgreeing(daResidualDfEntries(model), texts, features, batch = TRUE)
    refused <- c(daEarlierNumberColumnLine(model), daNotEstimableLines(model[["not_estimable", exact = TRUE]]))
    if (!length(entries)) return(paste(refused, collapse = "\n\n"))
    blocks <- vapply(names(entries), function(name) {
        lines <- paste(c(daResidualDfLines(entries[[name]], texts, features), daModelNoteLines(entries[[name]])), collapse = " ")
        if (identical(name, "all")) lines else paste0(name, ": ", lines)
    }, character(1L))
    paste(c(blocks, refused), collapse = "\n\n")
}

#' The same, from the folder that holds `analysis_record.json` (what a report template has): "" without a readable record.
#' @noRd
daResidualDfReportParagraph <- function(source_dir, features) {
    if (reportMadeWithoutRecord(source_dir)) return("\n\nThe residual degrees of freedom of the model are not recorded.")
    path <- if (is.null(source_dir)) "" else file.path(source_dir, "analysis_record.json")
    record <- if (nzchar(path) && file.exists(path)) tryCatch(jsonlite::read_json(path, simplifyVector = FALSE),
        error = function(e) NULL)
    model <- record$analyses$differential_abundance$model
    if (is.null(model)) return("")
    text <- daResidualDfReportText(model, omicGuiRuvTexts(features), features)
    if (nzchar(text)) paste0("\n\n", text) else ""
}

# KIT-331 (VAL-814, owner 2026-12-09): a model with no residual degree of freedom is not refused at DA time. The fold
# changes are kept and the statistics are missing. These three helpers are the one place that builds that result.

#' Does a limma fit leave no residual degree of freedom (design level)?
#' @param fit An `MArrayLM` that holds its model matrix as `design` (and `ruv_removed_k` when RUV factors were removed).
#' @return `TRUE` when samples minus the rank of the model matrix minus the removed factors is 0 or below.
#' @noRd
daFitHasNoResidualDf <- function(fit) {
    if (isTRUE(fit$da_no_test)) return(TRUE) # no residual df between the biological units (daUnitsHaveNoResidualDf)
    x <- fit$design
    if (!is.matrix(x) || !nrow(x) || !ncol(x)) return(FALSE)
    k <- suppressWarnings(as.integer(fit$ruv_removed_k %||% 0L))
    if (length(k) != 1L || is.na(k)) k <- 0L
    nrow(x) - qr(x)$rank - k <= 0L
}

#' The moderated-fit stand-in of a model with no residual degree of freedom: no t, p or log-odds.
#' @param fit The contrasted `MArrayLM`.
#' @return The fit with missing `t`, `p.value`, `lods` and `s2.post`, flagged `no_test`.
#' @noRd
daNoTestModeratedFit <- function(fit) {
    blank <- matrix(NA_real_, nrow(fit$coefficients), ncol(fit$coefficients), dimnames = dimnames(fit$coefficients))
    fit$t <- blank
    fit$p.value <- blank
    fit$lods <- blank
    fit$no_test <- TRUE
    fit
}

#' One contrast's table when nothing can be tested: the fold change and the mean kept, the statistics missing.
#' @param fit A `daNoTestModeratedFit`.
#' @param coef The contrast (name or position).
#' @param treat `TRUE` for the TREAT layout, which has no `B` column.
#' @return A data frame with the `topTable` columns.
#' @noRd
daNoTestTable <- function(fit, coef, treat = FALSE) {
    lfc <- fit$coefficients[, coef]
    mean_value <- fit$ruv_amean_observed %||% fit$Amean
    if (is.null(mean_value)) mean_value <- rep(NA_real_, length(lfc))
    out <- data.frame(logFC = as.numeric(lfc), AveExpr = as.numeric(mean_value), t = NA_real_, P.Value = NA_real_,
        adj.P.Val = NA_real_, row.names = rownames(fit$coefficients))
    if (!isTRUE(treat)) out$B <- NA_real_
    out
}

# KIT-331 Part B: the lines as tags (DA tab, design tab, RUV tab). Drafts for the owner (VAL-41/VAL-816).

#' The residual-df lines of one or more records as tags: the itemised sentence (and the units' line) as plain text, the
#' warnings (W1, W0, W2) in the existing `ruv-design-warning` alert.
#' @param entries Named list of normalised entries (`daResidualDfEntries`). @param texts,features As `daResidualDfLines`.
#' @param batch Whether warning 2 is included (it is shown only under the RUV design gate).
#' @param lead A sentence put before each plain line (the planned lines say "before the run"), or NULL.
#' @return A tag, or NULL without entries.
#' @noRd
daResidualDfTags <- function(entries, texts, features, batch = FALSE, lead = NULL, said = character()) {
    if (!length(entries)) return(NULL)
    entries <- daResidualDfAgreeing(entries, texts, features, batch)
    several <- length(entries) > 1L
    blocks <- lapply(names(entries), function(name) {
        entry <- entries[[name]]
        lines <- daResidualDfLines(entry, texts, features, batch = batch)
        plain <- if (identical(entry$status, "ok")) 1L + as.integer(!is.null(entry$residual_df_units)) else length(lines)
        prefix <- if (several) paste0(name, ": ")
        c(lapply(seq_along(lines), function(i) {
            text <- paste0(prefix, if (i <= plain && i == 1L) lead, lines[[i]])
            if (i <= plain) shiny::tags$p(text) else
                shiny::tags$p(class = "ruv-design-warning", role = "alert", shiny::tags$strong(text))
        }), lapply(setdiff(daModelNoteLines(entry), said), function(note) shiny::tags$p(paste0(prefix, note))))
    })
    shiny::tags$div(class = "da-residual-df", `aria-live` = "polite", unlist(blocks, recursive = FALSE))
}

#' G4-14: one entry, without an assay's name, when every assay would say the same.
#' @param entries Named entries. @param texts,features,batch As `daResidualDfLines`. @return `entries`, or the first as `all`.
#' @noRd
daResidualDfAgreeing <- function(entries, texts, features, batch = FALSE) {
    if (length(entries) < 2L) return(entries)
    said <- lapply(entries, function(entry) list(daResidualDfLines(entry, texts, features, batch = batch), daModelNoteLines(entry)))
    if (length(unique(said)) == 1L) list(all = entries[[1L]]) else entries
}

#' The planned count as tags for a design and a formula, with k factors to come (design tab: k = 0).
#' @param design The design table. @param formula The formula text. @param features The omic's features in words.
#' @param k,group_column,batch_column As `daModelResidualDfPlanned`. @param lead A sentence before the line.
#' @return A tag, or NULL without a design or formula.
#' @noRd
daPlannedResidualDfTags <- function(design, formula, features, k = 0L, group_column = "group", batch_column = "batch", lead = NULL,
                                    assay = "all") {
    if (!is.data.frame(design) || !nrow(design) || !is.character(formula) || length(formula) != 1L || !nzchar(trimws(formula))) {
        return(NULL)
    }
    entry <- daModelResidualDfPlanned(design, formula, k, group_column, batch_column)
    daResidualDfTags(stats::setNames(list(entry), assay), omicGuiRuvTexts(features), features, batch = FALSE, lead = lead)
}

#' The DA tab's lines of the residual degrees of freedom of the run in the head's record (an ungated slot; warning 2 is
#' added only under the RUV design gate). NULL before a run, without a session owner, or for a record from before KIT-331.
#' @param manager The bus's state manager. @param omic The tab's omic.
#' @param said Notes the page already shows above (`daPlannedColumnUseLines`), not repeated.
#' @noRd
omicDaResidualDfTags <- function(manager, omic = NULL, said = character()) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    record <- tryCatch(buildWorkflowAnalysisRecord(manager), error = function(error) NULL)
    model <- record$analyses$differential_abundance$model
    features <- omicsDesignControlListFeatures(omic %||% "")
    entries <- daResidualDfEntries(model)
    lines <- daResidualDfTags(entries, omicGuiRuvTexts(features), features,
        batch = omicGuiRuvDesignEnabled(omic), said = said)
    # S-16 (approved 2026-12-29): with several assays, what the p-values are adjusted over is said
    if (length(entries) > 1L) lines <- shiny::tagList(lines, shiny::tags$p(sprintf(
        "p-values are adjusted within each assay (%s), not across them.", paste(names(entries), collapse = ", "))))
    earlier <- daEarlierNumberColumnLine(model)
    if (length(earlier)) lines <- shiny::tagList(shiny::tags$p(class = "da-fitted-as-numbers", earlier), lines)
    refused <- daNotEstimableLines(model[["not_estimable", exact = TRUE]])
    if (!length(refused)) return(lines)
    shiny::tagList(lapply(refused, function(line) {
        shiny::tags$p(class = "ruv-design-warning", role = "alert", shiny::tags$strong(line))
    }), lines)
}

#' Does a model with unwanted-variation factors leave no residual degree of freedom between the biological units of a
#' design with technical replicates (M28)? Only a model that holds factor columns is asked, as the stops it replaces were;
#' a design without factors tests as before. The test is then not run: the technical replicates are never treated as
#' independent samples (VAL-814, owner 2026-12-09: never refuse).
#' @param x The model matrix. @param block The biological unit of each row, or NULL.
#' @noRd
daUnitsHaveNoResidualDf <- function(x, block) {
    if (is.null(block) || !any(grepl(DA_RESIDUAL_DF_FACTOR_PATTERN, colnames(x)))) return(FALSE)
    units_df <- ruvUnitResidualDf(x, block)
    !is.na(units_df) && units_df < 1L
}

#' The notice that technical replicates were averaged per biological unit (KIT-434, VAL-998 B1/B2). DRAFT: the owner sets the
#' final wording. One notice per DA run: proteomics reads the manifest's model record, lipids and metabolites list the
#' assays affected. A negative estimate says the replicates were less alike than different samples and names the likely
#' cause (replicates measured in different runs with the run not in the design); a small positive one says they were only
#' slightly more alike, too little to model as a block; an estimate limpa could not make says so.
#' @param model The DA model record (`manifest$model`, or `analyses$differential_abundance$model`), in memory or from JSON.
#' @return One string, or NULL when no fit averaged.
#' @noRd
daReplicateAveragingNotice <- function(model) {
    records <- model[["replicate_averaging", exact = TRUE]]
    if (is.null(records) || !length(records)) return(NULL)
    if (!is.null(records[["replicates_averaged", exact = TRUE]])) records <- list(all = records)
    residual <- model[["da_residual_df", exact = TRUE]]
    sentence <- function(record, no_test) {
        if (!isTRUE(as.logical(record$replicates_averaged))) return(NULL)
        estimate <- suppressWarnings(as.numeric(record$consensus_correlation))
        units <- as.integer(record$n_units); measurements <- as.integer(record$n_measurements)
        lost <- sum(as.integer(record[["n_unit_not_tested_w", exact = TRUE]]), as.integer(record[["n_unit_not_tested_batch", exact = TRUE]]), na.rm = TRUE)
        cause <- if (is.na(estimate)) {
            "The correlation between the repeated measurements of the same sample (technical replicates) could not be estimated."
        } else if (estimate < 0) {
            sprintf(paste("The repeated measurements of the same sample (technical replicates) were less alike than measurements",
                "of different samples (estimated correlation %.2f). This often happens when replicates were measured in different",
                "runs and the run is not in the design: add the run to the design if it applies, and check the replicate labels."), estimate)
        } else {
            sprintf(paste("The repeated measurements of the same sample (technical replicates) were only slightly more alike than",
                "measurements of different samples (estimated correlation %.2f), too little to model them as a block reliably."), estimate)
        }
        outcome <- if (isTRUE(no_test)) {
            sprintf("The analysis therefore averaged the %d measurements into %d samples. No degree of freedom was left between those samples, so the fold changes are shown and nothing is tested.",
                measurements, units)
        } else {
            sprintf("The analysis therefore averaged the %d measurements into %d samples and tested those %d samples.", measurements, units, units)
        }
        paste0(cause, " ", outcome, if (lost > 0L) sprintf(paste(" %d features were not tested because the unit means could not estimate a RUV factor or the batch",
            "for them."), lost))
    }
    no_test_of <- function(name) {
        entry <- if (identical(name, "all")) residual else residual[[name]]
        isTRUE(as.logical(unlist(entry[["no_test", exact = TRUE]])))
    }
    texts <- Map(function(record, name) sentence(record, no_test_of(name)), records, names(records))
    keep <- !vapply(texts, is.null, logical(1L))
    if (!any(keep)) return(NULL)
    several <- length(records) > 1L || !identical(names(records), "all")
    paste(vapply(which(keep), function(i) paste0(if (several) paste0(names(records)[[i]], ": "), texts[[i]]), character(1L)), collapse = "\n")
}

#' Show the replicate-averaging notice once (KIT-434): from a DA model record; nothing when no fit averaged.
#' @noRd
notifyDaReplicateAveraging <- function(model) {
    text <- daReplicateAveragingNotice(model)
    if (is.null(text)) return(invisible(NULL))
    logger::log_warn(logger::skip_formatter(text))
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::showNotification(text, type = "warning", duration = NULL)
    invisible(text)
}

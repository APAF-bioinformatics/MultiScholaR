# KIT-103 W2: the design core of lipid, metab and trx (kit-103 scoping C1 to C5): the design
# validation, the formula, the sample discovery and initial design with its run order, the design
# edits and the save payload. Pure functions over tables and the omic's GUI configuration
# (`omicGuiConfig()$design`); the design module and builder (KIT-103 W4) keep the reactive state,
# the inputs and the notifications. Moved, with today's semantics, from mod_lipid_design_validation.R
# and mod_metab_design_validation.R (C1, C2), mod_lipid_design_builder_state_helpers.R and the metab
# builder server's closure (C3, C5) and mod_lipid_design_builder_action_helpers.R (C4), as at
# 70af7bb4. The commit and the design import are in R/utils_workflow_omics_design.R. The
# `DEBUG66` console messages are not kept (KIT-103 D5). Recorded divergence from conventions/R.md:
# the per-omic validation labels and non-sample patterns are held here by omic type
# (`omicsDesignRules()`), as the ticket keeps them out of the configuration; `shiny::req` is kept in
# the bulk rename's range mode, where today's builder stops its observer silently.

# ------------------------------------------------------------------------------------------------
# The per-omic rules.
# ------------------------------------------------------------------------------------------------

#' The design rules of one omic: the label of the validation messages, the column-mapping id key,
#' the validator's non-sample column patterns (both lists exactly as today's lipid and metab
#' validators) and the builder's annotation-name pattern (the one entry in which the lipid and
#' metab builders' sample discovery differs). Trx runs the lipid builder, so its builder rules are
#' lipid's; it validates its design with `trxDesignCheck()`, not with these patterns.
#' @param omic_type `lipidomics`, `metabolomics` or `transcriptomics`.
#' @return A list: `label`, `id_key`, `non_sample_patterns`, `builder_name_pattern`.
#' @noRd
omicsDesignRules <- function(omic_type) {
    lipid <- list(label = "Lipidomics", id_key = "lipid_id_col", builder_name_pattern = "^Lipid.name$",
        non_sample_patterns = c("^Alignment.ID$", "^Alignment ID$", "^Peak ID$", "^Average.Rt", "^Average.Mz",
            "^RT \\(min\\)$", "^Precursor m/z$", "^Lipid.name$", "^Lipid name$", "^LipidName$",
            "^LipidClass$", "^Name$", "^Annotation$", "^Adduct.type$", "^Adduct$", "^Ion mode$",
            "^Post.curation.result$", "^Fill.%$", "^MS/MS.spectrum$", "^Reference.RT$",
            "^Reference.m/z$", "^Formula$", "^Ontology$", "^INCHIKEY$", "^SMILES$", "^Annotation.tag",
            "^RT.matched$", "^m/z.matched$", "^MS/MS.matched$", "^Comment$", "^Manually.modified$",
            "^Total.score$", "^Total Score$", "^RT.similarity$", "^Dot.product$",
            "^Reverse.dot.product$", "^Fragment.presence", "^S/N.average$", "^Spectrum.reference",
            "^MS1.isotopic.spectrum$", "^Class$", "^Category$", "^Subclass$", "^Main class$"))
    metab <- list(label = "Metabolomics", id_key = "metabolite_id_col",
        builder_name_pattern = "^Metabolite.name$",
        non_sample_patterns = c("^Alignment.ID$", "^Average.Rt", "^Average.Mz", "^Peak ID$", "^RT \\(min\\)$",
            "^Precursor m/z$", "^Metabolite.name$", "^Metabolite name$", "^Adduct.type$", "^Adduct$",
            "^Post.curation.result$", "^Fill.%$", "^MS/MS.spectrum$", "^Reference.RT$",
            "^Reference.m/z$", "^Formula$", "^Ontology$", "^INCHIKEY$", "^SMILES$", "^Annotation",
            "^Annotation.tag", "^RT.matched$", "^m/z.matched$", "^MS/MS.matched$", "^Comment$",
            "^Manually.modified$", "^Total.score$", "^Total Score$", "^RT.similarity$",
            "^Dot.product$", "^Reverse.dot.product$", "^Fragment.presence", "^S/N.average$",
            "^Spectrum.reference", "^MS1.isotopic.spectrum$", "^Ion mode$"))
    switch(omic_type,
        lipidomics = lipid,
        metabolomics = metab,
        transcriptomics = utils::modifyList(lipid, list(label = "Transcriptomics")),
        cli::cli_abort("no design rules for omic {.val {omic_type}}.", class = "omics_design_config_invalid"))
}

#' Whether a value is one non-empty, non-missing string (blank text is empty).
#' @noRd
omicsDesignScalarString <- function(value) {
    is.character(value) && length(value) == 1L && !is.na(value) && nzchar(trimws(value))
}

# ------------------------------------------------------------------------------------------------
# The design's label columns: batch, group, the factors and the technical-replicate unit are labels in a
# model, never measurements, whatever they look like (1, 2, 3; dates; TRUE/FALSE). Any other column of a
# design file (a numeric covariate such as age) keeps its type.
# ------------------------------------------------------------------------------------------------

#' The label columns of a design table.
#' @noRd
OMICS_DESIGN_LABEL_COLUMNS <- c("group", "factor1", "factor2", "factor3", "batch", "tech_rep_group", "sample_role")

#' The column types a design file is read with: the run names and the label columns as the text typed ("01"
#' stays "01", empty is missing), every other column guessed.
#' @noRd
omicsDesignColTypes <- function() {
    labels <- c("Run", OMICS_DESIGN_LABEL_COLUMNS)
    do.call(vroom::cols, c(stats::setNames(rep(list(vroom::col_character()), length(labels)), labels),
        list(.default = vroom::col_guess())))
}

#' Stop before a differential analysis when a sample that is in the data has no value in a design column the model
#' formula uses: `model.matrix()` would leave the sample out without a word. A replay of an analysis recorded before
#' design columns were read as labels runs as it ran.
#' @param design A design table (before `asOmicsDesignLabels()`).
#' @param formula The model formula, as text or a formula.
#' @param samples The samples of the data; NULL, or none of the design's, checks every design row.
#' @param sample_column The design's sample column; NULL or absent takes the row names.
#' @return TRUE invisibly, or an error of class `omics_da_design_values_missing` naming the samples and the columns.
#' @noRd
assertOmicsDaDesignValues <- function(design, formula, samples = NULL, sample_column = NULL) {
    if (identical(getOption("MultiScholaR.design_columns"), "as_read")) return(invisible(TRUE))
    design <- as.data.frame(design)
    ids <- as.character(if (!is.null(sample_column) && sample_column %in% names(design)) design[[sample_column]] else
        rownames(design))
    used <- if (any(ids %in% samples)) ids %in% samples else rep(TRUE, length(ids))
    columns <- intersect(all.vars(stats::as.formula(formula)), names(design))
    empty <- lapply(stats::setNames(nm = columns), function(column) {
        value <- design[[column]]
        ids[used & (is.na(value) | !nzchar(trimws(as.character(value))))]
    })
    empty <- empty[lengths(empty) > 0L]
    if (!length(empty)) return(invisible(TRUE))
    listed <- vapply(names(empty), function(column) sprintf("no value in '%s' for %s", column,
        paste(empty[[column]], collapse = ", ")), character(1))
    rlang::abort(sprintf(paste("The differential analysis was not run: the design has %s, and the model formula uses",
        "that column. Give these samples a value on the Design page, or take the column out of the formula."),
        paste(listed, collapse = "; ")), class = "omics_da_design_values_missing")
}

#' What the page says before Run when a sample has no value in a column of the formula: `assertOmicsDaDesignValues()`'s
#' message over the samples of the assays, or NULL. Any other error is left to the run.
#' @param design,formula,sample_column As there.
#' @param assay_list The assays; their column names hold the samples of the data.
#' @return The message, or NULL.
#' @noRd
omicsDaDesignValuesRefusal <- function(design, formula, assay_list, sample_column) {
    tryCatch({
        assertOmicsDaDesignValues(design, formula, unlist(lapply(assay_list, names), use.names = FALSE), sample_column)
        NULL
    }, omics_da_design_values_missing = function(e) conditionMessage(e), error = function(e) NULL)
}

#' A missing-design-value message as a page says it before Run is pressed: without "The differential analysis was not
#' run". A pressed run keeps the whole message.
#' @param text A message, or several joined; NULL is returned as it is.
#' @noRd
omicsDaDesignValuesPageText <- function(text) {
    if (is.null(text)) return(NULL)
    gsub("The differential analysis was not run: the design has ", "The design has ", text, fixed = TRUE)
}

#' The columns a model takes as labels (VAL-1259: numbered replicates and donors are labels): the label columns, the
#' replicate number (numbered 1 to 3 in every group, `+ replicates` in a formula is the paired design) and a column named
#' for a person, an animal, a pairing, a batch or a replicate, in any capitals, in the plural, and with or without an
#' id or number ending (`donor_id`, `PatientID`, `subject.no`, `Batch`, `patient_number`, `mice`). `rep` and `plate`
#' stay numbers (the page says so before Run). The design file reader keeps numbers as numbers, which the builder counts with. Any other column (age,
#' dose, time, weight) is used as written.
#' @param columns Column names of a design.
#' @return Those a model takes as labels.
#' @noRd
omicsDesignModelLabelColumns <- function(columns) {
    unit <- paste0("^((donor|patient|subject|participant|individual|animal|mouse|pair|block|replicate)s?|mice|batch(es)?)",
        "([ ._-]?(id|no|number)s?)?$")
    columns[columns %in% c(OMICS_DESIGN_LABEL_COLUMNS, "replicates") | grepl(unit, columns, ignore.case = TRUE)]
}

#' A design table as a model takes it: a label column held as a number, a date or TRUE/FALSE (a project saved
#' by an earlier version) is turned into text. Text and factor columns are returned as they are. A replay of an
#' analysis recorded before that rule takes the table as it is (`workflowReplayRuleMarkers$design_columns`).
#' @param design A design table.
#' @return The design table.
#' @noRd
asOmicsDesignLabels <- function(design) {
    if (identical(getOption("MultiScholaR.design_columns"), "as_read")) return(design)
    for (column in omicsDesignModelLabelColumns(names(design))) {
        values <- design[[column]]
        if (!is.character(values) && !is.factor(values)) design[[column]] <- as.character(values)
    }
    design
}

#' The columns of a model formula whose meaning the label rule changes: label columns held as numbers or dates.
#' @param design A design table. @param formula The model formula, as text or a formula.
#' @return Column names.
#' @noRd
omicsDesignNumberLabelColumns <- function(design, formula) {
    columns <- omicsDesignModelLabelColumns(intersect(all.vars(stats::as.formula(formula)), names(design)))
    Filter(function(column) is.numeric(design[[column]]) || inherits(design[[column]], c("Date", "POSIXt")), columns)
}

#' The DA model record's field for the label rule: `list(design_columns = "labels")` when the rule changed the model of
#' this run, else an empty list (the model is the same under both rules, or a record made before is being replayed).
#' @noRd
omicsDesignLabelsRecord <- function(design, formula) {
    changed <- !identical(getOption("MultiScholaR.design_columns"), "as_read") &&
        length(omicsDesignNumberLabelColumns(design, formula)) > 0L
    if (changed) list(design_columns = "labels") else list()
}

# ------------------------------------------------------------------------------------------------
# C2: the formula.
# ------------------------------------------------------------------------------------------------

#' C2. The DA formula of a design: the configuration's `deAnalysisParameters$formula_string` when it
#' is one non-empty string, else `default` (lipid's `lipidDesignResolveFormulaString`; metab's inline
#' rule, mod_metab_design.R:225-228).
#' @param configList The workflow configuration list.
#' @param default The omic's `design$formula_default`.
#' @return One string.
#' @noRd
resolveOmicsDesignFormula <- function(configList = NULL, default = "~ 0 + group") {
    formulaString <- NULL
    if (is.list(configList) && is.list(configList[["deAnalysisParameters"]])) {
        formulaString <- configList[["deAnalysisParameters"]][["formula_string"]]
    }
    if (omicsDesignScalarString(formulaString)) formulaString else default
}

# ------------------------------------------------------------------------------------------------
# C1: the validation.
# ------------------------------------------------------------------------------------------------

#' The sample columns of one assay for the validator: the mapping's `sample_columns` when set, else
#' the numeric columns that are neither the id or annotation column nor a non-sample pattern.
#' @noRd
omicsDesignSampleColumnsForAssay <- function(assayData, columnMapping = NULL, rules) {
    if (!is.data.frame(assayData)) return(character())
    if (!is.null(columnMapping$sample_columns) && length(columnMapping$sample_columns) > 0L) {
        return(as.character(columnMapping$sample_columns))
    }
    sampleCols <- names(assayData)[vapply(assayData, is.numeric, logical(1))]
    excludeCols <- c(columnMapping[[rules$id_key]], columnMapping$annotation_col)
    excludeCols <- excludeCols[!is.na(excludeCols) & nzchar(excludeCols)]
    sampleCols <- setdiff(sampleCols, excludeCols)
    for (pattern in rules$non_sample_patterns) {
        sampleCols <- sampleCols[!grepl(pattern, sampleCols, ignore.case = TRUE)]
    }
    sampleCols
}

#' One assay's alignment with the design's samples: its errors, warnings and sample columns.
#' @noRd
omicsDesignAssaySummary <- function(assayName, assayData, columnMapping, designSamples, rules) {
    if (!is.data.frame(assayData)) {
        return(list(assay_name = assayName, sample_columns = character(),
            errors = sprintf("Assay '%s' is not a data frame.", assayName), warnings = character()))
    }
    errors <- character()
    warnings <- character()
    sampleCols <- omicsDesignSampleColumnsForAssay(assayData, columnMapping, rules)
    missingMappedCols <- setdiff(sampleCols, names(assayData))
    presentSampleCols <- intersect(sampleCols, names(assayData))
    inferenceMapping <- columnMapping %||% list()
    inferenceMapping$sample_columns <- NULL
    inferredSampleCols <- omicsDesignSampleColumnsForAssay(assayData, inferenceMapping, rules)
    extraAssaySampleCols <- setdiff(inferredSampleCols, sampleCols)
    listed <- function(values) paste(values, collapse = ", ")

    if (length(sampleCols) == 0L) {
        errors <- c(errors, sprintf("Assay '%s' has no sample columns available for design alignment.", assayName))
    }
    if (length(missingMappedCols) > 0L) {
        errors <- c(errors, sprintf("Assay '%s' is missing mapped sample column(s): %s", assayName,
            listed(missingMappedCols)))
    }
    if (length(extraAssaySampleCols) > 0L) {
        errors <- c(errors, sprintf("Assay '%s' has sample-like column(s) absent from column mapping/design: %s",
            assayName, listed(extraAssaySampleCols)))
    }
    if (anyDuplicated(presentSampleCols) > 0L) {
        errors <- c(errors, sprintf("Assay '%s' contains duplicate sample columns: %s", assayName,
            listed(unique(presentSampleCols[duplicated(presentSampleCols)]))))
    }
    missingInDesign <- setdiff(presentSampleCols, designSamples)
    extraInDesign <- setdiff(designSamples, presentSampleCols)
    caseCandidateCols <- unique(c(presentSampleCols, extraAssaySampleCols))
    caseMismatchDesign <- designSamples[tolower(designSamples) %in% tolower(caseCandidateCols) &
        !designSamples %in% caseCandidateCols]
    caseMismatchAssay <- caseCandidateCols[tolower(caseCandidateCols) %in% tolower(designSamples) &
        !caseCandidateCols %in% designSamples]
    if (length(missingInDesign) > 0L) {
        errors <- c(errors, sprintf("Assay '%s' has sample column(s) missing from design: %s", assayName,
            listed(missingInDesign)))
    }
    if (length(extraInDesign) > 0L) {
        errors <- c(errors, sprintf("Design has sample row(s) absent from assay '%s': %s", assayName,
            listed(extraInDesign)))
    }
    if (length(caseMismatchDesign) > 0L || length(caseMismatchAssay) > 0L) {
        errors <- c(errors, sprintf(
            "Assay '%s' has case-varied sample names between design and assay: design [%s], assay [%s]",
            assayName, listed(unique(caseMismatchDesign)), listed(unique(caseMismatchAssay))))
    }
    if (length(presentSampleCols) > 0L && setequal(presentSampleCols, designSamples) &&
        !identical(presentSampleCols, designSamples)) {
        warnings <- c(warnings, sprintf("Assay '%s' sample columns are reordered relative to the design matrix.",
            assayName))
    }
    list(assay_name = assayName, sample_columns = presentSampleCols, errors = errors, warnings = warnings)
}

#' C1. The design's alignment with the assays: a non-empty design and assay list, unique assay
#' names, unique non-blank sample ids, group and replicate assignments, and per assay the sample
#' columns against the design's samples.
#' @param rules The omic's `omicsDesignRules()`.
#' @return A list: `valid`, `errors`, `warnings` and, when both inputs are present,
#'   `design_samples` and `assay_summaries`.
#' @noRd
validateOmicsDesignAlignment <- function(designMatrix, assayList, rules, columnMapping = NULL,
                                         sampleIdCol = "Run", groupCol = "group",
                                         requireGroups = TRUE, requireReplicates = TRUE) {
    errors <- character()
    if (!is.data.frame(designMatrix) || nrow(designMatrix) == 0L) {
        errors <- c(errors, "Design matrix must be a non-empty data frame.")
    }
    if (is.null(assayList) || length(assayList) == 0L || !is.list(assayList)) {
        errors <- c(errors, paste(rules$label, "design requires a non-empty assay list."))
    }
    if (length(errors) > 0L) return(list(valid = FALSE, errors = unique(errors), warnings = character()))

    assayNames <- names(assayList)
    if (is.null(assayNames)) {
        assayNames <- paste0("assay_", seq_along(assayList))
    } else {
        unnamed <- !nzchar(assayNames)
        assayNames[unnamed] <- paste0("assay_", which(unnamed))
    }
    if (anyDuplicated(assayNames) > 0L) {
        errors <- c(errors, sprintf("%s design assay names must be unique: %s", rules$label,
            paste(unique(assayNames[duplicated(assayNames)]), collapse = ", ")))
    }
    if (!sampleIdCol %in% names(designMatrix)) {
        errors <- c(errors, sprintf("Design matrix is missing sample column '%s'.", sampleIdCol))
        designSamples <- character()
    } else {
        designSamples <- as.character(designMatrix[[sampleIdCol]])
        if (any(is.na(designSamples) | !nzchar(trimws(designSamples)))) {
            errors <- c(errors, sprintf("Design matrix sample column '%s' contains blank sample IDs.", sampleIdCol))
        }
        if (anyDuplicated(designSamples) > 0L) {
            errors <- c(errors, sprintf("Design matrix contains duplicate sample rows: %s",
                paste(unique(designSamples[duplicated(designSamples)]), collapse = ", ")))
        }
    }
    if (isTRUE(requireGroups)) {
        if (!groupCol %in% names(designMatrix)) {
            errors <- c(errors, sprintf("Design matrix is missing group column '%s'.", groupCol))
        } else {
            groups <- as.character(designMatrix[[groupCol]])
            if (any(is.na(groups) | !nzchar(trimws(groups)))) {
                errors <- c(errors, sprintf("Design matrix group column '%s' contains blank assignments.", groupCol))
            }
        }
    }
    if (isTRUE(requireReplicates)) {
        if (!"replicates" %in% names(designMatrix)) {
            errors <- c(errors, "Design matrix is missing required 'replicates' column.")
        } else if (any(is.na(designMatrix$replicates))) {
            unnumbered <- as.character(designMatrix[[sampleIdCol]])[is.na(designMatrix$replicates)]
            errors <- c(errors, sprintf("These runs have no replicate number: %s. Enter one for each.",
                paste(unnumbered, collapse = ", ")))
        }
    }

    assaySummaries <- lapply(seq_along(assayList), function(assayIdx) {
        omicsDesignAssaySummary(assayNames[[assayIdx]], assayList[[assayIdx]], columnMapping, designSamples, rules)
    })
    warnings <- character()
    for (summary in assaySummaries) {
        errors <- c(errors, summary$errors)
        warnings <- c(warnings, summary$warnings)
    }
    list(valid = length(errors) == 0L, errors = unique(errors), warnings = unique(warnings),
        design_samples = designSamples, assay_summaries = assaySummaries)
}

#' A contrast's expression: the text after a leading `name=`.
#' @noRd
omicsDesignContrastExpression <- function(contrastString) {
    sub("^[^=]+=", "", trimws(as.character(contrastString)))
}

#' The friendly name the validator gives a contrast without one: `group` prefixes stripped, blanks
#' removed, `-` as `_vs_`, and a dot in a group name as `_`, as the builder writes it
#' (`buildOmicsDesignSaveContrastsTable`; KIT-118, P-09).
#' @noRd
omicsDesignFriendlyContrastName <- function(contrastString) {
    contrastString <- omicsDesignContrastExpression(contrastString)
    cleanString <- gsub("^group", "", contrastString)
    cleanString <- gsub("-group", "-", cleanString)
    cleanString <- gsub("\\s+", "", cleanString)
    gsub(".", "_", gsub("-", "_vs_", cleanString), fixed = TRUE)
}

#' C1. A contrasts table in the contract's columns (`contrasts`, `friendly_names`, `full_format`),
#' from any of `contrasts`, `contrast_string` or the first column; refuses an empty, duplicated or
#' ambiguously named contrast with today's message (a plain error).
#' @noRd
normaliseOmicsDesignContrastsTable <- function(contrastsTbl, rules, allowEmpty = FALSE) {
    if (is.null(contrastsTbl) || !is.data.frame(contrastsTbl) || nrow(contrastsTbl) == 0L) {
        if (isTRUE(allowEmpty)) {
            return(data.frame(contrasts = character(), friendly_names = character(), full_format = character(),
                stringsAsFactors = FALSE))
        }
        stop(paste(rules$label, "design contrasts table must be a non-empty data frame."), call. = FALSE)
    }
    rawInput <- if ("contrasts" %in% names(contrastsTbl)) {
        contrastsTbl$contrasts
    } else if ("contrast_string" %in% names(contrastsTbl)) {
        contrastsTbl$contrast_string
    } else {
        contrastsTbl[[1L]]
    }
    rawInput <- as.character(rawInput)
    rawContrasts <- vapply(rawInput, omicsDesignContrastExpression, character(1))
    if (any(is.na(rawContrasts) | !nzchar(trimws(rawContrasts)))) {
        stop(paste(rules$label, "design contrasts table contains an empty contrast."), call. = FALSE)
    }
    if (anyDuplicated(rawContrasts) > 0L) {
        stop(paste(rules$label, "design contrasts table contains duplicate contrast definitions."), call. = FALSE)
    }
    fullFormat <- if ("full_format" %in% names(contrastsTbl)) {
        as.character(contrastsTbl$full_format)
    } else {
        rep(NA_character_, length(rawContrasts))
    }
    friendlyNames <- if ("friendly_names" %in% names(contrastsTbl)) {
        as.character(contrastsTbl$friendly_names)
    } else {
        rep(NA_character_, length(rawContrasts))
    }
    for (idx in seq_along(rawContrasts)) {
        if (is.na(friendlyNames[[idx]]) || !nzchar(trimws(friendlyNames[[idx]]))) {
            friendlyNames[[idx]] <- if (!is.na(fullFormat[[idx]]) && grepl("=", fullFormat[[idx]], fixed = TRUE)) {
                sub("=.*$", "", fullFormat[[idx]])
            } else if (grepl("=", rawInput[[idx]], fixed = TRUE)) {
                sub("=.*$", "", rawInput[[idx]])
            } else {
                omicsDesignFriendlyContrastName(rawContrasts[[idx]])
            }
        }
        if (is.na(fullFormat[[idx]]) || !nzchar(trimws(fullFormat[[idx]]))) {
            fullFormat[[idx]] <- paste0(friendlyNames[[idx]], "=", rawContrasts[[idx]])
        }
    }
    if (anyDuplicated(friendlyNames) > 0L) {
        stop(paste(rules$label, "design contrasts table contains duplicate friendly contrast labels."), call. = FALSE)
    }
    data.frame(contrasts = rawContrasts, friendly_names = friendlyNames, full_format = fullFormat,
        stringsAsFactors = FALSE)
}

#' The model terms a contrast names.
#' @noRd
omicsDesignContrastTerms <- function(contrastString) {
    expression <- gsub("\\s+", "", omicsDesignContrastExpression(contrastString))
    terms <- regmatches(expression, gregexpr("[[:alpha:]_.][[:alnum:]_.]*", expression, perl = TRUE))[[1]]
    unique(terms[nzchar(terms)])
}

#' The model's columns as names limma accepts, and the comparisons written over them. A batch such as '2024-01-05' or
#' 'day 1', or an interaction term, gives a column that is not a valid R name. Columns that all are valid are returned as
#' they came, with the comparisons untouched.
#' @param contrasts Comparisons over the real column names, `expression` or `name=expression`.
#' @param columns The model matrix's column names.
#' @return `list(contrasts, levels)`.
#' @noRd
omicsSafeContrasts <- function(contrasts, columns) {
    safe <- make.names(columns, unique = TRUE)
    safe[columns == "(Intercept)"] <- "(Intercept)"
    if (identical(safe, columns)) return(list(contrasts = contrasts, levels = columns))
    expressions <- sub("^[^=]+=", "", contrasts)
    # The longest name first, so that a name never replaces part of another.
    for (i in order(nchar(columns), decreasing = TRUE)) {
        if (identical(safe[[i]], columns[[i]])) next
        literal <- gsub("([][{}()+*^$.|?\\\\])", "\\\\\\1", columns[[i]])
        expressions <- gsub(paste0("(?<![[:alnum:]_.])", literal, "(?![[:alnum:]_.])"), safe[[i]], expressions, perl = TRUE)
    }
    list(contrasts = expressions, levels = safe)
}

#' `limma::makeContrasts` over the model's columns, whatever they are called: the matrix carries the real column names and
#' the comparisons as they were given.
#' @inheritParams omicsSafeContrasts
#' @noRd
makeOmicsContrasts <- function(contrasts, columns) {
    safe <- omicsSafeContrasts(contrasts, columns)
    matrix <- limma::makeContrasts(contrasts = safe$contrasts, levels = safe$levels)
    if (!identical(safe$levels, columns)) dimnames(matrix) <- list(Levels = columns, Contrasts = unname(contrasts))
    matrix
}

#' The design's groups named in a comparison that cannot be written in one (a space, '-' or another symbol).
#' @noRd
omicsDesignUncomparableGroups <- function(designMatrix, contrast) {
    groups <- unique(as.character(designMatrix$group))
    groups <- groups[!is.na(groups) & make.names(paste0("group", groups)) != paste0("group", groups)]
    Filter(function(group) grepl(group, contrast, fixed = TRUE), groups)
}

#' Why a model formula cannot be used, in plain words: it is not a formula, or it names a column the design has not.
#' @noRd
omicsDesignFormulaProblem <- function(formulaString, designMatrix, label, detail) {
    start <- sprintf("%s design: the model formula '%s' cannot be used", label, formulaString)
    parsed <- tryCatch(stats::as.formula(formulaString), error = function(e) NULL)
    if (is.null(parsed)) {
        return(paste0(start, ": it is not a complete formula. Check the '~', '+' signs and brackets, ",
            "for example ~ 0 + group + batch."))
    }
    missing <- setdiff(all.vars(parsed), c(names(designMatrix), "."))
    if (length(missing)) {
        return(sprintf("%s: the design has no column named %s. Use the design's columns, for example ~ 0 + group.",
            start, paste0("'", missing, "'", collapse = ", ")))
    }
    paste0(start, ": ", detail)
}

#' The one check of a model formula against a design, for a route that saves or imports a formula without the contrasts'
#' validation: the same test and words as `validateOmicsDesignContrasts`.
#' @param design The design table. @param configList The configuration that holds the formula.
#' @param label The omic as the message names it.
#' @return Why the formula cannot be used; empty when it can.
#' @noRd
omicsDesignFormulaErrors <- function(design, configList, label) {
    validateOmicsDesignContrasts(design, NULL, list(label = label), resolveOmicsDesignFormula(configList),
        allowEmpty = TRUE)$errors
}

#' C1. The contrasts against the design's model matrix under the formula.
#' @return A list: `valid`, `errors`, `warnings`, `contrasts_tbl` (normalised, or NULL),
#'   `model_terms`, `model_matrix`.
#' @noRd
validateOmicsDesignContrasts <- function(designMatrix, contrastsTbl, rules, formulaString = "~ 0 + group",
                                         allowEmpty = FALSE) {
    errors <- character()
    modelMatrix <- NULL
    if (!omicsDesignScalarString(formulaString)) {
        errors <- c(errors, paste(rules$label, "Differential analysis formula must be a non-empty scalar string."))
    }
    if (!is.data.frame(designMatrix) || nrow(designMatrix) == 0L) {
        errors <- c(errors, "Design matrix must be a non-empty data frame for contrast validation.")
    }
    normalisedContrasts <- tryCatch(normaliseOmicsDesignContrastsTable(contrastsTbl, rules, allowEmpty = allowEmpty),
        error = function(err) {
            errors <<- c(errors, conditionMessage(err))
            NULL
        })
    if (length(errors) == 0L) {
        tryCatch({
            formulaObj <- stats::as.formula(formulaString)
            modelFrame <- stats::model.frame(formulaObj, asOmicsDesignLabels(designMatrix), na.action = stats::na.pass)
            modelMatrix <- stats::model.matrix(formulaObj, modelFrame)
        }, error = function(err) {
            errors <<- c(errors, omicsDesignFormulaProblem(formulaString, designMatrix, rules$label, conditionMessage(err)))
        })
    }
    if (length(errors) == 0L && !is.null(normalisedContrasts) && nrow(normalisedContrasts) > 0L) {
        modelTerms <- colnames(modelMatrix)
        for (idx in seq_len(nrow(normalisedContrasts))) {
            contrast <- normalisedContrasts$contrasts[[idx]]
            terms <- omicsDesignContrastTerms(contrast)
            missingTerms <- setdiff(terms, modelTerms)
            if (length(terms) == 0L) {
                errors <- c(errors, sprintf("%s differential analysis contrast '%s' has no model terms.", rules$label, contrast))
            }
            if (length(missingTerms) > 0L) {
                named <- omicsDesignUncomparableGroups(designMatrix, contrast)
                errors <- c(errors, if (length(named)) sprintf(paste("the group name '%s' cannot be used in a comparison.",
                    "Rename the group using only letters, numbers, '_' or '.', then save again."), named[[1L]]) else
                    sprintf("%s differential analysis contrast '%s' references terms absent from the model matrix: %s",
                        rules$label, contrast, paste(missingTerms, collapse = ", ")))
            }
        }
    }
    list(valid = length(errors) == 0L, errors = unique(errors), warnings = character(),
        contrasts_tbl = normalisedContrasts,
        model_terms = if (!is.null(modelMatrix)) colnames(modelMatrix) else character(),
        model_matrix = modelMatrix)
}

#' C1. The DA preflight: the alignment and the contrasts together.
#' @return A list: `valid`, `errors`, `warnings`, `alignment`, `contrast_validation`, `model_terms`.
#' @noRd
validateOmicsDesignDaPreflight <- function(designMatrix, assayList, rules, contrastsTbl = NULL,
                                           formulaString = "~ 0 + group", columnMapping = NULL,
                                           sampleIdCol = "Run", groupCol = "group", requireContrasts = TRUE) {
    alignment <- validateOmicsDesignAlignment(designMatrix = designMatrix, assayList = assayList, rules = rules,
        columnMapping = columnMapping, sampleIdCol = sampleIdCol, groupCol = groupCol)
    contrastValidation <- validateOmicsDesignContrasts(designMatrix = designMatrix, contrastsTbl = contrastsTbl,
        rules = rules, formulaString = formulaString, allowEmpty = !isTRUE(requireContrasts))
    errors <- c(alignment$errors, contrastValidation$errors)
    warnings <- c(alignment$warnings, contrastValidation$warnings)
    list(valid = length(errors) == 0L, errors = unique(errors), warnings = unique(warnings),
        alignment = alignment, contrast_validation = contrastValidation,
        model_terms = contrastValidation$model_terms)
}

#' KIT-358 (decision of 2026-12-11). The runs of the builder's design that have no group and were not removed by the
#' user. Lipidomics and metabolomics refuse them at save, as before KIT-358 and as transcriptomics does; a removed run
#' is allowed. DRAFT wording for the owner.
#' @return The run names; character(0) when there are none.
#' @noRd
omicsDesignUnassignedRuns <- function(designMatrix, removedSamples = character(0)) {
    if (!is.data.frame(designMatrix) || !all(c("Run", "group") %in% names(designMatrix))) return(character())
    roles <- settleOmicsSampleRoles(designMatrix, removedSamples)
    removedSamples <- c(removedSamples, names(roles$removed)) # VAL-1253: a blank or empty sample needs no group
    unassigned <- is.na(designMatrix$group) | trimws(as.character(designMatrix$group)) == ""
    runs <- setdiff(as.character(designMatrix$Run[unassigned]), as.character(removedSamples))
    # No run assigned at all is the save's own "No samples have been assigned to groups." refusal, as before.
    if (length(runs) == length(setdiff(as.character(designMatrix$Run), as.character(removedSamples)))) return(character())
    runs
}

#' KIT-358. DRAFT: the refusal text for runs left without a group.
#' @noRd
omicsDesignUnassignedText <- function(runs) {
    paste0("These samples have no group: ", paste(utils::head(runs, 10L), collapse = ", "),
        if (length(runs) > 10L) sprintf(" and %d more", length(runs) - 10L) else "",
        ". Give each one a group, or remove it from the design, then save again.")
}

#' C1. The save-time preflight of a builder result or an imported design (lipid's and metab's
#' commit, and lipid's import): the DA preflight under the result's formula, contrasts optional.
#' The shape of a configuration's `design$validate(results, columnMapping)`.
#' @param results A list with `design_matrix`, `data_cln`, `contrasts_tbl`, `config_list`.
#' @param omic_type `lipidomics` or `metabolomics`.
#' @noRd
validateOmicsDesignSave <- function(results, columnMapping, omic_type) {
    # KIT-358 (as KIT-354): a run the builder removed is still in the mapping but no longer in the design or the saved
    # tables. It is not a missing column. A column that is still in the tables but not in the design stays refused.
    if (length(columnMapping$sample_columns)) {
        tableColumns <- unique(unlist(lapply(results$data_cln, names), use.names = FALSE))
        mapped <- as.character(columnMapping$sample_columns)
        kept <- mapped[mapped %in% c(as.character(results$design_matrix$Run), tableColumns)]
        # A mapping that matches nothing stays as it is, so it is refused as before (not read as "no mapping").
        if (length(kept) && length(kept) < length(mapped)) {
            logger::log_info(gsub("[{}]", "", sprintf("Design save preflight: %d mapped sample column(s) are in neither the design nor the saved tables (removed runs): %s",
                length(mapped) - length(kept), paste(setdiff(mapped, kept), collapse = ", "))))
            columnMapping$sample_columns <- kept
        }
    }
    validateOmicsDesignDaPreflight(designMatrix = results$design_matrix, assayList = results$data_cln,
        rules = omicsDesignRules(omic_type), contrastsTbl = results$contrasts_tbl,
        formulaString = resolveOmicsDesignFormula(results$config_list), columnMapping = columnMapping,
        requireContrasts = FALSE)
}

# ------------------------------------------------------------------------------------------------
# C3: the sample discovery and the initial design.
# ------------------------------------------------------------------------------------------------

#' C3. The builder's sample columns of a wide assay list (today's lipid and metab builders): the
#' mapping's `sample_columns` when set; without a mapping, the first assay's numeric columns; else
#' its columns that are neither the id or annotation column nor a builder non-sample pattern.
#' @param config The omic's GUI configuration (its `shell$omic_type` selects the rules).
#' @return A character vector.
#' @noRd
omicsDesignSampleColumns <- function(assayList, colMap, config) {
    if (is.null(assayList) || length(assayList) == 0L) return(character(0))
    firstAssay <- assayList[[1]]
    if (!is.data.frame(firstAssay)) return(character(0))
    if (is.null(colMap)) return(names(firstAssay)[vapply(firstAssay, is.numeric, logical(1))])
    rules <- omicsDesignRules(config$shell$omic_type)
    excludeCols <- c(colMap[[rules$id_key]], colMap$annotation_col)
    excludeCols <- excludeCols[!is.na(excludeCols) & nzchar(excludeCols)]
    sampleCols <- setdiff(names(firstAssay), excludeCols)
    nonSamplePatterns <- c("^Alignment.ID$", "^Average.Rt", "^Average.Mz", rules$builder_name_pattern,
        "^Adduct.type$", "^Post.curation.result$", "^Fill.%$", "^MS/MS.spectrum$", "^Reference.RT$",
        "^Reference.m/z$", "^Formula$", "^Ontology$", "^INCHIKEY$", "^SMILES$", "^Annotation.tag",
        "^RT.matched$", "^m/z.matched$", "^MS/MS.matched$", "^Comment$", "^Manually.modified$",
        "^Total.score$", "^RT.similarity$", "^Dot.product$", "^Reverse.dot.product$",
        "^Fragment.presence", "^S/N.average$", "^Spectrum.reference", "^MS1.isotopic.spectrum$")
    for (pattern in nonSamplePatterns) {
        sampleCols <- sampleCols[!grepl(pattern, sampleCols, ignore.case = TRUE)]
    }
    if (!is.null(colMap$sample_columns) && length(colMap$sample_columns) > 0) sampleCols <- colMap$sample_columns
    sampleCols
}

#' The two groups of the design a comparison `A-B` names, written with or without the `group` prefix; NULL when it
#' does not name two of them. A group's own name may start with "group".
#' @noRd
omicsDesignContrastGroups <- function(contrast, groups) {
    groups <- as.character(groups[!is.na(groups)])
    if (!length(groups)) return(NULL)
    dashes <- gregexpr("-", contrast, fixed = TRUE)[[1L]]
    splits <- lapply(dashes[dashes > 0L], function(at) c(substr(contrast, 1L, at - 1L), substring(contrast, at + 1L)))
    for (sides in splits) {
        stripped <- sub("^group", "", sides)
        if (all(startsWith(sides, "group")) && all(stripped %in% groups)) return(stripped)
    }
    for (sides in splits) if (all(sides %in% groups)) return(sides)
    NULL
}

#' C3. The builder's contrasts from an existing contrasts table: `groupA-groupB` is A against B
#' (`A.vs.B`); any other string is kept whole as its numerator.
#' @return A data frame: `contrast_name`, `numerator`, `denominator`.
#' @noRd
buildOmicsDesignContrastState <- function(existingContrasts, groups = NULL) {
    if (is.null(existingContrasts) || !is.data.frame(existingContrasts) || nrow(existingContrasts) == 0) {
        return(data.frame(contrast_name = character(), numerator = character(), denominator = character(),
            stringsAsFactors = FALSE))
    }
    parsed <- lapply(existingContrasts$contrasts, function(contrastString) {
        known <- omicsDesignContrastGroups(contrastString, groups)
        parts <- known %||% strsplit(gsub("^group", "", contrastString), "-group")[[1]]
        # KIT-115 (A103-06): a contrast saved under a formula without the `group` prefix is `A-B`.
        if (is.null(known) && length(parts) != 2) parts <- strsplit(contrastString, "-", fixed = TRUE)[[1]]
        if (length(parts) == 2 && !all(nzchar(parts))) parts <- contrastString
        if (length(parts) == 2) {
            return(list(contrast_name = paste0(parts[1], ".vs.", parts[2]), numerator = parts[1],
                denominator = parts[2]))
        }
        list(contrast_name = contrastString, numerator = contrastString, denominator = "")
    })
    data.frame(contrast_name = vapply(parsed, `[[`, character(1), "contrast_name"),
        numerator = vapply(parsed, `[[`, character(1), "numerator"),
        denominator = vapply(parsed, `[[`, character(1), "denominator"), stringsAsFactors = FALSE)
}

#' Resolve an optional existing value: a function is called (an error is NULL), else the value.
#' @noRd
omicsDesignExistingValue <- function(value) {
    if (is.null(value)) return(NULL)
    tryCatch(if (is.function(value)) value() else value, error = function(error) NULL)
}

#' C3. The builder's initial state over a wide assay list. An existing design with at least one
#' assigned group is used as it is, in its own (file) order, with its groups, the factor levels of
#' `factor1` and `factor2` and the existing contrasts. Otherwise a fresh design lists the samples in
#' the omic's run order (`config$design$run_order`, required, no default): the only place it is
#' applied.
#' @param assayList The assay tables (the builder's data).
#' @param configList The workflow configuration (its formula is the initial formula).
#' @param colMap The column mapping.
#' @param config The omic's GUI configuration.
#' @param existingDesignMatrix,existingContrasts Optional values, or functions returning them.
#' @return A list (`design_matrix`, `data_cln`, `sample_names`, `groups`, `factors`, `formula`,
#'   `contrasts`), or NULL when no sample column is found.
#' @noRd
buildOmicsDesignInitialState <- function(assayList, configList, colMap, config, existingDesignMatrix = NULL,
                                         existingContrasts = NULL, existingGroupOrder = NULL) {
    runOrder <- config$design$run_order
    if (!is.function(runOrder)) {
        cli::cli_abort("the {config$shell$omic_type} design configuration has no run order.",
            class = "omics_design_config_invalid")
    }
    sampleNames <- omicsDesignSampleColumns(assayList, colMap, config)
    if (length(sampleNames) == 0) {
        logger::log_error(paste("No sample columns detected in", config$design$label_lower, "data"))
        return(NULL)
    }
    formulaString <- configList[["deAnalysisParameters"]][["formula_string"]]
    existing <- omicsDesignExistingValue(existingDesignMatrix)
    assigned <- function(values) values[!is.na(values) & values != ""]
    useExisting <- is.data.frame(existing) && nrow(existing) > 0 && "group" %in% names(existing) &&
        length(assigned(existing$group)) > 0
    # Read whenever given, as today (a reactive argument is then a dependency on either path).
    contrasts <- omicsDesignExistingValue(existingContrasts)
    if (useExisting) {
        factors <- character(0)
        for (column in intersect(c("factor1", "factor2", "factor3"), names(existing))) {
            factors <- c(factors, unique(assigned(existing[[column]])))
        }
        # G2-30: a design with groups but no factor labels offers its group names as labels.
        if (!length(factors)) factors <- unique(assigned(existing$group))
        # VAL-1254: in the group order the design save recorded, not the order of the rows.
        order <- as.character(omicsDesignExistingValue(existingGroupOrder))
        groups <- unique(assigned(existing$group))
        # Worked out again at every save; the page does not list it.
        existing$tech_rep_group <- NULL
        return(list(design_matrix = existing, data_cln = assayList, sample_names = sampleNames,
            groups = c(intersect(order, groups), setdiff(groups, order)),
            factors = omicsDesignFactorsForOrder(existing, order, unique(factors)), formula = formulaString,
            contrasts = buildOmicsDesignContrastState(contrasts, existing$group)))
    }
    designMatrix <- tibble::tibble(Run = runOrder(sampleNames), group = NA_character_, factor1 = NA_character_,
        factor2 = NA_character_, factor3 = NA_character_, batch = NA_character_, replicates = NA_integer_,
        tech_reps = NA_integer_)
    list(design_matrix = designMatrix, data_cln = assayList, sample_names = sampleNames,
        groups = unique(assigned(designMatrix$group)), factors = character(0), formula = formulaString,
        contrasts = buildOmicsDesignContrastState(NULL))
}

# ------------------------------------------------------------------------------------------------
# C4: the design edits (lipid's pure functions, the template).
# ------------------------------------------------------------------------------------------------

#' C4. Rename runs in the design (`renameMap`: old name -> new name), one name at a time.
#' @noRd
renameOmicsDesignRuns <- function(designMatrix, renameMap) {
    # All at once, as the tables' columns are renamed: one sample may take the name another gives up.
    hit <- match(designMatrix$Run, names(renameMap))
    designMatrix$Run[!is.na(hit)] <- unname(unlist(renameMap))[hit[!is.na(hit)]]
    designMatrix
}

#' C4. Rename the sample columns of every assay.
#' @noRd
renameOmicsDesignAssayColumns <- function(assayList, renameMap) {
    for (assayName in names(assayList)) {
        assayColumns <- names(assayList[[assayName]])
        renamed <- renameMap[assayColumns]
        toRename <- !is.na(renamed)
        assayColumns[toRename] <- unname(renamed[toRename])
        names(assayList[[assayName]]) <- assayColumns
    }
    assayList
}

#' C4. Rename the tracked sample names.
#' @noRd
renameOmicsDesignTrackedSamples <- function(sampleNames, renameMap) {
    renamed <- renameMap[sampleNames]
    toRename <- !is.na(renamed)
    sampleNames[toRename] <- unname(renamed[toRename])
    sampleNames
}

#' C4. A rename applied to the design, the assays and the tracked names.
#' @return A list: `designMatrix`, `assayList`, `sampleNames`.
#' @noRd
applyOmicsDesignSampleRenameMap <- function(designMatrix, assayList, sampleNames, renameMap) {
    list(designMatrix = renameOmicsDesignRuns(designMatrix, renameMap),
        assayList = renameOmicsDesignAssayColumns(assayList, renameMap),
        sampleNames = renameOmicsDesignTrackedSamples(sampleNames, renameMap))
}

#' C4. The bulk rename map (`extract_experiment`): a character range, or the text before or after
#' the underscore. The range mode stops silently (`shiny::req`) without both bounds, as today.
#' @return A named character vector, old name -> new name.
#' @noRd
buildOmicsDesignBulkRenameMap <- function(samplesToTransform, transformMode, rangeStart = NULL, rangeEnd = NULL) {
    renamed <- vapply(samplesToTransform, function(sampleName) {
        if (transformMode == "range") {
            shiny::req(rangeStart, rangeEnd)
            return(extract_experiment(sampleName, mode = "range", start = rangeStart, end = rangeEnd))
        }
        if (transformMode == "before_underscore") return(extract_experiment(sampleName, mode = "start"))
        if (transformMode == "after_underscore") return(extract_experiment(sampleName, mode = "end"))
        stop("Unsupported transform mode.")
    }, character(1))
    stats::setNames(renamed, samplesToTransform)
}

#' C4. Add a factor name (trimmed) unless it is empty or already listed.
#' @noRd
appendOmicsDesignFactorName <- function(currentFactors, newFactorName) {
    trimmed <- trimws(newFactorName)
    if (trimmed == "" || trimmed %in% currentFactors) return(currentFactors)
    c(currentFactors, trimmed)
}

#' C4. The replicate numbers of an assignment: consecutive from the start, else NA.
#' @noRd
buildOmicsDesignReplicateNumbers <- function(selectedRuns, replicateStart) {
    if (!is.null(replicateStart) && !is.na(replicateStart)) {
        return(seq(replicateStart, length.out = length(selectedRuns)))
    }
    NA_integer_
}

#' Whether a typed replicate number can be used: one whole number of 1 or more (an emptied box sends NA).
#' @noRd
omicsDesignUsableReplicateNumber <- function(number) {
    is.numeric(number) && length(number) == 1L && is.finite(number) && number >= 1 && number == round(number)
}

#' KIT-337. The replicate numbers a set of sample names declare: the number at the end of each name, when every name
#' is the same text followed by a different whole number of at least 1 (`Sera_5`, `Sera_6` give 5 and 6). NULL when
#' any name does not fit, so that nothing is guessed. The numbers follow the order of `runs`.
#' @noRd
omicsDesignReplicateNumbersFromNames <- function(runs) {
    runs <- as.character(runs)
    if (length(runs) == 0L || anyNA(runs)) return(NULL)
    parts <- regmatches(runs, regexec("^(.*[^0-9])([0-9]+)$", runs))
    if (any(lengths(parts) != 3L)) return(NULL)
    stems <- vapply(parts, function(part) part[[2L]], character(1))
    numbers <- as.numeric(vapply(parts, function(part) part[[3L]], character(1)))
    if (length(unique(stems)) != 1L || anyDuplicated(numbers) > 0L || any(numbers < 1) ||
        any(numbers > .Machine$integer.max)) {
        return(NULL)
    }
    as.integer(numbers)
}

#' KIT-337. DRAFT wording: the refusal when "take the replicate numbers from the sample names" is ticked and the names
#' of the selected samples do not carry them.
#' @noRd
omicsDesignReplicateNamesRefusalText <- function() {
    paste0("The replicate numbers were not assigned: the selected sample names must all be the same text followed by a ",
        "different number (for example Sera_5 and Sera_6). Untick the box to number the samples from the starting ",
        "number, or rename the samples.")
}

#' KIT-337. DRAFT wording: the box beside the starting replicate number. Off by default, so the numbering one after
#' another from the starting number stays as it was.
#' @noRd
omicsDesignReplicateNameControl <- function(ns) {
    shiny::checkboxInput(ns("replicate_from_names"),
        "Take the replicate numbers from the sample names (Sera_5 is replicate 5) instead of the starting number",
        value = FALSE)
}

#' KIT-337 (VAL-826). The warning for an Assign that numbers by position while the names skip a number: every selected
#' name is the same text (possibly none: bare run ids) followed by a different whole number, and the sorted numbers
#' are not consecutive. NULL (no warning) when the numbers are consecutive, when any name carries no trailing number,
#' or when the texts differ or a number repeats. Display only: it changes no number.
#' @param runs The selected sample names.
#' @param assigned The replicate numbers the Assign gave them, in the order of `runs`.
#' @noRd
omicsDesignReplicateGapWarning <- function(runs, assigned) {
    runs <- as.character(runs)
    parts <- regmatches(runs, regexec("^(.*?)([0-9]+)$", runs))
    if (length(runs) < 2L || anyNA(runs) || any(lengths(parts) != 3L)) return(NULL)
    stems <- vapply(parts, function(part) part[[2L]], character(1))
    numbers <- as.numeric(vapply(parts, function(part) part[[3L]], character(1)))
    if (length(unique(stems)) != 1L || anyDuplicated(numbers) > 0L) return(NULL)
    ordered <- sort(unique(numbers))
    gap_at <- which(diff(ordered) > 1)
    if (length(gap_at) == 0L) return(NULL)
    # Only the first 6 missing numbers are built, so a long trailing number never makes a huge range.
    missing <- numeric()
    for (i in gap_at) {
        missing <- c(missing, ordered[[i]] + seq_len(min(ordered[[i + 1L]] - ordered[[i]] - 1, 6L)))
        if (length(missing) > 5L) break
    }
    shown <- format(utils::head(missing, 5L), scientific = FALSE, trim = TRUE)
    paste0("The sample names skip a number: ", paste(format(sort(numbers), scientific = FALSE, trim = TRUE),
        collapse = ", "), " has no ", paste(shown, collapse = ", "), if (length(missing) > 5L) ", ..." else "",
        ". The samples were numbered ", paste(assigned[order(numbers)], collapse = ", "),
        " one after another from the starting number, so these replicate numbers do not follow the names. To keep ",
        "the numbers of the names, tick \"Take the replicate numbers from the sample names\" (only possible when ",
        "the names are the same text followed by a number); or assign the samples before and after the gap in two ",
        "steps, each with its own starting number; or import a design that declares the replicate numbers.")
}

#' KIT-337. The replicate numbers of an assignment, in the order of the design's selected rows: from the sample names
#' when asked (stop when the names do not carry them), else consecutive from the start (`buildOmicsDesignReplicateNumbers`).
#' @noRd
resolveOmicsDesignReplicateNumbers <- function(designMatrix, selected, selectedRuns, replicateStart, fromNames = FALSE,
                                               consecutive = buildOmicsDesignReplicateNumbers) {
    if (!isTRUE(fromNames)) return(consecutive(selectedRuns, replicateStart))
    numbers <- omicsDesignReplicateNumbersFromNames(designMatrix$Run[selected])
    if (is.null(numbers)) {
        cli::cli_abort(omicsDesignReplicateNamesRefusalText(), class = "omics_design_replicate_names_refused")
    }
    numbers
}

#' C4. The group name: the chosen factor levels joined by `_`, NA when none.
#' @noRd
buildOmicsDesignGroupName <- function(factor1Selection, factor2Selection = NULL, factor3Selection = NULL) {
    chosen <- function(value) !is.null(value) && value != ""
    factorParts <- c()
    if (chosen(factor1Selection)) factorParts <- c(factorParts, factor1Selection)
    if (chosen(factor2Selection)) factorParts <- c(factorParts, factor2Selection)
    if (chosen(factor3Selection)) factorParts <- c(factorParts, factor3Selection)
    if (length(factorParts) == 0) return(NA_character_)
    paste(factorParts, collapse = "_")
}

#' C4. The assigned groups, in design order.
#' @noRd
listOmicsDesignAssignedGroups <- function(designMatrix) {
    unique(designMatrix$group[!is.na(designMatrix$group) & designMatrix$group != ""])
}

#' C4. Assign factor levels, group and replicate numbers to the selected runs.
#' @noRd
applyOmicsDesignMetadataAssignment <- function(designMatrix, selectedRuns, factor1Selection, factor2Selection = NULL,
                                               factor3Selection = NULL, replicateStart = NULL, replicateFromNames = FALSE) {
    selected <- which(designMatrix$Run %in% selectedRuns)
    designMatrix$factor1[selected] <- factor1Selection %||% NA_character_
    designMatrix$factor2[selected] <- factor2Selection %||% NA_character_
    designMatrix$factor3[selected] <- if (!is.null(factor3Selection) && factor3Selection != "") {
        factor3Selection
    } else {
        NA_character_
    }
    numbers <- resolveOmicsDesignReplicateNumbers(designMatrix, selected, selectedRuns, replicateStart,
        replicateFromNames)
    # KIT-337: the positional path gives the start's type (a double from the GUI); the names path matches it.
    designMatrix$replicates[selected] <- if (isTRUE(replicateFromNames)) as.numeric(numbers) else numbers
    designMatrix$group[selected] <- buildOmicsDesignGroupName(factor1Selection, factor2Selection, factor3Selection)
    # KIT-222 (OD-1): a new assignment ends the runs' technical-replicate marking.
    if ("tech_reps" %in% names(designMatrix)) designMatrix$tech_reps[selected] <- NA
    designMatrix
}

#' KIT-314 (VAL-559, VAL-560, VAL-561). The batch, plate or plex of the selected runs, as entered in the builder: a
#' non-empty value is set, an empty one clears the selected runs' batch. The design's `batch` column is created when
#' the design has none; nothing else in the design changes.
#' @param designMatrix The design table.
#' @param selectedRuns The runs to give the value.
#' @param batchValue One text value.
#' @return The design table.
#' @noRd
applyOmicsDesignBatchAssignment <- function(designMatrix, selectedRuns, batchValue) {
    value <- trimws(as.character(batchValue %||% ""))[1L]
    if (is.na(value)) value <- ""
    # An empty value on a design with no batch column changes nothing (no all-missing column is created).
    if (!nzchar(value) && !"batch" %in% names(designMatrix)) return(designMatrix)
    designMatrix$batch <- if ("batch" %in% names(designMatrix)) as.character(designMatrix$batch) else NA_character_
    selected <- which(designMatrix$Run %in% selectedRuns)
    designMatrix$batch[selected] <- if (nzchar(value)) value else NA_character_
    designMatrix
}

#' KIT-314. The runs a save would keep that have no batch while others have one (either every sample has a batch or
#' none has). Empty when no run has a batch.
#' @param designMatrix The design table.
#' @param removedSamples The runs the user removed.
#' @return A character vector of runs.
#' @noRd
omicsDesignBatchMissingRuns <- function(designMatrix, removedSamples = character(0)) {
    if (!is.data.frame(designMatrix) || !"batch" %in% names(designMatrix)) return(character(0))
    kept <- !is.na(designMatrix$group) & designMatrix$group != "" & !designMatrix$Run %in% removedSamples &
        !omicsDesignSampleRoles(designMatrix) %in% c("blank", "empty")
    batch <- trimws(as.character(designMatrix$batch[kept]))
    missing <- is.na(batch) | !nzchar(batch)
    if (all(missing)) return(character(0))
    as.character(designMatrix$Run[kept][missing])
}

#' `omicsDesignBatchMissingRuns()` of a design whose sample and group columns have other names.
#' @noRd
omicsBatchGapSamples <- function(design, sample_column = "Run", group_column = "group") {
    if (!is.data.frame(design) || !all(c(sample_column, group_column, "batch") %in% names(design))) return(character(0))
    omicsDesignBatchMissingRuns(data.frame(Run = as.character(design[[sample_column]]),
        group = as.character(design[[group_column]]), batch = as.character(design$batch)))
}

#' KIT-314. DRAFT wording for the owner (VAL-560 F): the save refusal for a partly entered batch.
#' @noRd
omicsDesignBatchMissingText <- function(runs) {
    paste0("The design was not saved: a batch, plate or plex is entered for some samples but not for ",
        paste(runs, collapse = ", "), ". Enter it for every sample, or remove it from all of them.")
}

#' KIT-314 (VAL-559, VAL-560 C, R3-01). What the design's declared batch allows, read from the design table alone. The
#' group comes from the column `group_column` (the design's group slot), the batch from the lower-case `batch` column.
#'
#' Declared: every sample that has a group has a non-empty batch value and there are at least two distinct values;
#' levels with one sample are allowed. With X0 the group design with intercept, B the batch indicators and
#' X1 = [X0, B], the group comparisons are estimable beside a fixed batch term only when the groups add g - 1
#' dimensions beyond the batch: `group_df_added` = rank(X1) - rank([1, B]) equals g - 1. `class` is defined for the
#' batch term alone (k = 0), and does not depend on any RUV option or factor count: `"aliased"` when that fails (a batch
#' that is a function of the group, every batch inside one group, a batch holding several whole groups);
#' `"too_few_df"` when `residual_df` = n - rank(X1) is below one residual degree of freedom, the package's threshold
#' (`ruvFactorCountLimit`); else `"estimable"`. Whether a RUV step with k factors fits beside the batch is the combined
#' option's own availability (residual_df - 1 >= 1 at k = 1), not part of `class`.
#' `inestimable_pairs` lists the group pairs whose contrast is not estimable under `~ 0 + group + batch`.
#' @param design The design table.
#' @param group_column The name of the group column.
#' @return A list: `declared`, `n_levels`, `class`, `group_df_added`, `residual_df`, `inestimable_pairs` (a data frame
#'   of `group_a` and `group_b`). Without a declared batch `class`, `group_df_added` and `residual_df` are NA.
#' @noRd
omicBatchDeclaration <- function(design, group_column) {
    notDeclared <- function(nLevels = 0L) {
        list(declared = FALSE, n_levels = as.integer(nLevels), class = NA_character_, group_df_added = NA_integer_,
            residual_df = NA_integer_, inestimable_pairs = data.frame(group_a = character(0), group_b = character(0)))
    }
    if (!is.data.frame(design) || !"batch" %in% names(design) || !checkmate::test_string(group_column) ||
        !group_column %in% names(design)) return(notDeclared())
    group <- trimws(as.character(design[[group_column]]))
    hasGroup <- !is.na(group) & nzchar(group)
    group <- group[hasGroup]
    batch <- trimws(as.character(design$batch[hasGroup]))
    batch[!nzchar(batch)] <- NA_character_
    batchLevels <- unique(batch[!is.na(batch)])
    if (length(group) == 0L || anyNA(batch) || length(batchLevels) < 2L) return(notDeclared(length(batchLevels)))
    indicators <- function(values) {
        levels <- sort(unique(values))
        matrix(as.numeric(outer(values, levels, "==")), nrow = length(values), dimnames = list(NULL, levels))
    }
    groups <- sort(unique(group))
    rankOf <- function(x) qr(x)$rank
    groupIndicators <- indicators(group)
    batchIndicators <- indicators(batch)
    design1 <- cbind(groupIndicators, batchIndicators)
    rank1 <- rankOf(design1)
    groupDfAdded <- rank1 - rankOf(batchIndicators)
    residualDf <- length(group) - rank1
    pairs <- if (length(groups) > 1L) utils::combn(groups, 2L, simplify = FALSE) else list()
    inestimable <- Filter(function(pair) {
        contrast <- c(as.numeric(groups == pair[1L]) - as.numeric(groups == pair[2L]), rep(0, ncol(batchIndicators)))
        rankOf(rbind(design1, contrast)) > rank1
    }, pairs)
    list(declared = TRUE, n_levels = length(batchLevels),
        class = if (groupDfAdded < length(groups) - 1L) {
            "aliased"
        } else if (residualDf < 1L) {
            "too_few_df"
        } else {
            "estimable"
        },
        group_df_added = as.integer(groupDfAdded), residual_df = as.integer(residualDf),
        inestimable_pairs = data.frame(group_a = vapply(inestimable, `[`, character(1), 1L),
            group_b = vapply(inestimable, `[`, character(1), 2L)))
}

#' C4. Mark runs of one group as technical replicates of one biological replicate (`lowest`,
#' `first` or a `manual` number). KIT-222 (owner's OD-1, 2026-11-25): no other run's number is moved; in every mode
#' the edit is refused when the resulting number belongs to a marked run of the group outside the selection
#' (`number_held`), or when a selected run is marked and a marked run outside the selection holds its number (only some
#' of a sample's runs re-marked, `partial_sample`); after the edit the group's numbers are replaced by their ranks 1..m
#' in their existing order, so the numbers stay consecutive (the integration pairs samples across omics by them).
#' @return A list: `ok`, `type`, `message` (the notification), `designMatrix`, and on a refusal `code` (`too_few`,
#'   `groups`, `bad_number`, `number_held` or `partial_sample`).
#' @noRd
applyOmicsDesignTechRepAssignment <- function(designMatrix, techRepSamples, assignmentMode,
                                              manualReplicateNumber = NULL) {
    refuse <- function(message, code) {
        list(ok = FALSE, type = "warning", message = message, code = code, designMatrix = designMatrix)
    }
    listRuns <- function(rows) paste(designMatrix$Run[rows], collapse = ", ")
    if (length(techRepSamples) < 2) return(refuse("Please select at least two samples.", "too_few"))
    selected <- which(designMatrix$Run %in% techRepSamples)
    selectedGroups <- unique(designMatrix$group[selected])
    if (length(selectedGroups) > 1 || any(is.na(selectedGroups))) {
        return(refuse("All selected samples must belong to the same group.", "groups"))
    }
    if (identical(assignmentMode, "manual") && !omicsDesignUsableReplicateNumber(manualReplicateNumber)) {
        # DRAFT wording for the owner.
        return(refuse("Replicate number must be a whole number of 1 or more, so nothing was changed.", "bad_number"))
    }
    if (!isTRUE(assignmentMode %in% c("lowest", "first", "manual"))) {
        return(refuse("The way of numbering technical replicates was not recognised, so nothing was changed.",
            "bad_mode"))
    }
    baseReplicateNumber <- switch(assignmentMode,
        lowest = min(designMatrix$replicates[selected], na.rm = TRUE),
        first = designMatrix$replicates[designMatrix$Run == techRepSamples[1]],
        manual = manualReplicateNumber)
    marks <- if ("tech_reps" %in% names(designMatrix)) designMatrix$tech_reps else rep(NA, nrow(designMatrix))
    inGroup <- which(designMatrix$group == selectedGroups[1] & !is.na(designMatrix$group))
    markedOthers <- setdiff(inGroup, selected)
    markedOthers <- markedOthers[!is.na(marks[markedOthers])]
    selectedMarked <- selected[!is.na(marks[selected])]
    partial <- markedOthers[designMatrix$replicates[markedOthers] %in% designMatrix$replicates[selectedMarked]]
    if (length(partial) > 0) {
        sampleRows <- sort(union(selectedMarked[designMatrix$replicates[selectedMarked] %in%
            designMatrix$replicates[partial]], partial))
        return(refuse(paste0("Selected runs ", listRuns(selected), ": ",
            listRuns(intersect(sampleRows, selected)), " is already marked with ", listRuns(setdiff(sampleRows, selected)),
            " as one biological sample. Select all runs of that sample (", listRuns(sampleRows),
            ") together in one action, with any further runs of the same sample."), "partial_sample"))
    }
    held <- markedOthers[designMatrix$replicates[markedOthers] %in% baseReplicateNumber]
    if (length(held) > 0) {
        return(refuse(paste0("Replicate number ", baseReplicateNumber, " already belongs to ", listRuns(held),
            " in group ", selectedGroups[1], ", marked as another biological sample. Choose a number no other ",
            "sample uses."), "number_held"))
    }
    # The column's type as base left it: base subtracted a double from every other run of the group numbered above
    # the selection's highest number, which made an integer column double (KIT-222 G1).
    baseShifted <- any(designMatrix$replicates[setdiff(inGroup, selected)] >
        max(designMatrix$replicates[selected], na.rm = TRUE), na.rm = TRUE)
    designMatrix$replicates[selected] <- baseReplicateNumber
    techRepMapping <- stats::setNames(seq_along(techRepSamples), techRepSamples)
    designMatrix$tech_reps[selected] <- techRepMapping[designMatrix$Run[selected]]
    numbers <- designMatrix$replicates[inGroup]
    ranks <- match(numbers, sort(unique(numbers)))
    designMatrix$replicates[inGroup] <- if (is.integer(numbers) && !baseShifted) ranks else as.numeric(ranks)
    list(ok = TRUE, type = "message",
        message = paste("Assigned", length(techRepSamples), "samples as technical replicates"),
        designMatrix = designMatrix)
}

#' C4. Add the contrast `group1` against `group2` (`group1.vs.group2`) unless it is incomplete,
#' self-referential or already listed.
#' @noRd
appendOmicsDesignContrast <- function(currentContrasts, group1, group2) {
    if (is.null(group1) || is.null(group2) || group1 == "" || group2 == "" || group1 == group2) {
        return(currentContrasts)
    }
    contrastName <- paste0(group1, ".vs.", group2)
    if (contrastName %in% currentContrasts$contrast_name) return(currentContrasts)
    rbind(currentContrasts, data.frame(contrast_name = contrastName, numerator = group1, denominator = group2,
        stringsAsFactors = FALSE))
}

#' Why Add Contrast adds nothing for this choice, or NULL when it adds a comparison. DRAFT wording for the owner.
#' @noRd
omicsDesignContrastRefusal <- function(currentContrasts, group1, group2) {
    if (is.null(group1) || is.null(group2) || !nzchar(group1) || !nzchar(group2)) {
        return("No comparison was added: choose a group in both boxes.")
    }
    if (identical(group1, group2)) {
        return("No comparison was added: both boxes are the same group. Choose two different groups.")
    }
    if (paste0(group1, ".vs.", group2) %in% currentContrasts$contrast_name) {
        return(sprintf("No comparison was added: %s against %s is already in the list.", group1, group2))
    }
    NULL
}

#' C4. Add runs to the removed runs.
#' @noRd
appendOmicsDesignRemovedSamples <- function(currentRemovedSamples, selectedSamples) {
    unique(c(currentRemovedSamples, selectedSamples))
}

# ------------------------------------------------------------------------------------------------
# C5: the save payload.
# ------------------------------------------------------------------------------------------------

#' C5. The saved design: the assigned runs that are not removed, in the design's order, with
#' `tech_rep_group` (`<group>_<replicates>`).
#' @noRd
buildOmicsDesignSaveDesignMatrix <- function(designMatrix, removedSamples = character(0)) {
    designMatrix |>
        dplyr::filter(!is.na(group) & group != "") |>
        dplyr::filter(!Run %in% removedSamples) |>
        dplyr::mutate(tech_rep_group = paste(group, replicates, sep = "_"))
}

#' C5. The saved assays: the id and annotation columns, then the assigned runs in the design's order
#' (the save's run order is the design's).
#' @param idKey The column mapping's id key (`design$id_mapping_key`).
#' @noRd
buildOmicsDesignSaveDataList <- function(dataCln, assignedSamples, colMap, idKey) {
    lapply(dataCln, function(assayDf) {
        keepCols <- c(colMap[[idKey]], colMap$annotation_col)
        keepCols <- keepCols[!is.na(keepCols) & nzchar(keepCols)]
        keepCols <- keepCols[keepCols %in% names(assayDf)]
        assayDf[, unique(c(keepCols, intersect(assignedSamples, names(assayDf)))), drop = FALSE]
    })
}

#' Whether the model names the groups `group<name>`, so that comparisons must too. Decided by the model matrix's own
#' column names, not by how the formula is spelt: `~ 0 + group`, `~ group + 0` and `~ group - 1` are one model. A model
#' with an intercept has no column for its reference group. Without a design that the formula can be built on (no groups
#' assigned yet, a column it names missing), the formula's terms decide: no intercept and `group` the first of them.
#' @param formulaString The model formula. @param design A design table with a `group` column, or NULL.
#' @return TRUE or FALSE.
#' @noRd
omicsDesignContrastsUseGroupPrefix <- function(formulaString, design = NULL) {
    if (!omicsDesignScalarString(formulaString)) return(FALSE)
    formula <- tryCatch(stats::as.formula(formulaString), error = function(e) NULL)
    if (is.null(formula)) return(FALSE)
    assigned <- if (is.data.frame(design) && "group" %in% names(design)) {
        design[!is.na(design$group) & nzchar(trimws(as.character(design$group))), , drop = FALSE]
    }
    if (NROW(assigned)) {
        columns <- tryCatch({
            labelled <- asOmicsDesignLabels(assigned)
            frame <- stats::model.frame(formula, labelled, na.action = stats::na.pass)
            colnames(stats::model.matrix(formula, frame))
        }, error = function(e) NULL)
        if (!is.null(columns)) return(all(paste0("group", unique(as.character(assigned$group))) %in% columns))
    }
    terms <- tryCatch(stats::terms(formula), error = function(e) NULL)
    !is.null(terms) && attr(terms, "intercept") == 0L && identical(attr(terms, "term.labels")[1L], "group")
}

#' The Save refusal for comparisons that could mean two things, or NULL (the run refuses them too).
#' @noRd
omicsDesignAmbiguousRefusal <- function(design, formulaString, contrastsTbl) {
    if (!NROW(contrastsTbl)) return(NULL)
    columns <- tryCatch(colnames(stats::model.matrix(stats::as.formula(formulaString),
        asOmicsDesignLabels(as.data.frame(design)))), error = function(e) NULL)
    if (is.null(columns)) return(NULL)
    reasons <- daAmbiguousContrastReasons(columns, contrastsTbl$contrasts, design$group)
    two <- which(!is.na(reasons))
    if (length(two)) sprintf("The design was not saved. The comparison %s: %s.", contrastsTbl$friendly_names[[two[[1L]]]],
        sub("then run again", "then run", reasons[[two[[1L]]]], fixed = TRUE))
}

#' C5. The contract's contrasts table from the builder's contrasts: the friendly name is the
#' builder's `A.vs.B` with dots as `_` (`A_vs_B`); the contrast is `groupA-groupB` under a
#' `~ 0 + group` formula, else `A-B`. NULL without contrasts.
#' @return A data frame (`contrasts`, `friendly_names`, `full_format`), or NULL.
#' @noRd
buildOmicsDesignSaveContrastsTable <- function(contrastData, formulaString, design = NULL) {
    if (is.null(contrastData) || nrow(contrastData) == 0) return(NULL)
    groupPrefix <- omicsDesignContrastsUseGroupPrefix(formulaString, design)
    friendlyNames <- gsub("\\.", "_", contrastData$contrast_name)
    contrastStrings <- if (groupPrefix) {
        paste0("group", contrastData$numerator, "-group", contrastData$denominator)
    } else {
        paste0(contrastData$numerator, "-", contrastData$denominator)
    }
    # KIT-115 (A103-06): a reopened contrast that could not be split has no denominator and is written as it was read.
    whole <- !nzchar(contrastData$denominator)
    contrastStrings[whole] <- contrastData$numerator[whole]
    data.frame(contrasts = contrastStrings, friendly_names = friendlyNames,
        full_format = paste0(friendlyNames, "=", contrastStrings), stringsAsFactors = FALSE)
}

#' KIT-222. The keys of a design that hold runs of more than one marking action: (D1) a key in which a technical
#' replicate number (`tech_reps`, not NA) repeats, so runs of two marking actions share it; (D2) a key of two or more
#' runs of which some are marked and some are not. Empty when the design has no `tech_reps` column (a hand-written
#' design without it declares technical replicates by a shared number, which cannot be checked).
#' @param design A design data frame.
#' @param key The key column (default `tech_rep_group`), used when `keys` is NULL.
#' @param keys Optional key per row (the technical-replicate block a consumer uses).
#' @param run The run column naming the rows in the result.
#' @return A data frame: `key`, `rule` (`D1` or `D2`) and `runs` (the key's runs, comma-separated), one row per key.
#' @noRd
findOmicsDesignReplicateKeyCollisions <- function(design, key = "tech_rep_group", keys = NULL, run = "Run") {
    empty <- data.frame(key = character(), rule = character(), runs = character(), stringsAsFactors = FALSE)
    if (!is.data.frame(design) || !"tech_reps" %in% names(design)) return(empty)
    if (is.null(keys)) {
        if (!key %in% names(design)) return(empty)
        keys <- design[[key]]
    }
    keys <- as.character(keys)
    runs <- if (run %in% names(design)) as.character(design[[run]]) else as.character(seq_len(nrow(design)))
    marks <- design$tech_reps
    found <- lapply(unique(keys[!is.na(keys)]), function(value) {
        rows <- which(keys == value)
        if (length(rows) < 2L) return(NULL)
        marked <- !is.na(marks[rows])
        rule <- if (anyDuplicated(marks[rows][marked]) > 0L) "D1" else if (any(marked) && any(!marked)) "D2" else NA
        if (is.na(rule)) return(NULL)
        data.frame(key = value, rule = rule, runs = paste(runs[rows], collapse = ", "), stringsAsFactors = FALSE)
    })
    found <- do.call(rbind, found)
    if (is.null(found)) empty else found
}

#' KIT-222. The text of a design whose biological-sample names hold runs of more than one marking action, as an opened
#' project and the analysis steps show it (DRAFT wording, docs/qa/workflow-execution/kit/kit-222/wording.md).
#' @param collisions `findOmicsDesignReplicateKeyCollisions()`'s result (one or more rows).
#' @noRd
omicsDesignReplicateKeyCollisionText <- function(collisions) {
    paste0("This design gives one biological sample's name to runs of two samples (",
        paste(sprintf("'%s': %s", collisions$key, collisions$runs), collapse = "; "), "): the runs were marked as ",
        "technical replicates in separate steps, or beside a run that is not marked, so analyses that use technical ",
        "replicates would treat two biological samples as one. Re-open the design, mark the runs of each biological ",
        "sample together, each sample with its own number, save it, then apply Quality Control again and run the ",
        "normalisation and the later steps. If these runs are one ",
        "sample, mark all of them in one action. To check a saved design: in Study_report/design_matrix.tab, count ",
        "the distinct tech_rep_group values in each group; fewer than the biological samples you put in that group ",
        "means two samples were analysed as one.")
}

#' KIT-222 (owner's OD-3, 2026-11-25). Refuse a design whose biological-sample names hold runs of more than one marking
#' action: an error of class `omics_design_replicate_key_collision` (and `trx_error`, so that the transcriptomics
#' design check shows it) carrying the collisions. Inside `replayWorkflowAnalysisRecord` (option
#' `MultiScholaR.replicate_key_collisions = "record"`) the collisions are recorded instead and the replay states them.
#' @inheritParams findOmicsDesignReplicateKeyCollisions
#' @return `design`, invisibly, when no key collides.
#' @noRd
refuseOmicsDesignReplicateKeyCollision <- function(design, key = "tech_rep_group", keys = NULL, run = "Run") {
    collisions <- findOmicsDesignReplicateKeyCollisions(design, key, keys, run)
    if (nrow(collisions) == 0L) return(invisible(design))
    recorder <- getOption("MultiScholaR.replicate_key_collisions")
    if (is.environment(recorder)) {
        recorder$collisions <- unique(rbind(recorder$collisions, collisions))
        return(invisible(design))
    }
    rlang::abort(omicsDesignReplicateKeyCollisionText(collisions),
        class = c("omics_design_replicate_key_collision", "trx_error"), collisions = collisions)
}

#' KIT-222 (owner's OD-3). On opening a project: when the design's biological-sample names hold runs of more than one
#' technical-replicate marking action, say so (a warning of class `omics_design_replicate_key_collision_open`, the log,
#' and a notification in a running app). The analysis steps then refuse through `resolveProtTechnicalReplicateBlock`.
#' @param design The opened design (NULL when the project holds none).
#' @param group_id,technical_replicate_id The design's group and technical-replicate columns.
#' @param run The run column.
#' @return The collisions, invisibly.
#' @noRd
noteOmicsDesignReplicateKeyCollisionOnOpen <- function(design, group_id = "group", technical_replicate_id = "tech_rep_group",
                                                     run = "Run") {
    design <- tryCatch(as.data.frame(design), error = function(error) NULL)
    if (is.null(design) || !is.character(technical_replicate_id) || length(technical_replicate_id) != 1L ||
        is.na(technical_replicate_id) || !technical_replicate_id %in% names(design)) {
        return(invisible(findOmicsDesignReplicateKeyCollisions(NULL)))
    }
    keys <- as.character(design[[technical_replicate_id]])
    if (is.character(group_id) && length(group_id) == 1L && isTRUE(group_id %in% names(design))) {
        group <- as.character(design[[group_id]])
        nested <- all(vapply(split(group, keys), function(g) length(unique(g)) == 1L, logical(1)))
        if (!nested) keys <- paste(group, keys, sep = "_")
    }
    collisions <- findOmicsDesignReplicateKeyCollisions(design, keys = keys, run = run)
    if (nrow(collisions) == 0L) return(invisible(collisions))
    text <- omicsDesignReplicateKeyCollisionText(collisions)
    logger::log_warn(text)
    if (!is.null(shiny::getDefaultReactiveDomain())) {
        tryCatch(shiny::showNotification(text, type = "warning", duration = NULL), error = function(error) NULL)
    }
    cli::cli_warn("{text}", class = "omics_design_replicate_key_collision_open")
    invisible(collisions)
}

#' KIT-222. The design of an owner's head state, its group and technical-replicate slots, or NULL.
#' @noRd
readWorkflowHeadDesignForKeyCheck <- function(manager) {
    tryCatch(withWorkflowStateScope(manager, function() {
        reference <- getWorkflowStateReference(manager)
        if (is.null(reference)) return(NULL)
        spec <- readWorkflowStateMetadata(manager, reference)$data
        list(design = as.data.frame(materializeWorkflowTable(manager$.context, spec$components$design_matrix)),
            group_id = spec$slots$group_id %||% "group", technical_replicate_id = spec$slots$technical_replicate_id %||% NA,
            run = spec$slots$sample_id %||% "Run")
    }), error = function(error) NULL)
}

#' A replicate number that is not there: empty, `NA`, `NaN`, `N/A` or a dash, as a file or a number box writes it.
#' @noRd
omicsDesignNumberMissing <- function(replicates) {
    number <- trimws(as.character(replicates))
    is.na(number) | tolower(number) %in% c("", "na", "nan", "n/a", "-")
}

#' The runs that would be joined only because their replicate number is missing: two or more ordinary samples (not
#' pooled, QC, blank or empty, as declared or as their names suggest) of one group without a number, also where no run of
#' any group has one. None where a group's runs without a number were marked in one action.
#' @param design The design (`Run`, `group`, `replicates`; `tech_reps` and `sample_role` when it has them).
#' @return The run names (character, possibly empty).
#' @noRd
omicsDesignMissingNumberRuns <- function(design) {
    design <- as.data.frame(design)
    if (!all(c("Run", "group", "replicates") %in% names(design))) return(character())
    roles <- stats::setNames(omicsDesignSampleRoles(design), design$Run)
    suggested <- omicsSuggestedSampleRoles(design)
    roles[names(suggested)] <- suggested
    rows <- design[roles == "sample" & !is.na(design$group) & nzchar(as.character(design$group)), , drop = FALSE]
    group <- as.character(rows$group)
    missing <- omicsDesignNumberMissing(rows$replicates)
    marks <- if ("tech_reps" %in% names(rows)) rows$tech_reps else rep(NA, nrow(rows))
    joined <- unlist(lapply(split(which(missing), group[missing]), function(at) {
        one_action <- !anyNA(marks[at]) && !anyDuplicated(marks[at])
        if (length(at) < 2L || one_action) NULL else at
    }), use.names = FALSE)
    as.character(rows$Run)[sort(joined)]
}

#' Why Normalisation, the differential analysis and (proteomics, DIA) imputation and the peptide replicate filter (on a
#' column other than 'group') are not run on the design in use for want of a replicate number (one rule for every press, whether or not RUV is chosen): runs
#' of a group that would be counted as one sample because their number is missing, or (transcriptomics) runs whose counts
#' were already added together for that reason. NULL when no number that matters is missing.
#' @param state A state as `readWorkflowOmicsMetadata` reads it: `design_matrix` and `slots` (`sample_id`, `args`).
#' @param adopted TRUE for a state loaded from a saved session that holds no imported data: the way out starts with the
#'   import.
#' @noRd
omicsMissingNumberRefusal <- function(state, adopted = FALSE) {
    design <- as.data.frame(state$design_matrix)
    slots <- state$slots
    if (!nrow(design) || !length(slots$sample_id) || !slots$sample_id %in% names(design)) return(NULL)
    design$Run <- as.character(design[[slots$sample_id]])
    summed <- slots$args$technical_replicates_summed
    if (length(summed) && all(c("group", "replicates") %in% names(design))) {
        # one row per unit is left, the first run's: no number and no mark means the sum was for want of the number
        marks <- if ("tech_reps" %in% names(design)) design$tech_reps else rep(NA, nrow(design))
        unnumbered <- design$Run[omicsDesignNumberMissing(design$replicates) & is.na(marks) &
            omicsDesignSampleRoles(design) == "sample"]
        runs <- unlist(summed[intersect(names(summed)[lengths(summed) > 1L], unnumbered)], use.names = FALSE)
        if (length(runs)) {
            return(sprintf(paste("The counts of runs %s were added together as one sample because they have no replicate",
                "number: import your data again, and give each run its replicate number on the Design page or in the",
                "design file."), paste(runs, collapse = ", ")))
        }
    }
    runs <- omicsDesignMissingNumberRuns(design)
    if (!length(runs)) return(NULL)
    sprintf(if (isTRUE(adopted)) {
        paste("Runs %s have no replicate number, so the runs of a group would be analysed as one sample. This saved",
            "session holds no imported data: import your data again on the Import tab, give each run its replicate",
            "number on the Design page, save the design, and run Quality Control,",
            "Normalisation and the later steps.")
    } else {
        paste("Runs %s have no replicate number, so the runs of a group would be analysed as one sample: give each its",
            "replicate number on the Design page, save the design, and run Quality",
            "Control, Normalisation and the later steps again.")
    }, paste(runs, collapse = ", ")) |> paste0(omicsNoNumberWordNote(design, runs))
}

#' The sentence for a word such as "Na" typed where the replicate number goes, or "" when the runs' places are empty.
#' @param design The design.
#' @param runs The runs refused.
#' @noRd
omicsNoNumberWordNote <- function(design, runs) {
    design <- as.data.frame(design)
    words <- trimws(as.character(design$replicates[design$Run %in% runs]))
    words <- unique(words[!is.na(words) & !words %in% c("", "-")])
    if (!length(words)) return("")
    sprintf(" The %s %s read as \"no number\": enter a number, or another label.",
        if (length(words) > 1L) "values" else "value",
        paste(paste0("\"", words, "\"", collapse = ", "), if (length(words) > 1L) "are" else "is"))
}

#' `omicsMissingNumberRefusal` of a state (the head by default), from its stored design and settings; no table of
#' values is read. NULL too when there is no state to read (the step's own checks say so).
#' @noRd
workflowMissingNumberRefusal <- function(manager, reference = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    name <- if (is.character(reference)) reference else manager$current_state
    state <- tryCatch(withWorkflowStateScope(manager, function() {
        if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
        reference <- reference %||% getWorkflowStateReference(manager)
        if (is.null(reference)) return(NULL)
        spec <- readWorkflowStateMetadata(manager, reference)$data
        list(design_matrix = materializeWorkflowTable(manager$.context, spec$components$design_matrix), slots = spec$slots)
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The design in use could not be read:", conditionMessage(error))))
        NULL
    })
    if (is.null(state)) NULL else omicsMissingNumberRefusal(state, adopted = omicNormAdopted(manager, name))
}

#' A press of Normalisation or of the differential analysis refused for want of a replicate number: said, and TRUE.
#' @noRd
refuseMissingReplicateNumber <- function(manager, reference = NULL, id = "missing_replicate_number") {
    text <- workflowMissingNumberRefusal(manager, reference)
    if (is.null(text)) return(FALSE)
    logger::log_warn(logger::skip_formatter(paste("A step was refused:", text)))
    if (!is.null(shiny::getDefaultReactiveDomain())) {
        shiny::showNotification(protQcSay(text), id = id, type = "error", duration = NULL)
    }
    TRUE
}

#' KIT-222. A saved or imported design's refusal text, or NULL: KIT-128's rule (K128-2: a replicate number shared
#' inside a group by a run that was not marked by the technical-replicate action) and rule D1 (a key holding runs of
#' two marking actions).
#' @param designMatrixFinal The design with `tech_rep_group`.
#' @param unmarkedWithoutColumn Treat every run as unmarked when the design has no `tech_reps` column (the builder's
#'   save, as KIT-128); FALSE for imports, where a design without the column declares technical replicates by a shared
#'   number.
#' @noRd
omicsDesignSaveRefusal <- function(designMatrixFinal, unmarkedWithoutColumn = TRUE) {
    # VAL-1253: the runs of one biological sample are analysed as one, so they need one sample type.
    if (omicsDesignDeclaresRoles(designMatrixFinal) && "tech_rep_group" %in% names(designMatrixFinal)) {
        ordinary <- omicsDesignSampleRoles(designMatrixFinal) == "sample"
        key <- designMatrixFinal$tech_rep_group
        mixed <- key %in% intersect(key[ordinary], key[!ordinary])
        if (any(mixed)) return(sprintf(paste("Runs %s are technical replicates of one sample but have different sample",
            "types. Give them the same type."), paste(designMatrixFinal$Run[mixed], collapse = ", ")))
    }
    unnumbered <- omicsDesignMissingNumberRuns(designMatrixFinal)
    if (length(unnumbered)) {
        return(sprintf(paste("Runs %s have no replicate number, so runs of the same group would be analysed as one",
            "sample. Give each its replicate number on the Design page or in the design file."),
            paste(unnumbered, collapse = ", ")) |> paste0(omicsNoNumberWordNote(designMatrixFinal, unnumbered)))
    }
    hasMarks <- "tech_reps" %in% names(designMatrixFinal)
    if (!hasMarks && !unmarkedWithoutColumn) return(NULL)
    marked <- if (hasMarks) !is.na(designMatrixFinal$tech_reps) else rep(FALSE, nrow(designMatrixFinal))
    shared <- designMatrixFinal$tech_rep_group %in% designMatrixFinal$tech_rep_group[duplicated(designMatrixFinal$tech_rep_group)]
    unmarked <- designMatrixFinal$tech_rep_group %in% designMatrixFinal$tech_rep_group[shared & !marked]
    if (any(unmarked)) {
        return(paste0("Runs ", paste(designMatrixFinal$Run[unmarked], collapse = ", "), " share a replicate number within ",
            "their group but were not marked as technical replicates, so they would be analysed as one biological sample. ",
            "Give each biological replicate its own number (the starting replicate number), or mark the runs of one ",
            "biological sample with 'Assign Technical Replicates'."))
    }
    collisions <- findOmicsDesignReplicateKeyCollisions(as.data.frame(designMatrixFinal))
    if (nrow(collisions) > 0L) {
        return(paste0(paste(sprintf("Runs %s share the biological sample '%s'", collisions$runs, collisions$key),
            collapse = "; "), " but were marked as technical replicates in separate steps, so they would be analysed ",
            "as one biological sample. Mark the runs of each biological sample together, each sample with its own ",
            "number. If these runs are one sample, mark all of them in one action."))
    }
    NULL
}

#' C5. The builder's save payload: the saved design, the assays subset to its runs in its order, the
#' contrasts table and the configuration with the formula. NULL when no run is assigned. KIT-128 (audit K128-2): a
#' replicate number shared inside a group is a technical replicate set (`tech_rep_group`), so it is refused unless
#' every run sharing it was marked by the technical-replicate action (`tech_reps`); KIT-222 also refuses a key holding
#' runs of two marking actions (`omicsDesignSaveRefusal`); the refusal is its message.
#' @return A list (`design_matrix`, `data_cln`, `contrasts_tbl`, `config_list`), NULL, or the refusal's text.
#' @noRd
buildOmicsDesignSavePayload <- function(designMatrix, removedSamples = character(0), dataCln, colMap, contrastData,
                                        configList, formulaString, idKey, unmarkedWithoutColumn = TRUE, suggestRoles = TRUE) {
    # KIT-237 R2: no design yet (no data imported) is the same refusal as no assigned run, not an error.
    if (is.null(designMatrix)) return(NULL)
    # VAL-1253: blank and empty samples leave the design here; pooled and QC samples stay, marked.
    settled <- settleOmicsSampleRoles(designMatrix, removedSamples, declare = suggestRoles)
    designMatrixFinal <- buildOmicsDesignSaveDesignMatrix(settled$design, removedSamples)
    if (nrow(designMatrixFinal) == 0) return(NULL)
    refusal <- omicsDesignSaveRefusal(designMatrixFinal, unmarkedWithoutColumn = unmarkedWithoutColumn)
    if (!is.null(refusal)) return(refusal)
    configList[["deAnalysisParameters"]][["formula_string"]] <- formulaString
    configList <- recordOmicsRemovedSamples(configList, settled$removed, kept = designMatrixFinal$Run)
    contrasts <- omicsOfferedContrasts(buildOmicsDesignSaveContrastsTable(contrastData, formulaString, settled$design),
        settled$design, settled$left_out)
    ambiguous <- omicsDesignAmbiguousRefusal(designMatrixFinal, formulaString, contrasts)
    if (!is.null(ambiguous)) return(ambiguous)
    list(design_matrix = designMatrixFinal,
        data_cln = buildOmicsDesignSaveDataList(dataCln, designMatrixFinal$Run, colMap, idKey),
        contrasts_tbl = contrasts,
        config_list = configList)
}

# ------------------------------------------------------------------------------------------------
# The lipid wrappers (KIT-103 W4).
# ------------------------------------------------------------------------------------------------

#' D6. Lipid's validators under their names, as one-line wrappers over the shared family with the
#' lipid rules, for their callers outside the design tab (the lipid DA analysis and QC; KIT-104 and
#' KIT-106 retarget them). Signatures as mod_lipid_design_validation.R at 616e1147.
#' @noRd
validateLipidDesignAlignment <- function(designMatrix, assayList, columnMapping = NULL, sampleIdCol = "Run",
                                         groupCol = "group", requireGroups = TRUE, requireReplicates = TRUE) {
    validateOmicsDesignAlignment(designMatrix, assayList, omicsDesignRules("lipidomics"), columnMapping = columnMapping,
        sampleIdCol = sampleIdCol, groupCol = groupCol, requireGroups = requireGroups,
        requireReplicates = requireReplicates)
}

#' D6. See `validateLipidDesignAlignment`.
#' @noRd
validateLipidDesignContrasts <- function(designMatrix, contrastsTbl, formulaString = "~ 0 + group", allowEmpty = FALSE) {
    validateOmicsDesignContrasts(designMatrix, contrastsTbl, omicsDesignRules("lipidomics"),
        formulaString = formulaString, allowEmpty = allowEmpty)
}

#' D6. See `validateLipidDesignAlignment`.
#' @noRd
validateLipidDesignDaPreflight <- function(designMatrix, assayList, contrastsTbl = NULL, formulaString = "~ 0 + group",
                                           columnMapping = NULL, sampleIdCol = "Run", groupCol = "group",
                                           requireContrasts = TRUE) {
    validateOmicsDesignDaPreflight(designMatrix, assayList, omicsDesignRules("lipidomics"), contrastsTbl = contrastsTbl,
        formulaString = formulaString, columnMapping = columnMapping, sampleIdCol = sampleIdCol, groupCol = groupCol,
        requireContrasts = requireContrasts)
}

#' KIT-106 D4 (back-reference #32): the lipid DA's preflight on its object, moved unchanged from
#' mod_lipid_da_analysis_helpers.R:84-115 at 2269a45f. The lipid declaration's `da_preflight` and
#' `runLipidsDA` call it; the DA tab in process names it in its configuration (`da$preflight`).
#' @noRd
validateLipidDaAnalysisPreflight <- function(
    currentS4,
    contrastsTbl,
    formulaString = "~ 0 + group",
    validateAlignmentFn = validateLipidDesignAlignment,
    validateContrastsFn = validateLipidDesignContrasts
) {
    alignment <- validateAlignmentFn(
        designMatrix = currentS4@design_matrix,
        assayList = currentS4@lipid_data,
        # G2-05: a numeric identifier column is not a sample column.
        columnMapping = list(lipid_id_col = currentS4@lipid_id_column, annotation_col = currentS4@annotation_id_column),
        sampleIdCol = currentS4@sample_id,
        groupCol = currentS4@group_id,
        requireReplicates = FALSE
    )
    contrastValidation <- validateContrastsFn(
        designMatrix = currentS4@design_matrix,
        contrastsTbl = contrastsTbl,
        formulaString = formulaString,
        allowEmpty = FALSE
    )
    # pooled and QC samples are left out of the run (`omicsModelObject()`), so they need no value
    values <- omicsDaDesignValuesRefusal(omicsOrdinaryRows(currentS4@design_matrix), formulaString, currentS4@lipid_data,
        currentS4@sample_id)
    errors <- c(alignment$errors, contrastValidation$errors, values)
    warnings <- c(alignment$warnings, contrastValidation$warnings)

    list(
        valid = length(errors) == 0L,
        errors = unique(errors),
        warnings = unique(warnings),
        alignment = alignment,
        contrast_validation = contrastValidation,
        model_terms = contrastValidation$model_terms
    )
}

# ------------------------------------------------------------------------------------------------
# The metab wrappers (KIT-103 W5).
# ------------------------------------------------------------------------------------------------

#' D6. Metab's validators under their names, as one-line wrappers over the shared family with the
#' metab rules, for their callers outside the design tab (the metab DA observer; KIT-106 retargets
#' it). Signatures as mod_metab_design_validation.R at de2d891c.
#' @noRd
validateMetabDesignAlignment <- function(designMatrix, assayList, columnMapping = NULL, sampleIdCol = "Run",
                                         groupCol = "group", requireGroups = TRUE, requireReplicates = TRUE) {
    validateOmicsDesignAlignment(designMatrix, assayList, omicsDesignRules("metabolomics"),
        columnMapping = columnMapping, sampleIdCol = sampleIdCol, groupCol = groupCol, requireGroups = requireGroups,
        requireReplicates = requireReplicates)
}

#' D6. See `validateMetabDesignAlignment`.
#' @noRd
validateMetabDesignContrasts <- function(designMatrix, contrastsTbl, formulaString = "~ 0 + group", allowEmpty = FALSE) {
    validateOmicsDesignContrasts(designMatrix, contrastsTbl, omicsDesignRules("metabolomics"),
        formulaString = formulaString, allowEmpty = allowEmpty)
}

#' D6. See `validateMetabDesignAlignment`.
#' @noRd
validateMetabDesignDaPreflight <- function(designMatrix, assayList, contrastsTbl = NULL, formulaString = "~ 0 + group",
                                           columnMapping = NULL, sampleIdCol = "Run", groupCol = "group",
                                           requireContrasts = TRUE) {
    validateOmicsDesignDaPreflight(designMatrix, assayList, omicsDesignRules("metabolomics"),
        contrastsTbl = contrastsTbl, formulaString = formulaString, columnMapping = columnMapping,
        sampleIdCol = sampleIdCol, groupCol = groupCol, requireContrasts = requireContrasts)
}

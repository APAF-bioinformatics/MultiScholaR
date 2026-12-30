# KIT-106 D4: the proteomics DA validators, moved unchanged with their names from R/mod_prot_da_validation.R
# (back-references #29 to #31): the core's DA (utils_workflow_dia_da.R) and session load (utils_workflow_dia_sessions.R)
# call them, as the load-session plugin does (mod_prot_da_handlers_load_session.R).

protDaScalarString <- function(value) {
  is.character(value) && length(value) == 1L && !is.na(value) && nzchar(trimws(value))
}

normaliseProtDaContrastsTable <- function(contrasts_tbl) {
  if (!is.data.frame(contrasts_tbl) || nrow(contrasts_tbl) == 0L) {
    stop("Differential abundance contrasts table must be a non-empty data frame.", call. = FALSE)
  }

  raw_contrasts <- if ("contrasts" %in% names(contrasts_tbl)) {
    contrasts_tbl$contrasts
  } else {
    contrasts_tbl[[1L]]
  }
  raw_contrasts <- as.character(raw_contrasts)

  if (any(is.na(raw_contrasts) | !nzchar(trimws(raw_contrasts)))) {
    stop("Differential abundance contrasts table contains an empty contrast.", call. = FALSE)
  }
  if (anyDuplicated(raw_contrasts) > 0L) {
    stop("Differential abundance contrasts table contains duplicate contrast definitions.", call. = FALSE)
  }

  full_format <- NULL
  if ("full_format" %in% names(contrasts_tbl)) {
    full_format <- as.character(contrasts_tbl$full_format)
  }
  if (is.null(full_format) || any(is.na(full_format) | !nzchar(trimws(full_format)))) {
    full_format <- vapply(raw_contrasts, function(contrast_string) {
      clean_string <- gsub("^group", "", contrast_string)
      clean_string <- gsub("-group", "-", clean_string)
      friendly_name <- gsub("-", "_vs_", clean_string)
      paste0(friendly_name, "=", contrast_string)
    }, character(1), USE.NAMES = FALSE)
  }

  friendly_names <- NULL
  if ("friendly_names" %in% names(contrasts_tbl)) {
    friendly_names <- as.character(contrasts_tbl$friendly_names)
  }
  if (is.null(friendly_names) || any(is.na(friendly_names) | !nzchar(trimws(friendly_names)))) {
    friendly_names <- sub("=.*$", "", full_format)
  }

  if (anyDuplicated(full_format) > 0L || anyDuplicated(friendly_names) > 0L) {
    stop("Differential abundance contrasts table contains duplicate contrast labels.", call. = FALSE)
  }

  contrasts_tbl$contrasts <- raw_contrasts
  contrasts_tbl$full_format <- full_format
  contrasts_tbl$friendly_names <- friendly_names
  contrasts_tbl
}

protDaAnalysisContrastStrings <- function(contrasts_tbl) {
  normaliseProtDaContrastsTable(contrasts_tbl)$full_format
}

protDaContrastExpression <- function(contrast_string) {
  sub("^[^=]+=", "", as.character(contrast_string))
}

protDaContrastTerms <- function(contrast_string) {
  expression <- protDaContrastExpression(contrast_string)
  expression <- gsub("`", "", expression, fixed = TRUE)
  expression <- gsub("[()+*/^\\-]", " ", expression)
  terms <- unlist(strsplit(expression, "\\s+"), use.names = FALSE)
  terms <- terms[nzchar(terms)]
  terms[!grepl("^[0-9.]+$", terms)]
}

validateProtDaFilteredSession <- function(session_data, source_dir = NULL, manager = NULL) {
  if (!is.null(source_dir) && !dir.exists(source_dir)) {
    stop("Could not find the source directory to load session data.", call. = FALSE)
  }
  if (!is.list(session_data)) {
    stop("Filtered session data must be an R list.", call. = FALSE)
  }

  object <- session_data$current_s4_object
  # A saved reference on the owner, or the S4 object a legacy RDS session carries into the KIT-042 ingest.
  if (isSavedWorkflowReference(object)) {
    metadata <- readDIAStateMetadata(manager, object)$data
    if (identical(metadata$class, "PeptideQuantitativeData")) {
      stop("This file is a peptide checkpoint, but a saved session is expected here. Open it with ",
        "'Open peptide checkpoint', or choose a saved session file.", call. = FALSE)
    }
    if (!identical(metadata$class, "ProteinQuantitativeData")) {
      stop("This file holds no protein table. Choose another saved session file.", call. = FALSE)
    }
  } else if (is.null(object) || !isS4(object) || !methods::is(object, "ProteinQuantitativeData")) {
    stop("Filtered session data does not contain a ProteinQuantitativeData object.", call. = FALSE)
  }
  if (!is.data.frame(session_data$design_matrix) || nrow(session_data$design_matrix) == 0L) {
    stop("Filtered session data does not contain a valid design matrix.", call. = FALSE)
  }
  # A design without comparisons saves none (NULL or no rows): every pair is compared. A table that is there is checked.
  if (!is.null(session_data$contrasts_tbl) && !is.data.frame(session_data$contrasts_tbl)) {
    stop("Filtered session data does not contain a valid contrasts table.", call. = FALSE)
  }
  if (NROW(session_data$contrasts_tbl) > 0L) normaliseProtDaContrastsTable(session_data$contrasts_tbl)
  # A table that does not describe the object's samples is not this analysis's design.
  if (!isSavedWorkflowReference(object) && methods::.hasSlot(object, "design_matrix") && nrow(object@design_matrix)) {
    id <- object@sample_id
    described <- all(c(id, object@group_id) %in% names(session_data$design_matrix)) &&
      all(as.character(object@design_matrix[[id]]) %in% as.character(session_data$design_matrix[[id]]))
    if (!described) stop("Filtered session data does not contain a valid design matrix.", call. = FALSE)
  }

  final_protein_count <- suppressWarnings(as.integer(session_data$final_protein_count))
  final_sample_count <- suppressWarnings(as.integer(session_data$final_sample_count))
  if (length(final_protein_count) != 1L || is.na(final_protein_count) || final_protein_count < 1L) {
    stop("Filtered session data has an invalid protein count.", call. = FALSE)
  }
  if (length(final_sample_count) != 1L || is.na(final_sample_count) || final_sample_count < 1L) {
    stop("Filtered session data has an invalid sample count.", call. = FALSE)
  }

  invisible(TRUE)
}

#' Refuse a DA formula variable the design cannot carry as a model term (GUI audit A112-04, F112-04)
#'
#' The validation's model frame keeps missing values (`na.pass`), so a variable whose design column is missing in
#' every sample passed it and failed later in the kernel, after the DA arguments were committed. A text or factor
#' column with fewer than two levels was refused already, with `model.matrix`'s own message. A variable the design
#' does not have is left to the model frame's message.
#' @param formula_obj The DA formula.
#' @param design_matrix The design table.
#' @return `TRUE`, invisibly; an error of class `prot_da_design_term_invalid` that names the column otherwise.
#' @noRd
assertProtDaDesignTerms <- function(formula_obj, design_matrix) {
  for (variable in intersect(all.vars(formula_obj), names(design_matrix))) {
    values <- design_matrix[[variable]]
    if (all(is.na(values))) {
      rlang::abort(
        sprintf(
          "Differential abundance formula variable '%s' has no values in the design: it is missing for every sample. Remove it from the formula or fill in the design column.",
          variable
        ),
        class = "prot_da_design_term_invalid",
        call = NULL
      )
    }
    levels_found <- if (is.factor(values)) {
      nlevels(values)
    } else if (is.character(values)) {
      length(unique(values[!is.na(values)]))
    } else {
      2L
    }
    if (levels_found < 2L) {
      # "Remove it from the formula" is no way on for the groups themselves: the comparisons are between them.
      if (identical(variable, "group")) {
        rlang::abort(
          sprintf(
            paste("Only one group has samples ('%s'), and a comparison needs two. Keep samples of another group in the",
              "earlier steps, or give samples to another group on the Design tab."),
            unique(as.character(values[!is.na(values)]))
          ),
          class = "prot_da_design_term_invalid",
          call = NULL
        )
      }
      rlang::abort(
        sprintf(
          "Differential abundance formula variable '%s' has a single level in the design; a model term needs at least two. Remove it from the formula.",
          variable
        ),
        class = "prot_da_design_term_invalid",
        call = NULL
      )
    }
  }
  invisible(TRUE)
}

validateProtDaModelAndContrasts <- function(theObject, formula_string, contrasts_tbl) {
  if (is.null(theObject) || !isS4(theObject) || !methods::is(theObject, "ProteinQuantitativeData")) {
    stop("Differential abundance analysis requires a ProteinQuantitativeData object.", call. = FALSE)
  }
  if (!protDaScalarString(formula_string)) {
    stop("Differential abundance formula must be a non-empty string.", call. = FALSE)
  }

  design_matrix <- theObject@design_matrix
  if (!is.data.frame(design_matrix) || nrow(design_matrix) == 0L) {
    stop("Differential abundance analysis requires a non-empty design matrix.", call. = FALSE)
  }
  if (!theObject@sample_id %in% names(design_matrix)) {
    stop(sprintf("Differential abundance design matrix is missing sample column '%s'.", theObject@sample_id), call. = FALSE)
  }

  sample_columns <- setdiff(names(theObject@protein_quant_table), theObject@protein_id_column)
  missing_samples <- setdiff(as.character(design_matrix[[theObject@sample_id]]), sample_columns)
  if (length(missing_samples) > 0L) {
    stop(
      sprintf("Differential abundance design matrix contains samples absent from protein data: %s", paste(missing_samples, collapse = ", ")),
      call. = FALSE
    )
  }

  formula_obj <- tryCatch(
    stats::as.formula(formula_string),
    error = function(e) stop(sprintf("Invalid differential abundance formula: %s", e$message), call. = FALSE)
  )
  assertProtDaDesignTerms(formula_obj, design_matrix)
  assertOmicsDaDesignValues(design_matrix, formula_obj, sample_columns, theObject@sample_id)
  design_model <- tryCatch(
    {
      model_frame <- stats::model.frame(formula_obj, asOmicsDesignLabels(design_matrix), na.action = stats::na.pass)
      stats::model.matrix(formula_obj, model_frame)
    },
    error = function(e) stop(sprintf("Invalid differential abundance formula: %s", e$message), call. = FALSE)
  )
  if (nrow(design_model) == 0L || ncol(design_model) == 0L) {
    stop("Differential abundance formula produced an empty design matrix.", call. = FALSE)
  }

  contrasts_tbl <- normaliseProtDaContrastsTable(contrasts_tbl)
  contrast_strings <- contrasts_tbl$full_format
  contrast_expressions <- protDaContrastExpression(contrast_strings)
  if (any(!nzchar(trimws(contrast_expressions)))) {
    stop("Differential abundance contrasts table contains an empty contrast expression.", call. = FALSE)
  }
  if (any(grepl("(^\\s*[+*/^\\-])|([+*/^\\-]\\s*$)", contrast_expressions))) {
    stop("Differential abundance contrasts table contains a malformed contrast expression.", call. = FALSE)
  }

  design_terms <- colnames(design_model)
  for (idx in seq_along(contrast_strings)) {
    terms <- protDaContrastTerms(contrast_strings[[idx]])
    if (length(terms) == 0L) {
      stop("Differential abundance contrasts table contains an empty contrast expression.", call. = FALSE)
    }
    missing_terms <- setdiff(terms, design_terms)
    if (length(missing_terms) > 0L) {
      stop(
        sprintf(
          "Differential abundance contrast '%s' references terms absent from the model matrix: %s",
          contrasts_tbl$contrasts[[idx]],
          paste(missing_terms, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }

  list(
    contrasts_tbl = contrasts_tbl,
    contrast_strings = contrast_strings,
    design_model = design_model
  )
}

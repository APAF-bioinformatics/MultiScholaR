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

# The sample type of a design (owner's decision S-6, VAL-1253): the design column `sample_role` says which samples are
# pooled, QC, blank or empty. Pooled and QC samples stay in the data and the plots, and are left out of every filter
# decision and of every differential model; blank and empty samples are removed when the design is saved. A design
# without the column (saved by an earlier version) keeps the earlier rules on group names, so it computes as before.
# This file is the one place that reads the column.

#' The design column holding the sample type, and its values.
#' @noRd
OMICS_SAMPLE_ROLE_COLUMN <- "sample_role"
#' @noRd
OMICS_SAMPLE_ROLES <- c("sample", "pooled", "qc", "blank", "empty")

# The three questions S-6 leaves open. Each switch keeps today's behaviour (TRUE: pooled and QC samples take part).
#' Whether pooled and QC samples count in the percentile that sets a low-intensity (or low-count) threshold.
#' @noRd
omicsPooledInThreshold <- function() getOption("multischolar.pooled_in_threshold", TRUE)
#' Whether pooled and QC samples take part in fitting the limpa detection probability curve used to impute and quantify.
#' @noRd
omicsPooledInDpcFit <- function() getOption("multischolar.pooled_in_dpc_fit", TRUE)

#' The sample type a name suggests, by whole word only: the words are separated by anything that is not a letter or a
#' digit, and a word may end in a number. "QC1", "QC_01" and "Pool-2" are suggested; "QCD1" and "Poolside" are not.
#' @param run Sample names. @param group Their group names (NA where none).
#' @return One value of `OMICS_SAMPLE_ROLES` per sample.
#' @noRd
suggestOmicsSampleRole <- function(run, group = rep(NA_character_, length(run))) {
    words <- strsplit(tolower(paste(run, ifelse(is.na(group), "", as.character(group)))), "[^a-z0-9]+")
    patterns <- c(blank = "^blank[0-9]*$", empty = "^empty[0-9]*$", qc = "^qc[0-9]*$", pooled = "^pool(ed)?[0-9]*$")
    vapply(words, function(found) {
        for (role in names(patterns)) if (any(grepl(patterns[[role]], found))) return(role)
        "sample"
    }, character(1))
}

#' The values a design file or the builder holds, as the values of `OMICS_SAMPLE_ROLES` (NA where none is given). A value
#' that is none of them is refused.
#' @noRd
omicsSampleRoleValues <- function(values) {
    text <- tolower(trimws(as.character(values)))
    text[!nzchar(text)] <- NA_character_
    text[text %in% "pool"] <- "pooled"
    unknown <- unique(text[!is.na(text) & !text %in% OMICS_SAMPLE_ROLES])
    if (length(unknown)) {
        omicsDesignRefuse(sprintf("The design's sample_role column holds %s. Use sample, pooled, qc, blank or empty.",
            paste0("\"", unknown, "\"", collapse = ", ")))
    }
    text
}

#' Whether a design says what type its samples are (it has the `sample_role` column).
#' @noRd
omicsDesignDeclaresRoles <- function(design) OMICS_SAMPLE_ROLE_COLUMN %in% names(design)

#' The sample type per row of a design; "sample" for a row without one, and for a design without the column.
#' @noRd
omicsDesignSampleRoles <- function(design) {
    if (!omicsDesignDeclaresRoles(design)) return(rep("sample", nrow(design)))
    roles <- omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]])
    ifelse(is.na(roles), "sample", roles)
}

#' The samples a design leaves out of filter decisions and differential models (every type but "sample").
#' @noRd
omicsExcludedRuns <- function(design, sample_id = "Run") {
    as.character(design[[sample_id]])[omicsDesignSampleRoles(design) != "sample"]
}

#' The group of each sample column as an intensity filter counts it: NA (in no group) for a pooled or QC sample. The
#' attribute `roles_declared` tells the filter not to guess from group names, the design having said it.
#' @noRd
omicsFilterGroupLabels <- function(design, group_id, sample_columns, sample_id = "Run") {
    labels <- as.character(design[[group_id]])[match(sample_columns, as.character(design[[sample_id]]))]
    if (!omicsDesignDeclaresRoles(design)) return(labels)
    labels[sample_columns %in% omicsExcludedRuns(design, sample_id)] <- NA_character_
    structure(labels, roles_declared = TRUE)
}

#' The matrix the limpa detection probability curve is fitted on (all columns unless `omicsPooledInDpcFit()` is FALSE).
#' @noRd
omicsDpcFitMatrix <- function(values, design, sample_id = "Run") {
    if (omicsPooledInDpcFit()) return(values)
    values[, !colnames(values) %in% omicsExcludedRuns(design, sample_id), drop = FALSE]
}

#' An object as a differential model takes it: the pooled and QC samples' columns and design rows taken out. The object
#' itself when its design names none.
#' @param object A protein, lipid, metabolite or transcript data object.
#' @noRd
omicsModelObject <- function(object) {
    design <- object@design_matrix
    excluded <- omicsExcludedRuns(design, object@sample_id)
    if (!length(excluded)) return(object)
    kept <- design[!as.character(design[[object@sample_id]]) %in% excluded, , drop = FALSE]
    object@design_matrix <- droplevels(kept)
    drop_columns <- function(table) table[, !colnames(table) %in% excluded, drop = FALSE]
    if (methods::.hasSlot(object, "protein_quant_table")) {
        object@protein_quant_table <- drop_columns(object@protein_quant_table)
    }
    for (slot in c("lipid_data", "metabolite_data", "count_data")) {
        if (methods::.hasSlot(object, slot)) methods::slot(object, slot) <- lapply(methods::slot(object, slot), drop_columns)
    }
    if (!is.null(object@args$ruv_uncorrected_assays)) {
        object@args$ruv_uncorrected_assays <- lapply(object@args$ruv_uncorrected_assays, drop_columns)
    }
    if (!is.null(object@args$ruv_uncorrected_quant)) {
        object@args$ruv_uncorrected_quant <- drop_columns(object@args$ruv_uncorrected_quant)
    }
    object
}

#' The groups all of whose samples are pooled, QC, blank or empty: no comparison is offered for them.
#' @noRd
omicsExcludedGroups <- function(design, roles = omicsDesignSampleRoles(design)) {
    group <- as.character(design$group)
    named <- !is.na(group) & nzchar(group)
    setdiff(unique(group[named & roles != "sample"]), unique(group[named & roles == "sample"]))
}

#' Which contrasts name one of `groups`. The contrasts are written over group names, with or without the `group` prefix
#' and a `name=` in front.
#' @noRd
omicsContrastsNaming <- function(contrasts, groups) {
    if (!length(groups)) return(rep(FALSE, length(contrasts)))
    vapply(as.character(contrasts), function(contrast) {
        terms <- trimws(strsplit(sub("^[^=]*=", "", contrast), "[-+*/(),]+")[[1L]])
        any(c(terms, sub("^group", "", terms)) %in% groups)
    }, logical(1), USE.NAMES = FALSE)
}

#' The design with its sample types settled, as a saved or imported design takes them.
#' @param design The builder's or file's design. @param removed Samples the user removed.
#' @param suggest TRUE (the builder's save, where the page has shown them): a sample without a type takes the one its
#'   name suggests. FALSE (an import): only the types the file gives.
#' @return `design` without the blank and empty samples, carrying `sample_role` only where it says something (so a design
#'   with no such name is saved as before); `removed` (the blank and empty samples, named by run); `pooled` (runs).
#' @noRd
settleOmicsSampleRoles <- function(design, removed = character(), suggest = TRUE) {
    none <- list(design = design, removed = stats::setNames(character(), character()), pooled = character())
    if (is.null(design) || !nrow(design) || (!suggest && !omicsDesignDeclaresRoles(design))) return(none)
    runs <- as.character(design$Run)
    roles <- if (omicsDesignDeclaresRoles(design)) omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]]) else
        rep(NA_character_, length(runs))
    group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, length(runs))
    roles[is.na(roles)] <- if (suggest) suggestOmicsSampleRole(runs[is.na(roles)], group[is.na(roles)]) else "sample"
    # The column is written where a type differs from "sample", or where the earlier rules would have read a name as
    # pooled, QC or blank ("Poolside"): the column then records that it is an ordinary sample.
    needed <- any(roles != "sample") || any(grepl("pool|qc|blank", group, ignore.case = TRUE))
    design[[OMICS_SAMPLE_ROLE_COLUMN]] <- if (needed) roles
    gone <- roles %in% c("blank", "empty") & !runs %in% removed
    list(design = design[!roles %in% c("blank", "empty"), , drop = FALSE],
        removed = stats::setNames(roles[gone], runs[gone]),
        pooled = runs[roles %in% c("pooled", "qc") & !runs %in% removed])
}

#' The sentences saying how many and which samples are pooled, QC, blank or empty, and what happens to them; empty when
#' there are none. `saved` FALSE: before the design is saved.
#' @param roles Character vector of types other than "sample", named by sample.
#' @noRd
omicsSampleRoleText <- function(roles, saved = FALSE) {
    listed <- function(which) {
        found <- names(roles)[roles %in% which]
        if (length(found)) sprintf("%d (%s)", length(found), paste(found, collapse = ", "))
    }
    out <- listed(c("pooled", "qc"))
    gone <- listed(c("blank", "empty"))
    c(if (length(out)) sprintf(paste("Pooled or QC samples: %s. They stay in the data and the plots. They are not used to",
            "decide which features a filter keeps, and they are not in the differential analysis."), out),
        if (length(gone)) sprintf(if (saved) "Blank or empty samples removed from the analysis: %s." else
            "Blank or empty samples: %s. They will be removed when you press Save Design.", gone))
}

#' One line for a filter's result text: the pooled and QC samples the filter did not count, or "".
#' @noRd
omicsPooledNoteLine <- function(design, sample_id = "Run") {
    if (is.null(design)) return("")
    excluded <- omicsExcludedRuns(design, sample_id)
    if (!length(excluded)) return("")
    sprintf("Pooled or QC samples not counted by this filter: %d (%s)\n", length(excluded), paste(excluded, collapse = ", "))
}

#' The contrasts that can be tested: those naming a group of pooled or QC samples only are left out. NULL when none is left.
#' @noRd
omicsOfferedContrasts <- function(contrastsTbl, design) {
    if (is.null(contrastsTbl) || !nrow(contrastsTbl)) return(contrastsTbl)
    naming <- omicsContrastsNaming(contrastsTbl$contrasts, omicsExcludedGroups(design))
    if (!any(naming)) return(contrastsTbl) # untouched: subsetting would change the table's serialised row names
    if (!all(naming)) contrastsTbl[!naming, , drop = FALSE]
}

#' The configuration with the blank and empty samples a design removed, by type (the record of them); unchanged when none.
#' @noRd
recordOmicsRemovedSamples <- function(configList, removed) {
    for (role in intersect(c("blank", "empty"), removed)) {
        configList[["sampleRoles"]][[paste0("removed_", role)]] <- paste(names(removed)[removed == role], collapse = ", ")
    }
    configList
}

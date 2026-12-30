# The sample type of a design (owner's decision S-6, VAL-1253): the design column `sample_role` says which samples are
# pooled, QC, blank or empty. Pooled and QC samples stay in the data and the plots, and are left out of every filter
# decision and of every differential model; blank and empty samples are removed when the design is saved. Names only
# suggest a type: nothing is removed or left out until the user has confirmed it. A design without the column keeps the
# earlier rules on group names, so it computes as before. This file is the one place that reads the column.

#' The design column holding the sample type, and its values.
#' @noRd
OMICS_SAMPLE_ROLE_COLUMN <- "sample_role"
#' @noRd
OMICS_SAMPLE_ROLES <- c("sample", "pooled", "qc", "blank", "empty")

#' Words in a name that say the sample is part of the experiment (a vector control, beads, a knock-down), so that no
#' type is suggested for it whatever else its name holds.
#' @noRd
OMICS_EXPERIMENT_WORDS <- paste0("^(vector|control|ctrl|beads?|guide|s?g?rna|sgrna|shrna|sirna|crispr|ko|kd|knockout|",
    "knockdown|mock)[0-9]*$")

#' The sample type a name suggests, by whole word: the words are separated by anything that is not a letter or a digit,
#' and a word may end in a number. A group name also suggests a type where it only holds "pool", "QC" or "blank" (what
#' the lipid and metabolite filters read before the design had sample types). A suggestion does nothing by itself.
#' @param run Sample names. @param group Their group names (NA where none).
#' @return One value of `OMICS_SAMPLE_ROLES` per sample, or "solvent" (ask, suggest no type).
#' @noRd
suggestOmicsSampleRole <- function(run, group = rep(NA_character_, length(run))) {
    spelled <- function(x) gsub("quality[^[:alnum:]]*control", "qc", tolower(x))
    words <- function(x) strsplit(spelled(x), "[^[:alnum:]]+")
    group <- ifelse(is.na(group), "", as.character(group))
    patterns <- c(blank = "^((solvent|process|method|extraction)?blanks?|blk)[0-9]*$", empty = "^empty[0-9]*$",
        qc = "^((lt|st|s)?qcs?([0-9]+[a-z]?)?|qualitycontrol[0-9]*|(pool(ed)?qc|qcpool(ed)?)[0-9]*)$",
        pooled = "^(pool(ed)?[a-z]?|pool(ed)?samples?|samplepool(ed)?)[0-9]*$")
    mapply(function(found, named) {
        # A group that itself holds pool, QC or blank is asked about whatever else it says; a sample name is not.
        if (any(grepl(OMICS_EXPERIMENT_WORDS, found)) && !grepl("blank|qc|pool", spelled(named))) return("sample")
        for (role in names(patterns)) if (any(grepl(patterns[[role]], found))) return(role)
        if (grepl("blank", named, ignore.case = TRUE)) return("blank")
        if (grepl("qc", spelled(named))) return("qc")
        if (grepl("pool", named, ignore.case = TRUE)) return("pooled")
        # A bare "solvent" can be a blank or a vehicle control: the user is asked and no type is suggested.
        if (any(grepl("^solvent[0-9]*$", found))) return("solvent")
        "sample"
    }, words(paste(run, group)), group, USE.NAMES = FALSE)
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

#' What pooled and QC samples are in and out of, after "They are" (the page, the record and the report).
#' @noRd
OMICS_LEFT_OUT_SENTENCE <- paste("shown in the plots and used in normalisation and imputation, and left out of the filter",
    "decisions and low-intensity cutoffs, of the estimate of unwanted variation (RUV), of the differential analysis and of",
    "the input for combining omics.")

# VAL-1257 (owner): pooled and QC samples stay in the plots, normalisation and imputation (limpa's missing-value model
# included), and are left out of the filter decisions, the low-intensity cutoffs, the estimate of the unwanted-variation
# (RUV) factors, the differential models and the input for combining omics. Without marked samples nothing differs.

#' The same sentence for one omic: transcriptomics has no imputation.
#' @noRd
omicsLeftOutSentence <- function(omic = NULL) {
    if (!identical(omic, "transcriptomics")) return(OMICS_LEFT_OUT_SENTENCE)
    sub(" and imputation", "", OMICS_LEFT_OUT_SENTENCE, fixed = TRUE)
}

#' The sample columns the RUV factors are estimated from, and an input for combining omics takes: the ordinary samples.
#' @noRd
omicsOrdinarySamples <- function(samples, design, sample_id = "Run") {
    samples[!as.character(samples) %in% omicsExcludedRuns(design, sample_id)]
}

#' The design rows of the ordinary samples (every row of a design without marks).
#' @noRd
omicsOrdinaryRows <- function(design) design[omicsDesignSampleRoles(design) == "sample", , drop = FALSE]

#' The rows of a factor matrix (named by sample) that belong to the ordinary samples; NULL stays NULL.
#' @noRd
omicsOrdinaryFactors <- function(W, design, sample_id = "Run") {
    if (is.null(W)) return(NULL)
    W[rownames(W) %in% omicsOrdinarySamples(rownames(W), design, sample_id), , drop = FALSE]
}

#' Replicate-set labels for RUV-III with each pooled or QC sample in a set of its own: a set of one has no difference
#' between replicates, so it adds nothing to the estimate, while the sample still gets factor values from its control
#' features and is corrected like the others.
#' @noRd
omicsRuvReplicateLabels <- function(labels, design) {
    alone <- which(omicsDesignSampleRoles(design) != "sample")
    if (!length(alone)) return(labels)
    labels <- as.character(labels)
    labels[alone] <- sprintf("%s [left out %d]", labels[alone], alone)
    labels
}

#' An object as a differential model takes it: the pooled and QC samples' columns and design rows taken out. The object
#' itself when its design names none. A declared group level (`args$group_levels`, transcriptomics) all of whose samples
#' are taken out goes with them; with fewer than two left, the groups taken out are noted in `args$left_out_groups`.
#' @param object A protein, lipid, metabolite or transcript data object.
#' @noRd
omicsModelObject <- function(object) {
    design <- object@design_matrix
    excluded <- omicsExcludedRuns(design, object@sample_id)
    if (!length(excluded)) return(object)
    kept <- design[!as.character(design[[object@sample_id]]) %in% excluded, , drop = FALSE]
    object@design_matrix <- droplevels(kept)
    if (length(object@args$group_levels)) {
        removed <- setdiff(as.character(design[[object@group_id]]), as.character(kept[[object@group_id]]))
        object@args$group_levels <- object@args$group_levels[!object@args$group_levels %in% removed]
        if (length(removed) && length(object@args$group_levels) < 2L) object@args$left_out_groups <- removed
    }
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

#' The number of experimental groups as the summaries show it: the plain count, or, where some groups hold no ordinary
#' sample, how many of them are not compared.
#' @param design A design table. @param group_id Its group column.
#' @noRd
omicsGroupCountText <- function(design, group_id) {
    group <- design[[group_id]]
    total <- length(unique(group))
    out <- length(omicsExcludedGroups(data.frame(group = as.character(group)), omicsDesignSampleRoles(design)))
    if (!out) return(total)
    sprintf("%d, of which %d pooled or QC (not compared)", total, out)
}

#' Which contrasts name one of `groups`. The contrasts are written over group names, with or without the `group` prefix
#' and a `name=` in front. A group name may itself hold a hyphen or a space, so the longest of `all` the design's group
#' names is read first and taken out of the text before the shorter ones are looked for.
#' @noRd
omicsContrastsNaming <- function(contrasts, groups, all = groups) {
    if (!length(groups)) return(rep(FALSE, length(contrasts)))
    all <- unique(as.character(c(groups, all)))
    all <- all[!is.na(all) & nzchar(all)]
    all <- all[order(-nchar(all))]
    vapply(as.character(contrasts), function(contrast) {
        text <- sub("^[^=]*=", "", contrast)
        for (name in all) {
            pattern <- paste0("(?<![[:alnum:]_.])(group)?\\Q", name, "\\E(?![[:alnum:]_.])")
            if (grepl(pattern, text, perl = TRUE)) {
                if (name %in% groups) return(TRUE)
                text <- gsub(pattern, "|", text, perl = TRUE)
            }
        }
        FALSE
    }, logical(1), USE.NAMES = FALSE)
}

#' The design with its sample types settled, as a saved or imported design takes them. Only the types the design holds
#' are applied; a name alone changes nothing.
#' @param design The builder's or file's design. @param removed Samples the user removed.
#' @param declare TRUE (the builder's save): a design whose group names the earlier rules would have read as pooled, QC
#'   or blank records that its samples are ordinary ones.
#' @return `design` without the blank and empty samples; `removed` (those, named by run); `pooled` (runs); `left_out`
#'   (the groups without an ordinary sample, found before anything is removed).
#' @noRd
settleOmicsSampleRoles <- function(design, removed = character(), declare = TRUE) {
    none <- list(design = design, removed = stats::setNames(character(), character()), pooled = character(),
        left_out = character())
    if (is.null(design) || !nrow(design)) return(none)
    group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, nrow(design))
    if (!omicsDesignDeclaresRoles(design)) {
        if (declare && any(grepl("pool|qc|blank", group, ignore.case = TRUE))) {
            design[[OMICS_SAMPLE_ROLE_COLUMN]] <- rep("sample", nrow(design))
        }
        none$design <- design
        return(none)
    }
    runs <- as.character(design$Run)
    roles <- omicsDesignSampleRoles(design)
    # A file's empty cells stay empty (they are asked about at Save); the builder's Save fills them.
    design[[OMICS_SAMPLE_ROLE_COLUMN]] <- if (declare) roles else omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]])
    left_out <- if ("group" %in% names(design)) {
        omicsExcludedGroups(design[!runs %in% removed, , drop = FALSE], roles[!runs %in% removed])
    } else character()
    gone <- roles %in% c("blank", "empty") & !runs %in% removed
    list(design = design[!roles %in% c("blank", "empty"), , drop = FALSE],
        removed = stats::setNames(roles[gone], runs[gone]),
        pooled = runs[roles %in% c("pooled", "qc") & !runs %in% removed], left_out = left_out)
}

#' The types the names suggest for the samples a design says nothing about, other than "sample", named by sample.
#' @noRd
omicsSuggestedSampleRoles <- function(design, removed = character()) {
    none <- stats::setNames(character(), character())
    if (is.null(design) || !nrow(design)) return(none)
    runs <- as.character(design$Run)
    open <- !runs %in% removed
    if (omicsDesignDeclaresRoles(design)) open <- open & is.na(omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]]))
    group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, length(runs))
    roles <- stats::setNames(suggestOmicsSampleRole(runs[open], group[open]), runs[open])
    roles[roles != "sample"]
}

#' The sentences saying how many and which samples are pooled, QC, blank or empty, and what happens to them; empty when
#' there are none. `saved` FALSE: before the design is saved.
#' @param roles Character vector of types other than "sample", named by sample.
#' @noRd
omicsSampleRoleText <- function(roles, saved = FALSE, omic = NULL) {
    listed <- function(which) {
        found <- names(roles)[roles %in% which]
        if (length(found)) sprintf("%d (%s)", length(found), paste(found, collapse = ", "))
    }
    out <- listed(c("pooled", "qc"))
    gone <- listed(c("blank", "empty"))
    c(if (length(out)) sprintf("Pooled or QC samples: %s. They are %s", out, omicsLeftOutSentence(omic)),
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

#' The contrasts that can be tested: those naming a group without an ordinary sample are left out. NULL when none is left.
#' @param left_out Groups already known to have none (found before blank samples were removed from the design).
#' @noRd
omicsOfferedContrasts <- function(contrastsTbl, design, left_out = character()) {
    if (is.null(contrastsTbl) || !nrow(contrastsTbl)) return(contrastsTbl)
    naming <- omicsContrastsNaming(contrastsTbl$contrasts, union(left_out, omicsExcludedGroups(design)),
        c(as.character(design$group), left_out))
    if (!any(naming)) return(contrastsTbl) # untouched: subsetting would change the table's serialised row names
    if (!all(naming)) contrastsTbl[!naming, , drop = FALSE]
}

#' The configuration with the record of the blank and empty samples a design removed, by type: those removed now are
#' added, and a sample that is in the design again (`kept`) is taken off. Unchanged when there is nothing to record.
#' @noRd
recordOmicsRemovedSamples <- function(configList, removed, kept = character()) {
    for (role in c("blank", "empty")) {
        key <- paste0("removed_", role)
        earlier <- unlist(configList[["sampleRoles"]][[key]], use.names = FALSE)
        earlier <- if (length(earlier)) trimws(strsplit(paste(earlier, collapse = ","), ",")[[1L]]) else character()
        now <- names(removed)[removed == role]
        if (!length(earlier) && !length(now)) next
        listed <- setdiff(union(earlier, now), kept)
        configList[["sampleRoles"]][[key]] <- if (length(listed)) paste(listed, collapse = ", ")
    }
    if (!length(configList[["sampleRoles"]])) configList[["sampleRoles"]] <- NULL
    configList
}

#' The samples an integration input leaves out because of their sample type, for its manifest, so that Sample Matching
#' can tell them from missing runs.
#' @param runs The samples the omic's matrix holds. @param biological The design column naming the biological sample.
#' @return A list of `list(run, biological_sample, sample_type)`, or NULL when none is left out.
#' @noRd
omicsLeftOutSamples <- function(runs, design, sample_id, biological) {
    left <- setdiff(runs, omicsOrdinarySamples(runs, design, sample_id))
    if (!length(left)) return(NULL)
    rows <- match(left, as.character(design[[sample_id]]))
    named <- if (biological %in% names(design)) as.character(design[[biological]])[rows] else left
    named <- ifelse(is.na(named) | !nzchar(named), left, named)
    types <- omicsDesignSampleRoles(design)[rows]
    lapply(seq_along(left), function(i) list(run = left[[i]], biological_sample = named[[i]], sample_type = types[[i]]))
}

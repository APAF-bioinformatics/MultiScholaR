# VAL-1258 (owner): a comparison the fitted model cannot estimate is not tested; it is named, with the reason, and the
# other comparisons of the run are tested. The judgement is the comparison's own (is it a combination of the model
# matrix's rows?), not the rank of the design. It is made on the design: a comparison the design can estimate but one
# feature, with missing values, cannot is left as before.

#' The comparisons of `contrasts` the model matrix `x` can estimate, and the others with the reason.
#' @param x The model matrix of the fit (samples in rows). @param contrasts Comparison strings (`name=expression` or
#'   the expression). @param design The design table, its rows the samples. @param formula The model formula.
#' @param names The names the comparisons are shown under, or NULL.
#' @return `list(contrasts, not_estimable)`: the comparisons kept, and one `list(contrast, comparison, reason)` for each
#'   other. Nothing is judged where the matrix has full column rank or the comparisons cannot be read (the fit says why).
#' @noRd
daSplitEstimableContrasts <- function(x, contrasts, design, formula, names = NULL) {
    all_kept <- list(contrasts = contrasts, not_estimable = list())
    if (!is.matrix(x) || !length(x)) return(all_kept)
    rank <- qr(x)$rank
    if (rank == ncol(x)) return(all_kept)
    weights <- tryCatch(makeOmicsContrasts(contrasts, colnames(x)), error = function(e) NULL)
    if (is.null(weights) || anyNA(weights) || ncol(weights) != length(contrasts)) return(all_kept)
    estimable <- function(matrix, weight) qr(rbind(matrix, weight))$rank == qr(matrix)$rank
    refused <- which(!vapply(seq_along(contrasts), function(i) estimable(x, weights[, i]), logical(1L)))
    if (!length(refused)) return(all_kept)
    if (is.null(names)) names <- ifelse(grepl("=", contrasts, fixed = TRUE), trimws(sub("=.*$", "", contrasts)),
        trimws(gsub("\\bgroup", "", contrasts)))
    if (identical(getOption("MultiScholaR.estimability_rule"), "tested")) {
        sayWorkflowReplayOnce(cli::format_inline(paste("The differential analysis was replayed with the rule it was",
            "recorded under: the comparison{?s} {.val {names[refused]}} {?was/were} tested although the model cannot",
            "separate {?it/them} from another term of the formula. A new run refuses {?it/them}.")))
        return(all_kept)
    }
    list(contrasts = contrasts[-refused], not_estimable = lapply(refused, function(i) {
        list(contrast = contrasts[[i]], comparison = names[[i]],
            reason = daNotEstimableReason(x, weights[, i], design, formula, estimable))
    }))
}

#' Why one comparison cannot be estimated: the first term of the formula without which it can be.
#' @noRd
daNotEstimableReason <- function(x, weight, design, formula, estimable) {
    used <- base::names(which(weight != 0))
    grouped <- used[startsWith(used, "group") & !grepl(":", used, fixed = TRUE)]
    levels_of <- sub("^group", "", grouped)
    subject <- if (length(levels_of) >= 2L) paste(paste(utils::head(levels_of, -1L), collapse = ", "), "and",
        utils::tail(levels_of, 1L)) else "the groups of this comparison"
    unknown <- sprintf("the samples do not determine the difference between %s under this model formula", subject)
    model_formula <- tryCatch(stats::as.formula(formula), error = function(e) NULL)
    if (is.null(model_formula)) return(unknown)
    design <- asOmicsDesignLabels(as.data.frame(design))
    # a factor keeps the level of a group whose samples were all removed: that is the reason, and no term of the formula is
    gone <- if ("group" %in% base::names(design)) setdiff(levels_of, as.character(design$group)) else character()
    if (length(gone)) return(sprintf("group %s has no samples left, so this comparison cannot be made",
        paste(gone, collapse = " and group ")))
    full <- tryCatch(stats::model.matrix(model_formula, stats::model.frame(model_formula, design)), error = function(e) NULL)
    if (is.null(full)) return(unknown)
    term_of <- c("(Intercept)", attr(stats::terms(model_formula), "term.labels"))[attr(full, "assign") + 1L]
    term_of <- term_of[match(colnames(x), colnames(full))]
    # too many unwanted-variation factors are their own cause, never the batch's
    factors <- grepl(DA_RESIDUAL_DF_FACTOR_PATTERN, colnames(x))
    if (any(factors) && !any(weight[factors] != 0) && estimable(x[, !factors, drop = FALSE], weight[!factors])) {
        return(sprintf(paste("the model has %d unwanted-variation factor%s, too many for these samples to still show the",
            "difference between %s; run the RUV step with fewer factors"), sum(factors),
            if (sum(factors) == 1L) "" else "s", subject))
    }
    for (term in setdiff(unique(term_of[!is.na(term_of)]), c("(Intercept)", "group"))) {
        removed <- !is.na(term_of) & term_of == term
        if (any(weight[removed] != 0) || !estimable(x[, !removed, drop = FALSE], weight[!removed])) next
        label <- if (identical(term, "batch")) "the batch" else sprintf("'%s'", term)
        values <- design[[term]]
        if (length(levels_of) >= 2L && !is.null(values) && !is.numeric(values) && "group" %in% base::names(design)) {
            side <- function(sign) unique(values[design$group %in% levels_of[sign * weight[grouped] > 0]])
            if (!length(intersect(side(1), side(-1)))) {
                return(sprintf("%s were never measured in the same %s, so their difference cannot be separated from %s",
                    subject, if (identical(term, "batch")) "batch" else paste("level of", label), label))
            }
        }
        return(sprintf("the difference between %s cannot be separated from %s", subject, label))
    }
    unknown
}

#' The refusals of one assay: a comparison the whole design can estimate and this assay's fit cannot names the assay.
#' @param refused,whole The refusals on the assay's fitted model and on the whole design. @param assay The assay's name.
#' @return `refused`, as `list(comparison, reason)`.
#' @noRd
daAssayNotEstimable <- function(refused, whole, assay) {
    everywhere <- vapply(whole, function(item) as.character(item$comparison), character(1L))
    lapply(refused, function(item) {
        comparison <- as.character(item$comparison)
        if (!comparison %in% everywhere) comparison <- sprintf("%s (assay %s)", comparison, assay)
        list(comparison = comparison, reason = item$reason)
    })
}

#' One sentence for each comparison a model could not estimate.
#' @param refused A list of `list(comparison, reason)`. @return A character vector. DRAFT wording.
#' @noRd
daNotEstimableLines <- function(refused) {
    unique(vapply(refused, function(item) {
        sprintf("The comparison %s was not tested: %s.", as.character(item$comparison), as.character(item$reason))
    }, character(1L)))
}

#' Stop when no comparison is left.
#' @noRd
daAbortWhenNoneEstimable <- function(split) {
    if (length(split$contrasts) || !length(split$not_estimable)) return(invisible(split))
    rlang::abort(paste(daNotEstimableLines(split$not_estimable), collapse = " "), class = "da_no_estimable_comparison",
        not_estimable = split$not_estimable)
}

#' Why each comparison could mean two things, or NA. It can only when the whole of it reads both ways: every name in it is
#' a group of the design as written, and every name is also a column of the model. Group `g`'s own column is `group<g>`, so
#' a column called like a group is another thing (the prefixed name of another group, or a column such as `age`). Where one
#' reading fails for any name, the other one is the reading.
#' @param columns The model matrix's column names. @param contrasts Comparison strings (`name=expression` or the
#'   expression). @param groups The design's group of each sample.
#' @return One reason per comparison. DRAFT wording.
#' @noRd
daAmbiguousContrastReasons <- function(columns, contrasts, groups) {
    groups <- unique(as.character(groups[!is.na(groups)]))
    vapply(as.character(contrasts), function(contrast) {
        expression <- sub("^[^=]*=", "", contrast)
        words <- regmatches(expression, gregexpr("[A-Za-z0-9._]+", expression))[[1L]]
        words <- words[!grepl("^[0-9.]+$", words) | words %in% groups]
        both <- if (all(words %in% groups) && all(words %in% columns)) words
        if (!length(both)) return(NA_character_)
        name <- both[[1L]]
        twice <- name %in% paste0("group", groups)
        other <- if (twice) sprintf("the model's name for group %s", sub("^group", "", name)) else "a column of the model"
        whose <- if (twice) "one of those two groups" else sprintf("group %s", name)
        # DRAFT wording. The Design page can give samples another group name; it cannot rename a group or a column.
        sprintf(paste("'%s' is both a group name and %s, so it could mean two different things. On the Design page, give",
            "the samples of %s another group name (Factors: Add group label; then Assign Metadata: Assign), add the",
            "comparison again, press Save, then run again"), name, other, whose)
    }, "", USE.NAMES = FALSE)
}

#' `daSplitEstimableContrasts` from the design table and the formula, before anything is fitted: the model matrix the
#' routes build (a declared batch is a term of it). Where it cannot be built, nothing is judged (the fit says why).
#' @inheritParams daSplitEstimableContrasts
#' @param batch_column The declared batch column, or NULL.
#' @param samples,sample_column The samples that are fitted (an assay that lacks some) and the design's column that names
#'   them; NULL judges every design row.
#' @noRd
daSplitEstimableDesign <- function(design, formula, contrasts, batch_column = NULL, names = NULL, samples = NULL,
                                   sample_column = NULL) {
    all_kept <- list(contrasts = contrasts, not_estimable = list())
    built <- tryCatch({
        design <- asOmicsDesignLabels(as.data.frame(design))
        if (!is.null(batch_column)) {
            design <- ruvBatchFactorDesign(design, batch_column)
            if (!batch_column %in% all.vars(stats::as.formula(formula))) formula <- paste(formula, "+", batch_column)
        }
        if (!is.null(samples) && !is.null(sample_column) && sample_column %in% base::names(design)) {
            rownames(design) <- as.character(design[[sample_column]])
        } else samples <- NULL
        model_formula <- stats::as.formula(formula)
        x <- stats::model.matrix(model_formula, stats::model.frame(model_formula, design))
        # the model is built on every sample, as the fit builds it, and judged on the samples that are fitted
        if (!is.null(samples) && any(rownames(x) %in% samples)) x <- x[rownames(x) %in% samples, , drop = FALSE]
        list(x = x, design = design, formula = formula)
    }, error = function(e) NULL)
    if (is.null(built)) return(all_kept)
    # A comparison that could mean two things is not tested; a replay of an older record keeps what it did.
    reasons <- if (identical(getOption("MultiScholaR.estimability_rule"), "tested")) rep(NA_character_, length(contrasts))
        else daAmbiguousContrastReasons(colnames(built$x), contrasts, built$design[["group"]])
    two <- which(!is.na(reasons))
    if (!length(two)) return(daSplitEstimableContrasts(built$x, contrasts, built$design, built$formula, names))
    shown <- names %||% as.character(contrasts)
    split <- if (length(two) < length(contrasts)) daSplitEstimableContrasts(built$x, contrasts[-two], built$design,
        built$formula, names[-two]) else list(contrasts = contrasts[0L], not_estimable = list())
    split$not_estimable <- c(lapply(two, function(i) list(contrast = contrasts[[i]], comparison = shown[[i]],
        reason = reasons[[i]])), split$not_estimable)
    split
}

#' Sentences joined with "; ", without a full stop before the semicolon.
#' @noRd
joinDaReasons <- function(reasons) gsub(".;", ";", paste(reasons, collapse = "; "), fixed = TRUE)

#' Comparisons with the safe names of the groups that start with a digit (`daSafeGroupNames`), in the expression (with or
#' without the `group` prefix) and in the comparison's name before `=`, which the fit reads as R too. Whole names only,
#' each replaced once: `1` is not part of `10`, of `WT1` or of `1h`. In the comparison's name `_` separates words.
#' @param contrasts Comparison strings (`name=expression` or the expression). @param group_mapping The original names,
#'   named by their safe names.
#' @return The strings.
#' @noRd
daSafeGroupContrasts <- function(contrasts, group_mapping) {
    contrasts <- as.character(contrasts)
    renamed <- group_mapping[names(group_mapping) != group_mapping]
    if (!length(renamed)) return(contrasts)
    escaped <- gsub("([][{}()+*^$.|?\\\\-])", "\\\\\\1", renamed[order(-nchar(renamed))])
    either <- paste(escaped, collapse = "|")
    in_name <- paste0("(?<![A-Za-z0-9.])(group)?(", either, ")(?![A-Za-z0-9.])")
    in_expression <- paste0("(?<![A-Za-z0-9._])(group|(?<![*/]))(", either, ")(?![A-Za-z0-9._])")
    heads <- ifelse(grepl("=", contrasts, fixed = TRUE), sub("=.*$", "=", contrasts), "")
    # the prefix the fit's names carry (`daSafeGroupNames`), the same for every renamed group
    to <- paste0("\\1", substr(names(renamed)[[1L]], 1L, nchar(names(renamed)[[1L]]) - nchar(renamed[[1L]])), "\\2")
    # A comparison's name that still starts with a digit (`0_5_vs_grp_1`, the form of `0.5` in a name) is not readable
    # as R either. The names are turned back by `daRestoreFitNames`, so the fit's one only has to be readable.
    fit_heads <- sub("^(?=[0-9_])", "grp_", gsub(in_name, to, heads, perl = TRUE), perl = TRUE)
    paste0(fit_heads, gsub(in_expression, to, substring(contrasts, nchar(heads) + 1L), perl = TRUE))
}

#' The user's names back on a fit made with `daSafeGroupContrasts`: each comparison is looked up in the one-to-one table of
#' the strings before and after renaming (a whole string, or the name before `=`), never by removing text from it, so a
#' group that is itself called `grp_1`, or `KOgrp_1`, keeps its name.
#' @param results The fit, `list(results = <named tables>, qvalue_warnings, ...)`.
#' @param safe,original The comparison strings the fit used and the ones it was given, in the same order.
#' @return `results` with the names of its tables and their `comparison` columns as given.
#' @noRd
daRestoreFitNames <- function(results, safe, original) {
    names(results$results) <- daRestoreNames(names(results$results), safe, original)
    if (!is.null(names(results$qvalue_warnings))) {
        names(results$qvalue_warnings) <- daRestoreNames(names(results$qvalue_warnings), safe, original)
    }
    results$results <- lapply(results$results, \(table) {
        if (is.data.frame(table) && "comparison" %in% names(table)) {
            table$comparison <- daRestoreNames(table$comparison, safe, original)
        }
        table
    })
    results
}

#' One-to-one look-up of fit names (`daRestoreFitNames`). @noRd
daRestoreNames <- function(x, safe, original) {
    if (is.null(x)) return(x)
    pairs <- list(c(as.character(safe), daFullContrastFormat(safe)), c(as.character(original), daFullContrastFormat(original)))
    from <- c(pairs[[1L]], sub("=.*$", "", pairs[[1L]]))
    to <- c(pairs[[2L]], sub("=.*$", "", pairs[[2L]]))
    found <- match(as.character(x), from)
    x <- as.character(x)
    x[!is.na(found)] <- to[found[!is.na(found)]]
    x
}

#' `name=expression` for a comparison given as its expression alone: the name is the expression without the `group`
#' prefix, with `_vs_` for `-`. One that has a name is kept. @noRd
daFullContrastFormat <- function(contrasts) {
    contrasts <- as.character(contrasts)
    name <- gsub("-", "_vs_", gsub("-group", "-", gsub("^group", "", contrasts)))
    ifelse(grepl("=", contrasts, fixed = TRUE), contrasts, paste0(name, "=", contrasts, recycle0 = TRUE))
}

#' The comparisons table of a fit with safe group names: its first column and, where it has one, `full_format`.
#' @noRd
daSafeContrastTable <- function(contrasts_tbl, group_mapping) {
    columns <- union(1L, match("full_format", names(contrasts_tbl), nomatch = 1L))
    for (column in columns) contrasts_tbl[[column]] <- daSafeGroupContrasts(contrasts_tbl[[column]], group_mapping)
    contrasts_tbl
}

#' The comparison strings of those columns. @noRd
daContrastStrings <- function(contrasts_tbl) {
    columns <- union(1L, match("full_format", names(contrasts_tbl), nomatch = 1L))
    unlist(lapply(columns, \(column) as.character(contrasts_tbl[[column]])))
}

#' The user's names back on the object the fit returns: the design's groups and the comparisons its parameters hold.
#' @noRd
daRestoreObjectNames <- function(object, group_mapping, safe, original) {
    object@design_matrix[[object@group_id]] <- daRestoreNames(object@design_matrix[[object@group_id]],
        names(group_mapping), as.character(group_mapping))
    for (section in names(object@args)) {
        table <- if (is.list(object@args[[section]])) object@args[[section]][["contrasts_tbl"]]
        if (!is.data.frame(table)) next
        for (column in names(table)) table[[column]] <- daRestoreNames(table[[column]], safe, original)
        object@args[[section]][["contrasts_tbl"]] <- table
    }
    object
}

#' The comparisons a fit left out (`daSplitEstimableContrasts`), with the user's names. @noRd
daRestoreNotEstimable <- function(not_estimable, safe, original, group_mapping) {
    renamed <- group_mapping[names(group_mapping) != group_mapping]
    lapply(not_estimable, \(item) {
        item$comparison <- daRestoreNames(item$comparison, safe, original)
        for (name in names(renamed)[order(-nchar(names(renamed)))]) {
            pattern <- paste0("(?<![A-Za-z0-9._])(group)?", name, "(?![A-Za-z0-9_])")
            item$reason <- gsub(pattern, paste0("\\1", gsub("\\", "\\\\", renamed[[name]], fixed = TRUE)), item$reason, perl = TRUE)
        }
        item
    })
}

#' The names the fit uses for the groups: one that starts with a digit gets `grp_` before it (the fit reads names as R),
#' or `ggrp_` and so on where that would be the name of another group. Others are kept.
#' @param groups The design's group of each sample. @return One name per element.
#' @noRd
daSafeGroupNames <- function(groups) {
    groups <- as.character(groups)
    digit <- grepl("^[0-9]", groups)
    prefix <- "grp_"
    while (any(paste0(prefix, groups[digit]) %in% groups)) prefix <- paste0("g", prefix)
    groups[digit] <- paste0(prefix, groups[digit])
    groups
}

#' Stop before the fit if renaming changed which samples share a group.
#' @noRd
daAssertSameGroups <- function(original, renamed) {
    if (!identical(match(original, unique(original)), match(renamed, unique(renamed)))) {
        # DRAFT wording for the owner.
        stop("The analysis was stopped: the names used for the fit would have merged two groups. Rename the groups on ",
            "the Design page so that no group is called grp_ followed by another group's name.", call. = FALSE)
    }
    invisible(TRUE)
}

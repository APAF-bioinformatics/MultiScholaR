# ----------------------------------------------------------------------------
# getCountsTable
# ----------------------------------------------------------------------------
#' Return the quantitative table owned by a supported omics object
#'
#' @param obj A lipidomics, metabolomics, or protein quantitative-data object.
#'
#' @return The object's assay list or protein quantitative table.
#' @keywords internal
#' @noRd
getCountsTable <- function(obj) {
  if (inherits(obj, "MetaboliteAssayData")) {
    return(.getCountsTableMetabolomics(obj))
  }

  .getCountsTableLipidomics(obj)
}

# ----------------------------------------------------------------------------
# The Benjamini-Hochberg fallback of the q-value column (KIT-268, owner's decisions VAL-312 and VAL-314)
# ----------------------------------------------------------------------------
#' The sentence that says what the fallback values are, for the analysis record (the six report templates carry the
#' same text: their `ReportFdrSentence` is a copy per template). Basis: in qvalue 2.44.0 q = pi0 x min(1, u), so the
#' Benjamini-Hochberg value is q / pi0 at every p-value; for these comparisons pi0 could not be estimated.
#' @noRd
daQvalueFallbackSentence <- function() {
  paste("For these comparisons the q-value column holds Benjamini-Hochberg adjusted p-values, which equal Storey's q-values",
    "with the proportion of unchanged features (pi0) set to 1; because pi0 could not be estimated for these comparisons,",
    "the values are larger than Storey's q-values would be by a factor of 1/pi0 of unknown size (1 or more), so they are",
    "more conservative than, and not on the same scale as, the q-values of the other comparisons.")
}

#' The (assay, key) pairs of a tab's `qvalue_warnings` (assay -> comparison -> TRUE); a flat list (comparison -> TRUE) has
#' no assay. NULL when nothing fell back.
#' @noRd
daQvalueFallbackKeys <- function(qvalue_warnings) {
  rows <- lapply(names(qvalue_warnings), function(assay) {
    item <- qvalue_warnings[[assay]]
    if (!is.list(item)) return(data.frame(assay = NA_character_, key = assay, stringsAsFactors = FALSE))
    if (!length(item)) return(NULL)
    data.frame(assay = rep(assay, length(item)), key = names(item), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' The friendly name of each fallback key: an exact match on the contrasts table's `contrasts`, else the text before the
#' first "=" (the package's contrast form is `<friendly>=<contrast>`), else the key itself.
#' @noRd
daQvalueFallbackNames <- function(keys, contrasts) {
  keys <- as.character(keys)
  known <- is.data.frame(contrasts) && all(c("contrasts", "friendly_names") %in% names(contrasts))
  vapply(keys, function(key) {
    hit <- if (known) match(key, contrasts$contrasts) else NA_integer_
    if (!is.na(hit)) return(as.character(contrasts$friendly_names[[hit]]))
    if (grepl("=", key, fixed = TRUE)) sub("=.*$", "", key) else key
  }, character(1), USE.NAMES = FALSE)
}

#' The notice's text: the comparisons, grouped by assay ("A_vs_B, C_vs_D in LCMS_Neg; ..."), after what happened to them.
#' @noRd
daQvalueFallbackText <- function(comparisons, assays) {
  comparisons <- as.character(comparisons)
  assays <- rep_len(ifelse(is.na(assays), "", as.character(assays)), length(comparisons))
  groups <- split(comparisons, factor(assays, levels = unique(assays)))
  # By position: a list cannot be indexed by the name "" (the assay-less proteomics notice).
  parts <- vapply(seq_along(groups), function(i) {
    named <- paste(unique(groups[[i]]), collapse = ", ")
    if (nzchar(names(groups)[[i]])) paste0(named, " in ", names(groups)[[i]]) else named
  }, character(1))
  paste0("Storey's q-values could not be computed for these comparisons, so Benjamini-Hochberg adjusted p-values are ",
    "shown in the q-value column instead: ", paste(parts, collapse = "; "), ".")
}

#' Show the notice on the tab: persistent, like the other warnings of the DA tabs.
#' @noRd
notifyDaQvalueFallback <- function(comparisons, assays) {
  shiny::showNotification(daQvalueFallbackText(comparisons, assays), type = "warning", duration = NULL)
}

#' Feature identifiers as text. An identifier column that holds only numbers is read as numbers; identifiers are
#' labels, so they are written out in full (100000, never 1e+05) wherever they name rows or join tables. Text is
#' returned as it is.
#' @noRd
omicsIdsAsText <- function(ids) {
    if (!is.numeric(ids)) return(ids)
    text <- vapply(ids, format, character(1L), scientific = FALSE, trim = TRUE, digits = 15L)
    text[is.na(ids)] <- NA_character_
    text
}

#' The named identifier columns of one table as text (`omicsIdsAsText`). Identifiers are labels: an ID column read as
#' numbers is converted once, where the table enters the app and where the data object is made.
#' @noRd
omicsIdColumnsAsText <- function(table, columns) {
    # only a numeric column is written back, so a table that needs no conversion is not copied
    for (column in intersect(columns, names(table))) if (is.numeric(table[[column]])) table[[column]] <- omicsIdsAsText(table[[column]])
    table
}

#' The rows of one contrast's table that were tested (a fold change and, where the table holds one, a p-value).
#' @return `list(data, untested)`: the tested rows and the number left out.
#' @noRd
omicDaTestedRows <- function(contrast_data) {
    untested <- is.na(contrast_data$logFC)
    if ("raw_pvalue" %in% names(contrast_data)) untested <- untested | is.na(contrast_data$raw_pvalue)
    list(data = contrast_data[!untested, , drop = FALSE], untested = sum(untested))
}

#' The sentence under an interactive volcano that leaves untested features out.
#' @noRd
omicDaUntestedText <- function(n, noun) {
    if (n == 1L) return(sprintf("1 %s could not be tested and is not shown.", noun))
    sprintf("%d %ss could not be tested and are not shown.", n, noun)
}

# G1-26: where Storey's q-value could not be calculated the q-value column holds Benjamini-Hochberg values. The page and
# the saved files say so; which correction decides is not changed.

#' The sentence beside a results table, or NULL when nothing fell back.
#' @param comparisons,assays The fallback comparisons' names and their assays (NA: no assay).
#' @noRd
daQvalueRepeatText <- function(comparisons, assays) {
  if (!length(comparisons)) return(NULL)
  where <- ifelse(is.na(assays), comparisons, paste(comparisons, "in", assays))
  paste0("Storey's q-value could not be calculated for ", paste(unique(where), collapse = ", "),
    ", so the q-value column repeats the Benjamini-Hochberg values.")
}

#' The value of the `q_value_note` column of an affected row.
#' @noRd
DA_QVALUE_NOTE <- "Storey's q-value could not be calculated; this q-value repeats the Benjamini-Hochberg value."

#' A saved results table with `q_value_note` beside `fdr_qvalue` on the affected rows; unchanged when nothing fell back.
#' @param long The long results table (`comparison`, and `assay` and `friendly_name` where the omic has them).
#' @param qvalue_warnings The results' record (assay -> comparison -> TRUE, or comparison -> TRUE).
#' @noRd
daAddQvalueNote <- function(long, qvalue_warnings) {
  keys <- daQvalueFallbackKeys(qvalue_warnings)
  if (!NROW(keys) || !"fdr_qvalue" %in% names(long)) return(long)
  note <- rep("", nrow(long))
  for (i in seq_len(nrow(keys))) {
    names_of_key <- c(keys$key[[i]], daQvalueFallbackNames(keys$key[[i]], NULL))
    hit <- long$comparison %in% names_of_key
    if ("friendly_name" %in% names(long)) hit <- hit | long$friendly_name %in% names_of_key
    if (!is.na(keys$assay[[i]]) && "assay" %in% names(long)) hit <- hit & long$assay == keys$assay[[i]]
    note[which(hit & !is.na(long$fdr_qvalue))] <- DA_QVALUE_NOTE
  }
  daPlaceQvalueNote(long, note)
}

#' The note on each row of one comparison's table whose q-value fell back: empty on a row without a q-value.
#' @noRd
daQvalueNoteRows <- function(table, fell_back) {
  note <- rep(if (fell_back) DA_QVALUE_NOTE else "", nrow(table))
  if ("fdr_qvalue" %in% names(table)) note[is.na(table$fdr_qvalue)] <- ""
  note
}

#' A threshold as the summary text writes it: three decimals, a smaller one in full ("1e-30", not "0.000").
#' @noRd
daThresholdText <- function(q) {
  if (!length(q) || is.na(q)) return("(empty)")
  if (q > 0 && q < 0.0005) format(q) else sprintf("%.3f", q)
}

#' `long` with `q_value_note` directly after `fdr_qvalue`.
#' @noRd
daPlaceQvalueNote <- function(long, note) {
  long <- as.data.frame(long, check.names = FALSE)
  long$q_value_note <- note
  at <- match("fdr_qvalue", names(long))
  if (is.na(at)) return(long)
  others <- setdiff(seq_along(long), ncol(long))
  long[, c(others[others <= at], ncol(long), others[others > at]), drop = FALSE]
}

# G3-28: a plot's labels tell features apart. LipidSearch's annotation column holds the class ("TG"), not a name.

#' The annotation column of DA results: recorded by a managed run, else the object's. NULL when neither has one.
#' @noRd
omicsDaAnnotationColumn <- function(results) {
    column <- results$annotation_column %||% tryCatch(results$theObject@annotation_id_column, error = function(error) NULL)
    if (length(column) == 1L && !is.na(column) && nzchar(column)) column
}

#' Whether the results' annotation column holds classes rather than names.
#' @noRd
omicsAnnotationIsClass <- function(results) {
    isTRUE(tolower(omicsDaAnnotationColumn(results)) %in% c("lipidclass", "class"))
}

#' One label per row: the name, or the identifier when there is no name, when two different features share it, or
#' when the names are classes.
#' @noRd
omicsDaFeatureLabels <- function(id, name, names_are_classes = FALSE) {
    id <- as.character(id)
    name <- as.character(name)
    if (names_are_classes) return(id)
    pairs <- unique(data.frame(id = id, name = name, stringsAsFactors = FALSE))
    shared <- pairs$name[duplicated(pairs$name)]
    unnamed <- is.na(name) | name == "" | name %in% shared
    name[unnamed] <- id[unnamed]
    name
}

# G5-12: what a screen reader is told about the result figures (wording draft for the owner, T-7).

#' A volcano's text, with the counts of the points as they are coloured.
#' @param plot The drawn ggplot, or NULL.
#' @param cut The threshold the colours follow, in words.
#' @noRd
omicsVolcanoAlt <- function(plot, contrast, noun, cut) {
    contrast <- sub("=.*$", "", contrast %||% "")
    data <- if (inherits(plot, "ggplot")) plot$data
    column <- intersect(c("significant_label", "significant", "significance"), names(data))
    if (!length(column)) return(sprintf("Volcano plot, %s.", contrast))
    # A feature with no fold change could not be tested and has no point.
    fold <- intersect(c("logFC", "log2FC"), names(data))
    untested <- if (length(fold)) !is.finite(data[[fold[[1L]]]]) else logical(nrow(data))
    calls <- as.character(data[[column[[1L]]]])[!untested]
    up <- sum(startsWith(calls, "Up"), na.rm = TRUE)
    down <- sum(startsWith(calls, "Down"), na.rm = TRUE)
    count <- function(n) format(n, big.mark = ",", trim = TRUE)
    paste0(sprintf("Volcano plot, %s: %s %s up, %s down and %s not significant %s.", contrast, count(up),
        if (up == 1L) sub("s$", "", noun) else noun, count(down), count(length(calls) - up - down), cut),
        if (any(untested)) sprintf(" %s could not be tested and %s not shown.", count(sum(untested)),
            if (sum(untested) == 1L) "is" else "are"))
}

#' A heat map's text.
#' @noRd
omicsHeatmapAlt <- function(contrast, top_n, noun) {
    sprintf("Heatmap of up to %s %s, %s. The values are in the Results Table tab.", format(top_n %||% 50, trim = TRUE),
        noun, sub("=.*$", "", contrast %||% ""))
}

# A comparison's name in a figure's title.

#' A comparison as a figure names it: "A compared with B", the first group being the one a positive fold change means
#' higher in. That is a claim about direction, so it is made only where the contrast expression is held: in `name`
#' (`name=expression`, or the expression itself) or in `expression`. A name alone, a name in the reverse order of its
#' expression, a name the user gave that is not two groups, and an expression that is not two groups and does not give
#' this name, are all shown as they are. For drawing only: stored names, keys and file names keep their present form.
#' DRAFT wording for the owner.
#' @param name The comparison's name as listed, its expression, or `name=expression`.
#' @param expression The contrast expression (`daComparisonExpression`), when the name does not carry it.
#' @return A character scalar; `name` itself when it is missing or its direction cannot be told.
#' @noRd
daComparisonTitle <- function(name, expression = NULL) {
    if (length(name) != 1L || is.na(name)) return(name)
    name <- as.character(name)
    two <- "^group([^-+*/()=]+)-group([^-+*/()=]+)$"
    if (grepl("=", name, fixed = TRUE)) {
        after <- sub("^[^=]*=", "", name)
        name <- trimws(sub("=.*$", "", name))
        # `name=expression`; a hand-written `expression = label` holds its expression before the sign.
        if (is.null(expression)) expression <- if (!grepl("group.*-", after) && grepl(two, gsub("\\s+", "", name)))
            name else after
    }
    known <- length(expression) == 1L && !is.na(expression)
    expression <- gsub("\\s+", "", sub("^[^=]*=", "", if (known) as.character(expression) else name))
    groups <- regmatches(expression, regexec(two, expression))[[1L]][-1L]
    if (length(groups) == 2L) {
        listed <- gsub(".", "_", paste0(groups, collapse = "_vs_"), fixed = TRUE)
        if (!identical(gsub("\\s+", "", name), expression) && !identical(name, listed)) {
            named <- strsplit(name, "_vs_", fixed = TRUE)[[1L]]
            if (length(named) != 2L || !all(nzchar(named)) ||
                identical(named, gsub(".", "_", rev(groups), fixed = TRUE))) return(name)
            groups <- named
        }
    } else {
        if (!known || !identical(name, omicsDesignFriendlyContrastName(expression))) return(name)
        groups <- strsplit(name, "_vs_", fixed = TRUE)[[1L]]
        if (length(groups) != 2L || !all(nzchar(groups))) return(name)
    }
    paste(groups[[1L]], "compared with", groups[[2L]])
}

#' The contrast expression a table holds for a comparison: a contrasts table (`contrasts`, `friendly_names`,
#' `full_format`) or a results table (`comparison`, `friendly_name`, or `numerator` and `denominator`).
#' @param table The table, or anything else (NULL is returned).
#' @param name The comparison's name; a table with no column naming comparisons holds one comparison's rows.
#' @return The expression, or NULL when the table holds none or more than one for the name.
#' @noRd
daComparisonExpression <- function(table, name) {
    if (!is.data.frame(table) || !nrow(table) || length(name) != 1L || is.na(name)) return(NULL)
    key <- trimws(sub("=.*$", "", as.character(name)))
    column <- function(id) if (id %in% names(table)) as.character(table[[id]]) else rep(NA_character_, nrow(table))
    ids <- intersect(c("comparison", "friendly_name", "friendly_names", "contrasts", "full_format"), names(table))
    found <- rep(NA_character_, nrow(table))
    for (id in intersect(c("full_format", "contrasts", "comparison"), ids)) {
        value <- sub("^[^=]*=", "", column(id))
        take <- is.na(found) & grepl("group.*-.*group|^[(]*group.*-", value)
        found[take] <- value[take]
    }
    numerator <- column("numerator")
    denominator <- column("denominator")
    take <- is.na(found) & !is.na(numerator) & !is.na(denominator)
    found[take] <- paste0("group", sub("^group", "", numerator[take]), "-group", sub("^group", "", denominator[take]))
    rows <- if (!length(ids)) rep(TRUE, nrow(table)) else {
        Reduce(`|`, lapply(ids, function(id) trimws(sub("=.*$", "", column(id))) %in% c(key, name)),
            !is.na(found) & vapply(found, function(value) !is.na(value) && (identical(value, key) ||
                identical(omicsDesignFriendlyContrastName(value), key)), logical(1)))
    }
    value <- unique(gsub("\\s+", "", found[rows & !is.na(found)]))
    if (length(value) == 1L) value
}

#' `daComparisonTitle` over an axis's or a facet strip's values, each with the expression `table` holds for it.
#' @param table As `daComparisonExpression`.
#' @return A label function.
#' @noRd
daComparisonLabeller <- function(table) {
    function(values) unname(vapply(as.character(values), function(value)
        daComparisonTitle(value, daComparisonExpression(table, value)), character(1)))
}

# G5-12: what a screen reader is told about the RUV and normalisation figures. Numbers come from the figure's own data
# only; without them the text says what is drawn and no more. DRAFT wording for the owner (T-7).

#' The canonical-correlation plot's text.
#' @param plot The ggplot of `ruv::ruv_cancorplot` (data `featureset`, `K`, `cc`), a grob of it, or NULL.
#' @noRd
omicsRuvCancorAlt <- function(plot) {
    text <- paste("Canonical correlation plot: how strongly the groups are correlated with the first k unwanted factors,",
        "estimated from all features and from the control features only.")
    data <- if (inherits(plot, "ggplot")) plot$data
    if (!is.data.frame(data) || !all(c("featureset", "K", "cc") %in% names(data))) return(text)
    data <- data[is.finite(data$cc), , drop = FALSE]
    at <- function(k) {
        rows <- data[data$K == k, , drop = FALSE]
        value <- function(set) rows$cc[as.character(rows$featureset) == set]
        all <- value("All")
        control <- value("Control")
        if (length(all) != 1L || length(control) != 1L) return(NULL)
        sprintf("At k = %d the squared correlation is %.2f for all features and %.2f for the control features.",
            as.integer(k), all, control)
    }
    ks <- if (nrow(data)) unique(range(data$K))
    paste(c(text, unlist(lapply(ks, at))), collapse = " ")
}

#' The estimated number of factors' plot.
#' @param estimate The value of `estimateRuvFactorCount()`, the data `plotRuvFactorCount` draws.
#' @noRd
omicsRuvFactorCountAlt <- function(estimate) {
    if (!is.list(estimate) || is.null(estimate$k)) return("")
    share <- estimate$components$observed_share
    paste(c("Share of residual variance of each component, observed and in permuted data.",
        sprintf("Estimated number of factors: %d.", as.integer(estimate$k)),
        if (length(share) && is.finite(share[[1L]])) sprintf("The first component holds %.1f%% of the residual variance.",
            100 * share[[1L]])), collapse = " ")
}

#' A saved normalisation picture's text: "PCA after normalisation, proteins".
#' @param plot_type The picture's kind. @param stage The stage's file prefix. @param assay The assay's name.
#' @noRd
omicsNormPictureAlt <- function(plot_type, stage, assay) {
    kinds <- c(pca = "PCA", density = "PC1 and PC2 box plots", rle = "Relative log expression (RLE) plot",
        correlation = "Sample correlation plot")
    stages <- c(pre_norm = "before normalisation", raw = "before normalisation", post_norm = "after normalisation",
        tmm = "after TMM normalisation", ruv_corrected = "after RUV-III", ruvs = "after RUVs")
    word <- function(table, key) if (key %in% names(table)) table[[key]] else key
    sprintf("%s %s, %s", word(kinds, unname(plot_type)), word(stages, unname(stage)), assay)
}

#' The text of proteomics' final QC picture, for what `resolveProtNormFinalQcRenderState` draws.
#' @param state That function's value.
#' @noRd
omicsProtFinalQcAlt <- function(state) {
    if (identical(state$mode, "placeholder")) return("Apply correlation filter to generate final QC plot")
    data <- if (inherits(state$finalQcPlot, "ggplot")) state$finalQcPlot$data
    label <- function(axis) {
        value <- if (inherits(state$finalQcPlot, "ggplot")) state$finalQcPlot$labels[[axis]]
        if (is.character(value) && length(value) == 1L && startsWith(value, "PC")) value
    }
    axes <- c(label("x"), label("y"))
    pca <- if (state$mode %in% c("combined", "pca_only")) paste(c(
        if (is.data.frame(data) && nrow(data)) sprintf("PCA of %d samples in the final data.", nrow(data))
        else "PCA of the samples in the final data.",
        if (length(axes)) paste0(paste(axes, collapse = "; "), ".")), collapse = " ")
    steps <- if (state$mode %in% c("combined", "filtering_only")) "Charts of what remains after each filtering step."
    paste(c(pca, steps), collapse = " ")
}

# What the sample-correlation filter removes: said after Apply, and asked about before a whole group is lost.

#' The samples a filter removes, with their groups.
#' @param design The design before the filter.
#' @param sample_column,group_column Its sample and group columns.
#' @param removed The samples removed.
#' @param blanked Per assay, the groups the filter leaves without a value there.
#' @return `list(removed, left, lost, blanked)`: the removed samples' groups named by sample, the samples left in each
#'   group, the groups with none left, and `blanked`.
#' @noRd
omicsCorrelationRemoval <- function(design, sample_column, group_column, removed, blanked = list()) {
    samples <- as.character(design[[sample_column]])
    groups <- if (length(group_column) == 1L && group_column %in% names(design)) as.character(design[[group_column]]) else
        rep(NA_character_, length(samples))
    out <- samples %in% removed
    named <- unique(groups[!is.na(groups) & nzchar(groups)])
    left <- stats::setNames(vapply(named, function(group) sum(!out & groups %in% group), integer(1)), named)
    list(removed = stats::setNames(groups[out], samples[out]), left = left, lost = names(left)[left == 0L],
        blanked = blanked)
}

#' The lines of the filter's summary that name what it removed (DRAFT wording).
#' @noRd
omicsCorrelationRemovalText <- function(removal) {
    n <- length(removal$removed)
    group <- ifelse(is.na(removal$removed) | !nzchar(removal$removed), "no group", paste("group", removal$removed))
    paste(c(if (!n) "No sample was removed." else sprintf("Removed %d %s: %s.", n, if (n == 1L) "sample" else "samples",
        paste(sprintf("%s (%s)", names(removal$removed), group), collapse = ", ")),
        if (length(removal$left)) sprintf("Samples left in each group: %s.",
            paste(names(removal$left), removal$left, collapse = ", "))), collapse = "\n")
}

#' The one output that lists the removed samples (`correlation_removed_samples`); empty without a removal to show.
#' @noRd
omicsCorrelationRemovedOutput <- function(removal) {
    shiny::renderUI(if (!is.null(removal)) shiny::tags$div(style = "white-space: pre-wrap; overflow-wrap: anywhere;",
        omicsCorrelationRemovalText(removal)))
}

#' The question before a whole group is lost (DRAFT wording).
#' @noRd
omicsCorrelationGroupModal <- function(removal, threshold, ns) {
    lost <- vapply(removal$lost, function(group) sprintf("every sample of group %s (%s)", group,
        paste(names(removal$removed)[removal$removed %in% group], collapse = ", ")), character(1))
    blanked <- unlist(lapply(names(removal$blanked), function(assay) sprintf("every value of group %s in assay %s",
        removal$blanked[[assay]], assay)))
    groups <- unique(c(removal$lost, unlist(removal$blanked, use.names = FALSE)))
    shiny::modalDialog(title = "A whole group would be lost",
        shiny::p(sprintf("At a threshold of %s the correlation filter would remove %s.", format(threshold),
            paste(c(lost, blanked), collapse = " and "))),
        shiny::p(sprintf("Comparisons with group %s could then not be tested%s.", paste(groups, collapse = " or "),
            if (!length(removal$lost)) " in that assay" else "")),
        shiny::p("Nothing has changed yet. Cancel to choose a lower threshold, or apply the filter anyway."),
        footer = shiny::tagList(shiny::actionButton(ns("cancel_correlation_loss"), "Cancel"),
            shiny::actionButton(ns("confirm_correlation_loss"), "Apply anyway", class = "btn-warning")),
        easyClose = FALSE)
}

#' TRUE when a press may go on: nothing is lost whole, or the user has just answered this very question with "Apply
#' anyway" (used once). Otherwise the question is kept in `normData` and FALSE is returned.
#' @noRd
omicsCorrelationGroupAllowed <- function(normData, removal, threshold) {
    if (!length(removal$lost) && !length(removal$blanked)) return(TRUE)
    key <- list(threshold, removal$removed, removal$blanked)
    if (identical(shiny::isolate(normData$correlation_confirmed), key)) {
        normData$correlation_confirmed <- NULL
        return(TRUE)
    }
    normData$correlation_pending <- key
    FALSE
}

#' "Apply anyway": TRUE once per question, and only when no step is running (the question then stays open).
#' @noRd
omicsCorrelationGroupConfirmed <- function(normData) {
    pending <- shiny::isolate(normData$correlation_pending)
    if (is.null(pending) || workflowPressRefused(own = "pearson|correlation")) return(FALSE)
    normData$correlation_pending <- NULL
    normData$correlation_confirmed <- pending
    shiny::removeModal()
    TRUE
}

#' "Cancel": the question is dropped; nothing had changed.
#' @noRd
omicsCorrelationGroupCancelled <- function(normData) {
    normData$correlation_pending <- NULL
    shiny::removeModal()
    invisible(NULL)
}

#' The refusal of a comparison whose group has no sample left (DRAFT wording); NULL when every group of the comparisons
#' is there.
#' @param design The design of the table to test.
#' @param group_column Its group column.
#' @param contrasts The comparisons as written (`groupA-groupB`, with or without a name before `=`).
#' @noRd
omicsDaGoneGroupsText <- function(design, group_column, contrasts) {
    if (!length(group_column) == 1L || !group_column %in% names(design)) return(NULL)
    present <- as.character(asOmicsDesignLabels(design)[[group_column]])
    for (contrast in as.character(contrasts)) {
        terms <- omicsDesignContrastTerms(sub("^[^=]*=", "", contrast))
        gone <- setdiff(substring(terms[startsWith(terms, "group")], 6L), c(present, ""))
        if (length(gone)) return(sprintf(paste("No sample of group %s is left in the data, so the comparison %s cannot be",
            "tested. If the correlation filter removed them, apply it again with a lower threshold or skip it; otherwise",
            "remove the comparison on the Design tab. Then run the differential analysis again."),
            paste(gone, collapse = " and "), gsub("\\bgroup", "", sub("^[^=]*=", "", contrast))))
    }
    NULL
}

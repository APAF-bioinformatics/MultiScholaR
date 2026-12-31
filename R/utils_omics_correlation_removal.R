# What the sample-correlation filter removes: said after Apply, and asked about before a whole group is lost.

#' The samples a filter removes, with their groups.
#' @param design The design before the filter.
#' @param sample_column,group_column Its sample and group columns.
#' @param removed The samples removed.
#' @param blanked Per assay, the groups the filter leaves without a value there.
#' @return `list(removed, left, lost, blanked, single)`: the removed samples' groups named by sample, the samples left in
#'   each group, the groups with none left, `blanked`, and the sentence on groups newly left with one sample.
#' @noRd
omicsCorrelationRemoval <- function(design, sample_column, group_column, removed, blanked = list()) {
    samples <- as.character(design[[sample_column]])
    groups <- if (length(group_column) == 1L && group_column %in% names(design)) as.character(design[[group_column]]) else
        rep(NA_character_, length(samples))
    out <- samples %in% removed
    named <- unique(groups[!is.na(groups) & nzchar(groups)])
    left <- stats::setNames(vapply(named, function(group) sum(!out & groups %in% group), integer(1)), named)
    list(removed = stats::setNames(groups[out], samples[out]), left = left, lost = names(left)[left == 0L],
        blanked = blanked, single = daOneSampleRemovalNotice(design, design[!out, , drop = FALSE]))
}

#' Per assay, the groups that had a value in that assay before the filter and have none after it: by samples set
#' missing, or by samples removed when the others had no value there already. NULL when there is none.
#' @param theObject The object holding the design before the filter.
#' @param before,after The assay tables before and after it.
#' @noRd
omicsCorrelationBlankedGroups <- function(theObject, before, after) {
    design <- theObject@design_matrix
    column <- theObject@group_id
    if (!(is.character(column) && length(column) == 1L && column %in% names(design))) return(NULL)
    ids <- as.character(design[[theObject@sample_id]])
    groups <- as.character(design[[column]])
    valued <- function(assay) {
        unique(groups[ids %in% Filter(function(id) any(is.finite(assay[[id]])), intersect(ids, names(assay))) &
            !is.na(groups)])
    }
    blanked <- Filter(length, Map(function(had, has) setdiff(valued(had), valued(has)), before, after))
    if (length(blanked)) blanked
}

#' Whether the sample-correlation filter is among the steps that made the table in use (the table's own line of steps).
#' After another normalisation it is not, so what the filter removed is no longer shown; on DIA with limpa the filtered
#' table stays in use. TRUE where the line cannot be read.
#' @noRd
omicsCorrelationInUse <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) return(TRUE)
    tryCatch(any(grepl("correlation_filtered$", workflowLineHistory(manager))), error = function(error) TRUE)
}

#' The lines of the filter's summary that name what it removed (DRAFT wording).
#' @noRd
omicsCorrelationRemovalText <- function(removal) {
    n <- length(removal$removed)
    group <- ifelse(is.na(removal$removed) | !nzchar(removal$removed), "no group", paste("group", removal$removed))
    paste(c(if (!n) "No sample was removed." else sprintf("Removed %d %s: %s.", n, if (n == 1L) "sample" else "samples",
        paste(sprintf("%s (%s)", names(removal$removed), group), collapse = ", ")),
        if (length(removal$left)) sprintf("Samples left in each group: %s.",
            paste(names(removal$left), removal$left, collapse = ", ")), removal$single), collapse = "\n")
}

#' The one output that lists the removed samples (`correlation_removed_samples`), for the tab that keeps the list in
#' `normData$correlation_listed`; empty without one. Whatever makes the list outdated sets that field to NULL.
#' @noRd
omicsCorrelationRemovedOutput <- function(normData) {
    shiny::renderUI({
        removal <- normData$correlation_listed
        if (!is.null(removal)) shiny::tags$div(style = "white-space: pre-wrap; overflow-wrap: anywhere;",
            omicsCorrelationRemovalText(removal))
    })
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
        footer = shiny::tagList(shiny::actionButton(ns("cancel_correlation_loss"), "Cancel", class = "msr-cancel"),
            shiny::actionButton(ns("confirm_correlation_loss"), "Apply anyway", class = "btn-warning")),
        easyClose = FALSE)
}

#' TRUE when a press may go on: nothing is lost whole, or the user has just answered this very question with "Apply
#' anyway" (used once). Otherwise the question is kept in `normData` and FALSE is returned.
#' @noRd
omicsCorrelationGroupAllowed <- function(normData, removal, threshold) {
    if (!length(removal$lost) && !length(removal$blanked)) return(TRUE)
    # nothing left at all is the filter's own refusal, not this question
    if (length(removal$left) && !any(removal$left > 0L)) return(TRUE)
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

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

# VAL-1253: the Design page's list of pooled, QC, blank and empty samples, shown above the design table in every omic's
# builder, and the control that corrects it. The suggestions from names take effect when the design is saved.

#' The panel.
#' @param ns The builder's namespace function.
#' @noRd
omicsSampleRolePanel <- function(ns) {
    shiny::wellPanel(
        shiny::h4("Pooled, QC, blank and empty samples"),
        shiny::uiOutput(ns("sample_role_summary")),
        shiny::fluidRow(
            shiny::column(6, shiny::selectizeInput(ns("sample_role_runs"), "Samples:", choices = NULL, multiple = TRUE)),
            shiny::column(3, shiny::selectInput(ns("sample_role_type"), "Sample type:", choices = c(
                "Ordinary sample" = "sample", "Pooled" = "pooled", "QC" = "qc", "Blank" = "blank", "Empty" = "empty"))),
            shiny::column(3, shiny::div(style = "margin-top: 25px;",
                shiny::actionButton(ns("set_sample_role"), "Set sample type")))))
}

#' The sample types the builder's design would be saved with, other than "sample", named by sample; removed samples
#' left out.
#' @noRd
omicsBuilderSampleRoles <- function(design, removed = character()) {
    settled <- settleOmicsSampleRoles(design, removed)
    kept <- omicsDesignSampleRoles(settled$design)
    roles <- c(stats::setNames(kept, as.character(settled$design$Run)), settled$removed)
    roles[roles != "sample" & !names(roles) %in% removed]
}

#' `groups` less those with no ordinary sample in the design as it would be saved.
#' @noRd
omicsComparableGroups <- function(groups, design, removed = character()) {
    if (is.null(design) || !"group" %in% names(design)) return(groups)
    setdiff(groups, omicsBuilderExcludedGroups(design, removed))
}

#' The groups with no ordinary sample in the design as it would be saved.
#' @noRd
omicsBuilderExcludedGroups <- function(design, removed = character()) {
    present <- design[!as.character(design$Run) %in% removed, , drop = FALSE]
    roles <- omicsBuilderSampleRoles(design, removed)
    typed <- unname(roles[as.character(present$Run)])
    omicsExcludedGroups(present, ifelse(is.na(typed), "sample", typed))
}

#' The panel's text for a design and its comparisons.
#' @noRd
omicsBuilderSampleRoleLines <- function(design, removed) {
    roles <- omicsBuilderSampleRoles(design, removed)
    if (!length(roles)) return(paste("No pooled, QC, blank or empty samples are marked, and no sample or group name",
        "suggests one. If some samples are, select them here and set their type."))
    groups <- omicsBuilderExcludedGroups(design, removed)
    c(omicsSampleRoleText(roles), "Check this list before you press Save Design, and correct it if a name misled.",
        if (length(groups)) omicsNoComparisonText(groups))
}

#' @noRd
omicsNoComparisonText <- function(groups) {
    sprintf(paste("No comparison is offered for %s: it has no ordinary sample. Set its samples to Ordinary sample to",
        "compare it like any other group."), paste(groups, collapse = ", "))
}

#' Which of the builder's comparisons name one of `groups`, on either side.
#' @param contrasts The builder's comparisons (`contrast_name`, `numerator`, `denominator`).
#' @noRd
omicsBuilderContrastsNaming <- function(contrasts, groups) {
    contrasts$numerator %in% groups | contrasts$denominator %in% groups |
        omicsContrastsNaming(contrasts$numerator, groups) | omicsContrastsNaming(contrasts$denominator, groups)
}

#' The panel's observers and output.
#' @noRd
registerOmicsSampleRoleObservers <- function(input, output, session, state) {
    output$sample_role_summary <- shiny::renderUI({
        design <- state$design_matrix()
        shiny::req(design)
        lines <- omicsBuilderSampleRoleLines(design, state$removed_samples())
        shiny::tagList(lapply(lines, shiny::p))
    })
    shiny::observe({
        design <- state$design_matrix()
        shiny::req(design)
        runs <- gtools::mixedsort(setdiff(as.character(design$Run), state$removed_samples()))
        selected <- shiny::isolate(input$sample_role_runs)
        shiny::updateSelectizeInput(session, "sample_role_runs", choices = runs, selected = intersect(selected, runs))
    })
    # A comparison naming a group that has lost its last ordinary sample leaves the list at once, however it got there.
    shiny::observe({
        design <- state$design_matrix()
        contrasts <- state$contrasts()
        shiny::req(design, is.data.frame(contrasts), nrow(contrasts))
        groups <- omicsBuilderExcludedGroups(design, state$removed_samples())
        dropped <- omicsBuilderContrastsNaming(contrasts, groups)
        if (!any(dropped)) return()
        state$contrasts(contrasts[!dropped, , drop = FALSE])
        shiny::showNotification(paste(omicsNoComparisonText(groups), sprintf("These comparisons will be left out: %s.",
            paste(contrasts$contrast_name[dropped], collapse = ", "))), type = "warning", duration = NULL)
    })
    shiny::observeEvent(input$set_sample_role, {
        shiny::req(input$sample_role_runs, input$sample_role_type)
        design <- state$design_matrix()
        if (!omicsDesignDeclaresRoles(design)) design[[OMICS_SAMPLE_ROLE_COLUMN]] <- NA_character_
        design[[OMICS_SAMPLE_ROLE_COLUMN]] <- as.character(design[[OMICS_SAMPLE_ROLE_COLUMN]])
        design[[OMICS_SAMPLE_ROLE_COLUMN]][as.character(design$Run) %in% input$sample_role_runs] <- input$sample_role_type
        state$design_matrix(design)
        shiny::updateSelectizeInput(session, "sample_role_runs", selected = character(0))
    })
    invisible(NULL)
}

#' The sentence shown after a design import: what the file marks, or what its names suggest and how to apply it. NULL
#' when there is neither.
#' @noRd
omicsImportedSampleRoleNote <- function(design) {
    if (omicsDesignDeclaresRoles(design)) {
        roles <- stats::setNames(omicsDesignSampleRoles(design), as.character(design$Run))
        roles <- roles[roles != "sample"]
        return(if (length(roles)) paste(omicsSampleRoleText(roles, saved = TRUE), collapse = " "))
    }
    roles <- omicsBuilderSampleRoles(design)
    if (!length(roles)) return(NULL)
    sprintf(paste("By their names these samples look pooled, QC, blank or empty: %s. The imported design does not mark",
        "them, so they are analysed as before. To apply it, open the Design page, check the list and press Save Design."),
        paste(names(roles), collapse = ", "))
}

#' What the analysis page adds to its comparison list: the pooled and QC samples not in the model and the blank and empty
#' samples removed. The text given when there are none is `contrasts` as it is.
#' @noRd
omicsDaSampleRoleNote <- function(contrasts, design, configList = NULL) {
    removed <- unlist(configList[["sampleRoles"]][c("removed_blank", "removed_empty")], use.names = FALSE)
    roles <- if (!is.null(design) && nrow(design)) {
        stats::setNames(omicsDesignSampleRoles(design), as.character(design[["Run"]]))
    }
    note <- c(if (any(roles %in% c("pooled", "qc"))) omicsSampleRoleText(roles[roles %in% c("pooled", "qc")], saved = TRUE),
        if (length(removed)) sprintf("Blank or empty samples removed from the analysis: %s.",
            paste(removed, collapse = ", ")))
    if (!length(note)) return(contrasts)
    paste(c(contrasts, "", note), collapse = "\n")
}

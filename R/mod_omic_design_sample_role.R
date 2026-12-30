# VAL-1253: the Design page's list of pooled, QC, blank and empty samples, shown above the design table in every omic's
# builder, the control that corrects it, and the confirmation Save asks for when names suggest a type.

#' The panel.
#' @param ns The builder's namespace function.
#' @noRd
omicsSampleRolePanel <- function(ns) {
    omicsDesignKeepChoices(shiny::wellPanel(shiny::tags$details(
        # one piece of HTML: no space before the heading's colon
        shiny::tags$summary(shiny::HTML(paste0("Optional: pooled, QC, blank and empty samples",
            shiny::textOutput(ns("sample_role_heading"), inline = TRUE)))),
        shiny::uiOutput(ns("sample_role_summary")),
        shiny::fluidRow(
            shiny::column(6, shiny::selectizeInput(ns("sample_role_runs"), "Samples:", choices = NULL, multiple = TRUE)),
            shiny::column(3, shiny::selectInput(ns("sample_role_type"), "Sample type:", choices = c(
                "Ordinary sample" = "sample", "Pooled" = "pooled", "QC" = "qc", "Blank" = "blank", "Empty" = "empty"))),
            shiny::column(3, shiny::div(style = "margin-top: 25px;",
                shiny::actionButton(ns("set_sample_role"), "Set sample type")))))))
}

#' The closed panel's heading: how many samples have a sample type, or how many names suggest one.
#' @noRd
omicsSampleRoleHeading <- function(design, removed = character()) {
    roles <- omicsBuilderSampleRoles(design, removed)
    if (length(roles)) {
        counts <- table(factor(roles, levels = c("pooled", "qc", "blank", "empty")))
        counts <- counts[counts > 0L]
        labels <- c(pooled = "pooled", qc = "QC", blank = "blank", empty = "empty")
        return(paste0(": ", paste(sprintf("%d %s", as.integer(counts), labels[names(counts)]), collapse = ", ")))
    }
    suggested <- length(omicsSuggestedSampleRoles(design, removed))
    if (suggested) sprintf(": sample names suggest %d", suggested) else ": none set"
}

#' What Set sample type did: how many samples and which. DRAFT wording for the owner.
#' @noRd
omicsSampleRoleSetText <- function(runs, role) {
    labels <- c(sample = "Ordinary sample", pooled = "Pooled", qc = "QC", blank = "Blank", empty = "Empty")
    sprintf("Sample type \"%s\" set for %d %s: %s.", labels[[role]], length(runs),
        if (length(runs) == 1L) "sample" else "samples", paste(runs, collapse = ", "))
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
omicsBuilderSampleRoleLines <- function(design, removed, omic = NULL) {
    roles <- omicsBuilderSampleRoles(design, removed)
    suggested <- omicsSuggestedSampleRoles(design, removed)
    groups <- omicsBuilderExcludedGroups(design, removed)
    # Names the user has already answered for still suggest a type: the page then does not say that none does.
    named <- any(suggestOmicsSampleRole(as.character(design$Run), if ("group" %in% names(design)) as.character(design$group) else
        rep(NA_character_, nrow(design))) != "sample")
    if (!length(roles) && !length(suggested)) return(c(paste0("No pooled, QC, blank or empty samples are marked",
        if (!named) ", and no sample or group name suggests one", ". If some samples are, select them here and set their type."),
        if (length(groups)) omicsNoComparisonText(groups)))
    c(omicsSampleRoleText(roles, omic = omic),
        if (any(suggested != "solvent")) sprintf(paste("Suggested by their names, not applied yet: %s. Save Design asks",
            "you to confirm them."), omicsSuggestedRoleList(suggested)),
        if (any(suggested == "solvent")) omicsSolventText(suggested),
        if (length(groups)) omicsNoComparisonText(groups))
}

#' The suggestions by type: "Pooled: a, b; Blank: c".
#' @noRd
omicsSuggestedRoleList <- function(suggested) {
    labels <- c(pooled = "Pooled", qc = "QC", blank = "Blank", empty = "Empty")
    listed <- vapply(names(labels), function(role) {
        found <- names(suggested)[suggested == role]
        if (length(found)) sprintf("%s: %s", labels[[role]], paste(found, collapse = ", ")) else ""
    }, character(1))
    paste(listed[nzchar(listed)], collapse = "; ")
}

#' The line for names that say only "solvent"; NULL without one.
#' @noRd
omicsSolventText <- function(suggested) {
    found <- names(suggested)[suggested == "solvent"]
    if (length(found)) sprintf(paste("These names say solvent, which can be a blank or a vehicle control: %s. No type is",
        "suggested for them."), paste(found, collapse = ", "))
}

#' The design with the user's answer to the suggestions written into its `sample_role` column: the suggested types, or
#' (`keep`) "sample" for every suggested one.
#' @noRd
omicsAnswerSampleRoles <- function(design, suggested, keep) {
    if (!omicsDesignDeclaresRoles(design)) design[[OMICS_SAMPLE_ROLE_COLUMN]] <- rep(NA_character_, nrow(design))
    design[[OMICS_SAMPLE_ROLE_COLUMN]] <- as.character(design[[OMICS_SAMPLE_ROLE_COLUMN]])
    at <- match(names(suggested), as.character(design$Run))
    design[[OMICS_SAMPLE_ROLE_COLUMN]][at] <- if (keep) "sample" else
        ifelse(suggested == "solvent", "sample", unname(suggested))
    design
}

#' The question Save asks when names suggest a type that nobody has confirmed. The two answers are two buttons alike.
#' @noRd
omicsSampleRoleQuestion <- function(ns, design, suggested, contrasts, removed = character(), omic = NULL) {
    answered <- omicsAnswerSampleRoles(design, suggested, keep = FALSE)
    groups <- omicsBuilderExcludedGroups(answered, removed)
    dropped <- if (length(groups) && is.data.frame(contrasts) && nrow(contrasts)) {
        contrasts$contrast_name[omicsBuilderContrastsNaming(contrasts, groups, as.character(design$group))]
    }
    typed <- any(suggested != "solvent")
    solvent <- omicsSolventText(suggested)
    shiny::modalDialog(
        title = "Are these samples pooled, QC, blank or empty?",
        lapply(c(if (typed) c(sprintf("Their names suggest it. %s.", omicsSuggestedRoleList(suggested)),
                paste("If you use these types: pooled and QC samples are", omicsLeftOutSentence(omic),
                    "Blank and empty samples are removed.")),
            if (!is.null(solvent)) paste(solvent, if (typed) "Both buttons below keep them as ordinary samples."),
            if (length(dropped)) sprintf("These comparisons will then be left out: %s.", paste(dropped, collapse = ", ")),
            paste("If you keep them all as ordinary samples, every sample is analysed.", if (typed) "To mix the two,"
                else "To give a sample another type,", "press Cancel and set the types on this page.")), shiny::p),
        footer = shiny::tagList(shiny::modalButton("Cancel"),
            shiny::actionButton(ns("sample_roles_keep"), "Keep all as ordinary samples and save"),
            if (typed) shiny::actionButton(ns("sample_roles_use"), "Use these types and save")))
}

#' @noRd
omicsNoComparisonText <- function(groups) {
    sprintf(paste("No comparison is offered for %s: it has no ordinary sample. Set its samples to Ordinary sample to",
        "compare it like any other group."), paste(groups, collapse = ", "))
}

#' Which of the builder's comparisons name one of `groups`, on either side.
#' @param contrasts The builder's comparisons (`contrast_name`, `numerator`, `denominator`).
#' @noRd
omicsBuilderContrastsNaming <- function(contrasts, groups, all = groups) {
    contrasts$numerator %in% groups | contrasts$denominator %in% groups |
        omicsContrastsNaming(contrasts$numerator, groups, all) | omicsContrastsNaming(contrasts$denominator, groups, all)
}

#' Which samples the user (or an imported file) has said are ordinary in this session: a move to another group does not
#' ask about them again.
#' @noRd
omicsRememberOrdinary <- function(state, runs, ordinary = TRUE) {
    kept <- state$kept_ordinary
    if (!is.environment(kept)) return(invisible(NULL))
    kept$runs <- if (ordinary) union(kept$runs, as.character(runs)) else setdiff(kept$runs, as.character(runs))
    invisible(NULL)
}

#' After a rename the memory follows the sample to its new name. A sample that takes a name from the rename without
#' having been answered for is open again where that name or its group suggests a type.
#' @param design The renamed design. @param renameMap New names, named by the old ones.
#' @return `design`.
#' @noRd
omicsRenameRemembered <- function(state, design, renameMap) {
    kept <- state$kept_ordinary
    if (!is.environment(kept)) return(design)
    moved <- unname(renameMap[intersect(kept$runs, names(renameMap))])
    kept$runs <- union(setdiff(kept$runs, c(names(renameMap), unname(renameMap))), moved)
    if (!omicsDesignDeclaresRoles(design)) return(design)
    runs <- as.character(design$Run)
    group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, nrow(design))
    open <- runs %in% setdiff(unname(renameMap), kept$runs) & suggestOmicsSampleRole(runs, group) != "sample" &
        omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]]) %in% "sample"
    if (any(open)) {
        design[[OMICS_SAMPLE_ROLE_COLUMN]] <- as.character(design[[OMICS_SAMPLE_ROLE_COLUMN]])
        design[[OMICS_SAMPLE_ROLE_COLUMN]][open] <- NA_character_
    }
    design
}

#' An imported "sample" is remembered as an answer only where the sample's name or group already suggests a type.
#' @noRd
omicsRememberImported <- function(state, design) {
    runs <- as.character(design$Run)
    # An import brings back the design's own names, so a name given by a rename since is forgotten.
    if (is.environment(state$kept_ordinary)) state$kept_ordinary$runs <- intersect(state$kept_ordinary$runs, runs)
    if (!omicsDesignDeclaresRoles(design)) return(invisible(NULL))
    group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, nrow(design))
    said <- omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]]) %in% "sample"
    omicsRememberOrdinary(state, runs[said & suggestOmicsSampleRole(runs, group) != "sample"])
}

#' The panel's observers and output.
#' @noRd
registerOmicsSampleRoleObservers <- function(input, output, session, state) {
    output$sample_role_heading <- shiny::renderText({
        design <- state$design_matrix()
        if (is.null(design)) return("")
        omicsSampleRoleHeading(design, state$removed_samples())
    })
    output$sample_role_summary <- shiny::renderUI({
        design <- state$design_matrix()
        shiny::req(design)
        lines <- omicsBuilderSampleRoleLines(design, state$removed_samples(), state$omic_type)
        shiny::tagList(lapply(lines, shiny::p))
    })
    shiny::observe({
        design <- state$design_matrix()
        shiny::req(design)
        runs <- gtools::mixedsort(setdiff(as.character(design$Run), state$removed_samples()))
        # No value: a pick made just now may not have reached the server, so the browser keeps what the box holds
        # (`omicsDesignKeepChoices()`, which wraps the panel).
        shiny::updateSelectizeInput(session, "sample_role_runs", choices = runs)
    })
    # A sample or group renamed to a name that suggests a type is asked about again at the next Save: the "ordinary" an
    # earlier Save wrote for it is taken off. A row is known by its sample and group names.
    seen <- shiny::reactiveVal(NULL)
    shiny::observe({
        design <- state$design_matrix()
        shiny::req(design)
        group <- if ("group" %in% names(design)) as.character(design$group) else rep(NA_character_, nrow(design))
        keys <- paste(design$Run, group, sep = "\r")
        known <- shiny::isolate(seen())
        seen(union(known, keys))
        if (is.null(known) || !omicsDesignDeclaresRoles(design)) return()
        renamed <- !keys %in% known & !as.character(design$Run) %in% state$kept_ordinary$runs & omicsSampleRoleValues(design[[OMICS_SAMPLE_ROLE_COLUMN]]) %in% "sample" &
            suggestOmicsSampleRole(as.character(design$Run), group) != "sample"
        if (!any(renamed)) return()
        design[[OMICS_SAMPLE_ROLE_COLUMN]] <- as.character(design[[OMICS_SAMPLE_ROLE_COLUMN]])
        design[[OMICS_SAMPLE_ROLE_COLUMN]][renamed] <- NA_character_
        state$design_matrix(design)
    })
    # A comparison naming a group that has lost its last ordinary sample leaves the list at once, however it got there.
    shiny::observe({
        design <- state$design_matrix()
        contrasts <- state$contrasts()
        shiny::req(design, is.data.frame(contrasts), nrow(contrasts))
        groups <- omicsBuilderExcludedGroups(design, state$removed_samples())
        dropped <- omicsBuilderContrastsNaming(contrasts, groups, as.character(design$group))
        if (!any(dropped)) return()
        state$contrasts(contrasts[!dropped, , drop = FALSE])
        shiny::showNotification(paste(omicsNoComparisonText(groups), sprintf("These comparisons will be left out: %s.",
            paste(contrasts$contrast_name[dropped], collapse = ", "))), type = "warning", duration = NULL)
    })
    shiny::observeEvent(input$set_sample_role, {
        if (!length(input$sample_role_runs)) {
            # DRAFT wording for the owner.
            shiny::showNotification('Pick one or more samples first, then press "Set sample type".', type = "warning")
            return(invisible(NULL))
        }
        shiny::req(input$sample_role_type)
        design <- state$design_matrix()
        if (!omicsDesignDeclaresRoles(design)) design[[OMICS_SAMPLE_ROLE_COLUMN]] <- NA_character_
        design[[OMICS_SAMPLE_ROLE_COLUMN]] <- as.character(design[[OMICS_SAMPLE_ROLE_COLUMN]])
        chosen <- as.character(design$Run) %in% input$sample_role_runs
        design[[OMICS_SAMPLE_ROLE_COLUMN]][chosen] <- input$sample_role_type
        state$design_matrix(design)
        omicsRememberOrdinary(state, input$sample_role_runs, identical(input$sample_role_type, "sample"))
        omicsDesignPressUsed(session, list(sample_role_runs = input$sample_role_runs))
        shiny::updateSelectizeInput(session, "sample_role_runs", selected = character(0))
        shiny::showNotification(omicsSampleRoleSetText(as.character(design$Run)[chosen], input$sample_role_type),
            type = "message", duration = 15)
    })
    invisible(NULL)
}

#' The sentence shown after a design import: what the file marks, or what its names suggest and how to apply it. NULL
#' when there is neither.
#' @noRd
omicsImportedSampleRoleNote <- function(design, omic = NULL) {
    marked <- if (omicsDesignDeclaresRoles(design)) {
        roles <- stats::setNames(omicsDesignSampleRoles(design), as.character(design$Run))
        roles <- roles[roles != "sample"]
        if (length(roles)) paste(omicsSampleRoleText(roles, saved = TRUE, omic = omic), collapse = " ")
    }
    # Samples the file says nothing about (no column, or an empty cell).
    suggested <- omicsSuggestedSampleRoles(design)
    typed <- names(suggested)[suggested != "solvent"]
    solvent <- omicsSolventText(suggested)
    note <- c(marked, if (length(typed)) sprintf(paste("By their names these samples look pooled, QC, blank or empty: %s.",
        "The imported design does not mark them, so they are analysed as before. To apply it, open the Design page, check",
        "the list and press Save Design."), paste(typed, collapse = ", ")),
        if (!is.null(solvent)) paste(solvent, "The imported design does not mark them, so they are analysed as before.",
            "To give one a type, open the Design page, set it and press Save Design."))
    if (length(note)) paste(note, collapse = " ")
}

#' The sentences said once a design is saved: the pooled and QC samples it marks and the blank and empty samples it has
#' removed. NULL when there are none.
#' @noRd
omicsSavedSampleRoleNote <- function(design, configList = NULL, omic = NULL) {
    if (is.null(design) || !nrow(design)) return(NULL)
    roles <- stats::setNames(omicsDesignSampleRoles(design), as.character(design[["Run"]]))
    for (role in c("blank", "empty")) {
        listed <- unlist(configList[["sampleRoles"]][[paste0("removed_", role)]], use.names = FALSE)
        if (length(listed)) {
            listed <- trimws(strsplit(paste(listed, collapse = ","), ",")[[1L]])
            roles <- c(roles, stats::setNames(rep(role, length(listed)), listed))
        }
    }
    roles <- roles[roles != "sample"]
    if (length(roles)) paste(omicsSampleRoleText(roles, saved = TRUE, omic = omic), collapse = " ")
}

#' What the analysis page adds to its comparison list: the pooled and QC samples not in the model and the blank and empty
#' samples removed. The text given when there are none is `contrasts` as it is.
#' @noRd
omicsDaSampleRoleNote <- function(contrasts, design, configList = NULL, omic = NULL) {
    removed <- unlist(configList[["sampleRoles"]][c("removed_blank", "removed_empty")], use.names = FALSE)
    roles <- if (!is.null(design) && nrow(design)) {
        stats::setNames(omicsDesignSampleRoles(design), as.character(design[["Run"]]))
    }
    note <- c(if (any(roles %in% c("pooled", "qc"))) omicsSampleRoleText(roles[roles %in% c("pooled", "qc")], saved = TRUE, omic = omic),
        if (length(removed)) sprintf("Blank or empty samples removed from the analysis: %s.",
            paste(removed, collapse = ", ")))
    if (!length(note)) return(contrasts)
    paste(c(contrasts, "", note), collapse = "\n")
}

# Project folders that are too long for the system (Windows with long paths off stops at 259 characters).
# Every message here is a DRAFT for the owner.

# The longest paths the app writes below `<project>/scripts/<omic>`, in characters, the separator included (the
# characterisation test measures the first two): `open`, the step's own files in the session store, without which nothing
# is saved; `steps`, the longest temporary path of any step before the differential analysis; `staging`, what stands
# before `<role>/<file>` when a publication is staged and an earlier file is kept (`/.workflow-export/a-<16>/previous/`).
PATH_TAIL_OPEN <- 105L
PATH_TAIL_STEPS <- 127L
PATH_TAIL_STAGING <- 46L

#' Whether a file can be written at a path of `length` characters, tried in a folder of its own under `root`. The attempt
#' decides, not the operating system's name or the long-path setting.
#' @noRd
workflowPathWritable <- function(length, root = tempfile("msr-path-")) {
    on.exit(unlink(path.expand(root), recursive = TRUE, expand = FALSE), add = TRUE)
    folder <- root
    while (nchar(folder, type = "chars") < length - 110L) folder <- file.path(folder, strrep("p", 100L))
    file <- file.path(folder, strrep("f", max(1L, length - nchar(folder, type = "chars") - 1L)))
    isTRUE(tryCatch(suppressWarnings({
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
        writeLines("x", file)
        file.exists(file)
    }), error = function(error) FALSE))
}

#' The longest path this system takes: 259 when a 300-character path cannot be written while a 120-character one can,
#' else no limit.
#' @param writable `function(length)`, for tests.
#' @return 259L or Inf.
#' @noRd
workflowPathLimit <- function(writable = workflowPathWritable) {
    if (writable(300L) || !writable(120L)) Inf else 259L
}

#' The length of the longest group comparison in a file name, `group<A>-group<B>`, from the two longest group names, or
#' the given length while the names are not known.
#' @noRd
workflowContrastChars <- function(group_names = NULL, unknown = 15L) {
    groups <- unique(as.character(group_names[!is.na(group_names)]))
    if (!length(groups)) return(unknown)
    longest <- utils::head(sort(nchar(groups, type = "chars"), decreasing = TRUE), 2L)
    11L + sum(longest, if (length(longest) < 2L) longest)
}

#' The longest path one omic of a project needs.
#' @param project_chars Length of the project folder (with its label).
#' @param omic The omic (or `integration`).
#' @param contrast_chars Length of the longest comparison in a file name (`workflowContrastChars`).
#' @return `list(open, steps, results)`, path lengths in characters.
#' @noRd
workflowPathNeed <- function(project_chars, omic, contrast_chars = 15L) {
    scripts <- project_chars + nchar("/scripts/") + nchar(omic)
    comparison <- strrep("c", contrast_chars)
    # The longest result file of each omic. The proteomics page is named `<A>_vs_<B>`, 7 characters shorter than
    # `group<A>-group<B>`.
    member <- switch(omic,
        proteomics = c(sprintf("da_output_dir/da_proteins_%s_long_annot.xlsx", comparison),
            sprintf("publication_graphs_dir/Interactive_Volcano_Plots/%s.html", strrep("c", max(0L, contrast_chars - 7L)))),
        lipidomics = c(sprintf("da_output_dir/de_negmode_lipids_%s_long_annot.xlsx", comparison),
            sprintf("publication_graphs_dir/Heatmaps/negmode_%s_heatmap.png", comparison)),
        metabolomics = c(sprintf("da_output_dir/de_negmode_metabolites_%s_long_annot.xlsx", comparison),
            sprintf("publication_graphs_dir/Heatmaps/negmode_%s_heatmap.png", comparison)),
        transcriptomics = sprintf("publication_graphs_dir/NumSigDeMolecules/summary_barplot_%s.png", comparison),
        "")
    list(open = scripts + PATH_TAIL_OPEN, steps = scripts + PATH_TAIL_STEPS,
        results = if (any(nzchar(member))) scripts + PATH_TAIL_STAGING + max(nchar(member)) else 0L)
}

#' The project folder of an omic's paths, or NULL.
#' @noRd
workflowProjectFolder <- function(paths) {
    base <- paths$base_dir
    if (!is.character(base) || length(base) != 1L || is.na(base) || !nzchar(base)) return(NULL)
    normalizePath(base, winslash = "/", mustWork = FALSE)
}

#' Why the result files of this project cannot be written, when the reason is the length of the paths.
#' @param paths The omic's project paths.
#' @param omic The omic.
#' @param group_names The design's group names.
#' @param limit `workflowPathLimit()`.
#' @return The text, or NULL when the paths fit.
#' @noRd
workflowResultsPathProblem <- function(paths, omic, group_names = NULL, limit = workflowPathLimit()) {
    project <- workflowProjectFolder(paths)
    if (is.null(project) || !is.finite(limit)) return(NULL)
    chars <- nchar(project, type = "chars")
    need <- workflowPathNeed(chars, omic, workflowContrastChars(group_names))
    longest <- max(need$steps, need$results)
    if (longest <= limit) return(NULL)
    sprintf(paste("The project folder's path is too long for Windows: %s has %d characters, and the result files would",
        "need paths of up to %d characters, where Windows stops at %d. Make the project in a shorter folder, for example",
        "directly under Documents%s, and run the analysis there."), project, chars, as.integer(longest), as.integer(limit),
        if (need$results > limit && length(group_names)) " (or use shorter group names)" else "")
}

#' The files the export's check named as not written, as one sentence, or NULL when the error names none. A worker's
#' error is cut at 1024 characters, so the list is what it still names.
#' @param message The export's error, without terminal codes.
#' @noRd
workflowUnwrittenNames <- function(message) {
    found <- regmatches(message, gregexpr("'[^'/\\\\]+\\.(tsv|xlsx|csv|png|pdf|html|tab|txt|md)'", message))[[1L]]
    found <- unique(gsub("'", "", found))
    if (!length(found)) return(NULL)
    sprintf("Not written: %s%s.", paste(utils::head(found, 3L), collapse = ", "),
        if (length(found) > 3L) " and others" else "")
}

#' Say that the differential analysis' results are not on disk, and keep a path-length reason where Copy and the Report
#' read it (the pending marker of `removeWorkflowDaOwnFigures`).
#' @param paths,omic,group_names As `workflowResultsPathProblem`.
#' @param message The export's own error.
#' @param notify `shiny::showNotification`, or a double.
#' @return The lasting message, or NULL when no publication is pending.
#' @noRd
noteWorkflowDaUnsaved <- function(paths, omic, group_names = NULL, message = NULL, notify = shiny::showNotification) {
    marker <- workflowDaPublicationMarker(paths)
    if (is.null(marker) || !file.exists(marker)) return(NULL)
    message <- cli::ansi_strip(paste(message, collapse = " "))
    reason <- workflowResultsPathProblem(paths, omic, group_names)
    # The export's own check saw a path over the limit (a name the calculation does not know, such as an assay's).
    project <- workflowProjectFolder(paths)
    if (is.null(reason) && !is.null(project) && grepl("too[[:space:]]+long[[:space:]]+for[[:space:]]+Windows", message)) {
        reason <- sprintf(paste("The project folder's path is too long for Windows: %s has %d characters. Make the project in",
            "a shorter folder, for example directly under Documents (or use shorter group names), and run the analysis there."),
            project, nchar(project, type = "chars"))
    }
    head <- paste(c("The results of this differential analysis are NOT saved on disk.", workflowUnwrittenNames(message)),
        collapse = " ")
    if (!is.null(reason)) {
        tryCatch(writeLines(paste(head, reason), marker), error = function(error)
            logger::log_warn(logger::skip_formatter(paste("The reason could not be kept:", conditionMessage(error)))))
    }
    text <- paste(head, reason %||% paste0("Saving failed: ", sub("[. ]+$", "", message),
        ". Close any program that has a result file open, then run the differential analysis again."))
    logger::log_warn(logger::skip_formatter(text))
    notify(text, id = "da_not_saved", type = "error", duration = NULL)
    text
}

#' What Experiment Setup says about a project folder before anything is created. Comparisons are not known yet, so the
#' warning allows for comparison names of 40 characters; the design is checked again when it is saved.
#' @param project The project folder with its label.
#' @param omics The selected analyses.
#' @param limit `workflowPathLimit()`.
#' @return `list(state)`: `ok`, `warn` (some files may not fit) or `refuse` (nothing could be saved), with `text` for
#'   `refuse`.
#' @noRd
setupProjectPathVerdict <- function(project, omics, limit = workflowPathLimit()) {
    chars <- nchar(project, type = "chars")
    if (!length(omics)) omics <- "transcriptomics"
    needs <- lapply(omics, function(omic) workflowPathNeed(chars, omic, contrast_chars = 40L))
    open <- max(vapply(needs, function(need) need$open, numeric(1)))
    if (open > limit) return(list(state = "refuse", text = setupPathTooLongText(chars, limit - (open - chars))))
    all <- max(vapply(needs, function(need) max(need$steps, need$results), numeric(1)))
    list(state = if (all > limit) "warn" else "ok")
}

#' The refusal of a folder in which nothing could be saved.
#' @param chars Length of the project folder with its label.
#' @param most The longest that works.
#' @noRd
setupPathTooLongText <- function(chars, most) {
    sprintf(paste("This project folder is too long for Windows: with the experiment label it has %d characters, and at most",
        "%d work here. Nothing could be saved in it. Make the project in a shorter folder, for example directly under",
        "Documents, or use a shorter experiment label."), as.integer(chars), as.integer(most))
}

#' Say, when the design is saved, that the result files of its comparisons cannot be written here.
#' @param workflow_data The omic's bus.
#' @param omic The omic.
#' @param paths The omic's project paths.
#' @return An observer, invisibly.
#' @noRd
watchWorkflowDesignPaths <- function(workflow_data, omic, paths) {
    shiny::observe({
        design <- workflow_data$design_matrix
        if (!is.data.frame(design) || is.null(design$group)) return(invisible(NULL))
        problem <- shiny::isolate(workflowResultsPathProblem(paths, omic, design$group))
        if (!is.null(problem)) {
            shiny::showNotification(problem, id = paste0("path_too_long_", omic), type = "warning", duration = NULL)
        }
    })
}

#' What an omic's page says when its server could not start.
#' @param omic The omic.
#' @param reason The error's message.
#' @param paths The omic's project paths.
#' @param limit `workflowPathLimit()`.
#' @return A tag.
#' @noRd
omicStartFailedNotice <- function(omic, reason, paths, limit = workflowPathLimit()) {
    project <- workflowProjectFolder(paths)
    chars <- if (is.null(project)) 0L else nchar(project, type = "chars")
    open <- workflowPathNeed(0L, omic)$open
    shiny::div(class = "alert alert-danger", role = "alert",
        shiny::h4(sprintf("The %s page could not start, so its buttons do nothing.", omic)),
        shiny::p(if (chars + open > limit) setupPathTooLongText(chars, limit - open) else paste("Reason:", reason)),
        shiny::p("The log has the details: Help > Open the logs folder, newest r-*.log file."))
}

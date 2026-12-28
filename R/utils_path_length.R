# Project folders that are too long for the system (Windows with long paths off stops at 259 characters).
# Every message here is a DRAFT for the owner.

# The longest paths the app writes below `<project>/scripts/<omic>`, in characters, the separator included (the
# characterisation test measures the first two): `open`, the step's own files in the session store, without which nothing
# is saved; `steps`, the longest temporary path of any step before the differential analysis; `staging`, what stands
# before `<role>/<file>` when a publication is staged and an earlier file is kept (`/.workflow-export/a-<16>/previous/`).
PATH_TAIL_OPEN <- 105L
PATH_TAIL_STEPS <- 127L
PATH_TAIL_STAGING <- 46L

# The longest path below the project folder that does not depend on group names, temporary copies included. By omic: the
# quality-control figures while they are published (the earlier file is kept under `previous/`), from the files of finished
# projects of each route (test-long-project-paths.R and the gui-entry lanes compare them with this). For every omic: the
# session archive's staged files, named by their SHA-256, below `scripts/<omic>`.
# Proteomics quality-control figures are first copied to `<this>/f/<name>`; when a step is applied again, the earlier
# figure is kept under `<this>/previous/<name>`. The name is the longest any proteomics route writes (DIA, LFQ and TMT
# 54 characters; limpa 50, so limpa stops 4 characters later than what is said).
PATH_QC_FOLDER <- "results/proteomics/publication_graphs/filtering_qc/YYYYMMDD_HHMMSS/.workflow-export/q-0123456789abcdef/"
PATH_QC_NAME <- "11_protein_intensity_filtered_peptides_per_protein.pdf"
PATH_LONGEST_FIXED <- c(
    proteomics = paste0(PATH_QC_FOLDER, "previous/", PATH_QC_NAME),
    lipidomics = paste0("scripts/lipidomics/.workflow-export/a-0123456789abcdef/previous/lipid_qc_dir/",
        "3_Duplicates_Resolved_detected_per_sample.png"),
    metabolomics = paste0("scripts/metabolomics/.workflow-export/a-0123456789abcdef/previous/metabolite_qc_dir/",
        "3_Duplicates_Resolved_metabolites_per_assay.png"),
    transcriptomics = paste0("scripts/transcriptomics/.workflow-export/a-0123456789abcdef/previous/gene_qc_dir/",
        "3_Duplicates_Resolved_detected_per_sample.png"))
PATH_TAIL_SESSION <- nchar("/.workflow-export/native-export-0123456789ab/files/") + 64L

#' Whether a file can be written at a path of `length` characters, tried in a folder of its own under `root`. The attempt
#' decides, not the operating system's name or the long-path setting.
#' @noRd
workflowPathWritable <- function(length, root = tempfile("msr-path-", tmpdir = workflowShortScratchRoot())) {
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

#' The length of the longest group comparison in a file name, `group<A>-group<B>`: of the comparisons that will be
#' tested when they are known, else from the two longest group names, or the given length while neither is known.
#' @noRd
workflowContrastChars <- function(group_names = NULL, unknown = 15L, comparisons = NULL) {
    tested <- as.character(comparisons[!is.na(comparisons) & nzchar(comparisons)])
    if (length(tested)) {
        # A file name says `group<A>-group<B>`: 5 more for each name in a comparison that is a group name as it stands
        # (one already written `group<A>` is counted as it is), also when the name itself holds the word "group".
        groups <- as.character(group_names)
        bare <- vapply(regmatches(tested, gregexpr("[A-Za-z0-9._]+", tested)), function(sides) {
            if (length(groups)) sum(sides %in% groups) else sum(!startsWith(sides, "group"))
        }, numeric(1))
        return(max(nchar(tested, type = "chars") + 5L * bare))
    }
    groups <- unique(as.character(group_names[!is.na(group_names)]))
    if (!length(groups)) return(unknown)
    longest <- utils::head(sort(nchar(groups, type = "chars"), decreasing = TRUE), 2L)
    11L + sum(longest, if (length(longest) < 2L) longest)
}

#' The longest path one omic of a project needs.
#' @param project_chars Length of the project folder (with its label).
#' @param omic The omic (or `integration`).
#' @param contrast_chars Length of the longest comparison in a file name (`workflowContrastChars`).
#' @param source_dir The omic's scripts folder of an open project: a session adopted there (`.dia-gui-adoption-*`, 6
#'   characters longer than `.dia-native-*`) makes the store's paths that much longer.
#' @param assays The assay names of a lipidomics or metabolomics import, when known: a name without "pos" or "neg" is
#'   part of the result files' names (`omicsDaModePrefix`).
#' @return `list(open, steps, fixed, first, results)`, path lengths in characters; `first` is `fixed` without the copies
#'   kept only when a step is applied again.
#' @noRd
workflowPathNeed <- function(project_chars, omic, contrast_chars = 15L, source_dir = NULL, assays = NULL) {
    scripts <- project_chars + nchar("/scripts/") + nchar(omic)
    comparison <- strrep("c", contrast_chars)
    mode <- strrep("a", if (length(assays)) max(nchar(vapply(assays, omicsDaModePrefix, ""), type = "chars")) else 7L)
    # The longest result file of each omic. The proteomics page is named `<A>_vs_<B>`, 7 characters shorter than
    # `group<A>-group<B>`.
    member <- switch(omic,
        proteomics = c(sprintf("da_output_dir/da_proteins_%s_long_annot.xlsx", comparison),
            sprintf("publication_graphs_dir/Interactive_Volcano_Plots/%s.html", strrep("c", max(0L, contrast_chars - 7L)))),
        lipidomics = c(sprintf("da_output_dir/de_%s_lipids_%s_long_annot.xlsx", mode, comparison),
            sprintf("publication_graphs_dir/Heatmaps/%s_%s_heatmap.png", mode, comparison)),
        metabolomics = c(sprintf("da_output_dir/de_%s_metabolites_%s_long_annot.xlsx", mode, comparison),
            sprintf("publication_graphs_dir/Heatmaps/%s_%s_heatmap.png", mode, comparison)),
        # Named `<A>_vs_<B>`, like the proteomics page.
        transcriptomics = sprintf("publication_graphs_dir/NumSigDeMolecules/summary_barplot_%s.png",
            strrep("c", max(0L, contrast_chars - 7L))),
        "")
    adopted <- if (length(source_dir) == 1L &&
        length(list.files(source_dir, pattern = "^[.]dia-gui-adoption-", all.files = TRUE))) 6L else 0L
    fixed <- if (omic %in% names(PATH_LONGEST_FIXED))
        max(project_chars + 1L + nchar(PATH_LONGEST_FIXED[[omic]]), scripts + PATH_TAIL_SESSION) else 0L
    first <- if (identical(omic, "proteomics"))
        max(project_chars + 1L + nchar(paste0(PATH_QC_FOLDER, "f/", PATH_QC_NAME)), scripts + PATH_TAIL_SESSION) else fixed
    list(open = scripts + PATH_TAIL_OPEN + adopted, steps = scripts + PATH_TAIL_STEPS + adopted,
        fixed = fixed, first = first,
        results = if (any(nzchar(member))) scripts + PATH_TAIL_STAGING + max(nchar(member)) else 0L)
}

#' The project folder of an omic's paths, or NULL.
#' @noRd
workflowProjectFolder <- function(paths) {
    base <- paths$base_dir
    if (!is.character(base) || length(base) != 1L || is.na(base) || !nzchar(base)) return(NULL)
    normalizePath(base, winslash = "/", mustWork = FALSE)
}

#' "1 character", "2 characters".
#' @noRd
workflowCharacters <- function(count) sprintf("%d character%s", as.integer(count), if (count == 1) "" else "s")

#' Why the result files of this project cannot be written, when the reason is the length of the paths.
#' @param paths The omic's project paths.
#' @param omic The omic.
#' @param group_names The design's group names.
#' @param limit `workflowPathLimit()`.
#' @param comparisons The comparisons that will be tested, when known.
#' @param figures Whether the paths that do not depend on the comparisons (quality-control figures, session) count too.
#' @return The text, or NULL when the paths fit.
#' @noRd
workflowResultsPathProblem <- function(paths, omic, group_names = NULL, limit = workflowPathLimit(), comparisons = NULL,
    figures = TRUE, assays = NULL) {
    project <- workflowProjectFolder(paths)
    if (is.null(project) || !is.finite(limit)) return(NULL)
    chars <- nchar(project, type = "chars")
    need <- workflowPathNeed(chars, omic, workflowContrastChars(group_names, comparisons = comparisons), paths$source_dir,
        assays)
    longest <- max(need$steps, need$results, if (figures) need$fixed)
    if (longest <= limit) return(NULL)
    start <- paste("Start the project in a shorter folder, for example directly under Documents")
    # A step's first run stages its result files under `f/`; only a second run keeps the earlier ones under `previous/`.
    results_first <- if (need$results > 0L) need$results - (nchar("previous/") - nchar("f/")) else 0L
    # Only that second run goes over.
    if (max(need$steps, results_first, if (figures) need$first) <= limit) return(sprintf(paste("The project folder's path",
        "may be too long for Windows, by %s: %s has %d characters, and some of the app's files would need paths of up to",
        "%d characters, where Windows stops at %d. Figures or results may not be written when a step is run a second time",
        "(a quality-control step undone and applied again, or the differential analysis run again), and a step whose files",
        "cannot be written stops the",
        "analysis there. %s%s."), workflowCharacters(longest - limit), project, chars, as.integer(longest),
        as.integer(limit), start,
        if (need$results > limit && length(group_names)) " (or use shorter group names)" else ""))
    sprintf(paste("The project folder's path is too long for Windows by %s: %s has %d characters, and the app's files would",
        "need paths of up to %d characters, where Windows stops at %d. A step whose files cannot be written stops the",
        "analysis there. %s%s, and run the analysis there."), workflowCharacters(longest - limit), project, chars,
        as.integer(longest), as.integer(limit), start,
        if (need$results > limit && length(group_names)) " (or use shorter group names)" else "")
}

#' The files the export's check named as not written, as one sentence, or NULL when the error names none. A worker's
#' error is cut at 1024 characters, so the list is what it still names.
#' @param message The export's error, without terminal codes.
#' @noRd
workflowUnwrittenNames <- function(message) {
    found <- regmatches(message, gregexpr("'[^'/\\\\]+\\.(tsv|xlsx|csv|png|pdf|html|tab|txt|md|rds|RDS|tar|ini|json|svg|docx|parquet)'", message))[[1L]]
    found <- unique(gsub("'", "", found))
    if (!length(found)) return(NULL)
    sprintf("Not written: %s%s.", paste(utils::head(found, 3L), collapse = ", "),
        if (length(found) > 3L) " and others" else "")
}

#' The reason when it is the length of the paths: only where a limit is found by writing, and a path passes it. An export
#' that names the files it did not write says itself how long the longest is; otherwise the longest result paths are
#' calculated.
#' @param paths,omic,group_names As `workflowResultsPathProblem`.
#' @param message The export's error, without terminal codes.
#' @return The text, or NULL.
#' @noRd
workflowUnsavedPathReason <- function(paths, omic, group_names, message) {
    limit <- workflowPathLimit()
    project <- workflowProjectFolder(paths)
    if (is.null(project) || !is.finite(limit)) return(NULL)
    if (!grepl("missing[[:space:]]+or[[:space:]]+empty", message)) {
        return(workflowResultsPathProblem(paths, omic, group_names, limit, figures = FALSE))
    }
    seen <- regmatches(message, regexec("longest[[:space:]]+of[[:space:]]+these[[:space:]]+paths[[:space:]]+is[[:space:]]+([0-9]+)", message))[[1L]]
    if (length(seen) != 2L || as.integer(seen[[2L]]) <= limit) return(NULL)
    sprintf(paste("The project folder's path is too long for Windows by %s: %s has %d characters, and a result",
        "file would need a path of %s characters, where Windows stops at %d. Start the project in a shorter folder, for",
        "example directly under Documents (or use shorter group names), and run the analysis there."),
        workflowCharacters(as.integer(seen[[2L]]) - limit), project, nchar(project, type = "chars"), seen[[2L]], as.integer(limit))
}

#' The plain sentence for a failure whose message says a path was too long for Windows, or NULL: repeating the step
#' writes the same paths, so no notice advises it.
#' @noRd
workflowPathFailureSentence <- function(message) {
    message <- cli::ansi_strip(paste(message, collapse = " "))
    if (!grepl("too[[:space:]]+long[[:space:]]+for[[:space:]]+Windows|longer[[:space:]]+than[[:space:]]+259", message)) return(NULL)
    seen <- regmatches(message, regexec("longest[[:space:]]+of[[:space:]]+these[[:space:]]+paths[[:space:]]+is[[:space:]]+([0-9]+)", message))[[1L]]
    paste0("the project folder's path is too long for Windows",
        if (length(seen) == 2L) sprintf(", by %s (a file would need a path of %s characters, and Windows stops at 259)",
            workflowCharacters(as.integer(seen[[2L]]) - 259L), seen[[2L]]),
        ". Pressing the button again will not help: start the project in a shorter folder, for example directly under ",
        "Documents (or use shorter group names), and run the analysis there.")
}

#' The longest path of the last publication that failed because of path length, else empty: every publication attempt
#' clears it (`clearWorkflowPathFailure`), and only a file check or a message that names the length sets it. Held for this
#' R session.
#' @noRd
workflowPathFailureSeen <- new.env(parent = emptyenv())

#' @noRd
clearWorkflowPathFailure <- function() workflowPathFailureSeen$longest <- NULL

#' A retried publication's error, in plain words where a path was too long: the retry raises the worker's own account,
#' which the first failure never shows. The account is kept in `detail`; any other error is returned as it is.
#' @noRd
workflowRetryFailureError <- function(error) {
    sentence <- workflowPathFailureSentence(conditionMessage(error))
    if (is.null(sentence)) return(error)
    plain <- simpleError(paste("the result was saved, but its tables and figures could not be written to the project folder:",
        sentence))
    plain$detail <- conditionMessage(error)
    class(plain) <- unique(c(setdiff(class(error), c("rlang_error", "simpleError", "error", "condition")), class(plain)))
    plain
}

#' Why outputs are still pending, when the last attempt failed because a path was too long: said in place of "retry",
#' which cannot help there. NULL for any other failure, which keeps the step's own advice.
#' @param limit `workflowPathLimit()`.
#' @noRd
workflowPathPendingReason <- function(limit = workflowPathLimit()) {
    longest <- workflowPathFailureSeen$longest
    if (is.null(longest) || !is.finite(limit) || longest <= limit) return(NULL)
    sprintf(paste("the output files could not all be written: the project folder's path is %s too long for",
        "Windows. Start the project in a shorter folder, for example directly under Documents."),
        workflowCharacters(longest - limit))
}

#' Forget that a tab's results are not on disk: after a restart, a session load or a run that saved.
#' @noRd
clearDaUnsaved <- function(tab) {
    state <- daRunState(tab)
    if (is.null(state) || is.null(shiny::isolate(state$unsaved))) return(invisible(NULL))
    state$unsaved <- NULL
    if (!is.null(shiny::getDefaultReactiveDomain())) shiny::removeNotification("da_not_saved")
    invisible(NULL)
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
    reason <- workflowUnsavedPathReason(paths, omic, group_names, message)
    head <- paste(c("The results of this differential analysis are NOT saved on disk.", workflowUnwrittenNames(message)),
        collapse = " ")
    project <- workflowProjectFolder(paths)
    if (!is.null(reason) && !is.null(project)) {
        # The folder is kept with the reason: after the project is moved the reason is of another folder.
        tryCatch(writeLines(c(project, head, reason), marker), error = function(error)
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
    all <- max(vapply(needs, function(need) max(need$steps, need$results, need$fixed), numeric(1)))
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
    shown <- FALSE
    shiny::observe({
        design <- workflow_data$design_matrix
        contrasts <- workflow_data$contrasts_tbl
        problem <- if (is.data.frame(design) && !is.null(design$group)) shiny::isolate({
            assays <- if (omic %in% c("lipidomics", "metabolomics")) tryCatch({
                tables <- getWorkflowOmicsBusTables(workflow_data, "data_tbl")
                if (!is.data.frame(tables)) names(tables)
            }, error = function(error) NULL)
            workflowResultsPathProblem(paths, omic, design$group, comparisons = contrasts$contrasts, assays = assays)
        })
        id <- paste0("path_too_long_", omic)
        if (!is.null(problem)) {
            shiny::showNotification(problem, id = id, type = "warning", duration = NULL)
        } else if (shown) {
            shiny::removeNotification(id)
        }
        shown <<- !is.null(problem)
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
        shiny::p(if (nzchar(Sys.getenv("MSR_BUNDLE"))) "The log has the details: Help > Open the logs folder, newest r-*.log file."
            else "The R console has the details."))
}

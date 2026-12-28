# Project folders too long for Windows (long paths off: a path may have at most 259 characters), simulated on Linux by
# the length of the paths or by a mocked limit. Seen in the installed app, run 52242419097: (a) a 97-character folder lost
# every DA file; (b) a 189-character folder gave a dead page; (c) long group names fail below the warning's 60 characters.
library(testthat)

testthat::skip_if_not(workflowOwnerCapable(), "the saved-entity storage packages are required")

# A project folder of exactly `n` characters, and a session-shaped request folder in one omic's store.
longProject <- function(n, env = parent.frame()) {
    base <- normalizePath(withr::local_tempdir(.local_envir = env), winslash = "/")
    project <- file.path(base, strrep("p", n - nchar(base) - 1L))
    dir.create(project)
    project
}

longRequestDir <- function(project, omic) {
    file.path(project, "scripts", omic, ".dia-native-0123456789abcd", ".workflow-entities", ".workflow-export",
        paste0("wfx-", strrep("0", 32L)))
}

test_that("point 1: a worker's DA files of a 97-character project stay within 259 characters, inside the project", {
    project <- longProject(97L)
    longest <- c(proteomics = "d/da_proteins_groupKO-groupWT_long_annot.xlsx",
        lipidomics = "d/de_negmode_lipids_groupKO-groupWT_long_annot.xlsx",
        metabolomics = "d/de_negmode_metabolites_groupKO-groupWT_long_annot.xlsx",
        transcriptomics = "g/NumSigDeMolecules/summary_barplot_groupKO-groupWT.png")
    for (omic in names(longest)) {
        publication <- workflowRequestPublication(longRequestDir(project, omic), "omics-publication")
        expect_lte(nchar(file.path(publication$path, longest[[omic]])), 259L, label = omic)
        expect_true(startsWith(publication$path, paste0(project, "/scripts/", omic, "/")), info = omic)
    }
})

test_that("point 1: a publication left pending under an earlier folder is read where it is", {
    request <- longRequestDir(longProject(60L), "lipidomics")
    dir.create(file.path(request, "p"), recursive = TRUE)
    expect_identical(workflowRequestPublication(request, "omics-publication")$path, file.path(request, "p"))
    dir.create(file.path(request, "omics-publication"))
    expect_identical(workflowRequestPublication(request, "omics-publication")$path, file.path(request, "omics-publication"))
    # Any other folder shape keeps its own `p`.
    plain <- withr::local_tempdir()
    expect_identical(workflowRequestPublication(plain, "omics-publication")$path, file.path(plain, "p"))
})

test_that("point 1: new request ids are short, and the 32-character ids of earlier releases are still accepted", {
    id <- workflowNewRequestId(1L)
    expect_match(id, "^wfx-[a-f0-9]{12}$")
    expect_match(id, WORKFLOW_REQUEST_ID_PATTERN)
    expect_match(paste0("wfx-", strrep("a", 32L)), WORKFLOW_REQUEST_ID_PATTERN)
    expect_no_match(paste0("wfx-", strrep("a", 20L)), WORKFLOW_REQUEST_ID_PATTERN)
})

test_that("point 1: after a lipid journey on the worker, no working path below the scripts folder passes 127 characters", {
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) {
            owner$job <- NULL
            list(status = status)
        }, .package = "MultiScholaR")
    fixture <- lipidDeclarationsOwner(withr::local_tempdir())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    suppressWarnings(suppressMessages(omicsWorkerJourney(fixture, lipidomicsDeclarationBinding,
        lipidDeclarationsRuvParameters())))
    files <- list.files(fixture$paths$source_dir, recursive = TRUE, all.files = TRUE)
    # The helper's request ids have 32 characters; the app's have 12 (the test above).
    files <- sub("wfx-([a-f0-9]{12})[a-f0-9]{20}", "wfx-\\1", files)
    entities <- files[grepl("/entities/", files, fixed = TRUE)]
    expect_true(length(entities) > 0L)
    # A saved entity is first staged as `.pending/<id>-<14>/`, 15 characters longer than its final path.
    expect_lte(max(nchar(entities)) + 1L + 15L, PATH_TAIL_STEPS)
    expect_lte(max(nchar(files)) + 1L, PATH_TAIL_STEPS)
})

test_that("point 3: the limit is found by writing, not guessed", {
    expect_identical(workflowPathLimit(function(length) length <= 259L), 259L)
    expect_identical(workflowPathLimit(function(length) TRUE), Inf)
    # A folder that takes nothing says nothing about long paths.
    expect_identical(workflowPathLimit(function(length) FALSE), Inf)
    skip_on_os("windows")
    expect_identical(workflowPathLimit(), Inf)
})

test_that("point 3: Experiment Setup refuses, warns or says nothing by the paths the app will write", {
    verdict <- function(n, omics, limit = 259L) setupProjectPathVerdict(strrep("a", n), omics, limit)
    expect_identical(verdict(58L, "lipidomics")$state, "ok")
    expect_identical(verdict(97L, "lipidomics")$state, "ok")
    expect_identical(verdict(125L, "lipidomics")$state, "warn")
    expect_identical(verdict(189L, "lipidomics")$state, "refuse")
    expect_identical(verdict(189L, c("proteomics", "lipidomics"))$state, "refuse")
    expect_match(verdict(189L, "lipidomics")$text, "189 characters", fixed = TRUE)
    expect_identical(verdict(189L, "lipidomics", Inf)$state, "ok")
})

test_that("point 3: long group names are reported when the design is saved", {
    paths <- list(base_dir = strrep("a", 100L))
    long <- c("KO_treated_24_hours_with_the_inhibitor", "WT_untreated_control_of_the_same_batch")
    expect_null(workflowResultsPathProblem(paths, "lipidomics", c("KO", "WT"), limit = 259L))
    problem <- workflowResultsPathProblem(paths, "lipidomics", long, limit = 259L)
    expect_match(problem, "use shorter group names", fixed = TRUE)
    expect_null(workflowResultsPathProblem(paths, "lipidomics", long, limit = Inf))
})

test_that("point 2: the reason comes before the file list, so that a cut error still carries it, for an assay's long name too", {
    long <- file.path(strrep("d", 250L), "de_averylongassayname_lipids_groupKO-groupWT_long_annot.xlsx")
    error <- tryCatch(checkWorkflowFigureFiles(long, "the files could not be copied", windows = TRUE, copied = FALSE),
        error = conditionMessage)
    error <- substr(cli::ansi_strip(error), 1L, 1024L)
    expect_match(error, "too[[:space:]]+long[[:space:]]+for[[:space:]]+Windows")
    project <- longProject(60L)
    paths <- list(base_dir = project, publication_graphs_dir = file.path(project, "graphs"))
    dir.create(paths$publication_graphs_dir)
    file.create(file.path(paths$publication_graphs_dir, ".multischolar_da_publication_pending"))
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    noteWorkflowDaUnsaved(paths, "lipidomics", c("KO", "WT"), error, notify = function(...) NULL)
    refusal <- tryCatch(assertWorkflowDaPublicationComplete(paths), error = conditionMessage)
    expect_match(refusal, "too long for Windows", fixed = TRUE)
    expect_no_match(refusal, "Run the differential analysis again", fixed = TRUE)
})

test_that("point 3: the longest result file counts comparison names in lipids, metabolites, proteins and RNA", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        expect_identical(workflowPathNeed(100L, omic, 50L)$results - workflowPathNeed(100L, omic, 40L)$results, 10L, info = omic)
    }
    expect_gte(workflowPathNeed(0L, "lipidomics", 50L)$results,
        nchar("/scripts/lipidomics/.workflow-export/a-0123456789abcdef/previous/publication_graphs_dir/Heatmaps/negmode__heatmap.png") + 50L)
})

test_that("point 2: results that could not be saved are said, kept for Copy and the report, and the step is not done", {
    project <- longProject(150L)
    paths <- list(base_dir = project, publication_graphs_dir = file.path(project, "graphs"))
    dir.create(paths$publication_graphs_dir)
    file.create(file.path(paths$publication_graphs_dir, ".multischolar_da_publication_pending"))
    seen <- new.env()
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., duration = 5, id = NULL, type = "default") {
            seen$notes <- c(seen$notes, list(list(text = as.character(ui), duration = duration, id = id)))
        }, removeNotification = function(...) invisible(NULL), updateSelectInput = function(...) invisible(NULL),
        .package = "shiny")
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    tab <- new.env()
    workflow <- new.env()
    workflow$tab_status <- list()
    workflow$design_matrix <- data.frame(group = c("KO", "WT"))
    da <- list(status_key = "differential_analysis", tabs = list(), assays = "single")
    attr(tab, "da_run") <- shiny::reactiveValues()
    failed <- tryCatch(checkWorkflowFigureFiles(file.path(project, "d", "de_negmode_lipids_groupKO-groupWT_long_annot.xlsx"),
        "the files could not be copied", windows = TRUE, copied = FALSE), error = conditionMessage)
    da$name <- "lipidomics"
    suppressWarnings(completeOmicDaRun(list(significant_counts = list()), tab, workflow, NULL, paths, da,
        list(omic_type = "lipidomics", long_table = "long"), export = list(success = FALSE, message = failed)))
    expect_false(any(grepl("analysis complete", vapply(seen$notes, function(note) note$text, ""), ignore.case = TRUE)))
    status <- shiny::isolate(omicDaUnsavedStatus("Analysis Complete\n\nLCMS_Pos: 1", daRunState(tab)$unsaved))
    expect_no_match(status, "Analysis Complete", fixed = TRUE)
    expect_match(status, "de_negmode_lipids_groupKO-groupWT_long_annot.xlsx", fixed = TRUE)
    expect_false(identical(workflow$tab_status$differential_analysis, "complete"))
    lasting <- Filter(function(note) identical(note$id, "da_not_saved"), seen$notes)
    expect_length(lasting, 1L)
    expect_null(lasting[[1L]]$duration)
    expect_match(lasting[[1L]]$text, "NOT saved", fixed = TRUE)
    expect_match(lasting[[1L]]$text, "too long for Windows", fixed = TRUE)
    refusal <- tryCatch(assertWorkflowDaPublicationComplete(paths), error = conditionMessage)
    expect_match(refusal, "too long for Windows", fixed = TRUE)
    expect_no_match(refusal, "Run the differential analysis again", fixed = TRUE)
})

test_that("point 3: saving a design with names too long for the folder says so once, in a message that stays", {
    paths <- list(base_dir = strrep("a", 100L))
    seen <- new.env()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., duration = 5, id = NULL, type = "default") {
        seen$notes <- c(seen$notes, list(list(text = as.character(ui), duration = duration, id = id)))
    }, .package = "shiny")
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    bus <- shiny::reactiveValues(design_matrix = NULL)
    shiny::testServer(function(input, output, session) watchWorkflowDesignPaths(bus, "lipidomics", paths), {
        session$flushReact()
        expect_length(seen$notes, 0L)
        bus$design_matrix <- data.frame(group = c("KO_treated_24_hours_with_the_inhibitor",
            "WT_untreated_control_of_the_same_batch"))
        session$flushReact()
        expect_length(seen$notes, 1L)
        expect_null(seen$notes[[1L]]$duration)
        expect_identical(seen$notes[[1L]]$id, "path_too_long_lipidomics")
    })
})

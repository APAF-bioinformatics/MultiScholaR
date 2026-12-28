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
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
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
    failed <- tryCatch(checkWorkflowFigureFiles(file.path(project, strrep("d", 100L), "de_negmode_lipids_groupKO-groupWT_long_annot.xlsx"),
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

# A project with a pending DA publication.
pendingPaths <- function(project) {
    paths <- list(base_dir = project, publication_graphs_dir = file.path(project, "graphs"),
        source_dir = file.path(project, "scripts", "lipidomics"))
    dir.create(paths$publication_graphs_dir, showWarnings = FALSE)
    file.create(file.path(paths$publication_graphs_dir, ".multischolar_da_publication_pending"))
    paths
}

test_that("the application monitor accepts a new request id and stops nothing", {
    skip_if_not(file.exists("/proc/self/cgroup"), "Linux cgroups")
    directory <- withr::local_tempdir()
    id <- workflowNewRequestId(1L)
    writeWorkflowExecutionMessage(file.path(directory, "application-monitor-snapshot-request.rds"),
        list(schema = 1L, request_id = id))
    saveRDS(TRUE, file.path(directory, "application-monitor-done.rds"))
    group <- sub("^0::", "", readLines("/proc/self/cgroup", n = 1L))
    stopped <- character()
    testthat::local_mocked_bindings(
        readWorkflowExecutionRequest = function(arguments) list(scope = "application", directory = directory,
            config = list(control_group = group, slice = "msr.slice", policy = workflowExecutionPolicy(TRUE))),
        workflowMemoryCounter = function(...) 0, workflowHostAvailable = function() 64 * 1024^3,
        workflowSystemd = function(args, ...) stopped <<- c(stopped, args), .package = "MultiScholaR")
    workflowMonitorMain(c("request", "hash"))
    expect_null(readRDS(file.path(directory, "application-monitor-result.rds"))$reason)
    expect_length(stopped, 0L)
    expect_true(file.exists(file.path(directory, paste0("application-monitor-snapshot-", id, ".rds"))))
})

test_that("a new request id is one the store does not hold yet", {
    store <- withr::local_tempdir()
    dir.create(file.path(store, ".workflow-export", "wfx-aaaaaaaaaaaa"), recursive = TRUE)
    ids <- c("wfx-aaaaaaaaaaaa", "wfx-bbbbbbbbbbbb")
    drawn <- 0L
    expect_identical(workflowNewRequestId(1L, store, draw = function() ids[[drawn <<- drawn + 1L]]), "wfx-bbbbbbbbbbbb")
})

test_that("proteins: a run that cannot be saved is said above the earlier run's results, or with no results, and the step is open", {
    testthat::local_mocked_bindings(workflowPathLimit = function(...) Inf, .package = "MultiScholaR")
    logger::log_threshold(logger::FATAL)
    withr::defer(logger::log_threshold(logger::INFO))
    for (earlier in c(TRUE, FALSE)) {
        paths <- pendingPaths(longProject(60L))
        captured <- NULL
        testthat::local_mocked_bindings(installWorkflowManagedStep = function(session, input, workflow_data, operation,
            publication, ui, ...) {
            captured <<- ui
            list()
        }, .package = "MultiScholaR")
        shiny::testServer(function(input, output, session) {
            tab <- withDaRunState(shiny::reactiveValues(da_results_list = if (earlier) list(contrasts = data.frame(a = 1:2),
                parameters = list(formula = "~ 0 + group", qvalue = 0.05)), analysis_complete = earlier,
                contrasts_available = NULL, current_s4_object = 1))
            bus <- shiny::reactiveValues(design_matrix = data.frame(group = c("KO", "WT")), contrasts_tbl = NULL,
                state_update_trigger = NULL,
                tab_status = list(differential_expression = "complete", differential_abundance = "complete"))
            session$userData$workflow_omics_actions <- list(proteomics = list())
            da_server_run_analysis_handler(input, output, session, session$ns, tab, bus, paths, "proteomics")
            registerOmicDaPluginTextOutputs(output, tab, list(texts = list(status_waiting = "waiting")), NULL)
            session$userData$bus <- bus
        }, {
            session$flushReact()
            captured$failed(simpleError("the files could not be copied: missing or empty: 'da_proteins_x_long_annot.xlsx'"))
            session$flushReact()
            status <- output$da_status
            expect_match(status, "NOT saved", fixed = TRUE)
            expect_match(status, "da_proteins_x_long_annot.xlsx", fixed = TRUE)
            expect_no_match(status, "Analysis Complete", fixed = TRUE)
            expect_no_match(status, "available in all tabs", fixed = TRUE)
            expect_no_match(status, "too long for Windows", fixed = TRUE)
            expect_match(status, if (earlier) "The results shown are from the earlier analysis (formula ~ 0 + group"
                else "There are no results on this page.", fixed = TRUE)
            expect_identical(session$userData$bus$tab_status$differential_expression, "pending")
            expect_identical(session$userData$bus$tab_status$differential_abundance, "pending")
        })
    }
})

test_that("the not-saved text is cleared by a restart and by an omics session load", {
    tab <- withDaRunState(shiny::reactiveValues(da_results_list = list(1), analysis_complete = TRUE))
    setDaRunState(tab, "unsaved", "NOT saved")
    restartOmicDaState(tab)
    expect_null(shiny::isolate(daRunState(tab)$unsaved))
    setDaRunState(tab, "unsaved", "NOT saved")
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
        removeNotification = function(...) invisible(NULL), .package = "shiny")
    testthat::local_mocked_bindings(clearOmicDaResults = function(...) invisible(NULL),
        markSessionExported = function(...) invisible(NULL), showOmicDaLoadedDesign = function(...) invisible(NULL),
        omicDaForgetNotTested = function(...) invisible(NULL), .package = "MultiScholaR")
    loadOmicDaSession(NULL, new.env(), tab, list(), list(session_load = list(handler = function(...)
        list(status = "success"))), list())
    expect_null(shiny::isolate(daRunState(tab)$unsaved))
})

test_that("no limit found: nothing says the folder is too long, and paths are counted in characters", {
    project <- longProject(170L)
    long <- file.path(project, "scripts/lipidomics/.workflow-export/a-0123456789abcdef/f/da_output_dir",
        "de_LCMS_Positive_lipids_groupKO_treated-groupWT_control_long_annot.xlsx")
    testthat::local_mocked_bindings(workflowPathLimit = function(...) Inf, .package = "MultiScholaR")
    error <- tryCatch(checkWorkflowFigureFiles(long, "the files could not be copied", windows = TRUE, copied = FALSE),
        error = conditionMessage)
    expect_no_match(cli::ansi_strip(error), "too long for Windows", fixed = TRUE)
    text <- noteWorkflowDaUnsaved(pendingPaths(project), "lipidomics", c("KO", "WT"), error, notify = function(...) NULL)
    expect_no_match(text, "too long for Windows", fixed = TRUE)
    expect_match(text, "Saving failed", fixed = TRUE)
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    wide <- file.path("", strrep("\u7814", 120L), "de_long_annot.xlsx") # over 259 bytes, under 259 characters
    error <- tryCatch(checkWorkflowFigureFiles(wide, "copy failed", windows = TRUE, copied = FALSE), error = conditionMessage)
    expect_no_match(cli::ansi_strip(error), "too long for Windows", fixed = TRUE)
    # An export that names a file, none over the limit, in a folder whose longest results would not fit: the true reason.
    short <- "the files could not be copied: missing or empty: 'de_long_annot.xlsx'"
    text <- noteWorkflowDaUnsaved(pendingPaths(project), "lipidomics", c("KO", "WT"), short, notify = function(...) NULL)
    expect_no_match(text, "too long for Windows", fixed = TRUE)
})

test_that("after the project is moved, the refusal does not quote the old folder", {
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    old <- longProject(150L)
    noteWorkflowDaUnsaved(pendingPaths(old), "lipidomics", c("KO", "WT"), "worker_failed", notify = function(...) NULL)
    moved <- longProject(60L)
    paths <- pendingPaths(moved)
    file.copy(file.path(old, "graphs", ".multischolar_da_publication_pending"), paths$publication_graphs_dir, overwrite = TRUE)
    refusal <- tryCatch(assertWorkflowDaPublicationComplete(paths), error = conditionMessage)
    expect_no_match(refusal, old, fixed = TRUE)
    expect_match(refusal, "NOT saved", fixed = TRUE)
    expect_match(refusal, "run the differential analysis again", ignore.case = TRUE)
})

test_that("the design warning is withdrawn when the names fit, and counts the comparisons that will be tested", {
    events <- character()
    testthat::local_mocked_bindings(showNotification = function(...) events <<- c(events, "show"),
        removeNotification = function(...) events <<- c(events, "remove"), .package = "shiny")
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    long <- c(strrep("k", 40L), strrep("w", 40L))
    bus <- shiny::reactiveValues(design_matrix = NULL, contrasts_tbl = NULL)
    shiny::testServer(function(input, output, session) watchWorkflowDesignPaths(bus, "lipidomics",
        list(base_dir = strrep("a", 100L))), {
        session$flushReact()
        # Long group names that no comparison uses together: nothing to warn about.
        bus$contrasts_tbl <- data.frame(contrasts = "groupKO-groupWT")
        bus$design_matrix <- data.frame(group = c(long, "KO", "WT"))
        session$flushReact()
        expect_identical(events, character())
        bus$contrasts_tbl <- data.frame(contrasts = paste0("group", long[[1L]], "-group", long[[2L]]))
        session$flushReact()
        expect_identical(events, "show")
        bus$design_matrix <- data.frame(group = c("KO", "WT"))
        bus$contrasts_tbl <- data.frame(contrasts = "groupKO-groupWT")
        session$flushReact()
        expect_identical(events, c("show", "remove"))
    })
})

test_that("the worker's copies are removed once published, and never a pending one", {
    source <- withr::local_tempdir()
    requests <- file.path(source, ".dia-native-0123456789ab", ".workflow-entities", ".workflow-export")
    for (request in list(c("wfx-aaaaaaaaaaaa", "complete"), c("wfx-bbbbbbbbbbbb", "publication_pending"))) {
        dir.create(file.path(requests, request[[1L]]), recursive = TRUE)
        jsonlite::write_json(list(schema = "multischolar.workflow_action.v1", status = request[[2L]]),
            file.path(requests, request[[1L]], "journal.json"), auto_unbox = TRUE)
        dir.create(file.path(source, ".workflow-export", sub("wfx-", "p-", request[[1L]]), "d"), recursive = TRUE)
    }
    dir.create(file.path(source, ".workflow-export", "p-cccccccccccc")) # no request found: kept
    removePublishedWorkflowCopies(file.path(requests, "wfx-aaaaaaaaaaaa"))
    expect_setequal(list.files(file.path(source, ".workflow-export")), c("p-bbbbbbbbbbbb", "p-cccccccccccc"))
})

test_that("a project adopted in the app's longer folder gets the short copies and is counted", {
    project <- longProject(60L)
    request <- file.path(project, "scripts", "proteomics", ".dia-gui-adoption-0123456789abcd", ".workflow-entities",
        ".workflow-export", "wfx-aaaaaaaaaaaa")
    expect_match(workflowRequestPublication(request, "omics-publication")$path, "scripts/proteomics/.workflow-export/p-",
        fixed = TRUE)
    source <- file.path(project, "scripts", "proteomics")
    dir.create(file.path(source, ".dia-gui-adoption-0123456789abcd"), recursive = TRUE)
    plain <- workflowPathNeed(60L, "proteomics")
    adopted <- workflowPathNeed(60L, "proteomics", source_dir = source)
    expect_identical(adopted$open - plain$open, 6L)
    expect_identical(adopted$steps - plain$steps, 6L)
    expect_identical(adopted$results, plain$results)
})

test_that("the logs menu is named only in the desktop app", {
    notice <- function() as.character(omicStartFailedNotice("lipidomics", "x", list(base_dir = "/tmp/p"), limit = Inf))
    withr::local_envvar(MSR_BUNDLE = "")
    expect_no_match(notice(), "Open the logs folder", fixed = TRUE)
    withr::local_envvar(MSR_BUNDLE = "/bundle")
    expect_match(notice(), "Open the logs folder", fixed = TRUE)
})

# The installed app (run 52258813316): the notices around a publication that fails for the path advised pressing again.
pathError <- paste("cannot stage the worker's files x the longest of these paths is 261 characters: the project folder's",
    "path is too long for Windows with long paths disabled. x missing or empty: 'de_negmode_lipids_groupKO-groupWT_long_annot.xlsx'")

test_that("a step whose files failed for the path does not advise pressing again, and keeps the worker's account", {
    text <- workflowManagedFailureText(list(status = "publication_pending", error = pathError), NA_real_)
    expect_match(text, "will not help", fixed = TRUE)
    expect_match(text, "261 characters", fixed = TRUE)
    expect_no_match(text, "Press the button again", fixed = TRUE)
    expect_match(workflowManagedFailureText(list(status = "publication_pending", error = "disk full"), NA_real_),
        "Press the button again to write them", fixed = TRUE)
    report <- reportWorkflowOmicsDaExport(list(success = FALSE, message = text, detail = pathError),
        notify = function(...) NULL, logInfo = function(...) NULL, logWarn = function(...) NULL)
    expect_identical(report$detail, pathError)
})

test_that("a picture waiting behind a step that failed for the path does not advise pressing that step again", {
    runner <- list(displays = list(), failures = list(), step = list(pending = function() "x"), unwritable = TRUE)
    message <- workflowOmicsDisplay(runner, "k", "op", list())$message
    expect_match(message, "too long for Windows", fixed = TRUE)
    expect_no_match(message, "Press that step's button again", fixed = TRUE)
})

test_that("Save Workflow Arguments says a path failure in plain words", {
    error <- structure(class = c("workflow_figure_unwritten", "error", "condition"), list(message = pathError, call = NULL))
    text <- workflowSummarySaveFailureText(error)
    expect_match(text, "too long for Windows", fixed = TRUE)
    expect_no_match(text, "cannot stage", fixed = TRUE)
    other <- structure(class = c("workflow_figure_unwritten", "error", "condition"), list(message = "a file is locked", call = NULL))
    expect_match(workflowSummarySaveFailureText(other), "a file is locked", fixed = TRUE)
})

# The longest path of each route, from the files of finished projects (the gui-entry lanes' frozen records, which the live
# lanes are compared with; guiEntryExpectLane also checks its own run). A new longer name fails here.
test_that("the folder check counts every file of a finished project of each route, staged copies included", {
    records <- list.files(testthat::test_path("..", "testdata", "gui-entry"), pattern = "[.]json$", full.names = TRUE)
    expect_gte(length(records), 9L)
    for (record in records) {
        steps <- jsonlite::read_json(record, simplifyVector = FALSE)$steps
        files <- unique(unlist(lapply(steps, function(step) names(step$artifacts))))
        if (!length(files)) next
        lane <- sub("[.]json$", "", basename(record))
        omic <- guiEntryLane(lane)$omic_type
        expect_identical(guiEntryPathsNotCounted(files, omic), character(), info = lane)
    }
})

# The session archive's staged files are named by their SHA-256 (seen in the installed app at 239 characters in a
# 105-character folder); no finished project keeps them, so they are counted by name here.
test_that("the folder check counts the session archive's staged files, for every omic", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        staged <- paste0("/scripts/", omic, "/.workflow-export/native-export-0123456789ab/files/", strrep("a", 64L))
        expect_gte(workflowPathNeed(105L, omic)$fixed, 105L + nchar(staged))
    }
})

test_that("a DIA project whose quality-control figures cannot all be written is warned at set-up, not refused", {
    # Installed app: 105 characters stopped in Quality Control; 97 wrote its figures, and would not on a second Apply.
    for (chars in c(97L, 105L, 112L)) {
        expect_identical(setupProjectPathVerdict(strrep("a", chars), "proteomics", 259L)$state, "warn", info = chars)
    }
    expect_identical(setupProjectPathVerdict(strrep("a", 58L), "proteomics", 259L)$state, "ok")
    expect_identical(setupProjectPathVerdict(strrep("a", 97L), "lipidomics", 259L)$state, "ok")
})

test_that("pending outputs are blamed on the folder only after a path failure, not after any other", {
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    withr::defer(clearWorkflowPathFailure())
    manager <- structure(list(.context = list(export_pending = list(), experiment_paths = list(base_dir = strrep("a", 112L)),
        omic_type = "proteomics")), class = "DIAStateAdapter")
    testthat::local_mocked_bindings(usesDIAReferenceStates = function(manager) FALSE, .package = "MultiScholaR")
    refusal <- function() cli::ansi_strip(tryCatch(assertWorkflowExportReady(manager),
        saved_entity_outputs_pending = conditionMessage))
    # A long folder alone proves nothing: the step's own advice stays.
    clearWorkflowPathFailure()
    expect_match(refusal(), "retry export before dependent actions", fixed = TRUE)
    missing <- file.path(tempdir(), strrep("a", 100L), strrep("b", 100L), strrep("c", 80L))
    expect_error(checkWorkflowFigureFiles(missing, "not written", windows = TRUE), class = "workflow_figure_unwritten")
    over <- nchar(missing) - 259L
    expect_match(refusal(), sprintf("path is %d characters too long for Windows", over), fixed = TRUE)
    expect_no_match(refusal(), "retry", fixed = TRUE)
    # A short path that was not written is another fault; a new attempt forgets the earlier one.
    clearWorkflowPathFailure()
    expect_error(checkWorkflowFigureFiles(file.path(tempdir(), "no-such-file"), "not written", windows = TRUE),
        class = "workflow_figure_unwritten")
    expect_match(refusal(), "retry export", fixed = TRUE)
})

test_that("one character too many is said as 1 character", {
    expect_match(workflowPathFailureSentence(paste("the longest of these paths is 260 characters: the project folder's path",
        "is too long for Windows")), "by 1 character (", fixed = TRUE)
    project <- strrep("a", 260L - workflowPathNeed(0L, "lipidomics")$steps)
    expect_match(workflowResultsPathProblem(list(base_dir = project), "lipidomics", c("KO", "WT"), limit = 259L,
        figures = FALSE), "by 1 character:", fixed = TRUE)
})

# The proteomics quality-control names of each route's finished project; the text follows from these lengths.
test_that("each proteomics route's longest figure name gives the lengths at which its figures stop", {
    records <- list.files(testthat::test_path("..", "testdata", "gui-entry"), pattern = "^prot.*[.]json$", full.names = TRUE)
    expect_gte(length(records), 5L)
    longest <- vapply(records, function(record) {
        text <- paste(readLines(record, warn = FALSE), collapse = "\n")
        found <- regmatches(text, gregexpr('filtering_qc/<TIME>/[^"/]+', text))[[1L]]
        max(nchar(sub(".*/", "", found)))
    }, numeric(1))
    expect_identical(max(longest), nchar(PATH_QC_NAME) + 0)
    # The first run stops above 99 characters of project folder, a second Apply above 92.
    expect_identical(c(workflowPathNeed(99L, "proteomics")$first, workflowPathNeed(92L, "proteomics")$fixed), c(259L, 259L))
})

test_that("may be too long up to 99 characters, is too long from 100, and both say what stops and by how much", {
    text <- function(chars) workflowResultsPathProblem(list(base_dir = strrep("a", chars)), "proteomics", c("KO", "WT"),
        limit = 259L)
    expect_null(text(92L))
    for (chars in c(93L, 99L)) {
        expect_match(text(chars), sprintf("may be too long for Windows, by %s", workflowCharacters(chars - 92L)),
            fixed = TRUE, info = chars)
    }
    for (chars in c(100L, 112L)) {
        expect_match(text(chars), sprintf("is too long for Windows by %s", workflowCharacters(chars - 92L)), fixed = TRUE,
            info = chars)
    }
    for (chars in c(93L, 99L, 100L, 112L)) {
        expect_match(text(chars), "stops the analysis there", fixed = TRUE, info = chars)
        expect_match(text(chars), "Start the project in a shorter folder", fixed = TRUE, info = chars)
        expect_no_match(text(chars), "can still be saved", fixed = TRUE, info = chars)
    }
})

test_that("a second Apply that cannot keep the earlier figure records the path length as the cause", {
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, .package = "MultiScholaR")
    original <- checkWorkflowFigureFiles
    testthat::local_mocked_bindings(checkWorkflowFigureFiles = function(files, ..., windows) original(files, ..., windows = TRUE),
        checkWorkflowEntityStore = function(...) NULL, getDIAStateReference = function(manager) list(entity_id = "e1"),
        .package = "MultiScholaR")
    withr::defer(clearWorkflowPathFailure())
    root <- file.path(withr::local_tempdir(), strrep("p", 100L), strrep("q", 100L))
    dir.create(root, recursive = TRUE)
    root <- normalizePath(root, winslash = "/")
    staging <- workflowStagedRequest(root, "qvalue", "e1")
    paths <- workflowExportPaths(root, staging$request_id)
    names <- as.vector(outer(paste0("2_qval_filtered_", c("proteins_total", "proteins_per_run", "peptides_total",
        "peptides_per_protein", "peptides_per_run", "combined_plots")), c("png", "pdf"), paste, sep = "."))
    writeWorkflowExportJournal(paths, list(schema = "multischolar.dia_qc_publication.v1", status = "outputs_pending",
        request_id = staging$request_id, state_id = "e1", incarnation = "i1",
        files = stats::setNames(rep(list(list(sha256 = "new", bytes = 1)), length(names)), names)))
    dir.create(file.path(paths$request_dir, staging$staged), showWarnings = FALSE)
    for (name in names) {
        writeLines("new", file.path(paths$request_dir, staging$staged, name))
        writeLines("old", file.path(root, name))
    }
    journal <- jsonlite::read_json(file.path(paths$request_dir, "journal.json"))
    journal$files <- lapply(stats::setNames(names, names), function(name) list(
        sha256 = digest::digest(file = file.path(paths$request_dir, staging$staged, name), algo = "sha256"), bytes = 4))
    writeWorkflowExportJournal(paths, journal)
    # A plain file where the folder of earlier figures goes: the copy fails, as one too long does on Windows.
    writeLines("x", file.path(paths$request_dir, "previous"))
    manager <- list(.context = list(store = list(identity = list(incarnation = "i1"))))
    arguments <- list(step_name = "2_qval_filtered", omic_type = "proteomics", experiment_label = "a",
        progress_owner = shiny::reactiveValues(), project_dirs = list(proteomics_a = list(time_dir = root)))
    expect_error(suppressWarnings(publishDIAQvalueOutput(manager, list(stateReference = list(entity_id = "e1")),
        arguments, identity)), class = "workflow_figure_unwritten")
    expect_match(workflowPathPendingReason(), "too long for Windows", fixed = TRUE)
})

test_that("the comparison and assay names are counted as the file names will hold them", {
    groups <- c("group_A_treated", "group_B")
    expect_identical(workflowContrastChars(groups, comparisons = "group_A_treated-group_B"), 33)
    expect_identical(workflowContrastChars(groups, comparisons = "groupgroup_A_treated-groupgroup_B"), 33)
    expect_identical(workflowContrastChars(c("KO", "WT"), comparisons = "groupKO-groupWT"), 15)
    default <- workflowPathNeed(100L, "lipidomics", 30L)$results
    expect_identical(workflowPathNeed(100L, "lipidomics", 30L, assays = c("LCMS_Pos", "LCMS_Neg"))$results, default)
    expect_identical(workflowPathNeed(100L, "lipidomics", 30L, assays = c("LCMS_Neg", "SerumLipidsAssay"))$results,
        default + nchar("serumlipidsassay") - 7L)
})

test_that("Save Design counts the imported assay names", {
    seen <- new.env()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) seen$text <- ui, .package = "shiny")
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L,
        getWorkflowOmicsBusTables = function(...) stats::setNames(list(data.frame()), strrep("m", 60L)),
        .package = "MultiScholaR")
    bus <- shiny::reactiveValues(design_matrix = data.frame(group = c("KO", "WT")),
        contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
    shiny::testServer(function(input, output, session) watchWorkflowDesignPaths(bus, "lipidomics",
        list(base_dir = strrep("a", 90L))), {
        session$flushReact()
        expect_match(seen$text, "too long for Windows", fixed = TRUE)
    })
})

# Installed app (run 52271157498): Save Workflow Arguments retries the pending publication, and its first message was the
# worker's raw account, followed by advice to press the waiting step's button again.
test_that("a retried publication that fails for the path says so in plain words and advises no other press", {
    raw <- rlang::error_cnd(c("workflow_figure_unwritten", "saved_entity_outputs_pending"), message = paste(
        "cannot stage the worker's files: the longest of these paths is 268 characters: the project folder's path is too",
        "long for Windows with long paths disabled. Move the project or enable Windows long paths. missing or empty:",
        "'de_negmode_metabolites_groupKO-groupWT_long_annot.tsv'"))
    error <- workflowRetryFailureError(raw)
    expect_match(conditionMessage(error), "by 9 characters", fixed = TRUE)
    expect_match(conditionMessage(error), "will not help", fixed = TRUE)
    expect_no_match(conditionMessage(error), "cannot stage", fixed = TRUE)
    expect_s3_class(error, "workflow_figure_unwritten")
    saved <- workflowSummarySaveFailureText(error)
    expect_match(saved, "by 9 characters", fixed = TRUE)
    expect_match(saved, "de_negmode_metabolites_groupKO-groupWT_long_annot.tsv", fixed = TRUE)
    other <- simpleError("the disk is full")
    expect_identical(workflowRetryFailureError(other), other)
    expect_no_match(workflowDroppedText(unwritable = TRUE), "Press its button again", fixed = TRUE)
    expect_match(workflowDroppedText(unwritable = TRUE), "too long for Windows", fixed = TRUE)
    expect_match(workflowDroppedText(), "Press its button again", fixed = TRUE)
})

# The longest comparison-named file of each omic's first differential analysis as the installed app stages it (runs
# 52271157498 and 52258813316), for the groups KO_treated_24_hours and WT_untreated_control. A second run keeps the
# earlier file under previous/ instead of f/, 7 characters longer.
test_that("every omic says may be too long while only a second run fails, and is too long once the first does", {
    pair <- "groupKO_treated_24_hours-groupWT_untreated_control"
    versus <- "KO_treated_24_hours_vs_WT_untreated_control"
    staged <- function(omic, rest) paste0("scripts/", omic, "/.workflow-export/a-0123456789abcdef/f/", rest)
    first <- list(
        lipidomics = staged("lipidomics", paste0("publication_graphs_dir/Heatmaps/negmode_", pair, "_heatmap.png")),
        metabolomics = staged("metabolomics", paste0("da_output_dir/de_negmode_metabolites_", pair, "_long_annot.xlsx")),
        transcriptomics = staged("transcriptomics", paste0("publication_graphs_dir/NumSigDeMolecules/summary_barplot_",
            versus, ".png")),
        # Proteomics stops at its quality-control figures first, at any comparison name.
        proteomics = paste0(PATH_QC_FOLDER, "f/", PATH_QC_NAME))
    stops <- c(lipidomics = 100L, metabolomics = 97L, transcriptomics = 93L, proteomics = 100L)
    begins <- c(lipidomics = 93L, metabolomics = 90L, transcriptomics = 86L, proteomics = 93L)
    for (omic in names(first)) {
        # The first length at which a path of 260 characters is needed.
        expect_identical(260L - 1L - nchar(first[[omic]]), stops[[omic]], info = omic)
        text <- function(chars) workflowResultsPathProblem(list(base_dir = strrep("a", chars)), omic,
            c("KO_treated_24_hours", "WT_untreated_control"), limit = 259L, comparisons = pair)
        expect_null(text(begins[[omic]] - 1L), info = omic)
        for (chars in c(begins[[omic]], stops[[omic]] - 1L)) {
            expect_match(text(chars), "may be too long", fixed = TRUE, info = paste(omic, chars))
            expect_match(text(chars), "stops the analysis there", fixed = TRUE, info = paste(omic, chars))
        }
        expect_match(text(stops[[omic]]), "is too long", fixed = TRUE, info = omic)
    }
})

test_that("Save Workflow Arguments after a step stopped by the path length gives that reason, else its own refusal", {
    testthat::local_mocked_bindings(workflowPathLimit = function(...) 259L, usesDIAReferenceStates = function(manager) TRUE,
        withWorkflowStateScope = function(manager, fn) fn(), workflowDaTableState = function(manager) stop("no table"),
        getDIAStateReference = function(...) NULL, .package = "MultiScholaR")
    withr::defer(clearWorkflowPathFailure())
    manager <- list(workflow_type = "proteomics", current_state = "qvalue_filtered", .context = list())
    said <- function() workflowSummarySaveFailureText(tryCatch(assertProtSummaryHeadFinal(manager),
        omic_norm_correlation_input_stale = identity))
    clearWorkflowPathFailure()
    expect_match(said(), "No normalisation has been run", fixed = TRUE)
    workflowPathFailureSeen$longest <- 272L
    expect_match(said(), "by 13 characters", fixed = TRUE)
    expect_match(said(), "will not help", fixed = TRUE)
    expect_no_match(said(), "No normalisation has been run", fixed = TRUE)
    expect_no_match(said(), "press this button again", fixed = TRUE)
})

test_that("may be too long names what a second run is for a quality-control step", {
    text <- workflowResultsPathProblem(list(base_dir = strrep("a", 95L)), "proteomics", c("KO", "WT"), limit = 259L)
    expect_match(text, "undone and applied again", fixed = TRUE)
})

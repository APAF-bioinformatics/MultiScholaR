# KIT-445 browser reproduction (base and head), items 4(a), 4(b), 4(c), 7 and 8, on the KIT-392 precedent
# (docs/qa/workflow-execution/kit/kit-392/browser-selection.R): a phase 0 that proves the instrument sees the state it
# reports, predictions written before any value is read, one value row per probe, and an error (never a skipped
# value) when the instrument fails.
#
# Part H: a harness app (the installed package's Sample Matching module with nothing imported, plus two control
#   outputs) for 4(b). Part T: the app driven through the 12-sample transcriptomics journey with the KIT-097 helpers
#   (tests/testthat/helper-e2e-browser.R, run_app in process, shiny.testmode), probing item 7 (design builder), 4(c)
#   (the DE tab), item 8 (the first Run click) and 4(a) (the Summary tab).
#
# Session mode: both parts run the application in process (no managed worker), as the Figure 1 session did
# (`shiny::runApp(MultiScholaR::run_app())`).
#
# Usage (package root, on a runner, NOT_CRAN=true, shinytest2 installed): Rscript <this file> <out dir> <base|head>

k445Args <- commandArgs(trailingOnly = TRUE)
k445Out <- if (length(k445Args) >= 1L) k445Args[[1L]] else "kit445-browser"
k445Gate <- if (length(k445Args) >= 2L) k445Args[[2L]] else "base"
if (!k445Gate %in% c("base", "head")) stop("the gate is base or head, not ", k445Gate)
dir.create(k445Out, recursive = TRUE, showWarnings = FALSE)
k445Out <- normalizePath(k445Out)
options(warn = 1, chromote.timeout = 60)

# ---------------------------------------------------------------------------------------------------------------------
# PREDICTIONS (written before any value is read; regular expressions on the observed value). Reading of base
# bc4ecf7d4..2df3641f9 and the plan audit (K445P-05, -06, -07): an output with no renderer stays "initial" and keeps
# Shiny's `recalculating` class (shiny >= 1.9, NEWS #4039); a `req()` stop is a finished computation and does not.
#  4(a) export_state_status and copy_status are assigned only in their button handlers: recalculating on base, idle on head.
#  4(b) view_table and sample_table end in req(): the audit predicts idle on both gates (not reproduced, no code).
#  4(c) not located; predicted: at least one visible output of the DE tab stays recalculating before any run on base.
#  7    after a successful Assign the factor-1 select keeps the level on base and is empty on head.
#  8    one click on Run DA reaches the server once, shows the running notice and the DA completes; the plan expects
#       that the first click is NOT lost (no code path drops it). If this holds, item 8 does not reproduce here.
# ---------------------------------------------------------------------------------------------------------------------
k445P <- function(key, gate, predicted, pattern) data.frame(key = key, gate = gate, predicted = predicted,
    pattern = pattern, stringsAsFactors = FALSE)
k445Predictions <- rbind(
    k445P("p0.chrome", "both", "a Chrome binary is found", "."),
    k445P("p0h.answered", "both", "the harness app answers HTTP 200", "^TRUE$"),
    k445P("p0h.attached", "both", "AppDriver attaches to the harness", "^TRUE$"),
    k445P("p0h.control_never", "both", "an output with no renderer shows as recalculating (the instrument sees the class)", "^recalculating$"),
    k445P("p0h.control_rendered", "both", "a rendered output shows as idle", "^idle$"),
    k445P("p4b.view_table", "both", "4(b): view_table idle after load with nothing imported", "^idle$"),
    k445P("p4b.sample_table", "both", "4(b): sample_table idle after load with nothing imported", "^idle$"),
    k445P("p0t.attached", "both", "the transcriptomics journey app attaches", "^TRUE$"),
    k445P("p7.acted", "both", "Assign Metadata gave the runs a group", "."),
    k445P("p7.factor1_after_assign", "base", "7 base: the factor-1 select keeps the level", "^(RPMI|Sera)$"),
    k445P("p7.factor1_after_assign", "head", "7 head: the factor-1 select is empty", "^$"),
    k445P("p4c.de_recalculating_visible", "base", "4(c) base: a visible DE output stays recalculating before any run", "^(?!<none>$)"),
    k445P("p4c.de_recalculating_visible", "head", "4(c) head: no visible DE output stays recalculating", "^<none>$"),
    k445P("p8.clicks_input", "both", "8: the Run DA click reached the server once", "^1$"),
    k445P("p8.log_clicks", "both", "8: the app log shows the click once (or is not observable)", "^(1|<not observable>)$"),
    k445P("p8.notice", "both", "8: a running notice appeared", "."),
    k445P("p8.completed", "both", "8: the DA reached complete from that one click", "^TRUE$"),
    k445P("p4a.export_state_status", "base", "4(a) base: export_state_status recalculating before any click", "^recalculating$"),
    k445P("p4a.copy_status", "base", "4(a) base: copy_status recalculating before any click", "^recalculating$"),
    k445P("p4a.summary_recalculating_visible", "base", "4(a) base: both status boxes are visible and busy", "copy_status.*export_state_status|export_state_status.*copy_status"),
    # head: the boxes wait in a panel for their button's first click (the output's class may stay, so the visible set is read)
    k445P("p4a.summary_recalculating_visible", "head", "4(a) head: no busy box is visible before any click", "^<none>$"),
    k445P("p4a.export_state_status_after_click", "both", "4(a): the export status box has a value and is idle after the click", "^idle$"))
k445Predictions <- k445Predictions[k445Predictions$gate %in% c("both", k445Gate), ]

# ---------------------------------------------------------------------------------------------------------------------
k445Log <- function(...) cat(sprintf("[KIT-445 %s %s] %s\n", k445Gate, format(Sys.time(), "%H:%M:%S"),
    paste0(...)), file = stderr())
k445Rows <- new.env(parent = emptyenv())
k445Rows$rows <- list()
k445Text <- function(value) {
    if (is.null(value)) return("<NULL>")
    paste(as.character(unlist(value, use.names = FALSE)), collapse = ",")
}
k445Put <- function(key, value) {
    value <- k445Text(value)
    k445Rows$rows[[length(k445Rows$rows) + 1L]] <- data.frame(key = key, value = value, stringsAsFactors = FALSE)
    k445Log(key, " = ", substr(value, 1L, 400L))
    invisible(value)
}
k445Write <- function() {
    observed <- do.call(rbind, k445Rows$rows)
    if (is.null(observed)) observed <- data.frame(key = character(), value = character())
    utils::write.table(observed, file.path(k445Out, paste0(k445Gate, "-values.tsv")), sep = "\t", quote = FALSE,
        row.names = FALSE)
    compare <- k445Predictions
    compare$observed <- vapply(compare$key, function(key) {
        hit <- observed$value[observed$key == key]
        if (length(hit)) hit[[length(hit)]] else "<not observed>"
    }, "")
    compare$held <- ifelse(compare$observed == "<not observed>", NA,
        mapply(function(p, o) grepl(p, o, perl = TRUE), compare$pattern, compare$observed))
    utils::write.table(compare, file.path(k445Out, paste0(k445Gate, "-compare.tsv")), sep = "\t", quote = FALSE,
        row.names = FALSE)
    k445Log("written: ", sum(compare$held %in% TRUE), " held, ", sum(compare$held %in% FALSE), " not held, ",
        sum(is.na(compare$held)), " not observed")
}
utils::write.table(k445Predictions, file.path(k445Out, paste0(k445Gate, "-predictions.tsv")), sep = "\t",
    quote = FALSE, row.names = FALSE)
k445Rows$finished <- FALSE
k445Drivers <- list()
k445Finish <- function() {
    if (isTRUE(k445Rows$finished)) return(invisible(NULL))
    k445Rows$finished <- TRUE
    for (app in k445Drivers) tryCatch(app$stop(), error = function(e) NULL)
    proc <- get0("k445Proc", envir = globalenv())
    if (!is.null(proc)) tryCatch(proc$kill_tree(), error = function(e) tryCatch(proc$kill(), error = function(e) NULL))
    log <- get0("k445AppLog", envir = globalenv(), ifnotfound = "")
    lines <- if (nzchar(log) && file.exists(log)) readLines(log, warn = FALSE) else character()
    k445Put("harness_applog.lines", length(lines))
    k445Put("harness_applog.errors", sum(grepl("^Error", lines)))
    k445Write()
}
k445Instrument <- function(...) {
    message <- paste0(...)
    k445Put("instrument_failure", message)
    k445Finish()
    stop("KIT-445 instrument failure (no result): ", message, call. = FALSE)
}
options(error = function() {
    tryCatch(k445Finish(), error = function(e) NULL)
    q(save = "no", status = 1L)
})

k445Put("gate", k445Gate)
k445Put("package_version", as.character(utils::packageVersion("MultiScholaR")))
k445Put("package_sha", tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) "<unknown>"))
k445Put("shinytest2_version", as.character(utils::packageVersion("shinytest2")))
k445Put("chromote_version", as.character(utils::packageVersion("chromote")))
k445Put("shiny_version", as.character(utils::packageVersion("shiny")))
k445Put("mode", "in-process (no managed worker), as the Figure 1 session")

k445Chrome <- tryCatch(chromote::find_chrome(), error = function(e) NULL)
if (is.null(k445Chrome) || !any(nzchar(k445Chrome))) k445Instrument("no Chrome found by chromote::find_chrome()")
k445Put("p0.chrome", k445Chrome)

k445Until <- function(condition, seconds = 30) {
    deadline <- Sys.time() + seconds
    repeat {
        if (isTRUE(tryCatch(condition(), error = function(e) FALSE))) return(TRUE)
        if (Sys.time() > deadline) return(FALSE)
        Sys.sleep(0.25)
    }
}
# One output's state: absent, recalculating (Shiny's busy class) or idle.
k445StateJs <- function(id) sprintf(paste0("(function() { var el = document.getElementById(%s); if (!el) return 'absent';",
    " return el.classList.contains('recalculating') ? 'recalculating' : 'idle'; })()"), jsonlite::toJSON(id, auto_unbox = TRUE))
# Every output still recalculating that is on screen (offsetParent set), by id.
k445VisibleRecalcJs <- paste0("JSON.stringify(Array.from(document.querySelectorAll('.recalculating'))",
    ".filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.id; }).sort())")
k445RecalcVisible <- function(app) {
    ids <- jsonlite::fromJSON(app$get_js(k445VisibleRecalcJs))
    if (length(ids)) paste(ids, collapse = ",") else "<none>"
}

# ---------------------------------------------------------------------------------------------------------------------
# Part H: 4(b), the Sample Matching tables with nothing imported.
# ---------------------------------------------------------------------------------------------------------------------
k445AppDir <- tempfile("kit445-app-")
dir.create(k445AppDir, recursive = TRUE)
writeLines(c(
    "# KIT-445 harness: the installed package's Sample Matching module with nothing imported, and two control outputs.",
    "ui <- shiny::fluidPage(shiny::useBusyIndicators(), shiny::textOutput('never'), shiny::textOutput('rendered'),",
    "    MultiScholaR:::mod_integration_alignment_ui('b'))",
    "server <- function(input, output, session) {",
    "    output$rendered <- shiny::renderText('rendered')",
    "    workflow_data <- shiny::reactiveValues(integration_import = NULL, state_manager = NULL, integration_alignment = NULL)",
    "    MultiScholaR:::mod_integration_alignment_server('b', workflow_data, paths = list())",
    "}",
    "shiny::shinyApp(ui, server)"), file.path(k445AppDir, "app.R"))
file.copy(file.path(k445AppDir, "app.R"), file.path(k445Out, "harness-app.R"), overwrite = TRUE)
k445Port <- httpuv::randomPort()
k445AppLog <- file.path(k445Out, paste0(k445Gate, "-harness-app.log"))
k445Expr <- sprintf(paste0(".libPaths(c(%s)); options(warn = 1, shiny.testmode = TRUE); ",
    "shiny::runApp('%s', port = %d, launch.browser = FALSE)"),
    paste(sprintf("'%s'", .libPaths()), collapse = ", "), k445AppDir, k445Port)
k445Proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", k445Expr),
    stdout = k445AppLog, stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE)
k445Url <- sprintf("http://127.0.0.1:%d", k445Port)
k445Answered <- FALSE
for (i in seq_len(180L)) {
    if (!k445Proc$is_alive()) break
    k445Answered <- isTRUE(tryCatch(curl::curl_fetch_memory(k445Url,
        handle = curl::new_handle(timeout = 5))$status_code == 200L, error = function(e) FALSE))
    if (k445Answered) break
    Sys.sleep(1)
}
k445Put("p0h.answered", k445Answered)
if (!k445Answered) k445Instrument("the harness app did not answer HTTP 200 within 180 s (alive: ", k445Proc$is_alive(), ")")
attachError <- ""
refused <- function(e) {
    attachError <<- conditionMessage(e)
    NULL
}
k445H <- tryCatch(shinytest2::AppDriver$new(k445Url, load_timeout = 120000, timeout = 60000, width = 1440, height = 1100),
    error = refused, skip = refused)
if (is.null(k445H)) k445Instrument("AppDriver did not attach to the harness: ", attachError)
k445Drivers[[length(k445Drivers) + 1L]] <- k445H
k445Put("p0h.attached", TRUE)
k445H$wait_for_idle(duration = 1500, timeout = 60000)
Sys.sleep(5)
k445Put("p0h.control_never", k445H$get_js(k445StateJs("never")))
k445Put("p0h.control_rendered", k445H$get_js(k445StateJs("rendered")))
k445Put("p0h.busy_indicator_markup", isTRUE(k445H$get_js("document.documentElement.outerHTML.indexOf('busy') >= 0")))
if (!identical(k445H$get_js(k445StateJs("never")), "recalculating")) {
    k445Instrument("the control output without a renderer is not seen as recalculating: the instrument cannot see the class")
}
k445Put("p4b.view_table", k445H$get_js(k445StateJs("b-view_table")))
k445Put("p4b.sample_table", k445H$get_js(k445StateJs("b-sample_table")))
k445Put("p4b.visible_recalculating", k445RecalcVisible(k445H))
tryCatch(k445H$stop(), error = function(e) NULL)
tryCatch(k445Proc$kill_tree(), error = function(e) NULL)
k445Log("part H done")

# ---------------------------------------------------------------------------------------------------------------------
# Part T: the transcriptomics journey with the probes.
# ---------------------------------------------------------------------------------------------------------------------
source("tests/testthat/helper-e2e-browser.R", local = FALSE)
k445Timeout <- 300000L
k445Trx <- function(step, input) e2e_input_id("transcriptomics", step, input)
corpusEnv <- new.env(parent = globalenv())
sys.source("tools/profiling/kit_omics_corpus.R", corpusEnv)
k445CorpusDir <- tempfile("kit445-corpus-")
dir.create(k445CorpusDir, recursive = TRUE)
corpusEnv$writeKitTrxCorpus(k445CorpusDir, corpusEnv$kitOmicsRecipe("trx_screen", 3L))
k445Design <- utils::read.delim(file.path(k445CorpusDir, "design_matrix.tab"), stringsAsFactors = FALSE)
k445ProjectRoot <- file.path(tempdir(), paste0("k445-trx-", Sys.getpid()))
dir.create(k445ProjectRoot, recursive = TRUE, showWarnings = FALSE)
k445Case <- "KIT445-trx"
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(k445Out, "e2e-artifacts"))

# The journey app runs in its own process as in part H (shinytest2 could not serialise the helper's launch closure in
# the first attempt: a mechanics failure with no result), attached by URL.
k445JourneyDir <- tempfile("kit445-journey-")
dir.create(k445JourneyDir, recursive = TRUE)
writeLines(c(
    "options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = FALSE)",
    "MultiScholaR::run_app(test_mode = TRUE)"), file.path(k445JourneyDir, "app.R"))
k445JPort <- httpuv::randomPort()
k445JLog <- file.path(k445Out, paste0(k445Gate, "-journey-app.log"))
k445JExpr <- sprintf(paste0(".libPaths(c(%s)); options(warn = 1, shiny.testmode = TRUE); ",
    "shiny::runApp('%s', port = %d, launch.browser = FALSE)"),
    paste(sprintf("'%s'", .libPaths()), collapse = ", "), k445JourneyDir, k445JPort)
k445JProc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", k445JExpr),
    stdout = k445JLog, stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE)
k445JUrl <- sprintf("http://127.0.0.1:%d", k445JPort)
k445JAnswered <- FALSE
for (i in seq_len(240L)) {
    if (!k445JProc$is_alive()) break
    k445JAnswered <- isTRUE(tryCatch(curl::curl_fetch_memory(k445JUrl,
        handle = curl::new_handle(timeout = 5))$status_code == 200L, error = function(e) FALSE))
    if (k445JAnswered) break
    Sys.sleep(1)
}
if (!k445JAnswered) k445Instrument("the journey app did not answer HTTP 200 within 240 s (alive: ", k445JProc$is_alive(), ")")
k445T <- tryCatch(shinytest2::AppDriver$new(k445JUrl, name = e2e_sanitize_id(k445Case), timeout = 60000L,
    load_timeout = 180000L, width = 1440L, height = 1100L), error = refused, skip = refused)
if (is.null(k445T)) k445Instrument("the journey app did not attach: ", attachError)
k445Drivers[[length(k445Drivers) + 1L]] <- k445T
k445Put("p0t.attached", TRUE)
k445Js <- function(js) k445T$get_js(js)
# A bounded wait for Shiny's idle state that records whether it was reached (it may never be: a stuck busy output is
# what 4(a) and 4(c) look for; the first attempt waited 300 s and stopped here, a mechanics failure with no result).
k445Settle <- function(key) {
    reached <- tryCatch({ e2e_wait_for_idle(k445T, duration = 1500, timeout = 60000L); TRUE }, error = function(e) FALSE)
    k445Put(key, reached)
}
k445Opts <- function(id) k445Js(sprintf(paste0("(function() { var el = document.getElementById(%s); if (!el) return '';",
    " var v = el.selectize ? Object.keys(el.selectize.options) : Array.from(el.options).map(function(o) { return o.value; });",
    " return v.filter(function(x) { return x !== ''; }).sort().join(','); })()"), jsonlite::toJSON(id, auto_unbox = TRUE)))
k445Value <- function(id) k445Js(sprintf(paste0("(function() { var el = document.getElementById(%s); if (!el) return '<absent>';",
    " var v = el.selectize ? el.selectize.getValue() : el.value; return Array.isArray(v) ? v.join(',') : String(v); })()"),
    jsonlite::toJSON(id, auto_unbox = TRUE)))
k445Notes <- function() {
    notes <- e2e_collect_notifications(k445T)
    vapply(notes, function(item) item$text, "")
}

e2e_with_failure_artifacts(k445T, k445Case, {
    e2e_wait_for_selector(k445T, "tile-transcriptomics", timeout = 60000L)
    e2e_select_omics(k445T, "transcriptomics", timeout = 60000L)
    e2e_complete_project_setup(k445T, k445Case, k445ProjectRoot, timeout = 60000L)
    # import
    e2e_wait_for_selector(k445T, "trx-tab-import", timeout = k445Timeout)
    e2e_upload_file(k445T, k445Trx("import", "assay1_file_std"), file.path(k445CorpusDir, "counts.tsv"))
    e2e_wait_for_idle(k445T, timeout = k445Timeout)
    e2e_click_testid(k445T, "trx-import-process", timeout = k445Timeout)
    e2e_wait_for_step_status(k445T, "transcriptomics", "setup_import", "complete", timeout = k445Timeout)
    # design, with item 7's probe after each Assign
    builder <- function(input) k445Trx("design", paste0("builder-", input))
    groups <- c("RPMI", "Sera")
    e2e_switch_workflow_tab(k445T, "transcriptomics", "design", timeout = k445Timeout)
    e2e_wait_for_selector(k445T, "trx-tab-design", timeout = k445Timeout)
    e2e_set_input_and_idle(k445T, builder("main_tabs"), "Factors", timeout = k445Timeout)
    for (group in groups) {
        e2e_set_input_and_idle(k445T, builder("new_factor"), group, timeout = k445Timeout)
        e2e_click_input_id(k445T, builder("add_factor"), timeout = k445Timeout)
    }
    e2e_set_input_and_idle(k445T, builder("main_tabs"), "Assign Metadata", timeout = k445Timeout)
    available <- e2e_selectize_option_values(k445T, builder("selected_runs"), timeout = k445Timeout)
    for (group in groups) {
        e2e_set_selectize_values(k445T, builder("selected_runs"),
            e2e_match_available_values(k445Design$Run[k445Design$group == group], available), timeout = k445Timeout)
        e2e_wait_for_input_id(k445T, builder("replicate_start"), timeout = k445Timeout)
        e2e_set_selectize_values(k445T, builder("factor1_select"), group, timeout = k445Timeout, multiple = FALSE)
        k445Put(paste0("p7.factor1_before_assign.", group), k445Value(builder("factor1_select")))
        e2e_click_input_id(k445T, builder("assign_metadata"), timeout = k445Timeout)
        Sys.sleep(2)
        e2e_wait_for_idle(k445T, timeout = k445Timeout)
        k445Put(paste0("p7.acted.", group), k445Opts(builder("contrast_group1")))
        k445Put(paste0("p7.factor1_after_assign.", group), k445Value(builder("factor1_select")))
        if (identical(group, groups[[1L]])) {
            k445Put("p7.acted", k445Opts(builder("contrast_group1")))
            k445Put("p7.factor1_after_assign", k445Value(builder("factor1_select")))
        }
    }
    e2e_set_input_and_idle(k445T, builder("main_tabs"), "Contrasts", timeout = k445Timeout)
    e2e_set_selectize_values(k445T, builder("contrast_group1"), "Sera", timeout = k445Timeout, multiple = FALSE)
    e2e_set_selectize_values(k445T, builder("contrast_group2"), "RPMI", timeout = k445Timeout, multiple = FALSE)
    e2e_click_input_id(k445T, builder("add_contrast"), timeout = k445Timeout)
    e2e_click_input_id(k445T, builder("save_results"), timeout = k445Timeout)
    e2e_wait_for_step_status(k445T, "transcriptomics", "design_matrix", "complete", timeout = k445Timeout)
    # QC and normalisation as the KIT-097 journey
    e2e_switch_workflow_tab(k445T, "transcriptomics", "qc", timeout = k445Timeout)
    e2e_wait_for_selector(k445T, "trx-tab-qc", timeout = k445Timeout)
    e2e_click_testid(k445T, "trx-qc-apply-filter", timeout = k445Timeout)
    e2e_wait_for_r6_state(k445T, "transcriptomics", "trx_expression_filtered", timeout = k445Timeout)
    e2e_set_input_and_idle(k445T, k445Trx("qc", "trx_qc_tabs"), "Finalize QC", timeout = k445Timeout)
    e2e_click_input_id(k445T, k445Trx("qc", "s4_finalize-finalize_qc"), timeout = k445Timeout)
    e2e_wait_for_step_status(k445T, "transcriptomics", "quality_control", "complete", timeout = k445Timeout)
    e2e_switch_workflow_tab(k445T, "transcriptomics", "norm", timeout = k445Timeout)
    e2e_click_testid(k445T, "trx-norm-run", timeout = k445Timeout)
    e2e_wait_for_step_status(k445T, "transcriptomics", "normalization", "complete", timeout = k445Timeout)
    # 4(c): the DE tab before any run, after idle
    e2e_switch_workflow_tab(k445T, "transcriptomics", "de", timeout = k445Timeout)
    e2e_wait_for_selector(k445T, "trx-da-run", timeout = k445Timeout)
    k445Settle("p4c.idle_reached")
    Sys.sleep(5)
    k445Put("p4c.de_recalculating_visible", k445RecalcVisible(k445T))
    k445Put("p4c.de_recalculating_all", k445Js("JSON.stringify(Array.from(document.querySelectorAll('.recalculating')).map(function(e) { return e.id; }).sort())"))
    # 8: one click on Run DA, counted at the browser, the input and the app log
    runId <- k445Js("document.querySelector('[data-testid=\"trx-da-run\"]').id")
    k445Put("p8.button_id", runId)
    logsBefore <- tryCatch(nrow(k445T$get_logs()), error = function(e) NA_integer_)
    started <- Sys.time()
    k445T$click(selector = e2e_selector("trx-da-run"))
    seen <- character()
    for (i in seq_len(24L)) {
        seen <- union(seen, k445Notes())
        Sys.sleep(0.5)
    }
    k445Until(function() isTRUE(k445T$get_value(input = runId) >= 1), 20)
    k445Put("p8.clicks_input", tryCatch(k445T$get_value(input = runId), error = function(e) "<not readable>"))
    e2e_wait_for_step_status(k445T, "transcriptomics", "differential_analysis", "complete", timeout = k445Timeout)
    k445Put("p8.completed", TRUE)
    k445Put("p8.seconds", round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1))
    logs <- tryCatch(k445T$get_logs(), error = function(e) NULL)
    k445Put("p8.log_clicks", if (is.null(logs)) "<not observable>" else {
        n <- sum(grepl("RUN DA ANALYSIS BUTTON CLICKED", logs$message, fixed = TRUE))
        if (n == 0L) "<not observable>" else n
    })
    k445Put("p8.log_rows_before", logsBefore)
    k445Put("p8.notice", paste(union(seen, k445Notes()), collapse = " || "))
    k445Put("p4c.de_recalculating_after_run", k445RecalcVisible(k445T))
    # 4(a): the Summary tab before any click on its buttons
    e2e_switch_workflow_tab(k445T, "transcriptomics", "summary", timeout = k445Timeout)
    e2e_wait_for_selector(k445T, "trx-tab-summary", timeout = k445Timeout)
    k445Settle("p4a.idle_reached")
    Sys.sleep(5)
    k445Put("p4a.export_state_status", k445Js(k445StateJs(k445Trx("summary", "export_state_status"))))
    k445Put("p4a.copy_status", k445Js(k445StateJs(k445Trx("summary", "copy_status"))))
    k445Put("p4a.summary_recalculating_visible", k445RecalcVisible(k445T))
    # lifecycle: after the export click the status output has a value and is idle
    e2e_click_testid(k445T, "trx-summary-export-state", timeout = k445Timeout)
    Sys.sleep(5)
    k445Put("p4a.export_state_status_after_click", k445Js(k445StateJs(k445Trx("summary", "export_state_status"))))
})
k445Log("part T done")
k445Finish()

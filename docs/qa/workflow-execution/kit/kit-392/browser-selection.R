# KIT-392 browser check (base and head): what the design builder's "Select Samples" box (selected_runs) shows after
# 'Assign' on the Assign Metadata tab, in a real browser. Built on KIT-256's G0/GB script
# (docs/qa/workflow-execution/kit/kit-256/browser-selection.R): the same launch (a plain `Rscript --vanilla` app process
# at warn = 1 with shiny.testmode, HTTP 200 awaited, shinytest2::AppDriver attached by URL), the same phase 0 and
# the same rule that every counted click is checked to have acted. One omic (lipidomics); every omic uses this server.
#
# Phase 0 (lifecycle): Chrome is found (else an error, never a skip), the app answers, the driver attaches, the app's
# exported warn is below 2, the box offers S1 to S6 and T7. Any failure there is an instrument defect: the script stops
# with an error and no value is recorded as a result.
#
# Usage (package root, on a runner, NOT_CRAN=true, shinytest2 installed): Rscript <this file> <out dir> <base|head>

k392Args <- commandArgs(trailingOnly = TRUE)
k392Out <- if (length(k392Args) >= 1L) k392Args[[1L]] else "kit392-browser"
k392Gate <- if (length(k392Args) >= 2L) k392Args[[2L]] else "base"
if (!k392Gate %in% c("base", "head")) stop("the gate is base or head, not ", k392Gate)
dir.create(k392Out, recursive = TRUE, showWarnings = FALSE)
k392Out <- normalizePath(k392Out)
options(warn = 1, chromote.timeout = 60)

# ---------------------------------------------------------------------------------------------------------------------
# PREDICTIONS (written before any value is read; regular expressions applied to the observed value).
# By reading at head 1e171b45 and base ac1639f6 (R/mod_omic_design_builder.R: the selection observer re-sends the kept
# selection after every design change; the head flag `selected_runs_clear` and a direct clear empty it after a successful
# Assign). Plan: runs S1 to S6 and T7; factor A.
#  1. After an Assign (S1, S2, S3), the box is empty on head and keeps S1, S2, S3 on base.
#  2. A second, identical Assign (S1, S2, S3 again; the design is unchanged) also leaves the box empty on head; base keeps it.
#  3. A refused Assign (S4 and T7, "take numbers from names" ticked) keeps the box on both sides.
#  4. Assign batch (S4, S5) keeps the box on both sides.
#  5. After an Assign, select S4, S5 and rename S6: the selection stays on both sides.
#  6. The "Starting replicate number" box is gone after an Assign on head (the box is empty) and present on base; it is
#     present again once runs are selected on both sides.
# ---------------------------------------------------------------------------------------------------------------------
k392P <- function(key, gate, predicted, pattern) data.frame(key = key, gate = gate, predicted = predicted,
    pattern = pattern, stringsAsFactors = FALSE)
k392Predictions <- rbind(
    k392P("p0.chrome", "both", "a Chrome binary is found", "."),
    k392P("p0.answered", "both", "the app process answers HTTP 200", "^TRUE$"),
    k392P("p0.attached", "both", "AppDriver attaches by URL", "^TRUE$"),
    k392P("p0.app_warn", "both", "the app process runs below warn 2 (set to 1)", "^[01]$"),
    k392P("p0.options", "both", "the box offers S1 to S6 and T7", "^S1,S2,S3,S4,S5,S6,T7$"),
    k392P("step1.groups", "both", "Assign Metadata gave the runs a group", "."),
    k392P("pred6.start_before", "both", "the starting replicate box is shown while S1 to S3 are selected", "^TRUE$"),
    k392P("pred1.acted", "both", "the design table changed after Assign", "^TRUE$"),
    k392P("pred1.box", "base", "base: the box keeps S1, S2, S3", '^\\["S1","S2","S3"\\]$'),
    k392P("pred1.box", "head", "head: the box is empty", "^\\[\\]$"),
    k392P("pred1.options", "both", "assigned runs stay in the list", "^S1,S2,S3,S4,S5,S6,T7$"),
    k392P("pred6.start_after_assign", "base", "base: the starting replicate box is still shown", "^TRUE$"),
    k392P("pred6.start_after_assign", "head", "head: the starting replicate box is gone", "^FALSE$"),
    k392P("pred2.set", "both", "S1, S2, S3 set again", '^\\["S1","S2","S3"\\]$'),
    k392P("pred2.clicked", "both", "the second Assign click was received by the server", "^TRUE$"),
    k392P("pred2.design_unchanged", "both", "the second Assign left the design table as it was", "^TRUE$"),
    k392P("pred2.box", "base", "base: the box keeps S1, S2, S3", '^\\["S1","S2","S3"\\]$'),
    k392P("pred2.box", "head", "head: the box is empty", "^\\[\\]$"),
    k392P("pred6.start_after_select", "both", "the starting replicate box is shown again once runs are selected", "^TRUE$"),
    k392P("pred5.set", "both", "S4, S5 selected before the rename", '^\\["S4","S5"\\]$'),
    k392P("pred5.acted", "both", "the rename took effect (S6b offered)", "^TRUE$"),
    k392P("pred5.box", "both", "the selection stays after the rename", '^\\["S4","S5"\\]$'),
    k392P("pred4.acted", "both", "the batch notification appears", "Batch assigned to 2"),
    k392P("pred4.box", "both", "Assign batch keeps the box", '^\\["S4","S5"\\]$'),
    k392P("pred3.set", "both", "S4, T7 set before the refused click", '^\\["S4","T7"\\]$'),
    k392P("pred3.acted", "both", "the refusal notification appears", "were not assigned"),
    k392P("pred3.design_unchanged", "both", "the refused Assign left the design table as it was", "^TRUE$"),
    k392P("pred3.box", "both", "a refused Assign keeps the box", '^\\["S4","T7"\\]$'))
k392Predictions <- k392Predictions[k392Predictions$gate %in% c("both", k392Gate), ]

# ---------------------------------------------------------------------------------------------------------------------
k392Log <- function(...) cat(sprintf("[KIT-392 %s %s] %s\n", k392Gate, format(Sys.time(), "%H:%M:%S"),
    paste0(...)), file = stderr())
k392Rows <- new.env(parent = emptyenv())
k392Rows$rows <- list()
k392Text <- function(value) {
    if (is.null(value)) return("<NULL>")
    paste(as.character(unlist(value, use.names = FALSE)), collapse = ",")
}
k392Put <- function(key, value) {
    value <- k392Text(value)
    k392Rows$rows[[length(k392Rows$rows) + 1L]] <- data.frame(key = key, value = value, stringsAsFactors = FALSE)
    k392Log(key, " = ", substr(value, 1L, 400L))
    invisible(value)
}
k392Write <- function() {
    observed <- do.call(rbind, k392Rows$rows)
    if (is.null(observed)) observed <- data.frame(key = character(), value = character())
    utils::write.table(observed, file.path(k392Out, paste0(k392Gate, "-values.tsv")), sep = "\t", quote = FALSE,
        row.names = FALSE)
    compare <- k392Predictions
    compare$observed <- vapply(compare$key, function(key) {
        hit <- observed$value[observed$key == key]
        if (length(hit)) hit[[length(hit)]] else "<not observed>"
    }, "")
    compare$held <- ifelse(compare$observed == "<not observed>", NA,
        mapply(function(p, o) grepl(p, o, perl = TRUE), compare$pattern, compare$observed))
    utils::write.table(compare, file.path(k392Out, paste0(k392Gate, "-compare.tsv")), sep = "\t", quote = FALSE,
        row.names = FALSE)
    k392Log("written: ", sum(compare$held %in% TRUE), " held, ", sum(compare$held %in% FALSE), " not held, ",
        sum(is.na(compare$held)), " not observed")
}
utils::write.table(k392Predictions, file.path(k392Out, paste0(k392Gate, "-predictions.tsv")), sep = "\t",
    quote = FALSE, row.names = FALSE)
k392Rows$finished <- FALSE
k392Finish <- function() {
    if (isTRUE(k392Rows$finished)) return(invisible(NULL))
    k392Rows$finished <- TRUE
    for (app in get0("k392Drivers", envir = globalenv(), ifnotfound = list())) {
        tryCatch(app$stop(), error = function(e) NULL)
    }
    proc <- get0("k392Proc", envir = globalenv())
    if (!is.null(proc)) tryCatch(proc$kill_tree(), error = function(e) tryCatch(proc$kill(), error = function(e) NULL))
    log <- get0("k392AppLog", envir = globalenv(), ifnotfound = "")
    lines <- if (nzchar(log) && file.exists(log)) readLines(log, warn = FALSE) else character()
    k392Put("applog.lines", length(lines))
    k392Put("applog.warnings", sum(grepl("^Warning", lines)))
    k392Put("applog.errors", sum(grepl("^Error", lines)))
    k392Write()
}
k392Instrument <- function(...) {
    message <- paste0(...)
    k392Put("instrument_failure", message)
    k392Finish()
    stop("KIT-392 instrument failure (no result): ", message, call. = FALSE)
}
options(error = function() {
    tryCatch(k392Finish(), error = function(e) NULL)
    q(save = "no", status = 1L)
})

k392Put("gate", k392Gate)
k392Put("package_version", as.character(utils::packageVersion("MultiScholaR")))
k392Put("package_sha", tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) "<unknown>"))
k392Put("shinytest2_version", as.character(utils::packageVersion("shinytest2")))
k392Put("chromote_version", as.character(utils::packageVersion("chromote")))
k392Put("shiny_version", as.character(utils::packageVersion("shiny")))

# ---------------------------------------------------------------------------------------------------------------------
# Phase 0: Chrome, the app process, the driver, the app's warn level, the box's options.
# ---------------------------------------------------------------------------------------------------------------------
k392Chrome <- tryCatch(chromote::find_chrome(), error = function(e) NULL)
cat("chromote::find_chrome(): ", if (is.null(k392Chrome)) "<none>" else k392Chrome, "\n", sep = "")
if (is.null(k392Chrome) || !any(nzchar(k392Chrome))) k392Instrument("no Chrome found by chromote::find_chrome()")
k392Put("p0.chrome", k392Chrome)

k392AppDir <- file.path(tempfile("kit392-app-"))
dir.create(k392AppDir, recursive = TRUE)
writeLines(c(
    "# KIT-392 harness app: the installed package's lipid design builder over a 7-run table.",
    "runs <- c(paste0('S', 1:6), 'T7')",
    "values <- as.data.frame(matrix(seq_len(14), nrow = 2L, dimnames = list(NULL, runs)))",
    "assays <- list(LCMS_Pos = cbind(data.frame(LipidName = c('L1', 'L2'), LipidClass = 'PC'), values))",
    "mapping <- list(lipid_id_col = 'LipidName', annotation_col = 'LipidClass', sample_columns = runs,",
    "    is_pattern = NA_character_)",
    "ui <- shiny::fluidPage(MultiScholaR::mod_lipid_design_builder_ui('b'))",
    "server <- function(input, output, session) {",
    "    result <- MultiScholaR::mod_lipid_design_builder_server('b', data_tbl = function() assays,",
    "        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = '~ 0 + group'))),",
    "        column_mapping = shiny::reactive(mapping))",
    "    shiny::exportTestValues(warn = getOption('warn'))",
    "}",
    "shiny::shinyApp(ui, server)"), file.path(k392AppDir, "app.R"))
file.copy(file.path(k392AppDir, "app.R"), file.path(k392Out, "harness-app.R"), overwrite = TRUE)

k392Port <- httpuv::randomPort()
k392AppLog <- file.path(k392Out, paste0(k392Gate, "-app.log"))
k392Expr <- sprintf(paste0(".libPaths(c(%s)); options(warn = 1, shiny.testmode = TRUE); ",
    "shiny::runApp('%s', port = %d, launch.browser = FALSE)"),
    paste(sprintf("'%s'", .libPaths()), collapse = ", "), k392AppDir, k392Port)
k392Proc <- processx::process$new(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", k392Expr),
    stdout = k392AppLog, stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE)
k392Url <- sprintf("http://127.0.0.1:%d", k392Port)
k392Drivers <- list()

k392Answered <- FALSE
for (i in seq_len(180L)) {
    if (!k392Proc$is_alive()) break
    k392Answered <- isTRUE(tryCatch(curl::curl_fetch_memory(k392Url,
        handle = curl::new_handle(timeout = 5))$status_code == 200L, error = function(e) FALSE))
    if (k392Answered) break
    Sys.sleep(1)
}
k392Put("p0.answered", k392Answered)
if (!k392Answered) {
    k392Instrument("the app did not answer HTTP 200 within 180 s (alive: ", k392Proc$is_alive(), ")")
}

k392Attach <- function() {
    attachError <- ""
    refused <- function(e) {
        attachError <<- conditionMessage(e)
        NULL
    }
    app <- tryCatch(shinytest2::AppDriver$new(k392Url, load_timeout = 120000, timeout = 60000, width = 1440,
        height = 1100), error = refused, skip = refused)
    if (is.null(app)) {
        k392Put("p0.attach_error", attachError)
        k392Instrument("AppDriver did not attach: ", attachError)
    }
    k392Drivers[[length(k392Drivers) + 1L]] <<- app
    # A notification recorder: every Shiny notification element added to the page, kept; class and text are read later.
    app$run_js(paste0("window.k392NoteNodes = []; new MutationObserver(function(ms) { ms.forEach(function(m) {",
        "m.addedNodes.forEach(function(n) { if (n.classList && n.classList.contains('shiny-notification')) ",
        "window.k392NoteNodes.push(n); }); }); })",
        ".observe(document.body, {childList: true, subtree: true});"))
    app
}

k392Js <- function(app, js) app$get_js(js)
k392OptsJs <- function(id) sprintf(paste0("(function() { var el = document.getElementById('%s'); if (!el) return '';",
    " var v = el.selectize ? Object.keys(el.selectize.options) : Array.from(el.options).map(function(o) {",
    " return o.value; }); return v.filter(function(x) { return x !== ''; }).sort().join(','); })()"), id)
k392BoxJs <- "JSON.stringify(document.getElementById('b-selected_runs').selectize.getValue())"
k392TableJs <- paste0("(function() { var el = document.getElementById('b-data_table');",
    " return el ? el.textContent.replace(/\\s+/g, ' ').trim() : ''; })()")
k392StartJs <- "!!document.getElementById('b-replicate_start')"
k392NotesJs <- paste0("JSON.stringify((window.k392NoteNodes || []).map(function(n) {",
    " return n.className + ' :: ' + n.textContent.replace(/\\s+/g, ' ').trim(); }))")
k392Box <- function(app) k392Js(app, k392BoxJs)
k392Table <- function(app) k392Js(app, k392TableJs)
k392Start <- function(app) isTRUE(k392Js(app, k392StartJs))
k392Notes <- function(app) jsonlite::fromJSON(k392Js(app, k392NotesJs))
k392Idle <- function(app) app$wait_for_idle(duration = 750, timeout = 60000)
k392Set <- function(app, ...) {
    app$set_inputs(..., wait_ = FALSE)
    k392Idle(app)
}
k392Click <- function(app, id) {
    app$click(input = id, wait_ = FALSE)
    k392Idle(app)
}
k392Until <- function(condition, seconds = 30) {
    deadline <- Sys.time() + seconds
    repeat {
        if (isTRUE(tryCatch(condition(), error = function(e) FALSE))) return(TRUE)
        if (Sys.time() > deadline) return(FALSE)
        Sys.sleep(0.25)
    }
}
# The box holds exactly `runs` (waits up to 10 s; an instrument failure when it never does).
k392SetBox <- function(app, runs, label) {
    k392Set(app, `b-selected_runs` = runs)
    want <- as.character(jsonlite::toJSON(runs))
    k392Until(function() identical(k392Box(app), want), 10)
    if (!identical(k392Box(app), want)) k392Instrument(label, ": the box did not take ", k392Text(runs))
    k392Put(label, k392Box(app))
}

k392App <- k392Attach()
k392Put("p0.attached", TRUE)
k392Warn <- k392App$get_value(export = "warn")
k392Put("p0.app_warn", k392Warn)
if (!is.numeric(k392Warn) || length(k392Warn) != 1L || k392Warn >= 2) {
    k392Instrument("the app process's warn is not below 2: ", k392Text(k392Warn))
}
k392Want <- "S1,S2,S3,S4,S5,S6,T7"
k392Until(function() identical(k392Js(k392App, k392OptsJs("b-selected_runs")), k392Want), 60)
k392Put("p0.options", k392Js(k392App, k392OptsJs("b-selected_runs")))
if (!identical(k392Js(k392App, k392OptsJs("b-selected_runs")), k392Want)) {
    k392Instrument("the box does not offer S1 to S6 and T7")
}
k392Log("phase 0 passed")

# Step 1: factor A.
k392Set(k392App, `b-main_tabs` = "Factors")
k392Set(k392App, `b-new_factor` = "A")
k392Click(k392App, "b-add_factor")
if (!k392Until(function() grepl("(^|,)A(,|$)", k392Js(k392App, k392OptsJs("b-factor1_select"))))) {
    k392Instrument("step 1: factor A not offered after Add Factor")
}
k392Set(k392App, `b-main_tabs` = "Assign Metadata")

# Prediction 1 and 6: Assign S1, S2, S3 to A from 1.
k392Set(k392App, `b-selected_runs` = c("S1", "S2", "S3"))
if (!k392Until(function() k392Start(k392App))) k392Instrument("step 2: the starting replicate box did not render")
k392Put("pred6.start_before", k392Start(k392App))
k392Set(k392App, `b-factor1_select` = "A", `b-replicate_start` = 1)
k392Table1 <- k392Table(k392App)
k392Click(k392App, "b-assign_metadata")
k392Acted1 <- k392Until(function() !identical(k392Table(k392App), k392Table1))
k392Put("pred1.acted", k392Acted1)
if (!k392Acted1) k392Instrument("step 2: Assign had no effect on the design table")
k392Idle(k392App)
Sys.sleep(2)
k392Put("step1.groups", k392Js(k392App, k392OptsJs("b-contrast_group1")))
k392Put("pred1.box", k392Box(k392App))
k392Put("pred1.options", k392Js(k392App, k392OptsJs("b-selected_runs")))
k392Put("pred6.start_after_assign", k392Start(k392App))

# Prediction 2: the same Assign again (S1, S2, S3, factor A, start 1): the design is unchanged.
k392SetBox(k392App, c("S1", "S2", "S3"), "pred2.set")
k392Until(function() k392Start(k392App), 10)
k392Table2 <- k392Table(k392App)
k392Clicks2 <- k392App$get_value(input = "b-assign_metadata")
k392Click(k392App, "b-assign_metadata")
k392Clicked2 <- k392Until(function() isTRUE(k392App$get_value(input = "b-assign_metadata") > k392Clicks2), 10)
k392Put("pred2.clicked", k392Clicked2)
if (!k392Clicked2) k392Instrument("step 3: the second Assign click was not received")
k392Idle(k392App)
Sys.sleep(2)
k392Put("pred2.design_unchanged", identical(k392Table(k392App), k392Table2))
k392Put("pred2.box", k392Box(k392App))

# Prediction 6, second half and prediction 5: select S4, S5 (the starting replicate box returns), rename S6.
k392SetBox(k392App, c("S4", "S5"), "pred5.set")
k392Put("pred6.start_after_select", k392Until(function() k392Start(k392App), 10))
k392Set(k392App, `b-main_tabs` = "Rename Samples")
k392Set(k392App, `b-sample_to_rename` = "S6", `b-new_sample_name` = "S6b")
k392Click(k392App, "b-rename_sample")
k392Renamed <- k392Until(function() grepl("(^|,)S6b(,|$)", k392Js(k392App, k392OptsJs("b-selected_runs"))))
k392Put("pred5.acted", k392Renamed)
if (!k392Renamed) k392Instrument("step 5: the rename had no effect")
k392Idle(k392App)
Sys.sleep(2)
k392Put("pred5.box", k392Box(k392App))
k392Set(k392App, `b-main_tabs` = "Assign Metadata")

# Prediction 4: Assign batch to S4, S5.
k392Set(k392App, `b-batch_value` = "B1")
k392Notes4 <- length(k392Notes(k392App))
k392Click(k392App, "b-assign_batch")
k392Acted4 <- k392Until(function() length(k392Notes(k392App)) > k392Notes4)
k392Put("pred4.acted", if (k392Acted4) utils::tail(k392Notes(k392App), 1L) else "<no notification>")
if (!k392Acted4) k392Instrument("step 6: Assign batch showed no notification")
k392Idle(k392App)
Sys.sleep(2)
k392Put("pred4.box", k392Box(k392App))

# Prediction 3: S4 and T7 with 'take numbers from names' ticked: refused.
k392SetBox(k392App, c("S4", "T7"), "pred3.set")
k392Set(k392App, `b-replicate_from_names` = TRUE)
k392Table3 <- k392Table(k392App)
k392Notes3 <- length(k392Notes(k392App))
k392Click(k392App, "b-assign_metadata")
k392Acted3 <- k392Until(function() length(k392Notes(k392App)) > k392Notes3)
k392Put("pred3.acted", if (k392Acted3) utils::tail(k392Notes(k392App), 1L) else "<no notification>")
if (!k392Acted3) k392Instrument("step 7: the refused Assign showed no notification")
k392Idle(k392App)
Sys.sleep(2)
k392Put("pred3.design_unchanged", identical(k392Table(k392App), k392Table3))
k392Put("pred3.box", k392Box(k392App))

k392Put("notifications", paste(k392Notes(k392App), collapse = " || "))
k392Log("done")
k392Finish()

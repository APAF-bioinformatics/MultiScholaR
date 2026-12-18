# KIT-443 P3 driver (owner decision VAL-1167): the DIA proteomics per-omic workflow of Figure 6, run on the laptop by
# driving the installed MultiScholaR app's own browser GUI with chromote, one step at a time as the owner would.
# It uses the installed app's bundled R and library (no system R, no shinytest2), starts the app exactly as the
# desktop shell does (runtime/bin/Rscript --vanilla entry.R <port> <run folder> <pid>, with the test setting on),
# and clicks and types only the app's own input ids and buttons. It never calls a package function. A step the GUI
# cannot take stops the run with the step's name; there is no fallback.
#
# Run it with the installed app's Rscript and Brave (chromote does not find Brave by itself):
#   CHROMOTE_CHROME=/usr/bin/brave <app>/resources/runtime/bin/Rscript --vanilla p3-gui-driver.R \
#     --app <app folder, e.g. ~/.local/share/multischolar/0.9.2/app> \
#     --report <DIA-NN main report (.parquet or .tsv)> --fasta <strain FASTA> --design <design table .tsv> \
#     --out <new work folder> [--label fig6-sepsis] [--synthetic true [--strain BPH2900] [--timeout-minutes 180] [--stop-after <step>]]
#
# Real mode (no --synthetic true) is locked, as the P2 driver's VAL-1095 lock is: the report must be the pinned
# 2026-12-01 report.parquet, the FASTA and the design table the pinned files, --timeout-minutes is 180 and nothing else,
# --strain is BPH2900, --stop-after is refused, and the installed app's VERSION.json must name package commit
# 8eae24cbb. A refusal exits non-zero before the app starts and before anything is written. In real mode the console and
# p3-steps.tsv carry no raw notice text (the app's fixed notice templates are shown; any other text is shown as its
# length and sha256, and written to owner-only/notice-texts.txt, which agents must not open), no screenshot is taken, and
# the driver never reads the app's stdout or stderr logs. A non-empty --out is refused and its files are not touched.
# A --synthetic rehearsal refuses the real report.
#
# The frozen analysis settings (KIT-443 BIND row, item 5) are fixed here and are not options:
#   - DIA-NN import (format left on auto-detect and asserted to read DIA-NN), FASTA = the strain FASTA, "Sanitize Sample
#     Names" unticked, organism S. aureus NCTC 8325 (taxon 93061, owner decision), DIA workflow "DIA with imputation
#     leveraging limpa" (KIT-443 line 38);
#   - Process Imported Data, then the reference mapping at import (NCTC 8325, UP000008816), run once, shipped settings;
#   - design from the BPA design table: group RPMI and Sera (the BPA "Pooled sera" is Sera), sample key <medium>_<n>,
#     (replicate numbers taken from the keys), batch day1 to day6 as text, formula ~ 0 + group + batch, contrast Sera minus
#     RPMI;
#   - the seven DIA-with-limpa QC steps at their defaults; normalisation: "Use the batch you entered in the model"
#     (batch_in_model), the correlation filter Applied at its shipped 0.5 (P2 precedent K443D-06), RUV covariates;
#   - differential analysis run once; the DA table downloaded; Save Workflow Arguments (the integration input) and
#     Export Session State.
# Gates asserted (a failure stops the run): the Design tab reads residual df 5, the analysis record holds formula
# "~ 0 + group + batch" and residual_df 5, the notice "Saved Integration input" appears, and the integration input's
# features file has the columns reference_accession_used, map_status and reference_upid with reference_upid UP000008816.
# No per-feature value of the data is read or written to a log.

local({
  argv <- commandArgs(trailingOnly = TRUE)
  option <- function(name, default = NULL) {
    at <- match(paste0("--", name), argv)
    if (is.na(at)) default else argv[[at + 1L]]
  }
  synthetic <- identical(option("synthetic", "false"), "true")
  assign("P3", list(
    app = option("app"), report = option("report"), fasta = option("fasta"), design = option("design"),
    out = option("out"), label = option("label", "fig6-sepsis"), strain = option("strain", "BPH2900"),
    timeout_minutes = suppressWarnings(as.numeric(option("timeout-minutes", "180"))),
    synthetic = synthetic, real = !synthetic, stop_after = option("stop-after"), writable = FALSE,
    script = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), envir = globalenv())
})

P3_PIN <- c(
  report = "7b172826dcd644657f4255c0294853e4e97eca829fb12c7e230c2ce11ab73569",
  fasta = "0ab6a83cd0f15bb201c807df28a85088fd0860fbea1dfdcc6b1e81dc4b8b9abe",
  design = "4959e84fdb6015cd26bed0ba9c7945f5ad1c4ce4c4b5b07249eb51625bf561b4")
P3_BIND <- "8eae24cbb2df18c33d9afd96210d1cbed4828a5b"
# The app's own notice templates. A finish notice ends a step; an allowed warning is recorded and does not end a step;
# any other warning and every error stops the run.
P3_FINISH <- paste("applied successfully", "^No change:", "^Normalisation stage ready", "Correlation filtering completed",
  "^RUV-III factors appended", "exported successfully", "^Session loaded successfully", "^Saved Integration input",
  "^Session state exported", "saved successfully", sep = "|")
P3_WARN_OK <- "^(UniProt annotation|Protein annotation|No change:)"

# ---------------------------------------------------------------------------------------------------------------
# Browser and app plumbing
# ---------------------------------------------------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a
p3_started <- Sys.time()
p3_log <- NULL           # data frame of steps
p3_session <- NULL       # chromote session
p3_app <- NULL           # processx handle of the app's R

p3_elapsed <- function() as.numeric(difftime(Sys.time(), p3_started, units = "secs"))
squash <- function(x) trimws(gsub("\\s+", " ", x))

# The local wall-time ceiling (3 h for P3). After it nothing more is clicked: every wait and every action checks it.
p3_remaining <- function() P3$timeout_minutes * 60 - p3_elapsed()
p3_check <- function() {
  if (p3_remaining() <= 0) stop("wall ceiling reached", call. = FALSE)
  if (!is.null(p3_app) && !p3_app$is_alive()) stop("the app's R process has died", call. = FALSE)
}

p3_sha256_text <- function(text) paste(as.character(openssl::sha256(charToRaw(enc2utf8(text)))), collapse = "")

# App text for the console and the step record. Fixed templates are shown; in real mode anything else is a length and a
# hash (the full text goes to owner-only/notice-texts.txt).
p3_describe <- function(text, fixed = FALSE) {
  text <- squash(sub("^×", "", text))
  if (P3$synthetic || fixed || grepl(P3_FINISH, text) || grepl(P3_WARN_OK, text)) return(text)
  if (P3$writable) {
    dir.create(file.path(P3$out, "owner-only"), showWarnings = FALSE)
    cat(text, "\n", file = file.path(P3$out, "owner-only", "notice-texts.txt"), append = TRUE)
  }
  sprintf("<app text, %d characters, sha256 %s>", nchar(text), p3_sha256_text(text))
}

p3_record <- function(step, outcome, detail = "", seconds = NA_real_) {
  row <- data.frame(step = step, outcome = outcome, seconds = round(seconds, 1), at_s = round(p3_elapsed(), 1),
    detail = detail, stringsAsFactors = FALSE)
  p3_log <<- rbind(p3_log, row)
  cat(sprintf("[%7.1fs] %-34s %-5s %s\n", p3_elapsed(), step, outcome, detail))
  if (isTRUE(P3$writable)) {
    utils::write.table(p3_log, file.path(P3$out, "p3-steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  invisible(row)
}

p3_screenshot <- function(name) {
  if (P3$real || is.null(p3_session) || !isTRUE(P3$writable)) return(invisible(NULL))
  dir.create(file.path(P3$out, "screens"), showWarnings = FALSE)
  p3_session$screenshot(file.path(P3$out, "screens", paste0(name, ".png")))
}

p3_stop <- function(step, message) {
  p3_record(step, "STOP", message)
  try(p3_screenshot(paste0("stop-", gsub("[^A-Za-z0-9]+", "-", step))), silent = TRUE)
  stop(sprintf("P3 stopped at '%s': %s", step, message), call. = FALSE)
}

p3_step <- function(step, expr) {
  began <- Sys.time()
  if (p3_remaining() <= 0) p3_stop(step, "wall ceiling reached; not started")
  detail <- tryCatch(force(expr), error = function(e) p3_stop(step, conditionMessage(e)))
  p3_record(step, "ok", paste(as.character(detail %||% ""), collapse = "; "),
    as.numeric(difftime(Sys.time(), began, units = "secs")))
  if (!is.null(P3$stop_after) && identical(P3$stop_after, step)) {
    cat("stopped after the requested step\n")
    p3_finish(0L)
  }
  invisible(detail)
}

p3_js <- function(code) {
  reply <- p3_session$Runtime$evaluate(code, returnByValue = TRUE, awaitPromise = FALSE)
  if (!is.null(reply$exceptionDetails)) {
    stop("browser script failed: ", reply$exceptionDetails$exception$description %||% reply$exceptionDetails$text,
      call. = FALSE)
  }
  reply$result$value
}

p3_q <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)

p3_wait <- function(condition, what, timeout = 60, every = 0.25) {
  deadline <- Sys.time() + timeout
  repeat {
    p3_check()
    ok <- tryCatch(isTRUE(p3_js(condition)), error = function(e) FALSE)
    if (ok) return(invisible(TRUE))
    if (Sys.time() > deadline) stop(sprintf("timed out after %g s waiting for %s", timeout, what), call. = FALSE)
    Sys.sleep(every)
  }
}

# Shiny's own busy flag; idle means not busy for three checks in a row (the idea of AppDriver$wait_for_idle()).
p3_idle <- function(timeout = 120, quiet = 3L) {
  deadline <- Sys.time() + timeout
  calm <- 0L
  repeat {
    p3_check()
    busy <- tryCatch(isTRUE(p3_js("document.documentElement.classList.contains('shiny-busy')")), error = function(e) TRUE)
    calm <- if (busy) 0L else calm + 1L
    if (calm >= quiet) return(invisible(TRUE))
    if (Sys.time() > deadline) stop(sprintf("the app stayed busy for %g s", timeout), call. = FALSE)
    Sys.sleep(0.3)
  }
}

p3_id <- function(id) paste0("#", gsub("([^A-Za-z0-9_-])", "\\\\\\1", id))
p3_testid <- function(id) sprintf("[data-testid=\"%s\"]", id)

p3_wait_for <- function(selector, timeout = 60) {
  p3_wait(sprintf("document.querySelector(%s) !== null", p3_q(selector)), paste("the element", selector), timeout)
}

# A click needs a visible, enabled element (a user cannot click behind a window).
p3_click <- function(selector, timeout = 60) {
  p3_wait(sprintf(paste0("(function(){var e=document.querySelector(%s);return !!(e && !e.disabled && ",
    "(e.offsetParent !== null || getComputedStyle(e).position === 'fixed'));})()"), p3_q(selector)),
    paste("a visible, enabled", selector), timeout)
  p3_js(sprintf("(function(){var e=document.querySelector(%s);e.scrollIntoView({block:'center'});e.click();return true;})()",
    p3_q(selector)))
  Sys.sleep(0.4)
  p3_idle(timeout)
}

p3_text <- function(selector) p3_js(sprintf("(function(){var e=document.querySelector(%s);return e?(e.innerText||e.textContent||''):'';})()",
  p3_q(selector)))

p3_set_text <- function(id, value, timeout = 60) {
  p3_wait_for(p3_id(id), timeout)
  p3_js(sprintf(paste0("(function(){var e=document.querySelector(%s);e.focus();e.value=%s;",
    "e.dispatchEvent(new Event('input',{bubbles:true}));e.dispatchEvent(new Event('change',{bubbles:true}));",
    "e.blur();return true;})()"), p3_q(p3_id(id)), p3_q(value)))
  Sys.sleep(0.3)
  p3_idle(timeout)
}

p3_set_radio <- function(id, value, timeout = 60) {
  selector <- sprintf("input[type=radio][name=\"%s\"][value=\"%s\"]", id, value)
  p3_wait_for(selector, timeout)
  p3_js(sprintf("document.querySelector(%s).click()", p3_q(selector)))
  Sys.sleep(0.3)
  p3_idle(timeout)
}

p3_set_checkbox <- function(id, checked, timeout = 60) {
  p3_wait_for(p3_id(id), timeout)
  p3_js(sprintf("(function(){var e=document.querySelector(%s);if(e.checked!==%s){e.click();}return e.checked;})()",
    p3_q(p3_id(id)), if (checked) "true" else "false"))
  Sys.sleep(0.3)
  p3_idle(timeout)
}

# selectInput / selectizeInput: the selectize object's own setValue where the box is a selectize, else the native select.
p3_set_select <- function(id, values, timeout = 60) {
  p3_wait_for(p3_id(id), timeout)
  p3_js(sprintf(paste0("(function(){var e=document.querySelector(%s);var v=%s;",
    "if(e.selectize){e.selectize.setValue(v,false);}else{e.value=Array.isArray(v)?v[0]:v;",
    "e.dispatchEvent(new Event('change',{bubbles:true}));}return true;})()"), p3_q(p3_id(id)), p3_q(as.list(values))))
  Sys.sleep(0.3)
  p3_idle(timeout)
}

p3_select_options <- function(id, timeout = 60) {
  p3_wait_for(p3_id(id), timeout)
  p3_wait(sprintf(paste0("(function(){var e=document.querySelector(%s);if(!e)return false;",
    "return e.selectize?Object.keys(e.selectize.options).length>0:e.options.length>0;})()"), p3_q(p3_id(id))),
    paste("options of", id), timeout)
  unlist(jsonlite::fromJSON(p3_js(sprintf(paste0("(function(){var e=document.querySelector(%s);",
    "return JSON.stringify(e.selectize?Object.keys(e.selectize.options):Array.from(e.options).map(function(o){return o.value;}));})()"),
    p3_q(p3_id(id)))), simplifyVector = FALSE))
}

p3_upload <- function(id, path, timeout = 120) {
  if (!file.exists(path)) stop("the file to upload does not exist", call. = FALSE)
  p3_wait_for(p3_id(id), timeout)
  document <- p3_session$DOM$getDocument()
  node <- p3_session$DOM$querySelector(document$root$nodeId, p3_id(id))
  p3_session$DOM$setFileInputFiles(files = list(normalizePath(path)), nodeId = node$nodeId)
  Sys.sleep(0.5)
  p3_wait(sprintf("(function(){var p=document.getElementById(%s);return !p||!p.classList.contains('active');})()",
    p3_q(paste0(id, "_progress"))), paste("the upload of", id), timeout)
  p3_idle(timeout)
}

# Notifications shown by the app (Shiny's own boxes): id, type and text.
p3_notifications <- function() {
  raw <- p3_js(paste0("JSON.stringify(Array.from(document.querySelectorAll('#shiny-notification-panel .shiny-notification'))",
    ".map(function(n){return {id:n.id,type:n.classList.contains('shiny-notification-error')?'error':",
    "(n.classList.contains('shiny-notification-warning')?'warning':'message'),text:(n.innerText||'').trim()};}))"))
  if (is.null(raw)) list() else jsonlite::fromJSON(raw, simplifyVector = FALSE)
}

p3_notice_ids <- function() vapply(p3_notifications(), function(n) n$id, "")

# The fixed rule for one fresh notice: an error stops the run; a warning that is not an allowed template stops it; an
# allowed warning is kept in `warnings`; a message is a finish when it matches a finish template (and does not end in
# "..."). The returned list has `finish` (the text or NULL) and `warnings`.
p3_classify <- function(fresh, finish_pattern = P3_FINISH, known = NULL) {
  out <- list(finish = NULL, warnings = character(), known = 0L)
  for (n in fresh) {
    text <- squash(sub("^×", "", n$text))
    if (identical(n$type, "error") && !is.null(known) && identical(text, known)) { out$known <- out$known + 1L; next }
    if (identical(n$type, "error")) stop("the app showed an error notice: ", p3_describe(text), call. = FALSE)
    if (grepl("^No change:", text) && grepl(finish_pattern, text)) { out$finish <- text; next }
    if (identical(n$type, "warning")) {
      if (!grepl(P3_WARN_OK, text)) stop("the app showed an unexpected warning: ", p3_describe(text), call. = FALSE)
      out$warnings <- c(out$warnings, text)
    } else if (!grepl("\\.\\.\\.$", text) && grepl(finish_pattern, text) && is.null(out$finish)) out$finish <- text
  }
  out
}

p3_assert_no_error_notification <- function(step) {
  errors <- Filter(function(n) identical(n$type, "error"), p3_notifications())
  if (length(errors)) stop("the app showed an error notice: ", p3_describe(errors[[1L]]$text), call. = FALSE)
}

# Click a step's button, then wait for the app's own finish notice. An error or an unexpected warning stops the run;
# warnings from the allowed templates are recorded with the step. With `settle`, the step is not over until no window is
# open and the app has been idle for 5 s (the design save's background UniProt look-up).
p3_apply <- function(button_id, timeout = 900, finish_pattern = P3_FINISH, settle = FALSE, known = NULL,
                     known_ok = function() FALSE) {
  p3_check()
  timeout <- min(timeout, p3_remaining())
  seen <- p3_notice_ids()
  p3_click(p3_id(button_id), 120)
  deadline <- Sys.time() + timeout
  finish <- NULL
  warnings <- character()
  calm <- 0L
  known_seen <- 0L
  repeat {
    p3_check()
    fresh <- Filter(function(n) !(n$id %in% seen), p3_notifications())
    seen <- c(seen, vapply(fresh, function(n) n$id, ""))
    got <- p3_classify(fresh, finish_pattern, known)
    warnings <- c(warnings, got$warnings)
    known_seen <- known_seen + got$known
    if (known_seen > 1L) stop("the known notice appeared a second time", call. = FALSE)
    if (known_seen == 1L && !isTRUE(known_ok())) stop("the known notice appeared before its step's work was confirmed", call. = FALSE)
    if (is.null(finish)) finish <- got$finish
    if (!is.null(finish)) {
      if (!settle) break
      open <- isTRUE(p3_js("document.querySelector('.modal.in, .modal.show') !== null"))
      busy <- isTRUE(p3_js("document.documentElement.classList.contains('shiny-busy')"))
      calm <- if (open || busy) 0L else calm + 1L
      if (calm >= 10L) break
    }
    if (Sys.time() > deadline) stop(if (is.null(finish)) "no finish notice within the time allowed" else
      "the step did not settle within the time allowed", call. = FALSE)
    Sys.sleep(0.5)
  }
  if (known_seen == 1L && is.null(finish)) stop("the known notice appeared without the step's finish notice", call. = FALSE)
  paste(c(p3_describe(finish), if (known_seen == 1L) "[allowed known package defect VAL-1176: stale RUV diagnostics notice, export confirmed]",
    if (length(warnings)) paste0("[warning: ", vapply(unique(warnings), p3_describe, ""), "]")), collapse = " ")
}

p3_write_text <- function(name, text) writeLines(text, file.path(P3$out, name))

p3_sha256 <- function(path) {
  out <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(out, " ", fixed = TRUE)[[1L]][[1L]]
}

p3_start_app <- function() {
  folder <- file.path(P3$out, "app-run")
  dir.create(folder, showWarnings = FALSE)
  resources <- file.path(normalizePath(P3$app), "resources")
  rscript <- file.path(resources, "runtime", "bin", "Rscript")
  entry <- file.path(resources, "entry.R")
  port <- local({
    for (candidate in sample(40000:49000, 20)) {
      server <- tryCatch(suppressWarnings(serverSocket(candidate)), error = function(e) NULL)
      if (!is.null(server)) { close(server); return(candidate) }
    }
    stop("no free port")
  })
  # The shell's environment for R (main.js rEnvironment): the user's environment minus anything that steers R.
  steering <- "^(PATH|RHOME|R_.*|RTOOLS.*|RETICULATE_.*|PYTHON.*|CONDA_.*|VIRTUAL_ENV|BASILISK_.*|LD_LIBRARY_PATH|MSR_LIFECYCLE_.*|CHROMOTE_.*)$"
  keep <- Sys.getenv()
  keep <- keep[!grepl(steering, names(keep), ignore.case = TRUE)]
  env <- c(as.list(keep), PATH = "/usr/local/bin:/usr/bin:/bin",
    MSR_LAUNCHER_PROBE = jsonlite::toJSON(list(launcher = "process", reason = "the P3 GUI driver starts the plain launcher"),
      auto_unbox = TRUE),
    MSR_RUN_FOLDER = folder, MULTISCHOLAR_TEST_FEATURES = "1")
  # The app's own output goes to two files the driver never reads (they hold protein identifiers).
  p3_app <<- processx::process$new(rscript, c("--vanilla", entry, as.character(port), folder, as.character(Sys.getpid())),
    env = unlist(env), wd = folder, stdout = file.path(folder, "stdout.log"), stderr = file.path(folder, "stderr.log"),
    cleanup = TRUE, cleanup_tree = TRUE)
  deadline <- Sys.time() + 120
  repeat {
    con <- tryCatch(suppressWarnings(socketConnection("127.0.0.1", port, open = "r+", timeout = 1)), error = function(e) NULL)
    if (!is.null(con)) { close(con); break }
    if (!p3_app$is_alive()) stop("the app's R exited at start", call. = FALSE)
    if (Sys.time() > deadline) stop("the app did not answer within 120 s")
    Sys.sleep(1)
  }
  sprintf("http://127.0.0.1:%d/", port)
}

p3_start_browser <- function(url) {
  options(chromote.timeout = 60)
  p3_session <<- chromote::ChromoteSession$new(width = 1500, height = 1100)
  p3_session$Page$navigate(url)
  p3_wait("typeof Shiny !== 'undefined' && Shiny.shinyapp && Shiny.shinyapp.isConnected()", "the Shiny session", 90)
  p3_wait(sprintf("document.querySelector(%s) !== null", p3_q(p3_testid("tile-proteomics"))), "the proteomics tile", 90)
  p3_idle(60)
  invisible(url)
}

p3_finish <- function(status) {
  p3_record("finished", if (status == 0L) "ok" else "STOP", sprintf("wall %.1f s (%.2f h)", p3_elapsed(), p3_elapsed() / 3600))
  try(if (!is.null(p3_session)) p3_session$close(), silent = TRUE)
  try(if (!is.null(p3_app) && p3_app$is_alive()) p3_app$kill_tree(), silent = TRUE)
  quit(save = "no", status = status)
}

# ---------------------------------------------------------------------------------------------------------------
# The design table: run -> medium, replicate (the BPA records of the proteomics runs of the strain)
# ---------------------------------------------------------------------------------------------------------------

p3_read_design <- function() {
  table <- utils::read.delim(P3$design, sep = "\t", quote = "", stringsAsFactors = FALSE, colClasses = "character",
    comment.char = "")
  need <- c("type", "sample", "growth_media", "replicate", "strain")
  if (!all(need %in% names(table))) stop("the design table lacks the column(s) ", paste(setdiff(need, names(table)), collapse = ", "))
  proteomics <- table[table$strain == P3$strain & table$type == "arp-proteomics-swathms", , drop = FALSE]
  medium <- c("Pooled sera" = "Sera", "RPMI" = "RPMI")[proteomics$growth_media]
  if (anyNA(medium)) stop("a growth medium in the design table is neither 'Pooled sera' nor 'RPMI'")
  design <- data.frame(run_id = sub("^.*/", "", proteomics$sample), group = unname(medium),
    replicate = as.integer(proteomics$replicate), stringsAsFactors = FALSE)
  design$key <- paste0(design$group, "_", design$replicate)
  design$batch <- paste0("day", design$replicate)
  design <- design[order(design$group, design$replicate), ]
  stopifnot(nrow(design) == 12L, !anyDuplicated(design$run_id), !anyDuplicated(design$key),
    identical(sort(unique(design$group)), c("RPMI", "Sera")), all(design$replicate %in% 1:6))
  design
}

# The locks and the input checks. Nothing is created or written before they pass; a refusal exits non-zero before the app starts.
p3_lock <- function() {
  if (is.null(P3$app) || is.null(P3$report) || is.null(P3$fasta) || is.null(P3$design) || is.null(P3$out))
    stop("usage: p3-gui-driver.R --app <app folder> --report <file> --fasta <file> --design <file> --out <new folder>", call. = FALSE)
  for (path in c(P3$report, P3$fasta, P3$design)) if (!file.exists(path)) stop("no such input file: ", basename(path), call. = FALSE)
  if (dir.exists(P3$out) && length(list.files(P3$out, all.files = TRUE, no.. = TRUE)) > 0L)
    stop("--out must be a new or empty folder; it is left untouched", call. = FALSE)
  hashes <- c(report = p3_sha256(P3$report), fasta = p3_sha256(P3$fasta), design = p3_sha256(P3$design))
  version_file <- file.path(normalizePath(P3$app), "resources", "VERSION.json")
  version <- if (file.exists(version_file)) jsonlite::fromJSON(version_file) else list()
  if (P3$real) {
    if (!identical(P3$timeout_minutes, 180)) stop("real mode fixes --timeout-minutes at 180", call. = FALSE)
    if (!is.null(P3$stop_after)) stop("real mode refuses --stop-after", call. = FALSE)
    if (!identical(P3$strain, "BPH2900")) stop("real mode fixes --strain at BPH2900", call. = FALSE)
    wrong <- names(P3_PIN)[hashes[names(P3_PIN)] != P3_PIN]
    if (length(wrong)) stop("sha256 differs from the pinned input: ", paste(wrong, collapse = ", "), call. = FALSE)
    if (!identical(version$package_commit, P3_BIND))
      stop("the installed app's VERSION.json does not name the BIND package commit 8eae24cbb", call. = FALSE)
  } else if (identical(hashes[["report"]], P3_PIN[["report"]])) {
    stop("a --synthetic rehearsal refuses the real report", call. = FALSE)
  }
  list(hashes = hashes, version_file = version_file, version = version)
}

# ---------------------------------------------------------------------------------------------------------------
# The P3 steps
# ---------------------------------------------------------------------------------------------------------------

p3_main <- function() {
  checked <- p3_lock()
  hashes <- checked$hashes
  design <- p3_read_design()
  dir.create(P3$out, recursive = TRUE, showWarnings = FALSE)
  P3$writable <<- TRUE
  project <- file.path(normalizePath(P3$out), P3$label)

  brave <- tryCatch(squash(system2(Sys.getenv("CHROMOTE_CHROME", "brave"), "--version", stdout = TRUE, stderr = FALSE)[1L]),
    error = function(e) "version not read")
  p3_record("run record", "ok", paste0("driver sha256=", p3_sha256(P3$script), "; mode=", if (P3$real) "real" else "synthetic",
    "; installed VERSION.json sha256=", if (file.exists(checked$version_file)) p3_sha256(checked$version_file) else "missing",
    " package_commit=", checked$version$package_commit %||% "unknown", "; browser=", brave,
    "; chromote=", as.character(utils::packageVersion("chromote"))))
  p3_record("input hashes", "ok", paste(names(hashes), hashes, sep = "=", collapse = "; "))
  wrong <- names(P3_PIN)[hashes[names(P3_PIN)] != P3_PIN]
  p3_record("frozen inputs", if (P3$synthetic) "synthetic" else "ok",
    if (P3$synthetic) paste("rehearsal on synthetic files; differing from the pinned hash:", paste(wrong, collapse = ", "))
    else "report, FASTA and design table equal the pinned sha256; the app's VERSION.json names the BIND package commit")

  p3_step("start the app", {
    p3_start_browser(p3_start_app())
    sprintf("the app's R pid %d", p3_app$get_pid())
  })

  # --- project --------------------------------------------------------------------------------------------------
  p3_step("choose proteomics", { p3_click(p3_testid("tile-proteomics")); "proteomics tile" })
  p3_step("new project", {
    p3_click(p3_testid("btn-start-analysis"))
    p3_set_text("experiment_label", P3$label)
    p3_set_text("project_dir", normalizePath(P3$out))
    p3_click(p3_testid("btn-confirm-setup"))
    p3_wait_for(p3_testid("prot-tab-setup"), 90)
    sprintf("label %s", P3$label)
  })
  p3_screenshot("01-project")

  # --- import ---------------------------------------------------------------------------------------------------
  imp <- function(x) paste0("proteomics_workflow-setup_import-", x)
  p3_step("import: report and FASTA", {
    p3_set_text(imp("search_results_typed"), normalizePath(P3$report))
    p3_set_text(imp("fasta_file_typed"), normalizePath(P3$fasta))
    p3_wait(sprintf("(document.getElementById(%s)||{innerText:''}).innerText.indexOf('DIA-NN')>=0",
      p3_q(imp("format_detection"))), "the format detection to read DIA-NN", 60)
    p3_set_radio(imp("dia_route"), "DIA_LIMPA")
    p3_set_checkbox(imp("sanitize_names"), FALSE)
    # Organism block (owner decision): S. aureus NCTC 8325, the taxon of the UP000008816 reference.
    p3_set_text(imp("taxon_id"), "93061")
    p3_set_text(imp("organism_name"), "Staphylococcus aureus NCTC 8325")
    p3_assert_no_error_notification("import inputs")
    "format auto-detected as DIA-NN, workflow DIA with limpa, sanitize names off, organism 93061 entered"
  })
  p3_step("import: process", {
    p3_wait_for(p3_id(imp("refmap_run")), 30)   # the mapping panel is offered only when the test setting is on
    p3_click(p3_id(imp("process_data")), 1800)
    p3_wait(sprintf("(document.getElementById(%s)||{innerText:''}).innerText.indexOf('imported successfully')>=0",
      p3_q(imp("import_status"))), "the import status", 600)
    p3_assert_no_error_notification("import")
    shown <- p3_text(p3_id(imp("data_summary")))
    if (grepl("Organism is set to Homo sapiens|check it matches your data", shown) || !grepl("taxon: 93061", shown))
      stop("the import summary does not show the organism as taxon 93061 without the default-organism warning")
    p3_write_text("import-summary.txt", shown)
    squash(shown)
  })
  p3_step("import: map to the reference", {
    p3_upload(imp("refmap_strain_fasta"), P3$fasta)
    p3_set_select(imp("refmap_reference"), "UP000008816")
    p3_click(p3_id(imp("refmap_run")), 900)
    summary <- p3_text(p3_id(imp("refmap_summary")))
    p3_assert_no_error_notification("mapping")
    if (!nzchar(trimws(summary))) stop("the mapping showed no summary")
    p3_write_text("reference-mapping-summary.txt", summary)
    squash(paste(grep("^(Entries|Matched|No match|Match too|Tied|Several|Median)", strsplit(summary, "\n")[[1L]],
      value = TRUE), collapse = "; "))
  })
  p3_screenshot("02-import")

  # --- design ---------------------------------------------------------------------------------------------------
  b <- function(x) paste0("proteomics_workflow-design_matrix-builder-", x)
  builder_tab <- function(name) p3_click(sprintf("#%s a[data-value=\"%s\"]", b("main_tabs"), name))
  p3_step("design: open the Design tab", {
    p3_click("a[data-value='design']")
    runs <- p3_select_options(b("sample_to_rename"))
    # each run of the design table is found by its five-digit id in the run names the app lists (never by file order)
    found <- vapply(design$run_id, function(id) {
      hit <- runs[grepl(id, runs, fixed = TRUE)]
      if (length(hit) != 1L) NA_character_ else hit
    }, character(1))
    if (anyNA(found)) stop("run(s) of the design table not found exactly once among the app's runs: ",
      paste(design$run_id[is.na(found)], collapse = ", "))
    if (anyDuplicated(found)) stop("two design-table ids matched the same run")
    if (length(runs) != 12L) stop(sprintf("the app lists %d runs, not 12", length(runs)))
    design$app_run <- unname(found)
    "12 runs listed, all 12 design-table runs found once"
  })
  p3_step("design: sample keys", {
    builder_tab("Rename Samples")
    for (i in seq_len(nrow(design))) {
      p3_set_select(b("sample_to_rename"), design$app_run[[i]])
      p3_set_text(b("new_sample_name"), design$key[[i]])
      p3_click(p3_id(b("rename_sample")))
    }
    p3_assert_no_error_notification("rename")
    paste(design$key, collapse = " ")
  })
  p3_step("design: groups", {
    builder_tab("Factors")
    for (g in c("RPMI", "Sera")) {
      p3_set_text(b("new_factor"), g)
      p3_click(p3_id(b("add_factor")))
    }
    builder_tab("Assign Metadata")
    p3_set_checkbox(b("replicate_from_names"), TRUE)
    for (g in c("RPMI", "Sera")) {
      p3_set_select(b("selected_runs"), design$key[design$group == g])
      p3_set_select(b("factor1_select"), g)
      p3_click(p3_id(b("assign_metadata")))
    }
    p3_assert_no_error_notification("assign groups")
    "group RPMI (6) and Sera (6), replicate numbers taken from the sample keys"
  })
  p3_step("design: batch day1 to day6", {
    for (day in unique(design$batch)) {
      p3_set_select(b("selected_runs"), design$key[design$batch == day])
      p3_set_text(b("batch_value"), day)
      p3_click(p3_id(b("assign_batch")))
    }
    p3_assert_no_error_notification("assign batch")
    "batch day1 to day6 as text, one RPMI and one Sera sample per day"
  })
  p3_step("design: contrast Sera minus RPMI", {
    builder_tab("Contrasts")
    p3_select_options(b("contrast_group1"))
    p3_set_select(b("contrast_group1"), "Sera")
    p3_set_select(b("contrast_group2"), "RPMI")
    p3_click(p3_id(b("add_contrast")))
    shown <- squash(p3_text(p3_id(b("defined_contrasts_display"))))
    if (!grepl("Sera", shown) || !grepl("RPMI", shown)) stop("the defined contrast is not shown")
    shown
  })
  p3_step("design: formula", {
    builder_tab("Formula")
    p3_set_text(b("formula_string"), "~ 0 + group + batch")
    Sys.sleep(1); p3_idle()
    line <- squash(p3_text(p3_id(b("residual_df_line"))))
    if (!grepl("Residual degrees of freedom of the differential model: 5\\.", line))
      stop("the Design tab does not read residual degrees of freedom 5 (gate I3): ", line)
    line
  })
  p3_step("design: save", {
    p3_screenshot("03-design")
    p3_apply(b("save_results"), 900, finish_pattern = "saved successfully", settle = TRUE)
  })

  # --- quality control (every step at its shipped defaults, the DIA with limpa route's seven steps) -----------------
  q <- function(x) paste0("proteomics_workflow-quality_control-", x)
  tab_of <- function(set, name) p3_click(sprintf("#%s a[data-value=\"%s\"]", set, name))
  p3_step("quality control", {
    p3_click("a[data-value='qc']")
    groups <- list(
      list("Peptide QC", "peptide_qc-peptide_filter_tabs", list(
        c("Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter"),
        c("Precursor Rollup", "peptide_qc-rollup-apply_rollup"),
        c("Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix"),
        c("Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession"))),
      list("Protein QC", "protein_qc-protein_filter_tabs", list(
        c("DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant"),
        c("Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation"),
        c("Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count"))))
    notes <- character()
    for (group in groups) {
      tab_of(q("qc_tabs_lfq"), group[[1L]])
      for (s in group[[3L]]) {
        tab_of(q(group[[2L]]), s[[1L]])
        began <- Sys.time()
        said <- p3_apply(q(s[[2L]]), 1800)
        p3_assert_no_error_notification(s[[1L]])
        notes <- c(notes, sprintf("%s (%.0f s): %s", s[[1L]], as.numeric(difftime(Sys.time(), began, units = "secs")), said))
      }
    }
    paste(notes, collapse = "; ")
  })
  p3_screenshot("04-qc")

  # --- normalisation: the batch stays in the model, nothing is removed ------------------------------------------
  nn <- function(x) paste0("proteomics_workflow-normalization-", x)
  p3_step("normalisation", {
    p3_click("a[data-value='normalization']")
    p3_set_radio(nn("ruv_design"), "batch_in_model")
    notes <- p3_apply(nn("run_normalization"), 1800)
    p3_click(sprintf("#%s a[data-value=\"Correlation Filtering\"]", nn("norm_qc_tabs")))
    threshold <- p3_js(sprintf("document.getElementById(%s).value", p3_q(nn("min_pearson_correlation_threshold"))))
    notes <- c(notes, sprintf("correlation filter at its shipped threshold %s: %s", threshold,
      p3_apply(nn("apply_correlation_filter"), 1800)))
    notes <- c(notes, p3_apply(nn("apply_ruv_covariates"), 1800))
    summary <- squash(p3_text(p3_id(nn("ruv_design_summary"))))
    p3_write_text("normalisation-notes.txt", c(notes, summary))
    paste(c(notes, summary), collapse = "; ")
  })
  p3_screenshot("05-normalisation")

  # --- differential analysis --------------------------------------------------------------------------------------
  dd <- function(x) paste0("proteomics_workflow-differential_expression-", x)
  p3_step("normalisation: save the session for the DA", {
    p3_click("a[data-value='normalization']")
    # VAL-1176: the background RUV diagnostics of the normalisation tab end "stale" after the export and the app shows
    # this one notice. Allowed once, here only, and only after the app's own export notice and its files exist.
    stale <- paste("Error applying proteomics step: the table or the project changed while the step ran, so its result",
      "was not used. Press the button again.")
    exported <- function() length(list.files(project, pattern = "^qc_params\\.RDS$", recursive = TRUE)) > 0L
    p3_apply(nn("export_filtered_session"), 1800, settle = TRUE, known = stale, known_ok = exported)
  })
  p3_step("differential analysis", {
    p3_click("a[data-value='da']")
    loaded <- p3_apply(dd("load_filtered_session"), 1800)
    if (!grepl("Samples: 12\\b", loaded)) stop("the loaded session does not hold 12 samples: ", loaded)
    ran <- p3_apply(dd("run_da_analysis"), 3600)
    paste(loaded, ran)
  })
  p3_screenshot("06-da")
  p3_step("differential analysis: download the DA table", {
    folder <- file.path(P3$out, "downloads")
    dir.create(folder, showWarnings = FALSE)
    p3_session$Browser$setDownloadBehavior(behavior = "allow", downloadPath = normalizePath(folder))
    p3_wait_for(p3_id(dd("download_da_results")), 120)
    p3_js(sprintf("document.querySelector(%s).click()", p3_q(p3_id(dd("download_da_results")))))
    until <- Sys.time() + min(300, max(p3_remaining(), 1))
    repeat {
      p3_check()
      got <- list.files(folder, full.names = TRUE)
      got <- got[!grepl("\\.crdownload$", got)]
      if (length(got) && !length(list.files(folder, pattern = "\\.crdownload$"))) break
      if (Sys.time() > until) stop("the DA table did not download in time")
      Sys.sleep(1)
    }
    sprintf("%s (%s bytes)", basename(got), file.size(got))
  })

  # --- save the project: the integration input and the session state ----------------------------------------------
  sm <- function(x) paste0("proteomics_workflow-session_summary-", x)
  p3_step("save the project", {
    p3_click("a[data-value='session_summary']")
    a <- p3_apply(sm("save_workflow_args"), 900, finish_pattern = "^Saved Integration input")
    e <- p3_apply(sm("export_session_state"), 1800, finish_pattern = "^Session state exported")
    paste(a, e, sep = "; ")
  })
  p3_screenshot("07-summary")

  # --- the gates: what P3 exists to make ---------------------------------------------------------------------------
  p3_step("gates: record and integration input", {
    record <- file.path(project, "scripts", "proteomics", "analysis_record.json")
    if (!file.exists(record)) stop("the analysis record was not written")
    model <- jsonlite::fromJSON(record, simplifyVector = FALSE)$analyses$differential_abundance$model
    formula_used <- model$formula_used %||% "missing"
    df <- model$da_residual_df$residual_df %||% NA
    if (!identical(formula_used, "~ 0 + group + batch")) stop("the analysis record's formula is not ~ 0 + group + batch: ", formula_used)
    if (!identical(as.integer(df), 5L)) stop("the analysis record's residual df is not 5: ", df)
    folder <- file.path(project, "integration", "proteomics")
    needed <- c("features_proteomics.parquet", "samples.parquet", "matrix_proteomics.parquet", "da_proteomics.parquet",
      "integration_input.json")
    missing <- needed[!file.exists(file.path(folder, needed))]
    if (length(missing)) stop("the integration input was not written: missing ", paste(missing, collapse = ", "))
    features <- file.path(folder, "features_proteomics.parquet")
    columns <- arrow::ParquetFileReader$create(features)$GetSchema()$names
    lacking <- setdiff(c("reference_accession_used", "map_status", "reference_upid"), columns)
    if (length(lacking)) stop("PACKAGE DEFECT, not worked around: the integration input has no reference mapping; missing column(s) ",
      paste(lacking, collapse = ", "))
    upid <- unique(as.character(as.data.frame(arrow::read_parquet(features, col_select = "reference_upid"))$reference_upid))
    if (!identical(upid, "UP000008816")) stop("reference_upid is not the single value UP000008816 (", length(upid), " distinct value(s))")
    sprintf("formula %s; residual df %d; integration input written; mapping columns present; reference_upid UP000008816", formula_used, as.integer(df))
  })

  # --- records ----------------------------------------------------------------------------------------------------
  p3_step("record: DIA engine and outputs", {
    ini <- file.path(project, "scripts", "proteomics", "config.ini")
    engine <- if (file.exists(ini)) {
      lines <- readLines(ini, warn = FALSE)
      at <- grep("^\\[limpaDpcQuant\\]", lines)
      hit <- if (length(at)) grep("^engine=", lines[-seq_len(at[[1L]])], value = TRUE) else character()
      if (length(hit)) sub("^engine=", "", hit[[1L]]) else "not recorded in config.ini"
    } else "config.ini missing"
    shown <- readLines(file.path(P3$out, "import-summary.txt"), warn = FALSE)
    organism <- squash(sub("^Organism: ", "", grep("^Organism: ", shown, value = TRUE)[1L]))
    files <- c(list.files(project, recursive = TRUE, full.names = TRUE, all.files = TRUE),
      list.files(file.path(P3$out, "downloads"), full.names = TRUE))
    files <- files[file.info(files)$isdir %in% FALSE & !grepl("/\\.workflow-(entities|export)/|/\\.dia-native", files)]
    inventory <- data.frame(file = sub(paste0(normalizePath(P3$out), "/"), "", files, fixed = TRUE),
      bytes = file.size(files), sha256 = vapply(files, p3_sha256, ""), stringsAsFactors = FALSE)
    utils::write.table(inventory, file.path(P3$out, "p3-outputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    p3_write_text("p3-engine.txt", c(paste("DIA engine (config.ini [limpaDpcQuant] engine):", engine),
      "organism: user-set 93061 (owner decision)", paste("organism as the import summary showed it:", organism)))
    sprintf("DIA engine %s; organism %s; %d output files listed with sha256 in p3-outputs.tsv", engine, organism, nrow(inventory))
  })
  # The completion marker is the last thing written; a run that stops earlier has none.
  p3_write_text("P3-RESULT.txt", c("PASS", sprintf("wall %.1f s", p3_elapsed()), paste("driver sha256", p3_sha256(P3$script))))
  invisible(design)
}

if (!identical(Sys.getenv("P3_NO_MAIN"), "1")) {
  status <- tryCatch({ p3_main(); 0L }, error = function(e) { message(conditionMessage(e)); 1L })
  p3_finish(status)
}

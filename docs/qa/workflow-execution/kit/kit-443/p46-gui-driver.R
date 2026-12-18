# KIT-443 P4 to P6 driver (owner decision VAL-1179): the integration of Figure 6 on the laptop, driven through the installed app's own
# browser GUI with chromote, one step at a time as the owner would (the P3 driver's plumbing, sourced unchanged and pinned by its sha256).
#   P4  Integration tab: Import (the four data sets), Sample Matching (confirm), Model (one training at the shipped defaults), Results
#       (read, save to the project).
#   P5  Enrichment tab: STRING ranked enrichment of Factor1, once per data set that STRING serves (proteomics, transcriptomics), through
#       the reference-organism route; the owner's STRING key is typed into the app's key box from a mode-600 file.
#   P6  after the app is closed, the PRE-3 script pre3-panel-e.R (route (ii), BIND item 6) with the installed app's bundled Rscript, on the
#       store the app saved.
#   P7  the aggregates only (below) are printed; nothing per feature.
# It never calls a package function inside the app, never trains a second model and never sends a second STRING request set: a step the
# GUI cannot take, a refusal or an error stops the run with the step's name. A STRING refusal is classified against the package's own
# refusal table and recorded as RESULT, INSTRUMENT FAILURE or MECHANICS in the step's outcome column; the run goes on to the export, and
# the marker's first line is PASS only if both data sets ended in an answer or a RESULT class. There is no fallback and no rerun (the
# app cannot reopen a saved integration project with its trained model, so there is no resend mode either).
#
# Run it with the installed app's Rscript and Brave:
#   CHROMOTE_CHROME=/usr/bin/brave <app>/resources/runtime/bin/Rscript --vanilla p46-gui-driver.R \
#     --app <app folder> --p3-dir <P3 project folder, holding integration/proteomics> --p2-dir <P2 output folder, holding
#     integration/transcriptomics and integration/metabolomics> --out <new work folder> [--synthetic true [--key-file <mode-600 file>]
#     [--timeout-minutes N] [--stop-after <step>] [--label <label>]]
#
# Real mode (no --synthetic true) is locked as the P3 driver's is: the sixteen input files of the three folders must be exactly the
# pinned files (sha256), the P3 driver file, the PRE-3 script and the installed app's VERSION.json (package commit 8eae24cbb) must be the
# pinned ones, the wall ceiling is 240 minutes (4 h, KIT-443 line 466) and --timeout-minutes is refused, --stop-after, --label and --key-file are refused (the key is read only from
# ~/.config/multischolar/string_key, which must be a regular file of mode 600 owned by the user; it is stat-ed here and read only at the
# moment of typing), --out must be new or empty. A refusal exits non-zero before the app starts and before anything is written.
# Privacy in real mode: no raw app text is printed (a fixed template, a count, or the text's length and sha256; the full text goes to
# owner-only/notice-texts.txt, which agents must not open), no screenshot, the app's stdout and stderr are never read, and the key is never
# printed, logged, hashed, recorded, put in argv or in the environment of a child process; it reaches the browser only through the
# DevTools Input.insertText call, and the typed length is compared with the file's length without either being printed.
# Launch with core dumps off (ulimit -c 0): the key is in memory while it is typed.
# A synthetic rehearsal refuses real inputs and the real key file, and never clicks "Run the enrichment" with a key in the box.
#
# The frozen settings (KIT-443 BIND item 5, Revision 3 T2): the shipped integration defaults, left as the app shows them (5 factors,
# permutation association test with BH, remove_before_training none, training seeds 5, missing samples kept, RNA minimum expression);
# one training; Factor1; one request per STRING data set; one export (pre3-panel-e.R's declared factor Factor1, top 50, 177 x 150 mm).
# The driver changes no setting of the Model, Results or Enrichment tabs except the Enrichment tab's data set, the reference-route box
# and (in the app's own reaction to that box) the STRING species; each is listed in the run record.

local({
  argv <- commandArgs(trailingOnly = TRUE)
  allowed <- c("app", "p3-dir", "p2-dir", "out", "label", "synthetic", "timeout-minutes", "stop-after", "key-file")
  given <- sub("^--", "", argv[grepl("^--", argv)])
  if (length(setdiff(given, allowed))) {
    message("argument(s) not understood: ", paste(setdiff(given, allowed), collapse = ", "))
    quit(save = "no", status = 1L)
  }
})

# The P3 driver's plumbing (browser, app start, waits, clicks, ceiling, notice handling), unchanged and pinned.
P46_P3_SHA <- "e0f9ab2c55d5c5e1a072bdc33b3b0a511440fcfe9b0aab75c84c1655d21e8d68"
P46_PRE3_SHA <- "b4c4556f10403be8a46f0399cc78d7ecb4ee6041d82abb551645690d4b9bf996"
P46_BIND <- "8eae24cbb2df18c33d9afd96210d1cbed4828a5b"
P46_SELF <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
P46_DIR <- dirname(normalizePath(P46_SELF))
P46_SHA256 <- function(path) strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ", fixed = TRUE)[[1L]][[1L]]
if (!identical(P46_SHA256(file.path(P46_DIR, "p3-gui-driver.R")), P46_P3_SHA)) {
  message("p3-gui-driver.R is not the pinned file")
  quit(save = "no", status = 1L)
}
Sys.setenv(P3_NO_MAIN = "1")
source(file.path(P46_DIR, "p3-gui-driver.R"))

# The pinned inputs (sha256 of the P3 run p3-real-1 and the P2 run 50160550823, from their own records).
P46_PINS <- c(
  "proteomics/da_proteomics.parquet" = "b421a6a3db5faa6be627ccfe64b76dc20d176e18b1ca903991d8dcc44852a781",
  "proteomics/features_proteomics.parquet" = "5270c557a6acfb121db45ddcb8572073102e157b8acfb97553bc250f8847dc0e",
  "proteomics/integration_input.json" = "644a5bfaa21aba939c2747a975408bf74370e534daada8ebba33e9dd62af0a81",
  "proteomics/matrix_proteomics.parquet" = "3aff233c31080ba73cab051d09942ba254369b6d8ea250837e070e509e03b446",
  "proteomics/samples.parquet" = "a29aabaf388731224402fd7344731fbf6e431fa3cc9ca8ae88f0ecfdefaa14da",
  "metabolomics/features_metabolomics_GC-MS.parquet" = "8c2d0dbfc8c57b65ffde2787539f7369db975fcb2e39d291889b170f90bbd9da",
  "metabolomics/features_metabolomics_LC-MS.parquet" = "419d577f0c6fb4d43f24952f468e9fe7bf0eb48828e7e1f1cd8e19532755a604",
  "metabolomics/integration_input.json" = "e96b2e0c042d2bf511e81c1e4c6b412de2dbb569d1250a2029c40a53e7857e42",
  "metabolomics/matrix_metabolomics_GC-MS.parquet" = "8960a51cba10e7fdc6bb0cfac6bffedcf586062594474ec76b5ed477d5187dbe",
  "metabolomics/matrix_metabolomics_LC-MS.parquet" = "68707be3ec3bd2b527fdf2ee66752e9b0cd85250ff6c20ff430e5eb42d104807",
  "metabolomics/samples.parquet" = "f8b3ff078f3f3b78795ba5ee117c1338e3d3b9f89e8dfa00a142039cff5d2dba",
  "transcriptomics/da_transcriptomics.parquet" = "eadcf807952ac99a8a8141eea270b3a6a8721c242ddc77dc9800bb6401d2417d",
  "transcriptomics/features_transcriptomics.parquet" = "9007d8b808d5e568462654c12c216a445c67f6a82e62add97d0dc664003dcf8e",
  "transcriptomics/integration_input.json" = "1ff22226c5b78f7f6cfa40068ea10dfdadcee9ac4c0caada9c751442cba2c7a7",
  "transcriptomics/matrix_transcriptomics.parquet" = "20d04f652b07cee901b6d391e12ba545498fe61ee346d850a9c7b7b28832ce55",
  "transcriptomics/samples.parquet" = "2d257153e5de0cee7e45579035fa2a3d009a5076889b0c3f86fa2b4061087716")
P46_KEY_FILE <- file.path(path.expand("~"), ".config", "multischolar", "string_key")
P46_LABEL <- "fig6-integration"

P46 <- local({
  argv <- commandArgs(trailingOnly = TRUE)
  option <- function(name, default = NULL) {
    at <- match(paste0("--", name), argv)
    if (is.na(at)) default else argv[[at + 1L]]
  }
  list(p3dir = option("p3-dir"), p2dir = option("p2-dir"), key_file = option("key-file"), label_given = !is.null(option("label")),
    key_given = !is.null(option("key-file")))
})
if (is.null(P3$label) || !P46$label_given) P3$label <- P46_LABEL
P3$timeout_given <- !is.na(match("--timeout-minutes", commandArgs(trailingOnly = TRUE)))
if (!P3$timeout_given) P3$timeout_minutes <- 240
p46_started_at <- Sys.time()

# ---------------------------------------------------------------------------------------------------------------
# Records (this driver's own step table)
# ---------------------------------------------------------------------------------------------------------------

p3_record <- function(step, outcome, detail = "", seconds = NA_real_) {
  row <- data.frame(step = step, outcome = outcome, seconds = round(seconds, 1), at_s = round(p3_elapsed(), 1), detail = detail,
    stringsAsFactors = FALSE)
  p3_log <<- rbind(p3_log, row)
  cat(sprintf("[%7.1fs] %-36s %-5s %s\n", p3_elapsed(), step, outcome, detail))
  if (isTRUE(P3$writable)) utils::write.table(p3_log, file.path(P3$out, "p46-steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(row)
}

# Every wait is capped at the wall time that is left (P46D-05); at the ceiling a wait ends after one second and the step stops.
p46_cap <- function(seconds) max(1, min(seconds, p3_remaining()))
p46_click_uncapped <- p3_click
p3_click <- function(selector, timeout = 60) p46_click_uncapped(selector, p46_cap(timeout))

W <- function(x) paste0("integration_workflow-", x)
p46_tab <- function(name) p3_click(sprintf("#%s a[data-value=\"%s\"]", W("integration_tabs"), name))
p46_nums <- function(x) as.numeric(gsub(",", "", x))

# One table of the page as a list of character vectors (header row first).
p46_table <- function(id) {
  raw <- p3_js(sprintf(paste0("JSON.stringify(Array.from(document.querySelectorAll('#%s tr')).map(function(r){",
    "return Array.from(r.children).map(function(c){return c.innerText.trim();});}))"), W(id)))
  lapply(jsonlite::fromJSON(raw, simplifyVector = FALSE), unlist)
}
p46_table_df <- function(id) {
  rows <- p46_table(id)
  if (length(rows) < 2L) return(NULL)
  out <- as.data.frame(do.call(rbind, rows[-1L]), stringsAsFactors = FALSE)
  names(out) <- rows[[1L]]
  out
}
p46_radio <- function(id) p3_js(sprintf(paste0("(function(){var e=document.querySelector('input[name=\"%s\"]:checked');",
  "return e?e.value:'none-checked';})()"), id))
p46_value <- function(id) p3_js(sprintf("(function(){var e=document.getElementById(%s);return e?String(e.value):'absent';})()", p3_q(id)))

# Wait until a status area shows a success or a refusal; returns "ok" or "refused".
p46_outcome <- function(id, ok_pattern, timeout, what) {
  timeout <- p46_cap(timeout)
  p3_wait(sprintf(paste0("(function(){var e=document.getElementById(%s);if(!e)return false;",
    "return /%s/.test(e.innerText)||e.querySelector('.alert-danger')!==null;})()"), p3_q(W(id)), ok_pattern), what, timeout)
  if (isTRUE(p3_js(sprintf("document.getElementById(%s).querySelector('.alert-danger')!==null", p3_q(W(id)))))) "refused" else "ok"
}

# The whitelist reader of the Enrichment result: only the counts of the app's own sentences, never a feature name.
p46_enrich_numbers <- function(lines) {
  rules <- list(
    list("^(Factor[0-9]+) in ([A-Za-z0-9_-]+) against STRING \\(STRING ([0-9.]+)\\)\\.$", function(m) sprintf("%s in %s, release %s", m[2], m[3], m[4])),
    list("^Features: ([0-9,]+) measured, ([0-9,]+) ranked, ([0-9,]+) left out for too few samples, ([0-9,]+) left out for no spread, ([0-9,]+) internal standards left out\\.$",
      function(m) sprintf("features measured %s, ranked %s, too few samples %s, no spread %s, internal standards %s", m[2], m[3], m[4], m[5], m[6])),
    list("^([0-9,]+) of ([0-9,]+) features \\(([0-9]+)%\\) could be matched to a STRING identifier of .+; ([0-9,]+) matched more than one entry and were left out; ([0-9,]+) had no match; ([0-9,]+) were set aside because several features share one identifier\\.$",
      function(m) sprintf("bridge resolved %s of %s (%s%%), ambiguous %s, no match %s, set aside %s", m[2], m[3], m[4], m[5], m[6], m[7])),
    list("^Only ([0-9]+)% of the features could be matched", function(m) sprintf("app warning: only %s%% matched", m[2])),
    list("^Sent to STRING: ([0-9,]+) identifiers\\. STRING's name look-up has an entry for ([0-9,]+) of them and none for ([0-9,]+)\\.$",
      function(m) sprintf("sent %s, recognised %s, unrecognised %s", m[2], m[3], m[4])),
    list("^STRING returned ([0-9,]+) terms, of them ([0-9,]+) publications\\.$", function(m) sprintf("STRING returned %s terms, %s publications", m[2], m[3])),
    list("^No term or pathway passed the threshold\\.$", function(m) "no term passed the threshold"))
  out <- character()
  for (line in lines) for (rule in rules) {
    m <- regmatches(line, regexec(rule[[1L]], line))[[1L]]
    if (length(m)) { out <- c(out, rule[[2L]](m)); break }
  }
  out
}

# The same readers checked offline against the package's own sentence templates (so a wording change cannot silently blank the output).
p46_selftest_parser <- function() {
  texts <- get("integrationGuiTexts", asNamespace("MultiScholaR"))()
  lines <- c(sprintf(texts[["enrich_done"]], "Factor1", "proteomics", "STRING", "STRING 12.5"),
    sprintf(texts[["enrich_counts"]], 300L, 250L, 5L, 3L, 0L),
    sprintf(texts[["enrich_reference"]], 200L, 250L, 80, "Staphylococcus aureus NCTC 8325", 7L, 30L, 13L),
    sprintf(texts[["enrich_reference_floor"]], 40), sprintf(texts[["enrich_string_lookup"]], 200L, 190L, 10L),
    sprintf(texts[["enrich_string_tests"]], "1,234", "56"), texts[["enrich_none"]], "Direction: the factor is oriented so that its largest weight (SOMEGENE in proteomics) is positive")
  got <- p46_enrich_numbers(lines)
  want <- c("Factor1 in proteomics, release 12.5", "features measured 300, ranked 250, too few samples 5, no spread 3, internal standards 0",
    "bridge resolved 200 of 250 (80%), ambiguous 7, no match 30, set aside 13", "app warning: only 40% matched",
    "sent 200, recognised 190, unrecognised 10", "STRING returned 1,234 terms, 56 publications", "no term passed the threshold")
  if (!identical(got, want)) stop("the Enrichment result reader does not match the package's sentence templates")
  p46_selftest_classes()
  invisible(TRUE)
}

# The STRING refusal classes (P46D-02): the app shows an enrichment refusal's class sentence (and an optional " (detail)") in a <code>
# element. Each template of the package's own table becomes an anchored pattern (%s and %d match anything), so the class is read from the
# fixed package vocabulary and no app text is printed. RESULT: the answer or a refusal the pre-registration treats as a finding;
# INSTRUMENT FAILURE: the service did not answer (no result kept); MECHANICS: nothing was sent or the request was not valid.
P46_RESULT_CLASSES <- c("too_few_mapped", "no_overlap", "no_testable_set", "too_few_complete")
P46_INSTRUMENT_CLASSES <- c("service_unreachable", "service_failed", "service_timeout")
p46_class_group <- function(class) {
  if (class %in% P46_RESULT_CLASSES || grepl("^reference_route_", class)) "RESULT"
  else if (class %in% P46_INSTRUMENT_CLASSES) "INSTRUMENT FAILURE"
  else "MECHANICS"
}
p46_refusal_patterns <- function() {
  table <- get("INTEGRATION_ENRICHMENT_REFUSALS", asNamespace("MultiScholaR"))
  escaped <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", gsub("\\s+", " ", trimws(table)))
  patterns <- paste0("^", gsub("%[sd]", ".*", escaped), "( \\(.*\\))?$")
  names(patterns) <- sub("^integration_enrichment_", "", names(table))
  patterns
}
# list(class, group) of the text of a refusal's <code>; text that matches no template (or more than one) is "unclassified" MECHANICS.
p46_classify <- function(detail, patterns = p46_refusal_patterns()) {
  detail <- gsub("\\s+", " ", trimws(detail))
  hit <- names(patterns)[vapply(patterns, function(p) grepl(p, detail), logical(1))]
  class <- if (length(hit) == 1L) hit else "unclassified"
  list(class = class, group = p46_class_group(class))
}
p46_selftest_classes <- function() {
  table <- get("INTEGRATION_ENRICHMENT_REFUSALS", asNamespace("MultiScholaR"))
  patterns <- p46_refusal_patterns()
  for (i in seq_along(table)) {
    want <- names(patterns)[[i]]
    filled <- gsub("%s", "something", gsub("%d", "7", gsub("\\s+", " ", trimws(table[[i]]))))
    for (text in c(filled, paste0(filled, " (a detail (with brackets))"))) {
      got <- p46_classify(text, patterns)
      if (!identical(got$class, want)) stop(sprintf("the refusal class reader maps the template '%s' to '%s'", want, got$class))
    }
  }
  want <- c(service_timeout = "INSTRUMENT FAILURE", service_unreachable = "INSTRUMENT FAILURE", service_failed = "INSTRUMENT FAILURE",
    too_few_mapped = "RESULT", no_overlap = "RESULT", reference_route_no_string = "RESULT", no_testable_set = "RESULT", too_few_complete = "RESULT",
    key_missing = "MECHANICS", parameters_invalid = "MECHANICS", no_model = "MECHANICS", test_not_offered = "MECHANICS")
  for (class in names(want)) if (!identical(p46_class_group(class), unname(want[[class]]))) stop("the refusal group of ", class, " is not ", want[[class]])
  if (!identical(p46_classify("some other sentence", patterns), list(class = "unclassified", group = "MECHANICS"))) stop("unmatched text is not unclassified")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------------------------
# The STRING key: typed from the owner's file, never shown
# ---------------------------------------------------------------------------------------------------------------

p46_key_box <- function() W("enrichment-string_key")
p46_key_length <- function() as.integer(p3_js(sprintf("(function(){var e=document.getElementById(%s);return e?e.value.length:-1;})()", p3_q(p46_key_box()))))
p46_clear_key_box <- function() p3_js(sprintf(paste0("(function(){var e=document.getElementById(%s);if(e){e.value='';",
  "e.dispatchEvent(new Event('input',{bubbles:true}));}return true;})()"), p3_q(p46_key_box())))

# Types the key (the first line of `file`) into the app's key box with the DevTools insertText call and checks that the box now holds a
# value of the file's length. Any failure is reported without detail. Returns TRUE; the key is not returned or kept.
p46_type_key <- function(file) {
  p3_wait_for(p3_id(p46_key_box()), 60)
  if (!identical(p46_key_length(), 0L)) stop("the key box is not empty before typing", call. = FALSE)
  expected <- NA_integer_
  failed <- tryCatch({
    key <- trimws(readLines(file, n = 1L, warn = FALSE))
    expected <- nchar(key)
    if (!isTRUE(expected >= 1L)) stop("empty")
    p3_js(sprintf("document.getElementById(%s).focus()", p3_q(p46_key_box())))
    p3_session$Input$insertText(text = key)
    FALSE
  }, error = function(e) TRUE)
  key <- NULL
  if (failed) { try(p46_clear_key_box(), silent = TRUE); stop("typing the STRING key failed (details withheld)", call. = FALSE) }
  Sys.sleep(0.5)
  typed <- p46_key_length()
  if (!identical(typed, as.integer(expected))) {
    try(p46_clear_key_box(), silent = TRUE)
    stop("the key box does not hold a value of the key file's length (nothing was sent)", call. = FALSE)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------------------------------------------
# Locks and input checks
# ---------------------------------------------------------------------------------------------------------------

p46_input_files <- function(p3dir, p2dir) {
  folders <- c(proteomics = file.path(p3dir, "integration", "proteomics"), transcriptomics = file.path(p2dir, "integration", "transcriptomics"),
    metabolomics = file.path(p2dir, "integration", "metabolomics"))
  rows <- lapply(names(folders), function(omic) {
    if (!dir.exists(folders[[omic]])) stop("no integration folder for ", omic, call. = FALSE)
    files <- sort(list.files(folders[[omic]]))
    data.frame(omic = omic, file = files, rel = paste0(omic, "/", files), path = file.path(folders[[omic]], files),
      sha256 = vapply(file.path(folders[[omic]], files), P46_SHA256, ""), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

p46_lock <- function() {
  if (is.null(P3$app) || is.null(P46$p3dir) || is.null(P46$p2dir) || is.null(P3$out))
    stop("usage: p46-gui-driver.R --app <app folder> --p3-dir <folder> --p2-dir <folder> --out <new folder>", call. = FALSE)
  if (dir.exists(P3$out) && length(list.files(P3$out, all.files = TRUE, no.. = TRUE)) > 0L)
    stop("--out must be a new or empty folder; it is left untouched", call. = FALSE)
  files <- p46_input_files(P46$p3dir, P46$p2dir)
  version_file <- file.path(normalizePath(P3$app), "resources", "VERSION.json")
  version <- if (file.exists(version_file)) jsonlite::fromJSON(version_file) else list()
  key_file <- P46$key_file %||% P46_KEY_FILE
  # the key file is only looked at (stat), never opened here
  info <- file.info(key_file)
  key_ok <- !is.na(info$size) && !isTRUE(info$isdir) && identical(format(info$mode), "600") && info$size > 0 &&
    identical(as.character(info$uname), as.character(Sys.info()[["effective_user"]]))
  pre3 <- file.path(P46_DIR, "pre3-panel-e.R")
  if (!identical(P46_SHA256(pre3), P46_PRE3_SHA)) stop("pre3-panel-e.R is not the pinned BIND file", call. = FALSE)
  if (P3$real) {
    if (!identical(P3$timeout_minutes, 240) || P3$timeout_given) stop("real mode fixes the ceiling at 240 minutes and takes no --timeout-minutes", call. = FALSE)
    if (!is.null(P3$stop_after)) stop("real mode refuses --stop-after", call. = FALSE)
    if (P46$label_given) stop("real mode refuses --label", call. = FALSE)
    if (P46$key_given) stop("real mode takes the key only from ~/.config/multischolar/string_key", call. = FALSE)
    if (!identical(sort(files$rel), sort(names(P46_PINS))) || !identical(unname(files$sha256[match(names(P46_PINS), files$rel)]), unname(P46_PINS)))
      stop("the input files are not exactly the pinned files", call. = FALSE)
    if (!identical(version$package_commit, P46_BIND)) stop("the installed app's VERSION.json does not name the BIND package commit 8eae24cbb", call. = FALSE)
    if (!key_ok) stop("the STRING key file is missing, empty, not a regular file of mode 600 or not owned by the user", call. = FALSE)
  } else {
    # the samples tables are the design table's and may coincide with the real ones; every data file must differ
    if (any(files$sha256[!grepl("samples\\.parquet$", files$rel)] %in% P46_PINS)) stop("a --synthetic rehearsal refuses the real inputs", call. = FALSE)
    if (identical(normalizePath(key_file, mustWork = FALSE), normalizePath(P46_KEY_FILE, mustWork = FALSE)))
      stop("a --synthetic rehearsal refuses the real key file", call. = FALSE)
    if (!is.null(P46$key_file) && !key_ok) stop("the key file of the rehearsal is not a regular file of mode 600 owned by the user", call. = FALSE)
  }
  list(files = files, version_file = version_file, version = version, pre3 = pre3,
    key_file = if (key_ok && (P3$real || P46$key_given)) key_file else NULL)
}

# ---------------------------------------------------------------------------------------------------------------
# The steps
# ---------------------------------------------------------------------------------------------------------------

p46_stores <- function(project) {
  dirs <- list.dirs(file.path(project, "scripts", "integration"), recursive = FALSE, full.names = TRUE)
  dirs[grepl("^[.]integration-native-", basename(dirs))]
}

p46_child_env <- function() {
  steering <- "^(PATH|RHOME|R_.*|RTOOLS.*|RETICULATE_.*|PYTHON.*|CONDA_.*|VIRTUAL_ENV|BASILISK_.*|LD_LIBRARY_PATH|MSR_LIFECYCLE_.*|CHROMOTE_.*)$"
  keep <- Sys.getenv()
  keep <- keep[!grepl(steering, names(keep), ignore.case = TRUE)]
  c(as.list(keep), PATH = "/usr/local/bin:/usr/bin:/bin")
}

p46_main <- function() {
  checked <- p46_lock()
  dir.create(P3$out, recursive = TRUE, showWarnings = FALSE)
  P3$writable <<- TRUE
  project <- file.path(normalizePath(P3$out), P3$label)
  files <- checked$files
  brave <- tryCatch(squash(system2(Sys.getenv("CHROMOTE_CHROME", "brave"), "--version", stdout = TRUE, stderr = FALSE)[1L]), error = function(e) "version not read")
  p3_record("run record", "ok", paste0("driver sha256=", P46_SHA256(P46_SELF), "; p3 driver sha256=", P46_P3_SHA, "; pre3-panel-e.R sha256=", P46_PRE3_SHA,
    "; mode=", if (P3$real) "real" else "synthetic", "; wall ceiling=", P3$timeout_minutes, " min; installed VERSION.json sha256=",
    if (file.exists(checked$version_file)) P46_SHA256(checked$version_file) else "missing", " package_commit=", checked$version$package_commit %||% "unknown",
    "; browser=", brave, "; chromote=", as.character(utils::packageVersion("chromote"))))
  p3_record("input hashes", "ok", paste(paste0(files$rel, "=", files$sha256), collapse = "; "))
  p3_record("frozen inputs", if (P3$synthetic) "synthetic" else "ok", if (P3$real) paste(length(files$rel), "files equal the pinned sha256; the VERSION.json names the BIND package commit; the key file is a mode-600 regular file (not opened)") else
    "rehearsal on synthetic files; none equals a pinned hash")
  p3_record("settings touched", "ok", paste("Enrichment tab only: data set (proteomics, transcriptomics), 'Use the reference organism mapping' ticked, and the STRING species the app",
    "sets itself on that tick; every Model and Results setting is left at the app's default; Factor1 is the app's first factor"))
  p3_step("reader check", { p46_selftest_parser(); "the Enrichment result reader matches the package's sentence templates" })

  p3_step("start the app", { p3_start_browser(p3_start_app()); sprintf("the app's R pid %d", p3_app$get_pid()) })
  p3_step("choose integration", { p3_click(p3_testid("tile-integration")); "integration tile" })
  p3_step("new project", {
    p3_click(p3_testid("btn-start-analysis"))
    p3_set_text("experiment_label", P3$label)
    p3_set_text("project_dir", normalizePath(P3$out))
    p3_click(p3_testid("btn-confirm-setup"))
    p3_wait_for(p3_testid("integration-tab-import"), 90)
    p3_wait(sprintf("document.getElementById(%s)!==null", p3_q(W("import-rescan"))), "the Import tab", 60)
    sprintf("label %s", P3$label)
  })

  p3_step("place the four inputs in the project", {
    target <- file.path(project, "integration")
    if (!dir.exists(target)) stop("the project has no integration folder")
    for (omic in unique(files$omic)) {
      dir.create(file.path(target, omic), showWarnings = FALSE)
      rows <- files[files$omic == omic, ]
      if (!all(file.copy(rows$path, file.path(target, omic, rows$file)))) stop("a file could not be copied")
      if (!identical(vapply(file.path(target, omic, rows$file), P46_SHA256, "", USE.NAMES = FALSE), rows$sha256)) stop("a copied file differs from its source")
    }
    "the Import tab reads the project's own integration folder (it has no upload); the driver copies the 16 input files in, and each copy's sha256 equals its source's"
  })

  # --- P4: import ---------------------------------------------------------------------------------------------------
  p3_step("import: scan", {
    p3_click(p3_testid("integration-import-rescan"))
    p3_wait(sprintf("/Omics ready to combine: [0-9]+/.test((document.getElementById(%s)||{innerText:''}).innerText)", p3_q(W("import-scan_summary"))), "the scan", 60)
    said <- squash(p3_text(p3_id(W("import-scan_summary"))))
    if (!grepl("Omics ready to combine: 3\\. Not ready: 0\\.", said)) stop("the scan does not find three ready omics and none not ready: ", p3_describe(said))
    views <- p46_table_df("import-views_table")
    if (is.null(views) || !identical(sort(views[[1L]]), c("metabolomics_GC-MS", "metabolomics_LC-MS", "proteomics", "transcriptomics")))
      stop("the scan does not list the four data sets")
    want <- c("metabolomics_GC-MS" = "12", "metabolomics_LC-MS" = "12", proteomics = "12", transcriptomics = "11")
    if (!identical(unname(views[[5L]][match(names(want), views[[1L]])]), unname(want))) stop("the biological samples per data set are not 12, 12, 12 and 11 (gate I2)")
    paste(sprintf("%s: %s features, %s runs, %s biological samples", views[[1L]], views[[3L]], views[[4L]], views[[5L]]), collapse = "; ")
  })
  p3_step("import: commit", {
    p3_click(p3_id(W("import-import")), 600)
    result <- p46_outcome("import-import_status", "Imported [0-9]+ omics", 300, "the import")
    said <- squash(p3_text(p3_id(W("import-import_status"))))
    if (!identical(result, "ok") || !grepl("^Imported 3 omics: 4 data sets, [0-9]+ runs, 12 biological samples\\.", said))
      stop("the import did not give three omics, four data sets and 12 biological samples: ", p3_describe(said))
    p3_assert_no_error_notification("import")
    said
  })
  p3_step("gate I3: the inputs' models", {
    notes <- character()
    for (omic in c("proteomics", "transcriptomics")) {
      manifest <- jsonlite::fromJSON(file.path(project, "integration", omic, "integration_input.json"), simplifyVector = FALSE)
      da <- manifest$differential_analysis
      if (!identical(da$status, "current")) stop(omic, ": the differential analysis status is not current")
      if (!identical(da$model$formula, "~ 0 + group + batch")) stop(omic, ": the model's formula is not ~ 0 + group + batch")
      upid <- unique(as.character(as.data.frame(arrow::read_parquet(file.path(project, "integration", omic, paste0("features_", omic, ".parquet")),
        col_select = "reference_upid"))$reference_upid))
      if (!identical(upid, "UP000008816")) stop(omic, ": reference_upid is not the single value UP000008816")
      notes <- c(notes, sprintf("%s: DA current, formula ~ 0 + group + batch, reference_upid UP000008816", omic))
    }
    paste(notes, collapse = "; ")
  })

  # --- P4: sample matching -----------------------------------------------------------------------------------------
  p3_step("matching: confirm", {
    p46_tab("alignment")
    p3_wait(sprintf("document.querySelector('#%s tbody tr')!==null", W("alignment-sample_table")), "the sample table", 60)
    rows <- p46_table_df("alignment-sample_table")
    if (nrow(rows) != 12L) stop(sprintf("the matching table has %d biological samples, not 12 (gate I2)", nrow(rows)))
    measured <- as.integer(rows[["Data sets measured"]])
    missing_at <- vapply(seq_len(nrow(rows)), function(i) paste(names(rows)[4:7][rows[i, 4:7] == "missing"], collapse = ","), "")
    if (!identical(rows[[1L]][measured < 4L], "Sera_4") || !identical(missing_at[measured < 4L], "transcriptomics") || any(measured[rows[[1L]] != "Sera_4"] != 4L))
      stop("the matching table is not 'Sera_4 missing in transcriptomics only' (gate I2)")
    if (!identical(as.integer(table(rows[["Group"]])[c("RPMI", "Sera")]), c(6L, 6L))) stop("the groups are not 6 RPMI and 6 Sera")
    p3_click(p3_id(W("alignment-confirm")), 300)
    result <- p46_outcome("alignment-confirm_status", "Sample table confirmed", 120, "the confirmation")
    if (!identical(result, "ok")) stop("the sample table was not confirmed")
    "12 biological samples, 6 RPMI and 6 Sera, Sera_4 missing in transcriptomics only; confirmed"
  })

  # --- P4: model ---------------------------------------------------------------------------------------------------
  p3_step("model: train once", {
    p46_tab("model")
    p3_wait(sprintf("/available|ready|installed|software/i.test((document.getElementById(%s)||{innerText:''}).innerText)||document.querySelector('#%s .alert-success')!==null",
      p3_q(W("model-readiness")), W("model-readiness")), "the software check", 120)
    if (!isTRUE(p3_js(sprintf("document.querySelector('#%s .alert-success')!==null", W("model-readiness"))))) stop("the software check is not ready")
    declared <- c(num_factors = p46_value(W("model-param_num_factors")), training_seeds = p46_value(W("model-param_training_seeds")),
      remove_before_training = p46_radio(W("model-param_remove_before_training")), seed = p46_value(W("model-param_seed")),
      support_check = as.character(p3_js(sprintf("document.getElementById(%s).checked", p3_q(W("model-param_support_check"))))))
    if (!identical(unname(declared[c("num_factors", "training_seeds", "remove_before_training", "support_check")]), c("5", "5", "none", "TRUE")))
      stop("the Model settings are not the declared defaults (5 factors, 5 training seeds, remove_before_training none, support check on): ", paste(declared, collapse = ","))
    p3_click(p3_id(W("model-run")), 3600)
    result <- p46_outcome("model-run_status", "Model trained at", min(3600, max(p3_remaining(), 1)), "the model")
    if (!identical(result, "ok")) stop("the model was not trained: ", p3_describe(squash(p3_text(p3_id(W("model-run_status"))))))
    p3_assert_no_error_notification("model")
    summary <- squash(p3_text(p3_id(W("model-result"))))
    pick <- function(re) { m <- regmatches(summary, regexec(re, summary))[[1L]]; if (length(m)) m[-1L] else NA_character_ }
    settled <- pick("Training settled after ([0-9]+) rounds")
    factors <- pick("Factors in the model: ([0-9]+) \\(asked for: ([0-9]+)\\)")
    samples <- pick("Biological samples in the model: ([0-9]+); measured in every data set: ([0-9]+)")
    if (!identical(unname(factors[1L]), "5")) stop("the model does not hold 5 factors")
    sprintf("defaults: %s; training settled after %s rounds; factors %s of %s asked; biological samples %s, measured in every data set %s",
      paste(names(declared), declared, sep = "=", collapse = ", "), settled[1L], factors[1L], factors[2L], samples[1L], samples[2L])
  })

  # --- P4: results -------------------------------------------------------------------------------------------------
  p3_step("results: read and save", {
    p46_tab("results")
    p3_wait(sprintf("/Results of the model trained at/.test((document.getElementById(%s)||{innerText:''}).innerText)", p3_q(W("results-results_status"))), "the Results tab", 180)
    settings <- c(association_test = p46_radio(W("results-param_association_test")), p_adjust_method = p46_radio(W("results-param_p_adjust_method")))
    if (!identical(unname(settings), c("permutation", "BH"))) stop("the Results settings are not permutation and BH")
    variance <- p46_table_df("results-variance_table")
    if (is.null(variance)) stop("the Results tab shows no variance table")
    views <- names(variance)[-1L]
    r2 <- sapply(variance[views], p46_nums)
    rownames(r2) <- variance[[1L]]
    summed <- rowSums(r2)
    largest <- names(summed)[which.max(summed)]
    lines <- c(sprintf("R2 percent per factor (rows) and data set: %s", paste(views, collapse = " | ")),
      vapply(rownames(r2), function(f) sprintf("  %s: %s (summed %.2f)", f, paste(sprintf("%.2f", r2[f, ]), collapse = " | "), summed[[f]]), ""))
    cat(lines, sep = "\n")
    # the factor-level tables (support, medium association, pairing association) go to the work folder, not the console
    # (the pairing table is not scraped: its header has fewer cells than its rows; the saved factor_batch_pairing_association.tsv is the source)
    texts <- vapply(c("support_table", "association_table", "stability_table"), function(id) paste(vapply(p46_table(paste0("results-", id)), paste, "", collapse = " | "), collapse = "\n"), "")
    p3_write_text("p46-factor-tables.txt", c(unlist(lapply(names(texts), function(n) c(paste("==", n), texts[[n]], ""))),
      "== pairing_table", "not scraped; see results/integration/mofa/tables/factor_batch_pairing_association.tsv in the project", ""))
    p3_click(p3_id(W("results-save")), 600)
    result <- p46_outcome("results-save_status", "Saved at", 300, "the Results save")
    if (!identical(result, "ok")) stop("the Results were not saved")
    tables <- list.files(file.path(project, "results", "integration", "mofa", "tables"), pattern = "^factor_batch_pairing_association\\.tsv$", full.names = TRUE)
    if (length(tables) != 1L) stop("factor_batch_pairing_association.tsv was not written (gate I3)")
    pairing <- utils::read.delim(tables, stringsAsFactors = FALSE)
    n_factors <- nrow(variance)
    gate <- nrow(pairing) == n_factors && all(pairing$status == "tested") && all(pairing$permutations == 720) && all(abs(pairing$p_floor - 1 / 720) < 1e-9) &&
      all(pairing$test == "within_medium_repairing") && all(pairing$adjusted_over == n_factors)
    if (!gate) stop("the pairing table fails the I3 gate (tested, 720 arrangements, floor 1/720, within-medium re-pairing, adjusted over the factors)")
    paste0("settings ", paste(names(settings), settings, sep = "=", collapse = ", "), "; gate I3 pairing table: ", n_factors, " rows, all tested, 720 arrangements, floor 1/720, ",
      "BH over ", n_factors, "; Factor1 ", if (identical(largest, "Factor1")) "has" else "does NOT have", " the largest summed variance explained (order: ",
      paste(names(sort(summed, decreasing = TRUE)), collapse = " > "), "); the factor tables (not the pairing table) are in p46-factor-tables.txt")
  })

  # --- P5: STRING ---------------------------------------------------------------------------------------------------
  string_view <- function(view) {
    p46_tab("enrichment")
    p3_wait(sprintf("document.getElementById(%s)!==null", p3_q(W("enrichment-run"))), "the Enrichment tab", 60)
    p3_set_select(W("enrichment-factor"), "Factor1")
    p3_set_select(W("enrichment-view"), view)
    Sys.sleep(1.5); p3_idle(60)
    if (!identical(p46_value(W("enrichment-database")), "string")) stop(view, ": the database is not STRING")
    if (!identical(p46_value(W("enrichment-factor")), "Factor1")) stop("the factor is not Factor1")
    if (!isTRUE(p3_js(sprintf("document.getElementById(%s)!==null", p3_q(W("enrichment-reference_route")))))) stop(view, ": the reference organism box is not offered")
    p3_set_checkbox(W("enrichment-reference_route"), TRUE)
    Sys.sleep(1); p3_idle(60)
    species <- p46_value(W("enrichment-string_species"))
    if (!identical(species, "93061")) stop(view, ": the STRING species the app set is not 93061")
    species
  }
  string_outcome <- list()
  p7_result <- NULL
  # Sets the outcome column of a step's row (the P3 step wrapper writes "ok").
  set_outcome <- function(step, outcome) {
    p3_log$outcome[p3_log$step == step] <<- outcome
    if (isTRUE(P3$writable)) utils::write.table(p3_log, file.path(P3$out, "p46-steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("          %s outcome: %s\n", step, outcome))
  }
  # list(group, class, text): RESULT / INSTRUMENT FAILURE / MECHANICS (P46D-02); the class is the package's own vocabulary.
  string_result <- function(view) {
    outcome <- p46_outcome("enrichment-result", "STRING returned|No term or pathway|against STRING", min(2700, max(p3_remaining(), 1)), paste("the STRING answer for", view))
    lines <- strsplit(p3_text(p3_id(W("enrichment-result"))), "\n")[[1L]]
    lines <- squash(lines[nzchar(trimws(lines))])
    if (identical(outcome, "ok")) {
      terms <- squash(p3_text(sprintf("#%s .dataTables_info", W("enrichment-terms"))))
      rows <- regmatches(terms, regexec("of ([0-9,]+) entries", terms))[[1L]]
      numbers <- p46_enrich_numbers(lines)
      return(list(group = "RESULT", class = if ("no term passed the threshold" %in% numbers) "empty_table" else "answer",
        text = paste(c(numbers, if (length(rows)) paste("terms table rows", rows[2L]) else "terms table info not found"), collapse = "; ")))
    }
    text <- paste(lines, collapse = " ")
    detail <- squash(p3_js(sprintf("(function(){var c=document.querySelector('#%s code');return c?c.textContent:'';})()", W("enrichment-result"))))
    if (P3$writable && P3$real) {
      dir.create(file.path(P3$out, "owner-only"), showWarnings = FALSE)
      cat(view, ": ", text, " | ", detail, "\n", file = file.path(P3$out, "owner-only", "notice-texts.txt"), append = TRUE)
    }
    cl <- p46_classify(detail)
    list(group = cl$group, class = cl$class, text = if (identical(cl$class, "unclassified")) p3_describe(paste(text, detail)) else
      sprintf("refusal text sha256 %s", p3_sha256_text(squash(detail))))
  }
  string_step <- function(view) {
    species <- string_view(view)
    if (P3$real) {
      p46_type_key(checked$key_file)
      p3_click(p3_id(W("enrichment-run")), 2700)
      if (!identical(p46_key_length(), 0L)) { p46_clear_key_box(); stop("the key box was not emptied by the app") }
      result <- string_result(view)
      string_outcome[[view]] <<- result
      paste0("one request set sent; STRING species ", species, "; ", result$group, " (", result$class, "): ", result$text)
    } else {
      # rehearsal: only the refusal path (an empty key box) and, for the first data set, the typing check; nothing is sent
      if (!identical(p46_key_length(), 0L)) stop("the key box is not empty")
      p3_click(p3_id(W("enrichment-run")), 300)
      refused <- p46_outcome("enrichment-result", "The enrichment was not run", 60, "the refusal")
      if (!identical(refused, "refused")) stop("the empty-key path did not refuse")
      detail <- squash(p3_js(sprintf("(function(){var c=document.querySelector('#%s code');return c?c.textContent:'';})()", W("enrichment-result"))))
      cl <- p46_classify(detail)
      if (!identical(cl$class, "key_missing") || !identical(cl$group, "MECHANICS")) stop("the empty-key refusal is not classified key_missing / MECHANICS")
      string_outcome[[view]] <<- list(group = "REHEARSAL", class = cl$class)
      typing <- if (identical(view, "proteomics") && !is.null(checked$key_file)) {
        p46_type_key(checked$key_file); p46_clear_key_box()
        if (!identical(p46_key_length(), 0L)) stop("the key box was not cleared")
        "canary typed, length checked, cleared; not sent"
      } else "no typing check"
      sprintf("REHEARSAL, nothing sent: species %s; empty key refused; classified %s / %s; %s", species, cl$class, cl$group, typing)
    }
  }
  for (view in c("proteomics", "transcriptomics")) local({
    step <- paste("STRING:", view)
    p3_step(step, string_step(view))
    group <- string_outcome[[view]]$group
    set_outcome(step, group)
  })

  # --- the record, then close the app (the store must be at rest for P6) ---------------------------------------------
  p3_step("record: save", {
    p46_tab("record")
    p3_click(p3_id(W("record-save")), 600)
    result <- p46_outcome("record-record_status", "Saved at", 600, "the Record save")
    said <- squash(p3_text(p3_id(W("record-record_status"))))
    if (!identical(result, "ok")) stop("the record was not saved: ", p3_describe(said))
    count <- regmatches(said, regexec("^Saved at [0-9: -]+: ([0-9]+) files", said))[[1L]]
    sprintf("record bundle saved, %s files", if (length(count)) count[2L] else "?")
  })
  p3_step("close the app", {
    stores <- p46_stores(project)
    try(p3_session$close(), silent = TRUE)
    Sys.sleep(5)
    if (!is.null(p3_app) && p3_app$is_alive()) p3_app$kill_tree()
    p3_app <<- NULL
    p3_session <<- NULL
    Sys.sleep(2)
    if (length(stores) != 1L) stop(sprintf("the project holds %d integration stores, not 1", length(stores)))
    "the browser and the app's R are closed; one integration store in the project"
  })

  # --- P6: the PRE-3 export --------------------------------------------------------------------------------------
  p3_step("P6: panel E export (pre3-panel-e.R)", {
    stores <- p46_stores(project)
    if (length(stores) != 1L) stop("not exactly one integration store")
    rscript <- file.path(normalizePath(P3$app), "resources", "runtime", "bin", "Rscript")
    panel <- file.path(normalizePath(P3$out), "panel-e")
    run <- processx::run(rscript, c("--vanilla", checked$pre3, "--store", stores, "--out", panel), env = unlist(p46_child_env()), error_on_status = FALSE,
      timeout = p46_cap(1800), wd = normalizePath(P3$out))
    lines <- c(strsplit(run$stdout, "\n")[[1L]], strsplit(run$stderr, "\n")[[1L]])
    kept <- grep("^(Store created|Model id|Page )", lines, value = TRUE)
    # P7's own bound is a result: fewer than 10 tested pairs (cor_refusal_too_few), read from the package's template
    template <- get("integrationGuiTexts", asNamespace("MultiScholaR"))()[["cor_refusal_too_few"]]
    few <- gsub("%d", "[0-9]+", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", gsub("\\s+", " ", trimws(template))))
    said <- squash(paste(lines, collapse = " "))
    if (!identical(run$status, 0L) && grepl(few, said)) {
      p7_result <- sub(paste0("^.*?(", few, ").*$"), "\\1", said, perl = TRUE)
      paste0("the package refused the export, a P7 RESULT (too few tested pairs): ", p7_result, "; ", paste(kept, collapse = "; "))
    } else {
      if (!identical(run$status, 0L)) {
        refused <- grep("^REFUSED: ", lines, value = TRUE)
        stop(sprintf("the export script exited %s: %s", format(run$status), if (length(refused)) p3_describe(sub("^REFUSED: ", "", refused[[1L]])) else "no refusal line"))
      }
      page <- grep("^Page [0-9.]+ x [0-9.]+ mm", lines, value = TRUE)
      sprintf("exit 0; %s; %s", paste(setdiff(kept, page), collapse = "; "), if (length(page)) sub("; the store.*$", "", page[[1L]]) else "page size not printed")
    }
  })
  if (!is.null(p7_result)) set_outcome("P6: panel E export (pre3-panel-e.R)", "RESULT")
  p3_step("P7: aggregates of the co-/anti-regulation export", if (!is.null(p7_result)) paste("RESULT: the package refused the co-/anti-regulation view:", p7_result) else {
    table <- list.files(file.path(P3$out, "panel-e", "results", "coregulation", "tables"), pattern = "^coregulation_summary_.*\\.tsv$", full.names = TRUE)
    if (length(table) != 1L) stop("the export's summary table is missing")
    s <- utils::read.delim(table, stringsAsFactors = FALSE, colClasses = "character")
    keep <- s[s$group %in% c("cells", "pairs", "statistics", "weight_sign"), ]
    for (set in c("all", "subset")) for (group in c("cells", "pairs", "statistics", "weight_sign")) {
      rows <- keep[keep$set == set & keep$group == group, ]
      if (nrow(rows)) cat(sprintf("  [%s] %s: %s\n", if (identical(set, "all")) "all tested pairs" else "top-50 subset (N = 50)", group,
        paste(sprintf("%s=%s", rows$item, rows$value), collapse = "; ")))
    }
    sprintf("%d aggregate rows (counts per cell, tested pairs, n, Pearson r, Spearman rho, agreement/kappa) printed above; file %s", nrow(keep), basename(table))
  })
  p3_step("records", {
    owner <- file.path(P3$out, "owner-only")
    all_files <- list.files(P3$out, recursive = TRUE, full.names = TRUE)
    all_files <- all_files[!grepl("/app-run/|/owner-only/|/\\.integration-native-|/\\.workflow-", all_files)]
    all_files <- all_files[!grepl("/p46-outputs\\.tsv$", all_files)]
    inventory <- data.frame(file = sub(paste0(normalizePath(P3$out), "/"), "", normalizePath(all_files), fixed = TRUE), bytes = file.size(all_files),
      sha256 = vapply(all_files, P46_SHA256, ""), stringsAsFactors = FALSE)
    utils::write.table(inventory, file.path(P3$out, "p46-outputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    sprintf("%d output files listed with sha256 in p46-outputs.tsv", nrow(inventory))
  })
  # The completion marker is the last thing written; a run that stops earlier has none.
  not_result <- Filter(function(v) !(v$group %in% c("RESULT", "REHEARSAL")), string_outcome)
  first <- if (!length(not_result)) (if (P3$real) "PASS" else "PASS (rehearsal; STRING not sent)") else
    paste0("COMPLETE; ", paste(sprintf("STRING %s: %s (%s)", names(not_result), vapply(not_result, `[[`, "", "group"), vapply(not_result, `[[`, "", "class")), collapse = "; "))
  p3_write_text("P46-RESULT.txt", c(first, sprintf("wall %.1f s", p3_elapsed()), paste("driver sha256", P46_SHA256(P46_SELF))))
  cat(first, "\n")
  invisible(TRUE)
}

status <- tryCatch({ p46_main(); 0L }, error = function(e) { message(conditionMessage(e)); 1L })
p3_finish(status)

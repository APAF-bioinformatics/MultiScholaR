# Projects and sessions made by an older version, opened in two later versions (test tooling only). Synthetic fixtures only.
# run.R audit-compat <lane> <route>-panel[-wide-dups]   route: session, design, ckpt. The project is made once, in the old version's own
# tree; each later version then opens the same copy at the same address, and everything restored, shown and written is kept.
compat_versions <- list(old = Sys.getenv("UXVE_OLD", "6fec0c6c98b3bf8bc99dd74167427e4d1c9d7fdf"), base = "e69c8b7a84b71e95be390673223f4f308355b40c", new = Sys.getenv("UXVE_NEW", "bf9c53396491b9bc5a1e9c59277118bdb179852d"))
compat_making <- identical(case, "audit-compat-make")
# a sub-tab whose name is spelled differently in the version that runs
compat_name <- function(x, tabset, value) {
  both <- c(value, sub("Finalise", "Finalize", value), sub("Finalize", "Finalise", value))
  found <- js(x, sprintf("(function(){var t=document.getElementById(%s);if(!t){return '';}return %s.filter(function(v){return t.querySelector('a[data-value=\"'+v+'\"]');})[0]||'';})()", q(tabset), jsonlite::toJSON(both)))
  if (is.character(found) && nzchar(found)) found else value
}
base_tab <- tab
tab <- function(x, tabset, value) base_tab(x, tabset, compat_name(x, tabset, value))
compat_set <- h$e2e_set_input_and_idle
assign("e2e_set_input_and_idle", function(driver, input_id, value, ...) {
  if (is.character(value) && length(value) == 1L && grepl("^Finali[sz]e QC$", value)) value <- compat_name(list(driver = driver), input_id, value)
  compat_set(driver, input_id, value, ...)
}, envir = h)

# the set-up window is drawn after the press: nothing is typed until its name box is shown and bound and its
# confirm button is there, in either version (a time-out stops the script, and the run fails)
compat_type <- h$e2e_set_input
assign("e2e_set_input", function(driver, input_id, ...) {
  if (identical(input_id, "experiment_label")) h$e2e_wait_for_js(driver, paste0("(function(){var e=document.getElementById('experiment_label');",
    "return !!e && e.offsetParent !== null && !!window.jQuery(e).data('shinyInputBinding') && !!document.querySelector('[data-testid=\"btn-confirm-setup\"]');})()"), timeout = 120000L)
  compat_type(driver, input_id, ...)
}, envir = h)

compat_choose <- function(x) {
  go(x, tabs$norm)
  if (omic %in% c("lipidomics", "metabolomics") || (omic == "proteomics" && !limpa)) set(x, id("norm", "norm_method"), "cyclicloess")
  # RUV takes one shuffled sample back into line, so the removed-sample project is made without it
  if (grepl("-drop", argument)) return(set(x, id("norm", "ruv_design"), "none"))
  set(x, id("norm", "ruv_design"), "groups_all_features"); set(x, id("norm", "ruv_k_rule"), "user"); set(x, id("norm", "ruv_k_user"), 1L)
}
compat_qc <- function(x) {
  if (omic == "proteomics") return(stages$qc(x))
  trx <- omic == "transcriptomics"
  # the fixture's own list of controls is refused with "all features" after the intensity filter, so that filter is for RNA only
  if (trx) qc_tab(x, "", "Expression Filter"); if (trx) press(x, id("qc", "filter-apply_filter"), "Apply Filter", 600)
  qc_tab(x, "", if (trx) "Duplicate Genes" else "Duplicate Resolution"); press(x, id("qc", "duplicates-detect_duplicates"), "Detect Duplicates", 300); press(x, id("qc", "duplicates-resolve_duplicates"), "Resolve Duplicates", 300)
  qc_tab(x, "", "Finalize QC"); press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC", 300)
  open <- strsplit(open_buttons(x) %||% "", "|", fixed = TRUE)[[1L]]; go_on <- grep("anyway", open, value = TRUE); if (length(go_on)) press(x, sub("~.*", "", go_on[[1L]]), "Finish anyway", 300)
}
compat_normalise <- function(x, label) {
  press(x, id("norm", "run_normalization"), paste(label, "run normalisation"), 900); probe(x, paste0(label, "-run"))
  # removed-sample project: the shuffled DIA run ends at 0.64 to 0.68 with its group after cyclic loess (the others at
  # 0.95 and above), so 0.8 there; the shuffled lipid run is near 0.2 (others 0.72 and above), so 0.45
  if (omic != "transcriptomics") correlation(x, "apply", label, if (grepl("-drop", argument) && omic == "proteomics") 0.8 else 0.45)
  if (limpa) covariates(x, label)
}
compat_answer <- function(x, label) for (i in 1:3) {
  open <- strsplit(open_buttons(x) %||% "", "|", fixed = TRUE)[[1L]]; if (!length(open)) break
  note(paste(label, "window", i), list(buttons = open, text = js(x, "Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText;}).join(' || ')")))
  chosen <- grep("cancel|keep|close|dismiss|go back|~$", open, ignore.case = TRUE, value = TRUE, invert = TRUE); if (!length(chosen)) break
  press(x, sub("~.*", "", chosen[[1L]]), paste(label, "answer:", sub(".*~", "", chosen[[1L]])), 900)
}
compat_analyse <- function(x, label) { step(paste(label, "analysis"), analyse(x, label)); compat_answer(x, paste(label, "analysis")); step(paste(label, "enrichment"), enrich(x, label)); step(paste(label, "save, copy, report"), summarise(x, label, TRUE)) }

# the words of the step row: the page frame's states (new layout) or the row of circles (before it)
compat_steps_js <- "(function(){var clean=function(s){return (s||'').replace(/\\s+/g,' ').trim();};
var frame=Array.from(document.querySelectorAll('.omic-frame[data-steps]')).map(function(e){return JSON.parse(e.getAttribute('data-steps'));});
var where=Array.from(document.querySelectorAll('.omic-where')).map(function(e){return clean(e.innerText);});
var next=Array.from(document.querySelectorAll('.omic-next')).filter(function(e){return e.checkVisibility();}).map(function(e){return clean(e.innerText);});
var circles=Array.from(document.querySelectorAll('.stepper-step')).map(function(e){return clean(e.innerText)+' = '+e.className.replace('stepper-step','').trim();});
var tabs=Array.from(document.querySelectorAll('[id$=\"workflow_tabs\"] > li, [id$=\"_tabs\"][data-tabsetid] > li')).filter(function(e){return e.checkVisibility();}).map(function(e){return clean(e.innerText)+' ['+(e.querySelector('a')||{getAttribute:function(){return '';}}).getAttribute('data-value')+'] '+e.className;});
return JSON.stringify({frame:frame,where:where,next:next,circles:circles,tabs:tabs});})()"
compat_steps <- function(x) tryCatch(jsonlite::fromJSON(js(x, compat_steps_js), simplifyVector = FALSE), error = function(e) conditionMessage(e))
compat_text_js <- "(function(){var bad=function(e){return e.closest('.shiny-notification,script,style');};var pane=document.querySelector('.content-wrapper')||document.body;return pane.innerText;})()"
# everything the page holds: every tab's words, every option's value, the step row on each main tab
compat_snap <- function(x, label) step(paste("snapshot", label), {
  probe(x, label)
  steps <- list(); for (name in unlist(list(import_tab, design_tab, unname(tabs)))) if (!(omic != "proteomics" && name == "enrichment")) { go(x, name); steps[[name]] <- compat_steps(x) }
  jsonlite::write_json(steps, file.path(out, paste0("steps-", label, ".json")), auto_unbox = TRUE, pretty = TRUE)
  note(paste(label, "STEPS"), lapply(steps, function(s) if (length(s$frame)) paste(c(vapply(s$frame[[1L]], function(r) paste0(r$name, "=", r$word), ""), "| next:", unlist(s[["next"]])), collapse = "; ") else paste(unlist(s$circles), collapse = "; ")))
  texts <- list()
  try(uxWalk(x$driver, function(driver, state) { Sys.sleep(0.7); path <- paste(vapply(state$tab_path, function(p) as.character(p$value %||% ""), ""), collapse = " / "); texts[[path]] <<- js(x, compat_text_js) }))
  jsonlite::write_json(texts, file.path(out, paste0("text-", label, ".json")), auto_unbox = TRUE, pretty = TRUE)
  writeLines(as.character(js(x, "(function(){var v=Shiny.shinyapp.$inputValues,o={};Object.keys(v).sort().forEach(function(k){if(!/plotly|_rows_|_cell|_search|_state|clientdata|\\.clientValue|^\\./.test(k)){o[k]=v[k];}});return JSON.stringify(o,null,1);})()")), file.path(out, paste0("inputs-", label, ".json")))
  for (name in c(tabs$da, tabs$summary)) { go(x, name); shot(x, paste0(label, "-", name), paste(label, name)) }
})

# every file of the project as text, so that the versions can be compared line by line
compat_leaf <- function(value, path, add, depth = 0L) {
  if (depth > 14L) return(add(path, "<deeper>"))
  if (is.null(value)) return(add(path, "NULL"))
  if (inherits(value, "ggplot")) return(add(path, paste("ggplot", paste(utils::capture.output(utils::str(tryCatch(as.list(value$labels), error = function(e) NULL))), collapse = " "))))
  if (is.environment(value)) return(add(path, paste("<environment>", paste(class(value), collapse = "/"), paste(sort(ls(value)), collapse = ","))))
  if (is.function(value)) return(add(path, paste("<function>", digest::digest(paste(deparse(value), collapse = "\n")))))
  if (isS4(value) && !is.numeric(value) && !inherits(value, "Matrix")) { add(path, paste("<S4>", class(value)[[1L]])); for (s in methods::slotNames(value)) compat_leaf(tryCatch(methods::slot(value, s), error = function(e) "<no slot>"), paste0(path, "@", s), add, depth + 1L); return(invisible()) }
  if (is.data.frame(value) || (is.matrix(value) && is.numeric(value))) {
    add(path, sprintf("<%s> %d x %d rows %s", class(value)[[1L]], NROW(value), NCOL(value), digest::digest(rownames(value))))
    for (n in seq_len(NCOL(value))) { one <- if (is.data.frame(value)) value[[n]] else value[, n]; name <- colnames(value)[n] %||% n; add(paste0(path, "$", name), if (is.numeric(one)) digest::digest(signif(as.numeric(one), 12)) else if (length(unique(as.character(one))) <= 12L) paste(unique(as.character(one)), collapse = " | ") else digest::digest(as.character(unlist(one)))) }
    return(invisible())
  }
  if (is.list(value)) { add(path, paste("<list>", length(value), class(value)[[1L]])); names <- names(value) %||% rep("", length(value)); for (i in seq_along(value)) compat_leaf(tryCatch(.subset2(value, i), error = function(e) "<unread>"), paste0(path, "$", if (nzchar(names[[i]])) names[[i]] else i), add, depth + 1L); return(invisible()) }
  if (is.language(value)) return(add(path, paste(deparse(value), collapse = " ")))
  if (is.atomic(value)) add(path, if (length(value) <= 30L) paste0("<", class(value)[[1L]], "> ", paste(if (is.numeric(value) && !is.factor(value)) format(signif(as.numeric(value), 12), digits = 12) else as.character(value), collapse = " | ")) else paste(class(value)[[1L]], length(value), digest::digest(if (is.numeric(value) && !is.factor(value)) signif(as.numeric(value), 12) else as.character(value)))) else add(path, paste("<", typeof(value), ">"))
}
compat_file <- function(file) {
  table <- function(data) { con <- textConnection("text", "w", local = TRUE); on.exit(close(con)); utils::write.table(data, con, sep = "\t", quote = FALSE, row.names = FALSE); textConnectionValue(con) }
  kind <- tolower(tools::file_ext(file))
  if (file.size(file) > 6e7) return(paste("<large>", file.size(file)))
  if (kind %in% c("txt", "tsv", "tab", "csv", "md", "json", "ini", "rmd", "html", "r", "yml", "yaml", "log", "fasta", "cls", "gct")) {
    if (kind == "html") { text <- suppressWarnings(system2("pandoc", c("-t", "plain", "--wrap=none", shQuote(file)), stdout = TRUE, stderr = FALSE, timeout = 120)); if (length(text)) return(text) }
    return(readLines(file, warn = FALSE))
  }
  if (kind == "docx") return(suppressWarnings(system2("pandoc", c("-t", "plain", "--wrap=none", shQuote(file)), stdout = TRUE, stderr = FALSE, timeout = 120)))
  if (kind == "xlsx") { names <- openxlsx::getSheetNames(file); return(unlist(lapply(names, function(s) c(paste("## sheet", s), table(openxlsx::read.xlsx(file, s, colNames = FALSE, skipEmptyRows = FALSE)))))) }
  if (kind == "parquet") return(table(as.data.frame(arrow::read_parquet(file))))
  if (kind == "rds") { lines <- new.env(); lines$x <- character(); add <- function(path, text) lines$x[[length(lines$x) + 1L]] <- paste0(path, "\t", substr(text, 1L, 2000L)); compat_leaf(readRDS(file), "", add); return(lines$x) }
  paste("<binary>", kind, unname(tools::md5sum(file)), file.size(file))
}
compat_dump <- function(x, label) step(paste("files", label), {
  target <- file.path(out, "dump", label); unlink(target, recursive = TRUE); dir.create(target, recursive = TRUE); root <- normalizePath(x$project_root)
  all <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE); rel <- substring(all, nchar(root) + 2L)
  writeLines(sprintf("%s\t%s\t%s\t%s", rel, file.size(all), unname(tools::md5sum(all)), format(file.mtime(all), "%H:%M:%S")), file.path(out, paste0("files-", label, ".tsv")))
  for (i in which(!grepl("(^|/)[.][^/]+/|cache|[.]duckdb", rel))) {
    text <- tryCatch(compat_file(all[[i]]), error = function(e) paste("<cannot be read>", conditionMessage(e)))
    file <- file.path(target, paste0(gsub("[^A-Za-z0-9._/-]+", "_", rel[[i]]), ".dump.txt")); dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE); writeLines(as.character(text), file, useBytes = TRUE)
  }
})
compat_log <- function(name) if (file.exists(file.path(out, "app-log.txt"))) file.rename(file.path(out, "app-log.txt"), file.path(out, paste0("app-log-", name, ".txt")))

# The result tables of the last analysis, by name, for the comparison old against new.
compat_results <- function(x) {
  root <- normalizePath(x$project_root)
  rel <- list.files(root, recursive = TRUE)
  rel <- rel[grepl("(^|/)results/", rel) & grepl("(_long_annot.*[.](tsv|csv)|de_results.*[.]csv|da_results.*[.](tsv|csv))$", rel)]
  stats::setNames(lapply(file.path(root, rel), function(file) list(time = as.numeric(file.mtime(file)),
    table = utils::read.delim(file, sep = if (grepl("csv$", file)) "," else "\t", check.names = FALSE, quote = "\"",
      comment.char = ""))), gsub("[0-9]{8}_?[0-9]{6}", "<time>", rel))
}
# Rows are matched by the text columns. `raw.<sample>` of the old version is `log2_before_normalisation.<sample>` now and
# holds other values by decision (S-3), so those are matched one to one and only reported; every other column is exact.
compat_table_line <- function(old, new) {
  raw <- grep("^raw[.]", names(old), value = TRUE)
  renamed <- sub("^raw[.]", "log2_before_normalisation.", raw)
  if (length(raw) && all(raw %in% names(new))) renamed <- raw
  others <- setdiff(names(old), raw)
  missing <- c(setdiff(others, names(new)), setdiff(renamed, names(new)))
  added <- setdiff(names(new), c(others, renamed))
  text <- others[vapply(old[others], function(v) is.character(v) || is.factor(v), NA)]
  keys <- intersect(text, names(new))
  ordered <- function(d) if (length(keys)) d[do.call(order, c(unname(lapply(d[keys], as.character)), list(method = "radix"))), , drop = FALSE] else d
  if (nrow(old) != nrow(new)) return(sprintf("DIFFERS: %d rows old, %d new; missing columns: %s", nrow(old), nrow(new), paste(missing, collapse = ", ")))
  old <- ordered(old); new <- ordered(new)
  common <- intersect(others, names(new))
  unequal <- common[!vapply(common, function(n) identical(as.vector(old[[n]]), as.vector(new[[n]])), NA)]
  widest <- function(a, b) if (is.numeric(a) && is.numeric(b)) {
    if (!identical(is.na(a), is.na(b))) "other missing values" else format(max(0, abs(a - b), na.rm = TRUE), digits = 3)
  } else paste(sum(!mapply(identical, as.character(a), as.character(b))), "values")
  note_raw <- if (length(raw) && all(renamed %in% names(new))) {
    gaps <- mapply(function(o, n) if (identical(is.na(old[[o]]), is.na(new[[n]]))) max(0, abs(old[[o]] - new[[n]]), na.rm = TRUE) else Inf, raw, renamed)
    sprintf("; %d raw. columns matched with their new names, largest value difference %s (expected, S-3)", length(raw), format(max(gaps), digits = 3))
  } else ""
  paste0(if (length(unequal) || length(missing)) "DIFFERS" else "IDENTICAL", ": ", nrow(old), " rows, ", length(common), " other columns",
    if (length(unequal)) paste0("; unequal: ", paste(sprintf("%s (%s)", unequal, mapply(function(n) widest(old[[n]], new[[n]]), unequal)), collapse = ", ")),
    if (length(missing)) paste0("; missing: ", paste(missing, collapse = ", ")),
    if (length(added)) paste0("; only new: ", paste(added, collapse = ", ")), note_raw)
}
# A comparison that could not be made, a difference outside the expected ones, a step that could not be pressed or
# that stopped: each is one line here, and the script ends non-zero.
compat_fail <- function(...) { line <- paste(...); cat("FAIL", line, "\n"); cat(line, "\n", file = file.path(out, "failures.txt"), append = TRUE, sep = "") }
compat_press <- press
press <- function(x, id, label = id, seconds = 300) {
  value <- compat_press(x, id, label, seconds)
  # the question after a design import is put only for some folders
  optional <- grepl("Import from this folder$", label) && !isTRUE(value$control$found)
  if (!optional && (!isTRUE(value$control$found) || isTRUE(value$control$disabled))) compat_fail("PRESS could not be made:", label)
  refused <- grep("notification-error", unlist(value$seen$messages), value = TRUE)
  if (length(refused)) compat_fail("PRESS refused:", label, substr(refused[[1L]], 1L, 300L))
  if (compat_making && grepl("-midqc", argument) && identical(label, "Resolve Duplicates") && !dir.exists(compat_mid)) compat_close_here(x)
  if (grepl(" copy$", label)) compat_answer(x, label) # the copy's question, when it asks before moving files aside
  invisible(value)
}
# A press the app must refuse with these words, leaving every project file as it was: a CHECK, and a FAIL if it is not
# refused, is refused for another reason or a file changed.
compat_refused <- function(x, id, label, words) {
  hashes <- function() {
    files <- list.files(file.path(x$project_root, c("results", "results_summary", "scripts")), recursive = TRUE, full.names = TRUE, all.files = TRUE)
    tools::md5sum(files[!grepl("[.]log$", files)])
  }
  before <- hashes()
  value <- compat_press(x, id, label, 300)
  refused <- grep("notification-error", unlist(value$seen$messages), value = TRUE)
  after <- hashes()
  if (!isTRUE(value$control$found) || !any(grepl(words, refused, fixed = TRUE))) compat_fail("CHECK", label, "not refused as expected:", substr(paste(refused, collapse = " "), 1L, 300L))
  if (!identical(before, after)) compat_fail("CHECK", label, "files changed:", paste(utils::head(unique(c(names(before)[!names(before) %in% names(after) | before != after[names(before)]], setdiff(names(after), names(before)))), 6L), collapse = ", "))
  if (any(grepl(words, refused, fixed = TRUE)) && identical(before, after)) cat("CHECK", label, "refused as expected;", length(before), "files unchanged\n")
}
compat_mid <- file.path(tempdir(), "mid")
# the project folder as it is on disk now: what a user who closes the app here is left with
compat_close_here <- function(x) {
  probe(x, "midqc"); Sys.sleep(5); dir.create(compat_mid)
  stopifnot(all(file.copy(list.files(x$project_root, full.names = TRUE, all.files = TRUE, no.. = TRUE), compat_mid, recursive = TRUE, copy.date = TRUE)))
}
compat_verdict <- function() {
  stopped <- Filter(function(n) startsWith(n$key, "SCRIPT-STOPPED"), notes)
  for (n in stopped) compat_fail(n$key, substr(paste(n$value, collapse = " "), 1L, 200L))
  file <- file.path(out, "failures.txt")
  if (!file.exists(file)) return(cat("VERDICT", lane_id, argument, ": no failure\n"))
  cat("VERDICT", lane_id, argument, ":", length(readLines(file)), "failures\n"); quit(save = "no", status = 1L)
}
# What the project records about an analysis: design, comparisons, the analysis and normalisation settings, the names
# of the copied files and the report's text.
compat_settings <- function(x, since = 0) {
  root <- normalizePath(x$project_root); rel <- list.files(root, recursive = TRUE)
  one <- function(pattern) { found <- rel[grepl(pattern, rel)]; if (length(found)) file.path(root, found[[1L]]) }
  lines <- function(name) { file <- one(sprintf("(^|/)scripts/%s/%s$", omic, name)); if (!is.null(file)) sort(readLines(file, warn = FALSE), method = "radix") }
  record <- one(sprintf("(^|/)scripts/%s/analysis_record[.]json$", omic))
  record <- if (!is.null(record)) jsonlite::fromJSON(record, simplifyVector = FALSE)
  values <- function(parameters, prefix) {
    # 64-digit values are the identifiers of stored products (RNA's logcpm and grid), not settings
    parameters <- Filter(function(p) !grepl("path|dir$|file|time", p$name) && !any(grepl("^[0-9a-f]{64}$", unlist(p$value$value))), parameters)
    stats::setNames(lapply(parameters, function(p) paste(unlist(p$value$value), collapse = " ")), paste0(rep(prefix, length(parameters)), vapply(parameters, `[[`, "", "name")))
  }
  analysis <- unlist(lapply(grep("differential", names(record$analyses), value = TRUE), function(n) values(record$analyses[[n]]$parameters, "analysis.")), recursive = FALSE)
  steps <- Filter(function(s) grepl("normali|ruv", s$operation, ignore.case = TRUE), record$steps)
  steps <- steps[!duplicated(vapply(steps, function(s) s$operation, ""), fromLast = TRUE)]
  normalisation <- unlist(lapply(steps, function(s) c(stats::setNames(list("yes"), paste0(s$operation, ".run")), values(s$parameters, paste0(s$operation, ".")))), recursive = FALSE)
  summary_files <- rel[grepl(sprintf("(^|/)results_summary/%s/", omic), rel)]
  report <- file.path(root, summary_files[grepl("[.]docx$", summary_files)]); report <- report[file.mtime(report) >= since]
  # a missing value is written as nothing or as NA (the app's design reader takes both as missing): compared as one
  list(design = sort(gsub("(?<![^\t])NA(?![^\t])", "", lines("design_matrix[.]tab"), perl = TRUE), method = "radix"), comparisons = lines("contrast_strings[.]tab"), analysis = analysis,
    normalisation = normalisation, copied = sort(unique(gsub("[0-9]{8}_?[0-9]{6}", "<time>", basename(summary_files)))),
    report = if (length(report)) system2("pandoc", c("-t", "plain", "--wrap=none", shQuote(report[[which.max(file.mtime(report))]])), stdout = TRUE))
}
compat_checks <- function(x, label, since) step(paste(label, "checks"), {
  stored <- list.files(file.path(out, "made"), "^settings-old[.]rds$", recursive = TRUE, full.names = TRUE)
  old <- readRDS(stored[[1L]]); new <- compat_settings(x, since)
  same <- function(name, a, b) {
    if (!length(a)) return(compat_fail("CHECK", label, name, ": nothing recorded by the old version"))
    if (identical(a, b)) cat("CHECK", label, name, ": SAME\n") else
      compat_fail("CHECK", label, name, ": DIFFERS | old:", paste(deparse(a), collapse = ""), "| new:", paste(deparse(b), collapse = ""))
  }
  same("design table", old$design, new$design); same("comparison list", old$comparisons, new$comparisons)
  for (field in c("analysis", "normalisation")) {
    if (!length(old[[field]])) compat_fail("CHECK", label, field, "settings: nothing recorded by the old version")
    for (name in names(old[[field]])) same(name, old[[field]][[name]], new[[field]][[name]])
  }
  # expected once: the first copy after Run again in DIA, TMT and limpa leaves this figure out and says so
  expected <- if (label == "again" && omic == "proteomics") "12_correlation_filtered_combined_plots.png"
  left <- setdiff(old$copied, c(new$copied, expected))
  if (length(left)) compat_fail("CHECK", label, "Copy: not copied:", paste(left, collapse = ", ")) else
    cat("CHECK", label, "Copy: complete against the old version's", length(old$copied), "files", if (length(setdiff(old$copied, new$copied))) "(the correlation figure left out, as expected)", "\n")
  if (label == "reimport" && omic == "transcriptomics") {
    aside <- grep(sprintf("(^|/)results_summary/%s[^/]*backup", omic), list.files(x$project_root, recursive = TRUE), value = TRUE)
    if (length(aside)) cat("CHECK", label, "older copied files moved aside:", length(aside), "\n") else compat_fail("CHECK", label, "no older copied file was moved aside")
  }
  page <- as.character(js(x, compat_text_js))
  if (grepl("results were not copied|The report was not made", page)) compat_fail("CHECK", label, "Summary page says the results were not copied or the report not made")
  if (grepl("not copied", page)) cat("CHECK", label, "Copy card:", substr(sub("^.*?([0-9]+ files? could not be copied|Files copied, but)", "\\1", page), 1L, 300L), "\n")
  if (length(new$report)) cat("CHECK", label, "report made: yes,", length(new$report), "lines\n") else compat_fail("CHECK", label, "report made: no")
  about <- function(text) unique(grep("formula|FDR|q-value|fold.change|comparison|contrast|normali[sz]", trimws(text), value = TRUE, ignore.case = TRUE))
  cat("CHECK", label, "report lines on formula, thresholds, comparisons, normalisation: old only", length(setdiff(about(old$report), about(new$report))),
    ", new only", length(setdiff(about(new$report), about(old$report))), "(information; the wording changed between versions)\n")
  for (line in utils::head(setdiff(about(old$report), about(new$report)), 8L)) cat("CHECK", label, "report old only:", substr(line, 1L, 200L), "\n")
})
compat_notice <- function(x, label) {
  shown <- js(x, "Array.from(document.querySelectorAll('.alert')).some(function(e){return e.checkVisibility() && /do not open by themselves/.test(e.innerText);})")
  if (isFALSE(shown)) cat("CHECK", label, "reopen notice: gone\n") else compat_fail("CHECK", label, "reopen notice still on screen:", format(shown))
}
# One sample's values shuffled among its own rows, so that the old version's correlation filter leaves it out.
compat_noisy <- function() {
  set.seed(1231); shuffle <- function(file, rows, columns) {
    table <- utils::read.delim(file, check.names = FALSE, quote = "", colClasses = "character"); chosen <- rows(table)
    for (column in columns) table[[column]][chosen] <- sample(table[[column]][chosen])
    utils::write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  if (omic == "proteomics") shuffle(h$e2e_lane_seed_path(lane), function(t) which(t$Run == utils::tail(sort(unique(t$Run)), 1L)), c("Precursor.Quantity", "Precursor.Normalised")) else
    for (name in c(lane$seed_file, lane$assay2_file)) shuffle(file.path(h$.e2e_fixture_root(), lane$fixture_dir, name), function(t) seq_len(nrow(t)), "KO_3")
}
compat_removed <- function(x, results) {
  design <- utils::read.delim(list.files(x$project_root, "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)[[1L]])
  columns <- paste(unlist(lapply(results, function(r) names(r$table))), collapse = " ")
  kept <- vapply(as.character(design[[1L]]), grepl, NA, x = columns, fixed = TRUE)
  cat("SAMPLES old used", sum(kept), "of", nrow(design), "; left out:", paste(names(kept)[!kept], collapse = ", "), "\n")
  if (all(kept)) compat_fail("SAMPLES the old version left no sample out, so this variant tests nothing")
}
# The settings of the old analysis, typed again before a new Run, so that its numbers can be compared.
compat_options <- function(x) {
  go(x, tabs$da); set(x, id("da", "da_q_val_thresh"), 0.1); set(x, id("da", "treat_lfc_cutoff"), 0.2)
  if (omic %in% c("lipidomics", "metabolomics")) set(x, id("da", "formula_string"), "~ 0 + group + batch")
}
compat_compare <- function(x, label, since, reference = NULL) step(paste(label, "comparison"), {
  stored <- list.files(file.path(out, "made"), "^results-old[.]rds$", recursive = TRUE, full.names = TRUE)
  old <- if (is.null(reference)) readRDS(stored[[1L]]) else reference; new <- compat_results(x)
  if (!length(old)) compat_fail("COMPARE", label, "there is no earlier result table to compare with")
  for (name in names(old)) {
    line <- if (is.null(new[[name]])) "DIFFERS: not there now" else if (new[[name]]$time < since) "NOT WRITTEN AGAIN: nothing to compare" else compat_table_line(old[[name]]$table, new[[name]]$table)
    cat("COMPARE", label, name, line, "\n")
    if (!startsWith(line, "IDENTICAL")) compat_fail("COMPARE", label, name, line)
  }
})
# A new DIA import groups runs by condition for the peptide Replicate Filter (NEWS); the old version grouped by replicate
# number, and a design import carries no filter settings, so the box is set back before the press.
compat_as_before <- function(x) {
  click <- h$e2e_click_input_id
  h$e2e_click_input_id <- function(driver, input_id, ...) {
    if (grepl("peptide_qc-replicate_filter-apply_replicate_filter$", input_id)) set(x, id("qc", "peptide_qc-replicate_filter-replicate_group_column"), "replicates")
    click(driver, input_id, ...)
  }
  cat("ASKED: the peptide Replicate Filter box is set to 'replicates', the old version's start value (the record is checked)\n")

}
# Importing into a project that holds results asks "Replace the results already in this project?"; the import does not
# start until that is answered. The answer is given where the helper waits for the import to be complete, and a window
# that cannot be answered leaves the wait to fail.
compat_answer_replace <- function(x) {
  wait <- h$e2e_wait_for_step_status
  h$e2e_wait_for_step_status <- function(driver, omic_name, step_name, ...) {
    if (identical(step_name, "setup_import")) for (i in 1:60) {
      pressed <- js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(e){return e.checkVisibility() && /^Import anyway$/.test(e.innerText.trim());})[0]; if(!b) return null; var t=b.closest('.modal').innerText; b.click(); return t;})()")
      if (is.character(pressed) && !startsWith(pressed, "JS failed")) { cat("WINDOW answered with 'Import anyway':", gsub("[\r\n]+", " ", pressed), "\n"); h$e2e_wait_for_step_status <- wait; break }
      Sys.sleep(1)
    }
    wait(driver, omic_name, step_name, ...)
  }
}
# "-mg2": Min Groups Required 2 and replicate grouping "replicates", set in both versions before the filters are applied.
# The number the Protein Replicate Filter uses is the one stored when the Protein Intensity Filter is applied.
if (grepl("-mg2", argument)) {
  compat_click <- h$e2e_click_input_id
  h$e2e_click_input_id <- function(driver, input_id, ...) {
    if (grepl("apply_protein_intensity_filter$", input_id)) h$e2e_set_input_and_idle(driver, sub("apply_protein_intensity_filter$", "min_groups", input_id), 2, timeout = 60000L)
    if (grepl("peptide_qc-replicate_filter-apply_replicate_filter$", input_id)) h$e2e_set_input_and_idle(driver, sub("apply_replicate_filter$", "replicate_group_column", input_id), "replicates", timeout = 60000L)
    compat_click(driver, input_id, ...)
  }
}
# what the run used, read from the project's record; never taken from what was typed
compat_record_check <- function(x, label) {
  file <- list.files(x$project_root, "^analysis_record[.]json$", recursive = TRUE, full.names = TRUE)
  file <- file[grepl(sprintf("/scripts/%s/", omic), file)]
  if (!length(file)) return(compat_fail("RECORD", label, "no analysis record"))
  steps <- jsonlite::fromJSON(file[[1L]], simplifyVector = FALSE)$steps
  last <- function(operation) { found <- Filter(function(s) identical(s$operation, operation), steps); if (length(found)) found[[length(found)]] }
  parameter <- function(step, name) { found <- Filter(function(p) identical(p$name, name), step$parameters); if (length(found)) paste(unlist(found[[1L]]$value$value), collapse = " ") else "not recorded" }
  typed <- parameter(last("protein_intensity_filter"), "min_groups"); used <- last("protein_replicate_filter")$outcomes$replicate_min_groups
  grouping <- if (!is.null(last("peptide_replicate_filter"))) parameter(last("peptide_replicate_filter"), "replicate_group_column") else "no such step"
  cat("RECORD", label, "Protein Intensity Filter min_groups:", typed, "| replicate_min_groups used:", if (is.null(used)) "not recorded by this version" else used, "| peptide grouping:", grouping, "\n")
  if (typed != "2" || (!is.null(used) && used != 2) || !grouping %in% c("replicates", "no such step")) compat_fail("RECORD", label, "the run did not use Min Groups 2 and grouping 'replicates'")
}
compat_make <- function() {
  x <- context("aud_compat"); x$project_root <- normalizePath(Sys.getenv("UXVE_KEEP"))
  if (!step("prepare", prepare(x))) compat_verdict() # without a set-up project every later line is a consequence
  # lipids and metabolites close after their first Quality Control press, "Resolve Duplicates" (in `press`)
  if (grepl("-midqc", argument) && omic == "proteomics") step("one Quality Control step, then the folder as it is now", {
    qc_tab(x, "peptide", "Q-Value Filter"); press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "Q-value filter", 600); compat_close_here(x)
  })
  if (grepl("^ckpt", argument)) step("checkpoint", {
    qc_tab(x, "peptide", "Q-Value Filter"); press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "Q-value filter", 600); probe(x, "qvalue")
    press(x, "proteomics_workflow-save_peptide_checkpoint", "Save peptide checkpoint", 300); note("checkpoint said", text_of(x, "proteomics_workflow-peptide_checkpoint_status"))
  }) else {
    step("qc", compat_qc(x)); step("choose", compat_choose(x)); step("normalise", compat_normalise(x, "old"))
    if (omic != "transcriptomics") step("export", export(x, "old"))
    step("options", { go(x, tabs$da); set(x, id("da", "da_q_val_thresh"), 0.1); set(x, id("da", "treat_lfc_cutoff"), 0.2); if (omic %in% c("lipidomics", "metabolomics")) set(x, id("da", "formula_string"), "~ 0 + group + batch") })
    compat_analyse(x, "old"); compat_snap(x, "old"); if (grepl("-mg2", argument)) compat_record_check(x, "old"); saveRDS(compat_results(x), file.path(out, "results-old.rds")); saveRDS(compat_settings(x), file.path(out, "settings-old.rds"))
    if (grepl("-drop", argument)) compat_removed(x, compat_results(x))
    if (omic %in% c("lipidomics", "metabolomics")) step("export with the analysis settings", { Sys.sleep(2); export(x, "old-late") })
  }
  compat_dump(x, "old"); stop_app(x)
  # the old run above is the reference; what stays behind is the project as it was after the first step
  if (grepl("-midqc", argument)) {
    unlink(list.files(x$project_root, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE)
    stopifnot(all(file.copy(list.files(compat_mid, full.names = TRUE, all.files = TRUE, no.. = TRUE), x$project_root, recursive = TRUE, copy.date = TRUE)))
  }
}
compat_from_old <- function() {
  keep <- file.path(tempdir(), "old-project"); dir.create(keep); keep <- normalizePath(keep); old <- old_tree(compat_versions$old)
  unlink(file.path(old, "tests", c("ux-verify-e", "ux-capture")), recursive = TRUE); file.copy(file.path(package, "tests", c("ux-capture", "ux-verify-e")), file.path(old, "tests"), recursive = TRUE)
  file.copy(file.path(package, "tests/testthat/helper-e2e-browser.R"), file.path(old, "tests/ux-verify-e/newer-helper.R"))
  library_dir <- file.path(tempdir(), "old-library"); dir.create(library_dir); env <- paste0("R_LIBS=", paste(c(library_dir, .libPaths()), collapse = .Platform$path.sep))
  system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-test-load", "--no-docs", paste0("--library=", library_dir), old), env = env, stdout = FALSE, stderr = FALSE)
  setwd(old); on.exit(setwd(package))
  status <- system2(file.path(R.home("bin"), "Rscript"), c("tests/ux-verify-e/run.R", "audit-compat-make", lane_id, argument), env = c(env, paste0("UXVE_KEEP=", keep), paste0("MULTISCHOLAR_UX_CAPTURE_DIR=", file.path(out, "made"))))
  if (status != 0L) stop("the old project was not made")
  keep
}
run_case <- function() {
  if (grepl("-wide", argument)) wide_data()
  if (grepl("-drop", argument)) compat_noisy()
  if (compat_making) return(compat_make())
  kept <- compat_from_old(); route <- sub("-.*", "", argument)
  backup <- file.path(tempdir(), "backup"); dir.create(backup); all_of <- function(d) list.files(d, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  file.copy(all_of(kept), backup, recursive = TRUE, copy.date = TRUE)
  archive <- if (route == "ckpt") { found <- list.files(backup, "msdia[.]tar$", recursive = TRUE, full.names = TRUE, all.files = TRUE); note("checkpoints", basename(found)); found[[1L]] }
  for (side in c("new")) {
    unlink(all_of(kept), recursive = TRUE); file.copy(all_of(backup), kept, recursive = TRUE, copy.date = TRUE)
    app_tree <<- old_tree(compat_versions[[side]]); x <- context("aud_compat"); x$project_root <- kept; L <- function(...) paste0(side, "-", ...)
    if (route == "ckpt") {
      step(L("open"), { start(x); reopen_project(x); js(x, "(function(){document.querySelectorAll('[id$=peptide_checkpoint_panel] details').forEach(function(e){e.open=true;});return true;})()"); go(x, import_tab)
        h$e2e_upload_file(x$driver, "proteomics_workflow-peptide_checkpoint_upload", archive); settle(x, 60); press(x, "proteomics_workflow-open_peptide_checkpoint", L("open checkpoint"), 600); compat_answer(x, L("open checkpoint")); note(L("checkpoint said"), text_of(x, "proteomics_workflow-peptide_checkpoint_status")) })
      compat_snap(x, L("loaded")); step(L("qc"), compat_qc(x)); step(L("choose"), compat_choose(x)); step(L("normalise"), compat_normalise(x, L("again"))); step(L("export"), export(x, L("again"))); compat_analyse(x, L("again")); compat_snap(x, L("again")); compat_dump(x, L("again"))
    } else {
      step(L("open"), { start(x); reopen_project(x) }); compat_snap(x, L("reopened"))
      if (route == "session") {
        step(L("load"), load_session(x, L("loaded"))); compat_answer(x, L("load")); compat_notice(x, "load")
        if (grepl("-corr", argument)) { # what the copy's advice says: only the filter again (or skipped), then the analysis, then the copy
          how <- if (grepl("-corrskip", argument)) "skip" else "apply"
          step(L("filter again"), { go(x, tabs$norm); correlation(x, how, L("filter"), 0.45); probe(x, L("filter")) }); compat_answer(x, L("filter")); step(L("analysis"), analyse(x, L("filter"))); step(L("copy"), summarise(x, L("filter"), TRUE)); compat_dump(x, L("filter"))
          figures <- list.files(x$project_root, "^12_.*combined_plots[.]png$", recursive = TRUE, full.names = TRUE)
          for (f in figures) file.copy(f, file.path(out, paste0(side, "-", gsub("[^A-Za-z0-9_]+", "_", substring(f, nchar(kept) + 2L)), "@1440.png")))
          stop_app(x); compat_log(side); next
        }
        compat_snap(x, L("loaded"))
        if (grepl("-direct", argument)) { # Summary straight after the load, without a new analysis; then the project is put back and loaded again
          go(x, tabs$summary); note(paste(L("direct"), "summary words"), js(x, compat_text_js)); step(L("direct summary"), summarise(x, L("direct"), TRUE)); compat_answer(x, L("direct")); compat_snap(x, L("direct")); compat_dump(x, L("direct"))
          stop_app(x); compat_log(paste0(side, "-direct")); unlink(all_of(kept), recursive = TRUE); file.copy(all_of(backup), kept, recursive = TRUE, copy.date = TRUE)
          x <- context("aud_compat"); x$project_root <- kept; step(L("open again"), { start(x); reopen_project(x) }); step(L("load again"), load_session(x, L("reloaded"))); compat_answer(x, L("load again"))
        }
        # the earlier run's recorded settings, typed again before Run, so that its numbers can be compared
        since <- as.numeric(Sys.time()); step(L("earlier settings"), compat_options(x))
        compat_analyse(x, L("again")); compat_compare(x, "again", since); compat_checks(x, "again", since); if (grepl("-mg2", argument)) compat_record_check(x, "again"); compat_snap(x, L("again")); compat_dump(x, L("again"))
        since <- as.numeric(Sys.time()); step(L("choose"), compat_choose(x)); step(L("normalise"), compat_normalise(x, L("renorm"))); compat_analyse(x, L("renorm")); compat_compare(x, "renorm", since); compat_checks(x, "renorm", since); compat_snap(x, L("renorm")); compat_dump(x, L("renorm"))
      } else {
        # the raw files again into the same project, as the notice says, then the saved design. The design folder is put
        # aside first: the new import writes over the project's own files.
        saved <- file.path(tempdir(), "saved-design"); dir.create(saved)
        made <- list.files(x$project_root, "^design_matrix\\.tab$", recursive = TRUE, full.names = TRUE)
        file.copy(list.files(dirname(made[!grepl("backup|publication|summary", made)][[1L]]), full.names = TRUE), saved, recursive = TRUE)
        # "-only": 'Import Existing Design' alone, then the notice and the Copy card
        if (grepl("-only", argument)) {
          step(L("import design"), foreign_import(x, saved, L("own"))); compat_answer(x, L("import design")); settle(x, 30)
          go(x, design_tab); compat_notice(x, "design only"); compat_snap(x, L("design-only"))
          # nothing is normalised or analysed here: Save and Copy must be refused, and change no file
          step(L("only copy"), {
            go(x, tabs$summary); set(x, id("summary", "experiment_label"), x$label); set(x, id("summary", "description"), "Verifier E")
            compat_refused(x, id("summary", "save_workflow_args"), L("only save arguments"), "No normalisation has been run in this session")
            compat_refused(x, id("summary", "copy_to_publication"), L("only copy"), "no differential analysis of this session made")
          }); compat_snap(x, L("only-copy"))
          page <- as.character(js(x, compat_text_js))
          cat("CARD", sub("^.*?(2\\. Collect the results)", "\\1", substr(page, 1L, 200000L)), "\n")
          shot(x, paste0(L("only"), "-card"), "Summary after Copy"); stop_app(x); compat_log(side); next
        }
        step(L("import data"), { compat_answer_replace(x); stages$import(x) })
        step(L("import"), foreign_import(x, saved, L("own"))); compat_answer(x, L("import")); compat_notice(x, "import"); compat_snap(x, L("imported"))
        if (omic == "proteomics") compat_as_before(x)
        step(L("qc"), compat_qc(x)); step(L("choose"), compat_choose(x)); step(L("normalise"), compat_normalise(x, L("again"))); if (omic != "transcriptomics") step(L("export"), export(x, L("again")))
        step(L("earlier settings"), compat_options(x)); since <- as.numeric(Sys.time())
        compat_analyse(x, L("again")); compat_compare(x, "reimport", since); compat_checks(x, "reimport", since); compat_snap(x, L("again")); compat_dump(x, L("again"))
        # RNA's session export is new: saved by this version, opened after a restart and run again, the same table
        if (omic == "transcriptomics") {
          step(L("export"), export(x, L("again"))); before <- compat_results(x); stop_app(x); compat_log("new-first")
          x <- context("aud_compat"); x$project_root <- kept
          step(L("open again"), { start(x); reopen_project(x) }); step(L("load"), load_session(x, L("reloaded"))); compat_answer(x, L("load again")); compat_notice(x, "reload")
          step(L("settings again"), compat_options(x)); since <- as.numeric(Sys.time())
          compat_analyse(x, L("reloaded")); compat_compare(x, "reloaded", since, before); compat_snap(x, L("reloaded")); compat_dump(x, L("reloaded"))
        }
      }
    }
    stop_app(x); compat_log(side)
  }
}

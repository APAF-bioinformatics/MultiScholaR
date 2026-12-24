# Audit probe (not for merge): synthetic studies with internal standards, driven through the real app.
zzCat <- function(...) cat(..., "\n", sep = "")
zzHead <- function(...) cat("\n#### ", ..., " ####\n", sep = "")

# A study: per-sample loading in every feature and standard; ITSD_3 is a bad standard (moves with the group).
zzStudy <- function(name, omic, seed = 1L, n = c(60L, 50L), assays = c("LCMS_Pos", "LCMS_Neg"), prefix = "", samples = NULL) {
  samples <- samples %||% c(paste0("WT_", 1:4), paste0("KO_", 1:4))
  group <- sub("_.*", "", samples)
  dir <- file.path(.e2e_fixture_root(), paste0("zz_", name)); dir.create(dir, showWarnings = FALSE)
  make <- function(k, s, tag) withr::with_seed(s, {
    load <- stats::rnorm(length(samples), 0, 0.6)
    base <- stats::runif(k, 12, 18)
    eff <- ifelse(seq_len(k) %% 4 == 0, stats::rnorm(k, 0, 1.5), 0)
    x <- sapply(seq_along(samples), function(j) 2^(base + load[j] + eff * (group[j] == "KO") + stats::rnorm(k, 0, 0.2)))
    is <- sapply(seq_along(samples), function(j) 2^(c(16, 15.5, 15) + load[j] + c(0, 0, 1.2) * (group[j] == "KO") + stats::rnorm(3, 0, c(.03, .04, .3))))
    x <- round(rbind(x, is), 2); colnames(x) <- samples
    id <- c(sprintf("%s%s%03d", prefix, tag, seq_len(k)), paste0("ITSD_", tag, 1:3))
    if (omic == "lipidomics") data.frame(LipidName = id, LipidClass = c(rep_len(c("TG", "PC", "PE"), k), rep("ISTD", 3L)), FattyAcid = "16:0", IonType = "[M+H]+",
      BaseRt = 5 + seq_len(k + 3L) / 100, CalcMz = 700 + seq_len(k + 3L), Grade = "A", x, check.names = FALSE) else
      data.frame(Feature.Name = id, Compound = c(paste0("Cpd_", seq_len(k)), paste0("ITSD_", seq_len(3L), "_ISTD")), m.z = 100 + seq_len(k + 3L), Retention.Time = 1 + seq_len(k + 3L) / 50, x, check.names = FALSE)
  })
  save <- function(x, f) utils::write.table(x, file.path(dir, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  save(make(n[1], seed, "P"), "a1.txt"); if (length(assays) > 1) save(make(n[2], seed + 100L, "N"), "a2.txt")
  save(data.frame(sample = samples, group = group), "design.tsv")
  lane <- read_e2e_manifest()[[c(lipidomics = "lipid_canonical", metabolomics = "metab_combined")[[omic]]]]
  lane$fixture_dir <- paste0("zz_", name); lane$seed_file <- "a1.txt"; lane$assay2_file <- if (length(assays) > 1) "a2.txt"
  lane$assays <- as.list(assays)
  lane
}

zzText <- function(driver, selector) as.character(driver$get_js(sprintf(
  "Array.from(document.querySelectorAll(%s)).map(function(e){return e.innerText;}).join('\\n')", jsonlite::toJSON(selector, auto_unbox = TRUE))))
zzWait <- function(ready, seconds, what) { until <- Sys.time() + seconds; while (!isTRUE(ready())) { if (Sys.time() > until) stop("Timed out waiting for ", what, call. = FALSE); Sys.sleep(1) } }
zzClick <- function(driver, id) driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); !!b", jsonlite::toJSON(id, auto_unbox = TRUE)))
zzClear <- function(driver) driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
zzNotes <- function(driver, tag) { cat("\n-- notices ", tag, " --\n", zzText(driver, ".shiny-notification"), "\n", sep = ""); invisible() }

zzFiles <- function(dir) {
  files <- list.files(dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  files <- files[!grepl("workflow-entities|[.]duckdb|[.]multischolar|dia-native-import", files)]
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}
zzCompareFiles <- function(before, after, tag) {
  cat("\n-- files ", tag, " --\n", sep = "")
  cat("gone:", paste(setdiff(names(before), names(after)), collapse = " | "), "\n")
  cat("new:", paste(setdiff(names(after), names(before)), collapse = " | "), "\n")
  both <- intersect(names(before), names(after)); cat("changed:", paste(both[before[both] != after[both]], collapse = " | "), "\n")
  cat("same:", sum(before[both] == after[both]), "\n")
}
zzTables <- function(dir, pattern = "[.](tsv|csv)$") {
  files <- list.files(dir, pattern = pattern, recursive = TRUE); stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}
zzSameTables <- function(a, b, tag) {
  cat("TABLES", tag, ": n", length(a), length(b), "names", identical(names(a), names(b)), "values", identical(unname(a), unname(b)), "\n")
  if (!identical(a, b)) print(data.frame(file = union(names(a), names(b)), a = substr(a[union(names(a), names(b))], 1, 8), b = substr(b[union(names(a), names(b))], 1, 8), row.names = NULL))
}
# Numbers of the DA tables of two folders.
zzDaNumbers <- function(dirA, dirB, tag) {
  files <- intersect(list.files(dirA, "long_annot[.]tsv$", recursive = TRUE), list.files(dirB, "long_annot[.]tsv$", recursive = TRUE))
  if (!length(files)) { files <- intersect(list.files(dirA, "[.]tsv$", recursive = TRUE), list.files(dirB, "[.]tsv$", recursive = TRUE)) }
  for (f in files) {
    a <- utils::read.delim(file.path(dirA, f), check.names = FALSE); b <- utils::read.delim(file.path(dirB, f), check.names = FALSE)
    cat("DA", tag, f, "rows", nrow(a), nrow(b)); id <- names(a)[[1L]]
    k <- intersect(as.character(a[[id]]), as.character(b[[id]])); a <- a[match(k, a[[id]]), ]; b <- b[match(k, b[[id]]), ]
    for (col in intersect(c("logFC", "raw_pvalue", "P.Value", "fdr_qvalue", "adj.P.Val"), intersect(names(a), names(b)))) cat(" |", col, "max diff", format(max(abs(a[[col]] - b[[col]]), na.rm = TRUE), digits = 4))
    fc <- intersect(c("logFC", "log2FC"), names(a)); if (length(fc)) cat(" |", fc[1], "max diff", format(max(abs(a[[fc[1]]] - b[[fc[1]]]), na.rm = TRUE), digits = 4), "signs flipped", sum(sign(a[[fc[1]]]) != sign(b[[fc[1]]]), na.rm = TRUE)); cat("\n")
  }
}
# The record: every step with its settings, and the differences of two records.
zzRecord <- function(path) if (file.exists(path)) jsonlite::read_json(path, simplifyVector = FALSE)
zzFlat <- function(x, at = "") { if (!is.list(x)) return(stats::setNames(paste(format(unlist(x), digits = 15), collapse = ","), at))
  if (!length(x)) return(stats::setNames("<empty>", at)); nm <- names(x) %||% rep("", length(x)); nm <- ifelse(nzchar(nm), nm, seq_along(x))
  unlist(lapply(seq_along(x), function(i) zzFlat(x[[i]], if (nzchar(at)) paste0(at, "/", nm[[i]]) else nm[[i]]))) }
zzSteps <- function(record, tag) { cat("\n-- record steps ", tag, " --\n", sep = ""); if (is.null(record)) return(cat("NO RECORD\n"))
  for (s in record$steps) cat(s$operation, ":", substr(as.character(jsonlite::toJSON(s$parameters, auto_unbox = TRUE, digits = NA, null = "null")), 1, 700), "\n") }
zzRecordDiff <- function(a, b, tag) { cat("\n-- record differences ", tag, " --\n", sep = ""); if (is.null(a) || is.null(b)) return(cat("a record is missing:", is.null(a), is.null(b), "\n"))
  a <- zzFlat(a); b <- zzFlat(b); all <- union(names(a), names(b)); d <- all[!(all %in% names(a) & all %in% names(b)) | is.na(a[all]) | is.na(b[all]) | a[all] != b[all]]
  for (k in utils::head(d, 120)) cat(k, ": ", substr(a[k], 1, 140), " || ", substr(b[k], 1, 140), "\n", sep = ""); cat("n differing:", length(d), "of", length(all), "\n") }

zzApp <- function(omic, root, timeout = 240000L) {
  short <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  paths_of <- list(lipidomics = e2e_lipidomics_project_paths, metabolomics = e2e_metabolomics_project_paths)[[omic]]
  design <- list(lipidomics = e2e_complete_lipid_design_from_manifest, metabolomics = e2e_complete_metab_design_from_manifest)[[omic]]
  finalize <- list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]]
  report <- list(lipidomics = e2e_run_lipid_summary_report, metabolomics = e2e_run_metab_summary_report)[[omic]]
  id <- function(tab, x) e2e_input_id(omic, tab, x)
  app <- new.env()
  app$omic <- omic; app$short <- short; app$id <- id; app$paths <- function(label) paths_of(root, label)
  app$start <- function(label) {
    driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, label, root, timeout = 60000L); driver
  }
  app$to_qc <- function(driver, lane) {
    e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, omic); e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
    design(driver, lane, timeout = 180000L); e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    finalize(driver, timeout = 120000L); e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
  }
  app$log <- function(driver) { e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "Log", timeout = timeout); zzText(driver, paste0("#", id("norm", "norm_log"))) }
  app$set <- function(driver, values, tab = "norm") for (n in names(values)) e2e_set_input_and_idle(driver, id(tab, n), values[[n]], timeout = timeout)
  # Open the standards' tables and take away a row, as a user does.
  app$untick <- function(driver, assay, text) {
    e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "ITSD Selection", timeout = timeout)
    table <- id("norm", paste0("itsd_table_", assay))
    zzWait(function() isTRUE(driver$get_js(sprintf("document.querySelectorAll('#%s tbody tr td').length > 1", table))), 60, "the standards' table"); Sys.sleep(1)
    if (!is.null(text)) driver$get_js(sprintf("(function(){var r=Array.from(document.querySelectorAll('#%s tbody tr')).filter(function(t){return t.innerText.indexOf(%s)>=0;})[0]; if(!r) return false; var c=r.querySelector('td'); ['mousedown','mouseup','click'].forEach(function(e){c.dispatchEvent(new MouseEvent(e,{bubbles:true,cancelable:true,view:window}));}); return true;})()", table, jsonlite::toJSON(text, auto_unbox = TRUE)))
    Sys.sleep(1); e2e_wait_for_idle(driver, timeout = timeout)
    cat("rows selected", assay, ":", paste(driver$get_value(input = paste0(table, "_rows_selected")), collapse = ","), "\n")
    cat(utils::head(strsplit(zzText(driver, paste0("#", table, " tbody")), "\n")[[1]], 6), sep = "\n")
  }
  app$normalise <- function(driver, n = 1L) {
    e2e_click_testid(driver, paste0(short, "-norm-run"), timeout = timeout); Sys.sleep(2)
    e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "Log", timeout = timeout)
    done <- function() { text <- zzText(driver, paste0("#", id("norm", "norm_log"))); lengths(regmatches(text, gregexpr("Normalization pipeline complete!", text))) >= n || grepl("ERROR", text) }
    zzWait(done, 240, "the normalisation"); e2e_wait_for_idle(driver, timeout = timeout); invisible()
  }
  app$correlation <- function(driver, threshold = NULL) {
    e2e_set_input_and_idle(driver, id("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
    if (is.null(threshold)) e2e_click_input_id(driver, id("norm", "skip_correlation_filter"), timeout = timeout) else {
      e2e_set_input_and_idle(driver, id("norm", "min_pearson_correlation_threshold"), threshold, timeout = timeout)
      e2e_click_input_id(driver, id("norm", "apply_correlation_filter"), timeout = timeout) }
    Sys.sleep(2); e2e_wait_for_idle(driver, timeout = timeout); e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = timeout)
  }
  app$export <- function(driver, label) {
    dir <- app$paths(label)$source_dir; have <- length(list.files(dir, "[.]msdia[.]tar$")); t0 <- Sys.time()
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout); e2e_click_norm_export(driver, omic)
    pair <- file.path(dir, paste0(short, "_filtered_session_archive_pair.json")); 
    ok <- tryCatch({ zzWait(function() length(list.files(dir, "[.]msdia[.]tar$")) > have && file.exists(pair), 240, "the session file"); TRUE }, error = function(e) FALSE)
    e2e_wait_for_idle(driver, timeout = timeout); cat("export written:", ok, "seconds", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
    files <- list.files(dir, "[.]msdia[.]tar$", full.names = TRUE); files[which.max(file.mtime(files))]
  }
  app$da <- function(driver, q = NULL, lfc = NULL, expect = "complete") {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    if (!is.null(q)) app$set(driver, list(da_q_val_thresh = q), "da"); if (!is.null(lfc)) app$set(driver, list(treat_lfc_cutoff = lfc), "da")
    for (try_n in 1:2) { zzClear(driver); e2e_click_da_run(driver, omic, timeout = timeout)
      seen <- character(); for (k in 1:12) { Sys.sleep(.7); seen <- union(seen, zzText(driver, ".shiny-notification-content")) }
      e2e_wait_for_idle(driver, timeout = timeout); seen <- union(seen, zzText(driver, ".shiny-notification-content"))
      done <- tryCatch({ e2e_wait_for_step_status(driver, omic, "differential_analysis", expect, timeout = 60000L); TRUE }, error = function(e) FALSE)
      if (done) break; cat("!! DA not", expect, "after click", try_n, "\n   notices seen:", paste(seen, collapse = " || "), "\n   modal:", zzText(driver, ".modal-dialog"), "\n   status text:", zzText(driver, paste0("#", id("da", "da_status"))), "\n") }
    if (!done) stop("the differential analysis never finished", call. = FALSE)
  }
  app$values <- function(driver, tag) {
    ask <- list(norm = c("apply_itsd", "itsd_aggregation", "norm_method", "ruv_design", "ruv_k_rule", "ruv_k_user", "ruv_mode", "ruv_grouping_variable", "min_pearson_correlation_threshold"),
      da = c("da_q_val_thresh", "treat_lfc_cutoff", "formula_string", "volcano_contrast", "volcano_assay"))
    out <- unlist(lapply(names(ask), function(tab) vapply(ask[[tab]], function(x) paste(tryCatch(driver$get_value(input = id(tab, x)), error = function(e) "<none>"), collapse = ","), "")))
    cat("\n-- page values ", tag, " --\n", paste(names(out), out, sep = " = ", collapse = "\n"), "\n", sep = ""); invisible(out)
  }
  app$load <- function(driver, file = NULL, confirm = TRUE, wait = TRUE) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout); zzClear(driver)
    if (!is.null(file)) { e2e_upload_file(driver, id("da", "session_archive_standard"), file)
      if (wait) zzWait(function() identical(driver$get_value(input = id("da", "session_archive_standard"))$name, basename(file)), 120, "the chosen file") }
    e2e_click_testid(driver, paste0(short, "-da-load-session"), timeout = timeout); Sys.sleep(3); e2e_wait_for_idle(driver, timeout = timeout)
    question <- zzText(driver, ".modal-dialog"); cat("\n-- question --\n", question, "\n", sep = "")
    if (nzchar(trimws(question))) { if (confirm) zzClick(driver, id("da", "confirm_load_session")) else driver$get_js("document.querySelector('.modal-footer [data-dismiss=modal],.modal-footer [data-bs-dismiss=modal]').click(); true"); Sys.sleep(3); e2e_wait_for_idle(driver, timeout = timeout) }
    zzNotes(driver, "after load"); invisible(question)
  }
  app$report <- function(driver, lane, label) {
    out <- tryCatch(report(driver, lane = lane, project_base_dir = e2e_project_base_dir(root, label), experiment_label = label, case_id = paste0(label, "-report"), description = "audit", timeout = timeout), error = function(e) { cat("report step:", conditionMessage(e), "\n"); NULL })
    zzNotes(driver, "report step"); found <- list.files(file.path(root, label, "results_summary", omic), "report.*[.]docx$", full.names = TRUE); cat("report file:", basename(found), file.size(found), "\n"); if (length(found)) found[[1]]
  }
  app
}
zzReportLines <- function(path, labels) {
  if (is.null(path)) return(character())
  body <- officer::docx_summary(officer::read_docx(path)); lines <- trimws(body$text[!is.na(body$text) & nzchar(trimws(body$text))])
  for (l in labels) lines <- gsub(l, "<project>", lines, fixed = TRUE)
  lines <- gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:]+)?", "<date>", lines); gsub("/[^ ]*/", "<dir>/", lines)
}
# What the .rds and the summary text say of an export.
zzRds <- function(file, tag) {
  s <- readRDS(file); cat("\n-- .rds ", tag, " --\n", sep = "")
  for (f in c("normalization_method", "itsd_applied", "itsd_aggregation", "ruv_mode", "correlation_threshold", "ruv_grouping_variable", "normalization_complete", "ruv_complete", "correlation_filtering_complete")) cat(f, "=", format(s[[f]]), "\n")
  cat("itsd_selections:", jsonlite::toJSON(s$itsd_selections, auto_unbox = TRUE), "\n")
  txt <- list.files(dirname(file), "filtered_session_summary[.]txt$", full.names = TRUE); if (length(txt)) cat("-- summary text --\n", readLines(txt[[1]]), sep = "\n"); invisible(s)
}

# ---- module-server level: the lane harness with own steps; everything is said into one file, printed at the end ----
zzLanes <- new.env()
zzSay <- function(...) cat(..., "\n", sep = "", file = getOption("zz.out"), append = TRUE)
zzSnap <- function(api) {
  wd <- api$workflow_data; m <- shiny::isolate(wd$state_manager)
  fields <- sort(names(shiny::isolate(shiny::reactiveValuesToList(wd, all.names = TRUE)))); fields <- setdiff(fields, c("state_manager", "processing_log"))
  bus <- vapply(fields, function(f) tryCatch(digest::digest(shiny::isolate(wd[[f]])), error = function(e) "<error>"), "")
  states <- unlist(guiEntryStateDigests(m)); out <- guiEntryOutputs(api$root, api$roots)
  list(bus = bus, head = tryCatch(m$.context$head$entity_id, error = function(e) "?"), closed = tryCatch(isTRUE(m$.context$closed), error = function(e) NA), history = guiEntryHistory(m), states = states,
    files = zzFiles(api$paths$base_dir), hidden = list.files(api$paths$base_dir, all.files = TRUE, recursive = FALSE, no.. = TRUE), staged = list.files(api$paths$source_dir, pattern = "^[.]dia|replaced_by", all.files = TRUE), out = vapply(out, digest::digest, ""))
}
zzDiffSnap <- function(a, b, tag) {
  d <- function(x, y) { k <- union(names(x), names(y)); k[is.na(x[k]) | is.na(y[k]) | x[k] != y[k]] }
  zzSay(tag, " => owner same: ", identical(a$head, b$head), "; history same: ", identical(a$history, b$history), "; states same: ", identical(a$states, b$states), "; bus changed: [", paste(d(a$bus, b$bus), collapse = ","), "]; files changed: [", paste(utils::head(d(a$files, b$files), 12), collapse = ","), "]; staged left: [", paste(setdiff(b$staged, a$staged), collapse = ","), "]; page changed: [", paste(sub("^.*_workflow-", "", d(a$out, b$out)), collapse = ","), "]")
}
zzTake <- function(api) { n <- api$log$notes; api$log$notes <- list(); for (x in n) zzSay("     [", x$type, "] ", x$message); invisible(n) }
zzOmicLane <- function(name, omic, study, more, norm = list(`norm-apply_itsd` = FALSE, `norm-norm_method` = "quantile", `norm-ruv_mode` = "skip")) {
  short <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
  study$lane_id <- name; study$zz_dir <- normalizePath(file.path(.e2e_fixture_root(), study$fixture_dir)); study$omic_type <- omic
  study$steps <- function(lane) {
    steps <- Filter(function(s) s$id %in% c("import", "design", "qc_finalize", "norm", "correlation", "session_export", "da"), guiEntryOmicsSteps(lane, short))
    ui <- function(n) get(paste0("mod_", short, "_", n, "_ui"), envir = asNamespace("MultiScholaR"))
    steps <- lapply(steps, function(s) { if (s$id == "norm") s$run <- function(api) { api$defaults(ui("norm"), "norm"); api$set(norm); api$set(list(`norm-run_normalization` = 1L)) }
      if (s$id == "da") s$run <- function(api) { api$defaults(ui("da"), "de"); api$set(list(`de-formula_string` = "~ 0 + group", `de-da_q_val_thresh` = 0.1, `de-treat_lfc_cutoff` = 0.3)); api$set(list(`de-run_da_analysis` = 1L)) }
      run <- s$run; s$run <- function(api) { run(api); zzSay("== ", name, " ", s$id); zzTake(api); if (s$id %in% c("design", "session_export", "da")) zzGroup(api, s$id) }; s })
    c(steps, more(short))
  }
  zzLanes[[name]] <- study
}
zzRun <- function(name) {
  out <- tempfile("zz-"); file.create(out); withr::local_options(zz.out = out)
  r <- tryCatch(guiEntryRunLane(name), error = function(e) { zzSay("LANE-ERROR ", conditionMessage(e)); NULL })
  zzHead(name); cat(readLines(out), sep = "\n"); cat("\n"); invisible(r)
}
zzLoadStep <- function(api, file, n, confirm = TRUE) {
  api$log$notes <- list(); asked <- api$log$modals
  if (!is.null(file)) do.call(api$root$setInputs, stats::setNames(list(data.frame(name = basename(file), size = file.size(file), type = "", datapath = file)), paste0(api$spec$id, "-de-session_archive_standard")))
  api$set(list(`de-load_filtered_session` = n)); modal <- length(api$log$modals) > length(asked)
  if (modal && confirm) api$set(list(`de-confirm_load_session` = n)); api$session$flushReact(); modal
}
zzGroup <- function(api, tag) { wd <- api$workflow_data; d <- shiny::isolate(wd$design_matrix); o <- tryCatch(withWorkflowStateScope(shiny::isolate(wd$state_manager), function() shiny::isolate(wd$state_manager)$getState()@design_matrix), error = function(e) NULL)
  say <- function(x) if (is.null(x$group)) "no group" else paste0(class(x$group)[1], " {", paste(if (is.factor(x$group)) levels(x$group) else unique(x$group), collapse = ","), "}")
  zzSay("   group order ", tag, ": page's design ", say(d), "; state's design ", say(o)) }

# With this option the app's own report template is used, not the test's short one.
zzSeed <- e2e_seed_report_template
e2e_seed_report_template <- function(...) if (isTRUE(getOption("zz.real_report"))) invisible(NULL) else zzSeed(...)

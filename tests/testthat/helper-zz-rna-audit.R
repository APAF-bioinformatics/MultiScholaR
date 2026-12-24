# Audit only (audit-rna-session-1224; never merged). Lines starting AUD are the evidence.
zz <- function(...) cat("AUD", paste(..., sep = " "), "\n")
zzT <- 300000L
zzId <- function(step, input) e2e_input_id("transcriptomics", step, input)
zzData <- function(dir, per = 4L, tech = 2L, groups = c("zeta", "alpha", "Mid"), seed = 77L, genes = 500L) {
  set.seed(seed); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  design <- do.call(rbind, lapply(groups, function(g) data.frame(group = g, unit = rep(seq_len(per), each = tech), tech = rep(seq_len(tech), per))))
  design$Run <- sprintf("%s_%02d_t%d", design$group, design$unit, design$tech)
  base <- stats::rgamma(genes, 2, 0.008); load <- stats::rnorm(genes, 0, 0.6)
  hidden <- stats::setNames(stats::rnorm(length(groups) * per), unique(paste(design$group, design$unit)))
  eff <- sapply(groups, function(g) { e <- rep(0, genes); e[sample.int(genes %/% 2L, 40L)] <- stats::rnorm(40L, 0, 1.5); e })
  counts <- vapply(seq_len(nrow(design)), function(j) as.numeric(stats::rnbinom(genes, size = 12,
    mu = base * exp(load * hidden[[paste(design$group[j], design$unit[j])]] + eff[, design$group[j]]))), numeric(genes))
  colnames(counts) <- design$Run
  ids <- sprintf("GN%04d", seq_len(genes))
  counts <- counts[, sample(ncol(counts))]
  utils::write.table(data.frame(GeneID = ids, GeneName = paste0("sym", ids), counts), file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  list(counts = file.path(dir, "counts.tsv"), design = design, groups = groups, controls = c(ids[(genes - 79L):genes], "NOT_THERE_1"), tech = tech)
}
zzJs <- function(d, script) d$get_js(script)
zzNotes <- function(d, tag) { x <- vapply(e2e_collect_notifications(d), function(n) gsub("[[:space:]]+", " ", n$text), ""); zz(tag, "NOTES:", paste(x, collapse = " || ")); invisible(x) }
zzText <- function(d, id) gsub("[[:space:]]+", " ", paste(as.character(zzJs(d, sprintf("(function(){var e=document.getElementById('%s');return e?e.innerText:'<absent>';})()", id))), collapse = " "))
zzStatus <- function(d, tag) { g <- e2e_state_digest(d); s <- vapply(c("setup_import", "design_matrix", "quality_control", "normalization", "differential_analysis", "session_summary"), function(k) as.character(e2e_digest_step_status(g, "transcriptomics", k) %||% "NULL"), "")
  zz(tag, "TICKS:", paste(names(s), s, sep = "=", collapse = " "), "| state:", tryCatch(as.character(e2e_digest_r6_current_state(g, "transcriptomics")), error = function(e) "?"), "| history:", tryCatch(paste(unlist(e2e_digest_r6_state_history(g, "transcriptomics")), collapse = ">"), error = function(e) "?")); invisible(s) }
zzPaths <- function(root, label) { b <- e2e_project_base_dir(root, label); r <- file.path(b, "results", "transcriptomics")
  list(base = b, source = file.path(b, "scripts", "transcriptomics"), da = file.path(r, "da_genes"), graphs = file.path(r, "publication_graphs"), qc = file.path(r, "gene_qc"),
    summary = file.path(b, "results_summary", "transcriptomics"), integration = file.path(b, "integration")) }
zzStart <- function(label, root, reuse = FALSE) {
  d <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(d, "tile-transcriptomics", timeout = 60000L)
  e2e_select_omics(d, "transcriptomics", timeout = 60000L)
  e2e_complete_project_setup(d, label, root, timeout = 60000L)
  if (reuse) { e2e_wait_for_selector(d, "btn-reuse-project", timeout = 60000L); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L) }
  e2e_wait_for_selector(d, "trx-tab-import", timeout = zzT)
  d
}
zzTab <- function(d, tab) e2e_switch_workflow_tab(d, "transcriptomics", tab, timeout = zzT)
zzStep <- function(d, step, status = "complete") e2e_wait_for_step_status(d, "transcriptomics", step, status, timeout = zzT)
zzImport <- function(d, x) { zzTab(d, "import"); e2e_upload_file(d, zzId("import", "assay1_file_std"), x$counts); e2e_wait_for_idle(d, timeout = zzT)
  e2e_click_testid(d, "trx-import-process", timeout = zzT); zzStep(d, "setup_import") }
zzDesign <- function(d, x, contrasts, controls = FALSE, sum = TRUE) {
  b <- function(i) zzId("design", paste0("builder-", i)); zzTab(d, "design"); e2e_wait_for_selector(d, "trx-tab-design", timeout = zzT)
  set <- function(i, v) e2e_set_input_and_idle(d, b(i), v, timeout = zzT); click <- function(i) e2e_click_input_id(d, b(i), timeout = zzT)
  pick <- function(i, v, multiple = TRUE) e2e_set_selectize_values(d, b(i), v, timeout = zzT, multiple = multiple)
  if (controls) e2e_set_input_and_idle(d, zzId("design", "ruv_control_list"), paste(x$controls, collapse = "\n"), timeout = zzT)
  set("main_tabs", "Factors"); for (g in x$groups) { set("new_factor", g); click("add_factor") }
  set("main_tabs", "Assign Metadata")
  for (g in x$groups) { runs <- x$design$Run[x$design$group == g]; pick("selected_runs", runs); e2e_wait_for_input_id(d, b("replicate_start"), timeout = zzT)
    pick("factor1_select", g, FALSE); click("assign_metadata") }
  if (sum && x$tech > 1L) { set("main_tabs", "Technical Replicates")
    for (u in unique(paste(x$design$group, x$design$unit))) { pick("tech_rep_samples", x$design$Run[paste(x$design$group, x$design$unit) == u]); click("assign_tech_reps") }
    zz("tech replicates:", zzText(d, b("tech_rep_summary"))) }
  set("main_tabs", "Contrasts")
  for (k in contrasts) { pick("contrast_group1", k[[1]], FALSE); pick("contrast_group2", k[[2]], FALSE); click("add_contrast") }
  click("save_results"); zzStep(d, "design_matrix"); zzNotes(d, "design")
}
zzQc <- function(d, remove = NULL) {
  qc <- function(i) zzId("qc", i); zzTab(d, "qc"); e2e_wait_for_selector(d, "trx-tab-qc", timeout = zzT)
  e2e_click_testid(d, "trx-qc-apply-filter", timeout = zzT); e2e_wait_for_r6_state(d, "transcriptomics", "trx_expression_filtered", timeout = zzT)
  if (!is.null(remove)) {
    e2e_set_input_and_idle(d, qc("trx_qc_tabs"), "Sample Quality", timeout = zzT); Sys.sleep(2)
    e2e_click_input_id(d, qc("samples-check_samples"), timeout = zzT); Sys.sleep(3); e2e_wait_for_idle(d, timeout = zzT)
    remove <- e2e_selectize_option_values(d, qc("samples-samples_to_remove"), timeout = zzT)[remove]; zz("removing", remove)
    e2e_set_selectize_values(d, qc("samples-samples_to_remove"), remove, timeout = zzT)
    e2e_click_input_id(d, qc("samples-remove_samples"), timeout = zzT); e2e_wait_for_r6_state(d, "transcriptomics", "trx_samples_removed", timeout = zzT)
    zz("sample removal:", zzText(d, qc("samples-sample_results"))) }
  e2e_set_input_and_idle(d, qc("trx_qc_tabs"), "Finalize QC", timeout = zzT); Sys.sleep(1)
  e2e_click_input_id(d, qc("s4_finalize-finalize_qc"), timeout = zzT); zzStep(d, "quality_control")
}
zzNorm <- function(d, ruv = NULL) { zzTab(d, "norm"); Sys.sleep(2)
  if (!is.null(ruv)) e2e_set_input_and_idle(d, zzId("norm", "ruv_design"), ruv, timeout = zzT)
  zz("ruv_design selected:", d$get_value(input = zzId("norm", "ruv_design")))
  e2e_click_testid(d, "trx-norm-run", timeout = zzT); Sys.sleep(8); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, "norm pressed")
  tryCatch(e2e_wait_for_step_status(d, "transcriptomics", "normalization", "complete", timeout = 90000L), error = function(e) { zzStatus(d, "norm failed"); zz("norm log:", substr(zzText(d, zzId("norm", "norm_log")), 1, 800)); stop(e) }); e2e_wait_for_idle(d, timeout = zzT) }
zzExport <- function(d, p, tag) { zzTab(d, "norm"); before <- list.files(p$source, pattern = "[.]msdia[.]tar$")
  e2e_click_testid(d, "trx-norm-export-session", timeout = zzT); until <- Sys.time() + 120; new <- character()
  while (!length(new) && Sys.time() < until) { Sys.sleep(1); new <- setdiff(list.files(p$source, pattern = "[.]msdia[.]tar$"), before) }
  e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, tag); if (!length(new)) { zz(tag, "NO EXPORT FILE"); return(NULL) }
  keep <- file.path(tempdir(), paste0(gsub("[^a-z0-9]", "", tolower(tag)), "-", basename(new))); file.copy(file.path(p$source, new), keep); zz(tag, "bytes", file.size(keep)); keep }
zzLoad <- function(d, archive = NULL, tag = "load") { zzTab(d, "de")
  if (!is.null(archive)) { e2e_upload_file(d, zzId("da", "session_archive_standard"), archive); e2e_wait_for_idle(d, timeout = zzT) }
  e2e_click_testid(d, "trx-da-load-session", timeout = zzT); Sys.sleep(3); e2e_wait_for_idle(d, timeout = zzT)
  zzNotes(d, tag); zzStatus(d, tag); zz(tag, "TEST SELECTED:", d$get_value(input = zzId("da", "da_test")), "q", d$get_value(input = zzId("da", "da_q_val_thresh")), "lfc", d$get_value(input = zzId("da", "treat_lfc_cutoff"))); zzTab(d, "norm"); Sys.sleep(3); zz(tag, "RUV OPTION SELECTED:", d$get_value(input = zzId("norm", "ruv_design")), d$get_value(input = zzId("norm", "ruv_k_rule")), d$get_value(input = zzId("norm", "ruv_k_user")), "| summary:", substr(zzText(d, zzId("norm", "ruv_design_summary")), 1, 500)); zzTab(d, "de") }
zzDa <- function(d, tag) { zzTab(d, "de"); Sys.sleep(2); zz(tag, "TEST RUN:", d$get_value(input = zzId("da", "da_test"))); e2e_click_testid(d, "trx-da-run", timeout = zzT); zzStep(d, "differential_analysis"); e2e_wait_for_idle(d, timeout = zzT) }
zzSummary <- function(d, label, tag) { s <- function(i) zzId("summary", i); zzTab(d, "summary"); e2e_wait_for_selector(d, "trx-tab-summary", timeout = zzT)
  e2e_click_testid(d, "trx-summary-ruviii-export", timeout = zzT); Sys.sleep(15); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, paste(tag, "ruviii"))
  zz(tag, "ruviii:", zzText(d, s("ruviii_status")))
  e2e_set_input_and_idle(d, s("experiment_label"), label, timeout = zzT); e2e_set_input_and_idle(d, s("description"), "audit", timeout = zzT)
  for (b in c("save-args", "copy-publication", "generate-report")) { e2e_click_testid(d, paste0("trx-summary-", b), timeout = 600000L); e2e_wait_for_idle(d, timeout = 600000L); zzNotes(d, paste(tag, b)) }
  report <- tryCatch({ e2e_wait_for_selector(d, "trx-summary-download-report", timeout = zzT)
    e2e_get_download(d, s("download_report"), artifact_dir = file.path(tempdir(), "zzreports"), filename = paste0(label, ".docx")) }, error = function(e) { zz(tag, "REPORT ERROR", conditionMessage(e)); NULL })
  zzStatus(d, paste(tag, "summary")); report }
zzClean <- function(x, labels) { for (l in labels) x <- gsub(l, "<P>", x, fixed = TRUE); x <- gsub("[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:.]+Z?)?", "<D>", x); x <- gsub("[0-9]{1,2} [A-Z][a-z]+ [0-9]{4}", "<D>", x); gsub("/[^ \"]*/", "<dir>/", x) }
zzCollect <- function(p, report, labels) {
  tab <- function(root, pat = "[.](csv|tsv|tab)$") { f <- sort(list.files(root, pattern = pat, recursive = TRUE)); stats::setNames(unname(tools::md5sum(file.path(root, f))), f) }
  xl <- list.files(file.path(p$summary), pattern = "[.]xlsx$", recursive = TRUE, full.names = TRUE)
  record <- jsonlite::read_json(file.path(p$source, "analysis_record.json"))
  strip <- function(x) { if (is.character(x)) { x <- zzClean(x, labels); x[grepl("^[0-9a-f]{40,64}$", x)] <- "<id>" }; if (!is.list(x)) return(x); if (!is.null(names(x))) x <- x[!grepl("entity_id|_at$|^store_identity$|^generated|seconds|^session$", names(x))]; lapply(x, strip) }
  list(da = tab(p$da), qc = tab(p$qc), graphs = sort(list.files(p$graphs, recursive = TRUE)), source = tab(p$source), integration = tab(p$integration),
    xlsx = stats::setNames(lapply(sort(xl), function(f) digest::digest(lapply(openxlsx::getSheetNames(f), function(s) openxlsx::read.xlsx(f, sheet = s)))), basename(sort(xl))),
    copied = sort(list.files(p$summary, recursive = TRUE)), record = strip(record),
    study = zzClean(readLines(file.path(p$source, "study_parameters.txt"), warn = FALSE), labels),
    report = if (!is.null(report)) { b <- officer::docx_summary(officer::read_docx(report)); zzClean(trimws(b$text[!is.na(b$text) & nzchar(trimws(b$text))]), labels) })
}
zzAt <- function(x, i) if (i %in% names(x)) x[[i]] else "<absent>"
zzCompareOne <- function(a, b, n, tag) { same <- identical(a[[n]], b[[n]]); zz(tag, "COMPARE", n, if (same) "SAME" else "DIFFERENT", "items", length(a[[n]]), length(b[[n]]))
  if (same) return(invisible(NULL))
  if (n %in% c("study", "report", "copied", "graphs")) {
    zz(tag, n, "only uninterrupted:", paste(utils::head(setdiff(a[[n]], b[[n]]), 12), collapse = " ## ")); zz(tag, n, "only loaded:", paste(utils::head(setdiff(b[[n]], a[[n]]), 12), collapse = " ## ")); return(invisible(NULL)) }
  k <- union(names(a[[n]]), names(b[[n]])); state <- vapply(k, function(i) if (!i %in% names(a[[n]])) "only loaded" else if (!i %in% names(b[[n]])) "only uninterrupted" else if (identical(zzAt(a[[n]], i), zzAt(b[[n]], i))) "same" else "DIFFERS", "")
  zz(tag, n, "not the same:", paste(k[state != "same"], state[state != "same"], sep = "=", collapse = " ; "))
  if (n == "record") zz(tag, paste(utils::head(capture.output(print(waldo::compare(a[[n]], b[[n]], max_diffs = 20))), 90), collapse = "\n   ")) }
zzCompare <- function(a, b, tag) for (n in names(a)) tryCatch(zzCompareOne(a, b, n, tag), error = function(e) zz(tag, "COMPARE ERROR", n, conditionMessage(e)))
zzCollectSafe <- function(...) tryCatch(zzCollect(...), error = function(e) { zz("COLLECT ERROR", conditionMessage(e)); list() })
zzRun <- function(tag, code) tryCatch(force(code), error = function(e) { zz(tag, "SCENARIO ERROR", conditionMessage(e)); testthat::fail(paste(tag, conditionMessage(e))) })
zzTry <- function(tag, code) tryCatch(force(code), error = function(e) zz(tag, "PART ERROR", conditionMessage(e)))
zzTree <- function(base) { f <- list.files(base, recursive = TRUE, all.files = TRUE); f <- f[!file.info(file.path(base, f))$isdir]; f <- f[!grepl("[.]dia-native-|[.]log$|duckdb|/logs/", f)]; stats::setNames(unname(tools::md5sum(file.path(base, f))), f) }
zzTreeDiff <- function(a, b, tag) { n <- union(names(a), names(b)); k <- n[!(n %in% names(a) & n %in% names(b)) | is.na(match(paste(n, a[n]), paste(n, b[n])))]; zz(tag, "FILES", if (length(k)) paste("CHANGED:", paste(utils::head(k, 40), collapse = " ")) else "UNCHANGED", "of", length(a)) }
zzPage <- function(d) { g <- d$get_values(input = TRUE)$input; g <- g[grepl("transcriptomics_workflow", names(g))]; g <- g[!grepl("session_archive|load_filtered|confirm_replace|clientdata|_rows_|_state$|_cell|search|plotly|_tabs$", names(g))]
  text <- list(); for (t in c("qc", "norm", "de", "summary")) { zzTab(d, t); Sys.sleep(4); e2e_wait_for_idle(d, timeout = zzT); text[[t]] <- zzJs(d, "Array.from(document.querySelectorAll('.tab-pane.active')).filter(e=>e.offsetParent!==null).map(e=>e.innerText).join(' ')") }
  list(inputs = g, text = lapply(text, function(x) gsub("[[:space:]]+", " ", x)), ticks = zzStatus(d, "page")) }
zzPageDiff <- function(a, b, tag) { k <- union(names(a$inputs), names(b$inputs)); bad <- k[!vapply(k, function(i) identical(a$inputs[[i]], b$inputs[[i]]), NA)]; zz(tag, "INPUTS changed:", paste(bad, collapse = " ")); for (t in names(a$text)) { zz(tag, "TEXT", t, if (identical(a$text[[t]], b$text[[t]])) "SAME" else { x <- strsplit(a$text[[t]], " ")[[1]]; y <- strsplit(b$text[[t]], " ")[[1]]; paste("DIFFERENT only before:", paste(utils::head(setdiff(x, y), 25), collapse = " "), "|| only after:", paste(utils::head(setdiff(y, x), 25), collapse = " ")) }) }; zz(tag, "TICKS same:", identical(a$ticks, b$ticks)) }
zzModal <- function(d) gsub("[[:space:]]+", " ", zzJs(d, "Array.from(document.querySelectorAll('.modal-dialog')).map(e=>e.innerText).join(' ')"))
zzPress <- function(d, file = NULL, tag) { zzTab(d, "de"); if (!is.null(file)) { e2e_upload_file(d, zzId("da", "session_archive_standard"), file); e2e_wait_for_idle(d, timeout = zzT) }; e2e_click_testid(d, "trx-da-load-session", timeout = zzT); Sys.sleep(5); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, tag); zz(tag, "QUESTION:", zzModal(d)) }
zzDaAgain <- function(d, tag) { zzTab(d, "de"); Sys.sleep(2); e2e_click_testid(d, "trx-da-run", timeout = zzT); Sys.sleep(25); e2e_wait_for_idle(d, timeout = zzT); zzStep(d, "differential_analysis"); zzNotes(d, tag) }

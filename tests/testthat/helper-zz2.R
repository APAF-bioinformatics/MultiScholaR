# Audit probe (not for merge), second round: journeys over own, other, renamed and re-imported projects.
zz2App <- function(omic, root) {
  app <- zzApp(omic, root); id <- app$id; timeout <- 240000L; app$root <- root
  app$enter <- function(d) for (k in 1:40) { if (isTRUE(d$get_js(sprintf("!!document.getElementById('%s_workflow-%s_tabs')", omic, omic)))) break; Sys.sleep(1) }
  app$fresh <- function(label) { d <- app$start(label); app$enter(d); d }
  app$open <- function(label) { d <- app$start(label); e2e_wait_for_selector(d, "btn-reuse-project", timeout = 60000L); Sys.sleep(1); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L); app$enter(d); Sys.sleep(3); e2e_wait_for_idle(d, timeout = timeout); d }
  app$import <- function(d, lane, contrasts = lane$expected_contrasts) {
    e2e_switch_workflow_tab(d, omic, "import", timeout = timeout)
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); Sys.sleep(3); q <- zzText(d, ".modal-dialog"); if (nzchar(trimws(q))) { cat("import asks:", q, "\n"); d$get_js("var b=document.querySelector('.modal-footer .btn-primary,.modal-footer .btn-danger,.modal-footer .btn-warning'); if (b) b.click(); true"); Sys.sleep(3) }
    e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 120000L); e2e_wait_for_idle(d, timeout = timeout)
    design <- e2e_read_lane_design(lane); b <- function(x) id("design", paste0("builder-", x)); e2e_switch_workflow_tab(d, omic, "design", timeout = timeout); Sys.sleep(3); e2e_wait_for_idle(d, timeout = timeout)
    e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = timeout)
    for (g in unique(design$group)) { e2e_set_input_and_idle(d, b("new_factor"), g, timeout = timeout); e2e_click_input_id(d, b("add_factor"), timeout = timeout) }
    e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = timeout); have <- e2e_selectize_option_values(d, b("selected_runs"), timeout = timeout)
    for (g in unique(design$group)) { e2e_set_selectize_values(d, b("selected_runs"), e2e_match_available_values(design$sample[design$group == g], have), timeout = timeout); e2e_wait_for_input_id(d, b("replicate_start"), timeout = timeout)
      e2e_set_selectize_values(d, b("factor1_select"), g, timeout = timeout, multiple = FALSE); e2e_click_input_id(d, b("assign_metadata"), timeout = timeout) }
    e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = timeout)
    for (x in contrasts) { p <- strsplit(x, "_vs_", fixed = TRUE)[[1]]; ch <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = timeout)
      for (k in 1:2) e2e_set_selectize_values(d, b(paste0("contrast_group", k)), e2e_match_available_values(p[[k]], ch), timeout = timeout, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = timeout); Sys.sleep(1) }
    e2e_click_input_id(d, b("save_results"), timeout = timeout); Sys.sleep(2); q <- zzText(d, ".modal-dialog"); if (nzchar(trimws(q))) { cat("design asks:", q, "\n"); d$get_js("var b=document.querySelector('.modal-footer .btn-warning,.modal-footer .btn-primary'); if (b) b.click(); true"); Sys.sleep(5); e2e_wait_for_idle(d, timeout = timeout) }
    e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
    list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]](d, timeout = 120000L); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 120000L) }
  app$norm <- function(d, set, corr, untick = NULL) { e2e_switch_workflow_tab(d, omic, "norm", timeout = timeout); for (n in names(untick)) app$untick(d, n, untick[[n]]); app$set(d, set); app$normalise(d); app$correlation(d, corr) }
  # Choose a file as the desktop does (by its path), or nothing, and press Load; answer what is asked.
  app$press <- function(d, path = NULL, answer = TRUE, tag = "") {
    e2e_switch_workflow_tab(d, omic, "de", timeout = timeout); zzClear(d); Sys.sleep(1)
    if (!is.null(path)) { d$get_js(sprintf("Shiny.setInputValue(%s, %s); true", jsonlite::toJSON(id("da", "session_archive_standard"), auto_unbox = TRUE), jsonlite::toJSON(list(name = basename(path), datapath = path, at = as.numeric(Sys.time())), auto_unbox = TRUE, digits = NA))); Sys.sleep(1.5) }
    t0 <- Sys.time(); e2e_click_testid(d, paste0(app$short, "-da-load-session"), timeout = timeout); said <- ""; q <- ""
    look <- function(seconds) for (k in seq_len(seconds * 2)) { Sys.sleep(.5); n <- zzText(d, ".shiny-notification"); if (nchar(trimws(n)) > 2 && !grepl("Loading filtered", n)) said <<- n; q <<- zzText(d, ".modal-dialog"); if (nzchar(trimws(q)) || grepl("loaded[.] Next|loaded, |loaded:|not loaded|nothing was loaded|could not be loaded|Error loading|already open|, loaded[.]", said)) break }
    look(90); cat("\n== press ", tag, " (", if (is.null(path)) "no file chosen" else basename(path), ") after ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s\n   question: ", gsub("\\s+", " ", q), "\n", sep = ""); asked <- q
    if (nzchar(trimws(asked))) { if (isTRUE(answer)) { said <- ""; for (b in c("confirm_load_session", "confirm_replace_session")) zzClick(d, id("da", b)); for (k in 1:20) { Sys.sleep(.5); if (!nzchar(trimws(zzText(d, ".modal-dialog")))) break }; look(90); if (nzchar(trimws(q))) cat("   SECOND question: ", gsub("\\s+", " ", q), "\n") } else { d$get_js("document.querySelector('.modal-footer [data-dismiss=modal],.modal-footer [data-bs-dismiss=modal]').click(); true"); Sys.sleep(2); cat("   answered Cancel\n") } }
    e2e_wait_for_idle(d, timeout = timeout); cat("   said: ", gsub("\\s+", " ", said), "\n"); invisible(list(question = asked, said = said)) }
  app$run <- function(d, q = NULL, lfc = NULL) { r <- try(app$da(d, q, lfc)); !inherits(r, "try-error") }
  app$files <- function(label) zzFiles(app$paths(label)$base_dir)
  app$snap <- function(label) { x <- app$files(label); x[!grepl("replaced_by_session_load", names(x))] }
  app$steps <- function(d) { g <- tryCatch(e2e_state_digest(d), error = function(e) NULL); k <- c("setup_import", "design_matrix", "quality_control", "normalization", "differential_analysis", "session_summary"); cat("   steps:", paste(k, vapply(k, function(x) as.character(tryCatch(e2e_digest_step_status(g, omic, x), error = function(e) "?") %||% "none"), ""), sep = "=", collapse = " "), "\n") }
  app
}
zz2Copy <- function(from, to) { dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); r <- system2("cp", c("-a", shQuote(from), shQuote(to))); if (r != 0) stop("copy failed"); invisible(to) }
# Files of the finished project that belong to another analysis: `other` = files that analysis made (md5), `own` = the analysis' own files.
zz2Foreign <- function(now, own, other, tag) {
  now <- now[!grepl("replaced_by_session_load|import_sources|^data/|/config[.]ini$|[.]rmd$|[.]msdia[.]tar$|native_export|export_complete|filtered_session_(latest|[0-9])|_filtered_session_data_|session_state_|session_project_id|archive_pair", names(now))]
  f <- now[now %in% other & !now %in% own]; cat("\n-- files of the OTHER analysis in ", tag, ": ", length(f), " --\n", sep = ""); if (length(f)) cat(paste("  ", names(f)), sep = "\n")
  strip <- function(x) gsub("[0-9]{8}_[0-9]{6}|[0-9]{4}-[0-9]{2}-[0-9]{2}", "<t>", x); extra <- setdiff(strip(names(now)), strip(names(own))); lost <- setdiff(strip(names(own)), strip(names(now)))
  lost <- lost[!grepl("replaced_by_session_load|import_sources|^data/|/config[.]ini$|[.]rmd$|[.]msdia[.]tar$|native_export|export_complete|filtered_session_|session_state_|session_project_id|archive_pair", lost)]
  cat("names not in the reference project:", paste(extra, collapse = " | "), "\nnames only in the reference project:", paste(lost, collapse = " | "), "\n") }
zz2Settings <- function(dir, short, tag) { f <- file.path(dir, paste0(short, "_filtered_session_data_latest.rds")); s <- readRDS(f); k <- c("normalization_method", "itsd_applied", "itsd_aggregation", "ruv_mode", "correlation_threshold", "ruv_grouping_variable", "log_offset", "experiment_label"); cat("\n-- settings in the .rds ", tag, " --\n   ", paste(k, vapply(k, function(x) paste(format(s[[x]]), collapse = ","), ""), sep = "=", collapse = "; "), "; itsd ", as.character(jsonlite::toJSON(s$itsd_selections, auto_unbox = TRUE)), "\n", sep = ""); invisible(s) }
zz2Text <- function(dir, tag) for (f in c("study_parameters.txt")) { p <- file.path(dir, f); cat("\n-- ", f, " ", tag, " --\n", sep = ""); if (file.exists(p)) { x <- readLines(p, warn = FALSE); cat(grep("norm|itsd|ruv|corr|formula|contrast|thresh|lfc|q_val|groupKO|groupDR|aggreg|log", x, ignore.case = TRUE, value = TRUE), sep = "\n") } else cat("absent\n") }
zz2TextDiff <- function(a, b, tag) { r <- function(p) { x <- if (file.exists(p)) readLines(p, warn = FALSE) else "<absent>"; x <- gsub("/tmp/[^ ]*|[0-9]{4}-[0-9]{2}-[0-9]{2}[ T_]?[0-9:]*|[0-9]{8}_[0-9]{6}", "<x>", x); x[nzchar(trimws(x))] }; a <- r(a); b <- r(b); cat("\n-- text only without a load, ", tag, " --\n", sep = ""); cat(utils::head(setdiff(a, b), 40), sep = "\n"); cat("\n-- text only after the load, ", tag, " --\n", sep = ""); cat(utils::head(setdiff(b, a), 40), sep = "\n"); cat("\n") }
zz2Report <- function(a, b, labels, tag) { a <- zzReportLines(a, labels); b <- zzReportLines(b, labels); cat("\n-- report ", tag, ": lines ", length(a), " and ", length(b), " --\n-- only without a load --\n", sep = ""); cat(utils::head(setdiff(a, b), 25), sep = "\n"); cat("\n-- only after the load --\n"); cat(utils::head(setdiff(b, a), 25), sep = "\n"); cat("\n") }
zz2Pictures <- function(docx, own, other, tag) { if (is.null(docx)) return(cat("no report", tag, "\n")); dir <- tempfile("docx"); utils::unzip(docx, exdir = dir); h <- unname(tools::md5sum(list.files(file.path(dir, "word", "media"), full.names = TRUE))); cat("pictures in the report", tag, ":", length(h), "; of the other analysis:", sum(h %in% other & !h %in% own), "; of its own reference:", sum(h %in% own), "\n") }
zz2Lane <- function(name, omic, seed, assays, prefix = "") { l <- zzStudy(name, omic, seed = seed, assays = assays, prefix = prefix, samples = c(paste0("WT_", 1:4), paste0("KO_", 1:4), paste0("DR_", 1:4))); l$expected_contrasts <- list("KO_vs_WT", "DR_vs_WT"); l }

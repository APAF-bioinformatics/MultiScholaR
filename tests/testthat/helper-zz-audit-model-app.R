# Audit only (never merged): the managed route in the running app, with numbered batches. Lines starting AUD are the evidence.
audAppStart <- function(id, omic, root, reuse = FALSE, envir = parent.frame()) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  d <- e2e_new_app_driver(case_id = id, launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(e2e_call_driver_method(d, "stop", required = FALSE), envir = envir)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L)
  e2e_complete_project_setup(d, "audproj", root, timeout = 60000L)
  if (reuse) { Sys.sleep(2); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L) }
  Sys.sleep(3)
  paths <- switch(omic, proteomics = e2e_proteomics_project_paths(root, "audproj"), lipidomics = e2e_lipidomics_project_paths(root, "audproj"), metabolomics = e2e_metabolomics_project_paths(root, "audproj"))
  if (omic == "proteomics") guiEntryInstallUniprotCache(paths)
  list(d = d, omic = omic, paths = paths)
}
audJs <- function(a, code) audTry(a$d$get_js(code))
audVal <- function(a, id) audJs(a, sprintf("(document.getElementById('%s')||{}).value", id))
audSaid <- function(a, label) aud(a$lane, "|", label, "| page:", substr(gsub("[[:space:]]+", " ", audJs(a, "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' || ')")), 1, 900))
audGo <- function(a, what) { tab <- if (a$omic == "proteomics") c(design = "design_matrix", da = "differential_expression", summary = "session_summary")[[what]] else c(design = "design", da = "de", summary = "summary")[[what]]
  e2e_switch_workflow_tab(a$d, a$omic, tab, timeout = 120000L); Sys.sleep(1.5) }
audAppState <- function(a, label) { audGo(a, "da"); box <- audVal(a, e2e_input_id(a$omic, "da", "formula_string"))
  ini <- audTry(paste(trimws(sub("^[^=]*=", "", grep("^\\s*formula_string", readLines(file.path(a$paths$source_dir, "config.ini")), value = TRUE))), collapse = "|"))
  aud(a$lane, "|", label, "| box:", box, "| design box:", audVal(a, e2e_input_id(a$omic, "design", "builder-formula_string")), "| config.ini:", ini); invisible(box) }
audAppDesign <- function(a, lane, B, formula, groups = NULL, pairs = list(c("KO", "WT"))) {
  d <- a$d; b <- function(x) e2e_input_id(a$omic, "design", paste0("builder-", x)); t <- 60000L; design <- e2e_read_lane_design(lane); if (!is.null(groups)) design$group <- groups; audGo(a, "design")
  e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = t)
  for (g in unique(design$group)) { e2e_set_input_and_idle(d, b("new_factor"), g, timeout = t); e2e_click_input_id(d, b("add_factor"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = t); runs <- e2e_selectize_option_values(d, b("selected_runs"), timeout = t); sample <- e2e_match_available_values(design$sample, runs)
  for (g in unique(design$group)) { e2e_set_selectize_values(d, b("selected_runs"), sample[design$group == g], timeout = t); e2e_wait_for_input_id(d, b("replicate_start"), timeout = t)
    e2e_set_selectize_values(d, b("factor1_select"), g, timeout = t, multiple = FALSE); e2e_click_input_id(d, b("assign_metadata"), timeout = t) }
  for (v in unique(B)) { e2e_set_selectize_values(d, b("selected_runs"), sample[B == v], timeout = t); e2e_set_input_and_idle(d, b("batch_value"), v, timeout = t); e2e_click_input_id(d, b("assign_batch"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = t); ch <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = t)
  for (p in pairs) { e2e_set_selectize_values(d, b("contrast_group1"), e2e_match_available_values(p[1], ch), timeout = t, multiple = FALSE); e2e_set_selectize_values(d, b("contrast_group2"), e2e_match_available_values(p[2], ch), timeout = t, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Formula", timeout = t); e2e_set_input_and_idle(d, b("formula_string"), formula, timeout = t); e2e_click_input_id(d, b("save_results"), timeout = 120000L)
  e2e_wait_for_step_status(d, a$omic, "design_matrix", "complete", timeout = 180000L)
}
audAppNorm <- function(a, export = TRUE) {
  d <- a$d; t <- 240000L
  if (a$lane == "prot_dia_limpa") { e2e_run_prot_dia_limpa_qc(d, timeout = t); tryCatch(e2e_run_prot_dia_limpa_normalization_export(d, timeout = if (export) t else 60000L), error = function(e) aud(a$lane, "| export:", substr(conditionMessage(e), 1, 200)))
  } else if (a$omic == "proteomics") { if (a$lane == "prot_dia") e2e_run_prot_dia_qc(d, timeout = t) else e2e_run_prot_protein_qc(d, timeout = t); e2e_wait_for_step_status(d, "proteomics", "quality_control", "complete", timeout = t)
    if (export) e2e_run_prot_normalization_export(d, timeout = t) else { nm <- function(x) e2e_input_id("proteomics", "norm", x)
      e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); e2e_set_input_and_idle(d, nm("ruv_mode"), "skip", timeout = t); e2e_click_testid(d, "prot-norm-run", timeout = t)
      e2e_wait_for_r6_state(d, "proteomics", "normalized", timeout = t); e2e_set_input_and_idle(d, nm("norm_qc_tabs"), "Correlation Filtering", timeout = t); e2e_click_input_id(d, nm("skip_correlation_filter"), timeout = t) }
    e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = t)
  } else if (a$omic == "lipidomics") { e2e_run_lipid_qc_finalize(d, timeout = t); e2e_wait_for_step_status(d, a$omic, "quality_control", "complete", timeout = t); e2e_run_lipid_normalization_export(d, timeout = t)
  } else { e2e_run_metab_qc_finalize(d, timeout = t); e2e_wait_for_step_status(d, a$omic, "quality_control", "complete", timeout = t); e2e_run_metab_normalization_export(d, timeout = t) }
  e2e_wait_for_idle(d, timeout = t); Sys.sleep(4)
}
audAppRun <- function(a, label, formula = NULL) {
  audGo(a, "da"); if (!is.null(formula)) e2e_set_input_and_idle(a$d, e2e_input_id(a$omic, "da", "formula_string"), formula, timeout = 60000L)
  old <- audResultHash(a); e2e_click_da_run(a$d, a$omic, timeout = 60000L)
  if (a$omic == "proteomics") e2e_click_optional_input_id(a$d, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 20000L)
  ps <- audTry(system("ps -eo args | grep -iE 'R( |$)|Rscript|callr|worker' | grep -v grep | cut -c1-110 | sort | uniq -c", intern = TRUE)); if (label == "1 typed") aud(a$lane, "| processes during the run:", paste(ps, collapse = " ; "))
  e2e_wait_for_step_status(a$d, a$omic, if (a$omic == "proteomics") "differential_expression" else "differential_analysis", "complete", timeout = 300000L)
  for (i in 1:60) { if (!identical(old, audResultHash(a))) break; Sys.sleep(2) }; Sys.sleep(5); audSaid(a, paste(label, "DA"))
}
audTablesOf <- function(a) audTables(list(paths = a$paths))
audResultHash <- function(a) { f <- audResultsFile(list(paths = a$paths)); unname(tools::md5sum(f)) }
audArchive <- function(a) { # the tested object from the project's own session export
  if (a$omic != "proteomics") return(readRDS(file.path(a$paths$source_dir, omicGuiConfig(a$omic)$da$session_load$file))$current_s4_object)
  archive <- list.files(a$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE); archive <- archive[order(file.mtime(archive), decreasing = TRUE)][1L]
  root <- tempfile("open-"); p <- list(source_dir = file.path(root, "s"), protein_qc_dir = file.path(root, "p"), peptide_qc_dir = file.path(root, "q"), publication_graphs_dir = file.path(root, "g"), time_dir = file.path(root, "t")); for (x in p) dir.create(x, recursive = TRUE)
  session <- new.env(parent = emptyenv()); session$userData <- new.env(parent = emptyenv()); session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
  w <- new.env(parent = emptyenv()); w$state_manager <- WorkflowState$new(audit_enabled = FALSE)
  adoptDIANativeSession(openDIANativeSession(archive, p$source_dir), w, session, p$source_dir, p); withDIAStateScope(w$state_manager, function() w$state_manager$getState())
}
audAppFit <- function(a, label, formula, object) audTry({
  local({ audObject <- function(probe) object; f <- audFit; r <- audReference; environment(r) <- list2env(list(audObject = audObject), parent = environment(audReference)); environment(f) <- list2env(list(audReference = r), parent = environment(audFit))
    f(list(paths = a$paths, lane = list(lane_id = a$lane)), label, formula) }) })
audAppRecords <- function(a, label) {
  audGo(a, "summary"); e2e_set_input_and_idle(a$d, e2e_input_id(a$omic, "summary", "experiment_label"), "audproj", timeout = 60000L)
  for (x in c("save_workflow_args", "copy_publication", "generate_report")) { e2e_click_summary_action(a$d, a$omic, x); tryCatch(e2e_wait_for_idle(a$d, timeout = 240000L), error = function(e) NULL); Sys.sleep(4) }
  for (i in 1:40) { x <- list.files(a$paths$base_dir, pattern = "_report_.*[.](docx|html)$", recursive = TRUE); if (length(x)) break; Sys.sleep(3) }; Sys.sleep(4); audSaid(a, paste(label, "summary"))
  api <- list(set = function(...) NULL, press = function(...) NULL, tabs = "x"); audRecords(api, list(lane = list(lane_id = a$lane, omic_type = a$omic), paths = a$paths, clear_notes = function() NULL, notes = function() character()), label)
}
audApp <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; n <- lane$sample_count / 2; B <- audBatches(n); F1 <- "~ 0 + group + batch"; F0 <- "~ 0 + group"
  root <- file.path(tempdir(), paste0("audapp-", lane_id)); step <- function(name, expr) tryCatch(expr, error = function(e) aud(lane_id, "| APP ERROR in", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  saved <- NULL; object <- NULL
  step("typed", local({ a <- c(audAppStart(paste0("AUD-", lane_id), omic, root), lane = lane_id)
    e2e_upload_lane_inputs(a$d, lane); if (lane_id == "prot_dia_limpa") e2e_set_input_and_idle(a$d, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(a$d, omic); e2e_wait_for_step_status(a$d, omic, "setup_import", "complete", timeout = 180000L)
    audAppDesign(a, lane, B, F1); saved <<- audFolder(list(paths = a$paths)); audAppNorm(a); object <<- audTry(audArchive(a)); if (is.character(object)) aud(lane_id, "| object:", object)
    audAppState(a, "1 before DA"); audAppRun(a, "1 typed"); audAppState(a, "1 after DA"); audAppFit(a, "1 typed", F1, object); audAppRecords(a, "1 typed")
    audAppRun(a, "2 edited", F0); audAppState(a, "2 edited, after DA"); audAppFit(a, "2 edited", F0, object); audAppRecords(a, "2 edited"); audGo(a, "design"); audAppState(a, "2 tab left and reopened") }))
  step("reopened", local({ a <- c(audAppStart(paste0("AUDR-", lane_id), omic, root, reuse = TRUE), lane = lane_id); audGo(a, "da"); e2e_click_da_load_session(a$d, omic, timeout = 60000L); e2e_wait_for_idle(a$d, timeout = 180000L); Sys.sleep(8); audSaid(a, "3 load"); audAppState(a, "3 session reopened (last fitted: group only)")
    audAppRun(a, "3 reopened"); audAppFit(a, "3 reopened as shown (group only)", F0, object); audAppRun(a, "3b back to batch", F1); audAppFit(a, "3b back to batch", F1, object); audAppState(a, "3b") }))
  step("folder", local({ a <- c(audAppStart(paste0("AUDF-", lane_id), omic, paste0(root, "-new")), lane = lane_id); audGo(a, "design")
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L); e2e_set_input_and_idle(a$d, e2e_input_id(omic, "design", if (omic == "proteomics") "import_dir_text" else "import_dir"), saved, timeout = 60000L)
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L); e2e_wait_for_idle(a$d, timeout = 180000L); audSaid(a, "4 folder import"); e2e_wait_for_step_status(a$d, omic, "design_matrix", "complete", timeout = 180000L); audAppState(a, "4 folder just imported"); audLines(a, "4 folder just imported")
    audAppNorm(a, export = FALSE); audSaid(a, "4 norm"); audAppState(a, "4 folder before DA"); audAppRun(a, "4 folder"); audAppState(a, "4 folder after DA"); audAppFit(a, "4 folder", F1, object); audAppRecords(a, "4 folder") }))
  testthat::succeed()
}

audLines <- function(a, label) aud(a$lane, "|", label, "| lines on the page:", gsub("\\s+", " ", audJs(a, "Array.from(document.querySelectorAll('[id$=da_residual_df_lines],[id$=residual_df_line]')).filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.id+': '+e.innerText.replace(/Residual degrees of freedom of[^]*?for other terms[.]/g,'(df line)').replace(/Only [0-9]+ residual[^]*?samples leave more[.]/g,'(low df)');}).join(' || ')")))
audRefuse <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; F1 <- "~ 0 + group + batch"
  g <- as.character(e2e_read_lane_design(lane)$group); g[ave(seq_along(g), g, FUN = function(i) seq_along(i) > ceiling(length(i) * 2 / 3)) == 1] <- "ZZ"; B <- ifelse(g == "ZZ", "2", "1")
  root <- file.path(tempdir(), paste0("audref-", lane_id)); saved <- NULL; step <- function(name, expr) tryCatch(expr, error = function(e) aud(lane_id, "| APP ERROR in", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  step("refuse", local({ a <- c(audAppStart(paste0("AUDX-", lane_id), omic, root), lane = lane_id)
    e2e_upload_lane_inputs(a$d, lane); if (lane_id == "prot_dia_limpa") e2e_set_input_and_idle(a$d, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(a$d, omic); e2e_wait_for_step_status(a$d, omic, "setup_import", "complete", timeout = 180000L)
    audAppDesign(a, lane, B, F1, g, list(c("KO", "WT"), c("ZZ", "WT"))); audSaid(a, "R1 design saved"); audLines(a, "R1 Design page"); saved <<- audFolder(list(paths = a$paths)); audAppNorm(a); object <- audTry(audArchive(a))
    audGo(a, "da"); audLines(a, "R1 analysis page before the run"); audAppRun(a, "R1"); audLines(a, "R1 analysis page after the run"); audAppFit(a, "R1", F1, object)
    t <- audTablesOf(a); for (f in utils::head(names(t), 6)) { k <- intersect(c("comparison", "friendly_name"), names(t[[f]]))[1]; aud(lane_id, "| R1 table", f, nrow(t[[f]]), if (!is.na(k)) paste(unique(t[[f]][[k]]), collapse = ",")) }
    audAppRecords(a, "R1")
    x <- list.files(a$paths$base_dir, pattern = "analysis_record.json", recursive = TRUE, full.names = TRUE); aud(lane_id, "| R1 record not_estimable:", audTry(substr(jsonlite::toJSON(jsonlite::read_json(x[1])$analyses$differential_abundance$model$not_estimable, auto_unbox = TRUE), 1, 500)))
    audAppRun(a, "R2 replicates", "~ 0 + group + replicates"); audLines(a, "R2 replicates after the run"); audAppFit(a, "R2 replicates", "~ 0 + group + replicates", object) }))
  step("donor", local({ folder <- audFolder(list(paths = list(source_dir = saved)), function(d) { d$donor <- d$replicates; d }, "~ 0 + group + donor", "donor")
    a <- c(audAppStart(paste0("AUDY-", lane_id), omic, paste0(root, "-new")), lane = lane_id); audGo(a, "design")
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L); e2e_set_input_and_idle(a$d, e2e_input_id(omic, "design", if (omic == "proteomics") "import_dir_text" else "import_dir"), folder, timeout = 60000L)
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L); e2e_wait_for_idle(a$d, timeout = 180000L); audSaid(a, "R3 donor folder import"); audLines(a, "R3 Design page"); e2e_wait_for_step_status(a$d, omic, "design_matrix", "complete", timeout = 180000L); aud(lane_id, "| R3 sub-tab open:", audJs(a, "Array.from(document.querySelectorAll('.nav-link.active,.nav-tabs li.active a')).map(function(e){return e.innerText;}).join(' / ')")); audGo(a, "design"); aud(lane_id, "| R3 click Formula:", audJs(a, "(function(){var x=Array.from(document.querySelectorAll('a[data-value=Formula]')); x.forEach(function(e){e.click();}); return x.length+' links, visible '+x.filter(function(e){return e.offsetParent!==null;}).length;})()")); Sys.sleep(15); audLines(a, "R3 Design page, Formula sub-tab opened"); aud(lane_id, "| R3 formula box:", audVal(a, e2e_input_id(omic, "design", "builder-formula_string")), "| element:", audJs(a, "(function(){var e=document.querySelector('[id$=residual_df_line]'); if(!e) return 'absent'; var p=e, h=[]; while(p&&p!==document.body){ if(getComputedStyle(p).display==='none') h.push(p.id||p.className); p=p.parentElement;} return 'html '+e.innerHTML.length+' hidden by '+h.join(' > ');})()")); e2e_wait_for_step_status(a$d, omic, "design_matrix", "complete", timeout = 180000L)
    audAppNorm(a, export = FALSE); audGo(a, "da"); audLines(a, "R3 analysis page before the run"); audAppRun(a, "R3 donor"); audLines(a, "R3 analysis page after the run") }))
  testthat::succeed()
}

# Too many unwanted-variation factors for the samples, in the running app (lipidomics, metabolomics).
audManyFactors <- function(lane_id, ks = c(3L, 2L)) {
  skip_if_no_e2e_browser(); withr::local_envvar(AUD_RUV_PANEL = "1"); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; B <- audBatches(lane$sample_count / 2); F1 <- "~ 0 + group + batch"
  for (k in ks) tryCatch(local({ root <- file.path(tempdir(), paste0("audk-", lane_id, k)); a <- c(audAppStart(paste0("AUDK", k, "-", lane_id), omic, root), lane = lane_id); d <- a$d; label <- paste("k", k); t <- 180000L; nm <- function(x) e2e_input_id(omic, "norm", x)
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = t); audAppDesign(a, lane, B, F1)
    if (omic == "lipidomics") e2e_run_lipid_qc_finalize(d, timeout = t) else e2e_run_metab_qc_finalize(d, timeout = t); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = t)
    e2e_switch_workflow_tab(d, omic, "norm", timeout = t); e2e_set_input_and_idle(d, nm("apply_itsd"), FALSE, timeout = t); e2e_set_input_and_idle(d, nm("norm_method"), "none", timeout = t)
    e2e_set_input_and_idle(d, nm("ruv_design"), "groups_all_features", timeout = t); e2e_set_input_and_idle(d, nm("ruv_k_rule"), "user", timeout = t); e2e_set_input_and_idle(d, nm("ruv_k_user"), k, timeout = t)
    e2e_click_testid(d, if (omic == "lipidomics") "lipid-norm-run" else "metab-norm-run", timeout = t); Sys.sleep(20); e2e_wait_for_idle(d, timeout = t); audSaid(a, paste(label, "normalisation"))
    e2e_set_input_and_idle(d, nm("norm_qc_tabs"), "Correlation Filtering", timeout = t); e2e_click_input_id(d, nm("skip_correlation_filter"), timeout = t); Sys.sleep(8); audSaid(a, paste(label, "filter skipped"))
    audGo(a, "da"); audLines(a, paste(label, "before the run")); e2e_click_da_run(d, omic, timeout = 60000L); Sys.sleep(5); for (i in 1:12) { audSaid(a, paste(label, "during", i)); if (length(audTablesOf(a))) break; Sys.sleep(5) }; Sys.sleep(6); audSaid(a, paste(label, "DA")); audLines(a, paste(label, "after the run"))
    t2 <- audTablesOf(a); for (f in utils::head(names(t2), 4)) aud(lane_id, "|", label, "| table", f, nrow(t2[[f]]), "NA p", sum(is.na(t2[[f]]$raw_pvalue)), "NA fc", sum(is.na(t2[[f]][[intersect(c("logFC", "log2FC"), names(t2[[f]]))[1]]])))
    Sys.sleep(30); audLines(a, paste(label, "30 s later")); audAppRecords(a, label) }), error = function(e) aud(lane_id, "| APP ERROR k", k, gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  testthat::succeed()
}
# A formula typed on the analysis page and not run, then the normalisation run again; a reopened session's lines before Run.
audExtra <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; B <- audBatches(lane$sample_count / 2); F1 <- "~ 0 + group + batch"; F2 <- "~ 0 + group + replicates"; root <- file.path(tempdir(), paste0("audx-", lane_id)); object <- NULL
  step <- function(name, expr) tryCatch(expr, error = function(e) aud(lane_id, "| APP ERROR in", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  type <- function(a, f) { audGo(a, "da"); e2e_set_input_and_idle(a$d, e2e_input_id(omic, "da", "formula_string"), f, timeout = 60000L); Sys.sleep(3) }
  step("typed", local({ a <- c(audAppStart(paste0("AUDE-", lane_id), omic, root), lane = lane_id); d <- a$d
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L); audAppDesign(a, lane, B, F1); audAppNorm(a); object <<- audTry(audArchive(a)); audAppRun(a, "X1"); audAppState(a, "X1 fitted")
    type(a, F2); audLines(a, "X2 replicates typed, not run"); type(a, "~ 0 + group + log2(replicates)"); audLines(a, "X2b log2(replicates) typed"); type(a, F2)
    if (omic == "proteomics") { e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_click_testid(d, "prot-norm-run", timeout = 240000L); Sys.sleep(20); e2e_wait_for_idle(d, timeout = 240000L)
      e2e_set_input_and_idle(d, e2e_input_id("proteomics", "norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L); e2e_click_input_id(d, e2e_input_id("proteomics", "norm", "skip_correlation_filter"), timeout = 240000L); e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = 240000L); Sys.sleep(5)
      e2e_click_testid(d, "prot-norm-export-session", timeout = 60000L) } else audAppNorm(a)
    audAppState(a, "X3 normalisation run again after typing group + replicates (last fitted: group + batch)"); audLines(a, "X3"); audAppRun(a, "X3"); audAppState(a, "X3 after DA"); audAppFit(a, "X3 against replicates", F2, object); audAppFit(a, "X3 against batch", F1, object) }))
  step("reopened", local({ a <- c(audAppStart(paste0("AUDER-", lane_id), omic, root, reuse = TRUE), lane = lane_id); audGo(a, "da"); audAppState(a, "X4 project reopened, nothing loaded"); audLines(a, "X4 nothing loaded"); e2e_click_da_load_session(a$d, omic, timeout = 60000L); e2e_wait_for_idle(a$d, timeout = 180000L); Sys.sleep(8); audSaid(a, "X4 load"); audAppState(a, "X4 session loaded"); audLines(a, "X4 session loaded, before Run")
    type(a, F1); audLines(a, "X5 batch typed, before Run"); audAppRun(a, "X5"); audLines(a, "X5 after Run"); audAppFit(a, "X5", F1, object); audAppState(a, "X5") }))
  testthat::succeed()
}
# Proteomics: a session exported and tested once, then opened again: the lines before Run.
audReopenLines <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; B <- audBatches(lane$sample_count / 2); F1 <- "~ 0 + group + batch"; root <- file.path(tempdir(), paste0("audl-", lane_id))
  step <- function(name, expr) tryCatch(expr, error = function(e) aud(lane_id, "| APP ERROR in", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  step("typed", local({ a <- c(audAppStart(paste0("AUDL-", lane_id), omic, root), lane = lane_id); d <- a$d; e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
    audAppDesign(a, lane, B, F1); audAppNorm(a); audAppRun(a, "L1"); if (nzchar(Sys.getenv("AUD_SAVE")) || TRUE) audAppRecords(a, "L1") }))
  step("reopened", local({ a <- c(audAppStart(paste0("AUDLR-", lane_id), omic, root, reuse = TRUE), lane = lane_id); audGo(a, "da"); e2e_click_da_load_session(a$d, omic, timeout = 60000L); e2e_wait_for_idle(a$d, timeout = 180000L); Sys.sleep(8); audSaid(a, "L2 load"); audAppState(a, "L2 session loaded"); audLines(a, "L2 session loaded, before Run")
    e2e_set_input_and_idle(a$d, e2e_input_id(omic, "da", "formula_string"), "~ 0 + group + replicates", timeout = 60000L); Sys.sleep(4); audLines(a, "L3 replicates typed, before Run"); audAppRun(a, "L3"); audLines(a, "L3 after Run") }))
  testthat::succeed()
}
# A folder with number columns: one inside a function, one read as labels; the page, the fit, the report, a reopened session.
audNumbersApp <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type; root <- file.path(tempdir(), paste0("audn-", lane_id)); saved <- NULL; object <- NULL; F2 <- "~ 0 + group + log2(age) + Batch"
  step <- function(name, expr) tryCatch(expr, error = function(e) aud(lane_id, "| APP ERROR in", name, ":", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))))
  step("seed", local({ a <- c(audAppStart(paste0("AUDS-", lane_id), omic, paste0(root, "-seed")), lane = lane_id); e2e_upload_lane_inputs(a$d, lane); if (lane_id == "prot_dia_limpa") e2e_set_input_and_idle(a$d, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(a$d, omic); e2e_wait_for_step_status(a$d, omic, "setup_import", "complete", timeout = 180000L); audAppDesign(a, lane, rep("1", lane$sample_count), "~ 0 + group"); saved <<- audFolder(list(paths = a$paths)) }))
  folder <- audFolder(list(paths = list(source_dir = saved)), function(d) { k <- seq_len(nrow(d)); d$age <- c(31, 45, 52, 38, 60, 41, 33, 47, 55, 36)[k]; d$Batch <- ifelse(k %% 2 == 0, 2, 1); d[["Patient age"]] <- d$age; d }, F2, "num")
  step("folder", local({ a <- c(audAppStart(paste0("AUDN-", lane_id), omic, root), lane = lane_id); audGo(a, "design")
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L); Sys.sleep(3); e2e_set_input_and_idle(a$d, e2e_input_id(omic, "design", if (omic == "proteomics") "import_dir_text" else "import_dir"), folder, timeout = 60000L)
    e2e_click_input_id(a$d, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L); e2e_wait_for_idle(a$d, timeout = 180000L); audSaid(a, "N1 import"); e2e_wait_for_step_status(a$d, omic, "design_matrix", "complete", timeout = 180000L)
    audAppNorm(a); object <<- audTry(audArchive(a)); audAppState(a, "N1 before DA"); audLines(a, "N1 before DA"); audAppRun(a, "N1"); audLines(a, "N1 after DA"); audAppFit(a, "N1", F2, object); audAppRecords(a, "N1")
    audAppRun(a, "N2", "~ 0 + group + cut(age, 2)"); audLines(a, "N2 after DA"); audAppFit(a, "N2", "~ 0 + group + cut(age, 2)", object); audAppRecords(a, "N2")
    F4 <- "~ 0 + group + `Patient age`"; audAppRun(a, "N4", F4); audLines(a, "N4 after DA"); audAppFit(a, "N4", F4, object); audAppRecords(a, "N4") }))
  step("reopened", local({ a <- c(audAppStart(paste0("AUDNR-", lane_id), omic, root, reuse = TRUE), lane = lane_id); audGo(a, "da"); e2e_click_da_load_session(a$d, omic, timeout = 60000L); e2e_wait_for_idle(a$d, timeout = 180000L); Sys.sleep(8); audSaid(a, "N3 load"); audAppState(a, "N3 loaded"); audLines(a, "N3 loaded, before Run")
    audAppRun(a, "N3", F2); audLines(a, "N3 after Run"); audAppFit(a, "N3", F2, object) }))
  testthat::succeed()
}

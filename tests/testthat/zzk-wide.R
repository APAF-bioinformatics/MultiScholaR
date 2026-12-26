# Audit probe (not for merge): a lipid or metabolite session without comparisons, loaded into a window that holds some.
# Only helpers that both the audited version and staging have.
options(chromote.timeout = 90)
zkWide <- function(omic, rds = NULL) {
  skip_if_no_e2e_browser()
  T <- 300000L; lipid <- omic == "lipidomics"; lane <- read_e2e_manifest()[[if (lipid) "lipid_canonical" else "metab_gc"]]
  id <- function(tab, x) e2e_input_id(omic, tab, x)
  root <- file.path(tempdir(), paste0("ZK", omic)); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  paths <- (if (lipid) e2e_lipidomics_project_paths else e2e_metabolomics_project_paths)(root, "ZK")
  live <- NULL; stop_app <- function() { if (!is.null(live)) try(e2e_stop_driver(live), silent = TRUE); live <<- NULL }
  on.exit(stop_app(), add = TRUE)
  js <- function(d, x) paste(as.character(unlist(d$get_js(x))), collapse = " ")
  squash <- function(x) gsub("\\s+", " ", x)
  txt <- function(d, i) squash(js(d, sprintf("var e=document.getElementById('%s'); e ? e.textContent : '<absent>'", i)))
  modal <- function(d) trimws(squash(js(d, "Array.from(document.querySelectorAll('.modal-dialog')).map(function(e){return e.innerText;}).join(' ')")))
  seen <- function(d) { x <- squash(js(d, "(window.__seen||[]).join(' ~ ')")); d$get_js("window.__seen=[]; true"); x }
  part <- function(tag, x) tryCatch(x, error = function(e) cat("!! ", tag, ": ", conditionMessage(e), "\n", sep = ""))
  start <- function(reopen = FALSE) { stop_app(); d <- e2e_new_app_driver(case_id = paste0("ZK", omic, if (reopen) "-again"), launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); live <<- d
    e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, "ZK", root, timeout = 60000L)
    if (reopen) e2e_click_testid(d, "btn-reuse-project", timeout = 60000L); Sys.sleep(6); e2e_wait_for_idle(d, timeout = T)
    d$get_js("window.__seen=[]; new MutationObserver(function(){document.querySelectorAll('.shiny-notification-content-text,.shiny-notification-message').forEach(function(e){var t=e.innerText.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,{childList:true,subtree:true,characterData:true}); true"); d }
  go <- function(d, tab) { e2e_switch_workflow_tab(d, omic, tab, timeout = T); Sys.sleep(3); e2e_wait_for_idle(d, timeout = T) }
  answer <- function(d, tag, ids) { for (k in 1:3) { Sys.sleep(3); q <- modal(d); if (!nzchar(q)) return(invisible()); cat("   ", tag, " asks: ", q, "\n", sep = ""); for (b in ids) d$get_js(sprintf("var b=document.getElementById('%s'); if (b) b.click(); true", b)) } }
  steps <- function(d) { g <- tryCatch(e2e_state_digest(d), error = function(e) NULL); s <- g$step_status_per_omic[[omic]]; cat("   steps:", paste(names(s), unlist(s), sep = "=", collapse = " "), "\n   states:", paste(tryCatch(e2e_digest_r6_state_history(g, omic), error = function(e) "?"), collapse = " > "), "\n") }
  state <- function(d, tag) { cat("\n== ", omic, " ", tag, "\n", sep = ""); go(d, "design"); cat("   design page lists: ", txt(d, id("design", "builder-defined_contrasts_display")), "\n", sep = ""); go(d, "de"); cat("   DA page, comparisons: ", txt(d, id("da", "contrasts_display")), "\n   DA page, status: ", txt(d, id("da", "da_status")), "\n", sep = "")
    f <- file.path(paths$source_dir, "contrast_strings.tab"); cat("   contrast_strings.tab: ", if (file.exists(f)) paste(readLines(f, warn = FALSE), collapse = " / ") else "<no file>", "\n   project folder: ", paste(list.files(paths$source_dir), collapse = " | "), "\n", sep = ""); m <- list.files(paths$source_dir, "^replaced_by|^earlier_design", full.names = TRUE); for (x in m) cat("   ", basename(x), ": ", paste(list.files(x, recursive = TRUE), collapse = " | "), "\n", sep = ""); steps(d) }
  tables <- function() { f <- sort(list.files(paths$da_output_dir, "[.](tsv|csv)$", recursive = TRUE)); stats::setNames(unname(tools::md5sum(file.path(paths$da_output_dir, f))), f) }
  da <- function(d, tag) { go(d, "de"); seen(d); t0 <- Sys.time(); e2e_click_da_run(d, omic, timeout = T); until <- Sys.time() + 120; said <- ""
    while (Sys.time() < until && !grepl("complete|No contrasts|not ready|Not ready|rror|cannot|could not", said, ignore.case = FALSE)) { Sys.sleep(2); said <- squash(js(d, "(window.__seen||[]).join(' ~ ')")) }
    Sys.sleep(8); e2e_wait_for_idle(d, timeout = T); x <- tables(); new <- x[file.mtime(file.path(paths$da_output_dir, names(x))) >= t0 - 1]; cat("\n-- ", tag, ": Run said: ", seen(d), "\n   status now: ", txt(d, id("da", "da_status")), "\n   new tables: ", if (length(new)) paste(names(new), substr(new, 1, 10), collapse = " | ") else "none", "\n", sep = "")
    if (length(new)) { n <- file.path(paths$da_output_dir, names(new)); l <- n[grepl("long", n)]; for (z in utils::head(l, 2)) { y <- utils::read.delim(z, check.names = FALSE); k <- intersect(c("comparison", "friendly_name", "contrast"), names(y)); cat("   ", basename(z), " rows ", nrow(y), "; ", paste(k, vapply(k, function(i) paste(unique(y[[i]]), collapse = ","), ""), sep = "=", collapse = "; "), "\n", sep = "") } }
    new }
  design <- function(d, none) { go(d, "design"); l <- lane; if (none) l$expected_contrasts <- character(0); f <- if (lipid) e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest
    if (none) { tryCatch(f(d, l, timeout = T), error = function(e) cat("   (no comparison entered:", conditionMessage(e), ")\n")); seen(d); e2e_click_input_id(d, id("design", "builder-save_results"), timeout = T) } else f(d, l, timeout = T)
    answer(d, "design save", id("design", "confirm_design_resave")); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = T); Sys.sleep(3); cat("   design save said: ", seen(d), "\n", sep = "") }
  add <- function(d) { go(d, "design"); b <- function(x) id("design", paste0("builder-", x)); p <- strsplit(lane$expected_contrasts[[1]], "_vs_", fixed = TRUE)[[1]]; e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = T); o <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = T)
    for (i in 1:2) e2e_set_selectize_values(d, b(paste0("contrast_group", i)), e2e_match_available_values(p[[i]], o), timeout = T, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = T); Sys.sleep(2); seen(d); e2e_click_input_id(d, b("save_results"), timeout = T); answer(d, "design save with a comparison", id("design", "confirm_design_resave")); Sys.sleep(8); e2e_wait_for_idle(d, timeout = T); cat("   design save said: ", seen(d), "\n", sep = "") }
  sessions <- function() list.files(paths$source_dir, "session.*[.](rds|msdia[.]tar)$", full.names = TRUE)
  norm <- function(d) { n <- length(sessions()); (if (lipid) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(d, timeout = T); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = T); (if (lipid) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(d, timeout = 600000L); u <- Sys.time() + 300; while (length(sessions()) <= n && Sys.time() < u) Sys.sleep(2); Sys.sleep(8); e2e_wait_for_idle(d, timeout = T); cat("   session files: ", paste(basename(sessions()), collapse = " | "), "\n", sep = "") }
  load <- function(d, path = NULL, tag) { go(d, "de"); if (!is.null(path)) { e2e_set_input_and_idle(d, id("da", "session_archive_typed"), path, timeout = T); Sys.sleep(2) }; seen(d); e2e_click_da_load_session(d, omic, timeout = T); answer(d, "load", c(id("da", "confirm_load_session"), id("da", "confirm_replace_session"))); Sys.sleep(12); e2e_wait_for_idle(d, timeout = T); cat("\n== load, ", tag, ", said: ", seen(d), "\n", sep = "") }
  prepare <- function(d) { go(d, "import"); e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = T) }
  report <- function(d) part("report", { go(d, "summary"); seen(d); for (k in c("copy_publication", "generate_report")) { e2e_click_summary_action(d, omic, k); Sys.sleep(15); e2e_wait_for_idle(d, timeout = 600000L) }; Sys.sleep(10); base <- dirname(dirname(paths$source_dir)); x <- list.files(file.path(base, "results_summary"), "[.]docx$", recursive = TRUE, full.names = TRUE); cat("   summary said: ", substr(seen(d), 1, 900), "\n   report files: ", paste(basename(x), collapse = " | "), "\n", sep = "")
    for (z in x[grepl("report", basename(x))]) { y <- officer::docx_summary(officer::read_docx(z))$text; y <- unique(trimws(y[!is.na(y)])); cat(paste0("   R> ", substr(y[grepl("omparison|_vs_|KO|WT", y)], 1, 300)), sep = "\n"); cat("\n") }; k <- list.files(file.path(base, "results_summary"), "contrast", recursive = TRUE, full.names = TRUE); for (z in k) cat("   copied ", basename(z), ": ", paste(readLines(z, warn = FALSE), collapse = " / "), "\n", sep = "") })
  if (is.null(rds)) {
    d <- start(); prepare(d); design(d, TRUE); norm(d); state(d, "1. saved, normalised and exported without comparisons"); da(d, "1. DA without comparisons")
    for (f in sessions()[grepl("[.]rds$", sessions())][1]) if (!is.na(f)) { x <- jsonlite::base64_enc(memCompress(readBin(f, "raw", 5e7), "xz")); cat("\nZKRDS ", basename(f), " ", file.size(f), "\n", sep = ""); x <- gsub("\n", "", x); cat(paste0("ZKB64 ", substring(x, seq(1, nchar(x), 4000), pmin(seq(4000, nchar(x) + 3999, 4000), nchar(x)))), sep = "\n"); cat("\n") }
    part("2", { add(d); state(d, "2. a comparison added on the Design page and saved") })
    part("3", { load(d, tag = "3. the session without comparisons, same window"); state(d, "3. after the load"); y <- da(d, "3. DA after the load"); if (length(y)) report(d) })
    part("4", { d <- start(TRUE); state(d, "4. the project reopened"); load(d, tag = "4. the session, project reopened"); state(d, "4. after the load, project reopened"); da(d, "4. DA, project reopened") })
    part("5", { cat("\n== 5. reference: the design with the comparison, everything run again\n"); add(d); norm(d); state(d, "5. reference"); da(d, "5. reference DA") })
  } else {
    d <- start(); prepare(d); design(d, FALSE); norm(d); state(d, "A. the project with a comparison"); y <- da(d, "A. reference DA"); file.copy(rds, paths$source_dir); own <- file.path(paths$source_dir, basename(rds)); Sys.setFileTime(own, Sys.time() - 86400)
    part("B", { load(d, own, "B. an earlier version's file without comparisons, same window"); state(d, "B. after the load"); z <- da(d, "B. DA after the load"); if (length(z)) { k <- intersect(names(y), names(z)); cat("   same as the reference: ", sum(y[k] == z[k]), " of ", length(k), "\n", sep = ""); report(d) } })
    part("C", { d <- start(TRUE); state(d, "C. the project reopened"); load(d, own, "C. the same file, project reopened"); state(d, "C. after the load"); da(d, "C. DA") })
    part("D", { cat("\n== D. another file box choice, the design folder afterwards\n"); go(d, "design"); cat("   design page text: ", substr(squash(js(d, "document.querySelector('.tab-pane.active .tab-pane.active') ? document.querySelector('.tab-pane.active .tab-pane.active').innerText : ''")), 1, 1500), "\n", sep = "") })
  }
  expect_true(TRUE)
}

# Audit journeys in the real app: the correlation filter's question and list, RUV design section on.
.aud_noisy <- function(path, columns, id = NULL) {
  t <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE); n <- nrow(t)
  for (i in seq_along(columns)) t[[columns[[i]]]] <- round(2^(16 + 3 * cos(2 * pi * (seq_len(n) / n + i / length(columns)))), 1)
  if (length(columns) == 3L) for (i in 1:3) t[[columns[[i]]]] <- round(2^(16 + 3 * cos(2 * pi * seq_len(n) / n + (i - 1) * 70 * pi / 180)), 1)
  out <- file.path(tempfile("noisy"), basename(path)); dir.create(dirname(out)); utils::write.table(t, out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  out
}
.aud_journey <- function(omic, ruv, noisy2 = FALSE) {
  skip_if_no_e2e_browser(); withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  prot <- omic == "proteomics"
  lane <- read_e2e_manifest()[[c(proteomics = "prot_lfq", lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]]]
  tag <- paste("AUDJ", omic, ruv); say <- function(...) cat(tag, "|", paste(..., sep = " | "), "\n")
  seed <- e2e_lane_seed_path(lane); head <- names(utils::read.delim(seed, check.names = FALSE, nrows = 2))
  ko <- if (prot) grep("intensity.*KO_", head, value = TRUE) else grep("^KO_", head, value = TRUE); say("noisy columns", paste(ko, collapse = ","))
  file <- .aud_noisy(seed, ko)
  if (noisy2) { second <- .aud_noisy(file.path(.e2e_fixture_root(), lane$fixture_dir, lane$assay2_file), ko); }
  family <- .uxe_family(omic); label <- paste0("AUDR-", substr(omic, 1, 5), "-", gsub("[^a-z]", "", ruv)); app <- .uxe_window(omic, label); d <- app$driver
  e2e_with_failure_artifacts(d, label, {
    if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root, basename(dirname(dirname(app$source_dir)))))
    if (noisy2) {
      app$tab("import"); up <- e2e_upload_lane_inputs; up_lane <- lane; up_lane$assay2_file <- basename(second); up_lane$fixture_dir <- "."
      environment(up) <- list2env(list(e2e_lane_seed_path = function(lane) file, .e2e_fixture_root = function() dirname(second)), parent = environment(up))
      up(d, up_lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
    } else family$import(app, file)
    switch(omic, proteomics = e2e_complete_prot_design_from_manifest(d, lane, timeout = 180000L), lipidomics = e2e_complete_lipid_design_from_manifest(d, lane, timeout = 180000L),
      metabolomics = e2e_complete_metab_design_from_manifest(d, lane, timeout = 180000L))
    e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
    switch(omic, proteomics = e2e_run_prot_protein_qc(d, timeout = 180000L), lipidomics = e2e_run_lipid_qc_finalize(d, timeout = 180000L), metabolomics = e2e_run_metab_qc_finalize(d, timeout = 180000L))
    e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 180000L)
    n <- function(id) app$input("norm", id); flat <- function(x) gsub("\\s+", " ", x)
    settle <- function(s = 6) { Sys.sleep(s); e2e_wait_for_idle(d, timeout = 600000L) }
    status <- function() { g <- e2e_state_digest(d); jsonlite::toJSON(list(state = e2e_digest_r6_current_state(g, omic), history = e2e_digest_r6_state_history(g, omic),
      steps = sapply(c("quality_control", "normalization", "differential_expression", "differential_analysis", "enrichment_analysis", "session_summary"), function(s) as.character(e2e_digest_step_status(g, omic, s) %||% ""))), auto_unbox = TRUE) }
    list_text <- function() flat(app$text(n("correlation_removed_samples"))); sum_text <- function() flat(app$text(n("correlation_filter_summary")))
    modal <- function() flat(as.character(d$get_js("Array.from(document.querySelectorAll('.modal.show, .modal.in, .modal-content')).map(function(e){return e.innerText;}).join(' ## ')")))
    page <- function(what) say(what, "MODAL", modal(), "LIST", list_text(), "SUMMARY", sum_text(), "STATUS", status(), "SAID", flat(app$said()))
    shot <- function(name) try(d$get_screenshot(file.path(e2e_case_artifact_dir(label), paste0(name, ".png"))), silent = TRUE)
    files <- function() { f <- list.files(app$root, recursive = TRUE, full.names = TRUE, pattern = "[.](tsv|tab|xlsx|png|pdf|RDS|txt)$"); f <- f[!grepl("[.]multischolar|workflow_store", f)]; stats::setNames(unname(tools::md5sum(f)), sub(app$root, "", f, fixed = TRUE)) }
    diffs <- function(a, b) paste(union(setdiff(names(a), names(b)), names(b)[is.na(a[names(b)]) | a[names(b)] != b]), collapse = ",")
    filter_tab <- function() { app$tab("norm"); e2e_set_input_and_idle(d, n("norm_qc_tabs"), "Correlation Filtering", timeout = 240000L) }
    threshold <- function(x) e2e_set_input_and_idle(d, n("min_pearson_correlation_threshold"), x, timeout = 120000L)
    normalise <- function() { app$clear(); e2e_click_testid(d, paste0(.uxe_prefix[[omic]], "-norm-run"), timeout = 240000L); settle(20); filter_tab() }
    app$tab("norm")
    if (!prot) e2e_set_input_and_idle(d, n("apply_itsd"), FALSE, timeout = 120000L)
    e2e_set_input_and_idle(d, n("norm_method"), "none", timeout = 120000L)
    say("RUV designs offered", flat(as.character(d$get_js(sprintf("Array.from(document.querySelectorAll('input[name=\"%s\"]')).map(function(e){return e.value+(e.disabled?'(off)':'')+(e.checked?'*':'');}).join(' ')", n("ruv_design"))))))
    e2e_set_input_and_idle(d, n("ruv_design"), ruv, timeout = 120000L)
    if (ruv != "none") { e2e_set_input_and_idle(d, n("ruv_k_rule"), "user", timeout = 120000L); e2e_set_input_and_idle(d, n("ruv_k_user"), 1, timeout = 120000L) }
    normalise(); page("normalised")
    # an earlier filter that keeps everything, then the differential analysis
    threshold(0); app$clear(); e2e_click_input_id(d, n("apply_correlation_filter"), timeout = 240000L); settle(15); page("applied at 0"); shot("at0")
    e2e_click_norm_export(d, omic); settle(12)
    app$tab("de"); e2e_click_da_run(d, omic, timeout = 240000L); settle(25)
    if (prot) { app$press(app$input("da", "acknowledge_qvalue_warning")); settle(5) }
    say("DA done", status(), flat(app$said())); da_text <- function() { app$tab("de"); flat(app$text(app$input("da", "da_status"))) }; da0 <- da_text(); say("DA page", da0)
    f0 <- files()
    filter_tab(); s0 <- status(); l0 <- list_text(); t0 <- sum_text(); threshold(0.5); app$clear()
    e2e_click_input_id(d, n("apply_correlation_filter"), timeout = 240000L); settle(12); page("asked"); shot("asked")
    asked <- modal()
    if (nzchar(asked)) {
      d$get_js(sprintf("document.getElementById('%s').click(); true", n("cancel_correlation_loss"))); settle(8); page("cancelled")
      expect_identical(status(), s0); expect_identical(list_text(), l0); expect_identical(sum_text(), t0)
      say("files changed by Cancel:", diffs(f0, files())); expect_identical(da_text(), da0); say("DA page after Cancel", da_text())
      e2e_switch_workflow_tab(d, omic, if (prot) "normalization" else "norm"); e2e_click_norm_export(d, omic); settle(10)
      for (f in list.files(app$source_dir, "summary.*txt$", full.names = TRUE)) testthat::expect(!any(grepl("hreshold: 0.5", readLines(f, warn = FALSE))), "the exported summary names the cancelled threshold")
      for (f in list.files(app$source_dir, "summary.*txt$", full.names = TRUE)) say("SUMMARY FILE after Cancel", basename(f), paste(grep("orrelation", readLines(f, warn = FALSE), value = TRUE), collapse = " // "))
      filter_tab(); say("button after cancel", d$get_js(sprintf("var b=document.getElementById('%s'); b.className+' disabled='+b.disabled", n("apply_correlation_filter"))))
      # twice in one go, then "Apply anyway" twice
      d$get_js(sprintf("var b=document.getElementById('%s'); b.click(); b.click(); true", n("apply_correlation_filter"))); settle(12); page("asked, two presses")
      say("modals open", d$get_js("document.querySelectorAll('.modal-content').length"))
      d$get_js(sprintf("var b=document.getElementById('%s'); b.click(); b.click(); true", n("confirm_correlation_loss"))); settle(20)
    }
    page("applied at 0.5"); shot("applied"); say("list overflow (scroll,client width)", d$get_js(sprintf("var e=document.getElementById('%s'); e ? e.scrollWidth+','+e.clientWidth : ''", n("correlation_removed_samples")))); say("modal left open", nzchar(modal()))
    e2e_click_norm_export(d, omic); settle(12); say("after export", flat(app$said()))
    for (f in list.files(app$root, recursive = TRUE, full.names = TRUE, pattern = "normali[sz]ed.*[.]tsv$|RUV_normali[sz]ed.*tsv$|corr.*tsv$")) say("TABLE", basename(f), ncol(utils::read.delim(f, check.names = FALSE)), unname(tools::md5sum(f)))
    own <- list.files(app$source_dir, "session_data_latest[.]rds$", full.names = TRUE)
    if (length(own)) { s <- readRDS(own[[1]]); say("SESSION", digest::digest(s$r6_complete_states %||% s$current_s4_object %||% s[order(names(s))][!grepl("time|dir|path", names(s))])) }
    app$tab("de"); app$clear(); e2e_click_da_run(d, omic, timeout = 240000L); settle(20); say("DA without the group", da_text(), flat(app$said()), status())
    # Skip, then Apply, then a second normalisation, then Reset
    filter_tab(); app$clear(); e2e_click_input_id(d, n("skip_correlation_filter"), timeout = 240000L); settle(12); page("skipped"); testthat::expect(!grepl("Removed [0-9]", list_text()), paste("the list stays:", list_text()))
    again <- function() { app$clear(); e2e_click_input_id(d, n("apply_correlation_filter"), timeout = 240000L); settle(12); if (nzchar(modal())) { e2e_click_input_id(d, n("confirm_correlation_loss"), timeout = 60000L); settle(15) } }
    again(); page("applied again"); normalise(); page("second normalisation"); testthat::expect(!grepl("Removed [0-9]", list_text()), paste("the list stays:", list_text())); shot("second")
    again(); page("applied a third time"); archive <- list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE); say("archives", paste(basename(archive), collapse = ","))
    if (length(archive)) { other <- file.path(app$root, "elsewhere.msdia.tar"); file.copy(archive[[1]], other); say("load", flat(app$load(other)))
      settle(3); say("load buttons", d$get_js("Array.from(document.querySelectorAll('.modal-footer button')).map(function(e){return e.id+'='+e.innerText;}).join(' ')"))
      app$press(app$input("da", "confirm_load_session")); for (i in 1:30) { Sys.sleep(4); if (!nzchar(modal())) break }; settle(40); say("after load", flat(app$said()), status()); filter_tab(); page("session loaded"); shot("loaded") }
    app$press(n("reset_normalization")); settle(10); page("reset"); testthat::expect(!grepl("Removed [0-9]", list_text()), paste("the list stays:", list_text()))
  })
}

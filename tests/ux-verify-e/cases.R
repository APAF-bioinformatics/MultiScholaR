# ---- shared moves ---------------------------------------------------------------------------------------------------
prepare <- function(x) {
  start(x)
  for (name in c("setup", "import", "design")) { uxProgress("stage %s", name); stages[[name]](x) }
}
qc_tab <- function(x, group, name) {
  go(x, tabs$qc)
  if (omic == "proteomics") {
    tab(x, id("qc", if (lane$workflow_type == "DIA") "qc_tabs_lfq" else "qc_tabs_tmt"), if (group == "peptide") "Peptide QC" else "Protein QC")
    tab(x, id("qc", sprintf("%s_qc-%s_filter_tabs", group, group)), name)
  } else tab(x, id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs")), name)
}
history <- function(value) as.character(unlist(value$history))
# one Undo (Revert): the button, the question when there is one, its answer
undo <- function(x, button, label) {
  first <- press(x, button, paste0(label, " (button)"), 60)
  confirm <- paste0(button, "_confirm")
  if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(confirm))))) press(x, confirm, paste0(label, " (confirm)"), 120)
  else if (length(first$seen$modals)) note(paste0(label, " MODAL WITHOUT KNOWN CONFIRM"), js(x, "Array.from(document.querySelectorAll('.modal button')).map(function(b){return b.id+':'+b.innerText;}).join(' | ')"))
}
# presses the step's Undo until `gone_state` has left the history (or nothing changes any more)
undo_until <- function(x, button, gone_state = NULL, label = "undo", most = 16L) {
  before <- NULL
  for (i in seq_len(most)) {
    undo(x, button, sprintf("%s %d", label, i))
    now <- probe(x, sprintf("%s-%d", label, i))
    if (!is.null(gone_state) && !gone_state %in% history(now)) break
    if (identical(history(now), before)) break
    before <- history(now)
  }
  invisible(now)
}
normalise <- function(x, how = "apply", label = "normalise") {
  go(x, tabs$norm)
  if (omic == "proteomics" && !limpa && !panel) set(x, id("norm", "ruv_mode"), "skip")
  if (omic %in% c("lipidomics", "metabolomics") && !panel) {
    set(x, id("norm", "apply_itsd"), FALSE); set(x, id("norm", "norm_method"), "none"); set(x, id("norm", "ruv_mode"), "skip")
  }
  if (limpa && grepl("skip", argument)) set(x, id("norm", "ruv_mode"), "skip")
  note(paste0(label, " ruv_mode"), js(x, sprintf("(function(){var e=document.querySelector('input[name=%s]:checked')||document.getElementById(%s);return e?e.value:null;})()", q(id("norm", "ruv_mode")), q(id("norm", "ruv_mode")))))
  press(x, id("norm", "run_normalization"), paste(label, "run"), 600)
  shot(x, paste0(label, "-run"), "pressed Run Normalization")
  probe(x, paste0(label, "-run"))
  if (omic != "transcriptomics") correlation(x, how, label)
}
correlation <- function(x, how, label) {
  go(x, tabs$norm)
  tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering")
  if (how == "apply") {
    set(x, id("norm", "min_pearson_correlation_threshold"), 0.5)
    press(x, id("norm", "apply_correlation_filter"), paste(label, "correlation apply"), 600)
  } else press(x, id("norm", "skip_correlation_filter"), paste(label, "correlation skip"), 600)
  shot(x, paste0(label, "-correlation"), paste("correlation filter:", how))
  probe(x, paste0(label, "-correlation"))
}
covariates <- function(x, label) {
  go(x, tabs$norm)
  tab(x, id("norm", "norm_qc_tabs"), "Correlation Filtering")
  press(x, id("norm", "apply_ruv_covariates"), paste(label, "covariates"), 900)
  shot(x, paste0(label, "-covariates"), "pressed Compute RUV-III Covariates")
  probe(x, paste0(label, "-covariates"))
}
export <- function(x, label) {
  go(x, tabs$norm)
  press(x, id("norm", "export_filtered_session"), paste(label, "export"), 600)
}
analyse <- function(x, label) {
  go(x, tabs$da)
  note(paste(label, "DA page alerts"), visible_alerts(x))
  press(x, id("da", "run_da_analysis"), paste(label, "DA run"), 900)
  js(x, sprintf("(function(){var e=document.getElementById(%s);if(e){e.click();}return !!e;})()", q(id("da", "acknowledge_qvalue_warning"))))
  settle(x, 60)
  shot(x, paste0(label, "-da"), "pressed Run differential analysis")
  probe(x, paste0(label, "-da"))
}
load_session <- function(x, label) {
  go(x, tabs$da)
  press(x, id("da", "load_filtered_session"), paste(label, "Load Filtered Session"), 600)
  shot(x, paste0(label, "-loaded"), "pressed Load Filtered Session")
  probe(x, paste0(label, "-loaded"))
}
enrich <- function(x, label) {
  if (omic != "proteomics") return(invisible())
  go(x, tabs$enrich)
  note(paste(label, "enrichment alerts"), visible_alerts(x))
  press(x, id("enrich", "run_enrichment_analysis"), paste(label, "enrichment"), 600)
}
summarise <- function(x, label, render = TRUE) {
  go(x, tabs$summary)
  note(paste(label, "summary alerts"), visible_alerts(x))
  set(x, id("summary", "experiment_label"), x$label)
  set(x, id("summary", "description"), "Verifier E")
  press(x, id("summary", "save_workflow_args"), paste(label, "save arguments"), 300)
  press(x, id("summary", "copy_to_publication"), paste(label, "copy"), 300)
  if (render) press(x, id("summary", "generate_report"), paste(label, "report"), 900)
  shot(x, paste0(label, "-summary"), "Summary buttons pressed")
  files(x, label)
}
# the step that is undone and done again with stricter settings, per route
stricter <- function(x, label) {
  if (limpa) {
    qc_tab(x, "protein", "Peptide Count Filter")
    undo_until(x, id("qc", "protein_qc-peptide_count-revert_peptide_count"), "peptide_count_filtered", paste0(label, "-undo"))
    set(x, id("qc", "protein_qc-peptide_count-num_peptides_per_protein_thresh"), 3)
    set(x, id("qc", "protein_qc-peptide_count-num_peptidoforms_per_protein_thresh"), 3)
    press(x, id("qc", "protein_qc-peptide_count-apply_peptide_count"), paste(label, "stricter Peptide Count Filter"), 600)
  } else if (omic == "proteomics") {
    qc_tab(x, "protein", "Protein Intensity Filter")
    undo_until(x, id("qc", "protein_qc-intensity_filter-revert_protein_intensity_filter"), "protein_intensity_filtered", paste0(label, "-undo"))
    set(x, id("qc", "protein_qc-intensity_filter-use_strict_mode"), FALSE)
    set(x, id("qc", "protein_qc-intensity_filter-min_reps_per_group"), 3)
    set(x, id("qc", "protein_qc-intensity_filter-min_groups"), 2)
    set(x, id("qc", "protein_qc-intensity_filter-proteins_intensity_cutoff_percentile"), 40)
    press(x, id("qc", "protein_qc-intensity_filter-apply_protein_intensity_filter"), paste(label, "stricter Protein Intensity Filter"), 600)
    qc_tab(x, "protein", "Duplicate Removal")
    press(x, id("qc", "protein_qc-duplicate_removal-apply_duplicate_removal"), paste(label, "Duplicate Removal"), 600)
    qc_tab(x, "protein", "Protein Replicate Filter")
    press(x, id("qc", "protein_qc-replicate_filter-apply_protein_replicate_filter"), paste(label, "Protein Replicate Filter"), 600)
  } else {
    note("QC tabs", js(x, sprintf("Array.from(document.getElementById(%s).querySelectorAll('a')).map(function(a){return a.getAttribute('data-value');}).join(' | ')", q(id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs"))))))
    if (omic == "transcriptomics") {
      qc_tab(x, "", "Expression Filter")
      undo_until(x, id("qc", "filter-revert_filter"), "trx_expression_filtered", paste0(label, "-undo"), 4L)
      press(x, id("qc", "filter-apply_filter"), paste(label, "Expression Filter again"), 600)
      probe(x, paste0(label, "-filter-again"))
      qc_tab(x, "", "Sample Quality")
      press(x, id("qc", "samples-check_samples"), paste(label, "Check Samples"), 600)
      samples <- js(x, sprintf("(function(){var e=document.getElementById(%s);return e&&e.selectize?Object.keys(e.selectize.options).join('|'):null;})()", q(id("qc", "samples-samples_to_remove"))))
      note("samples to choose", samples)
      if (is.character(samples) && nzchar(samples)) js(x, sprintf("(function(){document.getElementById(%s).selectize.setValue([%s]);return true;})()", q(id("qc", "samples-samples_to_remove")), q(strsplit(samples, "|", fixed = TRUE)[[1L]][[1L]])))
      settle(x)
      press(x, id("qc", "samples-remove_samples"), paste(label, "one sample removed (the stricter setting)"), 600)
      if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("qc", "samples-remove_samples_confirm")))))) press(x, id("qc", "samples-remove_samples_confirm"), "confirm", 300)
    } else {
      value <- js(x, sprintf("(function(){var a=Array.from(document.getElementById(%s).querySelectorAll('a')).filter(function(a){return /Intensity/.test(a.innerText);})[0];return a?a.getAttribute('data-value'):null;})()", q(id("qc", if (omic == "lipidomics") "lipid_qc_tabs" else "metab_qc_tabs"))))
      qc_tab(x, "", value)
      prefix <- js(x, "(function(){var b=Array.from(document.querySelectorAll('[id$=\"-apply_filter\"]')).filter(function(e){return e.checkVisibility();})[0];return b?b.id.replace(/apply_filter$/,''):null;})()")
      note("intensity prefix", prefix)
      press(x, paste0(prefix, "revert_filter"), paste(label, "Revert"), 120)
      probe(x, paste0(label, "-reverted"))
      set(x, paste0(prefix, "min_values_per_group"), 3)
      set(x, paste0(prefix, "min_groups"), 2)
      set(x, paste0(prefix, "intensity_cutoff_percentile"), 45)
      set(x, paste0(prefix, "proportion_below_cutoff"), 0.1)
      press(x, paste0(prefix, "apply_filter"), paste(label, "stricter Intensity Filter"), 600)
    }
    tab(x, id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs")), "Finalize QC")
    press(x, id("qc", "s4_finalize-finalize_qc"), paste(label, "Finalize QC"), 300)
  }
  shot(x, paste0(label, "-stricter"), "the stricter Quality Control step applied")
  probe(x, paste0(label, "-stricter"))
}
undo_everything <- function(x, label = "all-undone") {
  button <- if (limpa || lane$workflow_type == "DIA") "peptide_qc-qvalue_filter-revert_qvalue" else "protein_qc-cleanup-revert_accession_cleanup"
  if (grepl("^peptide", button)) qc_tab(x, "peptide", "Q-Value Filter") else qc_tab(x, "protein", "Accession Cleanup")
  # a step's own Undo may only undo that step's part: go through the pages from the last to the first
  pages <- if (limpa) list(
    list("protein", "Peptide Count Filter", "protein_qc-peptide_count-revert_peptide_count"),
    list("peptide", "Q-Value Filter", "peptide_qc-qvalue_filter-revert_qvalue")) else if (lane$workflow_type == "DIA") list(
    list("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-revert_protein_replicate_filter"),
    list("peptide", "Q-Value Filter", "peptide_qc-qvalue_filter-revert_qvalue")) else list(
    list("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-revert_protein_replicate_filter"),
    list("protein", "Accession Cleanup", "protein_qc-cleanup-revert_accession_cleanup"))
  for (page in pages) {
    qc_tab(x, page[[1L]], page[[2L]])
    undo_until(x, id("qc", page[[3L]]), NULL, paste0(label, "-", sub("^.*revert_", "", page[[3L]])))
  }
  shot(x, label, "every Quality Control step undone")
  probe(x, label)
}

# ---- second part ----------------------------------------------------------------------------------------------------
prefix_of <- function() switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", "trx")
modal_text <- function(x) js(x, "Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')")
# the outputs of a page that still show something, and how often an earlier run's name stands in them
held <- function(x, label, old_runs) {
  root <- paste0(omic, "_workflow-")
  panes <- c(design = if (omic == "proteomics") "design_matrix" else "design", tabs$qc, tabs$norm, tabs$da, tabs$enrich, tabs$summary)
  value <- list()
  for (pane in unname(panes)) {
    script <- sprintf("(function(){var out={};Array.from(document.querySelectorAll('[id^=\"%s%s-\"]')).forEach(function(e){if(!/shiny-(text|plot|image)-output|datatables/.test(e.className)){return;}var t=(e.textContent||'').replace(/\\s+/g,' ').trim();var n=e.querySelectorAll('img').length;if(t||n){if(getComputedStyle(e).visibility==='hidden'){out['HIDDEN '+e.id.slice(%d)]={img:n,old:0,text:t.slice(0,60)};return;}var old=0;%s.forEach(function(r){var m=t.match(new RegExp(r+'(?!_b)','g'));old+=m?m.length:0;});out[e.id.slice(%d)]={img:n,old:old,text:t.slice(0,90)};}});return JSON.stringify(out);})()",
      root, pane, nchar(root), q(as.list(old_runs)), nchar(root))
    value[[pane]] <- js(x, script)
  }
  note(label, value)
}
table_hashes <- function(x, label) {
  files <- list.files(x$project_root, "\\.(tsv|tab|csv)$", recursive = TRUE)
  files <- files[!grepl("cache|workflow_state|\\.store", files)]
  name <- gsub("[0-9]{8}_[0-9]{6}", "T", sub("^[^/]+/", "", files))
  value <- stats::setNames(as.list(unname(tools::md5sum(file.path(x$project_root, files)))), name)
  jsonlite::write_json(value[order(names(value))], file.path(out, paste0("hashes-", label, ".json")), auto_unbox = TRUE, pretty = TRUE)
}
different_file <- function(x) {
  runs <- as.character(h$e2e_read_lane_design(lane)[[1L]])
  stopifnot(length(runs) > 0L)
  root <- file.path(tempdir(), "uxve-other-fixtures")
  dir.create(root, showWarnings = FALSE)
  file.copy(file.path(h$.e2e_fixture_root(), lane$fixture_dir), root, recursive = TRUE)
  for (file in list.files(file.path(root, lane$fixture_dir), "\\.(tsv|csv|txt|tab)$", full.names = TRUE)) {
    text <- readLines(file, warn = FALSE)
    longest <- runs[order(-nchar(runs))]
    for (i in seq_along(longest)) text <- gsub(longest[[i]], sprintf("\001%d\001", i), text, fixed = TRUE)
    for (i in seq_along(longest)) text <- gsub(sprintf("\001%d\001", i), paste0(longest[[i]], "_b"), text, fixed = TRUE)
    writeLines(text, file)
  }
  root <- normalizePath(root)
  h$.e2e_fixture_root <- function() root
  changed <- readLines(h$e2e_lane_seed_path(lane), warn = FALSE)
  note("different file check", list(renamed_lines_in_seed_file = sum(grepl(paste0(runs[[1L]], "_b"), changed, fixed = TRUE)), first_design_name = h$e2e_read_lane_design(lane)[[1L]][[1L]]))
}
# the saved design folder of "another project": a copy of this project's, outside it
foreign <- function(x) {
  saved <- dirname(list.files(x$project_root, "^(data_cln\\.tab|assay_manifest\\.txt)$", recursive = TRUE, full.names = TRUE))
  other <- file.path(tempfile("another-project-"), "scripts", omic)
  dir.create(other, recursive = TRUE)
  file.copy(list.files(saved[[1L]], full.names = TRUE), other)
  go(x, if (omic == "proteomics") "design_matrix" else "design")
  press(x, id("design", "show_import_modal"), "Import Existing Design", 120)
  set(x, id("design", if (omic == "proteomics") "import_dir_text" else "import_dir"), other)
  press(x, id("design", "confirm_import"), "Import the other folder", 600)
  note("foreign window", modal_text(x))
  shot(x, "foreign-question", "another project's folder")
  js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return /Keep the current/.test(b.innerText);})[0];if(b){b.click();}return !!b;})()")
  settle(x, 60); probe(x, "after-keep-foreign")
}

# ---- the cases ------------------------------------------------------------------------------------------------------
run_case <- function() {
  x <- context(paste0("uxve_", gsub("-", "_", case)))
  on.exit(stop_app(x))
  if (identical(case, "keys")) {
    sys.source(file.path("tests", "ux-verify-e", "keys.R"), envir = globalenv())
    step("start", start(x))
    return(step("keys", keys_run(x)))
  }
  step("prepare", prepare(x))
  switch(case,
    # dia-25 as written: correlation filter, one step undone and done again stricter, covariates at once, then the test
    exact = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      step("stricter", stricter(x, "stricter"))
      step("covariates", covariates(x, "stale"))
      step("da", analyse(x, "stale"))
      step("ruv tab", { go(x, tabs$norm); tab(x, id("norm", "norm_qc_tabs"), "RUV QC"); shot(x, "ruv-qc", "opened RUV QC"); note("RUV summary", text_of(x, id("norm", "ruv_optimization_summary"))) })
      step("correlation after", correlation(x, "apply", "stale-after"))
      step("export", export(x, "stale"))
      step("enrichment", enrich(x, "stale"))
      step("summary", summarise(x, "stale"))
      step("right order", { normalise(x, "apply", "right"); covariates(x, "right"); analyse(x, "right"); summarise(x, "right", FALSE) })
    },
    # dia-25, straight to Summary (no other press between), then the repair a user can do
    direct = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      step("stricter", stricter(x, "stricter"))
      step("covariates", covariates(x, "stale"))
      step("da", analyse(x, "stale"))
      step("enrichment", enrich(x, "stale"))
      step("export", export(x, "stale"))
      step("summary", summarise(x, "stale"))
      step("repair", {
        qc_tab(x, "protein", "Peptide Count Filter")
        undo_until(x, id("qc", "protein_qc-peptide_count-revert_peptide_count"), "ruv_covariates", "repair-undo")
        normalise(x, "apply", "repair"); covariates(x, "repair"); analyse(x, "repair"); summarise(x, "repair", FALSE)
      })
    },
    # lipidomics, metabolomics (and the floor part for RNA): back to before the normalisation, one sample removed, the later buttons; then everything undone
    feature = {
      trx <- identical(omic, "transcriptomics")
      how <- if (identical(omic, "metabolomics")) "skip" else "apply"
      prefix <- switch(omic, lipidomics = "lipid", metabolomics = "metab", "trx")
      page <- if (trx) "Expression Filter" else "Intensity Filter"
      button <- id("qc", if (trx) "filter-revert_filter" else "intensity-revert_filter")
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, how))
      step("da", analyse(x, "first"))
      if (!trx) {
        step("stricter", {
          qc_tab(x, "", page)
          undo_until(x, button, paste0(prefix, "_qc_complete"), "undo", 6L)
          qc_tab(x, "", "Sample Quality")
          press(x, id("qc", "samples-check_samples"), "Check Samples", 600)
          samples <- js(x, sprintf("(function(){var e=document.getElementById(%s);return e&&e.selectize?Object.keys(e.selectize.options).join('|'):null;})()", q(id("qc", "samples-samples_to_remove"))))
          note("samples to choose", samples)
          js(x, sprintf("(function(){document.getElementById(%s).selectize.setValue([%s]);return true;})()", q(id("qc", "samples-samples_to_remove")), q(strsplit(samples, "|", fixed = TRUE)[[1L]][[1L]])))
          settle(x)
          press(x, id("qc", "samples-remove_samples"), "one sample removed", 600)
          probe(x, "one-sample-removed")
          tab(x, id("qc", if (omic == "lipidomics") "lipid_qc_tabs" else "metab_qc_tabs"), "Finalize QC")
          press(x, id("qc", "s4_finalize-finalize_qc"), "Finalize QC", 300)
          probe(x, "stricter")
        })
        step("summary at once", summarise(x, "stale", TRUE))
        step("correlation apply", correlation(x, "apply", "stale-apply"))
        step("correlation skip", correlation(x, "skip", "stale-skip"))
        step("da", analyse(x, "stale"))
        step("right order", { normalise(x, how, "right"); analyse(x, "right"); summarise(x, "right", FALSE) })
        step("again 1", { normalise(x, "apply", "again1"); analyse(x, "again1") })
        step("again 2", { normalise(x, "apply", "again2"); analyse(x, "again2"); analyse(x, "again2-second-press") })
      }
      step("everything undone", { qc_tab(x, "", page); undo_until(x, button, NULL, "all-undone"); shot(x, "all-undone", "everything undone"); probe(x, "all-undone") })
      step("floor", { normalise(x, how, "floor"); analyse(x, "floor"); summarise(x, "floor", TRUE) })
    },
    # everything undone, the design saved again: does the table come back and does Quality Control work again?
    resave = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("undo everything", undo_everything(x))
      step("save design again", {
        go(x, "design_matrix")
        press(x, id("design", "builder-save_results"), "Save Design again", 300)
        for (i in 1:2) {
          open <- js(x, "Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+'~'+b.innerText.trim();}).join('|')")
          note(paste("window buttons", i), open)
          chosen <- grep("cancel|keep|close|~$|dismiss", strsplit(open %||% "", "|", fixed = TRUE)[[1L]], ignore.case = TRUE, value = TRUE, invert = TRUE)
          if (length(chosen) && nzchar(sub("~.*", "", chosen[[1L]]))) press(x, sub("~.*", "", chosen[[1L]]), paste("window:", sub(".*~", "", chosen[[1L]])), 300)
        }
        shot(x, "design-saved-again", "the design saved again after everything was undone"); probe(x, "design-saved-again")
      })
      step("qc again", stages$qc(x)); shot(x, "qc-again", "Quality Control done again"); probe(x, "qc-again")
      step("normalise", normalise(x, "skip", "again"))
      if (limpa) step("covariates", covariates(x, "again"))
      step("da", analyse(x, "again"))
    },
    # every later button after a changed step, without normalising again; then the old export; then the right order
    later = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      if (omic != "transcriptomics") step("export", export(x, "first"))
      step("da", analyse(x, "first"))
      step("enrichment", enrich(x, "first"))
      step("summary", summarise(x, "first", FALSE))
      step("stricter", stricter(x, "stricter"))
      step("summary at once", summarise(x, "stale-summary", TRUE))
      if (omic != "transcriptomics") {
        step("correlation apply", correlation(x, "apply", "stale-apply"))
        step("correlation skip", correlation(x, "skip", "stale-skip"))
        step("export", export(x, "stale"))
      }
      step("da", analyse(x, "stale"))
      step("enrichment", enrich(x, "stale"))
      if (omic != "transcriptomics") step("old export", { load_session(x, "old"); analyse(x, "old"); summarise(x, "old") })
      if (limpa) step("covariates late", { covariates(x, "late"); analyse(x, "late") })
      step("right order", { normalise(x, "apply", "right"); if (limpa) covariates(x, "right"); analyse(x, "right"); summarise(x, "right", FALSE) })
    },
    # everything undone, then normalise and test
    undone = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "skip"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("export", export(x, "first"))
      step("da", analyse(x, "first"))
      step("undo everything", undo_everything(x))
      step("first step again", {
        if (limpa || lane$workflow_type == "DIA") { qc_tab(x, "peptide", "Q-Value Filter"); press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "first QC step on the floor", 300) } else {
          qc_tab(x, "protein", "Accession Cleanup"); press(x, id("qc", "protein_qc-cleanup-apply_accession_cleanup"), "first QC step on the floor", 300) }
        shot(x, "floor-first-step", "pressed the first QC step after everything was undone"); probe(x, "floor-first-step")
      })
      step("normalise", normalise(x, "skip", "floor"))
      if (limpa) step("covariates", covariates(x, "floor"))
      step("export", export(x, "floor"))
      step("da", analyse(x, "floor"))
      step("summary", summarise(x, "floor"))
      step("design again", { go(x, if (omic == "proteomics") "design_matrix" else "design"); note("design buttons", js(x, "Array.from(document.querySelectorAll('button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+':'+b.innerText.trim();}).join(' | ')")); shot(x, "design-again", "the design tab after everything was undone") })
    },
    # everything undone with the first tab's own Undo (back to the imported data, still a table), then the later buttons
    raw = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("export", export(x, "first"))
      step("da", analyse(x, "first"))
      step("undo to the imported data", {
        if (limpa || lane$workflow_type == "DIA") { qc_tab(x, "peptide", "Q-Value Filter"); undo(x, id("qc", "peptide_qc-qvalue_filter-revert_qvalue"), "undo to the imported data") } else {
          qc_tab(x, "protein", "Accession Cleanup"); undo_until(x, id("qc", "protein_qc-cleanup-revert_accession_cleanup"), "protein_accession_cleaned", "undo to the imported data") }
        shot(x, "raw", "back at the imported data"); probe(x, "raw")
      })
      if (limpa) step("covariates at once", { covariates(x, "raw"); analyse(x, "raw-covariates") })
      step("normalise", normalise(x, "apply", "raw"))
      step("export", export(x, "raw"))
      step("da", analyse(x, "raw"))
      step("load old session", { load_session(x, "raw-old"); analyse(x, "raw-old") })
      step("summary", summarise(x, "raw"))
    },
    # dia-27: the Q-value filter left out
    noqvalue = {
      step("qc", {
        qc <- function(input) id("qc", input)
        plan <- list(
          list("peptide", "Precursor Rollup", "peptide_qc-rollup-apply_rollup"),
          list("peptide", "Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix"),
          list("peptide", "Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession"),
          list("protein", "DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant"),
          list("protein", "Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation"),
          list("protein", "Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count"))
        for (p in plan) { qc_tab(x, p[[1L]], p[[2L]]); press(x, qc(p[[3L]]), paste("no Q-value filter:", p[[2L]]), 600) }
        shot(x, "noqvalue-end", "the last QC step without the Q-value filter"); probe(x, "noqvalue")
        qc_tab(x, "peptide", "Q-Value Filter"); press(x, qc("peptide_qc-qvalue_filter-apply_qvalue_filter"), "Q-value filter at the end", 300); probe(x, "qvalue-late")
      })
    },
    # G1-07: a second import after normalisation: keep, then start again.
    reimport = {
      step("qc", stages$qc(x)); step("normalise", normalise(x, "skip")); probe(x, "before")
      prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", "trx")
      marks <- function(label) { shot(x, label, label); note(label, js(x, "Array.from(document.querySelectorAll('.nav a[data-value], .list-group-item, [class*=step]')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.innerText||'').trim()+'{'+e.className+' '+(e.parentElement?e.parentElement.className:'')+'}';}).filter(function(t){return t.charAt(0)!=='{';}).slice(0,60).join(' | ')")) }
      again <- function(label) {
        go(x, if (omic == "proteomics") "setup_import" else "import")
        h$e2e_click_testid(x$driver, paste0(prefix, "-import-process"), timeout = uxTimeout); settle(x, 300, 2000)
        note(paste(label, "window"), js(x, "Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')"))
        shot(x, label, label)
      }
      marks("marks-before")
      step("keep", { again("second-import-keep"); js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return /Keep the current/.test(b.innerText);})[0];if(b){b.click();}return !!b;})()"); settle(x, 60); probe(x, "after-keep"); marks("marks-after-keep") })
      step("restart", { again("second-import-restart"); press(x, h$e2e_input_id(omic, "import", "reimport_confirm"), "Import and start again", 600); probe(x, "after-restart"); marks("marks-after-restart")
        go(x, tabs$norm); shot(x, "norm-after-restart", "Normalisation after the restart"); note("norm alerts", visible_alerts(x)) })
      step("design again", { stages$design(x); step("qc2", stages$qc(x)); probe(x, "qc-again"); step("normalise again", normalise(x, "apply", "again")); step("da", analyse(x, "again")) })
    },
    # Base against head: an ordinary run, its stored tables (probe hashes) and the tables it writes.
    ordinary = {
      trx <- identical(omic, "transcriptomics")
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("da", analyse(x, "first"))
      step("enrichment", enrich(x, "first"))
      step("summary", summarise(x, "first", FALSE))
      step("table hashes", table_hashes(x, "ordinary"))
    },
    # G1-07: a full analysis, then a different file: what Design, Enrichment and Summary still hold.
    reimportsame = ,
    reimport2 = {
      step("qc", stages$qc(x))
      step("normalise", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("da", analyse(x, "first"))
      step("enrichment", enrich(x, "first"))
      step("summary", summarise(x, "first", TRUE))
      old_runs <- h$e2e_read_lane_design(lane)[[1L]]
      held(x, "held-before", old_runs)
      step("foreign folder", foreign(x))
      if (!identical(case, "reimportsame")) step("different file", different_file(x))
      step("import", {
        go(x, if (omic == "proteomics") "setup_import" else "import")
        if (omic == "transcriptomics") h$e2e_upload_file(x$driver, id("import", "assay1_file_std"), h$e2e_lane_seed_path(lane)) else h$e2e_upload_lane_inputs(x$driver, lane)
        settle(x, 300, 3000)
        h$e2e_click_testid(x$driver, paste0(prefix_of(), "-import-process"), timeout = uxTimeout); settle(x, 300, 2000)
        note("window", modal_text(x))
        press(x, id("import", "reimport_confirm"), "Import and start again", 600)
      })
      probe(x, "after-restart")
      held(x, "held-after", old_runs)
      step("design again", { stages$design(x); shot(x, "design-new", "the new file's design"); held(x, "held-after-design", old_runs) })
      step("qc again", stages$qc(x)); probe(x, "qc-again")
      step("normalise again", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply", "again"))
      if (limpa) step("covariates again", covariates(x, "again"))
      step("da again", analyse(x, "again"))
      held(x, "held-at-end", old_runs)
      step("pages at the end", { go(x, if (omic == "proteomics") "design_matrix" else "design"); shot(x, "end-design", "design table"); go(x, tabs$da); shot(x, "end-da", "differential analysis"); go(x, tabs$qc); shot(x, "end-qc", "quality control page"); held(x, "held-pages", old_runs) })
    },
    # Undo once on Quality Control after a full run: what the later pages still show (G3-01).
    undoclear = {
      step("qc", stages$qc(x))
      step("normalise", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("da", analyse(x, "first"))
      step("enrichment", enrich(x, "first"))
      step("summary", summarise(x, "first", FALSE))
      held(x, "held-before", character())
      step("undo", {
        if (omic == "proteomics") {
          qc_tab(x, "protein", if (limpa) "Peptide Count Filter" else "Protein Replicate Filter")
          undo_until(x, id("qc", if (limpa) "protein_qc-peptide_count-revert_peptide_count" else "protein_qc-replicate_filter-revert_protein_replicate_filter"),
            if (limpa) "peptide_count_filtered" else "protein_replicate_filtered", "undo")
        } else {
          qc_tab(x, "", "Finalize QC")
          shot(x, "history", "Finalize QC with the history")
          undo_until(x, id("qc", "s4_finalize-undo_last"), if (omic == "transcriptomics") "trx_qc_complete" else paste0(switch(omic, lipidomics = "lipid", "metab"), "_qc_complete"), "undo")
          note("history", text_of(x, id("qc", "s4_finalize-state_history")))
        }
        shot(x, "undone", "after the Undo")
      })
      held(x, "held-after-undo", character())
      step("summary refusal", summarise(x, "undone", FALSE))
      step("da refusal", analyse(x, "undone"))
      step("normalisation page", { go(x, tabs$norm); shot(x, "norm-after-undo", "Normalisation after the Undo") })
      step("qc redone", stages$qc(x))
      step("normalise redone", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply", "redone"))
      if (limpa) step("covariates redone", covariates(x, "redone"))
      step("da redone", analyse(x, "redone"))
      held(x, "held-redone", character())
      step("design page", { go(x, if (omic == "proteomics") "design_matrix" else "design"); shot(x, "design-redone", "the design page after Undo and redo") })
    },
    # A project for a later version to open: a full run, exported, kept.
    makeproject = {
      step("qc", stages$qc(x))
      step("normalise", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      if (omic != "transcriptomics") step("export", export(x, "first"))
      step("da", analyse(x, "first"))
      step("table hashes", table_hashes(x, "made"))
      keep <- Sys.getenv("UXVE_KEEP")
      dir.create(keep, recursive = TRUE, showWarnings = FALSE)
      file.copy(list.files(x$project_root, full.names = TRUE), keep, recursive = TRUE)
      note("kept", list.files(keep, recursive = TRUE)[1:200])
    },
    # That project opened by this version: its saved design folder imported, its session loaded.
    openproject = {
      old <- Sys.getenv("UXVE_KEEP")
      saved <- dirname(list.files(old, "^(data_cln\\.tab|assay_manifest\\.txt)$", recursive = TRUE, full.names = TRUE))
      note("saved design folders", saved)
      step("import design folder", {
        go(x, if (omic == "proteomics") "design_matrix" else "design")
        press(x, id("design", "show_import_modal"), "Import Existing Design", 120)
        set(x, id("design", if (omic == "proteomics") "import_dir_text" else "import_dir"), saved[[1L]])
        press(x, id("design", "confirm_import"), "Import the old folder", 600)
        note("window", modal_text(x))
        if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("design", "foreign_design_confirm")))))) press(x, id("design", "foreign_design_confirm"), "Import from this folder", 600)
        shot(x, "old-design", "the old design folder imported"); probe(x, "old-design")
      })
      step("qc", stages$qc(x))
      step("normalise", normalise(x, if (identical(omic, "metabolomics")) "skip" else "apply"))
      if (limpa) step("covariates", covariates(x, "first"))
      step("da", analyse(x, "first"))
      step("table hashes", table_hashes(x, "opened"))
      # the old project folder itself (a fresh copy), chosen in Setup, and its saved session loaded
      if (omic != "transcriptomics") step("old session", {
        stop_app(x)
        y <- context("uxve_makeproject")
        file.copy(list.files(old, full.names = TRUE), y$project_root, recursive = TRUE)
        start(y)
        h$e2e_select_omics(y$driver, omic, timeout = 60000L)
        h$e2e_complete_project_setup(y$driver, y$label, y$project_root, timeout = 60000L)
        settle(y, 60)
        h$e2e_click_testid(y$driver, "btn-reuse-project", timeout = 60000L); settle(y, 180, 4000)
        shot(y, "old-reopened", "the old project opened again")
        load_session(y, "old"); analyse(y, "old"); table_hashes(y, "session")
        stop_app(y)
      })
    },
    # Design page after a second import: what the server sent and what the page holds.
    blank = {
      dump <- function(label) {
        go(x, if (omic == "proteomics") "design_matrix" else "design"); settle(x, 120, 5000); Sys.sleep(20)
        note(label, js(x, sprintf("JSON.stringify(Array.from(document.querySelectorAll('[id^=\"%s_workflow-design\"]')).filter(function(e){return /shiny-(text|plot|html)-output|datatables/.test(e.className);}).map(function(e){var v=Shiny.shinyapp.$values[e.id],r=Shiny.shinyapp.$errors[e.id];return {id:e.id.replace(/^.*?_workflow-/,''),visible:e.checkVisibility(),html:e.innerHTML.length,cls:e.className,value:v===undefined?null:JSON.stringify(v).slice(0,80),error:r?JSON.stringify(r).slice(0,120):null};}))", omic)))
        shot(x, label, label)
      }
      dump("first")
      step("import", {
        go(x, if (omic == "proteomics") "setup_import" else "import")
        h$e2e_click_testid(x$driver, paste0(prefix_of(), "-import-process"), timeout = uxTimeout); settle(x, 300, 2000)
        if (isTRUE(js(x, sprintf("!!document.getElementById(%s)", q(id("import", "reimport_confirm")))))) press(x, id("import", "reimport_confirm"), "Import and start again", 600)
      })
      step("design again", stages$design(x))
      dump("second")
    },
    stop("unknown case"))
}

# Independent audit of the undo lane (test tooling only, throwaway branch). Synthetic fixtures only.
qc_tabset <- function() id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs"))
feature_omic <- omic %in% c("lipidomics", "metabolomics", "transcriptomics")
design_tab <- if (omic == "proteomics") "design_matrix" else "design"
import_tab <- if (omic == "proteomics") "setup_import" else "import"
prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", "trx")
# the Undo button of the last Quality Control step and the state it takes out
last_qc <- if (limpa) list("protein", "Peptide Count Filter", "protein_qc-peptide_count-revert_peptide_count", "peptide_count_filtered", "protein_qc-peptide_count-apply_peptide_count") else
  if (omic == "proteomics") list("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-revert_protein_replicate_filter", "protein_replicate_filtered", "protein_qc-replicate_filter-apply_protein_replicate_filter") else
  if (omic == "transcriptomics") list("", "Expression Filter", "filter-revert_filter", "trx_qc_complete", "s4_finalize-finalize_qc") else
  list("", "Intensity Filter", "intensity-revert_filter", paste0(prefix, "_qc_complete"), "s4_finalize-finalize_qc")

# what every text, plot and table box holds, after every tab was opened once
boxes <- function(x, label) {
  try(uxWalk(x$driver, function(driver, state) NULL))
  settle(x, 60)
  value <- js(x, "JSON.stringify(Array.from(document.querySelectorAll('.shiny-bound-output')).map(function(e){var t=(e.textContent||'').replace(/\\s+/g,' ').trim();return [e.id,(e.className.match(/shiny-(text|html|plot|image)-output|datatables|html-widget/)||[''])[0],t.length,t.slice(0,160),e.querySelectorAll('img,svg,canvas,table').length];}))")
  writeLines(as.character(value), file.path(out, paste0("boxes-", label, ".json")))
}
tree <- function(x, label) {
  all <- list.files(x$project_root, recursive = TRUE, full.names = TRUE)
  writeLines(sprintf("%s\t%s\t%s", unname(tools::md5sum(all)), file.size(all), substring(all, nchar(x$project_root) + 2L)), file.path(out, paste0("tree-", label, ".txt")))
}
report_link <- function(x, label) {
  go(x, tabs$summary)
  note(paste(label, "report link"), js(x, sprintf("(function(){var a=document.getElementById(%s);if(!a||!a.checkVisibility()){return 'not shown';}if(!a.getAttribute('href')){return 'no address';}var r=new XMLHttpRequest();r.open('GET',a.href,false);r.send();return r.status+' '+(r.getResponseHeader('Content-Disposition')||'')+' '+r.responseText.length;})()", q(id("summary", "download_report")))))
}
first_run <- function(x, label = "first", how = "skip", report = TRUE) {
  step(paste(label, "qc"), stages$qc(x)); probe(x, paste0(label, "-qc"))
  step(paste(label, "normalise"), normalise(x, how, label))
  if (limpa) step(paste(label, "covariates"), covariates(x, label))
  if (omic != "transcriptomics") step(paste(label, "export"), export(x, label))
  step(paste(label, "da"), analyse(x, label))
  step(paste(label, "enrichment"), enrich(x, label))
  step(paste(label, "summary"), summarise(x, label, report))
}
# every later button, no matter what was undone
later_buttons <- function(x, label, renormalise = FALSE) {
  if (omic != "transcriptomics") {
    step(paste(label, "skip"), correlation(x, "skip", paste0(label, "-skip")))
    step(paste(label, "apply"), correlation(x, "apply", paste0(label, "-apply")))
    if (limpa) step(paste(label, "covariates"), covariates(x, label))
    step(paste(label, "export"), export(x, label))
  }
  step(paste(label, "da"), analyse(x, label))
  step(paste(label, "enrichment"), enrich(x, label))
  step(paste(label, "summary"), summarise(x, label, TRUE))
}
save_design <- function(x, label) {
  go(x, design_tab)
  press(x, id("design", "builder-save_results"), paste(label, "Save Design"), 300)
  for (i in 1:2) {
    open <- js(x, "Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+'~'+b.innerText.trim();}).join('|')")
    if (!nzchar(open %||% "")) break
    note(paste(label, "window buttons", i), open)
    chosen <- grep("cancel|keep|close|~$|dismiss", strsplit(open, "|", fixed = TRUE)[[1L]], ignore.case = TRUE, value = TRUE, invert = TRUE)
    if (length(chosen) && nzchar(sub("~.*", "", chosen[[1L]]))) press(x, sub("~.*", "", chosen[[1L]]), paste("window:", sub(".*~", "", chosen[[1L]])), 300)
  }
  shot(x, paste0(label, "-design"), "design saved"); probe(x, paste0(label, "-design"))
}
second_import <- function(x, kind) {
  go(x, import_tab)
  if (kind != "same") {
    base_seed <- h$e2e_lane_seed_path
    path <- base_seed(lane)
    lines <- readLines(path, warn = FALSE)
    skip <- if (kind == "broken") rep(FALSE, length(lines)) else seq_along(lines) %% 5L != 0L
    skip[[1L]] <- TRUE
    skip[[length(skip)]] <- FALSE
    folder <- file.path(tempdir(), paste0("other-", kind)); dir.create(folder, showWarnings = FALSE)
    other <- file.path(folder, basename(path))
    writeLines(if (kind == "broken") c(sub("\t[^\t]+", "\tNothing", lines[[1L]]), "a\tb") else lines[skip], other)
    assign("e2e_lane_seed_path", function(...) other, envir = h)
    try(h$e2e_upload_lane_inputs(x$driver, lane)); settle(x, 120)
    assign("e2e_lane_seed_path", base_seed, envir = h)
    note("second file", list(kind = kind, lines_before = length(lines), lines = length(readLines(other, warn = FALSE))))
    probe(x, "after-choosing-second-file")
  }
  button <- js(x, sprintf("(function(){var e=document.querySelector('[data-testid=\"%s-import-process\"]');if(e&&!e.matches('button')){e=e.querySelector('button')||e;}return e?e.id:null;})()", prefix))
  note("import button", button)
  press(x, button, "second import: button", 300)
  shot(x, "second-import-question", "second import asks")
  press(x, h$e2e_input_id(omic, "import", "reimport_confirm"), "second import: Import and start again", 600)
  shot(x, "second-import-done", "second import confirmed")
}
# ---- the installed app's worker route ------------------------------------------------------------------------------
managed_driver <- function(case_id) {
  folder <- file.path(tempdir(), paste0("managed-", sample(1e6, 1L))); dir.create(folder)
  port <- httpuv::randomPort()
  managed$process <- callr::r_bg(function(folder, port, probe_file, probe_dir, panel) {
    options(warn = 1, multischolar.test_mode = TRUE, shiny.testmode = TRUE, multischolar.workflow_launcher = "process")
    if (!panel) options(MultiScholaR.ruv_design_panel = FALSE)
    library(MultiScholaR)
    probe <- new.env(); sys.source(probe_file, envir = probe); probe$uxveInstallProbe(probe_dir)
    MultiScholaR:::launchWorkflowApplication(folder, mode = "gui", port = port)
  }, args = list(folder = folder, port = port, probe_file = file.path(package, "tests/ux-verify-e/probe.R"), probe_dir = probe_dir, panel = panel),
    stdout = file.path(out, "managed-stdout.log"), stderr = file.path(out, "managed-stderr.log"))
  end <- Sys.time() + 180
  while (Sys.time() < end && inherits(try(suppressWarnings(readLines(sprintf("http://127.0.0.1:%d", port), n = 1L, warn = FALSE)), silent = TRUE), "try-error")) Sys.sleep(2)
  if (!managed$process$is_alive()) stop("the managed app stopped: ", paste(utils::tail(readLines(file.path(out, "managed-stderr.log")), 15), collapse = " / "))
  shinytest2::AppDriver$new(sprintf("http://127.0.0.1:%d", port), name = "managed", timeout = 120000, load_timeout = 300000, width = 1440, height = 900)
}
# ---- a project of another version ----------------------------------------------------------------------------------
old_tree <- function(ref) {
  folder <- file.path(tempdir(), "old-tree")
  if (!dir.exists(folder)) {
    if (system2("git", c("rev-parse", "--verify", "-q", paste0(ref, "^{commit}")), stdout = FALSE) != 0L) system2("git", c("fetch", "origin", "tag", ref, "--no-tags"))
    if (system2("git", c("worktree", "add", "--detach", folder, ref)) != 0L) stop("no tree of ", ref)
  }
  normalizePath(folder)
}
reopen_project <- function(x) {
  d <- x$driver
  tile <- paste0("tile-", omic)
  h$e2e_wait_for_selector(d, tile, timeout = 60000L)
  h$e2e_click_testid(d, tile, timeout = 60000L)
  h$e2e_click_testid(d, "btn-start-analysis", timeout = 60000L); settle(x, 60)
  h$e2e_set_input(d, "experiment_label", x$label, timeout = 30000L)
  h$e2e_set_input(d, "project_dir", x$project_root, timeout = 30000L)
  h$e2e_click_testid(d, "btn-confirm-setup", timeout = 60000L); settle(x, 60)
  h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L); settle(x, 180, 4000)
  shot(x, "reopened", "project opened again")
}

# ---- re-audit: a refused import, and nothing earlier left on a page -------------------------------------------------
config_ini <- function(x) {
  files <- list.files(x$project_root, pattern = "^config[.]ini$", recursive = TRUE, full.names = TRUE)
  lapply(stats::setNames(files, substring(files, nchar(x$project_root) + 2L)), function(f) readLines(f, warn = FALSE))
}
unreadable_import <- function(x, label) {
  go(x, import_tab)
  base_seed <- h$e2e_lane_seed_path
  folder <- file.path(tempdir(), paste0("bad-", label)); dir.create(folder, showWarnings = FALSE)
  bad <- file.path(folder, basename(base_seed(lane)))
  writeBin(as.raw(c(0L, 255L, 1L, 254L, rep(c(7L, 0L, 200L), 400L))), bad)
  assign("e2e_lane_seed_path", function(...) bad, envir = h)
  assign("e2e_lane_seed_path", base_seed, envir = h)
  h$e2e_upload_file(x$driver, id("import", if (omic == "proteomics") "search_results_standard" else "assay1_file_std"), bad); settle(x, 120)
  note(paste(label, "uploaded"), basename(bad))
  button <- js(x, sprintf("(function(){var e=document.querySelector('[data-testid=\"%s-import-process\"]');if(e&&!e.matches('button')){e=e.querySelector('button')||e;}return e?e.id:null;})()", prefix))
  press(x, button, paste(label, "unreadable: Import"), 300)
  press(x, h$e2e_input_id(omic, "import", "reimport_confirm"), paste(label, "unreadable: Import and start again"), 600)
  shot(x, paste0(label, "-refused"), "an unreadable file")
  note(paste(label, "page"), js(x, "Array.from(document.querySelectorAll('[id$=\"import_status\"],[id$=\"data_summary\"],.alert')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim().slice(0,600);}).join(' || ')"))
}
# every sub-tab of the normalisation page, and what each one shows on screen
norm_view <- function(x, label) {
  go(x, tabs$norm)
  count <- js(x, "(function(){window.__subs=Array.from(document.querySelectorAll('a[data-toggle=tab], a[data-bs-toggle=tab]')).filter(function(a){return a.checkVisibility()&&!/Setup|Design Matrix|Quality Control|^ *Normalization *$|Differential|Enrichment|Summary/.test(a.innerText);});return window.__subs.length;})()")
  seen <- list()
  for (i in seq_len(min(as.integer(count), 14L))) {
    name <- js(x, sprintf("(function(){var a=window.__subs[%d];if(!a||!a.checkVisibility()){return null;}a.click();return a.innerText.trim();})()", i - 1L))
    if (is.null(name)) next
    settle(x, 60, 1500)
    seen[[paste(i, name)]] <- js(x, "(function(){var v=function(e){return e.checkVisibility();};var p=document.body;var imgs=Array.from(p.querySelectorAll('.shiny-bound-output img')).filter(v).map(function(i){var o=i.closest('.shiny-bound-output');return (o?o.id.replace(/^.*-/,''):'')+':'+(i.getAttribute('src')?'FIGURE':'note '+i.alt.slice(0,60));});var texts=Array.from(p.querySelectorAll('.shiny-text-output,.datatables,.shiny-html-output table')).filter(v).filter(function(e){return /-norm(alization)?-/.test(e.id);}).map(function(e){return e.id.replace(/^.*-/,'')+'='+e.innerText.replace(/\\s+/g,' ').trim().slice(0,90);}).filter(function(t){return !/=$/.test(t);});return imgs.concat(texts).join(' ; ');})()")
    shot(x, sprintf("%s-norm-%02d", label, i), name)
  }
  note(paste("NORM", label), seen)
}
foreign_import <- function(x, label) {
  other <- file.path(tempdir(), paste0("other-project-", label), "scripts", omic)
  saved <- dirname(list.files(x$project_root, pattern = "^(data_cln[.]tab|assay_manifest[.]txt)$", recursive = TRUE, full.names = TRUE))
  source_dir <- grep(paste0("scripts/", omic, "$"), saved, value = TRUE)[[1L]]
  dir.create(other, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(source_dir, full.names = TRUE), other, recursive = TRUE)
  # Another design: the first and last sample exchange their groups.
  design_file <- file.path(other, "design_matrix.tab")
  d <- utils::read.delim(design_file, check.names = FALSE, colClasses = "character")
  ends <- c(1L, nrow(d))
  d[ends, -1L] <- d[rev(ends), -1L]
  utils::write.table(d, design_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  note("foreign folder", list(from = source_dir, files = list.files(other), design = utils::head(d, 3L)))
  go(x, design_tab)
  visible <- function(end) js(x, sprintf("(function(){var e=Array.from(document.querySelectorAll('[id$=\"%s\"]')).filter(function(e){return e.checkVisibility();})[0];return e?e.id:null;})()", end))
  press(x, visible("show_import_modal"), "open Import Existing Design", 60)
  field <- js(x, "(function(){var e=Array.from(document.querySelectorAll('.modal input[type=text]')).filter(function(e){return e.checkVisibility();})[0];if(!e){return null;}return e.id;})()")
  note("import folder box", field)
  if (!is.null(field)) set(x, field, other)
  press(x, visible("confirm_import"), "Import the other folder", 600)
  press(x, visible("foreign_design_confirm"), "Import the other project's data", 600)
  press(x, visible("confirm_design_resave"), "set the later results aside", 600)
  shot(x, paste0(label, "-foreign"), "the other project's folder imported")
  probe(x, paste0(label, "-foreign"))
  note("modals left", js(x, "Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.slice(0,400);}).join('|')"))
}
later_view <- function(x, label) {
  norm_view(x, label)
  report_link(x, label); shot(x, paste0(label, "-summary"), "Summary")
  note(paste("SUMMARY", label), js(x, "Array.from(document.querySelectorAll('.tab-pane.active .shiny-text-output')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.id.replace(/^.*-/,'')+'='+e.innerText.slice(0,120);}).join(' ; ')"))
  go(x, import_tab)
  note(paste("SETUP", label), js(x, "Array.from(document.querySelectorAll('[id$=\"data_summary\"]')).map(function(e){return e.innerText.replace(/\\s+/g,' ').slice(0,300);}).join('|')"))
}

run_case <- function() {
  x <- context(paste0("aud_", gsub("[^a-z]", "_", case)))
  on.exit(stop_app(x))
  if (grepl("managed", argument)) managed$on <- TRUE
  if (identical(case, "audit-old")) app_tree <<- old_tree("v0.9.2")
  step("prepare", prepare(x))
  switch(case,
    "audit-keep" = {
      first_run(x, "first", "apply")
      probe(x, "before-bad"); before <- config_ini(x); tree(x, "before-bad"); norm_view(x, "before")
      step("unreadable", unreadable_import(x, "bad")); probe(x, "after-bad")
      note("config.ini same after the refusal", identical(before, config_ini(x)))
      norm_view(x, "after-bad"); report_link(x, "after-bad")
      step("save design", save_design(x, "after-bad"))
      note("config.ini same after Save Design", identical(before, config_ini(x)))
      writeLines(as.character(unlist(before)), file.path(out, "config-before.txt")); writeLines(as.character(unlist(config_ini(x))), file.path(out, "config-after.txt"))
      note("config.ini lines", list(before = lengths(before), after = lengths(config_ini(x))))
      probe(x, "after-save"); later_view(x, "after-save")
    },
    "audit-config" = { # Save Design on the open project with no import before it
      first_run(x, "first", "apply"); before <- config_ini(x); step("save design", save_design(x, "plain"))
      note("config.ini same after Save Design", identical(before, config_ini(x)))
      writeLines(as.character(unlist(before)), file.path(out, "config-before.txt")); writeLines(as.character(unlist(config_ini(x))), file.path(out, "config-after.txt"))
    },
    "audit-figures" = {
      first_run(x, "first", "apply"); later_view(x, "first"); tree(x, "first")
      step("second import", second_import(x, "same")); probe(x, "after-import"); later_view(x, "second")
      step("design", stages$design(x)); step("qc", stages$qc(x)); norm_view(x, "second-qc")
      step("normalise", normalise(x, "skip", "second")); if (limpa) step("covariates", covariates(x, "second")); norm_view(x, "second-normalised")
      step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo", 6L) }); later_view(x, "undone")
    },
    "audit-foreign" = {
      first_run(x, "first", "apply"); later_view(x, "first")
      step("foreign", foreign_import(x, "a")); later_view(x, "foreign")
    },
    "audit-base" = { first_run(x, "first", if (grepl("apply", argument)) "apply" else "skip"); tree(x, "first"); boxes(x, "first") },
    "audit-same" = {
      first_run(x, "first", "apply", FALSE)
      step("undo last QC step", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo", 6L) })
      step("same step again", {
        qc_tab(x, last_qc[[1L]], if (feature_omic) "Finalize QC" else last_qc[[2L]])
        press(x, id("qc", last_qc[[5L]]), "the same step with the same settings", 600); probe(x, "same-again")
      })
      later_buttons(x, "same")
      step("right", { normalise(x, "apply", "right"); if (limpa) covariates(x, "right"); analyse(x, "right"); summarise(x, "right", TRUE) })
      # only the correlation filter (or covariates) undone, then on
      if (omic != "transcriptomics") {
        step("undo one", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo one step"); probe(x, "one-undone") })
        step("one: da", analyse(x, "one")); step("one: export", export(x, "one"))
        if (limpa) { step("one: covariates", covariates(x, "one")); step("one: da2", analyse(x, "one2")) }
        else { step("one: correlation", correlation(x, "skip", "one")); step("one: da2", analyse(x, "one2")) }
        step("one: summary", summarise(x, "one", FALSE))
      }
    },
    "audit-resave" = {
      first_run(x, "first", "skip", FALSE)
      step("save again", save_design(x, "again"))
      step("undo at floor", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo after the design was saved again"); probe(x, "undo-after-resave") })
      later_buttons(x, "resaved")
      first_run(x, "right", "skip", TRUE)
      # the design changed (one sample taken out) and saved again after the whole analysis
      step("changed design", {
        go(x, design_tab)
        run <- js(x, sprintf("(function(){var e=document.getElementById(%s);if(!e||!e.selectize){return null;}var k=Object.keys(e.selectize.options).filter(function(v){return v;});e.selectize.setValue([k[0]]);return k[0];})()", q(id("design", "builder-samples_to_remove"))))
        note("sample taken out of the design", run); settle(x)
        press(x, id("design", "builder-remove_samples"), "design: remove one sample", 120)
        save_design(x, "changed")
      })
      later_buttons(x, "changed")
      step("undo after a changed design", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo at the changed design"); probe(x, "changed-floor") })
      first_run(x, "changed2", "skip", TRUE)
      step("save again, undone", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo 1"); save_design(x, "third"); qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo at the new floor"); probe(x, "floor3") })
    },
    "audit-reimport" = {
      kind <- strsplit(argument, "-", fixed = TRUE)[[1L]][[1L]]
      first_run(x, "first")
      report_link(x, "first"); boxes(x, "first"); tree(x, "first")
      step("second import", second_import(x, kind)); probe(x, "after-import")
      tree(x, "after-import"); report_link(x, "after"); boxes(x, "after-import")
      step("load old export", if (grepl("load", argument)) { load_session(x, "loaded"); analyse(x, "loaded") })
      later_buttons(x, "early")
      step("early normalise", { go(x, tabs$norm); press(x, id("norm", "run_normalization"), "early normalise", 300); probe(x, "early-normalise") })
      step("design", stages$design(x)); probe(x, "design-again"); boxes(x, "design-again")
      first_run(x, "redo"); report_link(x, "redo"); boxes(x, "redo"); tree(x, "redo")
      step("tables", { go(x, tabs$da); set <- js(x, "(function(){var t=document.querySelector('[id$=\"da_results_table\"]');var p=t&&t.closest('.tab-pane');if(!p){return null;}var a=document.querySelector('a[data-value=\"'+p.getAttribute('data-value')+'\"][data-toggle=tab],a[data-value=\"'+p.getAttribute('data-value')+'\"]');if(a){a.click();}return p.getAttribute('data-value');})()"); note("results table tab", set); settle(x, 90, 4000); shot(x, "redo-table", "the results table after the second analysis"); go(x, design_tab); settle(x, 60); shot(x, "redo-design", "the design tab after the second analysis") })
    },
    "audit-load" = {
      first_run(x, "first", "skip", FALSE)
      if (grepl("undo", argument)) step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo", 6L) })
      else step("second import", { second_import(x, "same"); probe(x, "after-import") })
      step("load the earlier export", load_session(x, "loaded"))
      step("analyse", analyse(x, "loaded"))
    },
    "audit-managed" = {
      first_run(x, "first", "apply", FALSE)
      step("stricter", stricter(x, "stricter"))
      later_buttons(x, "stale")
      step("right", { normalise(x, "apply", "right"); if (limpa) covariates(x, "right"); analyse(x, "right"); summarise(x, "right", TRUE) })
      step("second import", second_import(x, "same")); probe(x, "after-import")
      step("design", stages$design(x)); first_run(x, "redo", "apply", FALSE)
    },
    "audit-old" = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      if (grepl("undone", argument)) {
        step("undo everything", undo_everything(x))
        step("normalise floor", normalise(x, "skip", "floor"))
        if (limpa) step("covariates", covariates(x, "floor"))
      } else {
        step("stricter", stricter(x, "stricter"))
        if (limpa) step("covariates", covariates(x, "old")) else step("correlation", correlation(x, "skip", "old"))
      }
      step("export", export(x, "old")); step("da", analyse(x, "old")); step("summary", summarise(x, "old", FALSE))
      tree(x, "old"); stop_app(x)
      app_tree <<- package
      step("new version", { start(x); reopen_project(x); probe(x, "reopened") })
      step("load", load_session(x, "new")); shot(x, "new-loaded", "loaded in the new version"); note("alerts", visible_alerts(x))
      step("da", analyse(x, "new")); step("enrichment", enrich(x, "new")); step("summary", summarise(x, "new", TRUE))
      step("export", export(x, "new"))
      if (limpa) step("covariates", covariates(x, "new"))
      step("normalise", normalise(x, "apply", "repair")); if (limpa) step("covariates", covariates(x, "repair"))
      step("da", analyse(x, "repair")); step("summary", summarise(x, "repair", FALSE))
      step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), NULL, "new-undo", 20L) })
    },
    stop("unknown case"))
}

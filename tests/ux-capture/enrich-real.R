# Real enrichment runs for the UX audit (test tooling only): made-up values on public protein names, the app's own
# kernels. The app is in test mode until the differential analysis is done (file uploads need it); then the flag file
# below switches test mode off, so the enrichment tab, the background run and the report act as shipped.

uxEnrId <- function(input) h$e2e_input_id("proteomics", "enrich", input)
uxJ <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
uxAsShipped <- function(on) if (on) file.create(Sys.getenv("UX_AS_SHIPPED_FLAG")) else unlink(Sys.getenv("UX_AS_SHIPPED_FLAG"))

uxHost <- function(blocked) {
  if (blocked) system("echo '127.0.0.1 biit.cs.ut.ee' | sudo tee -a /etc/hosts > /dev/null") else
    system("sudo sed -i '/biit.cs.ut.ee/d' /etc/hosts")
  uxProgress("g:Profiler host blocked: %s; resolves to %s", blocked, paste(system("getent hosts biit.cs.ut.ee", intern = TRUE), collapse = " "))
}

uxEnrDesign <- function(lane) function(x) {
  d <- x$driver; timeout <- uxTimeout
  design <- h$e2e_read_lane_design(lane); groups <- unique(design$group)
  builder <- function(input) h$e2e_input_id("proteomics", "design", paste0("builder-", input))
  h$e2e_switch_workflow_tab(d, "proteomics", "design_matrix")
  h$e2e_wait_for_selector(d, "prot-tab-design", timeout = timeout)
  h$e2e_set_input_and_idle(d, builder("main_tabs"), "Factors", timeout = timeout)
  for (group in groups) {
    h$e2e_set_input_and_idle(d, builder("new_factor"), group, timeout = timeout)
    h$e2e_click_input_id(d, builder("add_factor"), timeout = timeout)
  }
  h$e2e_set_input_and_idle(d, builder("main_tabs"), "Assign Metadata", timeout = timeout)
  runs <- h$e2e_selectize_option_values(d, builder("selected_runs"), timeout = timeout)
  for (group in groups) {
    h$e2e_set_selectize_values(d, builder("selected_runs"), h$e2e_match_available_values(design$sample[design$group == group], runs), timeout = timeout)
    h$e2e_wait_for_input_id(d, builder("replicate_start"), timeout = timeout)
    h$e2e_set_selectize_values(d, builder("factor1_select"), group, timeout = timeout, multiple = FALSE)
    h$e2e_click_input_id(d, builder("assign_metadata"), timeout = timeout)
  }
  h$e2e_set_input_and_idle(d, builder("main_tabs"), "Contrasts", timeout = timeout)
  for (contrast in unlist(lane$expected_contrasts)) {
    parts <- strsplit(contrast, "_vs_", fixed = TRUE)[[1L]]
    choices <- h$e2e_selectize_option_values(d, builder("contrast_group1"), timeout = timeout)
    h$e2e_set_selectize_values(d, builder("contrast_group1"), h$e2e_match_available_values(parts[[1L]], choices), timeout = timeout, multiple = FALSE)
    h$e2e_set_selectize_values(d, builder("contrast_group2"), h$e2e_match_available_values(parts[[2L]], choices), timeout = timeout, multiple = FALSE)
    h$e2e_click_input_id(d, builder("add_contrast"), timeout = timeout)
  }
  uxShot(d, "design_contrasts", "the comparisons added", force = TRUE)
  uxPress(x, builder("save_results"), "save the design (UniProt is asked for the annotation)", minutes = 15)
  h$e2e_wait_for_step_status(d, "proteomics", "design_matrix", "complete", timeout = 900000L)
}

uxClickId <- function(d, id) isTRUE(d$get_js(sprintf("(function(){var e=document.getElementById(%s);if(!e||e.disabled){return false;}e.click();return true;})()", uxJ(id))))

uxView <- function(d, name) {
  tryCatch({
    shot <- d$get_chromote_session()$Page$captureScreenshot(format = "png", timeout_ = 30)
    writeBin(jsonlite::base64_dec(shot$data), file.path(.ux$dir, paste0(name, "@view.png")))
  }, error = function(e) uxProgress("view %s failed: %s", name, conditionMessage(e)))
}

# A 1440 x `height` piece of the page at normal size, starting just above the element.
uxPiece <- function(d, element, name, height = 900) {
  tryCatch({
    top <- d$get_js(sprintf("(function(){var e=%s;if(!e){return null;}return e.getBoundingClientRect().top+window.scrollY;})()", element))
    if (is.null(top)) { uxProgress("piece %s: element not found", name); return(invisible()) }
    shot <- d$get_chromote_session()$Page$captureScreenshot(format = "png", captureBeyondViewport = TRUE,
      clip = list(x = 0, y = max(0, as.numeric(top) - 20), width = 1440, height = height, scale = 1), timeout_ = 60)
    writeBin(jsonlite::base64_dec(shot$data), file.path(.ux$dir, paste0(name, ".png")))
  }, error = function(e) uxProgress("piece %s failed: %s", name, conditionMessage(e)))
}

uxNotes <- function(d) unlist(tryCatch(d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.className.replace(/shiny-notification/g,'').trim()+' | '+(n.innerText||'').replace(/\\s+/g,' ').trim();})"), error = function(e) NULL))

# Press a button and follow the notifications, the status box and the button until the page is quiet.
uxPress <- function(x, id, did, minutes = 15, name = NULL, follow = NULL, cancel_after = NULL) {
  d <- x$driver
  file <- file.path(.ux$dir, "timeline.tsv")
  t0 <- Sys.time()
  note <- function(kind, text) cat(sprintf("%.1f\t%s\t%s\t%s\n", as.numeric(difftime(Sys.time(), t0, units = "secs")), name %||% did, kind, gsub("[\t\n]+", " / ", text)), file = file, append = TRUE)
  note("pressed", did)
  if (!uxClickId(d, id)) { note("not pressed", "the button is missing or disabled"); uxProgress("could not press %s", id); return(FALSE) }
  uxProgress("pressed: %s", did)
  known <- character(); status_before <- ""; quiet <- 0L; pictures <- 0L; cancelled <- FALSE
  probe <- sprintf("JSON.stringify((function(){var b=document.getElementById(%s),s=document.getElementById(%s);var root=document.documentElement;return {disabled:!!(b&&b.disabled),busy:root.classList.contains('shiny-busy'),status:s?s.innerText:'',working:/Running the enrichment|Running enrichment/.test(document.getElementById('shiny-notification-panel')?document.getElementById('shiny-notification-panel').innerText:'')};})())",
    uxJ(id), uxJ(follow %||% ""))
  repeat {
    Sys.sleep(0.6)
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    state <- tryCatch(jsonlite::fromJSON(d$get_js(probe, timeout = 20000)), error = function(e) NULL)
    if (is.null(state)) { note("no answer", "the page did not answer for 20 s"); if (elapsed > minutes * 60) break; next }
    notes <- uxNotes(d)
    new <- setdiff(notes, known)
    if (length(new)) {
      for (text in new) note("notice", text)
      if (!is.null(name) && pictures < 8L) { pictures <- pictures + 1L; Sys.sleep(0.4); uxView(d, sprintf("%s_notice%d", name, pictures)) }
    }
    for (text in setdiff(known, notes)) note("notice gone", substr(text, 1, 120))
    known <- notes
    if (!identical(state$status, status_before)) { note("status", state$status); status_before <- state$status }
    if (!is.null(cancel_after) && !cancelled && elapsed >= cancel_after) {
      cancelled <- TRUE
      note("cancel", paste("pressed Cancel:", uxClickId(d, uxEnrId("enrichment_cancel"))))
    }
    quiet <- if (state$disabled || state$busy || state$working) 0L else quiet + 1L
    if (quiet >= 5L && elapsed > 5) break
    if (elapsed > minutes * 60) { note("time limit", sprintf("still going after %d minutes", minutes)); uxProgress("time limit: %s", did); break }
  }
  note("quiet", "")
  uxProgress("finished: %s (%.0f s)", did, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  TRUE
}

uxEnrRun <- function(x, name, did, ...) uxPress(x, uxEnrId("run_enrichment_analysis"), did, minutes = 12, name = name, follow = uxEnrId("enrichment_status"), ...)

uxEnrSet <- function(x, ...) {
  values <- list(...)
  for (input in names(values)) h$e2e_set_input(x$driver, uxEnrId(input), values[[input]], wait = FALSE)
  uxIdle(x$driver, duration = 1500, timeout = 60000L)
}

uxZip <- function(x, name) {
  target <- file.path(.ux$dir, "downloads", name)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  said <- tryCatch({
    path <- x$driver$get_download(uxEnrId("download_enrichment_results"))
    members <- utils::unzip(path, exdir = target)
    c(paste("file name:", basename(path)), paste("members:", paste(basename(members), file.size(members), collapse = "; ")))
  }, error = function(e) paste("the download failed:", conditionMessage(e)))
  writeLines(said, file.path(target, "_download.txt"))
}

uxTexts <- function(d, name) {
  out <- function(id) paste(unlist(tryCatch(d$get_js(sprintf("(function(){var e=document.getElementById(%s);return e?e.innerText:'(absent)';})()", uxJ(uxEnrId(id)))), error = function(e) "(no answer)")), collapse = "\n")
  plot <- function(id) paste(unlist(tryCatch(d$get_js(sprintf("(function(){var e=document.getElementById(%s);if(!e){return ['(absent)'];}var p=e.querySelector('.js-plotly-plot')||e;return ['points: '+e.querySelectorAll('.point').length].concat(Array.from(e.querySelectorAll('svg text')).map(function(t){return t.textContent;}));})()", uxJ(uxEnrId(id)))), error = function(e) "(no answer)")), collapse = " | ")
  heads <- function(id) paste(unlist(tryCatch(d$get_js(sprintf("(function(){var e=document.getElementById(%s);if(!e){return [];}var q=e.querySelectorAll('.dataTables_scrollHead th');if(!q.length){q=e.querySelectorAll('thead th');}var w=e.getBoundingClientRect();return Array.from(q).map(function(t){var r=t.getBoundingClientRect();return t.innerText+' ['+(r.left>=w.left&&r.right<=w.right+1?'on screen':'off')+']';});})()", uxJ(uxEnrId(id)))), error = function(e) character())), collapse = " | ")
  value <- function(id) paste(unlist(tryCatch(d$get_js(sprintf("(function(){var e=document.getElementById(%s);return e?String(e.value):'(absent)';})()", uxJ(uxEnrId(id)))), error = function(e) "(no answer)")), collapse = "")
  parts <- c("== inputs", paste(c("selected_contrast", "up_cutoff", "down_cutoff", "q_cutoff", "organism_taxid", "significance_rule", "correction_method"), vapply(c("selected_contrast", "up_cutoff", "down_cutoff", "q_cutoff", "organism_taxid", "significance_rule", "correction_method"), value, ""), sep = ": "),
    "== method box", out("analysis_method_display"), "== status", out("enrichment_status"),
    "== g:Profiler summary", out("gprofiler_summary_stats"), "== clusterProfiler summary", out("clusterprofiler_summary_stats"),
    "== g:Profiler plot texts", plot("gprofiler_plot"), "== clusterProfiler plot texts", plot("clusterprofiler_plot"),
    "== g:Profiler table columns", heads("gprofiler_results_table"), "== clusterProfiler table columns", heads("clusterprofiler_results_table"),
    "== g:Profiler table", out("gprofiler_results_table"), "== clusterProfiler table", out("clusterprofiler_results_table"),
    "== notices on screen", uxNotes(d))
  writeLines(parts, file.path(.ux$dir, paste0(name, ".txt")), useBytes = TRUE)
}

# One state of the enrichment tab: the whole page, the plot and the table at normal size, every text, the download.
uxEnrShot <- function(x, name, did, tab = NULL, zip = FALSE) {
  d <- x$driver
  if (!is.null(tab)) uxEnrSet(x, enrichment_method_tabs = tab)
  uxIdle(d, duration = 2500, timeout = 120000L)
  tab <- d$get_js(sprintf("(function(){var a=document.querySelector('#%s li.active a');return a?a.getAttribute('data-value'):null;})()", gsub("([^A-Za-z0-9_-])", "\\\\\\1", uxEnrId("enrichment_method_tabs"))))
  uxShot(d, name, did, force = TRUE)
  prefix <- if (identical(tab, "clusterprofiler")) "clusterprofiler" else "gprofiler"
  uxPiece(d, sprintf("document.getElementById(%s)", uxJ(uxEnrId(paste0(prefix, "_plot")))), paste0(name, "_plot"), 620)
  uxPiece(d, sprintf("document.getElementById(%s)", uxJ(uxEnrId(paste0(prefix, "_results_table")))), paste0(name, "_table"), 900)
  uxPiece(d, sprintf("document.getElementById(%s)", uxJ(uxEnrId("enrichment_status"))), paste0(name, "_status"), 620)
  uxTexts(d, name)
  if (zip) uxZip(x, name)
}

uxEnrAll <- function(x, name, did, contrasts, tab, zip = TRUE) for (contrast in contrasts) {
  uxEnrSet(x, selected_contrast = contrast)
  uxEnrShot(x, paste0(name, "_", contrast), paste(did, "comparison", contrast), tab = tab, zip = zip)
}

uxEnrTab <- function(x) {
  h$e2e_switch_workflow_tab(x$driver, "proteomics", "enrichment_analysis", timeout = uxTimeout)
  uxIdle(x$driver, duration = 2000, timeout = 60000L)
}

# What the run left in the project: the pathway folder and the publication folder, without the interactive pages.
uxKeep <- function(x, name) {
  base <- h$e2e_project_base_dir(x$project_root, x$label)
  for (part in c("results/proteomics/pathway_enrichment", "results_summary/proteomics", "scripts/proteomics/study_parameters.txt")) {
    files <- if (dir.exists(file.path(base, part))) list.files(file.path(base, part), recursive = TRUE) else if (file.exists(file.path(base, part))) "" else character()
    keep <- files[!grepl("[.](html|pdf|rds|parquet)$", files, ignore.case = TRUE)]
    keep <- keep[grepl("nrich|athway|study_param|record|docx|args", paste0(part, keep), ignore.case = TRUE)]
    for (file in keep) {
      to <- if (nzchar(file)) file.path(.ux$dir, "project", name, part, file) else file.path(.ux$dir, "project", name, part)
      dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
      file.copy(if (nzchar(file)) file.path(base, part, file) else file.path(base, part), to)
    }
    writeLines(files, file.path(.ux$dir, paste0("project-", name, "-", gsub("/", "_", part), "-files.txt")))
  }
  books <- list.files(file.path(.ux$dir, "project", name), pattern = "nrich.*[.]xlsx$", recursive = TRUE, full.names = TRUE)
  for (book in books) for (sheet in openxlsx::getSheetNames(book)) tryCatch({
    table <- openxlsx::read.xlsx(book, sheet = sheet)
    utils::write.table(utils::head(table, 3000), paste0(book, "-", gsub("[^A-Za-z0-9]+", "_", sheet), ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }, error = function(e) uxProgress("sheet %s: %s", sheet, conditionMessage(e)))
}

uxEnrReport <- function(name) function(x) {
  d <- x$driver
  sid <- function(input) h$e2e_input_id("proteomics", "summary", input)
  h$e2e_switch_workflow_tab(d, "proteomics", "session_summary", timeout = uxTimeout)
  uxIdle(d, duration = 2000, timeout = 60000L)
  h$e2e_set_input(d, sid("experiment_label"), x$label, wait = FALSE)
  h$e2e_set_input(d, sid("description"), "Made-up values on public protein names", wait = FALSE)
  uxIdle(d, duration = 1000)
  press <- function(testid, did) {
    id <- d$get_js(sprintf("(function(){var e=document.querySelector('[data-testid=\"%s\"]');if(!e){return null;}return e.id||(e.querySelector('button,a')||{}).id||null;})()", testid))
    uxPress(x, id %||% testid, did, minutes = 15, name = paste0(name, "_", testid))
    uxShot(d, paste0(name, "_", testid), did, force = TRUE)
  }
  press("prot-summary-save-args", "Save Parameters")
  press("prot-summary-copy-publication", "Copy to Publication Directory")
  press("prot-summary-generate-report", "Generate Report")
  said <- tryCatch({
    path <- d$get_download(sid("download_report"))
    file.copy(path, file.path(.ux$dir, paste0("report_", name, ".docx")), overwrite = TRUE)
    paste("report:", basename(path), file.size(path))
  }, error = function(e) paste("report download failed:", conditionMessage(e)))
  uxProgress("%s", said)
  uxKeep(x, name)
}

uxEnrReopen <- function(x) {
  uxAsShipped(FALSE)
  uxRestart(x)
  d <- x$driver
  h$e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
  for (testid in c("tile-proteomics", "btn-start-analysis")) h$e2e_click_testid(d, testid, timeout = 60000L)
  h$e2e_set_input(d, "experiment_label", x$label, timeout = 30000L)
  h$e2e_set_input(d, "project_dir", normalizePath(x$project_root), timeout = 30000L)
  h$e2e_click_testid(d, "btn-confirm-setup", timeout = 60000L)
  h$e2e_wait_for_selector(d, "btn-reuse-project", timeout = 60000L)
  h$e2e_click_testid(d, "btn-reuse-project", timeout = 120000L)
  uxIdle(d, duration = 5000, timeout = 180000L)
  uxShot(d, "reopened", "the reopened project", force = TRUE)
  uxAsShipped(TRUE)
  uxEnrTab(x)
  uxIdle(d, duration = 4000, timeout = 120000L)
}

uxEnrBase <- function(lane) {
  stages <- uxProtStages(lane)
  stages$setup <- function(x) uxStageSetup("proteomics", "prot-tab-setup")(x)   # no UniProt cache: the service is asked
  stages$design <- uxEnrDesign(lane)
  da <- stages$da
  stages$da <- function(x) {
    # shinytest2 stops waiting for a quiet page after 30 s; the analysis itself goes on (three comparisons took longer)
    tryCatch(da(x), error = function(e) {
      if (!grepl("to be stable", conditionMessage(e), fixed = TRUE)) stop(e)
      uxProgress("the quiet wait ended early (%s); waiting for the step to be complete", conditionMessage(e))
      Sys.sleep(20)
      h$e2e_wait_for_step_status(x$driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
    })
    uxIdle(x$driver, duration = 4000, timeout = 180000L)
    .ux$active <- TRUE
    .ux$deadline <- 0   # only the captures asked for here
    uxShot(x$driver, "da_done", "the differential analysis", force = TRUE)
    uxAsShipped(TRUE)
  }
  stages[c("setup", "import", "design", "qc", "norm", "da")]
}

uxEnrLane <- function(species, contrasts) list(lane_id = paste0("real_", species), omic_type = "proteomics", workflow_type = "LFQ",
  import_tool = "maxquant", use_limpa = FALSE, fixture_dir = file.path("..", "..", "ux-capture", "enrich-real", species),
  seed_file = "proteinGroups.txt", fasta_file = "proteins.fasta", expected_contrasts = as.list(contrasts), report_template = "LFQ_report.rmd")

# A stage that fails is written down and the next one still runs.
uxGoOn <- function(stages) Map(function(stage, name) { force(stage); force(name); function(x) tryCatch(stage(x), error = function(e) {
  finding("journey", name, conditionMessage(e))
  uxShot(x$driver, paste0("failed_", name), conditionMessage(e), "failure", force = TRUE)
}) }, stages, names(stages))

uxRealHumanStages <- function() {
  contrasts <- c("KO_vs_WT", "DRUG_vs_WT", "SHAM_vs_WT")
  c(uxEnrBase(uxEnrLane("human", contrasts)), uxGoOn(list(
    unreachable_first = function(x) {
      uxEnrTab(x)
      uxEnrShot(x, "h01_before", "the enrichment tab before a run")
      uxHost(TRUE)
      on.exit(uxHost(FALSE))
      uxEnrRun(x, "h02_unreachable", "Run with the g:Profiler address blocked, no earlier result")
      uxEnrShot(x, "h02_unreachable_after", "after the failed run")
      Sys.sleep(12)
      uxEnrShot(x, "h02_unreachable_later", "12 s later")
    },
    gprofiler = function(x) {
      uxEnrRun(x, "h03_run", "Run with g:Profiler")
      uxEnrAll(x, "h04", "g:Profiler results,", contrasts, "gprofiler2")
      uxEnrSet(x, selected_contrast = contrasts[[1L]])
      for (direction in c("up", "down")) {
        uxEnrSet(x, gprofiler_direction_filter = direction)
        uxEnrShot(x, paste0("h05_", direction), paste("direction", direction))
      }
      uxEnrSet(x, gprofiler_direction_filter = "all")
      uxEnrShot(x, "h06_other_tab", "the clusterProfiler tab after a g:Profiler run", tab = "clusterprofiler")
      uxKeep(x, "h_gprofiler")
    },
    edit_organism = function(x) {
      uxEnrSet(x, enrichment_method_tabs = "gprofiler2")
      for (value in c("999999", "10090", "abc", "", "9606")) {
        uxEnrSet(x, organism_taxid = value)
        uxEnrShot(x, paste0("h07_box_", if (nzchar(value)) value else "blank"), paste0("typed '", value, "' in the organism box, Run not pressed"), zip = TRUE)
      }
    },
    report = uxEnrReport("human_gprofiler"),
    unreachable_again = function(x) {
      uxEnrTab(x)
      uxEnrSet(x, up_cutoff = 1, down_cutoff = 1, selected_contrast = contrasts[[1L]])
      uxHost(TRUE)
      on.exit(uxHost(FALSE))
      uxEnrRun(x, "h08_unreachable_again", "Run with new cutoffs and the g:Profiler address blocked, an earlier result on the page")
      Sys.sleep(12)
      uxEnrShot(x, "h08_unreachable_again_later", "12 s after the failed run", zip = TRUE)
    },
    reopen = function(x) {
      uxEnrReopen(x)
      uxEnrSet(x, selected_contrast = contrasts[[1L]])
      uxEnrShot(x, "h09_reopened", "the enrichment tab of the reopened project", zip = TRUE)
    },
    way_back = function(x) {
      d <- x$driver
      button <- function(label) d$get_js(sprintf("(function(){var b=Array.from(document.querySelectorAll('button,a.btn')).filter(function(e){return e.offsetParent&&(e.innerText||'').trim()===%s;})[0];if(!b){return 'absent';}var off=b.disabled||b.classList.contains('disabled');b.click();return off?'disabled':'pressed';})()", uxJ(label)))
      look <- function(name) {
        state <- d$get_js(sprintf("JSON.stringify(['run_enrichment_analysis','download_enrichment_results'].map(function(n){var e=document.getElementById(%s.replace('NAME',n));return [n,!e?'absent':(e.offsetParent?'shown':'hidden'),!!(e&&(e.disabled||e.classList.contains('disabled')||e.getAttribute('disabled')!==null))];}))", uxJ(uxEnrId("NAME"))))
        writeLines(c(state, uxNotes(d), d$get_js(sprintf("(document.getElementById(%s)||{}).innerText||''", uxJ(uxEnrId("enrichment_status"))))), file.path(.ux$dir, paste0(name, "_buttons.txt")))
      }
      look("w01_reopened")
      h$e2e_switch_workflow_tab(d, "proteomics", "differential_expression", timeout = uxTimeout)
      uxIdle(d, duration = 3000, timeout = 120000L)
      uxShot(d, "w02_da_tab", "the differential analysis tab of the reopened project", force = TRUE)
      uxProgress("Load Filtered Session: %s", button("Load Filtered Session"))
      uxIdle(d, duration = 8000, timeout = 300000L)
      uxShot(d, "w03_loaded", "after Load Filtered Session", force = TRUE)
      writeLines(c(uxNotes(d), d$get_js("document.body.innerText")), file.path(.ux$dir, "w03_loaded.txt"))
      uxEnrTab(x)
      uxIdle(d, duration = 5000, timeout = 120000L)
      uxEnrShot(x, "w04_enrich_after_load", "the enrichment tab after Load Filtered Session")
      look("w04_enrich_after_load")
      h$e2e_switch_workflow_tab(d, "proteomics", "differential_expression", timeout = uxTimeout)
      uxIdle(d, duration = 3000, timeout = 120000L)
      uxProgress("Run DA Analysis: %s", button("Run DA Analysis"))
      Sys.sleep(20)
      h$e2e_wait_for_step_status(d, "proteomics", "differential_expression", "complete", timeout = 900000L)
      uxIdle(d, duration = 5000, timeout = 300000L)
      uxShot(d, "w05_da_again", "the differential analysis run again", force = TRUE)
      uxEnrTab(x)
      uxEnrSet(x, selected_contrast = contrasts[[1L]])
      look("w06_ready")
      uxEnrRun(x, "w07_run", "Run in the reopened project after Load Filtered Session and the differential analysis")
      uxEnrShot(x, "w07_run_shot", "the result in the reopened project", zip = TRUE)
      look("w07_run")
    })))
}

uxRealYeastStages <- function() {
  contrasts <- c("HEAT_vs_WT", "DRUG_vs_WT")
  c(uxEnrBase(uxEnrLane("yeast", contrasts)), uxGoOn(list(
    clusterprofiler = function(x) {
      uxEnrTab(x)
      uxEnrShot(x, "y01_before", "the enrichment tab before a run")
      uxEnrRun(x, "y02_cancel", "Run, then Cancel after 2 s", cancel_after = 2)
      uxEnrShot(x, "y02_cancelled", "after Cancel")
      uxEnrRun(x, "y03_run", "Run as the page came (taxon from the FASTA file)")
      uxEnrAll(x, "y04", "clusterProfiler results,", contrasts, "clusterprofiler")
      uxEnrSet(x, selected_contrast = contrasts[[1L]])
      for (direction in c("up", "down")) {
        uxEnrSet(x, clusterprofiler_direction_filter = direction)
        uxEnrShot(x, paste0("y05_", direction), paste("direction", direction))
      }
      uxEnrSet(x, clusterprofiler_direction_filter = "all")
      uxKeep(x, "y_clusterprofiler")
    },
    report = uxEnrReport("yeast_clusterprofiler"),
    qvalue = function(x) {
      uxEnrTab(x)
      uxEnrSet(x, significance_rule = "qvalue", up_cutoff = 0, down_cutoff = 0)
      uxEnrRun(x, "y05q_run", "Run with the q-value rule")
      uxEnrAll(x, "y05q", "q-value rule,", contrasts, "clusterprofiler")
      uxKeep(x, "y_qvalue")
    },
    qvalue_report = uxEnrReport("yeast_qvalue"),
    default_rule = function(x) {
      uxEnrTab(x)
      uxEnrSet(x, significance_rule = "bh_whole_family")
    },
    negative = function(x) {
      uxEnrTab(x)
      uxEnrSet(x, down_cutoff = -1)
      uxEnrRun(x, "y06_negative", "Run with -1 in the down cutoff")
      uxEnrAll(x, "y07_negative", "down cutoff -1,", contrasts, "clusterprofiler")
      uxKeep(x, "y_negative")
    },
    negative_report = uxEnrReport("yeast_negative"),
    nothing_passes = function(x) {
      uxEnrTab(x)
      uxEnrSet(x, up_cutoff = 5, down_cutoff = 5)
      uxEnrRun(x, "y08_nothing", "Run with cutoffs of 5, no protein passes")
      uxEnrAll(x, "y08_nothing", "cutoffs of 5,", contrasts[1L], "clusterprofiler")
      uxKeep(x, "y_nothing")
    },
    unknown_organism = function(x) {
      uxEnrSet(x, up_cutoff = 0, down_cutoff = 0, organism_taxid = "999999")
      uxEnrRun(x, "y09_unknown", "Run with taxon 999999")
      uxEnrAll(x, "y09_unknown", "taxon 999999,", contrasts[1L], "clusterprofiler")
    },
    species_number = function(x) {
      uxEnrSet(x, organism_taxid = "4932")
      uxEnrRun(x, "y10_4932", "Run with the species number 4932")
      uxEnrAll(x, "y10_4932", "taxon 4932,", contrasts, "gprofiler2")
      uxKeep(x, "y_4932")
    },
    reopen = function(x) {
      uxEnrReopen(x)
      uxEnrSet(x, selected_contrast = contrasts[[1L]])
      uxEnrShot(x, "y11_reopened", "the enrichment tab of the reopened project", zip = TRUE)
      uxEnrShot(x, "y11_reopened_gprofiler_tab", "its g:Profiler tab", tab = "gprofiler2")
    })))
}
# ---- AUDIT (branch audit-enrich-b-1224 only) -------------------------------------------------------------------------
auNote <- function(...) cat(paste0(...), "\n", file = file.path(.ux$dir, "audit.txt"), append = TRUE, sep = "")
auBase <- function(x) h$e2e_project_base_dir(x$project_root, x$label)
auDir <- function(x) file.path(auBase(x), "results", "proteomics", "pathway_enrichment")
auList <- function(x, name) { files <- list.files(dirname(auDir(x)), "enrichment", recursive = TRUE); files <- grep("^pathway", files, value = TRUE)
  auNote("## FILES ", name, "\n", paste(files, tools::md5sum(file.path(dirname(auDir(x)), files)), collapse = "\n")) }
auRun <- function(x, name, did, ..., contrast = NULL) { if (...length()) uxEnrSet(x, ...); uxEnrRun(x, name, did); if (!is.null(contrast)) uxEnrSet(x, selected_contrast = contrast)
  uxTexts(x$driver, name); uxZip(x, name); uxView(x$driver, name); auList(x, name) }
auLook <- function(x, name) { d <- x$driver; uxIdle(d, duration = 2500, timeout = 120000L)
  st <- d$get_js(sprintf("(function(){var e=document.getElementById(%s);return !e?'absent':((e.offsetParent?'shown ':'hidden ')+((e.disabled||e.classList.contains('disabled')||e.getAttribute('disabled')!==null)?'OFF':'on'));})()", uxJ(uxEnrId("run_enrichment_analysis"))))
  auNote("## LOOK ", name, " | Run: ", st, " | contrast: ", d$get_js(sprintf("String((document.getElementById(%s)||{}).value)", uxJ(uxEnrId("selected_contrast")))), "\n", gsub("\n+", " / ", d$get_js(sprintf("(document.getElementById(%s)||{}).innerText||''", uxJ(uxEnrId("enrichment_status"))))), "\nnotes: ", paste(uxNotes(d), collapse = " || ")) ; uxView(d, name) }
auDaTab <- function(x) { h$e2e_switch_workflow_tab(x$driver, "proteomics", "differential_expression", timeout = uxTimeout); uxIdle(x$driver, duration = 3000, timeout = 120000L) }
auPress <- function(x, label) { r <- x$driver$get_js(sprintf("(function(){var b=Array.from(document.querySelectorAll('button,a.btn')).filter(function(e){return e.offsetParent&&(e.innerText||'').trim()===%s;})[0];if(!b){return 'absent';}var off=b.disabled||b.classList.contains('disabled');b.click();return off?'disabled':'pressed';})()", uxJ(label)))
  Sys.sleep(3); auNote("press ", label, ": ", r, " | ", paste(uxNotes(x$driver), collapse = " || ")); uxIdle(x$driver, duration = 8000, timeout = 300000L); auNote("after ", label, ": ", paste(uxNotes(x$driver), collapse = " || "), " | da_status: ", gsub("\n+", " / ", x$driver$get_js(sprintf("(document.getElementById(%s)||{}).innerText||''", uxJ(h$e2e_input_id("proteomics", "da", "da_status")))))) }
auDaAgain <- function(x) { uxAsShipped(FALSE); tryCatch(h$e2e_run_prot_da(x$driver, timeout = uxTimeout), error = function(e) auNote("DA wait: ", conditionMessage(e))); Sys.sleep(25); uxAsShipped(TRUE) }
uxAuditC <- function() { mode <- file.path(tempdir(), "gp-mode"); say <- function(m) { writeLines(m, mode); auNote("### service mode ", m) }
  one <- function(m) function(x) { say(m); auRun(x, paste0("m_", m), paste("service answers:", m)); auLook(x, paste0("m_", m)) }
  s <- uxEnrBase(uxEnrLane("human", c("KO_vs_WT", "DRUG_vs_WT", "SHAM_vs_WT")))
  c(s[c("setup", "import")], uxGoOn(list(n0 = function(x) { .ux$active <- TRUE; .ux$deadline <- 0; uxEnrTab(x); auLook(x, "n0_after_import") })), s[c("design", "qc")], s["norm"], uxGoOn(list(
    n1 = function(x) { uxAsShipped(TRUE); uxEnrTab(x); auLook(x, "n1_normalised_no_da"); uxZip(x, "n1") },
    n2 = function(x) { auDaTab(x); auPress(x, "Load Filtered Session"); uxView(x$driver, "n2_loaded"); uxEnrTab(x); auLook(x, "n2_after_load_same_session") },
    n3 = function(x) { uxAsShipped(FALSE) })), s["da"], uxGoOn(list(
    d1 = function(x) { uxEnrTab(x); auLook(x, "d1_after_da"); for (t in c("normalization", "quality_control", "session_summary")) { h$e2e_switch_workflow_tab(x$driver, "proteomics", t, timeout = uxTimeout); uxIdle(x$driver, duration = 1500, timeout = 60000L) }; uxEnrTab(x); auLook(x, "d1_after_switching") },
    start = function(x) { say("503"); system(sprintf("sudo nohup python3 tests/ux-capture/audit-gp-server.py %s %s > /dev/null 2>&1 &", mode, file.path(.ux$dir, "gp-server.log"))); uxHost(TRUE); Sys.sleep(3); uxEnrSet(x, selected_contrast = "KO_vs_WT") },
    m503 = one("503"), gost503 = one("gost503"), both = one("both"), null = one("null"), gost = one("gost"), second = one("second"), empty = one("empty"),
    real = function(x) { uxHost(FALSE); Sys.sleep(65); auRun(x, "r1_real", "the real service"); auLook(x, "r1_real") },
    both2 = function(x) { say("both"); uxHost(TRUE); Sys.sleep(5); auRun(x, "r2_both_after_real", "outage with a good result on the page"); auLook(x, "r2_both_after_real"); uxHost(FALSE); Sys.sleep(65) },
    cancel = function(x) { uxEnrRun(x, "r3_cancel", "Run, then Cancel", cancel_after = 2); auLook(x, "r3_after_cancel") },
    da2 = function(x) { auDaAgain(x); uxEnrTab(x); auLook(x, "r4_after_second_da"); auRun(x, "r4_run", "Run after the second differential analysis"); auLook(x, "r4_run") },
    norm2 = function(x) { uxAsShipped(FALSE); h$e2e_run_prot_normalization_export(x$driver, timeout = 600000L); uxAsShipped(TRUE); uxEnrTab(x); auLook(x, "r5_after_new_norm"); uxEnrRun(x, "r5_run", "Run after new normalisation"); auLook(x, "r5_run"); auDaAgain(x); uxEnrTab(x); auLook(x, "r6_after_da"); auRun(x, "r6_run", "Run after its differential analysis") },
    reopen = function(x) { uxEnrReopen(x); auLook(x, "o1_reopened"); auDaTab(x); auPress(x, "Load Filtered Session"); uxView(x$driver, "o2_loaded"); uxEnrTab(x); auLook(x, "o2_after_load"); auDaTab(x); auPress(x, "Run DA Analysis"); Sys.sleep(20); uxEnrTab(x); auLook(x, "o3_after_da"); auRun(x, "o4_run", "Run in the reopened project"); auLook(x, "o4_run") }))) }
uxRealHumanStages <- uxAuditC
# ---- AUDIT 4 (branch audit-enrich-d-1224 only): the status box step by step, DIA and DIA with limpa, service doubles ---
adN <- function(i) h$e2e_input_id("proteomics", "norm", i)
adText <- function(x, id) gsub("\n+", " / ", x$driver$get_js(sprintf("(document.getElementById(%s)||{}).innerText||''", uxJ(id))))
adBtn <- function(x, id) x$driver$get_js(sprintf("(function(){var e=document.getElementById(%s);return !e?'absent':((e.disabled||e.classList.contains('disabled')||e.getAttribute('disabled')!==null)?'OFF':'on');})()", uxJ(id)))
adState <- function(x) tryCatch(as.character(h$e2e_digest_r6_current_state(h$e2e_state_digest(x$driver), "proteomics")), error = function(e) paste("?", conditionMessage(e)))
adDaId <- function(i) h$e2e_input_id("proteomics", "da", i)
adLook <- function(x, name, notice = TRUE) { d <- x$driver; uxEnrTab(x); uxIdle(d, duration = 2500, timeout = 120000L)
  auNote("\n## ", name, " | state ", adState(x), " | enrichment Run ", adBtn(x, uxEnrId("run_enrichment_analysis")), "\nSTATUS: ", adText(x, uxEnrId("enrichment_status")))
  uxView(d, name)
  if (notice) { # the button is off: its value is sent to the server directly, to read the notice on Run
    d$run_js("document.querySelectorAll('.shiny-notification-close').forEach(function(b){b.click();});"); Sys.sleep(1)
    d$run_js(sprintf("Shiny.setInputValue(%s, Math.floor(Math.random()*1e6)+1000, {priority:'event'});", uxJ(uxEnrId("run_enrichment_analysis")))); Sys.sleep(2.5)
    auNote("NOTICE: ", paste(uxNotes(d), collapse = " || ")) }
  uxZip(x, name); files <- list.files(file.path(.ux$dir, "downloads", name), full.names = TRUE)
  auNote("DOWNLOAD: ", paste(unlist(lapply(files[grepl("[.]txt$", files)], readLines, warn = FALSE)), collapse = " / "))
  auDaTab(x); uxIdle(d, duration = 2500, timeout = 120000L)
  auNote("DA TAB: Run ", adBtn(x, adDaId("run_da_analysis")), " | ", adText(x, adDaId("da_status"))); uxView(d, paste0(name, "_da")) }
adNorm <- function(x, tab = "Correlation Filtering") { h$e2e_switch_workflow_tab(x$driver, "proteomics", "normalization", timeout = uxTimeout); if (!is.null(tab)) h$e2e_set_input_and_idle(x$driver, adN("norm_qc_tabs"), tab, timeout = uxTimeout) }
adPress <- function(x, label, state = NULL, wait = 6) { r <- x$driver$get_js(sprintf("(function(){var b=Array.from(document.querySelectorAll('button,a.btn')).filter(function(e){return e.offsetParent&&(e.innerText||'').trim()===%s;})[0];if(!b){return 'absent';}var off=b.disabled||b.classList.contains('disabled');b.click();return off?'disabled':'pressed';})()", uxJ(label)))
  Sys.sleep(wait); uxIdle(x$driver, duration = 6000, timeout = 600000L)
  if (!is.null(state)) for (i in 1:60) { if (identical(adState(x), state)) break; Sys.sleep(4) }
  uxIdle(x$driver, duration = 4000, timeout = 300000L)
  auNote("\n>> press '", label, "': ", r, " | state ", adState(x), " | notices: ", paste(uxNotes(x$driver), collapse = " || ")) }
adSet <- function(x, id, value) { h$e2e_set_input_and_idle(x$driver, adN(id), value, timeout = uxTimeout); Sys.sleep(2); auNote("\n>> set ", id, " = ", value) }
adRunNorm <- function(x) { adNorm(x, NULL); h$e2e_click_testid(x$driver, "prot-norm-run", timeout = 600000L); Sys.sleep(5); uxIdle(x$driver, duration = 10000, timeout = 600000L); auNote("\n>> Run Normalization | state ", adState(x), " | notices: ", paste(uxNotes(x$driver), collapse = " || ")) }
adDa <- function(x) { auDaTab(x); adPress(x, "Run DA Analysis"); h$e2e_click_optional_input_id(x$driver, adDaId("acknowledge_qvalue_warning"), timeout = 20000L)
  h$e2e_wait_for_step_status(x$driver, "proteomics", "differential_expression", "complete", timeout = 600000L); uxIdle(x$driver, duration = 5000, timeout = 300000L)
  auNote("DA: ", adText(x, adDaId("da_status")), " | ", paste(uxNotes(x$driver), collapse = " || ")) }
adEnrich <- function(x, name) { uxEnrTab(x); auNote("\n## ", name, " before Run | Run ", adBtn(x, uxEnrId("run_enrichment_analysis")), " | ", adText(x, uxEnrId("enrichment_status")))
  tryCatch(h$e2e_run_prot_enrichment_backend(x$driver, backend = "gprofiler2", expected_contrast = "KO_vs_WT", timeout = 600000L), error = function(e) auNote("enrichment: ", conditionMessage(e)))
  uxIdle(x$driver, duration = 3000, timeout = 60000L); auNote("ENRICHED: ", adText(x, uxEnrId("enrichment_status")), "\nnotices: ", paste(uxNotes(x$driver), collapse = " || "))
  uxTexts(x$driver, name); uxZip(x, name); uxView(x$driver, name); auList(x, name); uxKeep(x, name) }
adOff <- function(x) { system("printf '127.0.0.1 biit.cs.ut.ee\\n127.0.0.1 rest.uniprot.org\\n127.0.0.1 string-db.org\\n127.0.0.1 version-12-0.string-db.org\\n' | sudo tee -a /etc/hosts > /dev/null"); auNote("hosts: ", paste(system("getent hosts biit.cs.ut.ee rest.uniprot.org", intern = TRUE), collapse = "; ")) }
adOptions <- function(x) auNote("RUV choices: ", x$driver$get_js(sprintf("Array.from(document.querySelectorAll('#%s input')).map(function(e){return e.value+(e.checked?'*':'')+' = '+(e.closest('label')||e.parentElement).innerText.trim().slice(0,60);}).join(' ; ')", gsub("([^A-Za-z0-9_-])", "\\\\\\\\\\1", adN("ruv_design")))))
adBase <- function(lane) { s <- uxProtStages(lane); c(list(off = adOff), s["setup"], s["import"], uxGoOn(list(a0 = function(x) adLook(x, "a0_after_import"))), s[c("design", "qc")]) }
adDia <- function() c(adBase(h$read_e2e_manifest()[["prot_dia"]]), uxGoOn(list(
  a1 = function(x) { adLook(x, "a1_before_norm"); adRunNorm(x); adOptions(x); adLook(x, "a2_after_norm") },
  a3 = function(x) { adNorm(x); adSet(x, "min_pearson_correlation_threshold", 1); adPress(x, "Apply Correlation Filter", "correlation_filtered"); adLook(x, "a3_filter_at_1") },
  a4 = function(x) { adNorm(x); adPress(x, "Skip the correlation filter (keep all samples)", "correlation_filtered"); adLook(x, "a4_skipped") },
  a5 = function(x) { adDa(x); adEnrich(x, "a5_enriched") },
  a6 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "legacy"); adRunNorm(x); adLook(x, "a6_legacy_after_norm"); adNorm(x); adSet(x, "min_pearson_correlation_threshold", 0.5); adPress(x, "Apply Correlation Filter", "correlation_filtered"); adLook(x, "a7_legacy_filtered"); adDa(x); adEnrich(x, "a8_enriched") })))
adLimpa <- function() c(adBase(h$read_e2e_manifest()[["prot_dia_limpa"]]), uxGoOn(list(
  b1 = function(x) { adLook(x, "b1_before_norm"); adRunNorm(x); adOptions(x); adLook(x, "b2_after_norm") },
  b3 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "legacy"); adLook(x, "b3_legacy_chosen_before_filter"); adNorm(x); adPress(x, "Compute RUV-III Covariates"); adLook(x, "b3b_ruv_pressed_too_early") },
  b4 = function(x) { adNorm(x); adSet(x, "min_pearson_correlation_threshold", 1); adPress(x, "Apply Correlation Filter", "correlation_filtered"); adLook(x, "b4_filter_at_1"); adNorm(x); adSet(x, "min_pearson_correlation_threshold", 0.5); adPress(x, "Apply Correlation Filter", "correlation_filtered"); adLook(x, "b5_filter_at_05_after_early_press") },
  b6 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "supplied_controls"); adNorm(x); adPress(x, "Compute RUV-III Covariates"); adLook(x, "b6_ruv_failed"); adNorm(x, NULL); adSet(x, "ruv_design", "none"); adLook(x, "b7_none_chosen_not_pressed"); adNorm(x); adPress(x, "Compute RUV-III Covariates"); adLook(x, "b8_none_confirmed") },
  b9 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "legacy"); adLook(x, "b9_pending"); adNorm(x, NULL); adSet(x, "ruv_design", "none"); adLook(x, "b9b_none_no_failure"); adNorm(x, NULL); adSet(x, "ruv_design", "legacy"); adNorm(x); adPress(x, "Compute RUV-III Covariates", "ruv_covariates"); adLook(x, "b10_covariates") },
  b11 = function(x) { adDa(x); adEnrich(x, "b11_enriched") },
  b12 = function(x) { adNorm(x, NULL); h$e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(10); uxIdle(x$driver, duration = 5000, timeout = 300000L); auNote("export: ", paste(uxNotes(x$driver), collapse = " || ")); adRunNorm(x); adLook(x, "b12_norm_again_after_export", notice = FALSE) },
  b13 = function(x) { uxEnrReopen(x); adLook(x, "b13_reopened", notice = FALSE); adPress(x, "Load Filtered Session"); adLook(x, "b14_loaded", notice = FALSE); uxAsShipped(FALSE); adDa(x); adEnrich(x, "b15_enriched") })))
adRadio <- function() c(adBase(h$read_e2e_manifest()[["prot_dia_limpa"]]), uxGoOn(list(
  c1 = function(x) { adRunNorm(x); adLook(x, "c1_after_norm"); adNorm(x); adPress(x, "Skip the correlation filter (keep all samples)", "correlation_filtered"); adLook(x, "c2_skipped_ruv_pending") },
  c3 = function(x) { adNorm(x, NULL); adSet(x, "ruv_mode", "skip"); adLook(x, "c3_skip_ruv"); adDa(x); adEnrich(x, "c4_enriched") },
  c5 = function(x) { adNorm(x, NULL); h$e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(10); auNote("export: ", paste(uxNotes(x$driver), collapse = " || ")); adRunNorm(x); adLook(x, "c5_norm_again_after_export", notice = FALSE) })))

# second round: the shipped RUV choices by their real names, the empty filter followed by the DA press, and a changed QC step
adSum <- function(x) auNote("FILTER RESULTS: ", adText(x, adN("correlation_filter_summary")))
adTryDa <- function(x) { auDaTab(x); x$driver$run_js("document.querySelectorAll('.shiny-notification-close').forEach(function(b){b.click();});")
  r <- x$driver$get_js(sprintf("(function(){var e=document.getElementById(%s);if(!e||e.disabled){return 'disabled';}e.click();return 'pressed';})()", uxJ(adDaId("run_da_analysis")))); seen <- character()
  for (i in 1:40) { Sys.sleep(1); seen <- unique(c(seen, uxNotes(x$driver))) }
  auNote("\n>> Run DA Analysis: ", r, " | state ", adState(x), " | notices in 40 s: ", paste(seen, collapse = " || "), "\nDA STATUS: ", adText(x, adDaId("da_status"))); uxView(x$driver, paste0("tryda_", as.integer(Sys.time()))) }
adFilter <- function(x, at) { adNorm(x); adSet(x, "min_pearson_correlation_threshold", at); adPress(x, "Apply Correlation Filter", "correlation_filtered", wait = 15); adSum(x) }
adDia2 <- function() c(adBase(h$read_e2e_manifest()[["prot_dia"]]), uxGoOn(list(
  a1 = function(x) adRunNorm(x),
  a3 = function(x) { adFilter(x, 1); adLook(x, "e1_filter_at_1", notice = FALSE); adTryDa(x); uxEnrTab(x); adLook(x, "e1b_after_da_press", notice = FALSE) },
  a4 = function(x) { adFilter(x, 0.5); adLook(x, "e2_filter_at_05") },
  a5 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "groups_all_features"); adRunNorm(x); adLook(x, "e3_ruv_corrected"); adNorm(x); adPress(x, "Skip the correlation filter (keep all samples)", "correlation_filtered"); adLook(x, "e4_skipped"); adDa(x); adEnrich(x, "e5_enriched") })))
adLimpa2 <- function() c(adBase(h$read_e2e_manifest()[["prot_dia_limpa"]]), uxGoOn(list(
  b1 = function(x) { adRunNorm(x); adOptions(x); adLook(x, "f1_after_norm"); adFilter(x, 0.5); adLook(x, "f2_filtered_default_ruv_pending") },
  b2 = function(x) { adNorm(x, NULL); adSet(x, "ruv_design", "none"); adLook(x, "f3_none_chosen"); adNorm(x, NULL); adSet(x, "ruv_design", "groups_all_features"); adLook(x, "f4_pending_again"); adNorm(x); adPress(x, "Compute RUV-III Covariates", "ruv_covariates"); adLook(x, "f5_covariates") },
  b3 = function(x) { adDa(x); adEnrich(x, "f6_enriched") },
  b4 = function(x) { adNorm(x, NULL); h$e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(10); uxIdle(x$driver, duration = 5000, timeout = 300000L); uxEnrReopen(x); auNote("reopened"); adPress(x, "Load Filtered Session"); auDaTab(x); adPress(x, "Load Filtered Session"); uxAsShipped(FALSE); adLook(x, "f7_loaded", notice = FALSE) })))
adRadio2 <- function() c(adBase(h$read_e2e_manifest()[["prot_dia_limpa"]]), uxGoOn(list(
  c1 = function(x) { adNorm(x, NULL); adSet(x, "ruv_mode", "skip"); adRunNorm(x); adFilter(x, 1); adLook(x, "g1_filter_at_1", notice = FALSE); adTryDa(x) },
  c2 = function(x) { adFilter(x, 0.5); adLook(x, "g2_filter_at_05", notice = FALSE); adNorm(x, NULL); h$e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(12); uxIdle(x$driver, duration = 5000, timeout = 300000L) },
  c3 = function(x) { qc <- function(i) h$e2e_input_id("proteomics", "qc", i); h$e2e_switch_workflow_tab(x$driver, "proteomics", "quality_control", timeout = uxTimeout)
    h$e2e_set_input_and_idle(x$driver, qc("qc_tabs_lfq"), "Protein QC", timeout = uxTimeout); h$e2e_set_input_and_idle(x$driver, qc("protein_qc-protein_filter_tabs"), "Between-Sample Normalisation", timeout = uxTimeout)
    h$e2e_click_input_id(x$driver, qc("protein_qc-normalisation-apply_protein_normalisation"), timeout = uxTimeout); Sys.sleep(20); uxIdle(x$driver, duration = 5000, timeout = 300000L); auNote("\n>> Between-sample normalisation again | state ", adState(x), " | ", paste(uxNotes(x$driver), collapse = " || "))
    h$e2e_set_input_and_idle(x$driver, qc("protein_qc-protein_filter_tabs"), "Peptide Count Filter", timeout = uxTimeout); h$e2e_click_input_id(x$driver, qc("protein_qc-peptide_count-apply_peptide_count"), timeout = uxTimeout); Sys.sleep(20); uxIdle(x$driver, duration = 5000, timeout = 300000L); auNote("\n>> Peptide count again | state ", adState(x), " | ", paste(uxNotes(x$driver), collapse = " || "))
    adRunNorm(x); adLook(x, "g3_qc_changed_norm_run_session_saved", notice = FALSE); adPress(x, "Load Filtered Session"); adLook(x, "g4_after_load", notice = FALSE) },
  c4 = function(x) { adDa(x); adEnrich(x, "g5_enriched") })))
# ---- AUDIT 5 (branches audit-enrich-e-* only): values, record and report on the merged tree and on staging ------------
avMode <- file.path(tempdir(), "gp-mode")
avRec <- function(x, name) { base <- auBase(x); to <- file.path(.ux$dir, "saved", name); dir.create(to, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(base, "analysis_record.*[.](json|xlsx)$|study_parameters.txt$|long_annot.tsv$|enrichment_results.tsv$|athway.*[.]xlsx$|DA_proteins.*[.]xlsx$", recursive = TRUE, full.names = TRUE)
  for (f in files) file.copy(f, file.path(to, gsub("/", "__", substring(f, nchar(base) + 2L))), overwrite = TRUE)
  auNote("SAVED ", name, ": ", paste(basename(files), substr(tools::md5sum(files), 1, 10), collapse = "; ")) }
avRun <- function(x, name, ...) { uxEnrTab(x); if (...length()) uxEnrSet(x, ...); auNote("\n## ", name, " | set ", paste(names(list(...)), unlist(list(...)), sep = "=", collapse = " "), " | Run ", adBtn(x, uxEnrId("run_enrichment_analysis")))
  seen <- character(); x$driver$run_js("document.querySelectorAll('.shiny-notification-close').forEach(function(b){b.click();});"); uxEnrRun(x, name, name); seen <- uxNotes(x$driver)
  uxIdle(x$driver, duration = 3000, timeout = 60000L); auNote("STATUS: ", adText(x, uxEnrId("enrichment_status")), "\nnotices: ", paste(unique(c(seen, uxNotes(x$driver))), collapse = " || "))
  uxTexts(x$driver, name); uxZip(x, name); uxView(x$driver, name); avRec(x, name)
  files <- list.files(file.path(.ux$dir, "downloads", name), "summary.txt$", full.names = TRUE); if (length(files)) auNote("ZIP: ", paste(readLines(files[[1]], warn = FALSE), collapse = " / ")) }
avReport <- function(x, name) { uxEnrReport(name)(x); avRec(x, paste0("report_", name)); auNote("## REPORT ", name, " notices ", paste(uxNotes(x$driver), collapse = " || ")) }
avFilter <- function(x, at, name) { adFilter(x, at); auNote("notices after filter: ", paste(uxNotes(x$driver), collapse = " || ")); adLook(x, name, notice = FALSE) }
avServer <- function(x) { writeLines("empty", avMode); system(sprintf("sudo nohup python3 tests/ux-capture/audit-gp-server.py %s %s > /dev/null 2>&1 &", avMode, file.path(.ux$dir, "gp-server.log"))); Sys.sleep(3) }
avDia <- function() c(adBase(h$read_e2e_manifest()[["prot_dia"]]), uxGoOn(list(
  f1 = function(x) { adRunNorm(x); avFilter(x, 1, "v_filter_1"); adTryDa(x) }, f2 = function(x) { avFilter(x, 0.99, "v_filter_099"); adTryDa(x) },
  f3 = function(x) { avFilter(x, 0.5, "v_filter_05"); adDa(x); avRec(x, "da1") },
  r1 = function(x) { avRun(x, "r1_defaults", organism_taxid = "999999"); avReport(x, "r1") },
  r2 = function(x) { avRun(x, "r2_nothing_passes", up_cutoff = 50, down_cutoff = 50); avReport(x, "r2") },
  r3 = function(x) { avRun(x, "r3_q_1", up_cutoff = 0, down_cutoff = 0, q_cutoff = 1); avRun(x, "r3_q_0999", q_cutoff = 0.999); avRun(x, "r3_fc_1", q_cutoff = 0.05, up_cutoff = 1, down_cutoff = 1); avRun(x, "r3_fc_099", up_cutoff = 0.99, down_cutoff = 0.99) },
  r4 = function(x) { avServer(x); avRun(x, "r4_gprofiler_no_terms", organism_taxid = "9606", up_cutoff = 0, down_cutoff = 0); avReport(x, "r4") },
  r5 = function(x) { auDaTab(x); h$e2e_set_input_and_idle(x$driver, adDaId("treat_lfc_cutoff"), 1, timeout = uxTimeout); adDa(x); avRec(x, "da2"); uxEnrTab(x); auNote("STATUS after DA 2: ", adText(x, uxEnrId("enrichment_status"))); uxZip(x, "after_da2"); avReport(x, "r5_before_new_run") },
  r6 = function(x) { avRun(x, "r6_after_da2", organism_taxid = "999999"); avReport(x, "r6") })))
avLimpa <- function() c(adBase(h$read_e2e_manifest()[["prot_dia_limpa"]]), uxGoOn(list(
  f1 = function(x) { adRunNorm(x); avFilter(x, 1, "w_filter_1"); adTryDa(x) }, f2 = function(x) avFilter(x, 0.99, "w_filter_099"),
  f3 = function(x) { avFilter(x, 0.5, "w_filter_05"); adNorm(x); adPress(x, "Compute RUV-III Covariates", "ruv_covariates"); adDa(x) },
  r1 = function(x) { avRun(x, "w1_defaults", organism_taxid = "999999"); avReport(x, "w1") })))
# the enrichment stages with the package's own kernels (test mode ends for them): the doubles answer the same terms whatever the cutoffs
avReal <- function(x, ...) { uxAsShipped(TRUE); on.exit(uxAsShipped(FALSE)); avRun(x, ...); uxKeep(x, list(...)[[1L]]) }
avDiaReal <- function() c(adBase(h$read_e2e_manifest()[["prot_dia"]]), uxGoOn(list(
  f3 = function(x) { adRunNorm(x); avFilter(x, 0.5, "v_filter_05"); adDa(x); avRec(x, "da1") },
  r1 = function(x) { avReal(x, "r1_defaults", organism_taxid = "999999"); avReport(x, "r1") },
  r2 = function(x) { avReal(x, "r2_nothing_passes", up_cutoff = 50, down_cutoff = 50); avReport(x, "r2") },
  r3 = function(x) { avReal(x, "r3_q_1", up_cutoff = 0, down_cutoff = 0, q_cutoff = 1); avReport(x, "r3_q_1") },
  r3b = function(x) { avReal(x, "r3_q_0999", q_cutoff = 0.999); avReal(x, "r3_fc_12", q_cutoff = 0.05, up_cutoff = 1.2, down_cutoff = 1.2) },
  r4 = function(x) { avServer(x); avReal(x, "r4_gprofiler_no_terms", organism_taxid = "9606", up_cutoff = 0, down_cutoff = 0); avReport(x, "r4") },
  r5 = function(x) { auDaTab(x); h$e2e_set_input_and_idle(x$driver, adDaId("treat_lfc_cutoff"), 1, timeout = uxTimeout); adDa(x); avRec(x, "da2"); uxEnrTab(x); auNote("STATUS after DA 2: ", adText(x, uxEnrId("enrichment_status"))); uxZip(x, "after_da2"); avReport(x, "r5_before_new_run") },
  r6 = function(x) { avReal(x, "r6_after_da2", organism_taxid = "999999"); avReport(x, "r6") })))

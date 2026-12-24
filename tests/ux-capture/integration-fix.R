# Real-app checks of the integration repairs (branch for runners only). Each check writes one PASS or FAIL line to
# fix-checks.txt in the route's folder, with the text the page showed.
fixNote <- function(x, ok, name, shown = "") {
  cat(sprintf("%s %s :: %s\n", if (isTRUE(ok)) "PASS" else "FAIL", name, gsub("\\s+", " ", substr(shown, 1L, 900L))),
    file = file.path(x$dir, "fix-checks.txt"), append = TRUE)
  cat(sprintf("CHECK %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", name))
}
fixText <- function(x, testid) {
  x$driver$get_js(sprintf("(function(){var e=document.querySelector('[data-testid=\"%s\"]');return e?e.innerText:'';})()", testid))
}
fixBody <- function(x) x$driver$get_js("document.body.innerText")
fixTab <- function(x, tab) {
  x$driver$run_js(sprintf("document.getElementById('integration_workflow-integration_tabs').querySelector('a[data-value=\"%s\"]').click();", tab))
  Sys.sleep(2)
  uxIdle(x$driver, duration = 3000, timeout = 180000L)
}
fixClick <- function(x, testid, long = 600000L) {
  h$e2e_wait_for_js(x$driver, sprintf(
    "(function(){var el=document.querySelector('[data-testid=\"%s\"]');if(!el){return false;}var b=el.matches('button,a')?el:el.querySelector('button,a');return !!b&&!b.disabled;})()", testid),
    timeout = long)
  x$driver$run_js(sprintf("(function(){var el=document.querySelector('[data-testid=\"%s\"]');(el.matches('button,a')?el:el.querySelector('button,a')).click();})()", testid))
  Sys.sleep(3)
  uxIdle(x$driver, duration = 5000, timeout = long)
}
fixUpload <- function(x, path) {
  args <- list(path)
  names(args) <- "integration_workflow-alignment-match_upload"
  do.call(x$driver$upload_file, c(args, list(wait_ = FALSE)))
  Sys.sleep(4)
  uxIdle(x$driver, duration = 3000, timeout = 120000L)
}
fixHas <- function(text, words) grepl(words, gsub("\\s+", " ", text), fixed = TRUE)
fixBase <- function(x) h$e2e_project_base_dir(x$project_root, x$label)

uxIntegrationFixStages <- function() {
  list(
    setup = function(x) {
      uxSeedIntegrationProject(x)
      x$held <- file.path(tempdir(), paste0("held-", sample(1e6, 1L)))
      dir.create(x$held)
      stopifnot(file.rename(file.path(fixBase(x), "integration", "metabolomics"), file.path(x$held, "metabolomics")))
      d <- x$driver
      h$e2e_wait_for_selector(d, "tile-integration", timeout = 60000L)
      h$e2e_click_testid(d, "tile-integration", timeout = 60000L)
      h$e2e_complete_project_setup(d, x$label, x$project_root, timeout = 60000L)
      h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L)
      uxIdle(d, duration = 3000, timeout = 180000L)
      fixTab(x, "import")
    },
    searched_again = function(x) {
      before <- fixText(x, "integration-import-omics")
      fixTab(x, "alignment")
      stopifnot(file.rename(file.path(x$held, "metabolomics"), file.path(fixBase(x), "integration", "metabolomics")))
      fixTab(x, "import")
      after <- fixText(x, "integration-import-omics")
      fixNote(x, !fixHas(before, "etabolomics") && fixHas(after, "etabolomics"), "G3-32 omic found on reopening the tab", after)
      body <- fixBody(x)
      fixNote(x, fixHas(body, "Last searched at "), "G3-32 time said")
      fixNote(x, !fixHas(body, "integration-import-"), "G3-42 no test names on Import")
    },
    import = function(x) fixClick(x, "integration-import-commit"),
    alignment = function(x) {
      fixTab(x, "alignment")
      body <- fixBody(x)
      fixNote(x, fixHas(body, "Samples are paired by their name."), "G1-12 pairing explained")
      pairing <- fixText(x, "integration-alignment-pairing")
      fixNote(x, fixHas(pairing, "has no run for: KO_7."), "G1-12 missing sample warned", pairing)
      uxShot(x$driver, "fix_alignment", "sample matching with the warnings", force = TRUE)
      design <- file.path(fixBase(x), "results", "integration", "multiomic_inputs", "integration_design.tsv")
      dir.create(design, recursive = TRUE)
      fixClick(x, "integration-alignment-confirm")
      shown <- fixText(x, "integration-alignment-confirmed")
      fixNote(x, fixHas(shown, "The sample table could not be saved. Close integration_design.tsv"), "G2-11 locked design file", shown)
      unlink(design, recursive = TRUE)
      bad <- file.path(tempdir(), "bad.txt")
      writeBin(as.raw(c(80, 75, 3, 4, 0, 0, 7, 0)), bad)
      fixUpload(x, bad)
      shown <- fixText(x, "integration-alignment-match-status")
      fixNote(x, fixHas(shown, "This is not a plain text table."), "G2-11 non-text upload", shown)
      fixClick(x, "integration-alignment-confirm")
      shown <- fixText(x, "integration-alignment-confirmed")
      fixNote(x, fixHas(shown, "Confirmed") || fixHas(shown, "confirmed"), "G2-11 session alive and confirmed", shown)
      fixNote(x, !fixHas(fixBody(x), "integration-alignment-"), "G3-42 no test names on Sample Matching")
    },
    model = function(x) {
      fixTab(x, "model")
      fixClick(x, "integration-model-run", long = 1500000L)
      shown <- fixText(x, "integration-model-run-status")
      fixNote(x, !fixHas(shown, "not trained"), "model trained", shown)
    },
    record_unsaved = function(x) {
      fixTab(x, "record")
      fixClick(x, "integration-record-save")
      shown <- fixText(x, "integration-record-status")
      files <- list.files(fixBase(x), pattern = "^integration_report", recursive = TRUE)
      fixNote(x, fixHas(shown, "The results of this model are not saved yet.") && !length(files), "G1-25 nothing written without results", shown)
      uxShot(x$driver, "fix_record_unsaved", "record before the results are saved", force = TRUE)
    },
    results = function(x) {
      fixTab(x, "results")
      body <- fixBody(x)
      fixNote(x, !fixHas(body, "DRAFT"), "G3-34 no DRAFT on Results")
      fixNote(x, !fixHas(body, "integration-results-"), "G3-42 no test names on Results")
      every <- fixText(x, "integration-results-advisories")
      x$driver$run_js("(function(){var s=$('#integration_workflow-results-param_factors_shown')[0]; if(s.selectize){s.selectize.setValue('Factor2');}else{$(s).val('Factor2').trigger('change');}})();")
      Sys.sleep(5)
      uxIdle(x$driver, duration = 5000, timeout = 300000L)
      one <- fixText(x, "integration-results-advisories")
      fixNote(x, identical(every, one), "G1-24 same notes with one factor shown", paste("ALL:", every, "| ONE:", one))
      fixClick(x, "integration-results-save")
      shown <- fixText(x, "integration-results-saved")
      fixNote(x, nzchar(shown), "results saved", shown)
    },
    enrichment = function(x) {
      fixTab(x, "enrichment")
      x$driver$run_js("(function(){var e=$('#integration_workflow-enrichment-database')[0]; if(e.selectize){e.selectize.setValue('kegg');}else if(e.tagName==='SELECT'){$(e).val('kegg').trigger('change');}else{$(e).find('input[value=kegg]').click();}})();")
      Sys.sleep(4)
      uxIdle(x$driver, duration = 3000, timeout = 120000L)
      fixClick(x, "integration-enrichment-run")
      shown <- fixText(x, "integration-enrichment-result")
      fixNote(x, fixHas(shown, "Press 'Download the pathway tables' first"), "G2-28 refusal says why", shown)
      uxShot(x$driver, "fix_enrichment", "refused enrichment", force = TRUE)
    },
    record = function(x) {
      fixTab(x, "record")
      fixClick(x, "integration-record-save")
      shown <- fixText(x, "integration-record-status")
      files <- list.files(fixBase(x), pattern = "^integration_report", recursive = TRUE)
      fixNote(x, length(files) == 1L && !fixHas(shown, "not saved yet"), "G1-25 record written after results saved", shown)
      bar <- x$driver$get_js("Array.from(document.querySelectorAll('.stepper-step')).map(function(e){return e.innerText.replace(/\\s+/g,' ')+' ['+e.className+']';}).join(' | ')")
      fixNote(x, fixHas(bar, "Sample Matching") && fixHas(bar, "Enrichment (optional)") && !fixHas(bar, "(optional) (optional)"), "G3-33 step names", bar)
      green <- x$driver$get_js("(function(){var e=document.querySelector('[data-testid=\"integration-record-status\"] .alert-success');return e?getComputedStyle(e).backgroundColor:'';})()")
      fixNote(x, identical(green, "rgb(0, 112, 60)"), "G5-20 darker green", green)
      role <- x$driver$get_js("document.getElementById('integration_workflow-record-record_status').getAttribute('role')")
      fixNote(x, identical(role, "status"), "G5-20 status role", as.character(role))
      alts <- x$driver$get_js("Array.from(document.querySelectorAll('[data-testid^=\"integration-tab-results\"] img')).map(function(i){return i.getAttribute('alt');}).join(' | ')")
      fixNote(x, fixHas(alts, "Variance explained"), "G5-20 figures carry words", alts)
    },
    import_again = function(x) {
      fixTab(x, "import")
      fixClick(x, "integration-import-commit")
      modal <- x$driver$get_js("(function(){var m=document.querySelector('.modal.in, .modal.show, #shiny-modal');return m?m.innerText:'';})()")
      fixNote(x, fixHas(modal, "Keep the current integration"), "G1-37 asks first", modal)
      uxShot(x$driver, "fix_import_again", "the question", force = TRUE)
      x$driver$run_js("Array.from(document.querySelectorAll('#shiny-modal button')).filter(function(b){return b.innerText.indexOf('Keep')>=0;})[0].click();")
      Sys.sleep(3)
      fixTab(x, "model")
      shown <- fixText(x, "integration-model-run-status")
      fixNote(x, fixHas(shown, "Model trained") || fixHas(shown, "trained at"), "G1-37 Keep keeps the model", shown)
    },
    changed_table = function(x) {
      fixTab(x, "alignment")
      file <- x$driver$get_download("integration_workflow-alignment-match_download")
      table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "")
      rows <- table$omic == "lipidomics"
      one <- rows & table$saved_biological_sample == "KO_1"
      two <- rows & table$saved_biological_sample == "KO_2"
      table$biological_sample[one] <- "KO_2"
      table$biological_sample[two] <- "KO_1"
      edited <- file.path(tempdir(), "edited.tsv")
      writeBin(c(as.raw(c(255, 254)), iconv(paste0(paste(c(paste(names(table), collapse = "\t"),
        do.call(paste, c(table, sep = "\t"))), collapse = "\r\n"), "\r\n"), "UTF-8", "UTF-16LE", toRaw = TRUE)[[1L]]), edited)
      fixUpload(x, edited)
      shown <- fixText(x, "integration-alignment-match-status")
      fixNote(x, !fixHas(shown, "cannot be used"), "G2-11 UTF-16 table read", shown)
      fixClick(x, "integration-alignment-confirm")
      for (tab in c("model", "results", "record")) {
        fixTab(x, tab)
        body <- fixBody(x)
        fixNote(x, fixHas(body, "The sample table has changed since this model was trained."), paste("G1-23 said on", tab))
      }
      bar <- x$driver$get_js("Array.from(document.querySelectorAll('.stepper-step')).map(function(e){return e.innerText.replace(/\\s+/g,' ')+' ['+e.className+']';}).join(' | ')")
      fixNote(x, fixHas(bar, "current"), "G1-23 steps open again", bar)
      uxShot(x$driver, "fix_stale", "record after a changed table", force = TRUE)
      fixClick(x, "integration-record-save")
      report <- list.files(fixBase(x), pattern = "^study_parameters", recursive = TRUE, full.names = TRUE)
      words <- paste(unlist(lapply(report, readLines, warn = FALSE)), collapse = " ")
      fixNote(x, fixHas(words, "The sample table was changed after this model was trained"), "M3 study parameters name the earlier table")
    },
    accented = function(x) {
      for (encoding in c("UTF-8", "windows-1252", "UTF-16LE")) {
        fixTab(x, "alignment")
        file <- x$driver$get_download("integration_workflow-alignment-match_download")
        table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "")
        table$biological_sample <- sub("^(KO|Jos.*?)_", "Jos\u00e9_", table$saved_biological_sample)
        table$biological_sample <- sub("^S-", "", table$biological_sample)
        table$biological_sample <- sub("^KO_", "Jos\u00e9_", table$biological_sample)
        text <- paste0(paste(c(paste(names(table), collapse = "\t"), do.call(paste, c(table, sep = "\t"))), collapse = "\r\n"), "\r\n")
        upload <- file.path(tempdir(), paste0("accented-", encoding, ".txt"))
        writeBin(c(if (encoding == "UTF-16LE") as.raw(c(255, 254)), iconv(enc2utf8(text), "UTF-8", encoding, toRaw = TRUE)[[1L]]), upload)
        fixUpload(x, upload)
        shown <- fixText(x, "integration-alignment-match-status")
        fixNote(x, fixHas(shown, "not confirmed yet") && identical(fixHas(shown, "not Unicode"), encoding == "windows-1252"),
          paste("B1 M2 uploaded", encoding), shown)
        fixClick(x, "integration-alignment-confirm")
        shown <- fixText(x, "integration-alignment-confirmed")
        design <- readLines(file.path(fixBase(x), "results", "integration", "multiomic_inputs", "integration_design.tsv"),
          encoding = "UTF-8", warn = FALSE)
        fixNote(x, fixHas(shown, "Sample table confirmed") && any(grepl("Jos\u00e9_1", design, fixed = TRUE)),
          paste("B1 confirmed with accented names", encoding), shown)
        uxShot(x$driver, "fix_accented", "accented names confirmed", force = TRUE)
      }
    }
  )
}

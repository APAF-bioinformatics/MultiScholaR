auTicks <- function(x, name) {
  Sys.sleep(4)
  n <- x$driver$get_js("(function(){var a=document.querySelectorAll('#integration_workflow-import-views input[type=checkbox]');return a.length+' boxes, '+Array.from(a).filter(function(b){return b.checked;}).length+' ticked';})()")
  v <- strsplit(gsub("[^0-9,]", "", n), ",")[[1L]]
  fixNote(x, identical(v[[1L]], v[[2L]]), name, n)
}
auBar <- function(x, name) fixNote(x, NA, name, x$driver$get_js("Array.from(document.querySelectorAll('.stepper-step')).map(function(e){return e.innerText.replace(/\\s+/g,' ')+' ['+e.className+']';}).join(' | ')"))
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
  all <- list(
    setup = function(x) {
      uxSeedIntegrationProject(x)
      x$held <- file.path(tempdir(), paste0("held-", sample(1e6, 1L)))
      dir.create(x$held)
      stopifnot(file.rename(file.path(fixBase(x), "integration", "metabolomics"), file.path(x$held, "metabolomics")))
      d <- x$driver
      h$e2e_wait_for_selector(d, "tile-integration", timeout = 60000L)
      h$e2e_click_testid(d, "tile-integration", timeout = 60000L)
      h$e2e_complete_project_setup(d, x$label, x$project_root, timeout = 60000L)
      quick <- Sys.getenv("AU_QUICK")
      if (nzchar(quick)) d$run_js(sprintf("window.auN=0;window.auQ=setInterval(function(){var b=document.getElementById('integration_workflow-import-rescan');if(b&&b.offsetParent&&!document.querySelector('.modal.in,.modal.show,#shiny-modal')){clearInterval(window.auQ);var k=0;var go=function(){b.click();window.auN++;if(++k<%s){setTimeout(go,%s);}};setTimeout(go,%s);}},5);", Sys.getenv("AU_PRESSES", "3"), quick, quick))
      h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L)
      uxIdle(d, duration = 3000, timeout = 180000L)
      if (nzchar(quick)) fixNote(x, NA, "AU presses of Search again made", d$get_js("''+window.auN"))
      fixTab(x, "import")
      auTicks(x, "AU first open of Import")
    },
    searched_again = function(x) {
      before <- fixText(x, "integration-import-omics")
      fixTab(x, "alignment")
      stopifnot(file.rename(file.path(x$held, "metabolomics"), file.path(fixBase(x), "integration", "metabolomics")))
      fixTab(x, "import")
      after <- fixText(x, "integration-import-omics")
      fixNote(x, !fixHas(before, "etabolomics") && fixHas(after, "etabolomics"), "G3-32 omic found on reopening the tab", after)
      body <- fixBody(x)
      auTicks(x, "AU after reopening with a new omic")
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
    },
    au_stale_reimport = function(x) {
      auBar(x, "AU bar while stale")
      fixTab(x, "enrichment"); fixNote(x, NA, "AU enrichment page while stale", fixText(x, "integration-enrichment-status"))
      fixTab(x, "import")
      fixClick(x, "integration-import-commit")
      x$driver$run_js("window.auDisabled=[];window.auT=setInterval(function(){var b=document.querySelector('[data-testid=\"integration-import-commit\"]');b=b.matches('button')?b:b.querySelector('button');window.auDisabled.push(b.disabled+'/'+$('html').hasClass('shiny-busy')+'/'+!!document.querySelector('#shiny-modal'));},500);document.getElementById('integration_workflow-import-import_again').click();")
      Sys.sleep(4); uxIdle(x$driver, duration = 6000, timeout = 600000L)
      fixNote(x, NA, "AU Import button disabled/busy/modal every 0.5 s during the accepted import", x$driver$get_js("clearInterval(window.auT);window.auDisabled.join(' ')"))
      fixNote(x, NA, "AU Factors shown after Import again", x$driver$get_js("(function(){var s=$('#integration_workflow-results-param_factors_shown');return 'value '+s.val()+' options '+(s[0].selectize?Object.keys(s[0].selectize.options).join(','):s.find('option').map(function(){return this.value;}).get().join(','));})()"))
      auBar(x, "AU bar after Import again accepted from the stale state")
      for (tab in c("alignment", "model", "results", "enrichment", "record")) {
        fixTab(x, tab)
        fixNote(x, !fixHas(fixBody(x), "trained at"), paste("AU no old model on", tab), x$driver$get_js(sprintf("document.querySelector('[data-testid=\"integration-tab-%s\"]').innerText", tab)))
      }
    },
    au_second_model = function(x) {
      fixTab(x, "alignment"); fixClick(x, "integration-alignment-confirm")
      fixTab(x, "model"); fixClick(x, "integration-model-run", long = 1500000L)
      fixTab(x, "results")
      fixNote(x, NA, "AU Factors shown for the second model", x$driver$get_js("(function(){var s=$('#integration_workflow-results-param_factors_shown');return 'value '+s.val();})()"))
      fixNote(x, NA, "AU results status, second model", fixText(x, "integration-results-advisories"))
    }
  )
  double <- list(au_double = function(x) {
    d <- x$driver
    metabolomics <- file.path(fixBase(x), "integration", "metabolomics")
    show <- function(name, expected) {
      Sys.sleep(5); uxIdle(d, duration = 3000, timeout = 180000L)
      n <- d$get_js("(function(){var a=Array.from(document.querySelectorAll('#integration_workflow-import-views input[type=checkbox]'));return a.length+' boxes; unticked: '+a.filter(function(b){return !b.checked;}).map(function(b){return b.value;}).join(',');})()")
      fixNote(x, identical(n, expected(n)), name, n)
    }
    unticked <- function(value) function(n) sub("unticked: .*$", paste0("unticked: ", value), n)
    press <- "document.getElementById('integration_workflow-import-rescan').click();"
    first <- d$get_js("(function(){var b=document.querySelector('#integration_workflow-import-views input[type=checkbox]');b.click();return b.value;})()")
    Sys.sleep(2)
    # one press, a new omic
    stopifnot(file.rename(file.path(x$held, "metabolomics"), metabolomics))
    d$run_js(press); show("AU one press: new omic ticked, removed tick stays removed", unticked(first))
    # double press, a new omic
    stopifnot(file.rename(metabolomics, file.path(x$held, "metabolomics")))
    d$run_js(press); show("AU omic gone again", unticked(first))
    stopifnot(file.rename(file.path(x$held, "metabolomics"), metabolomics))
    d$run_js(paste0(press, "setTimeout(function(){", press, "},180);"))
    show("AU double press: new omic ticked, removed tick stays removed", unticked(first))
    fixNote(x, NA, "AU choice", fixText(x, "integration-import-choice"))
    uxShot(d, "au_double", "after a double press", force = TRUE)
    # many presses, faster than the search answers
    d$run_js(paste0("var k=0;var go=function(){", press, "if(++k<6){setTimeout(go,120);}};go();"))
    show("AU six presses 120 ms apart", unticked(first))
    fixClick(x, "integration-import-commit"); fixNote(x, NA, "AU import status", fixText(x, "integration-import-status"))
  })
  accent <- list(au_accent = function(x) {
    fixClick(x, "integration-import-commit"); fixTab(x, "alignment")
    file <- x$driver$get_download("integration_workflow-alignment-match_download")
    table <- utils::read.delim(file, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "")
    table$biological_sample <- sub("^KO", "Jos\u00e9", table$saved_biological_sample)
    edited <- file.path(tempdir(), "accented.txt")
    writeBin(iconv(paste0(paste(c(paste(names(table), collapse = "\t"), do.call(paste, c(table, sep = "\t"))), collapse = "\r\n"), "\r\n"),
      "UTF-8", "windows-1252", toRaw = TRUE)[[1L]], edited)
    fixUpload(x, edited); fixNote(x, NA, "AU match status", fixText(x, "integration-alignment-match-status"))
    fixClick(x, "integration-alignment-confirm"); fixNote(x, NA, "AU confirm status", fixText(x, "integration-alignment-confirmed"))
    uxShot(x$driver, "au_accent_alignment", "accented names", force = TRUE)
    fixTab(x, "model"); fixClick(x, "integration-model-run", long = 1500000L)
    fixNote(x, !fixHas(fixText(x, "integration-model-run-status"), "not trained"), "AU model status", fixText(x, "integration-model-run-status"))
    fixTab(x, "results"); fixClick(x, "integration-results-save"); fixNote(x, NA, "AU results saved", fixText(x, "integration-results-saved"))
    uxShot(x$driver, "au_accent_results", "accented names", force = TRUE)
    fixTab(x, "record"); fixClick(x, "integration-record-save"); fixNote(x, NA, "AU record", fixText(x, "integration-record-status"))
    record <- list.files(fixBase(x), "^(model_names.tsv|model.hdf5|sample_match.tsv|analysis_record.json)$", recursive = TRUE, full.names = TRUE)
    fixNote(x, any(basename(record) == "model_names.tsv"), "AU model_names.tsv written", paste(basename(record), collapse = ", "))
    for (path in record[basename(record) != "model.hdf5"]) {
      words <- readLines(path, warn = FALSE, encoding = "UTF-8")
      stand <- any(grepl("nonascii_", words, fixed = TRUE))
      fixNote(x, if (basename(path) == "model_names.tsv") stand else !stand && any(grepl("Jos", words, fixed = TRUE)),
        paste("AU names in", basename(path)), paste(head(words, 3L), collapse = " / "))
    }
    out <- file.path(x$dir, "accent-files"); dir.create(out)
    f <- list.files(fixBase(x), "analysis_record.json|sample_match.tsv|model_names.tsv|factor_values.*tsv|integration_design.tsv|study_parameters", recursive = TRUE, full.names = TRUE)
    f <- f[!grepl("/integration/[a-z]+/", f) | grepl("results", f)]
    file.copy(f, file.path(out, paste0(seq_along(f), "-", basename(f))))
  })
  if (nzchar(Sys.getenv("AU_ACCENT"))) c(all["setup"], accent) else if (nzchar(Sys.getenv("AU_DOUBLE"))) c(all["setup"], double) else if (nzchar(Sys.getenv("AU_ONLY"))) all["setup"] else all
}

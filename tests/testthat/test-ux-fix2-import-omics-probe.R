library(testthat)

# Audit corrections that only a real browser shows: tick boxes, a drop-down list and the file choosers. Made-up data.

audit_app <- function(omic, desktop = FALSE) {
  skip_if_no_e2e_browser()
  package <- normalizePath(testthat::test_path("..", ".."))
  launch <- function() {
    setwd(app_root)
    options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    if (desktop) {
      # The desktop app's file chooser and path box, in place of the upload box of test mode.
      namespace <- asNamespace("MultiScholaR")
      unlockBinding("omicImportUsesShinyFiles", namespace)
      assign("omicImportUsesShinyFiles", function() TRUE, envir = namespace)
    }
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(list(app_root = package, desktop = desktop), parent = globalenv())
  driver <- shinytest2::AppDriver$new(app_dir = launch, name = paste0("ux-fix2-", omic), seed = 1L, timeout = 90000L,
    load_timeout = 300000L, height = 1100L, width = 1440L,
    options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
  prefix <- switch(omic, metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx", proteomics = "prot")
  root <- tempfile("project")
  dir.create(root)
  root <- normalizePath(root)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, paste0("fx_", prefix), root, timeout = 60000L)
  if (omic == "proteomics") {
    driver$wait_for_js(sprintf("document.getElementById('%s') !== null",
        e2e_input_id(omic, "import", "search_results_standard")), timeout = 120000)
  } else {
    e2e_wait_for_selector(driver, paste0(prefix, "-tab-import"), timeout = 120000L)
  }
  id <- function(input) e2e_input_id(omic, "import", input)
  # The test-mode state digest redraws every 250 ms, so the app is never idle for 500 ms.
  settle <- function() Sys.sleep(3)
  js <- function(code, ...) driver$get_js(sprintf(code, ...), timeout = 20000)
  source_dir <- file.path(e2e_project_base_dir(root, paste0("fx_", prefix)), "scripts", omic)
  list(driver = driver, id = id, js = js, settle = settle, source_dir = source_dir,
    upload = function(path, slot = "assay1") {
      e2e_upload_file(driver, id(paste0(slot, "_file_std")), path)
      settle()
    },
    click = function(input) {
      js("document.getElementById('%s').click(); true", id(input))
      settle()
    },
    tick = function(group, value) {
      js("document.querySelector('#%s input[value=\"%s\"]').click(); true", id(group), value)
      settle()
    },
    ticked = function(group) unlist(js("Array.from(document.querySelectorAll('#%s input:checked')).map(e => e.value)", id(group))),
    boxes = function(group) unlist(js("Array.from(document.querySelectorAll('#%s input')).map(e => e.value)", id(group))),
    choose = function(input, value) {
      js("$('#%s')[0].selectize.setValue('%s'); true", id(input), value)
      settle()
    },
    send = function(input, value_json, event = FALSE) {
      js("Shiny.setInputValue('%s', %s%s); true", id(input), value_json, if (event) ", {priority: 'event'}" else "")
      settle()
    },
    text = function(input) js("(document.getElementById('%s') || {innerText: ''}).innerText.replace(/\\s+/g, ' ')", id(input)),
    mapping = function() jsonlite::read_json(file.path(source_dir, "column_mapping.json"), simplifyVector = TRUE),
    saved = function(assay) utils::read.delim(file.path(source_dir, paste0("data_cln_", assay, ".tab")), check.names = FALSE))
}

app_table <- function(samples, id = "Alignment ID", name = "Name", seed = 3L, n = 12L) {
  set.seed(seed)
  x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, name))
  for (s in samples) x[[s]] <- stats::rpois(n, 200)
  x
}

app_write <- function(x, name, dir) {
  path <- file.path(dir, name)
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

app_runs <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

# PROBE (not for merging): press Process the moment the button is enabled, and record what the page shows.
for (omic in c("metabolomics", "lipidomics", "transcriptomics")) for (rows in c(12L, 150000L)) local({
  omic <- omic
  rows <- rows
  test_that(sprintf("probe %s %d rows", omic, rows), {
    app <- audit_app(omic)
    on.exit(app$driver$stop(), add = TRUE)
    dir <- tempfile("made-up")
    dir.create(dir)
    if (omic == "transcriptomics") {
      x <- app_table(app_runs, "GeneID", "GeneName", n = rows)
    } else {
      x <- app_table(app_runs, "Alignment ID", "Metabolite name", n = rows)
      if (omic == "lipidomics") x[["Metabolite name"]] <- paste0("PC ", seq_len(rows), ":1")
    }
    path <- file.path(dir, "probe.tsv")
    utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
    testid <- paste0(switch(omic, metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx"), "-import-process")
    idInput <- if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"
    app$js(paste0("(function(){var b=document.querySelector('[data-testid=\"%s\"]'); window.probe=[]; var t0=Date.now();",
      "function state(what){var s=document.getElementById('%s'); window.probe.push({ms:Date.now()-t0, what:what,",
      "disabled:b.disabled, reading:!!document.querySelector('.omics-reading'),",
      "boxes:document.querySelectorAll('#%s input').length, id:s?String(s.value):'none'});}",
      "state('before'); b.click(); state('pressed while as at start'); var done=false;",
      "function press(){if(!b.disabled && !done){done=true; state('enabled'); b.click(); state('pressed');}}",
      "new MutationObserver(press).observe(b,{attributes:true});",
      "var last=''; setInterval(function(){var k=[b.disabled,!!document.querySelector('.omics-reading'),",
      "document.querySelectorAll('#%s input').length].join(); if(k!==last){last=k; state('change');}},20);})(); true"),
      testid, app$id(idInput), app$id("sample_tick"), app$id("sample_tick"))
    e2e_upload_file(app$driver, app$id("assay1_file_std"), path, wait = FALSE)
    mapping <- file.path(app$source_dir, "column_mapping.json")
    notes <- character()
    for (i in 1:90) {
      Sys.sleep(2)
      note <- tryCatch(app$js("Array.from(document.querySelectorAll('.shiny-notification')).map(e => e.innerText).join(' / ')"),
        error = function(e) "busy")
      notes <- union(notes, note)
      if (file.exists(mapping)) break
    }
    log <- app$js("JSON.stringify(window.probe)")
    cat("\nPROBE", omic, rows, "imported:", file.exists(mapping), "\nPROBE notes:", paste(notes, collapse = " | "),
      "\nPROBE page:", log, "\n")
    expect_true(file.exists(mapping) || any(nzchar(setdiff(notes, "busy"))), info = log)
  })
})

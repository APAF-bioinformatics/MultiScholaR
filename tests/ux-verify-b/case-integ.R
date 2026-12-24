# integ-01, 03, 04, 05, 07, 19, 24, 32: the integration findings that needed the app.
ns <- function(id) paste0("integration_workflow-", id)
tab <- function(x, value) { uxClickTab(x$driver, ns("integration_tabs"), value); settle(x, 60, 2000) }
stepper <- function(x) js(x, "(function(){return JSON.stringify(Array.from(document.querySelectorAll('.stepper-step')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.innerText||'').trim()+': '+e.className.replace('stepper-step','').trim();}));})()")
busy_seen <- function(x, testid, seconds, every = 0.5) {
  # presses a button and notes, while the app works, what the page shows
  h$e2e_call_driver_method(x$driver, "click", selector = sprintf("[data-testid=\"%s\"]", testid))
  seen <- character(); from <- Sys.time()
  repeat {
    Sys.sleep(every)
    now <- js(x, sprintf("(function(){var b=document.querySelector('[data-testid=\"%s\"]');b=b&&(b.matches('button')?b:b.querySelector('button'));return JSON.stringify({busy:document.documentElement.classList.contains('shiny-busy'),button_enabled:!!b&&!b.disabled,progress:Array.from(document.querySelectorAll('.shiny-notification,.shiny-progress')).map(function(e){return e.innerText.trim();}),pulse:!!document.querySelector('html.shiny-busy')&&getComputedStyle(document.documentElement,'::after').height});})()", testid))
    seen <- union(seen, now)
    state <- tryCatch(jsonlite::fromJSON(now), error = function(e) list(busy = TRUE))
    waited <- as.numeric(difftime(Sys.time(), from, units = "secs"))
    if ((!isTRUE(state$busy) && waited > 3) || waited > seconds || gone(x)) break
  }
  settle(x, 60, 2500)
  list(seconds = round(waited, 1), seen = as.list(utils::head(seen, 12L)))
}
open_project <- function(x) {
  h$e2e_wait_for_selector(x$driver, "tile-integration", timeout = 60000L)
  h$e2e_click_testid(x$driver, "tile-integration", timeout = 30000L)
  h$e2e_complete_project_setup(x$driver, x$label, x$project_root, timeout = 30000L)
  settle(x, 60)
  if (isTRUE(js(x, "!!document.querySelector('[data-testid=\"btn-reuse-project\"]')"))) click(x, "btn-reuse-project", 120)
  h$e2e_wait_for_selector(x$driver, "integration-import-commit", timeout = 60000L)
  settle(x, 60, 3000)
}
import <- function(x) { tab(x, "import"); busy_seen(x, "integration-import-commit", 120) }
upload <- function(x, path) {
  h$e2e_upload_file(x$driver, ns("alignment-match_upload"), path, wait = FALSE, timeout = 30000L)
  Sys.sleep(3)
  settle(x, 30, 2500)
  list(session_ended = gone(x), box = js(x, "(function(){var b=document.getElementById('msr-disconnect-box');return b?b.textContent:null;})()"),
    page_says = if (gone(x)) NULL else text_of(x, "integration-alignment-match-status"))
}
report_text <- function(x, name) {
  base <- h$e2e_project_base_dir(x$project_root, x$label)
  found <- list.files(base, pattern = "^(integration_report[.]docx|study_parameters[.]txt|analysis_record[.]json|sample_match[.]tsv)$", recursive = TRUE, full.names = TRUE)
  for (file in found) {
    if (endsWith(file, ".docx")) rmarkdown::pandoc_convert(file, to = "plain", output = file.path(out, paste0(name, "-report.txt")), options = "--wrap=none")
    else file.copy(file, file.path(out, paste0(name, "-", basename(file))), overwrite = TRUE)
  }
  basename(found)
}
write_table <- function(table, file, to = "UTF-8", bom = raw(), eol = "\r\n") {
  lines <- c(paste(names(table), collapse = "\t"), do.call(paste, c(unname(as.list(table)), sep = "\t")))
  writeBin(c(bom, iconv(paste0(paste(lines, collapse = eol), eol), "UTF-8", to, toRaw = TRUE)[[1L]]), file)
  file
}
match_template <- function(x) {
  # the page's own download
  path <- tempfile(fileext = ".tsv")
  file.copy(x$driver$get_download(ns("alignment-match_download")), path)
  table <- utils::read.delim(path, colClasses = "character", quote = "", check.names = FALSE)
  if (is.null(x$template)) { x$template <- table; file.copy(path, file.path(out, "sample-table-as-downloaded.tsv")) }
  table
}

run_case <- function() {
  venv <- file.path(tempdir(), "mofa-venv")
  status <- system(sprintf("python3 -m venv %s && %s/bin/pip install -q mofapy2==0.7.3 numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0", venv, venv))
  if (status == 0L) Sys.setenv(RETICULATE_PYTHON = file.path(venv, "bin", "python"))
  note("mofapy2 environment status", status)
  x <- context("ux_integ")

  if (argument == "uploads") {
    seed_project(x)
    start(x)
    open_project(x); import(x); tab(x, "alignment")
    table <- match_template(x)
    note("sample table", list(rows = nrow(table), columns = names(table), first = as.list(table[1L, ])))
    edited <- table; edited$biological_sample[edited$biological_sample == "KO_1"] <- "Mouse_1"
    accent <- table; accent$biological_sample[accent$biological_sample == "KO_1"] <- "M\u00fccke_1"
    folder <- tempfile("tables"); dir.create(folder); f <- function(n) file.path(folder, n)
    openxlsx::write.xlsx(edited, f("renamed.xlsx")); file.copy(f("renamed.xlsx"), f("renamed.txt"))
    files <- list(
      `edited table, UTF-8 (correct)` = write_table(edited, f("good.tsv")),
      `table with an accented name, UTF-8` = write_table(accent, f("utf8.txt")),
      `Excel workbook given the ending .txt` = f("renamed.txt"),
      `comma-separated file` = { utils::write.csv(edited, f("comma.txt"), row.names = FALSE, quote = FALSE); f("comma.txt") },
      `Excel "Unicode Text" (UTF-16LE with byte-order mark)` = write_table(edited, f("unicode.txt"), "UTF-16LE", as.raw(c(0xff, 0xfe))),
      `Excel "Text (Tab delimited)" with one accented letter (Windows-1252)` = write_table(accent, f("ansi.txt"), "WINDOWS-1252"))
    for (name in names(files)) {
      step(paste("upload:", name), {
        result <- upload(x, files[[name]])
        note(paste("upload:", name), result)
        shot(x, paste0("upload_", basename(files[[name]])), paste("uploaded", name))
        if (isTRUE(result$session_ended)) {
          uxRestart(x); open_project(x); shot(x, "after_restart", "restarted after the session ended")
          note("after the restart", list(stepper = stepper(x), page = messages(x)))
          import(x); tab(x, "alignment")
        }
      })
    }
    step("confirm when the design file cannot be written", {
      dir <- list.files(h$e2e_project_base_dir(x$project_root, x$label), pattern = "^multiomic_inputs$", recursive = TRUE, include.dirs = TRUE, full.names = TRUE)
      for (one in dir) { file.create(file.path(one, "integration_design.tsv")); Sys.chmod(file.path(one, "integration_design.tsv"), "0444"); Sys.chmod(one, "0555") }
      note("folder made read-only", as.list(dir))
      h$e2e_call_driver_method(x$driver, "click", selector = "[data-testid=\"integration-alignment-confirm\"]")
      Sys.sleep(3); settle(x, 30, 2500)
      note("Confirm with a file that cannot be written", list(session_ended = gone(x), page = messages(x)))
      shot(x, "confirm_readonly", "Confirm with a design file that cannot be written")
      for (one in dir) Sys.chmod(one, "0755")
    })
    stop_app(x)
    return(invisible())
  }

  # integ-07: the folder is empty when the workflow opens; the omics are saved afterwards
  start(x)
  step("not saved yet, then saved", {
    open_project(x)
    tab(x, "import")
    note("import page before any omic is saved", messages(x))
    page <- function() substr(js(x, "(document.getElementById('integration_workflow-import-scan_summary')||{}).innerText||''"), 1L, 500L)
    note("scan text before", page())
    seed_project(x)
    tab(x, "alignment"); tab(x, "import")
    note("scan text after four omics were saved, page opened again", page())
    shot(x, "import_after_saving", "the Import page opened after four omics were saved")
    click(x, "integration-import-rescan", 60); settle(x, 60, 2500)
    note("scan text after Search again", page())
  })
  step("import", note("first import", c(import(x), list(page = messages(x)))))
  step("confirm", { tab(x, "alignment"); click(x, "integration-alignment-confirm", 60); note("confirmed", text_of(x, "integration-alignment-confirmed")) })
  trained <- step("train", { tab(x, "model"); note("training", busy_seen(x, "integration-model-run", 1500, 1)); note("model", list(status = text_of(x, "integration-model-run-status"), stepper = stepper(x))) })

  # integ-05: the record without saved results
  step("record without saved results", {
    tab(x, "record")
    note("record page before", messages(x))
    note("record saved", busy_seen(x, "integration-record-save", 300))
    note("record page after, results NOT saved", list(page = messages(x), stepper = stepper(x)))
    shot(x, "record_without_results", "saved the record without saving the results")
    note("files", as.list(report_text(x, "unsaved")))
  })
  step("record with saved results", {
    tab(x, "results")
    # integ-19: the note about Factor1 with all factors and with Factor2 only
    note("limitations, all factors", text_of(x, "integration-results-advisories"))
    note("results saved", busy_seen(x, "integration-results-save", 600))
    tab(x, "record")
    note("record saved again", busy_seen(x, "integration-record-save", 300))
    note("record page after, results saved", list(page = messages(x), stepper = stepper(x)))
    note("files", as.list(report_text(x, "saved")))
  })

  # integ-03: a corrected sample table after the model
  step("new sample table", {
    tab(x, "alignment")
    table <- match_template(x)
    rna <- table$omic == "transcriptomics"
    swap <- c(KO_1 = "KO_2", KO_2 = "KO_1")
    hit <- rna & table$biological_sample %in% names(swap)
    table$biological_sample[hit] <- swap[table$biological_sample[hit]]
    file <- write_table(table, tempfile(fileext = ".tsv"))
    note("upload of a corrected table", upload(x, file))
    note("steps after the upload", stepper(x))
    shot(x, "table_in_use", "a corrected sample table uploaded")
    click(x, "integration-alignment-confirm", 60)
    note("confirmed again", text_of(x, "integration-alignment-confirmed"))
    note("steps after confirming the new table", stepper(x))
    tab(x, "model")
    note("Model page", list(run_status = text_of(x, "integration-model-run-status"), matching = text_of(x, "integration-model-matching")))
    shot(x, "model_after_new_table", "Model after a new sample table")
    tab(x, "results")
    note("Results page", list(status = text_of(x, "integration-results-status"), saved = text_of(x, "integration-results-saved")))
    tab(x, "record")
    note("Record page", messages(x))
    busy_seen(x, "integration-record-save", 300)
    note("record saved after the new table", messages(x))
    note("files", as.list(report_text(x, "newtable")))
  })
  # integ-04: a second import
  step("second import", {
    tab(x, "import")
    note("import page before the second press", list(page = messages(x), stepper = stepper(x)))
    note("second import", busy_seen(x, "integration-import-commit", 120))
    note("after the second import", list(page = messages(x), stepper = stepper(x)))
    shot(x, "second_import", "pressed Import selected data again")
    tab(x, "alignment")
    note("sample matching after the second import", list(confirmed = text_of(x, "integration-alignment-confirmed"), match = text_of(x, "integration-alignment-match-status")))
    tab(x, "model")
    note("model after the second import", list(run = text_of(x, "integration-model-run-status"), status = text_of(x, "integration-model-status")))
    shot(x, "model_after_second_import", "Model after a second import")
  })
  stop_app(x)
}

seed_project <- function(x) {
  corpus <- normalizePath(file.path("tests", "testdata", "integration", "corpus"))
  base <- h$e2e_project_base_dir(x$project_root, x$label)
  for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
    target <- file.path(base, "integration", omic)
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    file.copy(list.files(file.path(corpus, omic), full.names = TRUE), target)
  }
}

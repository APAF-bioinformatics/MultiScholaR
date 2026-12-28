library(testthat)
for (omic in "lipidomics") local({
  omic <- omic
  test_that(paste("a failed folder import after a loaded session; a data import over a saved design", omic), {
    skip_if_no_e2e_browser()
    family <- .uxe_family(omic)
    label <- paste0("AUDSESS2", substr(omic, 1, 3))
    app <- .uxe_window(omic, label)
    driver <- app$driver
    say <- function(...) message("AUJ ", omic, " | ", ...)
    sums <- function(dir = app$source_dir) { f <- list.files(dir); f <- f[!dir.exists(file.path(dir, f))]; s <- tools::md5sum(file.path(dir, f)); names(s) <- f; s }
    differ <- function(a, b) { n <- union(names(a), names(b)); r <- n[!vapply(n, function(i) identical(unname(a[i]), unname(b[i])), NA)]; if (length(r)) paste(r, collapse = ",") else "none" }
    marks <- function() { d <- e2e_state_digest(driver); paste(vapply(c("setup_import", "design_matrix", "quality_control", "normalization", "differential_analysis", "session_summary"),
      function(s) paste0(s, "=", tryCatch(e2e_digest_step_status(d, omic, s), error = function(e) "?")), ""), collapse = " ") }
    options_now <- function() { v <- driver$get_values(input = TRUE)$input; v <- v[grepl("norm|-da-|differential", names(v)) & !grepl("_rows_|_cell|_search|_state|_columns|btn|clicked|click|shinyFiles", names(v))]
      vapply(v, function(i) paste(utils::capture.output(utils::str(i, give.attr = FALSE)), collapse = ""), "") }
    folder_import <- function(dir) {
      app$tab("design"); app$clear(); .uxe_watch(app)
      e2e_click_input_id(driver, app$input("design", "show_import_modal"), timeout = 120000L)
      e2e_wait_for_input_id(driver, app$input("design", "import_dir"), timeout = 120000L)
      e2e_set_input_and_idle(driver, app$input("design", "import_dir"), dir, timeout = 60000L)
      e2e_click_input_id(driver, app$input("design", "confirm_import"), timeout = 120000L)
      Sys.sleep(4)
      app$press(app$input("design", "confirm_design_resave"))
      Sys.sleep(10); e2e_wait_for_idle(driver, timeout = 600000L)
      as.character(driver$get_js("window.__seen.join(' | ')"))
    }
    e2e_with_failure_artifacts(driver, label, {
      family$analyse(app)
      .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json"))
      Sys.sleep(8); e2e_wait_for_idle(driver, timeout = 600000L)
      session <- .uxe_copy(app, "[.]msdia[.]tar$", "session_a.msdia.tar")
      # the folder to import: this design with the reverse comparison and values times 7
      other <- file.path(e2e_project_base_dir(app$root, label), "other_design"); dir.create(other)
      files <- list.files(app$source_dir, "^(design_matrix.tab|data_cln_.*[.]tab|assay_manifest.txt|column_mapping.json|manifest.json|config.ini)$", full.names = TRUE)
      stopifnot(all(file.copy(files, other)))
      line <- app$saved()[[1L]]; pair <- strsplit(sub("^.*=", "", line), "-", fixed = TRUE)[[1L]]
      writeLines(paste(rev(pair), collapse = "-"), file.path(other, "contrast_strings.tab"))
      runs <- utils::read.delim(file.path(other, "design_matrix.tab"))$Run
      for (f in list.files(other, "^data_cln_", full.names = TRUE)) { t <- utils::read.delim(f, check.names = FALSE); for (r in intersect(runs, names(t))) t[[r]] <- t[[r]] * 7
        utils::write.table(t, f, sep = "\t", row.names = FALSE, quote = FALSE) }
      # session loaded after another comparison was saved
      app$type(rev(family$pair)); app$save()
      app$load(session); .uxe_confirm(app)
      app$tab("norm"); app$tab("de")
      before <- list(files = sums(), marks = marks(), listed = app$listed(), options = options_now())
      say("before: ", before$marks)
      stores <- list.files(app$source_dir, "^[.]dia-native-", all.files = TRUE, full.names = TRUE)
      dirs <- unlist(lapply(stores, list.dirs))
      Sys.chmod(dirs, "0500")
      said <- folder_import(other)
      Sys.chmod(dirs, "0700")
      say("failed import said: ", said)
      app$tab("norm"); app$tab("de")
      after <- list(files = sums(), marks = marks(), listed = app$listed(), options = options_now())
      say("files changed: ", differ(before$files, after$files))
      say("marks after: ", after$marks, " same: ", identical(before$marks, after$marks))
      say("comparisons same: ", identical(before$listed, after$listed), " now ", after$listed)
      n <- union(names(before$options), names(after$options)); d <- n[!vapply(n, function(i) identical(unname(before$options[i]), unname(after$options[i])), NA)]
      say("options changed: ", if (length(d)) paste(d, before$options[d], "->", after$options[d], collapse = " ;; ") else "none")
      app$tab("norm"); app$clear(); .uxe_watch(app)
      e2e_click_testid(driver, paste0(.uxe_prefix[[omic]], "-norm-export-session"), timeout = 120000L)
      Sys.sleep(12); e2e_wait_for_idle(driver, timeout = 600000L)
      say("export after the failed import said: ", as.character(driver$get_js("window.__seen.join(' | ')")))
      # (b)
      saved_files <- sums(); held <- lapply(list.files(app$source_dir, "^data_cln_", full.names = TRUE), readLines)
      lines <- readLines(family$seed, warn = FALSE)
      changed <- file.path(tempfile("changed"), basename(family$seed)); dir.create(dirname(changed)); writeLines(lines[-length(lines)], changed)
      app$clear(); .uxe_watch(app)
      family$import(app, changed)
      Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
      say("new data import said: ", as.character(driver$get_js("window.__seen.join(' | ')")), " || still shown: ", app$said())
      say("marks: ", marks())
      say("files changed by the import: ", differ(saved_files, sums()))
      app$tab("design"); say("design page text: ", substr(gsub("\\s+", " ", as.character(driver$get_js("(document.querySelector('.tab-pane.active .tab-pane.active')||document.body).innerText"))), 1, 900))
      # what can be pressed with no design saved for the new data
      for (tab in c("qc", "norm", "de", "summary")) {
        r <- tryCatch({ app$tab(tab); app$clear(); .uxe_watch(app)
          for (id in switch(tab, summary = c("copy_to_publication", "save_workflow_args"), character())) app$press(app$input("summary", id))
          Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 240000L); as.character(driver$get_js("window.__seen.join(' | ')")) }, error = function(e) paste("tab not reached:", substr(conditionMessage(e), 1, 150)))
        say("tab ", tab, ": ", r)
      }
      say("files changed after trying the tabs: ", differ(saved_files, sums()))
      # the window is closed without a save; the project is opened again
      e2e_stop_driver(driver)
    })
    again <- .uxe_window(omic, label)
    app <- again; driver <- app$driver
    e2e_with_failure_artifacts(driver, paste0(label, "again"), {
      say("project opened again, said: ", app$said())
      e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
      Sys.sleep(10); e2e_wait_for_idle(driver, timeout = 240000L)
      say("after Use Existing Project, said: ", app$said())
      say("import of the project's own folder said: ", folder_import(app$source_dir))
      say("files changed: ", differ(saved_files, sums()), " | tables as saved with the design: ",
        identical(held, lapply(list.files(app$source_dir, "^data_cln_", full.names = TRUE), readLines)))
      say("listed: ", app$listed(), " | marks ", marks())
      ini <- file.path(app$source_dir, "config.ini")
      text <- readLines(ini, warn = FALSE); writeLines(text[!grepl("formula_string|saved", text)], ini); Sys.chmod(ini, "0444")
      say("own folder, config.ini cannot be written, said: ", folder_import(app$source_dir), " || shown: ", app$said())
      say("then marks ", marks(), " | formula lines in config.ini: ", paste(grep("formula", readLines(ini, warn = FALSE), value = TRUE), collapse = " / "))
      Sys.chmod(ini, "0644")
    })
    succeed()
  })
})

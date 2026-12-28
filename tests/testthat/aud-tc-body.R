# Independent audit (throwaway branch): correlation threshold after a load; protein counts of study_parameters.txt.
library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
tc_bad <- new.env(); tc_bad$list <- character()
tc_soft <- function(ok, what) { cat("\nTC |", if (isTRUE(ok)) "OK" else "DIFFERS", "|", what, "\n"); if (!isTRUE(ok)) tc_bad$list <- c(tc_bad$list, what) }
tc_seen <- function(driver) substr(paste(unlist(driver$get_js("window.__seen||[]")), collapse = " | "), 1L, 1500L)
# press Load until the page answers
tc_load <- function(driver, family, omic, archive, case) {
  .uxn_watch(driver)
  e2e_switch_workflow_tab(driver, omic, family$da_tab, timeout = 240000L)
  if (!identical(omic, "proteomics")) { e2e_upload_file(driver, e2e_input_id(omic, "da", "session_archive_standard"), archive); tc_idle(driver) }
  for (press in 1:4) {
    said <- ""; tc_clear(driver); .uxn_watch(driver); tc_idle(driver, 4)
    e2e_click_da_load_session(driver, omic)
    until <- Sys.time() + 90
    while (!grepl("Session of [0-9: -]+ loaded|Session loaded successfully|Next: press 'Run D", said) && Sys.time() < until) {
      Sys.sleep(1)
      for (id in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf("var b=document.getElementById(%s); if (b) b.click(); true", tc_js(e2e_input_id(omic, "da", id))))
      said <- tc_seen(driver)
    }
    cat("\nTC | LOAD |", case, "| press", press, "|", said, "\n")
    if (grepl("Session of [0-9: -]+ loaded|Session loaded successfully|Next: press 'Run D", said)) { tc_idle(driver); return(invisible(TRUE)) }
  }
  stop("the load did not finish")
}
# answer the Undo question
tc_undo_yes <- function(driver) { Sys.sleep(2); hit <- driver$get_js("(function(){var b=document.querySelector('.modal-footer .btn-warning'); if(b) b.click(); return !!b;})()")
  cat("\nTC | UNDO ANSWERED |", isTRUE(hit), "\n"); tc_idle(driver, 8) }
tc_js <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE)
tc_notes <- function(driver) as.character(driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification,.modal-body')).map(function(e){return e.innerText;}).join(' || ')"))
tc_clear <- function(driver) driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
tc_idle <- function(driver, seconds = 5) { Sys.sleep(seconds); e2e_wait_for_idle(driver, timeout = 600000L) }
tc_norm <- function(id) e2e_input_id("proteomics", "norm", id)
tc_head <- function(driver) { d <- e2e_state_digest(driver, timeout = 60000L)
  paste(e2e_digest_r6_current_state(d, "proteomics"), collapse = "") }

# study_parameters.txt and analysis_record.json written afresh by the Summary's button; the lines they hold
tc_save <- function(driver, omic, paths, label) {
  prot <- identical(omic, "proteomics")
  tc_clear(driver)
  files <- file.path(paths$source_dir, c("study_parameters.txt", "analysis_record.json")); unlink(files)
  e2e_switch_workflow_tab(driver, omic, if (prot) "session_summary" else "summary", timeout = 240000L)
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), gsub("[^A-Za-z0-9]+", "-", label), timeout = 60000L)
  driver$get_js(sprintf("var b=document.querySelector('[data-testid=\"%s-summary-save-args\"]'); if(b) b.click(); !!b",
    c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab")[[omic]]))
  until <- Sys.time() + 120
  while (!all(file.exists(files)) && Sys.time() < until) Sys.sleep(1)
  tc_idle(driver, 3)
  if (!file.exists(files[[1L]])) { cat("\nTC | SAVE |", label, "| no file; page says:", substr(tc_notes(driver), 1L, 500L), "\n"); return(character()) }
  readLines(files[[1L]], warn = FALSE)
}
tc_ids <- function(file) {
  table <- utils::read.delim(file, check.names = FALSE, colClasses = "character", quote = "")
  column <- grep("^(uniprot_acc|Protein[._ ]?(Ids?|Group|IDs?)|Majority)", names(table), value = TRUE)[1L]
  if (is.na(column)) column <- names(table)[[1L]]
  c(rows = nrow(table), proteins = length(unique(table[[column]])))
}
# what the file says, against the tables on disk counted here
tc_counts <- function(driver, paths, label, has_da) {
  lines <- tc_save(driver, "proteomics", paths, label)
  said <- grep("Proteins after|Final proteins", lines, value = TRUE)
  cat("\nTC | COUNTS |", label, "| head:", tc_head(driver), "| file says:", paste(said, collapse = " ; "), "\n")
  da <- list.files(paths$da_output_dir, "long_annot.*[.]tsv$|[.]tsv$", recursive = TRUE, full.names = TRUE)
  for (f in da) cat("TC | TABLE |", label, "| DA", basename(f), "|", tc_ids(f), "\n")
  qc <- list.files(file.path(paths$results_dir, "protein_qc"), "[.]tsv$", recursive = TRUE, full.names = TRUE)
  for (f in qc) cat("TC | TABLE |", label, "|", basename(f), "|", format(file.mtime(f)), "|", try(tc_ids(f), silent = TRUE), "\n")
  pick <- function(what) { x <- grep(what, said, value = TRUE); if (length(x)) as.integer(sub(".*: ", "", x)) else NA_integer_ }
  out <- list(qc = pick("after QC"), ruv = pick("after RUV"), final = pick("Final"),
    da = if (has_da && length(da)) unique(vapply(da, function(f) tc_ids(f)[["proteins"]], 0L)))
  tc_soft(if (has_da) identical(out$final, as.integer(out$da)) else is.na(out$final), paste(label, "stated final", out$final, "| DA table", paste(out$da, collapse = ",")))
  cat("TC | RECORD |", label, "|", paste(grep("tested_proteins|no_corrected|ruv_design", lines, value = TRUE), collapse = " ; "), "\n")
  if (has_da && length(da)) {
    x <- utils::read.delim(da[[1L]], check.names = FALSE, colClasses = "character", quote = "")
    ruv_file <- grep("ruv_normalised_results", qc, value = TRUE)
    if (length(ruv_file)) { y <- utils::read.delim(ruv_file[[1L]], check.names = FALSE, colClasses = "character", quote = "")
      extra <- x[!x[[1L]] %in% y[[1L]] & !x[[1L]] %in% unlist(y[1:2]), , drop = FALSE]
      cat("TC | NOT IN RUV TABLE |", label, "|", nrow(extra), "|", names(x)[1:12], "\n")
      for (i in seq_len(min(3L, nrow(extra)))) cat("TC | EXTRA |", paste(names(x), unlist(extra[i, ]), sep = "=")[grep("p_?val|fdr|log2|acc|Prot|comparison", names(x), ignore.case = TRUE)], "\n") }
  }
  # the report templates' own readers
  if (length(lines)) for (case in list(c("DIANN_report.rmd", "ExtractStudyParametersNew"), c("LFQ_report.rmd", "ExtractStudyParametersLFQ"),
    c("TMT_report.rmd", "ExtractStudyParametersTMT"))) {
    seen <- tryCatch({
      code <- tempfile(fileext = ".R"); env <- new.env(parent = asNamespace("MultiScholaR"))
      utils::capture.output(knitr::purl(system.file("reports", "proteomics", case[[1L]], package = "MultiScholaR"), output = code, quiet = TRUE))
      for (e in parse(code)) if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function"))) eval(e, env)
      n <- env[[case[[2L]]]](env$ReadStudyParamsNew(file.path(paths$source_dir, "study_parameters.txt")))
      paste(c(qc = n$protein_count_qc, ruv = n$protein_count_ruv, final = n$protein_count_final), collapse = " ")
    }, error = function(e) paste("not read:", conditionMessage(e)))
    cat("TC | REPORT |", label, "|", case[[1L]], "|", seen, "\n")
  }
  out
}
tc_da <- function(driver, paths) {
  old <- list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE, full.names = TRUE); unlink(old)
  tc_clear(driver)
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression", timeout = 240000L)
  e2e_click_da_run(driver, "proteomics")
  e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 240000L)
  until <- Sys.time() + 600
  while (!length(list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE)) && Sys.time() < until) Sys.sleep(1)
  tc_idle(driver)
}
tc_filter_tab <- function(driver, omic) {
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "normalization" else "norm", timeout = 240000L)
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
  tc_idle(driver)
}

# ---- counts --------------------------------------------------------------------------------------------------------
tc_count_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  limpa <- identical(lane_id, "prot_dia_limpa"); lane <- read_e2e_manifest()[[lane_id]]
  tag <- gsub("[^a-z]", "", lane_id); family <- .uxn_prot(lane_id)
  root <- file.path(tempdir(), paste0("AUDTC-", tag, "-", Sys.getpid())); dir.create(root, recursive = TRUE)
  paths <- family$paths(root, "TC-a"); file <- family$seed
  ruv <- list(norm = list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2))
  driver <- .uxn_start("proteomics", "TC-a", root)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  first <- second <- NULL
  e2e_with_failure_artifacts(driver, "TC-a", {
    family$analyse(driver, file, paths, ready = function(driver) .uxn_choose(driver, "proteomics", ruv))
    first <- tc_counts(driver, paths, paste(tag, "1 run with RUV"), TRUE)
    tc_soft(!is.na(first$ruv), "count after RUV stated")
    .uxn_export_again(driver, "proteomics", paths, family$export)
    kept <- file.path(root, "kept"); dir.create(kept)
    all <- .uxn_archives(paths); archive <- all[[which.max(as.numeric(file.mtime(all)))]]
    file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), kept)
    # Undo of the normalisation
    tc_clear(driver)
    e2e_switch_workflow_tab(driver, "proteomics", "normalization", timeout = 240000L)
    e2e_click_input_id(driver, tc_norm("reset_normalization"), timeout = 240000L); tc_idle(driver, 8)
    cat("\nTC | SAID | reset |", substr(tc_notes(driver), 1L, 500L), "\n")
    none <- tc_counts(driver, paths, paste(tag, "2 after the Reset"), FALSE)
    tc_soft(is.na(none$ruv), "no RUV count after the Reset")
    # a stricter quality control, so that fewer proteins are left
    qc <- function(id) e2e_input_id("proteomics", "qc", id)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control", timeout = 240000L)
    if (limpa) {
      e2e_set_input_and_idle(driver, qc("qc_tabs_lfq"), "Protein QC", timeout = 240000L)
      e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), "Peptide Count Filter", timeout = 240000L)
      .uxn_watch(driver)
      e2e_click_input_id(driver, qc("protein_qc-peptide_count-revert_peptide_count"), timeout = 240000L); tc_undo_yes(driver)
      for (one in list(c("num_peptides_per_protein_thresh", 3), c("num_peptidoforms_per_protein_thresh", 6))) e2e_set_input_and_idle(driver, qc(paste0("protein_qc-peptide_count-", one[[1L]])), as.numeric(one[[2L]]), timeout = 60000L)
      e2e_click_input_id(driver, qc("protein_qc-peptide_count-apply_peptide_count"), timeout = 240000L); tc_idle(driver, 10)
    } else {
      e2e_set_input_and_idle(driver, qc(if (identical(lane_id, "prot_dia")) "qc_tabs_lfq" else "qc_tabs_tmt"), "Protein QC", timeout = 240000L)
      .uxn_watch(driver)
      for (undo in list(c("Protein Replicate Filter", "replicate_filter-revert_protein_replicate_filter"), c("Duplicate Removal", "duplicate_removal-revert_duplicate_removal"), c("Protein Intensity Filter", "intensity_filter-revert_protein_intensity_filter"))) {
        e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), undo[[1L]], timeout = 240000L)
        e2e_click_input_id(driver, qc(paste0("protein_qc-", undo[[2L]])), timeout = 240000L); tc_undo_yes(driver)
      }
      cat("\nTC | UNDONE | head:", tc_head(driver), "\n")
      for (step in e2e_prot_protein_qc_steps(driver, 240000L)[2:4]) {
        e2e_set_input_and_idle(driver, qc("protein_qc-protein_filter_tabs"), step$tab, timeout = 240000L)
        if (is.function(step$configure)) step$configure()
        if (identical(step$state, "protein_intensity_filtered")) {
          e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-proteins_intensity_cutoff_percentile"), 60, timeout = 240000L)
          e2e_set_input_and_idle(driver, qc("protein_qc-intensity_filter-use_strict_mode"), TRUE, timeout = 240000L)
        }
        (if (identical(step$state, "protein_replicate_filtered")) e2e_trigger_action_input_id else e2e_click_input_id)(driver, qc(step$action), timeout = 240000L)
        tc_idle(driver, 10)
      }
    }
    cat("\nTC | SAID | stricter QC | head:", tc_head(driver), "|", tc_seen(driver), "\n")
    # the second normalisation, without RUV; stopped before the filter first
    e2e_switch_workflow_tab(driver, "proteomics", "normalization", timeout = 240000L)
    .uxn_choose(driver, "proteomics", list(norm = list(ruv_design = "none"))); tc_clear(driver)
    e2e_click_testid(driver, "prot-norm-run", timeout = 240000L); tc_idle(driver, 10)
    pending <- tc_counts(driver, paths, paste(tag, "3 second run, filter pending"), FALSE)
    tc_soft(is.na(pending$ruv), "no RUV count while the filter is pending")
    tc_filter_tab(driver, "proteomics")
    e2e_click_input_id(driver, tc_norm("skip_correlation_filter"), timeout = 240000L); tc_idle(driver, 8)
    if (limpa) { e2e_click_optional_input_id(driver, tc_norm("apply_ruv_covariates"), timeout = 120000L); tc_idle(driver, 8) }
    cat("\nTC | SAID | second run | head:", tc_head(driver), "|", substr(tc_notes(driver), 1L, 500L), "\n")
    tc_da(driver, paths)
    second <- tc_counts(driver, paths, paste(tag, "4 second run without RUV"), TRUE)
    tc_soft(is.na(second$ruv), "no RUV count for the run without RUV"); tc_soft(isTRUE(second$final < first$final), "the second run has fewer proteins")
  })
  # the first run's session in an empty project
  loaded <- family$paths(root, "TC-b"); other <- .uxn_start("proteomics", "TC-b", root)
  on.exit(e2e_stop_driver(other), add = TRUE)
  e2e_with_failure_artifacts(other, "TC-b", {
    dir.create(loaded$source_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(list.files(file.path(root, "kept"), full.names = TRUE), loaded$source_dir); guiEntryInstallUniprotCache(loaded)
    tc_load(other, family, "proteomics", NULL, "run 1")
    tc_da(other, loaded)
    again <- tc_counts(other, loaded, paste(tag, "5 loaded session of run 1"), TRUE)
    tc_soft(identical(again[c("qc", "ruv", "final")], first[c("qc", "ruv", "final")]), "the loaded session states run 1's counts")
  })
  expect_identical(tc_bad$list, character())
}

# ---- threshold -----------------------------------------------------------------------------------------------------
# where the app that MAKES the sessions is read from: this tree, or a clone of 6fec0c6c made on the runner
tc_old_tree <- function() {
  to <- file.path(tempdir(), "tree-6fec0c6c"); dir.create(to)
  run <- function(...) { out <- system2("git", c("-C", to, ...), stdout = TRUE, stderr = TRUE)
    if (length(attr(out, "status"))) stop(paste(utils::tail(out, 5), collapse = "\n")) }
  run("init", "-q"); run("fetch", "-q", "--depth", "1", "https://github.com/APAF-bioinformatics/MultiScholaR.git", "6fec0c6c98b3bf8bc99dd74167427e4d1c9d7fdf")
  run("checkout", "-q", "FETCH_HEAD")
  pkgbuild::compile_dll(to, quiet = TRUE)
  cat("\nTC | OLD TREE |", system2("git", c("-C", to, "rev-parse", "HEAD"), stdout = TRUE), "\n")
  to
}
tc_shown <- function(driver, omic) {
  tc_filter_tab(driver, omic)
  id <- e2e_input_id(omic, "norm", "min_pearson_correlation_threshold")
  unlist(jsonlite::fromJSON(driver$get_js(sprintf(paste0("(function(){var id=%s; return JSON.stringify({",
    "slider: $(document.getElementById(id)).data('ionRangeSlider').result.from, ",
    "box: parseFloat($('input.slider-number[data-slider=\"'+id+'\"]').val())});})()"), tc_js(id)))))
}
tc_threshold_journey <- function(lane_id, old = FALSE) {
  skip_if_no_e2e_browser()
  prot <- startsWith(lane_id, "prot"); limpa <- identical(lane_id, "prot_dia_limpa")
  family <- if (prot) .uxn_prot(lane_id) else .uxn_wide(lane_id); omic <- family$omic
  norm <- function(id) e2e_input_id(omic, "norm", id)
  root <- file.path(tempdir(), paste0("AUDTH-", gsub("[^a-z]", "", lane_id), old, "-", Sys.getpid())); dir.create(root, recursive = TRUE)
  paths <- family$paths(root, "TH-a"); kept <- list()
  if (old) Sys.setenv(AUD_PROJECT_DIR = tc_old_tree())
  driver <- .uxn_start(omic, "TH-a", root)
  Sys.unsetenv("AUD_PROJECT_DIR")
  keep <- function(case) {
    if (old && !prot) { # 6fec0c6c saves these omics as .rds
      rds <- function() list.files(paths$source_dir, "filtered_session_data_[0-9_]+[.]rds$", full.names = TRUE)
      before <- rds(); e2e_switch_workflow_tab(driver, omic, "norm", timeout = 240000L); family$export(driver)
      until <- Sys.time() + 300; while (!length(setdiff(rds(), before)) && Sys.time() < until) Sys.sleep(1)
      tc_idle(driver); new <- setdiff(rds(), before); stopifnot(length(new) > 0L)
      folder <- file.path(root, case); dir.create(folder); file.copy(new[[1L]], folder); kept[[case]] <<- file.path(folder, basename(new[[1L]]))
      x <- readRDS(kept[[case]]); cat("\nTC | RDS |", case, "| state", x$r6_current_state_name, "| correlation_threshold", x$correlation_threshold, "\n")
      return(invisible())
    }
    .uxn_export_again(driver, omic, paths, family$export)
    folder <- file.path(root, case); dir.create(folder)
    all <- .uxn_archives(paths); archive <- all[[which.max(as.numeric(file.mtime(all)))]]
    stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), folder)))
    kept[[case]] <<- file.path(folder, basename(archive))
  }
  refilter <- function(value) {
    tc_filter_tab(driver, omic); tc_clear(driver)
    if (is.null(value)) e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = 240000L) else {
      e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), value, timeout = 240000L)
      e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = 240000L)
    }
    tc_idle(driver, 10)
    if (limpa) { e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 240000L); tc_idle(driver, 10) }
    cat("\nTC | REFILTER |", if (is.null(value)) "skip" else value, "|", substr(tc_notes(driver), 1L, 300L), "\n")
  }
  e2e_with_failure_artifacts(driver, "TH-a", {
    family$analyse(driver, family$seed, paths)
    refilter(0.3); keep("v03"); refilter(0); keep("zero"); refilter(0.3); refilter(NULL); keep("skipped")
  })
  e2e_stop_driver(driver)
  want <- c(v03 = 0.3, zero = 0, skipped = 0.5)
  here <- if (prot) family$paths(root, "TH-b") else paths
  driver <- .uxn_start(omic, if (prot) "TH-b" else "TH-a", root, reopen = !prot)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  # all in one window: a second session after the first, in each order
  e2e_with_failure_artifacts(driver, "TH-b", for (case in c("v03", "skipped", "zero", "skipped", "v03")) {
    tc_clear(driver)
    if (prot) {
      dir.create(here$source_dir, recursive = TRUE, showWarnings = FALSE)
      file.copy(list.files(dirname(kept[[case]]), full.names = TRUE), here$source_dir, overwrite = TRUE)
      guiEntryInstallUniprotCache(here)
    }
    tc_load(driver, family, omic, kept[[case]], case)
    seen <- tc_shown(driver, omic)
    cat("\nTC | THRESHOLD |", lane_id, "| made by", if (old) "6fec0c6c" else "head", "|", case, "| slider", seen[["slider"]], "| box", seen[["box"]], "\n")
    tc_soft(isTRUE(all.equal(unname(seen), rep(want[[case]], 2L))), paste("slider and box for", case, "are", want[[case]]))
    if (prot) tc_da(driver, here)
    if (!prot) { e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L); e2e_click_da_run(driver, omic, timeout = 240000L); tc_idle(driver, 20) }
    lines <- tc_save(driver, omic, here, paste("th", case))
    cat("TC | FILE |", case, "|", paste(grep("orrelation.*[Tt]hreshold|threshold.*orrelation|pearson-|pearson_selection|norm_complete", lines, value = TRUE), collapse = " ; "), "\n")
    if (!prot) { cat("TC | PROTEIN LINES |", omic, "|", length(lines), "lines |", paste(grep("[Pp]roteins", lines, value = TRUE), collapse = " ; "), "\n")
      tc_soft(!any(grepl("Final proteins|Protein Filtering Summary", lines)), "no protein count in another omic's file") }
    said <- grep("min_pearson_correlation_threshold|Min Pearson Correlation Threshold", lines, value = TRUE)
    if (identical(case, "skipped")) tc_soft(length(lines) > 0L && !any(grepl("0[.]5", said)), "the file states no 0.5 for a skipped filter") else
      tc_soft(any(grepl(paste0("[:=] *", want[[case]], "$"), said)), paste("the file states", want[[case]]))
    # the session exported again from the loaded one: what its record says of the filter
    if (FALSE) { # shown in audittc-r2; an own export followed by files copied over it is refused
      .uxn_export_again(driver, omic, here, family$export)
      all <- .uxn_archives(here); archive <- all[[which.max(as.numeric(file.mtime(all)))]]
      tc_soft(reportFilterSkipped(here$source_dir), "the record says skipped")
      text <- list.files(here$source_dir, "summary.*[.]txt$", full.names = TRUE)
      for (f in text) cat("TC | SUMMARY |", basename(f), "|", paste(grep("orrelation", readLines(f, warn = FALSE), value = TRUE), collapse = " ; "), "\n")
    }
  })
  # the next analysis: normalised again after the load of a skipped session; no filter is applied by itself
  if (prot) e2e_with_failure_artifacts(driver, "TH-next", {
    file.copy(list.files(dirname(kept$skipped), full.names = TRUE), here$source_dir, overwrite = TRUE)
    tc_load(driver, family, omic, kept$skipped, "skipped, next run"); tc_clear(driver)
    e2e_switch_workflow_tab(driver, omic, "normalization", timeout = 240000L)
    e2e_click_testid(driver, "prot-norm-run", timeout = 240000L); tc_idle(driver, 10)
    head <- tc_head(driver); cat("\nTC | NEXT | head after the run:", head, "\n")
    tc_soft(!identical(head, "correlation_filtered"), "no filter is applied by itself after a new run")
  })
  expect_identical(tc_bad$list, character())
}

# ---- what the export summary says of the filter: applied 0.3, applied 0, skipped; exported at once and after a load ----
tc_said <- function(paths, label, case) {
  f <- list.files(paths$source_dir, "summary.*[.]txt$", full.names = TRUE)
  lines <- unlist(lapply(f, function(x) grep("orrelation [Tt]hreshold", readLines(x, warn = FALSE), value = TRUE)))
  cat("\nTC | SUMMARY |", label, "|", case, "|", paste(basename(f), collapse = ","), "|", paste(lines, collapse = " ; "), "\n")
  good <- length(lines) == 1L && if (identical(case, "skipped")) grepl("skipped", lines) else grepl(paste0(": ", c(v03 = 0.3, zero = 0)[[case]], "$"), lines)
  tc_soft(good, paste(label, case, "summary:", paste(lines, collapse = " ; ")))
}
tc_skiptext_journey <- function(lane_id) {
  skip_if_no_e2e_browser()
  prot <- startsWith(lane_id, "prot"); limpa <- identical(lane_id, "prot_dia_limpa")
  family <- if (prot) .uxn_prot(lane_id) else .uxn_wide(lane_id); omic <- family$omic
  norm <- function(id) e2e_input_id(omic, "norm", id)
  root <- file.path(tempdir(), paste0("AUDSK-", gsub("[^a-z]", "", lane_id), "-", Sys.getpid())); dir.create(root, recursive = TRUE)
  paths <- family$paths(root, "SK-a"); kept <- list()
  export <- function(driver, paths, case, folder = NULL) {
    unlink(list.files(paths$source_dir, "summary.*[.]txt$", full.names = TRUE))
    .uxn_export_again(driver, omic, paths, family$export); tc_idle(driver)
    all <- .uxn_archives(paths); archive <- all[[which.max(as.numeric(file.mtime(all)))]]
    if (is.null(folder)) return(invisible(archive))
    dir.create(folder)
    stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), folder)))
    kept[[case]] <<- file.path(folder, basename(archive))
  }
  driver <- .uxn_start(omic, "SK-a", root)
  e2e_with_failure_artifacts(driver, "SK-a", {
    family$analyse(driver, family$seed, paths)
    for (case in c("v03", "zero", "skipped")) {
      tc_filter_tab(driver, omic); tc_clear(driver)
      # the slider stands at 0.3 when Skip is pressed
      e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), if (identical(case, "zero")) 0 else 0.3, timeout = 240000L)
      e2e_click_input_id(driver, norm(if (identical(case, "skipped")) "skip_correlation_filter" else "apply_correlation_filter"), timeout = 240000L)
      tc_idle(driver, 10)
      if (limpa) { e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = 240000L); tc_idle(driver, 10) }
      export(driver, paths, case, file.path(root, case)); tc_said(paths, "exported at once", case)
    }
  })
  e2e_stop_driver(driver)
  load_one <- function(case, label, old = FALSE, again = TRUE) {
    here <- if (prot) family$paths(root, label) else paths
    if (old) Sys.setenv(AUD_PROJECT_DIR = tc_old)
    one <- .uxn_start(omic, if (prot) label else "SK-a", root, reopen = !prot)
    Sys.unsetenv("AUD_PROJECT_DIR"); on.exit(e2e_stop_driver(one), add = TRUE)
    e2e_with_failure_artifacts(one, label, {
      if (prot) { dir.create(here$source_dir, recursive = TRUE, showWarnings = FALSE)
        file.copy(list.files(dirname(kept[[case]]), full.names = TRUE), here$source_dir, overwrite = TRUE); guiEntryInstallUniprotCache(here) }
      tc_load(one, family, omic, kept[[case]], paste(label, case))
      if (again) { export(one, here, case); tc_said(here, "loaded and exported again", case) }
    })
  }
  for (case in c("v03", "zero", "skipped")) load_one(case, paste0("SK-", case))
  if (prot) {
    tc_old <- tc_old_tree()
    for (case in c("zero", "skipped")) { ok <- tryCatch({ load_one(case, paste0("SKo-", case), old = TRUE, again = FALSE); TRUE }, error = function(e) conditionMessage(e))
      cat("\nTC | OLD APP LOADS |", case, "|", substr(paste(ok), 1L, 400L), "\n"); tc_soft(isTRUE(ok), paste("6fec0c6c loads the head's session,", case)) }
  }
  expect_identical(tc_bad$list, character())
}

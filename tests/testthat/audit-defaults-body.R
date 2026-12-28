# Audit tooling only (throwaway branch). Synthetic fixtures. Reuses the drivers of uxn-newdata-body.R.
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
.aud_ids <- c(.uxn_options, "auto_percentage_step", "separation_metric", "adaptive_k_penalty")
# The option helpers of the lanes set options themselves before a run; here the page's own options are used.
.aud_helpers <- c("e2e_run_prot_dia_limpa_normalization_export", "e2e_run_prot_normalization_export",
  "e2e_run_lipid_normalization_export", "e2e_run_metab_normalization_export")
for (name in .aud_helpers) local({
  fn <- get(name); real <- e2e_set_input_and_idle; real_wait <- e2e_wait_for_r6_state
  environment(fn) <- list2env(list(
    e2e_set_input_and_idle = function(driver, input_id, value, ...) {
      if (sub("^.*-", "", input_id) %in% .aud_ids) return(invisible(driver))
      real(driver, input_id, value, ...)
    },
    e2e_click_input_id = function(driver, input_id, ...) {
      if (grepl("apply_ruv_covariates$", input_id) && identical(.aud_design(driver), "none")) return(invisible(driver))
      e2e_click_input_id(driver, input_id, ...)
    },
    e2e_wait_for_r6_state = function(driver, omic, state, timeout = 600000L, ...) {
      if (!identical(state, "ruv_covariates")) return(real_wait(driver, omic, state, timeout = timeout, ...))
      if (identical(.aud_design(driver), "none")) return(invisible(driver))
      until <- Sys.time() + 600
      repeat { # the covariates, the correction, or none
        digest <- tryCatch(e2e_state_digest(driver, timeout = 60000L), error = function(e) NULL)
        if (!is.null(digest) && e2e_digest_r6_current_state(digest, omic) %in% c("ruv_covariates", "ruv_corrected")) return(invisible(digest))
        if (Sys.time() > until) stop("no RUV state: ", if (!is.null(digest)) e2e_digest_r6_current_state(digest, omic))
        Sys.sleep(1)
      }
    }), parent = environment(fn))
  assign(name, fn, envir = parent.env(environment()))
})
.aud_design <- function(driver) as.character(unlist(driver$get_js(sprintf(
  "(function(){var e=document.querySelector('input[name=\"%s\"]:checked'); return e ? e.value : '';})()", e2e_input_id("proteomics", "norm", "ruv_design")))))
.uxn_options <- .aud_ids
.aud_note <- function(driver, tag) cat("\nSAID |", tag, "|", substr(gsub("\\s+", " ", paste(unlist(driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification,.modal-body')).map(function(e){return e.innerText;})")), collapse = " || ")), 1, 900), "\n")
.aud_table <- function(driver, omic) as.character(driver$get_js(sprintf(paste0(
  "JSON.stringify(Array.from(document.querySelectorAll('input[name=%s]')).map(function(e){return e.value+(e.checked?'*':'');}))"),
  jsonlite::toJSON(e2e_input_id(omic, "norm", "ruv_mode"), auto_unbox = TRUE))))
.aud_text <- function(path) {
  if (grepl("docx$", path)) {
    folder <- tempfile("docx"); utils::unzip(path, "word/document.xml", exdir = folder)
    xml <- paste(readLines(file.path(folder, "word/document.xml"), warn = FALSE), collapse = "")
    return(trimws(gsub("<[^>]+>", "", strsplit(xml, "</w:p>", fixed = TRUE)[[1L]])))
  }
  readLines(path, warn = FALSE)
}
.aud_norm <- function(text) {
  text <- gsub("AUD-[A-Za-z0-9_]+-[ar](-empty)?", "PROJECT", text)
  text <- gsub("\\b[0-9a-f]{10,64}\\b", "HASH", text)
  text <- gsub("20[0-9]{2}-?[0-9]{2}-?[0-9]{2}[T _]?([0-9]{2}:?[0-9]{2}(:?[0-9.]+)?)?Z?", "TIME", text)
  gsub("/tmp/[^ \"]*", "PATH", text)
}
# Save, Copy and Report, then the record, study_parameters and report of this project.
.aud_summary <- function(driver, omic, paths, label) {
  prefix <- c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")[[omic]]
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "session_summary" else "summary", timeout = 240000L)
  e2e_set_input_and_idle(driver, e2e_input_id(omic, "summary", "experiment_label"), "AUD", timeout = 240000L)
  for (press in c("save-args", "copy-publication", "generate-report")) {
    try(e2e_click_testid(driver, paste0(prefix, "-summary-", press), timeout = 240000L))
    Sys.sleep(4); e2e_wait_for_idle(driver, timeout = 600000L); .aud_note(driver, paste(label, press))
  }
  base <- dirname(dirname(paths$source_dir))
  pick <- function(pattern) {
    found <- list.files(base, pattern, recursive = TRUE, full.names = TRUE)
    found <- found[!grepl("backup|replaced_by", found)]
    if (length(found)) found[[which.max(as.numeric(file.mtime(found)))]]
  }
  files <- list(study = pick("study_parameters[.]txt$"), record = pick("analysis_record[.]json$"), report = pick("_report_.*[.]docx$"))
  cat("\nFILES |", label, "|", unlist(lapply(files, function(f) if (is.null(f)) "none" else basename(f))), "\n")
  lapply(files, function(f) if (!is.null(f)) .aud_norm(.aud_text(f)))
}
.aud_differs <- function(tag, what, a, b) {
  only <- function(x, y, sign) { x <- setdiff(x, y); if (length(x)) cat(paste0("DIFF | ", tag, " | ", what, " | ", sign, " ", substr(x, 1, 260)), sep = "\n") }
  cat("\nTEXTS |", tag, "|", what, "| lines new project:", length(a), "| after load:", length(b), "| same:", identical(a, b), "\n")
  if (length(a) < 4000L) { only(a, b, "new "); only(b, a, "load") }
}
.aud_record <- function(text) { # the record's step parameters and outcomes, one line each
  if (is.null(text)) return(NULL)
  j <- tryCatch(jsonlite::fromJSON(paste(text, collapse = "\n"), simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(j)) return(text)
  flat <- unlist(j[c("steps", "analyses")]); paste(names(flat), flat)
}
#' @param load,import Families. @param choices Options of the saved run. @param hand A list of option lists set one after another
#'   after the load. @param quick Options set straight after the import is pressed. @param prepare Run before the first analysis.
aud_journey <- function(tag, load, import = load, choices, hand = list(), quick = NULL, import_again = TRUE, late = NULL) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("E2E-AUD-", tag, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(a = paste0("AUD-", tag, "-a"), r = paste0("AUD-", tag, "-r")); omic <- load$omic; pages <- new.env()
  altered <- .uxn_alter(import$seed)
  run <- function(label, code, reopen = FALSE) { driver <- .uxn_start(omic, label, root, reopen); on.exit(e2e_stop_driver(driver), add = TRUE); code(driver) }
  page <- function(driver, family) c(.uxn_page(driver, omic, family$norm_tab, family$da_tab), ruv_mode_offered = .aud_table(driver, omic))
  hands <- function(driver) for (one in hand) .uxn_choose(driver, omic, one)
  texts <- list()
  reference_paths <- load$paths(root, labels[["r"]])
  if (import_again) run(labels[["r"]], function(driver) {
    import$analyse(driver, altered, reference_paths, ready = function(driver) {
      pages$plain <- page(driver, import); hands(driver); if (length(quick)) .uxn_choose(driver, omic, quick); if (length(late)) .uxn_choose(driver, omic, late); pages$new <- page(driver, import) })
    texts$new <<- .aud_summary(driver, omic, reference_paths, paste(tag, "new"))
  })
  reference <- if (import_again) .uxn_tables(reference_paths)
  paths <- load$paths(root, labels[["a"]])
  run(labels[["a"]], function(driver) {
    load$analyse(driver, load$seed, paths, ready = function(driver) { .uxn_choose(driver, omic, choices); pages$chosen <- page(driver, load) })
    pages$saved <- page(driver, load)
    .uxn_export_again(driver, omic, paths, load$export)
    if (!import_again) texts$original <<- .aud_summary(driver, omic, paths, paste(tag, "original"))
  })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  original <- .uxn_tables(paths); archives <- .uxn_archives(paths); archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  loaded_paths <- paths
  finish <- function(driver) {
    pages$loaded <- page(driver, load); hands(driver)
    if (!import_again) { # the loaded options stay, and the loaded analysis runs again to the same tables
      Sys.sleep(5); again <- page(driver, load)
      for (id in union(names(pages$saved), names(again))) cat("\nSTAY |", tag, "|", id, "| saved:", pages$saved[id], "| loaded:", pages$loaded[id], "| later:", again[id],
        if (!identical(unname(pages$saved[id]), unname(again[id]))) "| <<<<")
      e2e_switch_workflow_tab(driver, omic, load$da_tab, timeout = 240000L)
      step <- if (identical(omic, "proteomics")) "differential_expression" else "differential_analysis"
      if (identical(omic, "transcriptomics")) e2e_click_testid(driver, "trx-da-run", timeout = 240000L) else e2e_click_da_run(driver, omic)
      if (identical(omic, "proteomics")) e2e_click_optional_input_id(driver, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, step, "complete", timeout = 600000L); Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
      after <- .uxn_tables(loaded_paths); same <- intersect(grep("data_cln", names(original), value = TRUE, invert = TRUE), names(after))
      cat("\nCOMPARED |", tag, "| tables:", length(same), "| equal to the saved analysis:", identical(after[same], original[same]), "\n")
      texts$after <<- .aud_summary(driver, omic, loaded_paths, paste(tag, "loaded"))
      return(invisible(NULL))
    }
    if (length(quick)) { # answered while the import still works, with no wait
      answer <- e2e_answer_start_again
      analyse <- import$analyse
      environment(analyse) <- list2env(list(e2e_answer_start_again = function(driver, ...) {
        Sys.sleep(1)
        driver$get_js("(function(){var b=document.querySelector('[id$=\"reimport_confirm\"], [id$=\"foreign_design_confirm\"]'); if (b) b.click(); return !!b;})()")
        for (step in names(quick)) for (id in names(quick[[step]])) e2e_set_input(driver, e2e_input_id(omic, step, id), quick[[step]][[id]], wait = FALSE)
        answer(driver, ...)
      }), parent = environment(analyse))
      import$analyse <- analyse
    }
    if (length(late)) { # chosen at once when the import is complete, before the design is saved
      analyse <- import$analyse
      environment(analyse) <- list2env(list(e2e_wait_for_step_status = function(driver, omic, step, ...) {
        e2e_wait_for_step_status(driver, omic, step, ...)
        if (identical(step, "setup_import")) for (part in names(late)) for (id in names(late[[part]]))
          e2e_set_input(driver, e2e_input_id(omic, part, id), late[[part]][[id]], wait = FALSE)
      }), parent = environment(analyse))
      import$analyse <- analyse
    }
    import$analyse(driver, altered, loaded_paths, ready = function(driver) pages$after <- page(driver, import))
    for (id in union(names(pages$new), names(pages$after))) cat("\nPAGE |", tag, "|", id, "| new project:", pages$new[id], "| chosen for the saved run:",
      pages$chosen[id], "| loaded:", pages$loaded[id], "| after the import:", pages$after[id],
      if (!identical(unname(pages$new[id]), unname(pages$after[id]))) "| <<<<")
    after <- .uxn_tables(loaded_paths)
    cat("\nCOMPARED |", tag, "| files:", length(reference), "| equal to the new project's:", identical(after[names(reference)], reference),
      "| new project's:", paste(names(reference), collapse = " "), "\n")
    texts$after <<- .aud_summary(driver, omic, loaded_paths, paste(tag, "after"))
  }
  if (isTRUE(load$empty_project)) {
    loaded_paths <- load$paths(root, paste0(labels[["a"]], "-empty"))
    run(paste0(labels[["a"]], "-empty"), function(second) {
      dir.create(loaded_paths$source_dir, recursive = TRUE, showWarnings = FALSE)
      stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), loaded_paths$source_dir)))
      load$load(second, archive); .aud_note(second, paste(tag, "load")); finish(second)
    })
  } else run(labels[["a"]], reopen = TRUE, function(second) {
    load$analyse(second, altered, paths, design_only = TRUE); load$load(second, archive); .aud_note(second, paste(tag, "load")); finish(second)
  })
  first <- if (import_again) texts$new else texts$original
  for (what in c("study", "report")) .aud_differs(tag, what, first[[what]], texts$after[[what]])
  .aud_differs(tag, "record", .aud_record(first$record), .aud_record(texts$after$record))
  if (import_again) { expect_identical(pages$after[names(pages$new)], pages$new); expect_identical(.uxn_tables(loaded_paths)[names(reference)], reference) } else {
    expect_identical(pages$loaded[names(pages$saved)], pages$saved) }
}
# Every option a load fills, away from its default.
.aud_norm_all <- function(design = "groups_all_features", rule = TRUE, k = 1) c(list(ruv_design = design), if (rule) list(ruv_k_rule = "user", ruv_k_user = k),
  list(ruv_k_seed = 123, auto_percentage_min = 2, auto_percentage_max = 15, k_penalty_weight = 0.3, ruv_percentage = 8, ruv_k = 3, min_pearson_correlation_threshold = 0.3))
.aud_da_all <- list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.1, da_significance_method = "storey", formula_string = "~0+group")
.aud_classic <- list(norm = c(.aud_norm_all(), norm_method = "quantile"), da = .aud_da_all)
.aud_limpa <- list(norm = .aud_norm_all(), da = .aud_da_all)
.aud_wide <- list(norm = c(.aud_norm_all(), norm_method = "quantile", itsd_aggregation = "mean", apply_itsd = FALSE), da = .aud_da_all)
.aud_rna <- list(norm = c(.aud_norm_all(), ruv_estimation_counts = "raw"), da = list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0.1, da_test = "limma_voom"))

.aud_rna$norm$min_pearson_correlation_threshold <- NULL
.aud_seen <- function(driver, what, tag) cat("\nIMPORT PAGE |", tag, "|", what, "|", as.character(driver$get_js(sprintf(paste0(
  "(function(){var r=Array.from(document.querySelectorAll('input[name=\"%s\"]')).map(function(e){return e.value+(e.checked?'*':'')+(e.disabled?' disabled':'');});",
  "var s=document.getElementById('%s'); return JSON.stringify([r, s ? s.innerText : null]);})()"),
  e2e_input_id("proteomics", "import", "dia_route"), e2e_input_id("proteomics", "import", "import_status")))), "\n")
#' Load into a fresh project, then try an import that is refused or cancelled: the page and the analysis must stay.
#' @param route The route the user clicks on the import page (a real click), or NULL. @param mode "plain", "badfasta" or "cancel".
aud_refused <- function(tag, load, file_of = load, route = NULL, mode = "plain", choices, clicks_before = NULL) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0("E2E-AUD-", tag, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE)
  omic <- "proteomics"; pages <- new.env(); label <- paste0("AUD-", tag, "-a"); paths <- load$paths(root, label)
  first <- .uxn_start(omic, label, root)
  load$analyse(first, load$seed, paths, ready = function(driver) .uxn_choose(driver, omic, choices))
  pages$saved <- .uxn_page(first, omic, load$norm_tab, load$da_tab)
  .uxn_export_again(first, omic, paths, load$export)
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json")); e2e_stop_driver(first)
  original <- .uxn_tables(paths); archives <- .uxn_archives(paths); archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  empty <- load$paths(root, paste0(label, "-empty")); driver <- .uxn_start(omic, paste0(label, "-empty"), root); on.exit(e2e_stop_driver(driver), add = TRUE)
  dir.create(empty$source_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")), empty$source_dir)))
  click_route <- function(value) driver$get_js(sprintf("(function(){var e=document.querySelector('input[name=\"%s\"][value=\"%s\"]'); if (e) e.click(); return !!e;})()", e2e_input_id(omic, "import", "dia_route"), value))
  if (length(clicks_before)) { click_route(clicks_before); Sys.sleep(2) }
  load$load(driver, archive); .aud_note(driver, paste(tag, "load"))
  pages$loaded <- .uxn_page(driver, omic, load$norm_tab, load$da_tab)
  altered <- .uxn_alter(file_of$seed)
  upload <- e2e_upload_lane_inputs; environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) altered), parent = environment(upload))
  e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L); Sys.sleep(5)
  .aud_seen(driver, "after the load", tag)
  upload(driver, environment(file_of$analyse)$lane); Sys.sleep(3)
  if (identical(mode, "badfasta")) {
    bad <- file.path(tempfile("bad")); dir.create(bad); bad <- file.path(bad, "bad.fasta"); writeLines(c("this is", "not a fasta file"), bad)
    e2e_upload_file(driver, e2e_input_id(omic, "import", "fasta_file_standard"), bad)
  }
  if (!identical(mode, "plain")) e2e_set_input_and_idle(driver, e2e_input_id(omic, "import", "mixed_species_fasta"), TRUE, timeout = 60000L)
  if (length(route)) { click_route(route); Sys.sleep(3) }
  .aud_seen(driver, "before the press", tag)
  e2e_click_process_import(driver, omic); Sys.sleep(5); .aud_note(driver, paste(tag, "pressed"))
  try(e2e_answer_start_again(driver)); Sys.sleep(20); .aud_note(driver, paste(tag, "answered"))
  if (identical(mode, "cancel")) {
    cat("\nCANCEL |", tag, "| window there:", as.character(driver$get_js(sprintf("(function(){var b=document.getElementById('%s'); if (b) b.click(); return !!b;})()", e2e_input_id(omic, "import", "cancel_organism")))), "\n")
    Sys.sleep(8)
  }
  e2e_wait_for_idle(driver, timeout = 240000L); .aud_seen(driver, "after the press", tag)
  pages$later <- .uxn_page(driver, omic, load$norm_tab, load$da_tab)
  for (id in union(names(pages$loaded), names(pages$later))) cat("\nREFUSED |", tag, "|", id, "| saved:", pages$saved[id], "| loaded:", pages$loaded[id], "| later:", pages$later[id],
    if (!identical(unname(pages$loaded[id]), unname(pages$later[id]))) "| <<<<")
  e2e_switch_workflow_tab(driver, omic, load$da_tab, timeout = 240000L); e2e_click_da_run(driver, omic)
  e2e_click_optional_input_id(driver, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
  e2e_wait_for_step_status(driver, omic, "differential_expression", "complete", timeout = 600000L); Sys.sleep(5); e2e_wait_for_idle(driver, timeout = 600000L)
  after <- .uxn_tables(empty); same <- intersect(grep("data_cln", names(original), value = TRUE, invert = TRUE), names(after))
  cat("\nCOMPARED |", tag, "| tables:", length(same), "| equal to the saved analysis:", identical(after[same], original[same]), "| differing:", same[after[same] != original[same]], "\n")
  expect_identical(pages$later, pages$loaded)
}

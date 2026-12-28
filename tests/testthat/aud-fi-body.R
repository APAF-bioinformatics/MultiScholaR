# Independent audit (throwaway branch). After a session load with other options: imports that fail or are cancelled, Run DA,
# a second failure after a choice by hand, then a completed import or design folder. Synthetic fixtures only.
library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)
aud <- new.env()
aud_said <- function(driver) as.character(driver$get_js("document.body.innerText"))
aud_wait <- function(driver, what, done, seconds = 420) {
  until <- Sys.time() + seconds
  while (!isTRUE(done()) && Sys.time() < until) Sys.sleep(1)
  if (!isTRUE(done())) { cat("\nAUD | TIMEOUT |", what, "|", substr(aud_notes(driver), 1L, 1500L), "\n"); stop("Timed out waiting for ", what, call. = FALSE) }
  e2e_wait_for_idle(driver, timeout = 600000L)
}
aud_notes <- function(driver) as.character(driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification,.modal-body,.alert-danger')).map(function(e){return e.innerText;}).join(' || ')"))
aud_clear <- function(driver) driver$get_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); true")
aud_press <- function(driver, id) driver$get_js(sprintf("(function(){var b=document.getElementById(%s); if(b){b.click(); return true;} return false;})()", jsonlite::toJSON(id, auto_unbox = TRUE)))
aud_same <- function(label, before, after) {
  ids <- union(names(before), names(after)); differ <- ids[!mapply(identical, unname(before[ids]), unname(after[ids]))]
  cat("\nAUD | PAGE |", label, "| options:", length(ids), "| changed:", if (length(differ)) paste(sprintf("%s %s -> %s", differ, before[differ], after[differ]), collapse = "; ") else "none", "\n")
  expect_identical(after, before, info = label)
}
aud_import <- function(driver, omic, lane, fasta, limpa) {
  input <- function(id) e2e_input_id(omic, "import", id)
  aud_clear(driver)
  e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
  e2e_upload_lane_inputs(driver, lane)
  if (limpa) e2e_set_input_and_idle(driver, input("dia_route"), "DIA_LIMPA", timeout = 60000L)
  e2e_upload_file(driver, input("fasta_file_standard"), fasta)
  e2e_set_input_and_idle(driver, input("mixed_species_fasta"), TRUE, timeout = 240000L)
  e2e_click_process_import(driver, omic)
  e2e_answer_start_again(driver)
}
aud_refused <- function(driver, omic, lane, limpa, label) {
  absent <- tempfile("aud-", fileext = ".fasta")
  writeLines(c(">sp|Z99999|ABSENT_HUMAN Not in the data OS=Homo sapiens OX=9606 GN=ABSENT PE=1 SV=1", "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGE"), absent)
  aud_import(driver, omic, lane, absent, limpa)
  aud_wait(driver, paste("the refused import", label), function() grepl("Your earlier import is unchanged", aud_said(driver), fixed = TRUE))
  cat("\nAUD | SAID |", label, "|", substr(aud_notes(driver), 1L, 700L), "\n")
}
aud_cancelled <- function(driver, omic, lane, limpa, label) {
  aud_import(driver, omic, lane, normalizePath(file.path(.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file), mustWork = TRUE), limpa)
  id <- e2e_input_id(omic, "import", "cancel_organism")
  aud_wait(driver, "the organism window", function() driver$get_js(sprintf("!!document.getElementById('%s')", id)))
  aud_press(driver, id)
  aud_wait(driver, "the cancelled import", function() grepl("no organism was chosen", aud_said(driver), fixed = TRUE))
  cat("\nAUD | SAID |", label, "|", substr(aud_notes(driver), 1L, 700L), "\n")
}
# a copy of a saved design folder; `spoil` damages it so that the import refuses it
aud_folder <- function(source_dir, spoil) {
  to <- tempfile("aud-folder-"); dir.create(to)
  files <- list.files(source_dir, pattern = "^(data_cln.*[.]tab|design_matrix[.]tab|contrast_strings[.]tab|assay_manifest[.]txt|column_mapping[.]json|manifest[.]json|config[.]ini|ruv_control_list.*)$", full.names = TRUE)
  file.copy(files, to)
  path <- file.path(to, "design_matrix.tab")
  if (identical(spoil, "column")) {
    design <- utils::read.delim(path, colClasses = "character", check.names = FALSE); design$replicates <- NULL
    utils::write.table(design, path, sep = "\t", row.names = FALSE, quote = FALSE)
  }
  if (identical(spoil, "negative")) {
    path <- file.path(to, "data_cln.tab"); data <- utils::read.delim(path, colClasses = "character", check.names = FALSE, quote = "")
    column <- grep("^(Abundance|Intensity|.*Quantity)$", names(data), value = TRUE)[[1L]]; data[[column]][[1L]] <- "-5"
    utils::write.table(data, path, sep = "\t", row.names = FALSE, quote = FALSE)
  }
  to
}
aud_design <- function(driver, omic, folder, label) {
  aud_clear(driver)
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "design_matrix" else "design", timeout = 240000L)
  .uxn_watch(driver)
  id <- function(x) e2e_input_id(omic, "design", x)
  e2e_click_input_id(driver, id("show_import_modal"), timeout = 120000L)
  field <- id(if (identical(omic, "proteomics")) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(driver, field, timeout = 120000L)
  e2e_set_input_and_idle(driver, field, folder, timeout = 60000L)
  e2e_click_input_id(driver, id("confirm_import"), timeout = 120000L)
  asked <- character()
  for (i in 1:20) { Sys.sleep(2); for (one in c("foreign_design_confirm", "confirm_design_resave")) if (isTRUE(aud_press(driver, id(one)))) asked <- c(asked, one) }
  e2e_wait_for_idle(driver, timeout = 600000L)
  cat("\nAUD | SAID |", label, "| answered:", paste(unique(asked), collapse = ","), "|", substr(paste(unlist(driver$get_js("window.__seen")), collapse = " | "), 1L, 3000L), "\n")
}
aud_da <- function(driver, omic, paths, saved, label) {
  da <- list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE, full.names = TRUE)
  if (length(da)) { aside <- tempfile("aud-da-"); dir.create(aside); file.rename(da, file.path(aside, make.unique(basename(da)))) }
  aud_clear(driver)
  e2e_switch_workflow_tab(driver, omic, if (identical(omic, "proteomics")) "differential_expression" else "de", timeout = 240000L)
  if (identical(omic, "transcriptomics")) e2e_click_testid(driver, "trx-da-run", timeout = 300000L) else e2e_click_da_run(driver, omic)
  if (identical(omic, "proteomics")) e2e_click_optional_input_id(driver, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
  aud_wait(driver, paste("the DA tables", label), function() all(names(saved) %in% names(.uxn_tables(paths))))
  Sys.sleep(5); after <- .uxn_tables(paths)
  cat("\nAUD | DA |", label, "| files:", length(saved), "| equal to the saved session's:", identical(after[names(saved)], saved), "\n")
  expect_identical(after[names(saved)], saved, info = label)
}
# which columns of the DA table differ between two projects
aud_columns <- function(label, a, b) {
  read <- function(paths) {
    f <- list.files(paths$da_output_dir, "[.]tsv$", recursive = TRUE, full.names = TRUE)
    stats::setNames(lapply(f, utils::read.delim, check.names = FALSE, colClasses = "character", quote = ""), basename(f))
  }
  a <- read(a); b <- read(b)
  for (f in union(names(a), names(b))) {
    x <- a[[f]]; y <- b[[f]]
    if (is.null(x) || is.null(y)) { cat("\nAUD | COLUMNS |", label, "|", f, "| only on one side\n"); next }
    common <- intersect(names(x), names(y))
    differ <- if (nrow(x) == nrow(y)) common[!mapply(identical, x[common], y[common])] else "row count"
    cat("\nAUD | COLUMNS |", label, "|", f, "| rows", nrow(x), nrow(y), "| only first:", setdiff(names(x), names(y)), "| only second:",
      setdiff(names(y), names(x)), "| differ:", differ, "| same columns:", length(common) - length(intersect(differ, common)), "\n")
    for (one in intersect(utils::head(differ, 4L), common)) { i <- which(x[[one]] != y[[one]] | is.na(x[[one]]) != is.na(y[[one]]))
      cat("AUD | CELLS |", one, "|", length(i), "rows, first:", x[[one]][i[1L]], "/", y[[one]][i[1L]], "\n") }
  }
}
aud_journey <- function(lane_id, how) {
  family <- if (startsWith(lane_id, "prot")) .uxn_prot(lane_id) else if (identical(lane_id, "rna")) .uxn_rna(parent.frame()) else .uxn_wide(lane_id)
  omic <- family$omic; prot <- identical(omic, "proteomics"); limpa <- identical(lane_id, "prot_dia_limpa")
  lane <- if (prot) read_e2e_manifest()[[lane_id]]
  if (limpa) family$choices$norm <- list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2)
  analyse <- family$analyse; load <- family$load
  aud$calls <- list(); aud$loaded <- FALSE
  page <- function(driver) .uxn_page(driver, omic, family$norm_tab, family$da_tab)
  family$load <- function(driver, archive) {
    load(driver, archive); before <- page(driver)
    original <- aud$calls[[2L]]
    saved <- .uxn_tables(original); saved <- saved[names(saved) != "data_cln.tab"]; expect_gt(length(saved), 0L)
    here <- aud$here(original)
    altered <- aud$calls[[1L]]$source_dir
    if (prot) {
      aud_refused(driver, omic, lane, limpa, "refused import"); aud_same("refused import", before, page(driver))
      aud_cancelled(driver, omic, lane, limpa, "cancelled import"); aud_same("cancelled import", before, page(driver))
      if (lane_id %in% c("prot_lfq", "prot_tmt")) { aud_design(driver, omic, aud_folder(altered, "negative"), "design folder, negative value"); aud_same("design folder, negative value", before, page(driver)) }
    }
    aud_design(driver, omic, aud_folder(altered, "column"), "design folder without replicates"); aud_same("design folder without replicates", before, page(driver))
    aud_da(driver, omic, here, saved, "after the refusals")
    aud_same("after Run DA", before, page(driver)); aud$loaded <- TRUE
  }
  family$analyse <- function(driver, file, paths, design_only = FALSE, ready = function(driver) NULL) {
    if (!design_only) aud$calls[[length(aud$calls) + 1L]] <- paths
    if (!isTRUE(aud$loaded)) return(analyse(driver, file, paths, design_only = design_only, ready = ready))
    before <- page(driver)
    if (prot) { aud_refused(driver, omic, lane, limpa, "refused after a choice by hand"); aud_same("refused after a choice by hand", before, page(driver)) }
    if (identical(how, "import")) {
      # the refused import above ticked it; a new project has it unticked
      if (prot) e2e_set_input_and_idle(driver, e2e_input_id(omic, "import", "mixed_species_fasta"), FALSE, timeout = 240000L)
      return(analyse(driver, file, paths, ready = ready))
    }
    folder <- aud_folder(aud$calls[[1L]]$source_dir, "none")
    finish <- function(driver, paths, ready) {
    if (prot) guiEntryInstallUniprotCache(paths)
    aud_design(driver, omic, folder, "completed design folder")
    if (prot) {
      if (limpa) e2e_run_prot_dia_limpa_qc(driver, timeout = 240000L) else if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 240000L) else e2e_run_prot_protein_qc(driver, timeout = 240000L)
      ready(driver)
      (if (limpa) e2e_run_prot_dia_limpa_normalization_export else e2e_run_prot_normalization_export)(driver, timeout = 900000L)
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
    } else {
      lipid <- identical(omic, "lipidomics")
      (if (lipid) e2e_run_lipid_qc_finalize else e2e_run_metab_qc_finalize)(driver, timeout = 180000L)
      ready(driver)
      (if (lipid) e2e_run_lipid_normalization_export else e2e_run_metab_normalization_export)(driver, timeout = 600000L)
    }
    e2e_switch_workflow_tab(driver, omic, family$da_tab, timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    if (prot) e2e_click_optional_input_id(driver, e2e_input_id(omic, "da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, if (prot) "differential_expression" else "differential_analysis", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    }
    finish(driver, paths, ready)
    if (prot) {
      # the control: the same folder imported into a new project where no session was loaded
      tag <- paste0("AUD", gsub("[^a-z]", "", lane_id)); label <- paste0("UXN-", tag, "-f")
      root <- file.path(tempdir(), paste0("E2E-UXN-", tag, "-", Sys.getpid()))
      fresh <- family$paths(root, label); second <- .uxn_start(omic, label, root)
      on.exit(e2e_stop_driver(second), add = TRUE)
      finish(second, fresh, function(driver) NULL)
      aud$fresh <- .uxn_tables(fresh)
      aud_columns("loaded then folder, against new project + folder", paths, fresh)
      aud_columns("loaded then folder, against new project + search file", paths, aud$calls[[1L]])
      aud_columns("new project + folder, against new project + search file", fresh, aud$calls[[1L]])
    }
  }
  # where the session is loaded: the empty project beside the session's own, or that project
  aud$here <- function(original) if (isTRUE(family$empty_project)) {
    lapply(original, function(path) if (is.character(path)) sub("(UXN-[A-Za-z0-9_-]+-a)", "\\1-empty", path) else path)
  } else original
  uxn_journey(family, paste0("AUD", gsub("[^a-z]", "", lane_id)))
}

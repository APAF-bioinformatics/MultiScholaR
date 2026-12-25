# Audit probe (branch audit-design-c-1225 only): renamed samples through the running app to the differential analysis,
# against the same design made without renaming. Lines starting `AUA`.
library(testthat)
for (e in parse("test-e2e-ux-fix2-design.R")) if (identical(e[[1L]], as.name("<-"))) eval(e, globalenv())
AUA_FILES <- "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$"
aua <- function(...) cat("AUA", ..., "\n")
aua_paths <- function(omic, root, id) { base <- e2e_project_base_dir(root, id); switch(omic, lipidomics = e2e_lipidomics_project_paths(root, id), metabolomics = e2e_metabolomics_project_paths(root, id),
  proteomics = e2e_proteomics_project_paths(root, id),
  transcriptomics = list(base_dir = base, source_dir = file.path(base, "scripts", omic), da_output_dir = file.path(base, "results", omic, "da_genes"))) }
aua_start <- function(id, omic, lane, root = NULL, import = TRUE) {
  reuse <- !is.null(root); if (!reuse) { root <- file.path(tempdir(), paste0(id, "-", Sys.getpid())); dir.create(root) } else id <- attr(root, "id")
  driver <- e2e_new_app_driver(case_id = id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, id, as.character(root), timeout = 60000L)
  if (reuse) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  attr(root, "id") <- id; app <- list(driver = driver, omic = omic, root = root, paths = aua_paths(omic, as.character(root), id))
  if (omic == "proteomics") guiEntryInstallUniprotCache(app$paths)
  if (import) {
    if (omic == "transcriptomics") { e2e_wait_for_selector(driver, "trx-tab-import", timeout = 120000L); e2e_upload_file(driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane))
      e2e_wait_for_idle(driver, timeout = 120000L); Sys.sleep(5); e2e_click_testid(driver, "trx-import-process", timeout = 120000L) }
    else { if (omic == "proteomics") Sys.sleep(10); e2e_upload_lane_inputs(driver, lane); if (omic == "metabolomics") e2e_set_input_and_idle(driver, e2e_input_id(omic, "import", "annotation_col_custom"), "Adduct"); e2e_click_process_import(driver, omic) }
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 300000L) }
  .uxd_notes(app, "start"); app
}
aua_tab <- function(app) { e2e_switch_workflow_tab(app$driver, app$omic, if (app$omic == "proteomics") "design_matrix" else "design", timeout = 120000L); e2e_wait_for_idle(app$driver, timeout = 120000L) }
aua_groups <- function(app, lane) { d <- e2e_read_lane_design(lane); lapply(split(d$sample, d$group), e2e_match_available_values, available = .uxd_runs(app)) }
aua_contrast <- function(app, a, b) { .uxd_set(app, "main_tabs", "Contrasts"); .uxd_select(app, "contrast_group1", a); .uxd_select(app, "contrast_group2", b); .uxd_click(app, "add_contrast") }
aua_design <- function(app, lane) { aua_tab(app); g <- aua_groups(app, lane); .uxd_set(app, "main_tabs", "Factors")
  for (f in names(g)) { .uxd_set(app, "new_factor", f); .uxd_click(app, "add_factor") }
  for (n in names(g)) { .uxd_set(app, "main_tabs", "Assign Metadata"); .uxd_select(app, "selected_runs", g[[n]], TRUE); e2e_wait_for_input_id(app$driver, .uxd_id(app, "replicate_start"), timeout = 60000L)
    .uxd_select(app, "factor1_select", n); .uxd_click(app, "assign_metadata") }
  aua_contrast(app, unlist(lane$groups)[[2L]], unlist(lane$groups)[[1L]]); g }
aua_save <- function(app, when) { .uxd_click(app, "save_results"); Sys.sleep(3); e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L); e2e_wait_for_idle(app$driver, timeout = 180000L)
  aua(app$omic, when, "|", .uxd_notes(app, when)) }
aua_rename <- function(app, steps) { .uxd_set(app, "main_tabs", "Rename Samples"); for (s in steps) { .uxd_select(app, "sample_to_rename", s[[1L]]); .uxd_set(app, "new_sample_name", s[[2L]]); .uxd_click(app, "rename_sample") } }
aua_norm <- function(app) { o <- app$omic; d <- app$driver; t <- 300000L
  if (o == "transcriptomics") { e2e_switch_workflow_tab(d, o, "qc", timeout = t); e2e_wait_for_selector(d, "trx-tab-qc", timeout = t); e2e_click_testid(d, "trx-qc-apply-filter", timeout = t)
    e2e_wait_for_r6_state(d, o, "trx_expression_filtered", timeout = t); e2e_set_input_and_idle(d, e2e_input_id(o, "qc", "trx_qc_tabs"), "Finalize QC", timeout = t); e2e_click_input_id(d, e2e_input_id(o, "qc", "s4_finalize-finalize_qc"), timeout = t)
  } else if (o == "metabolomics") e2e_run_metab_qc_finalize(d, timeout = t) else if (o == "lipidomics") e2e_run_lipid_qc_finalize(d, timeout = t) else e2e_run_prot_protein_qc(d, timeout = t)
  e2e_wait_for_step_status(d, o, "quality_control", "complete", timeout = t)
  if (o == "transcriptomics") { e2e_switch_workflow_tab(d, o, "norm", timeout = t); e2e_click_testid(d, "trx-norm-run", timeout = t) } else if (o == "metabolomics") e2e_run_metab_normalization_export(d, timeout = t) else if (o == "lipidomics") e2e_run_lipid_normalization_export(d, timeout = t) else e2e_run_prot_normalization_export(d, timeout = t)
  e2e_wait_for_step_status(d, o, "normalization", "complete", timeout = t); e2e_wait_for_idle(d, timeout = t); aua(o, "normalised:", .uxd_notes(app, "norm")) }
app_now <- new.env()
aua_da <- function(app, when) { app_now$app <- app; o <- app$omic; d <- app$driver; t <- 300000L; unlink(app$paths$da_output_dir, recursive = TRUE); dir.create(app$paths$da_output_dir)
  if (o == "transcriptomics") { e2e_switch_workflow_tab(d, o, "de", timeout = t); e2e_click_testid(d, "trx-da-run", timeout = t) } else if (o == "metabolomics") e2e_run_metab_da(d, timeout = t) else if (o == "lipidomics") e2e_run_lipid_da(d, timeout = t) else e2e_run_prot_da(d, timeout = t)
  try(e2e_wait_for_step_status(d, o, "differential_analysis", "complete", timeout = t)); e2e_wait_for_idle(d, timeout = t); Sys.sleep(5); aua(o, when, "DA says:", .uxd_notes(app, when))
  files <- list.files(app$paths$da_output_dir, "\\.tsv$", recursive = TRUE, full.names = TRUE); aua(o, when, "files:", basename(files))
  stats::setNames(lapply(files, utils::read.delim, check.names = FALSE, stringsAsFactors = FALSE), basename(files)) }
# every numeric column by name, the sample names put back to the imported ones; `now`: imported name -> name afterwards
aua_compare <- function(omic, when, got, truth, now) {
  both <- intersect(names(truth), names(got)); aua(omic, when, "tables in both:", length(both), "of", length(truth), "and", length(got))
  back <- function(x) { hit <- lapply(names(now), function(n) grepl(paste0("(^|[._ ])", now[[n]], "([._ ]|$)"), x)); out <- x
    for (i in seq_along(now)) out[hit[[i]]] <- sub(now[[i]], paste0("@", names(now)[[i]], "@"), x[hit[[i]]], fixed = TRUE); gsub("@", "", out, fixed = TRUE) }
  if (omic == "proteomics") for (f in both) { a <- truth[[f]]; b <- got[[f]]; b <- b[match(paste(a[[1L]], a$comparison), paste(b[[1L]], b$comparison)), ]
    for (n in grep("^(raw|log2norm)[.]", names(b), value = TRUE)) { same <- names(a)[vapply(names(a), function(m) is.numeric(a[[m]]) && startsWith(m, sub("[.].*", ".", n)) && isTRUE(all.equal(a[[m]], b[[n]], tolerance = 1e-8)), NA)]; aua(omic, when, n, "holds the values the reference calls", same) }
    d <- .uxd_design_file(app_now$app); aua(omic, when, "design order:", paste(d$Run, d$group, d$replicates, sep = ":")) }
  for (f in both) { a <- truth[[f]]; b <- got[[f]]; plain <- names(b); names(b) <- back(names(b)); id <- names(a)[[1L]]
    key <- function(t) do.call(paste, t[intersect(c(id, grep("^(assay|comparison|contrast|gene_id|lipid_id|metabolite_id|Name|Protein.Ids)$", names(a), value = TRUE)), names(t))])
    aua(omic, when, f, "same columns after naming back:", setequal(names(a), names(b)), "| same rows:", setequal(key(a), key(b)))
    if (!setequal(names(a), names(b))) aua(omic, "  columns", setdiff(names(b), names(a)), "/", setdiff(names(a), names(b)))
    b <- b[match(key(a), key(b)), , drop = FALSE]; common <- intersect(names(a), names(b)); num <- common[vapply(a[common], is.numeric, NA) & vapply(b[common], is.numeric, NA)]
    worst <- vapply(num, function(n) max(c(0, abs(a[[n]] - b[[n]]) / pmax(1e-300, abs(a[[n]]), 1e-6)), na.rm = TRUE), 0); gaps <- vapply(num, function(n) sum(is.na(a[[n]]) != is.na(b[[n]])), 0L)
    aua(omic, when, f, "rows", nrow(a), "numeric columns", length(num), "largest relative difference", signif(max(worst), 3), "| above 1e-8:", names(worst)[worst > 1e-8], "| gaps:", sum(gaps), "| sample columns:", grep(paste(names(now), collapse = "|"), plain, value = TRUE)) }
}
aua_main <- function(omic, lane_id) test_that(paste("AUA", omic, lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; folder <- tempfile("aua-saved-"); dir.create(folder); prot <- omic == "proteomics"
  step <- function(what, expr) tryCatch(expr, error = function(e) aua(omic, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  a <- aua_start(paste0("AUAref-", lane_id), omic, lane); step("reference", { aua_design(a, lane); aua_save(a, "reference saved"); aua_norm(a); truth <- aua_da(a, "reference") }); e2e_stop_driver(a$driver)
  b <- aua_start(paste0("AUAren-", lane_id), omic, lane)
  step("renamed", { g <- aua_design(b, lane); w <- g[[unlist(lane$groups)[[1L]]]]; k <- g[[unlist(lane$groups)[[2L]]]]
    # a swap over the groups, a three-way rotation over the groups, a plain rename
    aua_rename(b, list(c(w[[1L]], "t1"), c(k[[1L]], w[[1L]]), c("t1", k[[1L]]), c(w[[2L]], "t2"), c(k[[2L]], w[[2L]]), c(k[[3L]], k[[2L]]), c("t2", k[[3L]]), c(w[[3L]], "plain")))
    now <- stats::setNames(c(k[[1L]], w[[1L]], k[[3L]], w[[2L]], k[[2L]], "plain"), c(w[[1L]], k[[1L]], w[[2L]], k[[2L]], k[[3L]], w[[3L]]))
    aua(omic, "imported name -> name now:", paste(names(now), now, sep = "->")); aua(omic, "rename messages:", .uxd_notes(b, "renames")); aua_save(b, "renamed saved")
    file.copy(list.files(b$paths$source_dir, AUA_FILES, full.names = TRUE), folder); aua(omic, "folder:", list.files(folder)); d <- .uxd_design_file(b); aua(omic, "design:", paste(d$Run, d$group, sep = ":"))
    aua_norm(b); aua_compare(omic, "same session, export and load", aua_da(b, "renamed"), truth, now) })
  e2e_stop_driver(b$driver)
  if (omic != "transcriptomics") { r <- aua_start("", omic, lane, root = b$root, import = FALSE)
    step("session restored in a new app", { aua_compare(omic, "app restarted, session loaded", aua_da(r, "restored"), truth, now); aua_tab(r); aua(omic, "design page after the restore lists:", try(.uxd_runs(r), silent = TRUE), "| messages:", .uxd_notes(r, "after restore")) }); e2e_stop_driver(r$driver) }
  o <- aua_start(paste0("AUAopen-", lane_id), omic, lane, import = FALSE)
  step("folder opened", { aua_tab(o); e2e_click_input_id(o$driver, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L); f <- e2e_input_id(omic, "design", if (prot) "import_dir_text" else "import_dir")
    e2e_wait_for_input_id(o$driver, f, timeout = 60000L); e2e_set_input_and_idle(o$driver, f, folder, timeout = 60000L); e2e_click_input_id(o$driver, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
    e2e_wait_for_step_status(o$driver, omic, "design_matrix", "complete", timeout = 300000L); aua(omic, "folder opened:", .uxd_notes(o, "opened"))
    if (!prot) { aua_contrast(o, unlist(lane$groups)[[1L]], unlist(lane$groups)[[2L]]); aua_save(o, "saved again"); aua(omic, "contrasts:", readLines(.uxd_file(o, "contrast_strings.tab"))) }
    d <- .uxd_design_file(o); aua(omic, "design:", paste(d$Run, d$group, sep = ":")); aua_norm(o); aua_compare(omic, "opened in a new project, saved again", aua_da(o, "opened"), truth, now) })
  e2e_stop_driver(o$driver); expect_true(TRUE)
})
# a swap saved, analysed and exported; the app started again on the project; the session loaded; the Design page then used
aua_sums <- function(app) { t <- utils::read.delim(.uxd_file(app, "data_cln.tab")); q <- intersect(c("Abundance", "Precursor.Normalised", "Intensity"), names(t)); q <- if (length(q)) q[[1L]] else utils::tail(names(t)[vapply(t, is.numeric, NA)], 1L)
  v <- tapply(t[[q]], t$Run, sum, na.rm = TRUE); stats::setNames(signif(as.numeric(v), 8), names(v)) }
aua_restart <- function(omic, lane_id) test_that(paste("AUA restart", omic), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]
  b <- aua_start("AUArestart", omic, lane); g <- aua_design(b, lane); x <- g[[1L]][[1L]]; y <- g[[2L]][[1L]]
  aua_rename(b, list(c(x, "t1"), c(y, x), c("t1", y))); aua_save(b, "swap saved"); aua("swapped", x, "and", y); v <- aua_sums(b); d <- .uxd_design_file(b); aua("saved by the user:", paste(d$Run, d$group, v[d$Run], sep = ":"))
  aua_norm(b); e2e_stop_driver(b$driver)
  r <- aua_start("", omic, lane, root = b$root, import = FALSE); e2e_run_prot_da(r$driver, timeout = 300000L); try(e2e_wait_for_step_status(r$driver, omic, "differential_analysis", "complete", timeout = 300000L)); aua("restored:", .uxd_notes(r, "restored"))
  aua_tab(r); aua("design page lists:", .uxd_runs(r), "| comparisons:", .uxd_comparisons(r)); try(aua("reset:", .uxd_reset(r, "last_save"))); .uxd_set(r, "main_tabs", "Contrasts"); aua("after Undo lists:", .uxd_runs(r), "| comparisons:", .uxd_comparisons(r))
  before <- file.mtime(.uxd_file(r, "design_matrix.tab")); .uxd_click(r, "save_results"); Sys.sleep(8); e2e_wait_for_idle(r$driver, timeout = 180000L); aua("save after Undo:", .uxd_notes(r, "save"), "| window:", .uxd_text(r, ".modal-body"))
  try(e2e_click_input_id(r$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 10000L)); Sys.sleep(8); e2e_wait_for_idle(r$driver, timeout = 180000L); aua("confirmed:", .uxd_notes(r, "confirmed"), "| written again:", file.mtime(.uxd_file(r, "design_matrix.tab")) > before)
  v <- aua_sums(r); d <- .uxd_design_file(r); aua("after the restart:", paste(d$Run, d$group, v[d$Run], sep = ":")); e2e_stop_driver(r$driver); expect_true(TRUE)
})

# every message shown during `secs` seconds
aua_watch <- function(app, secs) { all <- character(); for (k in seq_len(secs)) { n <- .uxd_text(app, ".shiny-notification-content-text"); if (nzchar(n)) all <- unique(c(all, strsplit(n, " | ", fixed = TRUE)[[1L]])); Sys.sleep(1) }; .uxd_notes(app, "watched"); paste(all, collapse = " || ") }
aua_kind <- function(app, g, kind) { x <- g[[1L]][[1L]]; y <- g[[2L]][[1L]]; z <- g[[2L]][[2L]]; if (kind == "swap") aua_rename(app, list(c(x, "t1"), c(y, x), c("t1", y)))
  if (kind == "rotation") aua_rename(app, list(c(x, "t1"), c(y, x), c(z, y), c("t1", z))); if (kind == "plain") aua_rename(app, list(c(x, "plain"))) }
aua_disk <- function(app) { d <- .uxd_design_file(app); if (app$omic == "proteomics") v <- aua_sums(app) else { f <- list.files(app$paths$source_dir, "^data_cln.*tab$", full.names = TRUE)[[1L]]; t <- utils::read.delim(f, check.names = FALSE); v <- vapply(t[intersect(names(t), d$Run)], function(x) signif(sum(as.numeric(x), na.rm = TRUE), 8), 0) }
  sort(paste(d$Run, d$group, v[d$Run], sep = ":")) }
aua_resave <- function(app, when) { f <- .uxd_file(app, "design_matrix.tab"); before <- file.mtime(f); e2e_click_input_id(app$driver, .uxd_id(app, "save_results"), timeout = 120000L); aua(when, "save:", aua_watch(app, 12L), "| window:", tryCatch(.uxd_text(app, ".modal-body"), error = function(e) "none"))
  try(e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_design_resave"), timeout = 10000L), silent = TRUE); w <- aua_watch(app, 15L); e2e_wait_for_idle(app$driver, timeout = 180000L); aua(when, "confirmed:", w, "| written again:", file.mtime(f) > before) }
aua_open <- function(app, folder, when) { prot <- app$omic == "proteomics"; aua_tab(app); e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L); f <- e2e_input_id(app$omic, "design", if (prot) "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(app$driver, f, timeout = 60000L); e2e_set_input_and_idle(app$driver, f, folder, timeout = 60000L); e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L); w <- aua_watch(app, 25L); e2e_wait_for_idle(app$driver, timeout = 300000L)
  aua(when, "opened:", w, "| window:", tryCatch(.uxd_text(app, ".modal-body"), error = function(e) "none")) }
aua_list <- function(app, when) { .uxd_set(app, "main_tabs", "Contrasts"); aua(when, "lists:", .uxd_runs(app), "| comparisons:", .uxd_comparisons(app), "| table:", tryCatch(substr(.uxd_text(app, paste0("#", .uxd_id(app, "data_table"))), 1L, 900L), error = function(e) "?")) }
# old = TRUE: the session and the folder are written as before the record existed
aua_c <- function(lane_id, kind, old) test_that(paste("AUC", lane_id, kind, old), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste(kind, if (old) "OLD" else "new"); if (old) Sys.setenv(MULTISCHOLAR_AUD_OLD = "1") else Sys.unsetenv("MULTISCHOLAR_AUD_OLD")
  b <- aua_start(paste0("AUC", kind), "proteomics", lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, w); saved <- aua_disk(b); aua(w, "SAVED:", saved); m <- .uxd_file(b, "manifest.json"); aua(w, "manifest:", readLines(m)); folder <- tempfile("auc-"); dir.create(folder)
  aua_norm(b); e2e_stop_driver(b$driver); Sys.unsetenv("MULTISCHOLAR_AUD_OLD"); file.copy(list.files(b$paths$source_dir, AUA_FILES, full.names = TRUE), folder)
  r <- aua_start("", "proteomics", lane, root = b$root, import = FALSE); step <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  step("restart", { e2e_run_prot_da(r$driver, timeout = 300000L); e2e_wait_for_idle(r$driver, timeout = 300000L); aua(w, "restored:", .uxd_notes(r, "restored")); aua_tab(r); aua_list(r, paste(w, "restored")); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "after Undo")) })
  if (!old) step("save", { aua_resave(r, w); after <- aua_disk(r); aua(w, "AFTER:", after); aua(w, "CHECK same as saved:", identical(after, saved)) })
  if (old) step("way out", { aua_open(r, folder, paste(w, "WAY OUT")); aua_list(r, paste(w, "WAY OUT")); aua(w, "WAY OUT UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "WAY OUT after Undo")); aua_resave(r, paste(w, "WAY OUT")); after <- aua_disk(r); aua(w, "WAY OUT AFTER:", after); aua(w, "WAY OUT CHECK same as saved:", identical(after, saved)) })
  e2e_stop_driver(r$driver)
  o <- aua_start(paste0("AUCopen", kind), "proteomics", lane, import = FALSE)
  step("new project", { aua_open(o, folder, paste(w, "NEW PROJECT")); aua_list(o, paste(w, "NEW PROJECT")); aua(w, "NEW PROJECT UNDO:", .uxd_reset(o, "last_save")); aua_list(o, paste(w, "NEW PROJECT after Undo"))
    aua_resave(o, paste(w, "NEW PROJECT")); after <- aua_disk(o); aua(w, "NEW PROJECT AFTER:", after); aua(w, "NEW PROJECT CHECK same as saved:", identical(after, saved)) })
  e2e_stop_driver(o$driver); expect_true(TRUE)
})
# wide omics: the data imported again (same, then a changed file), Undo, Save
aua_w <- function(omic, lane_id, kind) test_that(paste("AUW", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; b <- aua_start(paste0("AUW", kind), omic, lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, kind); saved <- aua_disk(b); aua(kind, "SAVED:", saved)
  step <- function(what, expr) tryCatch(expr, error = function(e) aua(kind, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  seed <- e2e_lane_seed_path(lane); other <- file.path(tempdir(), paste0("changed-", basename(seed))); l <- readLines(seed); k <- length(l); l[[k]] <- gsub("([0-9])(,|\\t|$)", "\\15\\2", l[[k]], perl = TRUE); writeLines(l, other)
  for (what in c("same", "changed")) step(what, { d <- b$driver; w <- paste(kind, what); e2e_switch_workflow_tab(d, omic, "import", timeout = 120000L); e2e_wait_for_idle(d, timeout = 120000L)
    if (what == "same" && omic != "transcriptomics") e2e_upload_lane_inputs(d, lane) else e2e_upload_file(d, e2e_input_id(omic, "import", "assay1_file_std"), if (what == "same") seed else other)
    e2e_wait_for_idle(d, timeout = 120000L); Sys.sleep(5); if (omic == "transcriptomics") e2e_click_testid(d, "trx-import-process", timeout = 120000L) else e2e_click_process_import(d, omic); said <- aua_watch(b, 12L); e2e_wait_for_idle(d, timeout = 300000L); aua(w, "imported:", said, "| window:", tryCatch(.uxd_text(b, ".modal-body"), error = function(e) "none"))
    aua_tab(b); aua_list(b, paste(w, "imported")); aua(w, "UNDO:", .uxd_reset(b, "last_save")); aua_list(b, paste(w, "after Undo")); aua_resave(b, w); after <- aua_disk(b); aua(w, "AFTER:", after); aua(w, "CHECK same names and groups:", identical(sub(":[^:]*$", "", after), sub(":[^:]*$", "", saved)), "| same values:", identical(after, saved)) })
  e2e_stop_driver(b$driver); expect_true(TRUE)
})
aud_qc <- function(app, lane_id) { d <- app$driver; o <- app$omic; t <- 300000L
  if (lane_id == "prot_dia") e2e_run_prot_dia_qc(d, timeout = t) else if (lane_id == "prot_dia_limpa") e2e_run_prot_dia_limpa_qc(d, timeout = t) else e2e_run_prot_protein_qc(d, timeout = t)
  if (lane_id == "prot_dia_limpa") e2e_run_prot_dia_limpa_normalization_export(d, timeout = t) else e2e_run_prot_normalization_export(d, timeout = t)
  e2e_wait_for_step_status(d, o, "normalization", "complete", timeout = t); e2e_wait_for_idle(d, timeout = t) }
# a folder with a rename, opened in an empty project: Save, analysis and export, restart, session loaded, Undo, Save
aua_empty <- function(lane_id, kind) test_that(paste("AUE", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste(lane_id, kind); folder <- tempfile("aue-"); dir.create(folder)
  step <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  b <- aua_start(paste0("AUEsave", kind), "proteomics", lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, w); saved <- aua_disk(b); aua(w, "SAVED:", saved); file.copy(list.files(b$paths$source_dir, AUA_FILES, full.names = TRUE), folder); e2e_stop_driver(b$driver)
  o <- aua_start(paste0("AUEopen", kind), "proteomics", lane, import = FALSE)
  step("open", { aua_open(o, folder, w); aua_list(o, w); aua_resave(o, w); a <- aua_disk(o); aua(w, "CHECK opened and saved:", identical(a, saved)); if (!identical(a, saved)) aua(w, "GOT:", a); aud_qc(o, lane_id); aua(w, "analysed:", .uxd_notes(o, "analysed")) }); e2e_stop_driver(o$driver)
  r <- aua_start("", "proteomics", lane, root = o$root, import = FALSE)
  step("restart", { e2e_run_prot_da(r$driver, timeout = 300000L); e2e_wait_for_idle(r$driver, timeout = 300000L); aua_tab(r); aua_list(r, paste(w, "restored")); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "after Undo")); aua_resave(r, w); a <- aua_disk(r); aua(w, "CHECK restart, Undo, Save:", identical(a, saved)); if (!identical(a, saved)) aua(w, "GOT:", a) })
  e2e_stop_driver(r$driver); expect_true(TRUE)
})
# an older project (no record) analysed; restart, session loaded; the same data imported again; Undo; Save
aua_old <- function(lane_id, kind) test_that(paste("AUO", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("OLD", lane_id, kind); Sys.setenv(MULTISCHOLAR_AUD_OLD = "1")
  step <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  b <- aua_start(paste0("AUO", kind), "proteomics", lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, w); saved <- aua_disk(b); aua(w, "SAVED:", saved); aud_qc(b, lane_id); e2e_stop_driver(b$driver); Sys.unsetenv("MULTISCHOLAR_AUD_OLD")
  r <- aua_start("", "proteomics", lane, root = b$root, import = FALSE); d <- r$driver
  step("load", { e2e_run_prot_da(d, timeout = 300000L); e2e_wait_for_idle(d, timeout = 300000L) })
  step("import", { e2e_switch_workflow_tab(d, "proteomics", "setup_import", timeout = 120000L); e2e_wait_for_idle(d, timeout = 120000L); Sys.sleep(5); e2e_upload_lane_inputs(d, lane); e2e_wait_for_idle(d, timeout = 120000L); e2e_click_process_import(d, "proteomics"); aua(w, "imported again:", aua_watch(r, 20L), "| window:", tryCatch(.uxd_text(r, ".modal-body"), error = function(e) "none")) })
  step("undo", { aua_tab(r); aua_list(r, paste(w, "imported again")); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "after Undo")); aua_resave(r, w); a <- aua_disk(r); aua(w, "AFTER:", a); aua(w, "CHECK same as saved:", identical(a, saved)) })
  e2e_stop_driver(d); expect_true(TRUE)
})
# reopened project: session loaded; Save unchanged; one group changed and saved; checked by value and by comparison
aux_load <- function(app, when) { d <- app$driver; o <- app$omic; e2e_switch_workflow_tab(d, o, if (o == "proteomics") "differential_expression" else "de", timeout = 120000L); e2e_wait_for_idle(d, timeout = 120000L)
  e2e_click_da_load_session(d, o, timeout = 120000L); all <- character(); for (k in 1:120) { n <- .uxd_text(app, ".shiny-notification-content-text"); all <- unique(c(all, strsplit(n, " | ", fixed = TRUE)[[1L]])); if (grepl("Session loaded successfully|Error loading session", n)) break; Sys.sleep(1) }
  e2e_wait_for_idle(d, timeout = 300000L); aua(when, "load said:", paste(substr(all, 1L, 300L), collapse = " || ")); Sys.sleep(5); aua(when, "still on screen:", .uxd_text(app, ".shiny-notification-content-text")) }
aux_read <- function(app) { rd <- function(f) if (file.exists(.uxd_file(app, f))) paste(readLines(.uxd_file(app, f), warn = FALSE), collapse = " ") else "none"; list(design = aua_disk(app), contrasts = rd("contrast_strings.tab"), manifest = gsub("[[:space:]]+", " ", rd("manifest.json"))) }
aux_check <- function(app, want, contrasts, when) { got <- aux_read(app); aua(when, "CHECK groups by value:", identical(got$design, sort(want)), "| CHECK comparisons:", identical(got$contrasts, contrasts), "| manifest:", got$manifest); if (!identical(got$design, sort(want))) { aua(when, "WANT:", sort(want)); aua(when, "GOT:", got$design) }; if (!identical(got$contrasts, contrasts)) aua(when, "comparisons:", got$contrasts) }
aux_flip <- function(app, run, to) { .uxd_set(app, "main_tabs", "Assign Metadata"); .uxd_select(app, "selected_runs", run, TRUE); e2e_wait_for_input_id(app$driver, .uxd_id(app, "replicate_start"), timeout = 60000L); .uxd_set(app, "replicate_start", 9L); .uxd_select(app, "factor1_select", to); .uxd_click(app, "assign_metadata") }
aux_import <- function(app, lane, when) { d <- app$driver; o <- app$omic; e2e_switch_workflow_tab(d, o, if (o == "proteomics") "setup_import" else "import", timeout = 120000L); e2e_wait_for_idle(d, timeout = 120000L); Sys.sleep(5); e2e_upload_lane_inputs(d, lane)
  if (o == "metabolomics") e2e_set_input_and_idle(d, e2e_input_id(o, "import", "annotation_col_custom"), "Adduct"); if (o == "proteomics" && identical(app$lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(d, e2e_input_id(o, "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
  e2e_wait_for_idle(d, timeout = 120000L); e2e_click_process_import(d, o); aua(when, "import said:", aua_watch(app, 20L), "| window:", tryCatch(.uxd_text(app, ".modal-body"), error = function(e) "none")); e2e_wait_for_idle(d, timeout = 300000L) }
aux_main <- function(omic, lane_id, kind) test_that(paste("AUX", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUX", lane_id, kind); prot <- omic == "proteomics"
  step <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  b <- aua_start(paste0("AUX", kind), omic, lane); if (lane_id == "prot_dia_limpa") { e2e_stop_driver(b$driver); b <- aua_start(paste0("AUXl", kind), omic, lane, import = FALSE); b$lane_id <- lane_id; Sys.sleep(10); aux_import(b, lane, w) }
  g <- aua_design(b, lane); aua_kind(b, g, kind); last <- utils::tail(g[[1L]], 1L); .uxd_set(b, "main_tabs", "Remove Samples"); .uxd_select(b, "samples_to_remove", last, TRUE); .uxd_click(b, "remove_samples")
  aua_save(b, w); s <- aux_read(b); aua(w, "SAVED:", s$design); aua(w, "comparisons:", s$contrasts, "| manifest:", s$manifest); if (prot) aud_qc(b, lane_id) else aua_norm(b); e2e_stop_driver(b$driver)
  mover <- g[[1L]][[2L]]; to <- names(g)[[2L]]; flipped <- sub(paste0("^", mover, ":", names(g)[[1L]], ":"), paste0(mover, ":", to, ":"), s$design); aua(w, "mover", mover, "to", to, "changes lines:", sum(flipped != s$design))
  r <- aua_start("", omic, lane, root = b$root, import = FALSE); r$lane_id <- lane_id
  step("load", { aux_load(r, w); aua_tab(r); aua_list(r, paste(w, "reopened")) })
  step("save unchanged", { aua_resave(r, paste(w, "UNCHANGED")); aux_check(r, s$design, s$contrasts, paste(w, "UNCHANGED")) })
  if (prot) {
    step("save one group changed", { aux_flip(r, mover, to); aua_list(r, paste(w, "flipped")); aua_resave(r, paste(w, "FLIPPED")); aux_check(r, flipped, s$contrasts, paste(w, "FLIPPED")) })
    e2e_stop_driver(r$driver); r <- aua_start("", omic, lane, root = b$root, import = FALSE); r$lane_id <- lane_id
    step("import then load", { aux_import(r, lane, paste(w, "IMPORT FIRST")); aux_load(r, paste(w, "IMPORT FIRST")); aua_tab(r); aua_list(r, paste(w, "IMPORT FIRST")) })
    step("import again then load again", { aux_import(r, lane, paste(w, "AGAIN")); aux_load(r, paste(w, "AGAIN")); aua_tab(r); aua_list(r, paste(w, "AGAIN")) })
  } else {
    step("edits without data", { aux_flip(r, mover, to); aua_list(r, paste(w, "NO DATA flipped")); aua_rename(r, list(c(mover, "edited"))); aua(w, "NO DATA rename:", .uxd_notes(r, "rename")); aua_list(r, paste(w, "NO DATA renamed")); for (sc in c("sample_names", "last_save", "all")) { aua(w, "NO DATA reset", sc, ":", .uxd_reset(r, sc)); aua_list(r, paste(w, "NO DATA after", sc)) } })
    e2e_stop_driver(r$driver); r <- aua_start("", omic, lane, root = b$root, import = FALSE)
    step("as told", { aux_load(r, w); aua_tab(r); aux_flip(r, mover, to); aua_resave(r, paste(w, "AS TOLD refused")); aux_import(r, lane, paste(w, "AS TOLD")); aua_tab(r); aua_list(r, paste(w, "AS TOLD imported")); aua_resave(r, paste(w, "AS TOLD")); aux_check(r, s$design, s$contrasts, paste(w, "AS TOLD")) })
    writeLines("", con = nullfile()); e2e_stop_driver(r$driver)
  }
  if (prot) e2e_stop_driver(r$driver); expect_true(TRUE)
})
# lipid and metabolite: the other way out, the project's own folder opened without the data
aux_folder <- function(omic, lane_id, kind) test_that(paste("AUXF", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUXF", lane_id, kind); step <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 500L)))
  b <- aua_start(paste0("AUXF", kind), omic, lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, w); s <- aux_read(b); aua_norm(b); e2e_stop_driver(b$driver); mover <- g[[1L]][[2L]]; to <- names(g)[[2L]]; flipped <- sub(paste0("^", mover, ":", names(g)[[1L]], ":"), paste0(mover, ":", to, ":"), s$design)
  r <- aua_start("", omic, lane, root = b$root, import = FALSE)
  step("load, own folder", { aux_load(r, w); aua_open(r, r$paths$source_dir, w); aua_list(r, w); aua_resave(r, paste(w, "UNCHANGED")); aux_check(r, s$design, s$contrasts, paste(w, "UNCHANGED")); aux_flip(r, mover, to); aua_resave(r, paste(w, "FLIPPED")); aux_check(r, flipped, s$contrasts, paste(w, "FLIPPED")) })
  e2e_stop_driver(r$driver); r <- aua_start("", omic, lane, root = b$root, import = FALSE)
  step("import, then load", { aux_import(r, lane, paste(w, "IMPORT FIRST")); aux_load(r, paste(w, "IMPORT FIRST")); aua_tab(r); aua_list(r, paste(w, "IMPORT FIRST")); aua_resave(r, paste(w, "IMPORT FIRST")); aux_check(r, flipped, s$contrasts, paste(w, "IMPORT FIRST")) })
  e2e_stop_driver(r$driver); expect_true(TRUE)
})
# lipid and metabolite, as the refusal says: load the session, Save (refused), import the same data, look, Save; then the project's own folder
aux_logs <- function(app, w) { l <- tryCatch(utils::tail(as.character(app$driver$get_logs()$message), 45L), error = function(e) conditionMessage(e)); for (x in l) cat("AUL", w, substr(gsub("[[:space:]]+", " ", x), 1L, 400L), "\n") }
aux_told <- function(omic, lane_id, kind) test_that(paste("AUXT", lane_id, kind), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUXT", lane_id, kind)
  run <- function(app, what, expr) tryCatch(expr, error = function(e) { aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 300L)); aux_logs(app, paste(w, what)) })
  b <- aua_start(paste0("AUXT", kind), omic, lane); g <- aua_design(b, lane); aua_kind(b, g, kind); aua_save(b, w); s <- aux_read(b); aua(w, "SAVED:", s$design); aua_norm(b); e2e_stop_driver(b$driver); keep <- tempfile("keep-"); dir.create(keep); file.copy(b$root, keep, recursive = TRUE)
  again <- function() { unlink(as.character(b$root), recursive = TRUE); file.copy(file.path(keep, basename(as.character(b$root))), dirname(as.character(b$root)), recursive = TRUE); aua_start("", omic, lane, root = b$root, import = FALSE) }
  r <- again(); run(r, "as told", { aux_load(r, w); aua_tab(r); aua_resave(r, paste(w, "BEFORE THE DATA")); aux_import(r, lane, w); aua(w, "folder after the import alone:", aua_disk(r)); aua_tab(r); aua_list(r, paste(w, "imported")); aua_resave(r, paste(w, "AFTER THE DATA")); aux_check(r, s$design, s$contrasts, paste(w, "AFTER THE DATA")) }); e2e_stop_driver(r$driver)
  r <- again(); run(r, "import, then own folder", { aux_load(r, w); aux_import(r, lane, w); aua_open(r, r$paths$source_dir, paste(w, "OWN FOLDER AFTER THE IMPORT")); aua_list(r, paste(w, "OWN FOLDER AFTER THE IMPORT")); aux_check(r, s$design, s$contrasts, paste(w, "OWN FOLDER AFTER THE IMPORT")) }); e2e_stop_driver(r$driver)
  r <- again(); run(r, "own folder", { aux_load(r, w); aua_open(r, r$paths$source_dir, paste(w, "OWN FOLDER")); aua_list(r, paste(w, "OWN FOLDER")); aua_resave(r, paste(w, "OWN FOLDER")); aux_check(r, s$design, s$contrasts, paste(w, "OWN FOLDER")) }); e2e_stop_driver(r$driver)
  r <- again(); run(r, "import first", { aux_import(r, lane, w); aux_load(r, paste(w, "IMPORT FIRST")); aua_tab(r); aua_list(r, paste(w, "IMPORT FIRST")) }); e2e_stop_driver(r$driver)
  r <- again(); run(r, "reset all", { aux_load(r, w); aua_tab(r); aua(w, "reset all:", .uxd_reset(r, "all")); aua_list(r, paste(w, "after reset all")) }); e2e_stop_driver(r$driver)
  expect_true(TRUE)
})
# B6 again: swap or plain rename, with or without a removed sample, the same or changed data; `old`: a project without the record.
# Every saved name's values are traced to the imported sample they belong to, and that sample's group compared with the one first given.
aub_fixture <- function(lane, change) { home <- environment(e2e_lane_seed_path); while (!exists(".e2e_fixture_root", envir = home, inherits = FALSE)) home <- parent.env(home); root <- get(".e2e_fixture_root", envir = home)()
  if (!change) return(function() NULL); new <- tempfile("aub-fixture-"); dir.create(file.path(new, lane$fixture_dir), recursive = TRUE); file.copy(list.files(file.path(root, lane$fixture_dir), full.names = TRUE), file.path(new, lane$fixture_dir))
  for (f in Filter(Negate(is.null), list(lane$seed_file, lane$assay2_file))) { f <- file.path(new, lane$fixture_dir, f); l <- readLines(f); writeLines(l[-length(l)], f) }
  old <- get(".e2e_fixture_root", envir = home); locked <- bindingIsLocked(".e2e_fixture_root", home); if (locked) unlockBinding(".e2e_fixture_root", home); assign(".e2e_fixture_root", function() new, envir = home); function() assign(".e2e_fixture_root", old, envir = home) }
aub_sums <- function(app) { f <- sort(list.files(app$paths$source_dir, "^data_cln.*tab$", full.names = TRUE))[[1L]]; t <- utils::read.delim(f, check.names = FALSE); v <- vapply(t[vapply(t, is.numeric, NA)], sum, 0, na.rm = TRUE); v }
aub_check <- function(app, ref, given, when) { d <- .uxd_design_file(app); v <- aub_sums(app); who <- vapply(d$Run, function(r) { if (is.na(v[r])) return("NO-VALUES"); k <- names(ref)[abs(ref - v[[r]]) < 1e-9 * abs(v[[r]])]; paste(k, collapse = "/") }, "")
  aua(when, "design file name<-imported sample:group :", paste0(d$Run, "<-", who, ":", d$group)); aua(when, "CHECK every sample in the group it was given:", all(who %in% names(given)) && identical(unname(given[who]), d$group), "| samples:", nrow(d), "| comparisons:", readLines(.uxd_file(app, "contrast_strings.tab"), warn = FALSE), "| manifest:", gsub("[[:space:]]+", " ", paste(readLines(.uxd_file(app, "manifest.json"), warn = FALSE), collapse = " "))) }
aub_main <- function(omic, lane_id, kind, remove, change, old) test_that(paste("AUB", lane_id, kind, remove, change, old), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUB", lane_id, kind, if (remove) "removed" else "all", if (change) "changed" else "same", if (old) "OLD" else "new")
  run <- function(app, what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, ":", substr(conditionMessage(e), 1L, 300L)))
  if (old) Sys.setenv(MULTISCHOLAR_AUD_OLD = "1"); b <- aua_start(paste0("AUB", kind, if (remove) "r" else "", if (change) "c" else ""), omic, lane); ref <- aub_sums(b); g <- aua_design(b, lane); aua_kind(b, g, kind); given <- stats::setNames(rep(names(g), lengths(g)), unlist(g))
  last <- utils::tail(g[[1L]], 1L); if (remove) { .uxd_set(b, "main_tabs", "Remove Samples"); .uxd_select(b, "samples_to_remove", last, TRUE); .uxd_click(b, "remove_samples") }
  aua_save(b, w); aub_check(b, ref, given, paste(w, "FIRST SAVE")); aua_norm(b); e2e_stop_driver(b$driver); Sys.unsetenv("MULTISCHOLAR_AUD_OLD"); keep <- tempfile("keep-"); dir.create(keep); file.copy(b$root, keep, recursive = TRUE)
  r <- aua_start("", omic, lane, root = b$root, import = FALSE); back <- aub_fixture(lane, change)
  run(r, "sequence", { aux_load(r, w); aua_tab(r); aua_list(r, paste(w, "reopened")); aua_resave(r, paste(w, "BEFORE THE DATA")); aua(w, "reset all:", .uxd_reset(r, "all")); aux_import(r, lane, w); ref <- aub_sums(r); aua_tab(r); aua_list(r, paste(w, "after the import")); aua(w, "still on screen:", .uxd_text(r, ".shiny-notification-content-text"))
    .uxd_notes(r, "clear"); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "after Undo"))
    e2e_click_input_id(r$driver, .uxd_id(r, "save_results"), timeout = 120000L); aua(w, "SAVE says:", aua_watch(r, 12L)) 
    if (remove) { runs <- .uxd_runs(r); .uxd_set(r, "main_tabs", "Remove Samples"); .uxd_select(r, "samples_to_remove", last, TRUE); .uxd_click(r, "remove_samples") }
    aua_resave(r, paste(w, "AFTER THE DATA")); aub_check(r, ref, given, paste(w, "AFTER THE DATA")) })
  if (old) run(r, "assign again", { aua_design(r, lane); if (remove) { .uxd_set(r, "main_tabs", "Remove Samples"); .uxd_select(r, "samples_to_remove", last, TRUE); .uxd_click(r, "remove_samples") }; aua_resave(r, paste(w, "ASSIGNED AGAIN")); aub_check(r, ref, given, paste(w, "ASSIGNED AGAIN")) })
  e2e_stop_driver(r$driver); back(); expect_true(TRUE)
})
for (one in strsplit(Sys.getenv("MULTISCHOLAR_AUC", ""), ",")[[1L]]) { v <- strsplit(one, ":")[[1L]]; switch(v[[1L]], proteomics = aua_c(v[[2L]], v[[3L]], identical(v[4L], "old")), empty = aua_empty(v[[2L]], v[[3L]]), older = aua_old(v[[2L]], v[[3L]]), reopen = aux_main(v[[2L]], v[[3L]], v[[4L]]), b6 = aub_main(v[[2L]], v[[3L]], v[[4L]], v[[5L]] == "removed", v[[6L]] == "changed", identical(v[7L], "old")), told = aux_told(v[[2L]], v[[3L]], v[[4L]]), folder = aux_folder(v[[2L]], v[[3L]], v[[4L]]), aua_w(v[[1L]], v[[2L]], v[[3L]])) }

# IL: reopened project, the data imported again, then the saved session loaded; the page, a Save, the import again, a Save
for (one in strsplit(Sys.getenv("MULTISCHOLAR_AUG", ""), ",")[[1L]]) local({ v <- strsplit(one, ":")[[1L]]; omic <- v[[1L]]; lane_id <- v[[2L]]; kind <- v[[3L]]
  test_that(paste("AUG", one), { skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUG", lane_id, kind); run <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, substr(conditionMessage(e), 1L, 300L)))
    b <- aua_start(paste0("AUG", kind), omic, lane); ref <- aub_sums(b); g <- aua_design(b, lane); aua_kind(b, g, kind); given <- stats::setNames(rep(names(g), lengths(g)), unlist(g)); aua_save(b, w); aua_norm(b); e2e_stop_driver(b$driver)
    r <- aua_start("", omic, lane, root = b$root, import = FALSE)
    run("sequence", { aux_import(r, lane, w); aux_load(r, w); aua_tab(r); aua_list(r, paste(w, "import then load")); aua_resave(r, paste(w, "WITHOUT DATA")); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "after Undo"))
      aux_import(r, lane, w); aua_tab(r); aua_list(r, paste(w, "imported again")); aua_resave(r, paste(w, "SAVED")); aub_check(r, aub_sums(r), given, paste(w, "SAVED")) })
    e2e_stop_driver(r$driver); expect_true(TRUE) }) })

# H: whose rename record a loaded session's design gets. omic:lane:how ; S1 is the saved session; `given` are S1's groups by imported sample
auh_flip <- function(app, run, to, rep) { .uxd_set(app, "main_tabs", "Assign Metadata"); .uxd_select(app, "selected_runs", run, TRUE); e2e_wait_for_input_id(app$driver, .uxd_id(app, "replicate_start"), timeout = 60000L); .uxd_set(app, "replicate_start", rep); .uxd_select(app, "factor1_select", to); .uxd_click(app, "assign_metadata") }
auh_load <- function(app, w) { d <- app$driver; o <- app$omic; e2e_switch_workflow_tab(d, o, if (o == "proteomics") "differential_expression" else "de", timeout = 120000L); e2e_wait_for_idle(d, timeout = 120000L); e2e_click_da_load_session(d, o, timeout = 120000L); Sys.sleep(6)
  q <- tryCatch(.uxd_text(app, ".modal-body"), error = function(e) ""); if (nzchar(q)) { aua(w, "asked:", substr(q, 1L, 250L)); try(e2e_click_input_id(d, e2e_input_id(o, "da", "confirm_load_session"), timeout = 20000L)) }
  aua(w, "load said:", aua_watch(app, 20L)); e2e_wait_for_idle(d, timeout = 300000L) }
auh_sums <- function(app) if (app$omic == "proteomics") aua_sums(app) else aub_sums(app)
auh_check <- function(app, ref, given, when) { d <- .uxd_design_file(app); v <- auh_sums(app); who <- vapply(d$Run, function(r) { if (is.na(v[r])) return("NO-VALUES"); paste(names(ref)[abs(ref - v[[r]]) < 1e-9 * abs(v[[r]])], collapse = "/") }, "")
  aua(when, "name<-values of:group given:", paste0(d$Run, "<-", who, ":", d$group, " ", given[who]), "| CHECK group by value:", identical(as.character(d$group), unname(as.character(given[who])))) }
auh_save <- function(app, w) { e2e_click_input_id(app$driver, .uxd_id(app, "save_results"), timeout = 120000L); s <- aua_watch(app, 6L); try(e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_design_resave"), timeout = 10000L), silent = TRUE); aua(w, "saved:", s, "||", aua_watch(app, 15L)); e2e_wait_for_idle(app$driver, timeout = 300000L)
  aua(w, "file:", tryCatch({ x <- .uxd_design_file(app); paste0(x$Run, ":", x$group, x$replicates) }, error = function(e) conditionMessage(e)), "| manifest:", gsub("[[:space:]]+", " ", paste(readLines(.uxd_file(app, "manifest.json"), warn = FALSE), collapse = " "))) }
for (one in strsplit(Sys.getenv("MULTISCHOLAR_AUH", ""), ",")[[1L]]) local({ v <- strsplit(one, ":")[[1L]]; omic <- v[[1L]]; lane_id <- v[[2L]]; how <- v[[3L]]
  test_that(paste("AUH", one), { skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; w <- paste("AUH", lane_id, how); run <- function(what, expr) tryCatch(expr, error = function(e) aua(w, "ERROR in", what, substr(conditionMessage(e), 1L, 300L)))
    if (grepl("norecord", how)) Sys.setenv(MULTISCHOLAR_AUD_OLD = "1"); b <- aua_start(paste0("AUH", how), omic, lane); g <- aua_design(b, lane); x <- g[[1L]][[1L]]; y <- g[[2L]][[1L]]; given <- stats::setNames(rep(names(g), lengths(g)), unlist(g)); aua(w, "S1 groups by imported sample:", paste0(names(given), ":", given)); keep <- tempfile("auh-"); dir.create(keep)
    old <- how == "norecord"; if (old) how <- "relabel"; ref <- NULL
    run("first", { if (how == "second") aua_kind(b, g, "swap"); auh_save(b, paste(w, "S1")); ref <- auh_sums(b)
      if (how == "otherfolder") { file.copy(list.files(b$paths$source_dir, "^(design_matrix|data_cln.*|contrast_strings|assay_manifest|column_mapping|manifest|config)[.](tab|txt|json|ini)$", full.names = TRUE), keep); aua_kind(b, g, "swap"); auh_save(b, paste(w, "S1 swapped")) }
      if (omic == "proteomics") aud_qc(b, lane_id) else aua_norm(b); aua_tab(b)
      if (how == "relabel") { aua_kind(b, g, "swap"); auh_flip(b, y, names(g)[[2L]], 1L); auh_flip(b, x, names(g)[[1L]], 1L); auh_save(b, paste(w, "D2")) }
      if (how == "swaplater") { aua_kind(b, g, "swap"); auh_save(b, paste(w, "D2")) } })
    e2e_stop_driver(b$driver); Sys.unsetenv("MULTISCHOLAR_AUD_OLD"); r <- aua_start("", omic, lane, root = b$root, import = FALSE)
    run("sequence", { auh_load(r, w); aua_tab(r); aua_list(r, paste(w, "loaded"))
      if (how == "otherfolder") { aua_open(r, keep, w); aua_list(r, paste(w, "other folder open")); auh_load(r, paste(w, "again")); aua_tab(r); aua_list(r, paste(w, "loaded again")) }
      if (how == "second") { auh_load(r, paste(w, "again")); aua_tab(r); aua_list(r, paste(w, "loaded again")) }
      aux_import(r, lane, w); aua_tab(r); aua_list(r, paste(w, "IMPORTED AGAIN")); aua(w, "UNDO:", .uxd_reset(r, "last_save")); aua_list(r, paste(w, "AFTER UNDO")); auh_save(r, paste(w, "END")); auh_check(r, ref, given, paste(w, "END")) })
    e2e_stop_driver(r$driver); expect_true(TRUE) }) })

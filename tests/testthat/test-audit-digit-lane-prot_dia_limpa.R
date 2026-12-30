library(testthat)
# Audit: groups 24h and 1h through the app; are the per-sample columns of the results file filled? "ADL" lines.
test_that("ADL prot_dia_limpa", { skip_if_no_e2e_browser(); entry <- "prot_dia_limpa"; say <- function(...) message("ADL ", entry, " | ", gsub("\\s+", " ", paste0(...)))
  lane <- read_e2e_manifest()[[entry]]; groups <- unique(e2e_read_lane_design(lane)$group); parts <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
  map <- stats::setNames(c("24h", "1h", "3d", "7d")[seq_along(groups)], c(parts, setdiff(groups, parts))); lane$expected_contrasts <- list("24h_vs_1h")
  complete <- e2e_complete_prot_design_from_manifest; environment(complete) <- list2env(list(e2e_read_lane_design = function(lane) { x <- e2e_read_lane_design(lane); x$group <- unname(map[x$group]); x }), parent = environment(complete))
  case <- paste0("ADL-", entry); root <- file.path(tempdir(), paste0(case, "-", Sys.getpid())); dir.create(root, recursive = TRUE); paths <- e2e_proteomics_project_paths(root, case)
  d <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(e2e_stop_driver(d), add = TRUE); p <- "proteomics"
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, p, assert_digest = TRUE, timeout = 60000L); e2e_complete_project_setup(d, case, root, timeout = 60000L); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
  guiEntryInstallUniprotCache(paths); e2e_upload_lane_inputs(d, lane); limpa <- entry == "prot_dia_limpa"
  if (limpa) e2e_set_input_and_idle(d, e2e_input_id(p, "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
  e2e_click_process_import(d, p); e2e_wait_for_step_status(d, p, "setup_import", "complete", timeout = 180000L); complete(d, lane, timeout = 180000L); e2e_wait_for_step_status(d, p, "design_matrix", "complete", timeout = 180000L)
  if (limpa) { e2e_run_prot_dia_limpa_qc(d, timeout = 240000L); e2e_run_prot_dia_limpa_normalization_export(d, timeout = 300000L) } else {
    if (entry == "prot_dia") e2e_run_prot_dia_qc(d, timeout = 240000L) else e2e_run_prot_protein_qc(d, timeout = 240000L)
    e2e_wait_for_step_status(d, p, "quality_control", "complete", timeout = 240000L); e2e_run_prot_normalization_export(d, timeout = 900000L) }
  e2e_wait_for_step_status(d, p, "normalization", "complete", timeout = 900000L); e2e_run_prot_da(d, timeout = 240000L); e2e_wait_for_step_status(d, p, "differential_expression", "complete", timeout = 300000L); Sys.sleep(8)
  f <- list.files(root, "long_annot[.]tsv$", recursive = TRUE, full.names = TRUE); say("result files ", paste(unique(basename(f)), collapse = ",")); expect_gt(length(f), 0L)
  read <- function(x) utils::read.delim(x, check.names = FALSE, quote = "", comment.char = ""); x <- read(f[[1L]]); v <- grep("^(log2norm|raw|log2_before)", names(x), value = TRUE)
  say("rows ", nrow(x), " numerator ", unique(x$numerator)[1], " | value columns ", length(v), " wholly empty ", sum(vapply(x[v], function(z) all(is.na(z)), NA)), " | ", paste(sprintf("%s=%d", v, vapply(x[v], function(z) sum(!is.na(z)), 1L)), collapse = " "))
  dm <- read(list.files(root, "^design_matrix[.]tab$", recursive = TRUE, full.names = TRUE)[[1L]]); say("design ", paste(dm$Run, dm$group, collapse = ";"))
  others <- setdiff(list.files(root, "[.](tsv|tab|csv)$", recursive = TRUE, full.names = TRUE), f)
  for (o in others) { y <- tryCatch(if (grepl("csv$", o)) utils::read.csv(o, check.names = FALSE) else read(o), error = function(e) NULL); if (is.null(y) || !all(dm$Run %in% names(y)) || !names(x)[1] %in% names(y) || anyDuplicated(y[[names(x)[1]]])) next
    for (kind in c("log2norm", "log2_before_normalisation")) { ok <- vapply(seq_len(nrow(dm)), function(i) { n <- paste0(kind, ".", dm$Run[i], ".", dm$group[i]); if (!n %in% names(x)) return(NA); w <- y[[dm$Run[i]]][match(x[[1L]], y[[names(x)[1]]])]; isTRUE(all.equal(as.numeric(w), as.numeric(x[[n]]), tolerance = 1e-6)) }, NA)
      say("against ", basename(o), " ", kind, ": same ", sum(ok, na.rm = TRUE), " differ ", sum(!ok, na.rm = TRUE), " no column ", sum(is.na(ok))) } } })

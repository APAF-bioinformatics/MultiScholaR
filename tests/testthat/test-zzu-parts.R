# Audit probe (not for merge): enrichment without saved comparisons, small parts without a browser.
say <- function(...) cat(..., "\n", sep = "")
try1 <- function(tag, x) tryCatch(x, error = function(e) { say("!! ", tag, ": ", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 500)); NULL })
# Three groups, three samples each. `odd`: group C has only batch b3, so that with the batch in the model C is measured with one batch.
zzuRun <- function(root, annotations, saved, type = "DIA", generated, odd = FALSE, pairs = generated) {
  roles <- goPropReadTsv("t7-fixture-entries.tsv"); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS")); manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "zzu", type), WorkflowState$new(audit_enabled = FALSE)); on.exit(closeDIAStateAdapter(manager), add = TRUE)
  manager$.context$reference_states <- TRUE; manager$setWorkflowType(type); entries <- sort(roles$entry)
  design <- data.frame(Run = paste0("S", 1:9), group = rep(c("A", "B", "C"), each = 3L), batch = if (odd) c("b1", "b2", "b2", "b1", "b2", "b1", "b3", "b3", "b3") else rep(c("b1", "b2", "b3"), 3L), stringsAsFactors = FALSE)
  up <- roles$entry[roles$role == "p_term"]; down <- roles$entry[roles$role == "d_term"]; q <- goPropQuant(entries, up, down); r <- goPropQuant(entries, down, up); values <- cbind(q, S7 = r$S4, S8 = r$S5 + 0.05, S9 = r$S6 - 0.05)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = values, design_matrix = design, sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc", protein_id_table = data.frame(uniprot_acc = entries, gene_names = paste0("GENE", seq_along(entries)), stringsAsFactors = FALSE),
    args = list(globalParameters = list(workflow_type = type, use_limpa = FALSE, report_template = "DIA_report"), deAnalysisParameters = list(formula_string = "~ 0 + group")))
  setDIAStepProvenance(manager, "design_builder"); manager$saveState("correlation_filtered", object, list(), "fixture"); manager$.context$experiment_paths <- paths
  friendly <- function(x) vapply(strsplit(gsub("group", "", x), "-", fixed = TRUE), paste, "", collapse = "_vs_"); table <- data.frame(contrasts = pairs, full_format = paste0(friendly(pairs), "=", pairs), friendly_names = friendly(pairs), stringsAsFactors = FALSE)
  workflow <- list2env(c(list(state_manager = manager, tab_status = list(), qc_params = list(protein_qc = list()), config_list = list()), if (saved) list(contrasts_tbl = table)))
  formula <- if (odd) "~ 0 + group + batch" else "~ 0 + group"; out <- NULL
  withDIAStateScope(manager, function() { da <- new.env(parent = emptyenv()); da$current_s4_object <- getDIAStateReference(manager); da$contrasts_available <- if (saved) pairs else generated
    m <- runDIAReferenceDaAnalysis(list(formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da, workflow, paths, contrasts = if (saved) table, publish = FALSE)
    produceDIADaPublication(manager, m, annotations, 0.05, paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE)
    if (!saved) workflow$da_analysis_results_list <- m # as the app holds it
    say("   tested: ", paste(m$contrasts$friendly_names, collapse = ", "), "; left out: ", paste(vapply(m$not_estimable %||% list(), function(x) paste(x$comparison, x$reason), ""), collapse = " | "), "; every pair: ", isTRUE(m$comparisons_generated))
    parameters <- list(selected_contrast = m$contrasts$friendly_names[[1]], organism_taxid = "999999", up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE)
    out$run <<- runWorkflowEnrichment(workflow, omicGuiConfig("proteomics")$enrichment, m, parameters, paths, process_fn = processEnrichments, refuse_missing_da = TRUE) })
  record <- file.path(root, "analysis_record.json"); writeWorkflowAnalysisRecord(manager, record); state <- withDIAStateScope(manager, function() manager$getState("enrichment_completed"))
  c(out, list(evidence = goPropRunEvidence(state, paths$pathway_dir), record = record, manager = manager, outcomes = readComponentMetadata(manager, manager$.context$snapshot$states$enrichment_completed)$config$outcomes)) }
quiet <- function(x) { r <- NULL; o <- utils::capture.output(r <- suppressMessages(suppressWarnings(x))); cat(grep("^   (tested|!!)|^!! ", o, value = TRUE), sep = "\n"); cat("\n"); r }
ann <- function() goPropAnnotate(goPropT7Raw(), withr::local_tempdir(.local_envir = parent.frame()))
every <- c("groupA-groupB", "groupA-groupC", "groupB-groupC")

test_that("three groups: none saved against the same comparisons saved, by route", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); a <- ann()
  for (type in c("DIA", "LFQ", "TMT")) { x <- quiet(try1(paste(type, "none"), zzuRun(withr::local_tempdir(), a, FALSE, type, every))); y <- quiet(try1(paste(type, "saved"), zzuRun(withr::local_tempdir(), a, TRUE, type, every)))
    say("ZU ", type, ": comparisons with tables ", length(x$evidence$tables), " and ", length(y$evidence$tables), "; rows ", paste(unlist(lapply(x$evidence$tables, function(k) vapply(k, NROW, 1L))), collapse = ","), "; tables the same ", identical(x$evidence$tables, y$evidence$tables), "; plot data the same ", identical(x$evidence$plot_inputs, y$evidence$plot_inputs), "; files the same ", identical(x$evidence$files, y$evidence$files), " (", NROW(x$evidence$files), "); outcomes the same ", identical(x$outcomes, y$outcomes), "; settings the same ", identical(x$run$parameters, y$run$parameters)) }
  expect_true(TRUE) })

test_that("one comparison that the model cannot test: none saved, saved with it, saved without it", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); a <- ann()
  x <- quiet(try1("none saved", zzuRun(withr::local_tempdir(), a, FALSE, "DIA", every, TRUE))); y <- quiet(try1("saved, the comparison that cannot be tested included", zzuRun(withr::local_tempdir(), a, TRUE, "DIA", every, TRUE))); z <- quiet(try1("saved without it", zzuRun(withr::local_tempdir(), a, TRUE, "DIA", every, TRUE, every[1])))
  say("ZU not testable: none saved ", if (is.null(x)) "refused" else "ran", "; all saved ", if (is.null(y)) "refused" else "ran", "; without it saved ", if (is.null(z)) "refused" else "ran", "; first and last the same ", identical(x$evidence$tables, z$evidence$tables)); expect_true(TRUE) })

test_that("the record of a run without saved comparisons is replayed to the same tables", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); a <- ann(); root <- withr::local_tempdir(); x <- quiet(try1("none", zzuRun(root, a, FALSE, "DIA", every))); j <- jsonlite::fromJSON(x$record, simplifyVector = FALSE); s <- j$steps
  say("ZU record steps: ", paste(vapply(s, function(k) as.character(k$operation %||% "?"), ""), collapse = " > ")); e <- Filter(function(k) identical(k$operation, "enrichment"), s)[[1]]; say("   enrichment step: ", substr(as.character(jsonlite::toJSON(e[setdiff(names(e), c("inputs_sha", "outputs"))], auto_unbox = TRUE)), 1, 1500))
  r <- try1("replay", goPropReplay(root, x$record, withr::local_tempdir())); if (!is.null(r)) say("ZU replay: the same tables ", identical(goPropRunEvidence(r$state, r$pathway_dir)$tables, x$evidence$tables)); expect_true(TRUE) })

test_that("the zip of all comparisons: odd names, nothing found, no comparison", {
  skip_if_not(exists("writeOmicEnrichAllComparisons", asNamespace("MultiScholaR")))
  row <- function(k) data.frame(term_name = paste("term of", k), p_value = 0.01, directionality = "positive"); write_one <- function(file, contrast, results, ...) writeProtEnrichResultsDownloadArchive(file = file, selectedContrast = contrast, methodInfo = list(method = "gprofiler2", species_name = "human"), organismTaxid = "9606", upCutoff = 0, downCutoff = 0, qCutoff = 0.05, gprofilerResults = results$gprofiler, clusterprofilerResults = results$clusterprofiler, ...)
  zipped <- function(names, found = names) { raw <- paste0("raw", seq_along(names)); all <- stats::setNames(lapply(names, function(k) list(gprofiler_results = if (k %in% found) row(k), clusterprofiler_results = NULL, stringdb_results = NULL)), raw); tbl <- data.frame(contrasts = raw, friendly_names = names, stringsAsFactors = FALSE); f <- tempfile(fileext = ".zip"); e <- try1("zip", { writeOmicEnrichAllComparisons(f, names, all, tbl, write_one); TRUE }); if (is.null(e)) return(NULL); l <- zip::zip_list(f)$filename; l <- l[!grepl("/$", l)]; t <- tempfile(); dir.create(t); zip::unzip(f, exdir = t)
    ok <- vapply(names, function(k) { hit <- Filter(function(z) any(grepl(paste("Contrast:", k), readLines(z, warn = FALSE), fixed = TRUE)), list.files(t, "summary.txt$", recursive = TRUE, full.names = TRUE)); if (!length(hit)) return("none"); paste(vapply(hit, function(h) { v <- file.path(dirname(h), "gprofiler2_results.tsv"); paste0(basename(dirname(h)), if (file.exists(v)) paste0(" {", utils::read.delim(v)$term_name, "}") else " {no table}") }, ""), collapse = " + ") }, ""); say("ZU zip of ", length(names), ": ", length(l), " files; ", paste(names, ok, sep = " -> ", collapse = "; "), "; the same folder on Windows: ", anyDuplicated(tolower(unique(dirname(l)))) > 0) }
  zipped(c("KO_vs_WT", "HT_vs_WT", "KO_vs_HT"), c("KO_vs_WT", "KO_vs_HT")); zipped(c("A/B vs C", "A:B vs C", "A B vs C", "A_B_vs_C")); zipped(c("ko_vs_wt", "KO_vs_WT")); zipped(c("\u00b5M_vs_\u00df", "\u4e2d_vs_\u6587")); zipped("Time.2h_vs_Time.0h"); zipped(paste0(strrep("Long", 60), "_vs_WT")); zipped(c("CON_vs_NUL", "CON", "x.")); zipped(character(0)); zipped(NULL)
  expect_true(TRUE) })

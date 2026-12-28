# Audit probe (not for merge): do the other comparisons keep their terms and numbers when a saved comparison cannot be tested?
say <- function(...) cat(..., "\n", sep = "")
try1 <- function(tag, x) tryCatch(x, error = function(e) { say("!! ", tag, ": ", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 600)); NULL })
quiet <- function(x) { r <- NULL; o <- utils::capture.output(r <- suppressMessages(suppressWarnings(x))); k <- grep("^   (tested|!!)|^!! ", o, value = TRUE); if (length(k)) cat(k, sep = "\n"); cat("\n"); r }
ann <- function() goPropAnnotate(goPropT7Raw(), withr::local_tempdir(.local_envir = parent.frame()))
# Four groups, three samples each. A, B, C are spread over the batches b1..b3; D was measured only in its own batch b4.
zzwRun <- function(root, annotations, pairs, type = "DIA", taxid = "999999", lfc = 0) {
  generated <- c("groupA-groupB", "groupA-groupC", "groupA-groupD", "groupB-groupC", "groupB-groupD", "groupC-groupD"); saved <- !is.null(pairs); if (!saved) pairs <- generated
  roles <- goPropReadTsv("t7-fixture-entries.tsv"); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS")); manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "zzw", type), WorkflowState$new(audit_enabled = FALSE)); on.exit(closeDIAStateAdapter(manager), add = TRUE)
  manager$.context$reference_states <- TRUE; manager$setWorkflowType(type); entries <- sort(roles$entry)
  design <- data.frame(Run = paste0("S", 1:12), group = rep(c("A", "B", "C", "D"), each = 3L), batch = c(rep(c("b1", "b2", "b3"), 3L), rep("b4", 3L)), stringsAsFactors = FALSE)
  up <- roles$entry[roles$role == "p_term"]; down <- roles$entry[roles$role == "d_term"]; q <- goPropQuant(entries, up, down); r <- goPropQuant(entries, down[seq_along(down) %% 3 != 0], up[seq_along(up) %% 2 == 0]); s <- goPropQuant(entries, up[seq_along(up) %% 4 != 0], character(0))
  values <- cbind(q, S7 = r$S4, S8 = r$S5 + 0.05, S9 = r$S6 - 0.05, S10 = s$S4 + 0.02, S11 = s$S5 - 0.03, S12 = s$S6)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = values, design_matrix = design, sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc", protein_id_table = data.frame(uniprot_acc = entries, gene_names = paste0("GENE", seq_along(entries)), stringsAsFactors = FALSE),
    args = list(globalParameters = list(workflow_type = type, use_limpa = FALSE, report_template = "DIA_report"), deAnalysisParameters = list(formula_string = "~ 0 + group + batch")))
  setDIAStepProvenance(manager, "design_builder"); manager$saveState("correlation_filtered", object, list(), "fixture"); manager$.context$experiment_paths <- paths
  friendly <- function(x) vapply(strsplit(gsub("group", "", x), "-", fixed = TRUE), paste, "", collapse = "_vs_"); table <- data.frame(contrasts = pairs, full_format = paste0(friendly(pairs), "=", pairs), friendly_names = friendly(pairs), stringsAsFactors = FALSE)
  workflow <- list2env(c(list(state_manager = manager, tab_status = list(), qc_params = list(protein_qc = list()), config_list = list()), if (saved) list(contrasts_tbl = table))); out <- NULL
  withDIAStateScope(manager, function() { da <- new.env(parent = emptyenv()); da$current_s4_object <- getDIAStateReference(manager); da$contrasts_available <- pairs
    m <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group + batch", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da, workflow, paths, contrasts = if (saved) table, publish = FALSE)
    produceDIADaPublication(manager, m, annotations, 0.05, paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE); workflow$da_analysis_results_list <- m
    say("   tested: ", paste(m$contrasts$friendly_names, collapse = ", "), "; left out: ", paste(vapply(m$not_estimable %||% list(), function(x) as.character(x$comparison), ""), collapse = ", "))
    parameters <- list(selected_contrast = "A_vs_B", organism_taxid = taxid, up_cutoff = lfc, down_cutoff = -lfc, q_cutoff = 0.05, correction_method = "gSCS", enable_organism_filter = FALSE)
    out$run <<- runWorkflowEnrichment(workflow, omicGuiConfig("proteomics")$enrichment, m, parameters, paths, process_fn = processEnrichments, refuse_missing_da = TRUE); out$tested <<- m$contrasts })
  record <- file.path(root, "analysis_record.json"); writeWorkflowAnalysisRecord(manager, record); state <- withDIAStateScope(manager, function() manager$getState("enrichment_completed")); j <- jsonlite::read_json(record, simplifyVector = FALSE)
  e <- zzwEvidence(state, paths$pathway_dir)
  c(out, list(evidence = e, record = record, step = Filter(function(k) identical(k$operation, "enrichment"), j$steps)[[1]])) }
# goPropRunEvidence, also for the g:Profiler route (its results are lists).
zzwEvidence <- function(state, dir) { table <- function(r) if (is.null(r)) NULL else if (isS4(r)) r@result else r$result; files <- sort(list.files(dir)); d <- state@enrichment_data
  list(tables = lapply(d, function(k) lapply(k, table)), plot_inputs = lapply(d, function(k) lapply(k, function(r) if (is.null(r)) NA_character_ else digest::digest(attr(r, "enrichment_plot_inputs"), algo = "sha256"))),
    files = data.frame(file = files, sha256 = vapply(files, function(f) if (grepl("\\.tsv$", f)) digest::digest(file = file.path(dir, f), algo = "sha256") else "<exists>", ""), stringsAsFactors = FALSE)) }
# One line per comparison: number of terms and a digest of the terms with their numbers (sorted by term).
numbers <- function(x) for (k in names(x$evidence$tables)) for (d in names(x$evidence$tables[[k]])) { t <- x$evidence$tables[[k]][[d]]; if (is.null(t)) { say("     ", k, " ", d, ": none"); next }
  t <- as.data.frame(t); id <- intersect(c("ID", "term_id"), names(t))[1]; keep <- intersect(c("ID", "term_id", "GeneRatio", "BgRatio", "pvalue", "p_value", "p.adjust", "qvalue", "Count", "term_size", "query_size", "intersection_size", "geneID", "intersection", "directionality"), names(t)); t <- t[order(t[[id]]), keep, drop = FALSE]; row.names(t) <- NULL
  for (i in names(t)) if (is.numeric(t[[i]])) t[[i]] <- signif(as.numeric(t[[i]]), 10) else t[[i]] <- as.character(t[[i]])
  say("     ", k, " ", d, ": ", nrow(t), " terms, ", substr(digest::digest(utils::capture.output(utils::write.csv(t)), algo = "sha256"), 1, 12), "; first ", t[[1]][1], " ", paste(vapply(t[1, setdiff(names(t), c("geneID", "intersection")), drop = FALSE], as.character, ""), collapse = " ")) }
against <- function(tag, x, y) { if (is.null(x) || is.null(y)) return(say("ZW ", tag, ": not compared (", if (is.null(x)) "first missing " else "", if (is.null(y)) "second missing" else "", ")")); a <- x$evidence; b <- y$evidence; k <- intersect(names(a$tables), names(b$tables)); f <- merge(a$files, b$files, by = "file")
  say("ZW ", tag, ": comparisons ", paste(names(a$tables), collapse = ","), " // ", paste(names(b$tables), collapse = ","), "; shared ", length(k), "; tables the same ", paste(vapply(k, function(i) identical(a$tables[[i]], b$tables[[i]]), NA), collapse = ","), "; plot data the same ", paste(vapply(k, function(i) identical(a$plot_inputs[[i]], b$plot_inputs[[i]]), NA), collapse = ","), "; files ", NROW(a$files), " // ", NROW(b$files), ", shared ", nrow(f), ", same content ", sum(f$sha256.x == f$sha256.y), "; only first: ", paste(setdiff(a$files$file, b$files$file), collapse = " "), "; only second: ", paste(setdiff(b$files$file, a$files$file), collapse = " "))
  s <- list(x$step, y$step); for (i in setdiff(union(names(s[[1]]), names(s[[2]])), c("inputs_sha", "outputs", "at", "time", "committed_at", "result_entity_id", "input_entity_ids", "parameters"))) if (!identical(s[[1]][[i]], s[[2]][[i]])) say("     record ", i, ": ", substr(as.character(jsonlite::toJSON(s[[1]][[i]], auto_unbox = TRUE)), 1, 700), " // ", substr(as.character(jsonlite::toJSON(s[[2]][[i]], auto_unbox = TRUE)), 1, 700)) }

params <- function(tag, x, y) if (!is.null(x) && !is.null(y)) { g <- function(z) { p <- z$step$parameters; stats::setNames(p, vapply(p, function(i) as.character(i$name), "")) }; a <- g(x); b <- g(y); j <- function(i) as.character(jsonlite::toJSON(i, auto_unbox = TRUE)); n <- 0L
  for (i in union(names(a), names(b))) if (!identical(j(a[[i]]), j(b[[i]]))) { n <- n + 1L; say("     parameter ", i, ": ", substr(j(a[[i]]), 1, 900), " // ", substr(j(b[[i]]), 1, 900)) }; say("ZW ", tag, ": recorded parameters ", length(a), " // ", length(b), ", different ", n) }
test_that("three comparisons can be tested, three cannot: saved with them, saved without them, none saved", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false", ZZ_REAL_KERNEL = "1"); a <- ann()
  with <- c("groupA-groupD", "groupA-groupB", "groupC-groupD", "groupB-groupC", "groupA-groupC"); without <- with[c(2, 4, 5)]
  routes <- c(custom = "999999", if (exists("zzAuditGost", asNamespace("MultiScholaR"))) c(gprofiler = "9606"))
  for (r in names(routes)) for (type in if (r == "custom") c("DIA", "LFQ") else "DIA") { tag <- paste(r, type); say("## ", tag)
    y <- quiet(try1(paste(tag, "saved with"), zzwRun(withr::local_tempdir(), a, with, type, routes[[r]]))); z <- quiet(try1(paste(tag, "saved without"), zzwRun(withr::local_tempdir(), a, without, type, routes[[r]]))); x <- quiet(try1(paste(tag, "none saved"), zzwRun(withr::local_tempdir(), a, NULL, type, routes[[r]])))
    against(paste(tag, "with // without"), y, z); params(paste(tag, "with // without"), y, z); against(paste(tag, "none saved // without"), x, z)
    if (!is.null(y)) { say("   numbers, saved with:"); numbers(y) }; if (!is.null(z)) { say("   numbers, saved without:"); numbers(z) }
    if (!is.null(y) && type == "DIA" && r == "custom") { w <- quiet(try1("replay", goPropReplay(dirname(y$record), jsonlite::read_json(y$record, simplifyVector = FALSE), withr::local_tempdir()))); if (!is.null(w)) say("ZW replay of 'saved with': the same tables ", identical(zzwEvidence(w$state, w$pathway_dir)$tables, y$evidence$tables)) } }
  expect_true(TRUE) })


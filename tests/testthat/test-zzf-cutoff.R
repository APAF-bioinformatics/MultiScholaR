# Audit probe (not for merge): organism box empty against number typed, on both tools and four routes; an old strain run shown again.

try1 <- function(tag, x) tryCatch(x, error = function(e) { say("!! ", tag, ": ", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 700)); NULL })
quiet <- function(x) { r <- NULL; o <- utils::capture.output(r <- suppressMessages(suppressWarnings(x))); k <- grep("^ZE ", o, value = TRUE); if (length(k)) cat(k, sep = "\n"); cat("\n"); r }
dg <- function(x) substr(digest::digest(x, algo = "sha256"), 1, 12)
has <- function(f) exists(f, asNamespace("MultiScholaR"), inherits = FALSE)
# The annotation UniProt would give: `own` entries belong to the organism, the others to cow; some cow entries carry a gene name of the organism.
zeWorld <- function(taxon, own_taxon = taxon, own_lineage = "1 (no rank)") {
  raw <- goPropT7Raw(); raw$Gene.Names..ordered.locus. <- NULL; n <- nrow(raw); foreign <- seq(1L, n, by = 7L); set.seed(1)
  raw$Gene.Names <- paste0("GENE", seq_len(n), " ALT", seq_len(n)); raw$Gene.Names[foreign] <- paste0("COW", foreign)
  raw$Gene.Names[foreign[2:3]] <- c("GENE2 X", "GENE3"); raw$Gene.Names[5] <- ""; raw$Gene.Names[12] <- raw$Gene.Names[13]
  raw$Organism <- "Host"; raw$Organism[foreign] <- "Bos taurus (Bovine)"
  every <- raw; every$Organism..ID. <- as.integer(own_taxon); every$Taxonomic.lineage..Ids. <- own_lineage
  every$Organism..ID.[foreign] <- 9913L; every$Taxonomic.lineage..Ids.[foreign] <- "131567 (no rank), 9903 (genus)"
  noentry <- c(9L, 17L) # accessions UniProt does not know at all
  fasta <- data.frame(database_id = raw$Entry, gene_name = NA_character_, stringsAsFactors = FALSE)
  fasta$gene_name[c(5L, 9L)] <- c("FASTA5", "FASTA9"); fasta$gene_name[foreign[c(3L, 4L, 5L)]] <- c("GENE3", "COWFASTA", "GENE4")
  list(typed = raw[-c(foreign, noentry), ], every = every[-noentry, ], fasta = fasta, foreign = raw$Entry[foreign], ids = raw$Entry)
}
zeAnnotate <- function(raw, world, fasta = TRUE) { a <- goPropAnnotate(raw, withr::local_tempdir(.local_envir = parent.frame())); if (fasta) fillAnnotationGeneNamesFromFasta(a, world$ids, world$fasta) else a }
zeRun <- function(root, annotations, fasta, type, taxid, groups = FALSE, strain = FALSE, keep = FALSE, q = 0.05, filter = FALSE) {
  roles <- goPropReadTsv("t7-fixture-entries.tsv"); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  saveRDS(annotations, file.path(paths$source_dir, "uniprot_dat_cln.RDS")); saveRDS(fasta, file.path(paths$source_dir, "aa_seq_tbl_final.RDS"))
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "zze", type), WorkflowState$new(audit_enabled = FALSE)); if (!keep) on.exit(closeDIAStateAdapter(manager), add = TRUE)
  manager$.context$reference_states <- TRUE; manager$setWorkflowType(type); entries <- sort(roles$entry)
  quant <- goPropQuant(entries, roles$entry[roles$role == "p_term"], roles$entry[roles$role == "d_term"])
  if (groups) { quant$uniprot_acc[seq(4L, nrow(quant), by = 9L)] <- paste0(quant$uniprot_acc[seq(4L, nrow(quant), by = 9L)], "-2"); g <- seq(6L, nrow(quant) - 1L, by = 13L); quant$uniprot_acc[g] <- paste(quant$uniprot_acc[g], "Q99999", sep = ";") }
  design <- data.frame(Run = paste0("S", 1:6), group = rep(c("A", "B"), each = 3L), stringsAsFactors = FALSE)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, design_matrix = design, sample_id = "Run", group_id = "group", protein_id_column = "uniprot_acc", protein_id_table = data.frame(uniprot_acc = quant$uniprot_acc, stringsAsFactors = FALSE),
    args = list(globalParameters = list(workflow_type = type, use_limpa = identical(type, "DIA_LIMPA"), report_template = "DIA_report"), deAnalysisParameters = list(formula_string = "~ 0 + group")))
  setDIAStepProvenance(manager, "design_builder"); manager$saveState("correlation_filtered", object, list(), "fixture"); manager$.context$experiment_paths <- paths
  contrasts <- data.frame(contrasts = "groupB-groupA", full_format = "B_vs_A=groupB-groupA", friendly_names = "B_vs_A", stringsAsFactors = FALSE)
  workflow <- list2env(list(state_manager = manager, contrasts_tbl = contrasts, tab_status = list(), qc_params = list(protein_qc = list()), config_list = list(), aa_seq_tbl_final = fasta, uniprot_dat_cln = annotations)); out <- list()
  asked <- list(); if (strain) withr::local_options(MultiScholaR.enrichment_strain_species = "strain")
  testthat::local_mocked_bindings(gost = function(query, organism, custom_bg, ...) { asked[[length(asked) + 1L]] <<- list(query = query, organism = organism, background = custom_bg); structure(list(result = NULL), class = "x"); NULL }, .package = "gprofiler2")
  withDIAStateScope(manager, function() { da <- new.env(parent = emptyenv()); da$current_s4_object <- getDIAStateReference(manager); da$contrasts_available <- contrasts$contrasts
    m <- runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da, workflow, paths, contrasts = contrasts, publish = FALSE)
    shown <- protDaDisplayAnnotations(annotations, workflow)
    produceDIADaPublication(manager, m, shown, 0.05, paths[c("da_output_dir", "publication_graphs_dir")], save_assets = FALSE); workflow$da_analysis_results_list <- m; out$manifest <<- m
    parameters <- list(selected_contrast = "B_vs_A", organism_taxid = taxid, up_cutoff = 0, down_cutoff = 0, q_cutoff = q, correction_method = "gSCS", enable_organism_filter = filter)
    out$run <<- runWorkflowEnrichment(workflow, omicGuiConfig("proteomics")$enrichment, m, parameters, paths, process_fn = processEnrichments, refuse_missing_da = TRUE) })
  record <- file.path(root, "analysis_record.json"); writeWorkflowAnalysisRecord(manager, record); state <- withDIAStateScope(manager, function() manager$getState("enrichment_completed")); j <- jsonlite::read_json(record, simplifyVector = FALSE)
  tables <- lapply(state@enrichment_data, function(k) lapply(k, function(r) if (is.null(r)) NULL else if (isS4(r)) r@result else r$result)); files <- sort(list.files(paths$pathway_dir, "tsv$"))
  c(out, list(asked = asked, tables = tables, files = vapply(files, function(f) digest::digest(file = file.path(paths$pathway_dir, f), algo = "sha256"), ""), step = Filter(function(k) identical(k$operation, "enrichment"), j$steps)[[1]], root = root, paths = paths, workflow = workflow, manager = manager,
    da_columns = names(utils::read.delim(list.files(paths$da_output_dir, "long_annot.tsv$", full.names = TRUE)[1], nrows = 1))))
}
# Audit probe (not for merge): the significance cutoff's start value (S-25) in the page's own server.
say <- function(...) cat("ZF ", ..., "\n", sep = "")
page <- function(body) {
  sent <- numeric(); q <- NULL
  testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, value, ...) if (identical(inputId, "q_cutoff")) sent <<- c(sent, value), .package = "shiny")
  bus <- shiny::reactiveValues(); ran <- shiny::reactiveVal(NULL); stale <- shiny::reactiveVal(FALSE); tab <- shiny::reactiveVal("a")
  shiny::testServer(function(input, output, session) registerOmicEnrichCutoffStart(session, output, input, bus, omicGuiConfig("proteomics")$enrichment, ran, stale, tab), {
    # what a browser does: the box takes what the page sent and tells it back
    settle <- function() { for (i in 1:4) { session$flushReact(); if (length(sent)) { v <- utils::tail(sent, 1); sent <<- numeric(); session$setInputs(q_cutoff = v) } }; input$q_cutoff }
    type <- function(v) { session$setInputs(q_cutoff = v); settle() }
    note <- function() gsub("<[^>]+>", "", paste(output$da_threshold_note$html, collapse = ""))
    other_tab <- function() { tab(paste(tab(), "x")); settle() }
    session$setInputs(q_cutoff = 0.05); settle(); body(list(type = type, settle = settle, note = note, other_tab = other_tab, bus = bus, ran = ran, stale = stale, input = input)) }) }
show <- function(p) paste0(p$input$q_cutoff, " [", p$note(), "]")
test_that("the start value, typed values, tabs, runs and loads", {
  page(function(p) { say("1 no differential analysis: ", show(p)); p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); say("1 differential analysis at 0.01: ", show(p))
    p$type(0.05); say("1 user types 0.05: ", show(p)); p$other_tab(); say("1 user opens another page and comes back: ", show(p)) })
  page(function(p) { p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); p$type(0.2); p$other_tab(); say("2 typed 0.2, another page and back: ", show(p)); p$ran(list(q_cutoff = 0.2)); p$settle(); p$bus$da_ui_params <- list(q_value_threshold = 0.03); p$stale(TRUE); p$settle(); p$other_tab(); say("2 run, then the differential analysis again at 0.03: ", show(p))
    p$bus$session_reloaded <- 1; p$ran(NULL); p$stale(FALSE); p$settle(); say("2 a session without enrichment results loaded: ", show(p)) })
  page(function(p) { p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); p$type(0.01); say("3 user types the same 0.01: ", show(p)); p$bus$da_ui_params <- list(q_value_threshold = 0.1); p$settle(); say("3 differential analysis again at 0.1: ", show(p)) })
  page(function(p) { p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); p$bus$da_ui_params <- list(q_value_threshold = 0.1); p$settle(); p$type(0.01); say("4 analysis at 0.01, again at 0.1, user types 0.01: ", show(p)); p$other_tab(); say("4 another page and back: ", show(p)) })
  page(function(p) { p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); p$type(0.05); p$ran(list(q_cutoff = 0.05)); p$settle(); say("5 typed 0.05 and run at once: ", show(p)); p$bus$da_ui_params <- list(q_value_threshold = 0.02); p$stale(TRUE); p$settle(); say("5 differential analysis again at 0.02: ", show(p)) })
  page(function(p) { p$bus$da_ui_params <- list(q_value_threshold = 0.01); p$settle(); p$ran(list(q_cutoff = 0.2)); p$bus$session_reloaded <- 1; p$settle(); say("6 session loaded whose run used 0.2: ", show(p)); p$other_tab(); say("6 another page and back: ", show(p)) })
  expect_true(TRUE) })
test_that("a differential analysis that does not finish", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); w <- zeWorld("9606"); r <- zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w), w$fasta, "DIA", "9606", keep = TRUE); m <- r$manager; flow <- r$workflow
  say("7 after an analysis at 0.05: the page takes ", flow$da_ui_params$q_value_threshold, "; the results' own cutoff ", r$manifest$parameters$qvalue)
  withDIAStateScope(m, function() { da <- new.env(parent = emptyenv()); da$current_s4_object <- getDIAStateReference(m); da$contrasts_available <- "groupB-groupA"
    testthat::with_mocked_bindings(tryCatch(runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.01, treat_lfc_cutoff = 0), da, flow, r$paths, contrasts = flow$contrasts_tbl, publish = FALSE), error = function(e) say("7 second analysis at 0.01 stopped: ", conditionMessage(e))), acceptDIADaManifest = function(...) stop("simulated failure")) })
  say("7 now the page takes ", flow$da_ui_params$q_value_threshold, "; the results held are still current ", omicEnrichManifestCurrent(flow, r$manifest)); closeDIAStateAdapter(m); expect_true(TRUE) })
test_that("the order of messages between page and box", {
  run <- function(tag, steps) { sent <- numeric()
    testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, value, ...) if (identical(inputId, "q_cutoff")) sent <<- c(sent, value), .package = "shiny")
    bus <- shiny::reactiveValues(); ran <- shiny::reactiveVal(NULL); stale <- shiny::reactiveVal(FALSE); tab <- shiny::reactiveVal("a")
    shiny::testServer(function(input, output, session) registerOmicEnrichCutoffStart(session, output, input, bus, omicGuiConfig("proteomics")$enrichment, ran, stale, tab), {
      note <- function() gsub("<[^>]+>", "", paste(output$da_threshold_note$html, collapse = "")); steps(session, bus, ran, tab, function(v) { session$setInputs(q_cutoff = v); session$flushReact() }, function() session$flushReact())
      say(tag, ": box ", input$q_cutoff, "; sent in all ", paste(sent, collapse = ","), " [", note(), "]") }) }
  da <- function(bus, v) bus$da_ui_params <- list(q_value_threshold = v)
  run("8 analysis known before the box reports first; then a new analysis at 0.02", function(s, b, r, t, box, f) { da(b, 0.01); f(); box(0.05); box(0.01); da(b, 0.02); f() })
  run("9 a second load message before the box answered; then a new analysis at 0.02", function(s, b, r, t, box, f) { box(0.05); da(b, 0.01); b$native_session_restored <- 1; f(); b$session_reloaded <- 1; f(); box(0.01); da(b, 0.02); f() })
  run("10 typed 0.2, then this window's own session loaded again", function(s, b, r, t, box, f) { box(0.05); da(b, 0.01); f(); box(0.01); box(0.2); b$session_reloaded <- 1; f() })
  run("11 box emptied, another page and back", function(s, b, r, t, box, f) { box(0.05); da(b, 0.01); f(); box(0.01); box(NA_real_); t("b"); f() })
  run("12 sent twice while the page was hidden, answered once; then a new analysis at 0.02", function(s, b, r, t, box, f) { box(0.05); da(b, 0.01); f(); t("b"); f(); box(0.01); da(b, 0.02); f() })
  expect_true(TRUE) })
test_that("what a load says about a typed value", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  for (typed in list(0.2, NA_real_, 0.01)) { shown <- list()
    testthat::local_mocked_bindings(updateNumericInput = function(...) invisible(NULL), showNotification = function(ui, ..., id = NULL) { shown[[length(shown) + 1L]] <<- paste0("<", id, "> ", ui); invisible("x") }, .package = "shiny")
    bus <- shiny::reactiveValues(da_ui_params = list(q_value_threshold = 0.01)); ran <- shiny::reactiveVal(NULL)
    shiny::testServer(function(input, output, session) registerOmicEnrichCutoffStart(session, output, input, bus, omicGuiConfig("proteomics")$enrichment, ran, shiny::reactiveVal(FALSE)), {
      session$setInputs(q_cutoff = 0.05); session$setInputs(q_cutoff = 0.01); session$setInputs(q_cutoff = 0.3); session$setInputs(q_cutoff = typed)
      showOmicSessionLoadedNotice(session, "First session loaded.", 10); bus$session_reloaded <- 1; session$flushReact(); say("13 typed ", typed, ", a load with its own notice: ", paste(unlist(shown), collapse = " || "))
      shown <<- list(); session$setInputs(q_cutoff = 0.4); bus$native_session_restored <- 2; session$flushReact(); say("13 typed 0.4, then a load that shows no such notice: ", paste(unlist(shown), collapse = " || ")) }) }
  expect_true(TRUE) })

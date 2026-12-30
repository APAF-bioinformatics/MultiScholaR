# Audit probe (not for merge): organism box empty against number typed, on both tools and four routes; an old strain run shown again.
say <- function(...) cat("ZE ", ..., "\n", sep = "")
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
withMocked <- function(...) quiet(try1(..1, ..2))
zeCompare <- function(tag, typed, empty) { if (is.null(typed) || is.null(empty)) return(say(tag, ": not compared"))
  say(tag, ": sent to g:Profiler the same ", identical(typed$asked, empty$asked), " (", length(typed$asked), " lists; background ", paste(vapply(typed$asked, function(x) length(x$background), 0L), collapse = ","), "; twice in a list ", sum(vapply(empty$asked, function(x) anyDuplicated(x$query) + anyDuplicated(x$background), 0L)), "); result tables the same ", identical(typed$tables, empty$tables), "; files ", length(typed$files), "/", length(empty$files), " the same ", identical(typed$files, empty$files),
    "; terms ", paste(vapply(typed$tables[[1]], function(t) if (is.null(t)) 0L else nrow(t), 0L), collapse = "+"), "; digest typed ", dg(typed$asked), " ", dg(lapply(typed$tables, lapply, function(t) if (is.null(t)) NULL else as.list(as.data.frame(t)))))
  o <- function(x) x$step$outcomes; for (i in setdiff(union(names(o(typed)), names(o(empty))), c("annotation_sha256", "da_inputs_sha256"))) if (!identical(o(typed)[[i]], o(empty)[[i]])) say("   outcome ", i, ": ", jsonlite::toJSON(o(typed)[[i]], auto_unbox = TRUE), " // ", jsonlite::toJSON(o(empty)[[i]], auto_unbox = TRUE))
  if (length(typed$asked)) say("   background names of cow proteins, from the FASTA file: ", paste(intersect(c("COWFASTA", grep("^COW", typed$asked[[1]]$background, value = TRUE)), typed$asked[[1]]$background), collapse = ","), "; only in the empty run: ", paste(setdiff(empty$asked[[1]]$background, typed$asked[[1]]$background), collapse = ",")) }

test_that("an empty box gives what the typed number gives, on every route", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  for (route in c("custom", "gprofiler")) for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT")) for (groups in c(FALSE, TRUE)) {
    taxon <- if (route == "custom") "999999" else "9606"; w <- zeWorld(taxon); tag <- paste(route, type, if (groups) "with isoforms and groups" else "single accessions")
    typed <- withMocked(paste(tag, "typed"), zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w), w$fasta, type, taxon, groups))
    empty <- if (has("protEnrichOrganismScope")) withMocked(paste(tag, "empty"), zeRun(withr::local_tempdir(), zeAnnotate(w$every, w), w$fasta, type, taxon, groups)) else typed
    zeCompare(tag, typed, empty) }
  if (has("protEnrichOrganismScope")) { say("columns of the differential table only with an empty box: ", paste(setdiff(empty$da_columns, typed$da_columns), collapse = ", "))
    # a strain's entries filed under the strain; the species number typed later
    w <- zeWorld("4932", "559292", "4930 (genus), 4932 (species)"); typed <- withMocked("yeast typed", zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w), w$fasta, "DIA", "4932")); empty <- withMocked("yeast empty", zeRun(withr::local_tempdir(), zeAnnotate(w$every, w), w$fasta, "DIA", "4932")); zeCompare("yeast 4932, entries under 559292", typed, empty)
    empty <- withMocked("yeast empty 559292", zeRun(withr::local_tempdir(), zeAnnotate(w$every, w), w$fasta, "DIA", "559292")); typed <- withMocked("yeast typed 559292", zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w), w$fasta, "DIA", "559292")); zeCompare("yeast 559292", typed, empty); if (length(empty$asked)) say("   organism asked for: ", empty$asked[[1]]$organism)
    # the FASTA table is not in the session
    w <- zeWorld("9606"); none <- NULL; typed <- withMocked("no fasta typed", zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w, FALSE), none, "DIA", "9606")); empty <- withMocked("no fasta empty", zeRun(withr::local_tempdir(), zeAnnotate(w$every, w, FALSE), none, "DIA", "9606")); zeCompare("no FASTA table", typed, empty)
    # a second lookup for a mixed FASTA with a number, in the same project folder, after a first one with an empty box
    cache <- withr::local_tempdir(); w <- zeWorld("9606"); restore <- goPropReplaceBinding("MultiScholaR", "directUniprotDownload", function(input_tbl, output_path, taxon_id, ...) if (is.na(taxon_id)) w$every else w$every[, setdiff(names(w$every), c("Organism..ID.", "Taxonomic.lineage..Ids."))]); look <- function(taxon) suppressMessages(getUniprotAnnotations(data.frame(Protein.Ids = w$ids), cache_dir = cache, taxon_id = taxon, organism_filter = FALSE)); on.exit(restore(), add = TRUE); invisible(look(NA_real_)); second <- look(9606); restore()
    say("mixed lookup with a number after an empty-box lookup in the same folder: has the organism columns ", "Organism..ID." %in% names(second)) }
  expect_true(TRUE) })

test_that("an old run entered as 559292, shown again", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); w <- zeWorld("559292")
  old <- withMocked("old strain run", zeRun(withr::local_tempdir(), zeAnnotate(w$typed, w), w$fasta, "DIA", "559292", strain = TRUE, keep = TRUE)); skip_if(is.null(old))
  say("made as: ", old$run$method$method, "; recorded ", paste(vapply(old$step$parameters, function(p) as.character(p$name), ""), collapse = " "))
  config <- omicGuiConfig("proteomics")$enrichment; seen <- NULL
  shiny::testServer(function(input, output, session) { bus <- shiny::reactiveValues(state_manager = old$manager, contrasts_tbl = old$workflow$contrasts_tbl, tab_status = list(), da_analysis_results_list = old$manifest); runOmicEnrichServer(input, output, session, "x", bus, old$paths, config, NULL) }, {
    session$setInputs(organism_taxid = "559292", q_cutoff = 0.05, up_cutoff = 0, down_cutoff = 0, correction_method = "gSCS", selected_contrast = "B_vs_A"); session$flushReact(); bus$native_session_restored <- 1; session$flushReact(); session$flushReact()
    seen <<- try1("status", output$enrichment_status); zip <- try1("download", output$download_enrichment_results); if (!is.null(zip)) { d <- tempfile(); dir.create(d); utils::unzip(zip, exdir = d); say("summary file: ", paste(utils::head(readLines(list.files(d, "summary", full.names = TRUE)), 22), collapse = " | ")); say("files: ", paste(list.files(d), collapse = " ")) }
    for (o in c("gprofiler_summary_stats", "clusterprofiler_summary_stats", "enrich_card")) { v <- try1(o, output[[o]]); if (!is.null(v)) say(o, ": ", substr(gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(unlist(v), collapse = " "))), 1, 900)) } })
  say("status: ", gsub("\n+", " | ", seen %||% "")); closeDIAStateAdapter(old$manager); expect_true(TRUE) })

test_that("Ensembl identifiers and an empty box: the notice, and what typing the number afterwards does", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false"); ids <- sprintf("ENSP%011d", 1:30); told <- NULL
  if (has("protEnrichOrganismScope")) { out <- quiet(withCallingHandlers(getUniprotAnnotationsFull(data.frame(Protein.Ids = ids), "Protein.Ids", withr::local_tempdir(), taxon_id = NA_real_, organism_filter = FALSE), prot_annotation_uniprot_empty = function(w) told <<- uniprotOutcomeFromCondition(w))); say("notice, number not entered: ", uniprotAnnotationNotice(told))
    withr::with_options(list(), { told <- NULL; quiet(try1("NULL number", withCallingHandlers(getUniprotAnnotationsFull(data.frame(Protein.Ids = ids), "Protein.Ids", withr::local_tempdir(), taxon_id = NULL, organism_filter = FALSE), prot_annotation_uniprot_empty = function(w) told <<- uniprotOutcomeFromCondition(w)))); say("notice, number NULL (a loaded session without one): ", if (is.null(told)) "none" else uniprotAnnotationNotice(told)) }) }
  root <- withr::local_tempdir(); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  bus <- shiny::reactiveValues(taxon_id = NA_real_, organism_name = "", tab_status = list(setup_import = "complete"), data_tbl = data.frame(Protein.Ids = ids), data_cln = data.frame(Protein.Ids = ids))
  try1("import module", shiny::testServer(mod_prot_import_server, args = list(workflow_data = bus, experiment_paths = paths), { session$setInputs(taxon_id = NA, organism_name = ""); session$flushReact(); session$setInputs(taxon_id = 9606, organism_name = "Homo sapiens"); session$flushReact(); session$elapse(2000); say("number typed on the import page after the import; the project then holds: ", shiny::isolate(workflow_data$taxon_id)) }))
  try1("enrichment module", shiny::testServer(function(input, output, session) runOmicEnrichServer(input, output, session, "x", bus, paths, omicGuiConfig("proteomics")$enrichment, NULL), { session$setInputs(organism_taxid = "9606"); session$flushReact(); say("number typed on the enrichment page; the project then holds: ", shiny::isolate(bus$taxon_id)) }))
  expect_true(TRUE) })

test_that("a project without a number: the lookup, and what the enrichment page's box keeps", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  testthat::local_mocked_bindings(req_perform = function(req, ...) { u <- httr2::url_parse(req$url)$query; say("asked UniProt: fields ", utils::URLdecode(u$fields), "; query ", utils::URLdecode(u$query)); httr2::response(200L, headers = list(`content-type` = "text/plain"), body = charToRaw("Entry\tGene Names\tGene Ontology IDs\tOrganism (ID)\tTaxonomic lineage (Ids)\nP04637\tTP53\tGO:0005634\t9606\t9605 (genus)\n")) }, .package = "httr2")
  for (number in list(NULL, NA_real_, 9606)) { r <- quiet(try1("lookup", getUniprotAnnotationsFull(data.frame(Protein.Ids = "P04637"), "Protein.Ids", withr::local_tempdir(), taxon_id = number, api_delay = 0, organism_filter = !(is.null(number) || is.na(number))))); say("number ", if (is.null(number)) "NULL" else number, ": rows ", NROW(r), "; columns ", paste(names(r), collapse = ",")) }
  sent <- character(); testthat::local_mocked_bindings(updateTextInput = function(session, inputId, value = NULL, ...) if (identical(inputId, "organism_taxid")) sent <<- c(sent, as.character(value)), .package = "shiny")
  bus <- shiny::reactiveValues(); try1("prefill", shiny::testServer(function(input, output, session) registerOmicEnrichBusObservers(session, bus, omicGuiConfig("proteomics")$enrichment), { session$flushReact(); bus$taxon_id <- 9606; session$flushReact(); bus$taxon_id <- NULL; session$flushReact(); say("project with 9606, then a session that records no number: sent to the box '", paste(sent, collapse = "', '"), "'"); bus$taxon_id <- 10090; session$flushReact(); bus$taxon_id <- NA_real_; session$flushReact(); say("then 10090, then a new import with an empty box: '", paste(sent, collapse = "', '"), "'") }))
  if (has("protEnrichOrganismScope")) { w <- zeWorld("9606"); quiet(try1("a number no entry has", zeRun(withr::local_tempdir(), zeAnnotate(w$every, w), w$fasta, "DIA", "10116"))) }
  expect_true(TRUE) })

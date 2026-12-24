# Audit, third check: whole journeys with real MOFA2; ASCII data on two trees, and non-ASCII data beside an ASCII twin.
args <- commandArgs(TRUE); root <- normalizePath("."); me <- file.path(root, "tests/audit-integ/third.R")
if (!length(args)) {
  out <- file.path(root, "audit-out"); dir.create(out, showWarnings = FALSE)
  venv <- file.path(tempdir(), "mofa-venv")
  cat("venv", system(sprintf("python3 -m venv %s && %s/bin/pip install -q mofapy2==0.7.3 numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0", venv, venv)), "\n")
  Sys.setenv(RETICULATE_PYTHON = file.path(venv, "bin", "python"))
  work <- file.path(tempdir(), "w"); dir.create(work)
  trees <- c(old = "f35f5107042e5ab43bc0b9de64e3f89bb8d59515", new = "fc5991cb6593307d0321f5a60b2420c83fc8d898")
  for (n in names(trees)) stopifnot(system2("git", c("worktree", "add", "--detach", file.path(work, n), trees[[n]])) == 0L)
  jobs <- strsplit(Sys.getenv("AU_JOBS", "old:ascii,new:ascii"), ",")[[1]]
  for (j in jobs) { a <- strsplit(j, ":")[[1]]
    p <- file.path(work, "project"); unlink(p, recursive = TRUE)
    cat("JOB", j, system2("Rscript", c("--vanilla", me, file.path(work, a[1]), a[2], p, file.path(out, paste0(a[1], "-", a[2])))), "\n") }
  quit(status = 0)
}
tree <- args[[1]]; variant <- args[[2]]; project_dir <- args[[3]]; out <- args[[4]]
setwd(tree); suppressMessages({pkgload::load_all(tree, quiet = TRUE, export_all = TRUE, helpers = FALSE); library(testthat)})
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(project_dir)
say <- function(...) cat("AUDIT", basename(tree), variant, ..., "\n")
withCallingHandlers({
e <- new.env(parent = asNamespace("MultiScholaR")); setwd("tests/testthat")
for (h in list.files(".", "^helper.*\\.R$")) try(sys.source(h, e), silent = TRUE)
load <- function(f) { s <- readLines(f); p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e) }
load("test-integration-record.R"); try(load("test-integration-enrichment-mofa.R"))
e$intRecData <- function() file.path(tree, "tests", "testdata", "integration")
unlockBinding("local_tempdir", asNamespace("withr")); assign("local_tempdir", function(...) project_dir, envir = asNamespace("withr"))
project <- e$intRecProject(); paths <- project$paths
tw <- function(x) if (variant == "twin") { for (k in list(c("\u0394", "~D"), c("\u03b1", "~a"), c("\u03b2", "~b"), c("\u03b3", "~g"), c("\u00e9", "~"), c("\u0301", "~"))) x <- gsub(k[1], k[2], x, fixed = TRUE); x } else x
rewrite <- function(omic) {
  dir <- file.path(paths$integration_dir, omic); input <- e$readIntegrationInputWithMatrices(dir); r <- input$manifest
  m <- list(omic_type = r$omic_type, workflow = r$workflow, matrix_role = r$matrix_role, scale = r$scale, correction = NULL, source_state = list(name = "audit"),
    sample_id_column = r$sample_id_column, group_column = r$group_column, technical_replicate_column = r$technical_replicate_column, biological_sample_column = r$biological_sample_column)
  s <- input$samples; b <- s[[m$biological_sample_column]]
  if (variant != "ascii") {
    b <- sub("^(S-)?KO_1$", "\\1Jos\u00e9_1", b); b <- sub("^(S-)?KO_2$", "\\1Jose\u0301_1", b); b <- sub("^(S-)?KO_3$", "\\1Jose_1", b)
    b <- sub("^(S-)?KO_4$", "\\1\u0394A_1", b); b <- sub("^(S-)?WT_4$", "\\1\u0394A_2", b); s[[m$biological_sample_column]] <- tw(b)
    if (m$technical_replicate_column != m$biological_sample_column) s[[m$technical_replicate_column]] <- tw(s[[m$technical_replicate_column]])
  }
  mats <- lapply(input$views, `[[`, "matrix"); feats <- lapply(input$views, `[[`, "features")
  for (v in names(feats)) { f <- feats[[v]]; id <- f$feature_id
    if (variant != "ascii") {
      if (v == "metabolomics_GCMS") id <- paste0(rep_len(c("\u03b1", "\u03b2", "\u03b3"), length(id)), "-", id)
      if (v %in% c("metabolomics_LCMS_Pos", "lipidomics_LCMS_Pos")) id[1:8] <- c("\u03b1-tocopherol", "\u03b2-tocopherol", "\u03b3-tocopherol", "\u03b2-alanine", "Caf\u00e9ine", "Cafe\u0301ine", "Cafeine", "\u0394-lactone")
      if (v == "proteomics") id[3:4] <- c("TNF\u03b1", "IL1\u03b2")
      if (!identical(id, f$feature_id) && "display_name" %in% names(f)) f$display_name <- ifelse(id == f$feature_id, f$display_name, tw(id))
      f$feature_id <- tw(id); mats[[v]]$feature_id <- f$feature_id }
    if (v == "metabolomics_GCMS") f$kegg_id <- sprintf("C%05d", 10000L + seq_len(nrow(f)))
    feats[[v]] <- f }
  writeIntegrationInput(dir, m, s, mats, feats)
}
for (o in e$intRecOmics) rewrite(o)
keep <- new.env()
prog <- function(message, value, expr) force(expr)
bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
shiny::testServer(mod_integration_import_server, args = list(workflow_data = bus, paths = paths), { session$flushReact(); session$setInputs(views = bus$integration_scan$views$view, import = 1); say("import:", gsub("<[^>]*>|\\s+", " ", output$import_status$html)) })
manager <- shiny::isolate(bus$state_manager)
t <- integrationSampleMatchTemplate(integrationImportedObject(manager)); t$biological_sample <- sub("^S-", "", t$saved_biological_sample)
up <- file.path(project_dir, "edited.tsv"); con <- file(up, "w", encoding = "UTF-8"); utils::write.table(t, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)
shiny::testServer(mod_integration_alignment_server, args = list(workflow_data = bus, paths = paths), {
  session$setInputs(match_upload = data.frame(name = "t.tsv", size = file.size(up), type = "text/plain", datapath = up)); session$setInputs(confirm = 1); say("confirm:", gsub("<[^>]*>|\\s+", " ", output$confirm_status$html)) })
if (Sys.getenv("AU_SPY") == "1") { calls <- 0L; real <- integrationMofaStandIns; assignInNamespace("integrationMofaStandIns", function(views) { calls <<- calls + 1L; real(views) }, "MultiScholaR") }
shiny::testServer(mod_integration_model_server, args = list(workflow_data = bus, paths = paths, withProgressFn = prog), { session$setInputs(run = 1); say("model:", substr(gsub("<[^>]*>|\\s+", " ", output$run_status$html), 1, 900)) })
if (Sys.getenv("AU_SPY") == "1") say("trainings that went through the stand-in step:", calls)
for (fmt in c("png", "pdf")) shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = paths), {
  session$flushReact(); session$setInputs(param_figure_format = fmt, param_umap = TRUE, param_tsne = TRUE); session$flushReact(); session$setInputs(save = 1); say("results", fmt, substr(gsub("<[^>]*>|\\s+", " ", output$save_status$html), 1, 300)) })
say("enrichment (STRING stand-in):", tryCatch({ seen <- new.env(); seen$sent <- NULL; q <- e$intEnrMofaQuery(seen)
  q2 <- function(ranked, api_key, species, options) { seen$ranked <- ranked; q(ranked, api_key, species, options) }
  shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths, query = q2, withProgressFn = prog), { session$flushReact()
    session$setInputs(factor = "Factor1", view = "proteomics", database = "string", correlation_method = "pearson", min_samples = 5L, seed = 1L, string_species = 9606L, string_fdr = 0.05,
      kegg_organism = "hsa", reactome_organism = "Homo sapiens", min_set_size = 5L, max_set_size = 500L, string_key = "invented"); session$setInputs(run = 1); session$setInputs(save = 1)
    say("enrichment page:", substr(gsub("<[^>]*>|\\s+", " ", output$result$html), 1, 300)) })
  utils::write.table(seen$ranked, file.path(out, "string-ranked.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); "ok" }, error = conditionMessage))
say("enrichment (KEGG camera):", tryCatch({
  ids <- sprintf("C%05d", 10000L + 1:150); sets <- split(ids, rep(c("one", "\u03b2-Alanine metabolism", "three", "rest"), c(10, 10, 10, 120))); pw <- paste0("path:hsa", sprintf("%05d", seq_along(sets)))
  map <- list(database = "KEGG", release = "fixture", sha256 = strrep("e", 64L), url = "fixture", downloaded_at = "2026-11-23T00:00:00+0000",
    table = data.frame(pathway = rep(pw, lengths(sets)), compound = paste0("cpd:", unlist(sets, use.names = FALSE)), name = rep(names(sets), lengths(sets))))
  r <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "metabolomics_GCMS", database = "kegg", id_column = "kegg_id"), mapping = map)
  utils::write.table(r$run$value$terms, file.path(out, "camera.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  s <- integrationSaveEnrichment(manager, r, paths); paste(nrow(r$run$value$terms), "terms, figures", length(s$figures)) }, error = conditionMessage))
if (variant == "ascii") { dir.create(paths$study_report_dir, recursive = TRUE, showWarnings = FALSE); writeLines("planted", file.path(paths$study_report_dir, "model_names.tsv")) }
shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths, withProgressFn = prog), { session$setInputs(save = 1); say("record:", substr(gsub("<[^>]*>|\\s+", " ", output$record_status$html), 1, 300)) })
say("model_names.tsv after the record:", file.exists(file.path(paths$study_report_dir, "model_names.tsv")), "| files:", list.files(paths$study_report_dir))
root2 <- dirname(manager$.context$store$directory)
closeWorkflowStateOwner(manager)
if (Sys.getenv("AU_REPLAY", "1") == "1") say("replay:", tryCatch({ off <- function(...) stop("service called"); r <- replayIntegrationProject(root2, file.path(project_dir, "replay"), enrichment_query = off, enrichment_download = off)
  utils::write.table(r$comparison$tables, file.path(out, "replay-tables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  paste("equal", r$comparison$equal, "identical", r$comparison$identical, "outputs", r$outputs_comparison$equal, r$outputs_comparison$identical, "enrichment", paste(r$enrichment_comparison$enrichment, r$enrichment_comparison$ranking_equal, r$enrichment_comparison$terms_equal, collapse = " ; ")) }, error = conditionMessage))
for (d in c("results", "results_summary")) file.copy(file.path(project_dir, d), out, recursive = TRUE)
if (variant == "nonascii") { sel <- function(p) p; png <- list.files(file.path(out, "results"), "png$", recursive = TRUE, full.names = TRUE); unlink(png[!grepl("Factor1", png)]) }
}, warning = function(w) { cat("WARN", variant, substr(conditionMessage(w), 1, 160), "\n"); invokeRestart("muffleWarning") })

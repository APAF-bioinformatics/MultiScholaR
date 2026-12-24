# Audit probe (not for merge): sessions written by v0.9.0, v0.9.1 and v0.9.2 opened by this commit and by its da parent.
args <- commandArgs(TRUE); here <- normalizePath(".")
BASE <- "0f6a62ee"
patchTree <- function(tree) {
  file.copy(file.path(here, "tests/testthat/helper-zz-parity.R"), file.path(tree, "tests/testthat"), overwrite = TRUE)
  p <- file.path(tree, "tests/testthat/helper-gui-entry.R"); t <- paste(readLines(p, warn = FALSE), collapse = "\n")
  if (grepl("zzLanes", t, fixed = TRUE)) return(invisible())
  r <- function(a, b) { stopifnot(grepl(a, t, fixed = TRUE)); t <<- sub(a, b, t, fixed = TRUE) }
  r("guiEntryLane <- function(lane_id) {\n", "guiEntryLane <- function(lane_id) {\n  if (exists(\"zzLanes\") && !is.null(zzLanes[[lane_id]])) return(zzLanes[[lane_id]])\n")
  r("guiEntryFixtureDir <- function(lane) ", "guiEntryFixtureDir <- function(lane) if (!is.null(lane$zz_dir)) lane$zz_dir else ")
  r("guiEntrySteps <- function(lane) {\n", "guiEntrySteps <- function(lane) {\n  if (is.function(lane$steps)) return(lane$steps(lane))\n")
  r("showModal = function(ui, session = shiny::getDefaultReactiveDomain()) { log$modals <- c(log$modals, 1L); invisible(NULL) }", "showModal = function(ui, session = shiny::getDefaultReactiveDomain()) { log$modals <- c(log$modals, 1L); log$notes[[length(log$notes) + 1L]] <- list(type = \"MODAL\", message = gsub(\"<[^>]*>|\\\\s+\", \" \", paste(as.character(ui), collapse = \" \"))); invisible(NULL) }")
  r("fault$fn() else step$run(api)", "fault$fn() else tryCatch(step$run(api), error = function(e) log$notes[[length(log$notes) + 1L]] <- list(type = \"STEP-ERROR\", message = conditionMessage(e)))")
  r("      workflow_data = workflow_data, session", "      paths = paths, spec = spec, root = rootSession, log = log, roots = roots, workflow_data = workflow_data, session")
  writeLines(t, p)
}
if (!length(args)) {
  out <- file.path(here, "audit-old"); dir.create(out)
  trees <- list(head = here); for (tag in c("v0.9.0", "v0.9.1", "v0.9.2", BASE)) { tree <- file.path(tempdir(), paste0("tree-", tag)); system2("git", c("worktree", "add", "--detach", tree, tag), stdout = FALSE, stderr = FALSE); patchTree(tree); trees[[tag]] <- tree }
  me <- file.path(here, "tools/audit/zz-old-sessions.R"); run <- function(...) system2("Rscript", c("--vanilla", me, ...))
  for (tag in c("v0.9.0", "v0.9.1", "v0.9.2")) { cat("\n######## WRITE", tag, "\n"); run("write", trees[[tag]], file.path(out, tag)) }
  for (tag in c("v0.9.0", "v0.9.1", "v0.9.2")) for (by in c(BASE, "head")) { cat("\n######## OPEN", tag, "by", by, "\n"); run("open", trees[[by]], file.path(out, tag), file.path(out, paste0("by-", by, "-", tag))) }
  cat("\n######## BASE AGAINST HEAD\n")
  for (tag in c("v0.9.0", "v0.9.1", "v0.9.2")) { a <- file.path(out, paste0("by-", BASE, "-", tag)); b <- file.path(out, paste0("by-head-", tag)); f <- list.files(a, "[.]tsv$", recursive = TRUE); g <- list.files(b, "[.]tsv$", recursive = TRUE)
    cat(tag, "tables base", length(f), "head", length(g), "same names", identical(f, g), "same bytes", sum(tools::md5sum(file.path(a, f)) == tools::md5sum(file.path(b, f)), na.rm = TRUE), "\n"); bad <- f[!(f %in% g) | tools::md5sum(file.path(a, f)) != tools::md5sum(file.path(b, f))]; if (length(bad)) cat("  differing:", bad, sep = "\n   ") }
  quit(status = 0)
}
tree <- args[[2L]]; folder <- args[[3L]]; suppressMessages(library(testthat)); suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE)); Sys.setenv(NOT_CRAN = "true", TESTTHAT = "true"); setwd(file.path(tree, "tests", "testthat"))
dir.create(folder, showWarnings = FALSE, recursive = TRUE); cases <- expand.grid(omic = c("lipidomics", "metabolomics"), variant = c("plain", "full"), stringsAsFactors = FALSE)
norms <- list(plain = list(`norm-apply_itsd` = FALSE, `norm-norm_method` = "none", `norm-ruv_mode` = "skip"), full = list(`norm-apply_itsd` = TRUE, `norm-itsd_aggregation` = "mean", `norm-norm_method` = "quantile", `norm-ruv_mode` = "manual", `norm-ruv_k` = 1L))
protLane <- function(name, base, steps) { lane <- jsonlite::read_json(file.path(tree, "tests/testdata/e2e/manifest.json"), simplifyVector = FALSE)$lanes; lane <- Filter(function(l) l$lane_id == base, lane)[[1L]]; lane$zz_dir <- normalizePath(file.path(tree, "tests/testdata/e2e", lane$fixture_dir)); lane$steps <- steps; zzLanes[[name]] <- lane }
if (args[[1L]] == "write") {
  for (i in seq_len(nrow(cases))) { name <- paste(cases$omic[i], cases$variant[i], sep = "-"); to <- file.path(folder, name); dir.create(to)
    zzOmicLane(name, cases$omic[i], zzStudy(gsub("-", "_", name), cases$omic[i], seed = 41L), norm = norms[[cases$variant[i]]], more = function(sh) list(guiEntryStep("keep", NULL, function(api) { file.copy(api$paths$source_dir, to, recursive = TRUE); file.copy(api$paths$da_output_dir, to, recursive = TRUE); file.rename(file.path(to, basename(api$paths$da_output_dir)), file.path(to, "da")) })))
    zzRun(name) }
  for (base in c("prot_lfq_fragpipe", "prot_dia", "prot_dia_limpa")) { name <- base; to <- file.path(folder, name); dir.create(to)
    protLane(name, base, function(lane) { s <- Filter(function(x) !grepl("refusal|summary|enrichment", x$id), guiEntryProtSteps(lane)); c(lapply(s, function(x) { run <- x$run; x$run <- function(api) { run(api); zzSay("== ", x$id); zzTake(api) }; x }), list(guiEntryStep("keep", NULL, function(api) { file.copy(list.files(api$paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE), to); file.copy(api$paths$da_output_dir, to, recursive = TRUE); file.rename(file.path(to, basename(api$paths$da_output_dir)), file.path(to, "da")) }))) }); zzRun(name) }
} else {
  to <- args[[4L]]; dir.create(to, showWarnings = FALSE); isHead <- !grepl("tree-", tree)
  for (i in seq_len(nrow(cases))) for (how in c("own", if (isHead) "chosen")) { omic <- cases$omic[i]; name <- paste(omic, cases$variant[i], sep = "-"); from <- file.path(folder, name); short <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]; key <- paste(name, how, sep = "-")
    rds <- list.files(from, "data_latest[.]rds$", recursive = TRUE, full.names = TRUE)[1]; if (is.na(rds)) { cat("no .rds for", key, "\n"); next }
    study <- zzStudy(gsub("-", "_", name), omic, seed = 41L); study$lane_id <- key; study$zz_dir <- normalizePath(file.path(.e2e_fixture_root(), study$fixture_dir)); study$omic_type <- omic
    study$steps <- function(lane) list(guiEntryStep("open", "de", function(api) {
      api$defaults(get(paste0("mod_", short, "_da_ui"), envir = asNamespace("MultiScholaR")), "de"); if (how == "own") file.copy(rds, api$paths$source_dir)
      m <- zzLoadStep(api, if (how == "chosen") rds, 5L); zzSay("asked: ", m, "; head ", tryCatch(shiny::isolate(api$workflow_data$state_manager$current_state), error = function(e) conditionMessage(e)), "; steps ", paste(unlist(shiny::isolate(api$workflow_data$tab_status)), collapse = ",")); zzTake(api)
      api$set(list(`de-formula_string` = "~ 0 + group", `de-da_q_val_thresh` = 0.1, `de-treat_lfc_cutoff` = 0.3)); api$set(list(`de-run_da_analysis` = 1L)); zzTake(api)
      if (how == "own") { file.copy(api$paths$da_output_dir, to, recursive = TRUE); file.rename(file.path(to, basename(api$paths$da_output_dir)), file.path(to, key)) } else { file.copy(api$paths$da_output_dir, tempdir(), recursive = TRUE); file.rename(file.path(tempdir(), basename(api$paths$da_output_dir)), file.path(tempdir(), key)) } }))
    zzLanes[[key]] <- study; zzRun(key); here2 <- if (how == "own") file.path(to, key) else file.path(tempdir(), key)
    zzSameTables(zzTables(file.path(from, "da")), zzTables(here2), paste(key, "old version against this")); zzDaNumbers(file.path(from, "da"), here2, key) }
  for (base in c("prot_lfq_fragpipe", "prot_dia", "prot_dia_limpa")) { from <- file.path(folder, base); tar <- list.files(from, "[.]msdia[.]tar$", full.names = TRUE)[1]; if (is.na(tar)) { cat("no session file for", base, "\n"); next }
    key <- paste0(base, "-open"); protLane(key, base, function(lane) list(guiEntryStep("open", "da", function(api) { api$defaults(mod_prot_da_ui, "differential_expression"); p <- "differential_expression-"
      do.call(api$root$setInputs, stats::setNames(list(data.frame(name = basename(tar), size = file.size(tar), type = "", datapath = tar)), paste0(api$spec$id, "-", p, "session_archive_standard"))); api$set(stats::setNames(list(1L), paste0(p, "load_filtered_session"))); if (length(api$log$modals)) api$set(stats::setNames(list(1L), paste0(p, "confirm_load_session"))); zzTake(api); asked <- length(api$log$modals)
      api$set(stats::setNames(list("~ 0 + group", 0.05, 0), paste0(p, c("formula_string", "da_q_val_thresh", "treat_lfc_cutoff")))); api$set(stats::setNames(list(1L), paste0(p, "run_da_analysis"))); if (length(api$log$modals) > asked) api$set(stats::setNames(list(1L), paste0(p, "acknowledge_qvalue_warning"))); zzTake(api)
      file.copy(api$paths$da_output_dir, to, recursive = TRUE); file.rename(file.path(to, basename(api$paths$da_output_dir)), file.path(to, key)) }))); zzRun(key)
    zzSameTables(zzTables(file.path(from, "da")), zzTables(file.path(to, key)), paste(key, "old version against this")); zzDaNumbers(file.path(from, "da"), file.path(to, key), key) }
}

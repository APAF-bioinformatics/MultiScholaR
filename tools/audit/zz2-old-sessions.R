# Audit probe (not for merge): projects finished in the testers' version (6fec0c6c), opened and loaded by this commit.
args <- commandArgs(TRUE); here <- normalizePath("."); OLD <- "6fec0c6c98b3bf8bc99dd74167427e4d1c9d7fdf"
patchTree <- function(tree) {
  file.copy(file.path(here, "tests/testthat/helper-zz-parity.R"), file.path(tree, "tests/testthat"), overwrite = TRUE)
  p <- file.path(tree, "tests/testthat/helper-gui-entry.R"); t <- paste(readLines(p, warn = FALSE), collapse = "\n")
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
  out <- file.path(here, "audit-old"); dir.create(out); tree <- file.path(tempdir(), "tree-old"); system2("git", c("fetch", "--depth=1", "origin", OLD)); system2("git", c("worktree", "add", "--detach", tree, OLD)); patchTree(tree)
  me <- file.path(here, "tools/audit/zz2-old-sessions.R"); cat("\n######## WRITE\n"); system2("Rscript", c("--vanilla", me, "write", tree, file.path(out, "old"))); cat("\n######## OPEN\n"); system2("Rscript", c("--vanilla", me, "open", here, file.path(out, "old"), file.path(out, "new"))); quit(status = 0)
}
tree <- args[[2L]]; folder <- args[[3L]]; suppressMessages(library(testthat)); suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE)); Sys.setenv(NOT_CRAN = "true", TESTTHAT = "true"); setwd(file.path(tree, "tests", "testthat"))
dir.create(folder, showWarnings = FALSE, recursive = TRUE); folder <- normalizePath(folder); cases <- expand.grid(omic = c("lipidomics", "metabolomics"), variant = c("plain", "full"), stringsAsFactors = FALSE)
norms <- list(plain = list(`norm-apply_itsd` = FALSE, `norm-norm_method` = "none", `norm-ruv_mode` = "skip"), full = list(`norm-apply_itsd` = TRUE, `norm-itsd_aggregation` = "mean", `norm-norm_method` = "quantile", `norm-ruv_mode` = "manual", `norm-ruv_k` = 1L))
cpa <- function(from, to) system2("cp", c("-a", shQuote(from), shQuote(to)))
if (args[[1L]] == "write") {
  for (i in seq_len(nrow(cases))) { name <- paste(cases$omic[i], cases$variant[i], sep = "-"); study <- zzStudy(gsub("-", "_", name), cases$omic[i], seed = 41L)
    zzOmicLane(name, cases$omic[i], study, norm = norms[[cases$variant[i]]], more = function(sh) list(guiEntryStep("keep_done", NULL, function(api) { cpa(api$paths$base_dir, file.path(folder, paste0(name, "--done"))); zzSay(paste(zzFiles(api$paths$base_dir) |> names(), collapse = " | ")) })))
    steps <- zzLanes[[name]]$steps; zzLanes[[name]]$steps <- function(lane) { s <- steps(lane); k <- which(vapply(s, function(x) x$id == "session_export", NA)); append(s, list(guiEntryStep("keep_exported", NULL, function(api) cpa(api$paths$base_dir, file.path(folder, paste0(name, "--exported"))))), k) }
    zzRun(name) }
} else {
  to <- args[[4L]]; dir.create(to, showWarnings = FALSE); to <- normalizePath(to); hows <- c("exported", "done", "renamed", "moved", "empty")
  for (i in seq_len(nrow(cases))) for (how in hows) { omic <- cases$omic[i]; name <- paste(omic, cases$variant[i], sep = "-"); done <- file.path(folder, paste0(name, "--done")); if (!dir.exists(done)) { cat("no old project", name, "\n"); next }
    short <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]; key <- if (how %in% c("exported", "done", "moved")) name else paste(name, how, sep = "-"); rds <- list.files(done, "data_latest[.]rds$", recursive = TRUE, full.names = TRUE)[1]; oldda <- file.path(done, "results", omic, paste0("da_", c(lipidomics = "lipids", metabolomics = "metabolites")[[omic]])); if (!dir.exists(oldda)) oldda <- list.files(done, "^da_", recursive = TRUE, include.dirs = TRUE, full.names = TRUE)[1]
    study <- zzStudy(gsub("-", "_", name), omic, seed = 41L); study$lane_id <- key; study$zz_dir <- normalizePath(file.path(.e2e_fixture_root(), study$fixture_dir)); study$omic_type <- omic; study$zz_project <- switch(how, exported = file.path(folder, paste0(name, "--exported")), empty = NULL, done)
    study$steps <- function(lane) list(guiEntryStep("open", "de", function(api) {
      api$defaults(get(paste0("mod_", short, "_da_ui"), envir = asNamespace("MultiScholaR")), "de"); s0 <- zzSnap(api); chosen <- if (how %in% c("moved", "empty")) { f <- file.path(tempdir(), "elsewhere", basename(rds)); dir.create(dirname(f), showWarnings = FALSE); file.copy(rds, f, overwrite = TRUE); f }
      m <- zzLoadStep(api, chosen, 5L); if (length(api$log$notes) && any(vapply(api$log$notes, function(x) identical(x$type, "MODAL"), NA))) api$set(list(`de-confirm_replace_session` = 5L)); zzSay("asked: ", m, "; steps ", paste(unlist(shiny::isolate(api$workflow_data$tab_status)), collapse = ",")); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   load")
      zzSay("   norm tab: ", as.character(jsonlite::toJSON(shiny::isolate(api$workflow_data$session_norm_tab$ruv_inputs), auto_unbox = TRUE, null = "null")))
      api$set(list(`de-formula_string` = "~ 0 + group", `de-da_q_val_thresh` = 0.1, `de-treat_lfc_cutoff` = 0.3)); api$set(list(`de-run_da_analysis` = 1L)); zzTake(api); cpa(api$paths$da_output_dir, file.path(to, paste(name, how, sep = "-")))
      api$defaults(get(paste0("mod_", short, "_norm_ui"), envir = asNamespace("MultiScholaR")), "norm"); api$set(list(`norm-export_session` = 9L)); zzSay("-- exported again by the new version"); zzTake(api); f <- list.files(api$paths$source_dir, "data_latest[.]rds$", full.names = TRUE)[1]; if (!is.na(f)) { s <- readRDS(f); zzSay("   .rds: ", paste(vapply(c("normalization_method", "ruv_mode", "correlation_threshold", "itsd_applied", "ruv_grouping_variable"), function(k) paste0(k, "=", paste(format(s[[k]]), collapse = ",")), ""), collapse = "; ")) } }))
    zzLanes[[key]] <- study; cat("\n==================", name, how, "\n"); zzRun(key); mine <- file.path(to, paste(name, how, sep = "-")); if (dir.exists(mine)) { zzSameTables(zzTables(oldda), zzTables(mine), paste(name, how, "old version against this")); zzDaNumbers(oldda, mine, paste(name, how)) } }
}

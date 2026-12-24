# Audit probe (not for merging): replay stores made by released code. args: <package dir> <stores dir>
a <- commandArgs(TRUE); suppressMessages(pkgload::load_all(a[[1]], export_all = TRUE, helpers = FALSE, quiet = TRUE))
quiet <- function(e) { v <- NULL; utils::capture.output(v <- suppressWarnings(suppressMessages(e))); v }
h <- new.env(parent = globalenv()); sys.source(file.path(a[[1]], "tools/profiling/workflow_kit.R"), h)
api <- function(n) get(n, asNamespace("MultiScholaR"))
prep <- function(root, keep) { copy <- tempfile("copy"); dir.create(copy); stopifnot(system2("cp", c("-a", file.path(root, "."), copy)) == 0)
  h$kitPrepareReplayProject(copy, keep, api) }
paths <- function(p) list(source_dir = file.path(p, "src"), protein_qc_dir = file.path(p, "pqc"), time_dir = file.path(p, "time"))
for (rds in list.files(a[[2]], "\\.rds$", full.names = TRUE)) {
  root <- sub("\\.rds$", "", rds); o <- readRDS(rds); name <- basename(root)
  r <- tryCatch({
    rec <- jsonlite::read_json(file.path(root, "analysis_record.json"), simplifyVector = FALSE)
    p <- prep(root, c("initial", "protein_s4_initial")); got <- list(); sc <- tempfile("s"); dir.create(sc)
    quiet(replayWorkflowAnalysisRecord(rec, p, character(), paths(p), sc, on_step = function(step, m)
      got[[step$state]] <<- withDIAStateScope(m, function() m$getState(step$state))))
    paste(vapply(names(o), function(s) paste0(s, "=", all(vapply(names(o[[s]]), function(q)
      identical(as.data.frame(methods::slot(got[[s]], q)), o[[s]][[q]]), NA))), ""), collapse = " ")
  }, error = function(e) paste("ERROR", conditionMessage(e)))
  cat("REPLAY", basename(a[[1]]), basename(a[[2]]), name, r, "\n")
  # resumed project: old filter result, the last step run now
  r <- tryCatch({
    p <- prep(root, c("initial", "protein_s4_initial", names(o)[1:3]))
    id <- readSavedStoreIdentity(file.path(p, ".workflow-entities", "store.json"))
    m <- newDIAStateAdapter(newWorkflowEntityStore(p, id$project_id, id$workflow_id), reopen = TRUE)
    m$.context$reference_states <- TRUE; m$.context$experiment_paths <- paths(p)
    v <- quiet(withDIAStateScope(m, function() computeDIAReferenceProteinReplicateFilter(m, getDIAStateReference(m), list(grouping_variable = "group", parallel_cores = 1L))))
    closeDIAStateAdapter(m); paste("rows", v$protein_count, "old rows", nrow(o[[4]]$protein_quant_table), grep("Groups required", strsplit(v$text, "\n")[[1]], value = TRUE))
  }, error = function(e) paste("ERROR", conditionMessage(e)))
  cat("RESUME", basename(a[[1]]), basename(a[[2]]), name, r, "\n")
}

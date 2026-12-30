# A session file written by an older build (its own export), opened with the build under test. Made-up data only.
# `make <library> <source dir> <method>` runs under the older library; no argument runs the whole check.
args <- commandArgs(TRUE)

fixture <- function(n = 60L) {
  design <- kit$k280Design(c(control = 6L, treated = 3L))
  values <- withr::with_seed(11L, {
    level <- stats::rnorm(n, 22, 2)
    x <- level + matrix(stats::rnorm(n * nrow(design), sd = 0.35), n)
    x[matrix(stats::runif(length(x)), n) < stats::plogis(-1.4 * (level - 19.8))] <- NA
    x
  })
  colnames(values) <- design$Run
  values[1L, 2L] <- NA
  object <- kit$k280Object(data.frame(Protein.Ids = sprintf("P%03d", seq_len(n)), values, check.names = FALSE)[
    rowSums(!is.na(values)) > 0L, ], design)
  object@args <- list(globalParameters = list(workflow_type = "DIA"))
  object
}

if (length(args) && args[[1L]] == "make") {
  .libPaths(c(args[[2L]], .libPaths()))
  suppressPackageStartupMessages(library(MultiScholaR, lib.loc = args[[2L]]))
  source_dir <- args[[3L]]
  kit <- new.env(parent = asNamespace("MultiScholaR"))
  lines <- readLines(file.path(args[[5L]], "tests/testthat/test-kit280-prot-threshold-values.R"))
  eval(parse(text = lines[seq_len(grep("^# ---- T1", lines)[1L] - 1L)]), kit)
  local(envir = kit, {
    manager <- k280Owner(tempfile("old-owner-"), "DIA")
    object <- fixture()
    manager$saveState("protein_accession_cleaned", object, list(), "fixture")
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()),
      config_list = list(globalParameters = list(workflow_type = "DIA")), design_matrix = object@design_matrix))
    k280Quiet(withDIAStateScope(manager, function() {
      finishDIAReferenceProteinStep(workflow, computeDIAReferenceProteinDuplicateRemoval(manager,
        getDIAStateReference(manager), list(aggregation_method = args[[4L]])), publish = FALSE)
      completeDIAProteinAction(workflow, computeDIAReferenceProteinReplicateFilter(manager,
        getDIAStateReference(manager), list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"),
        publish = FALSE)
    }))
    runProtNormExportSessionWorkflow(workflow, new.env(), list(norm_method = "cyclicloess", ruv_mode = "skip"),
      source_dir, withProgressFn = function(message = NULL, value = 0, expr) expr,
      incProgressFn = function(...) NULL, messageFn = function(...) NULL)
  }) |> invisible()
  cat("made with", as.character(packageVersion("MultiScholaR")), "\n")
  quit(status = 0L)
}

suppressPackageStartupMessages(library(MultiScholaR))
kit <- NULL
ns <- asNamespace("MultiScholaR")
dir.create("old-session-out", showWarnings = FALSE)
out <- character()
say <- function(...) {
  line <- paste0(...)
  cat(line, "\n")
  out <<- c(out, line)
}
failed <- 0L
check <- function(label, ok) {
  say(if (isTRUE(ok)) "PASS " else "FAIL ", label)
  if (!isTRUE(ok)) failed <<- failed + 1L
}
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
note <- "until Duplicate Removal itself is undone"
for (commit in c("6fec0c6c", "v0.9.2")) {
  tree <- tempfile("old-tree-")
  stopifnot(system2("git", c("worktree", "add", "--detach", tree, commit)) == 0L)
  library_dir <- tempfile("old-lib-")
  dir.create(library_dir)
  stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-test-load", "-l", library_dir, tree),
    stdout = FALSE, stderr = FALSE) == 0L)
  for (method in c("max", "mean")) {
    source_dir <- tempfile("old-source-")
    dir.create(source_dir)
    status <- system2(file.path(R.home("bin"), "Rscript"), c(script, "make", library_dir, source_dir, method, tree))
    saved <- file.path(source_dir, "filtered_session_data_latest.rds")
    check(paste(commit, method, "session file written by the old build"), status == 0L && file.exists(saved))
    if (!file.exists(saved)) next
    value <- readRDS(saved)
    say(commit, " ", method, " saved settings of the step: ",
      paste(names(value$r6_complete_states$duplicates_removed$config), collapse = ", "))
    opened <- tempfile("new-source-")
    dir.create(opened)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- ns$WorkflowState$new(audit_enabled = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    options(multischolar.dia_native_sessions = TRUE)
    check(paste(commit, method, "opened"), isTRUE(ns$ingestDIANativeLegacySession(value, workflow, session, opened)))
    record <- ns$buildWorkflowAnalysisRecord(workflow$state_manager)
    step <- Filter(function(x) identical(x$state, "duplicates_removed"), record$steps)[[1L]]
    say(commit, " ", method, " step operation in the record: ", step$operation)
    text <- ns$reportDuplicateText(ns$reportRecordFacts(record))
    say(commit, " ", method, " report text: ", text)
    check(paste(commit, method, "report sentence"), grepl(note, text, fixed = TRUE) == (method == "max"))
    bus <- shiny::reactiveValues(state_manager = workflow$state_manager)
    shiny::testServer(ns$mod_prot_qc_protein_dedup_server, args = list(workflow_data = bus, omic_type = "proteomics",
      experiment_label = "made-up"), {
      shown <- paste(tryCatch(output$duplicate_missing_note$html, error = function(e) ""), collapse = "")
      check(paste(commit, method, "card sentence"), grepl(note, shown, fixed = TRUE) == (method == "max"))
    })
    ns$closeDIAStateAdapter(workflow$state_manager)
  }
}
writeLines(out, "old-session-out/result.txt")
quit(status = if (failed) 1L else 0L)

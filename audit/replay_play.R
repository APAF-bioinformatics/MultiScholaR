# Audit probe: replays those records with the version in the working directory and compares every state by value.
a <- commandArgs(TRUE); stores <- a[[1L]]; label <- a[[2L]]; Sys.setenv(NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
h <- new.env(parent = globalenv()); sys.source("tools/profiling/workflow_kit.R", h); api <- function(name) get(name, asNamespace("MultiScholaR"))
for (root in list.dirs(stores, recursive = FALSE)) { case <- basename(root); tryCatch({
  origin <- readRDS(file.path(root, "origin.rds")); b <- kit172Binding(sub("_.*", "", case)); record <- jsonlite::read_json(file.path(root, "analysis_record.json"), simplifyVector = FALSE)
  copy <- tempfile("copy-"); dir.create(copy); stopifnot(system2("cp", c("-a", file.path(origin$source_dir, "."), copy)) == 0L)
  store <- dirname(dirname(list.files(origin$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
  prepared <- h$kitPrepareReplayProject(file.path(copy, substring(store, nchar(origin$source_dir) + 2L)), c("initial", paste0(b$prefix, "_raw_data_s4")), api)
  src <- list.files(file.path(origin$source_dir, "import_sources"), full.names = TRUE); roles <- Filter(function(i) startsWith(i$role, b$design_input_prefix), record$inputs)
  inputs <- c(stats::setNames(src[seq_along(roles)], vapply(roles, `[[`, "", "role")), design_file = file.path(origin$source_dir, "design_matrix.tab"))
  mism <- tryCatch(as.character(kit172Quiet(h$kitReplayJourney(record, prepared, store, inputs, origin$paths, tempfile("s-"), api))$mismatches), error = function(e) paste("REPLAY-ERROR", conditionMessage(e)))
  id <- readSavedStoreIdentity(file.path(prepared, ".workflow-entities", "store.json")); m <- newDIAStateAdapter(newWorkflowEntityStore(prepared, id$project_id, id$workflow_id), reopen = TRUE)
  cat("\n== ", label, case, " mismatches: ", if (length(mism)) paste(utils::head(mism, 12), collapse = "; ") else "none", "\n", sep = " ")
  for (s in names(origin$states)) { x <- origin$states[[s]]; y <- tryCatch(as.data.frame(methods::slot(m$getState(s), b$data_slot)[[1L]]), error = function(e) conditionMessage(e))
    if (!is.data.frame(x) || !is.data.frame(y)) { cat("  ", s, "origin", if (is.data.frame(x)) nrow(x) else x, "replay", if (is.data.frame(y)) nrow(y) else y, "\n"); next }
    num <- function(v) format(v, scientific = FALSE, trim = TRUE, digits = 15); kx <- vapply(x[[1]], num, ""); ky <- vapply(y[[1]], num, ""); smp <- intersect(kit172Design()$Run, intersect(names(x), names(y)))
    fix <- function(k) vapply(k, function(v) if (grepl("e[+]", v)) num(as.numeric(v)) else v, ""); same <- setequal(fix(kx), fix(ky)) && length(kx) == length(ky)
    d <- if (same) { i <- order(fix(kx), x[[smp[[3]]]]); j <- order(fix(ky), y[[smp[[3]]]]); max(abs(as.matrix(x[i, smp]) - as.matrix(y[j, smp])), na.rm = TRUE) } else NA
    cat("  ", s, "| id class", class(x[[1]]), "->", class(y[[1]]), "| rows", nrow(x), "->", nrow(y), "| same ids", same, "| max diff", format(d), if (any(grepl("e[+]", kx))) "| origin has 1e+05" else "", if (!same) paste("| gone:", paste(utils::head(setdiff(fix(kx), fix(ky)), 5), collapse = ","), "new:", paste(utils::head(setdiff(fix(ky), fix(kx)), 5), collapse = ",")) else "", "\n") }
  closeDIAStateAdapter(m) }, error = function(e) cat("\nPLAY-ERROR", label, case, conditionMessage(e), "\n")) }

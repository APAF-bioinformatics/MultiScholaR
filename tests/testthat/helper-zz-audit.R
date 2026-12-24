# Audit probe (not for merge): synthetic studies driven through the omics' module servers.
auditLanes <- new.env()
auditOut <- function(...) { d <- file.path(Sys.getenv("AUDIT_OUT"), ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

auditWide <- function(n, samples, group, seed, missing_group = integer(), base = 15) {
  withr::with_seed(seed, {
    mean <- stats::runif(n, base - 3, base + 3)
    eff <- matrix(0, n, length(unique(group)), dimnames = list(NULL, unique(group)))
    eff[, 2] <- ifelse(seq_len(n) %% 4 == 0, stats::rnorm(n, 0, 2), 0)
    if (ncol(eff) > 2) eff[, 3] <- ifelse(seq_len(n) %% 5 == 0, stats::rnorm(n, 0, 2), 0)
    shift <- stats::rnorm(length(samples), 0, 0.5)
    x <- sapply(seq_along(samples), function(j) round(2^(mean + eff[, group[[j]]] + shift[[j]] + stats::rnorm(n, 0, 0.25)), 2))
    colnames(x) <- samples
    x[missing_group, group == unique(group)[[2]]] <- 0
    x
  })
}
auditSave <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

auditDumpTree <- function(from, to) {
  files <- list.files(from, recursive = TRUE, all.files = TRUE)
  files <- files[grepl("[.](tsv|csv|tab|json|txt|xlsx|html|parquet|png|pdf)$", files) & !grepl("workflow-entities|dia-native", files)]
  files <- files[file.size(file.path(from, files)) < 8e6]
  for (f in files) { dir.create(dirname(file.path(to, f)), recursive = TRUE, showWarnings = FALSE); file.copy(file.path(from, f), file.path(to, f), overwrite = TRUE) }
  writeLines(sort(list.files(from, recursive = TRUE)), file.path(to, "FILES.txt"))
}

# Everything after a run: files, states of the protein/assay tables, page texts, plots' alt, the download.
auditDump <- function(api, scen, label) {
  out <- auditOut(scen, label)
  auditDumpTree(api$paths$base_dir, file.path(out, "project"))
  root <- api$root; private <- root$.__enclos_env__$private
  lines <- character()
  for (name in sort(names(private$outs))) if (grepl("-(de|differential_expression|norm|normalization)-", name)) {
    value <- tryCatch(root$getOutput(name), error = function(e) paste("<ERR>", class(e)[[1]], conditionMessage(e)))
    text <- if (is.character(value)) { if (length(value) == 1L && file.exists(value) && grepl("download", name)) { file.copy(value, file.path(out, paste0(basename(name), ".csv")), overwrite = TRUE); "<download>" } else substr(paste(value, collapse = "\n"), 1, 4000) } else
      if (is.list(value) && !is.null(value$src)) { if (startsWith(as.character(value$src), "data:image/png;base64,")) { writeBin(jsonlite::base64_dec(sub("^data:image/png;base64,", "", value$src)), file.path(out, paste0(name, ".png"))) }; paste("<plot> alt=", value$alt) } else
      if (is.list(value) && !is.null(value$html)) substr(paste(as.character(value$html), collapse = "\n"), 1, 6000) else class(value)[[1L]]
    lines <- c(lines, paste0("### ", name), text)
  }
  writeLines(lines, file.path(out, "page.txt"))
  manager <- shiny::isolate(api$workflow_data$state_manager)
  history <- guiEntryHistory(manager)
  writeLines(history, file.path(out, "history.txt"))
  for (i in seq_along(history)) tryCatch({
    object <- withWorkflowStateScope(manager, function() manager$getState(history[[i]]))
    if (methods::is(object, "ProteinQuantitativeData")) auditSave(as.data.frame(object@protein_quant_table), file.path(out, sprintf("state_%02d_%s.tsv", i, history[[i]])))
    for (slot in intersect(c("lipid_data", "metabolite_data"), methods::slotNames(object))) for (a in names(methods::slot(object, slot)))
      auditSave(as.data.frame(methods::slot(object, slot)[[a]]), file.path(out, sprintf("state_%02d_%s_%s.tsv", i, history[[i]], a)))
  }, error = function(e) cat("state dump", history[[i]], conditionMessage(e), "\n", file = file.path(out, "errors.txt"), append = TRUE))
}

auditDesign <- function(api, design, contrasts, prefix) {
  builder <- function(name) paste0(prefix, name)
  groups <- unique(design$group)
  for (i in seq_along(groups)) { api$set(stats::setNames(list(groups[[i]]), builder("new_factor"))); api$set(stats::setNames(list(i), builder("add_factor"))) }
  for (i in seq_along(groups)) {
    api$set(stats::setNames(list(design$sample[design$group == groups[[i]]], groups[[i]], "", "", 1L),
      builder(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
    api$set(stats::setNames(list(i), builder("assign_metadata")))
  }
  for (i in seq_along(contrasts)) {
    api$set(stats::setNames(list(contrasts[[i]][[1L]], contrasts[[i]][[2L]], "~ 0 + group"), builder(c("contrast_group1", "contrast_group2", "formula_string"))))
    api$set(stats::setNames(list(i), builder("add_contrast")))
  }
  api$set(stats::setNames(list(1L), builder("save_results")))
}

auditKeep <- function(steps, drop) Filter(function(s) !grepl(drop, s$id), Filter(Negate(is.null), steps))
auditReplace <- function(steps, id, run) lapply(steps, function(s) { if (identical(s$id, id)) s$run <- run; s })
auditStep <- function(id, tab, run) guiEntryStep(id, tab, run)

auditProtLane <- function(scen, base, design, contrasts, qc = NULL, skip = "^$", after = NULL, reuse = NULL) {
  lane <- jsonlite::read_json(testthat::test_path("..", "testdata", "e2e", "manifest.json"), simplifyVector = FALSE)$lanes
  lane <- Filter(function(l) l$lane_id == base, lane)[[1L]]
  lane$audit_dir <- normalizePath(testthat::test_path("..", "testdata", "e2e", lane$fixture_dir))
  lane$expected_contrasts <- list(paste0(contrasts[[1]][[1]], "_vs_", contrasts[[1]][[2]]))
  lane$steps <- function(lane) {
    options(audit.qc = qc)
    steps <- auditKeep(guiEntryProtSteps(lane), paste0("refusal|summary|enrichment|", skip))
    steps <- auditReplace(steps, "design", function(api) {
      d <- design; d$sample <- e2e_match_available_values(d$sample, api$choices("design_matrix-builder-selected_runs"))
      auditDesign(api, d, contrasts, "design_matrix-builder-")
    })
    dump <- function(label) auditStep(paste0("dump_", label), "da", function(api) auditDump(api, scen, label))
    c(steps, list(dump("run1")), if (is.function(after)) after(dump))
  }
  auditLanes[[scen]] <- lane
}

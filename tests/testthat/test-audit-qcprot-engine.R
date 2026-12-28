# Independent audit: the page's words against the stored tables, with the real steps on the synthetic lanes.
library(testthat)

auditLane <- function(lane_id, run) {
  e <- environment(guiEntryRunLane)
  old <- e$guiEntrySteps
  full <- old(guiEntryLane(lane_id))
  keep <- full[match(c("import", "design"), vapply(full, `[[`, "", "id"))]
  assign("guiEntrySteps", function(lane) c(keep, list(guiEntryStep("audit", "qc", run))), envir = e)
  on.exit(assign("guiEntrySteps", old, envir = e))
  withr::local_envvar(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1", MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = "")
  guiEntryRunLane(lane_id)
}
auditClean <- function(value) {
  if (is.list(value) && !is.null(value$html)) value <- value$html
  gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(unlist(lapply(value, as.character)), collapse = " ")))
}
auditOut <- NULL
say <- function(...) auditOut <<- c(auditOut, paste0("AUDIT ", ...))

auditTools <- function(api, route) {
  root <- api$session$rootScope()
  specs <- c(if (route %in% c("DIA", "DIA_LIMPA")) lapply(getProtQcPeptideModuleSpecs(route), \(s) c(s, list(group = "peptide_qc", tabs = "peptide_filter_tabs"))),
    lapply(getProtQcProteinModuleSpecs(route), \(s) c(s, list(group = "protein_qc", tabs = "protein_filter_tabs"))))
  names(specs) <- vapply(specs, \(s) paste0(s$group, "-", s$id), "")
  steps <- protQcPageSteps()
  opened <- character()
  clicks <- new.env()
  out <- function(key, part) auditClean(tryCatch(root$getOutput(paste0("proteomics_workflow-quality_control-", key, "-", part)), error = function(e) paste("<", class(e)[[1]], conditionMessage(e), ">")))
  tools <- list()
  tools$out <- out
  tools$open <- function(key) {
    s <- specs[[key]]
    api$set(stats::setNames(list(if (s$group == "peptide_qc") "Peptide QC" else "Protein QC"), if (route %in% c("DIA", "DIA_LIMPA")) "quality_control-qc_tabs_lfq" else "quality_control-qc_tabs_tmt"))
    api$set(stats::setNames(list(s$title), paste0("quality_control-", s$group, "-", s$tabs)))
    if (!key %in% opened) {
      api$defaults(get(s$uiFn, envir = asNamespace("MultiScholaR")), paste0("quality_control-", key))
      opened <<- c(opened, key)
    }
  }
  tools$press <- function(key, ..., which = "apply") {
    tools$open(key)
    values <- list(...)
    if (length(values)) api$set(stats::setNames(values, paste0("quality_control-", key, "-", names(values))))
    id <- paste0("quality_control-", key, "-", steps[[key]][[which]])
    clicks[[id]] <- (clicks[[id]] %||% 0L) + 1L
    api$set(stats::setNames(list(clicks[[id]]), id))
    if (which == "undo") api$set(stats::setNames(list(clicks[[id]]), paste0(id, "_confirm")))
    api$session$flushReact()
  }
  tools$undo <- function(key) tools$press(key, which = "undo")
  tools$history <- function() setdiff(guiEntryHistory(shiny::isolate(api$workflow_data$state_manager)), "initial")
  tools$table <- function(state) {
    manager <- shiny::isolate(api$workflow_data$state_manager)
    x <- withWorkflowStateScope(manager, function() manager$getState(state))
    if ("peptide_data" %in% methods::slotNames(x)) {
      d <- x@peptide_data
      list(proteins = length(unique(d$Protein.Ids)), peptides = nrow(unique(d[c("Protein.Ids", "Stripped.Sequence")])),
        samples = length(unique(d$Run)), per_run = tapply(d$Stripped.Sequence, d$Run, \(v) length(unique(v))))
    } else {
      d <- x@protein_quant_table
      list(proteins = length(unique(d[[x@protein_id_column]])), peptides = NA, samples = ncol(d) - 1L)
    }
  }
  # every step that is in the history: the card against the stored tables, in the order of the history
  tools$check <- function(when) {
    h <- tools$history()
    say("---- ", when, " | history: ", paste(h, collapse = " > "))
    states <- vapply(steps, `[[`, "", "state")
    before <- NULL
    for (state in h) {
      now <- tools$table(state)
      key <- names(states)[match(state, states)]
      if (!is.na(key)) {
        removed <- if (is.null(before)) NA else list(proteins = before$proteins - now$proteins, peptides = before$peptides - now$peptides, samples = before$samples - now$samples)
        say(state, " | stored: ", now$proteins, " proteins, ", now$peptides, " peptides, ", now$samples, " samples | this step removed: ", paste(unlist(removed), collapse = "/"),
          " | card: ", out(key, "card_head"))
      }
      before <- now
    }
    for (key in names(specs)) say("  bar ", key, ": ", substr(out(key, "bar_status"), 1, 230))
    for (g in c("peptide_qc", "protein_qc")) if (any(startsWith(names(specs), g))) say("  list ", g, ": ", out(g, "step_list"))
    say("  next: ", auditClean(tryCatch(root$getOutput("proteomics_workflow-next_line"), error = function(e) conditionMessage(e))))
  }
  tools$preview <- function() {
    key <- "peptide_qc-sample_filter"
    tools$open(key)
    h <- tools$history()
    say("preview: ", out(key, "preview"), " | in use (", utils::tail(h, 1), "): ", paste(names(tools$table(utils::tail(h, 1))$per_run), tools$table(utils::tail(h, 1))$per_run, collapse = " "))
  }
  tools
}

auditRun <- function(name, lane, route, code) test_that(name, {
  auditOut <<- NULL
  err <- tryCatch({ auditLane(lane, function(api) code(auditTools(api, route), api)); NULL }, error = function(e) e)
  cat("\n", paste(auditOut, collapse = "\n"), "\n")
  if (!is.null(err)) stop(err)
  expect_true(length(auditOut) > 0)
})

only <- Sys.getenv("AUDIT_ONLY")
if (only %in% c("", "1")) auditRun("DIA: steps out of the tab order, undone and redone", "prot_dia", "DIA", function(t, api) {
  t$press("peptide_qc-qvalue_filter")
  t$press("peptide_qc-rollup")
  t$press("peptide_qc-intensity_filter", min_reps_per_group = 3, min_groups = 2, intensity_cutoff_percentile = 5)
  t$preview()
  t$undo("peptide_qc-intensity_filter"); t$undo("peptide_qc-rollup")
  t$check("after two undos")
  t$press("peptide_qc-protein_peptide_filter", min_peptides_per_protein = 1, min_peptidoforms_per_protein = 1)
  t$press("peptide_qc-rollup")
  t$press("peptide_qc-intensity_filter", min_reps_per_group = 3, min_groups = 2, intensity_cutoff_percentile = 5)
  t$preview()
  t$press("peptide_qc-replicate_filter")
  counts <- t$table("replicate_filtered")$per_run
  limit <- as.integer(sort(counts)[[2L]])
  t$press("peptide_qc-sample_filter", min_peptides_per_sample = limit)
  t$check("replicate filter, then the sample filter that is before it on the page")
  t$undo("peptide_qc-sample_filter")
  t$check("one undo")
  t$press("peptide_qc-sample_filter", min_peptides_per_sample = limit)
  t$press("peptide_qc-replicate_filter")
  t$check("replicate filter pressed again")
})
if (only %in% c("", "2")) auditRun("DIA: refusals, the same one twice, and the rollup without Imputation", "prot_dia", "DIA", function(t, api) {
  key <- "peptide_qc-imputation"
  t$press("peptide_qc-qvalue_filter")
  t$press("protein_qc-rollup")
  say("rollup without imputation 1: ", t$out("protein_qc-rollup", "bar_status"))
  t$press("protein_qc-rollup")
  say("rollup without imputation 2: ", t$out("protein_qc-rollup", "bar_status"))
  for (i in 1:2) { t$press("peptide_qc-intensity_filter", intensity_cutoff_percentile = 150); say("intensity 150 % press ", i, ": ", t$out("peptide_qc-intensity_filter", "bar_status")) }
  for (i in 1:2) { t$press(key, proportion_missing_values = 7); say("imputation 7 press ", i, ": ", t$out(key, "bar_status")) }
  t$press(key, skip_imputation = TRUE, proportion_missing_values = 0.5)
  t$check("imputation skipped, no precursor rollup")
  t$press("peptide_qc-rollup")
  t$check("precursor rollup after imputation")
  t$press("protein_qc-rollup")
  t$check("IQ rollup after that")
})
if (only %in% c("", "3")) auditRun("TMT: protein steps out of the tab order", "prot_tmt", "TMT", function(t, api) {
  t$press("protein_qc-cleanup")
  t$press("protein_qc-replicate_filter")
  t$press("protein_qc-intensity_filter", use_strict_mode = TRUE)
  t$check("replicate filter before the strict intensity filter")
  t$undo("protein_qc-intensity_filter"); t$undo("protein_qc-replicate_filter")
  t$check("two undos")
  t$press("protein_qc-duplicate_removal")
  t$check("then duplicate removal")
})
if (only %in% c("", "4")) auditRun("DIA: the sample filter, then the intensity filter that is before it on the page", "prot_dia", "DIA", function(t, api) {
  t$press("peptide_qc-qvalue_filter")
  t$press("peptide_qc-rollup")
  limit <- as.integer(sort(t$table("precursor_rollup")$per_run)[[2L]])
  t$press("peptide_qc-sample_filter", min_peptides_per_sample = limit)
  say("sample card before: ", t$out("peptide_qc-sample_filter", "card_head"))
  t$press("peptide_qc-intensity_filter", min_reps_per_group = 3, min_groups = 2, intensity_cutoff_percentile = 5)
  t$check("sample filter, then intensity filter")
})
if (only %in% c("", "5")) auditRun("TMT: a step left out, after the normalisation", "prot_tmt", "TMT", function(t, api) {
  t$press("protein_qc-cleanup")
  t$press("protein_qc-replicate_filter")
  full <- guiEntryProtSteps(guiEntryLane("prot_tmt"))
  norm <- full[[match("norm", vapply(full, `[[`, "", "id"))]]
  api$set(stats::setNames(list("normalization"), api$tabs)); norm$run(api)
  api$session$flushReact()
  say("history: ", paste(t$history(), collapse = " > "))
  for (k in c("intensity_filter", "duplicate_removal")) say("before the press: ", t$out(paste0("protein_qc-", k), "bar_status"), "| why off: ", t$out("protein_qc-intensity_filter", "apply_protein_intensity_filter_why"))
  t$press("protein_qc-intensity_filter")
  say("after the press: ", t$out("protein_qc-intensity_filter", "bar_status"))
})
if (only %in% c("", "6")) auditRun("DIA: peptide steps left out, after the protein rollup", "prot_dia", "DIA", function(t, api) {
  t$press("peptide_qc-qvalue_filter")
  t$press("peptide_qc-rollup")
  t$press("peptide_qc-imputation", skip_imputation = TRUE)
  t$press("protein_qc-rollup")
  say("history: ", paste(t$history(), collapse = " > "))
  for (k in list(c("protein_peptide_filter", "apply_protein_peptide_filter"), c("intensity_filter", "apply_intensity_filter"), c("sample_filter", "apply_sample_filter"), c("replicate_filter", "apply_replicate_filter"))) {
    key <- paste0("peptide_qc-", k[[1L]])
    t$open(key)
    say(k[[1L]], " before the press: ", t$out(key, "bar_status"), "| why off: ", t$out(key, paste0(k[[2L]], "_why")))
    t$press(key)
    say(k[[1L]], " after the press: ", t$out(key, "bar_status"), " | history: ", utils::tail(t$history(), 1))
  }
})

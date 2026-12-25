# Audit only: orders of run, design save, normalisation and Summary save that the lane's own app tests do not hold.
audOrders <- function(lane_id, only = NULL) {
  base <- file.path(tempdir(), paste0("ord-", lane_id)); F1 <- "~ 0 + group + batch"; F0 <- "~ 0 + group"
  B <- audBatches(if (grepl("dia", lane_id)) 4 else 5); norm <- function(api, probe) { ids <- names(probe$steps); audSteps(api, probe, ids[match("norm", ids):(match("da", ids) - 1L)]) }
  save <- function(api, probe, f) { audDesign(api, probe$lane, NULL, f, assign = FALSE, contrast = FALSE); audConfirm(api, probe$lane) }
  summary <- function(api, probe) { api$set(stats::setNames(list("session_summary"), api$tabs)); api$set(list(`session_summary-experiment_label` = "a", `session_summary-description` = "a")); api$press("session_summary-save_workflow_args"); probe$flush() }
  go <- function(name, want, steps) {
    if (!is.null(only) && !name %in% only) return(invisible())
    root <- paste0(base, "-", name)
    audLane(lane_id, root, "import", function(api, probe) { audDaDefaults(api, probe$lane); audDesign(api, probe$lane, B, F1); audSteps(api, probe); steps(api, probe); audState(api, probe, paste(name, "closed at")) })
    audLane(lane_id, root, NULL, function(api, probe) { audDaDefaults(api, probe$lane); probe$clear_notes(); audTab(api, probe$lane); api$press("differential_expression-load_filtered_session"); audNotes(probe, paste(name, "load"))
      box <- audTry(audEnv$kit277Box(api, probe$lane)); aud(lane_id, "| ORDER", name, "| want:", want, "| box:", box, "|", if (identical(box, want)) "RIGHT" else "WRONG")
      audRunDa(api, probe); audFit(probe, paste("ORDER", name), want); summary(api, probe) })
    audLane(lane_id, root, NULL, function(api, probe) { audDaDefaults(api, probe$lane); audTab(api, probe$lane); api$press("differential_expression-load_filtered_session"); audNotes(probe, paste(name, "third load"))
      box <- audTry(audEnv$kit277Box(api, probe$lane)); aud(lane_id, "| ORDER", name, "third opening | want:", want, "| box:", box, "|", if (identical(box, want)) "RIGHT" else "WRONG") })
  }
  go("ranNorm", F0, function(api, probe) { audRunDa(api, probe, F0); summary(api, probe); norm(api, probe) })
  go("savedNormSummary", F0, function(api, probe) { audRunDa(api, probe); save(api, probe, F0); norm(api, probe); summary(api, probe) })
  go("ranSavedNormRan", F1, function(api, probe) { audRunDa(api, probe, F0); save(api, probe, F0); norm(api, probe); audRunDa(api, probe, F1) })
  go("typedNotRun", F0, function(api, probe) { audRunDa(api, probe, F0); audTab(api, probe$lane); api$set(stats::setNames(list("~ 0 + group + replicates"), audEnv$kit277BoxId(probe$lane))); summary(api, probe) })
  go("refusedRun", F0, function(api, probe) { audRunDa(api, probe, F0); audRunDa(api, probe, "~ 0 + group + nosuch"); audNotes(probe, "refused"); summary(api, probe) })
  testthat::succeed()
}

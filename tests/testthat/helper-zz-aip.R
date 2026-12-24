# Audit probe only (never merged): failed second imports put into the entry lanes.
aipSay <- function(...) cat("AIP|", paste0(...), "\n", sep = "", file = stderr())
aipFields <- function(api) {
  wd <- api$workflow_data; m <- shiny::isolate(wd$state_manager)
  out <- list()
  for (n in setdiff(names(shiny::isolate(shiny::reactiveValuesToList(wd))), c("state_manager", "state_update_trigger"))) {
    v <- shiny::isolate(wd[[n]])
    v <- tryCatch(withDIAStateScope(m, function() { x <- resolveDIAOwnedValue(v, m); if (is.data.frame(x)) as.data.frame(x) else x }), error = function(e) paste("ERR", conditionMessage(e)))
    if (is.character(v) && length(v) && startsWith(v[[1L]], "ERR ")) aipSay("  field ", n, " cannot be read: ", v[[1L]])
    out[[n]] <- rlang::hash(v)
  }
  s <- m$.context$snapshot
  c(out, stats::setNames(lapply(names(s), function(n) rlang::hash(s[[n]])), paste0("record:", names(s))))
}
aipFiles <- function(api) {
  base <- api$inputs$paths$base_dir
  f <- list.files(base, recursive = TRUE, all.files = TRUE)
  f <- f[!grepl("\\.workflow|\\.multischolar|\\.dia-|\\.duckdb|\\.wal|\\.log$|checkpoint", f)]
  stats::setNames(as.character(tools::md5sum(file.path(base, f))), f)
}
aipBuilder <- function(api) {
  root <- api$session$rootScope()
  o <- guiEntryOutputs(root, api$inputs$root)
  o[grepl("design_matrix-|import-data_summary|import-import_status", names(o))]
}
aipDiff <- function(a, b) { n <- union(names(a), names(b)); n[!vapply(n, function(x) identical(a[[x]], b[[x]]), logical(1))] }
aipClick <- 10L
aipSecond <- function(api, lane) {
  src <- file.path(api$inputs$dir, lane$seed_file)
  t <- utils::read.delim(src, check.names = FALSE)
  if (identical(lane$import_tool, "diann")) {
    t <- t[t$Run != unique(t$Run)[[1L]], ]
    for (q in intersect(c("Precursor.Quantity", "Precursor.Normalised"), names(t))) t[[q]] <- t[[q]] * 2
  } else {
    q <- grep("Intensity|intensity|^Abundance", names(t)); q <- q[vapply(t[q], is.numeric, logical(1))]
    t[q] <- lapply(t[q], function(x) x * 2); t <- t[-q[[length(q)]]]
  }
  out <- file.path(api$inputs$root, paste0("SECOND_", lane$seed_file)); utils::write.table(t, out, sep = "\t", row.names = FALSE, quote = FALSE)
  out
}
aipFasta <- function(api, lane, foreign = FALSE) {
  l <- readLines(file.path(api$inputs$dir, lane$fasta_file)); h <- grep("^>", l); l <- l[seq_len(h[[length(h)]] - 1L)]
  if (foreign) l <- sub("^>(sp|tr)\\|[A-Z][0-9]", ">\\1|Q9", l)
  l <- sub("OS=Homo sapiens OX=9606", "OS=Mus musculus OX=10090", l)
  out <- file.path(api$inputs$root, if (foreign) "FOREIGN.fasta" else "SECOND.fasta"); writeLines(l, out); out
}
aipText <- function(api) {
  root <- api$session$rootScope()
  x <- tryCatch(root$getOutput("proteomics_workflow-setup_import-import_status"), error = function(e) list(html = conditionMessage(e)))
  gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", as.character(x$html %||% x)))
}
aipFail <- function(api, lane, kind) {
  p <- "setup_import-"; aipClick <<- aipClick + 1L
  set <- function(...) { v <- list(...); names(v) <- paste0(p, names(v)); api$set(v) }
  second <- aipSecond(api, lane); psm <- identical(kind, "psm")
  if (kind == "text") { second <- file.path(api$inputs$root, "words.txt"); writeLines(c("just words", "x"), second) }
  if (psm) second <- kit302WritePsm(kit302PlantedPsms(), file.path(api$inputs$root, "x_PSMs.txt"))
  api$upload(paste0(p, "search_results_standard"), second)
  api$upload(paste0(p, "fasta_file_standard"), aipFasta(api, lane, kind == "foreign"))
  api$set(stats::setNames(list(if (psm) "auto" else lane$import_tool), paste0(p, "format_override")))
  bad <- kind %in% c("mapping", "psm")
  if (bad) api$set(stats::setNames(list(data.frame(name = "m.tsv", size = 1, type = "", datapath = file.path(api$inputs$root, "missing-map.tsv"))), paste0(p, "uniprot_mapping_standard")))
  set(mixed_species_fasta = kind %in% c("foreign", "cancel"))
  if (psm) api$set(stats::setNames(list(aipClick), paste0(p, "psm_confirm"))) else api$set(stats::setNames(list(aipClick), paste0(p, "process_data")))
  if (kind == "cancel") {
    aipSay("  window open; import step: ", shiny::isolate(api$workflow_data$tab_status$setup_import))
    api$set(stats::setNames(list(aipClick), paste0(p, "cancel_organism")))
  }
  api$session$flushReact()
  x <- list(NULL); names(x) <- paste0(p, "uniprot_mapping_standard"); api$set(x); set(mixed_species_fasta = FALSE)
}
aipUnsaved <- function(api) {
  aipClick <<- aipClick + 1L; name <- paste0("NEW", aipClick); b <- "design_matrix-builder-"
    api$set(stats::setNames(list(name), paste0(b, "new_factor"))); api$set(stats::setNames(list(aipClick), paste0(b, "add_factor")))
}
# A question about the channels: what changed while it is open, and after Cancel.
aipQuestion <- function(api, lane, kind) {
  aipClick <<- aipClick + 1L; p <- "setup_import-"
  t <- utils::read.delim(file.path(api$inputs$dir, lane$seed_file), check.names = FALSE); a <- grep("^Abundance: ", names(t))
  if (kind == "question") names(t)[a[[3L]]] <- "Abundance: F1: 127C" else {
    n <- names(t)[a]; names(t)[a[1:5]] <- sprintf("Abundance: F1: %s, S", c("126", "127N", "127C", "128N", "128C")); names(t)[a[6:10]] <- sub("F1", "F2", names(t)[a[1:5]]) }
  f <- file.path(api$inputs$root, paste0(kind, ".txt")); utils::write.table(t, f, sep = "\t", row.names = FALSE, quote = FALSE)
  f0 <- aipFields(api); d0 <- aipFiles(api); m0 <- length(api$modals())
  api$upload(paste0(p, "search_results_standard"), f); api$set(stats::setNames(list("pd_tmt"), paste0(p, "format_override")))
  api$set(stats::setNames(list(aipClick), paste0(p, "process_data"))); api$session$flushReact()
  f1 <- aipFields(api); d1 <- aipFiles(api)
  show <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"
  aipSay(lane$lane_id, " ", kind, " | question open: windows ", length(api$modals()) - m0, " fields changed: ", show(aipDiff(f0, f1)), " files: ", show(aipDiff(as.list(d0), as.list(d1))))
  api$set(stats::setNames(list(aipClick), paste0(p, "tmt_cancel_channels"))); api$session$flushReact()
  # an answer pressed again after Cancel must do nothing
  api$set(stats::setNames(list(aipClick), paste0(p, if (kind == "question") "tmt_keep_channels" else "tmt_repeats_different"))); api$session$flushReact()
  f1 <- aipFields(api); d1 <- aipFiles(api)
  aipSay(lane$lane_id, " ", kind, " | after Cancel fields changed: ", show(aipDiff(f0, f1)), " files: ", show(aipDiff(as.list(d0), as.list(d1))), " | page: ", substr(aipText(api), 1L, 300L))
}
aipProbeStep <- function(id, tab, lane, kinds) guiEntryStep(id, tab, function(api) {
  for (kind in kinds) {
    shown <- function() paste(vapply(c("available_factors_display", "defined_contrasts_display", "residual_df_line"), function(o) paste0(o, "=[", gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(unlist(tryCatch(api$session$rootScope()$getOutput(paste0("proteomics_workflow-design_matrix-builder-", o)), error = function(e) "")), collapse = " "))), "]"), ""), collapse = " ")
    if (id %in% c("aip_after_unsaved_design", "aip_after_design")) aipUnsaved(api)
    if (kind != "") aipSay(lane$lane_id, " ", id, " ", kind, " | Design page before: ", shown())
    f0 <- aipFields(api); d0 <- aipFiles(api); b0 <- aipBuilder(api)
    r <- tryCatch({ if (kind %in% c("question", "repeats")) aipQuestion(api, lane, kind) else aipFail(api, lane, kind); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(r)) aipSay(lane$lane_id, " ", id, " ", kind, " PROBE ERROR ", r)
    f1 <- aipFields(api); d1 <- aipFiles(api); b1 <- aipBuilder(api)
    if (kind != "") aipSay(lane$lane_id, " ", id, " ", kind, " | Design page after: ", shown())
    show <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"
    aipSay(lane$lane_id, " ", id, " ", kind, " | page: ", substr(aipText(api), 1L, 420L))
    aipSay(lane$lane_id, " ", id, " ", kind, " | session fields changed: ", show(aipDiff(f0, f1)), " | files changed: ", show(aipDiff(as.list(d0), as.list(d1))),
      " | outputs changed: ", show(aipDiff(b0, b1)))
  }
})
aipLane <- function(lane_id, kinds) {
  steps0 <- guiEntrySteps
  lane <- guiEntryLane(lane_id)
  if (identical(lane_id, "prot_tmt")) kinds <- c(kinds, "psm", "question", "repeats")
  own <- steps0(lane); out <- list()
  for (s in own) {
    out <- c(out, list(s))
    if (s$id == "import") out <- c(out, list(aipProbeStep("aip_after_import", "setup", lane, kinds), guiEntryStep("aip_unsaved", "design", function(api) {
      b <- "design_matrix-builder-"; runs <- api$choices(paste0(b, "selected_runs"))
      api$set(stats::setNames(list("AAA"), paste0(b, "new_factor"))); api$set(stats::setNames(list(91L), paste0(b, "add_factor")))
      api$set(stats::setNames(list(runs[1:2], "AAA", "", "", 1L), paste0(b, c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
      api$set(stats::setNames(list(91L), paste0(b, "assign_metadata"))) })), list(aipProbeStep("aip_after_unsaved_design", "setup", lane, setdiff(kinds, "psm"))))
    if (s$id == "design") out <- c(out, list(aipProbeStep("aip_after_design", "setup", lane, kinds)))
    if (s$id == "session_export") out <- c(out, list(aipProbeStep("aip_after_norm", "setup", lane, kinds)))
    if (s$id == "da") out <- c(out, list(aipProbeStep("aip_after_da", "setup", lane, kinds)))
  }
  f <- guiEntryRunLane; e <- new.env(parent = environment(f)); e$guiEntrySteps <- function(lane) out; environment(f) <- e
  rec <- f(lane_id); steps <- guiEntryComparable(rec)
  oracle <- jsonlite::read_json(guiEntryOraclePath(lane_id), simplifyVector = FALSE)$steps
  for (id in names(oracle)) {
    a <- steps[[id]]; o <- oracle[[id]]; bad <- character()
    for (part in c("head", "history", "tab_status", "states", "artifacts")) {
      x <- a[[part]]; y <- o[[part]]; if (part == "artifacts") { x[["<store entries>"]] <- NULL; y[["<store entries>"]] <- NULL }
      if (!identical(x, y)) bad <- c(bad, paste0(part, if (is.list(x)) paste0("(", paste(utils::head(aipDiff(x, y), 8L), collapse = ","), ")")))
    }
    aipSay(lane_id, " later step ", id, if (length(bad)) paste(" DIFFERS:", paste(bad, collapse = "; ")) else " as in a project without failed imports")
    testthat::expect_identical(length(bad), 0L, info = paste(lane_id, id))
  }
}

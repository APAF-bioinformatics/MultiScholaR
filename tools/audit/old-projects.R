# Audit only: a project written by v0.9.0, v0.9.1 and v0.9.2 (numbered batches), opened and run again by this commit.
args <- commandArgs(TRUE); here <- normalizePath(".")
lanes <- c("prot_lfq", "prot_lfq_fragpipe", "prot_tmt", "prot_dia", "prot_dia_limpa")
if (length(args) < 2L) {
  out <- file.path(tempdir(), "old"); dir.create(out); tags <- if (length(args)) args else c("v0.9.0", "v0.9.1", "v0.9.2")
  for (tag in tags) {
    tree <- file.path(out, paste0("tree-", tag)); system2("git", c("worktree", "add", "--detach", tree, tag))
    if (dir.exists("inst/duckdb/linux_amd64")) { dir.create(file.path(tree, "inst/duckdb"), showWarnings = FALSE, recursive = TRUE); file.copy("inst/duckdb/linux_amd64", file.path(tree, "inst/duckdb"), recursive = TRUE) }
    for (f in c("test-kit277-resave-carried-through.R", "helper-zz-audit-model.R")) file.copy(file.path("tests/testthat", f), file.path(tree, "tests/testthat", f), overwrite = TRUE)
    for (set in c("a", "b")) for (lane in if (set == "a") lanes else c("prot_lfq", "prot_dia")) for (mode in if (set == "a") c("write", "open") else c("write", "rerun", "again")) cat("AUD ==", tag, lane, mode, "exit", system2("timeout", c("1200", "Rscript", file.path(here, "tools/audit/old-projects.R"), mode, if (mode == "write") tree else here, file.path(out, paste0(tag, "-", set, "-", lane)), lane)), "\n")
  }
  quit(status = 0)
}
mode <- args[[1L]]; tree <- args[[2L]]; folder <- args[[3L]]; lane_id <- args[[4L]]
Sys.setenv(NOT_CRAN = "true", TESTTHAT = "true"); suppressMessages(library(testthat)); options(warn = 1)
suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE)); setwd(file.path(tree, "tests", "testthat"))
F1 <- "~ 0 + group + batch"; n <- c(prot_dia = 4, prot_dia_limpa = 4, prot_lfq = 5, prot_lfq_fragpipe = 5, prot_tmt = 5, lipid_canonical = 3, metab_lc = 3)[[lane_id]]; B <- audBatches(n)
number <- function(d) { if (!"batch" %in% names(d)) d$batch <- NA; d$batch <- B[match(d$Run, d$Run)]; d }
if (mode == "write") {
  wide <- !startsWith(lane_id, "prot"); keep <- new.env()
  audLane(lane_id, if (wide) paste0(folder, "-seed") else folder, "import", function(api, probe) { audDaDefaults(api, probe$lane); has <- any(grepl("batch_value", unlist(lapply(list.files(file.path(tree, "R"), "design_builder", full.names = TRUE), readLines)))) 
    audDesign(api, probe$lane, if (has) B, if (has) F1 else "~ 0 + group + replicates"); audNotes(probe, "OLD design"); if (wide) { keep$f <- audFolder(probe, number, F1) } else { audSteps(api, probe); audNotes(probe, "OLD steps"); audState(api, probe, "OLD before DA"); audRunDa(api, probe); audNotes(probe, "OLD DA"); audState(api, probe, "OLD after DA"); audRunDa(api, probe, "~ 0 + group"); audNotes(probe, "OLD edited DA"); audState(api, probe, "OLD after edited DA"); audRecords(api, probe, "OLD edited") } })
  if (wide) audLane(lane_id, folder, NULL, function(api, probe) { audDaDefaults(api, probe$lane); probe$clear_notes(); audImport(api, probe$lane, keep$f); audNotes(probe, "OLD import"); audSteps(api, probe); audNotes(probe, "OLD steps"); audState(api, probe, "OLD before DA"); audRunDa(api, probe, F1); audNotes(probe, "OLD DA"); audState(api, probe, "OLD after DA"); aud(lane_id, "| OLD batch class", class(audObject(probe)@design_matrix$batch)); audFit(probe, "OLD", F1) })
} else if (mode %in% c("rerun", "again")) {
  # rerun: the formula config.ini holds from the old version is run, nothing saved; again: the project is opened after it
  audLane(lane_id, folder, NULL, function(api, probe) { audDaDefaults(api, probe$lane); probe$clear_notes(); audTab(api, probe$lane); api$press(if (audProt(probe$lane)) "differential_expression-load_filtered_session" else "de-load_filtered_session"); audNotes(probe, paste(mode, "load")); audState(api, probe, paste("NEW", mode, "loaded"))
    if (mode == "rerun") { audRunDa(api, probe, audIni(probe)); audNotes(probe, "rerun DA"); audState(api, probe, "NEW rerun with the design's formula, not saved") } })
} else {
  audLane(lane_id, folder, NULL, function(api, probe) { lane <- probe$lane; audDaDefaults(api, lane); probe$clear_notes(); audTab(api, lane); api$press(if (audProt(lane)) "differential_expression-load_filtered_session" else "de-load_filtered_session"); audNotes(probe, "NEW load"); audState(api, probe, "NEW loaded")
    d <- audTry(as.data.frame(audObject(probe)@design_matrix)); if (is.data.frame(d)) aud(lane_id, "| NEW batch held as", class(d$batch), paste(d$batch, collapse = ","))
    f <- audEnv$kit277Box(api, lane); audRunDa(api, probe); audNotes(probe, "NEW DA"); audState(api, probe, "NEW after DA"); audFit(probe, "NEW", f); audRecords(api, probe, "NEW") })
}

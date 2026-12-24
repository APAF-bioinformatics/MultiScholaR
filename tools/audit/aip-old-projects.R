# Audit only: a project written by v0.9.0, v0.9.1 and v0.9.2 (numbered batches), opened and run again by this commit.
args <- commandArgs(TRUE); here <- normalizePath(".")
lanes <- c("prot_lfq", "prot_tmt", "prot_dia", "prot_dia_limpa", "prot_lfq_fragpipe")
if (length(args) < 2L) {
  out <- file.path(tempdir(), "old"); dir.create(out); tags <- if (length(args)) args else c("v0.9.0", "v0.9.1", "v0.9.2")
  for (tag in tags) {
    tree <- file.path(out, paste0("tree-", tag)); system2("git", c("worktree", "add", "--detach", tree, tag))
    if (dir.exists("inst/duckdb/linux_amd64")) { dir.create(file.path(tree, "inst/duckdb"), showWarnings = FALSE, recursive = TRUE); file.copy("inst/duckdb/linux_amd64", file.path(tree, "inst/duckdb"), recursive = TRUE) }
    for (f in c("test-kit277-resave-carried-through.R", "helper-zz-audit-model.R")) file.copy(file.path("tests/testthat", f), file.path(tree, "tests/testthat", f), overwrite = TRUE)
    for (lane in lanes) for (mode in c("write", "open")) cat("AUD ==", tag, lane, mode, "exit", system2("timeout", c("1200", "Rscript", file.path(here, "tools/audit/aip-old-projects.R"), mode, if (mode == "write") tree else here, file.path(out, paste0(tag, "-", lane)), lane)), "\n")
  }
  quit(status = 0)
}
mode <- args[[1L]]; tree <- args[[2L]]; folder <- args[[3L]]; lane_id <- args[[4L]]
Sys.setenv(NOT_CRAN = "true"); suppressMessages(library(testthat)); options(warn = 1)
suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE)); setwd(file.path(tree, "tests", "testthat")); Sys.setenv(TESTTHAT = "true")
F1 <- "~ 0 + group + batch"; n <- c(prot_dia_limpa = 4, prot_dia = 4, prot_lfq = 5, prot_tmt = 5, prot_lfq_fragpipe = 5)[[lane_id]]; B <- audBatches(n)
number <- function(d) { if (!"batch" %in% names(d)) d$batch <- NA; d$batch <- B[match(d$Run, d$Run)]; d }
if (mode == "write") {
  wide <- !startsWith(lane_id, "prot"); keep <- new.env()
  audLane(lane_id, if (wide) paste0(folder, "-seed") else folder, "import", function(api, probe) { audDaDefaults(api, probe$lane); has <- any(grepl("batch_value", unlist(lapply(list.files(file.path(tree, "R"), "design_builder", full.names = TRUE), readLines)))) 
    audDesign(api, probe$lane, if (has) B, if (has) F1 else "~ 0 + group + replicates"); audNotes(probe, "OLD design"); if (wide) { keep$f <- audFolder(probe, number, F1) } else { audSteps(api, probe); audNotes(probe, "OLD steps"); audState(api, probe, "OLD before DA"); audRunDa(api, probe); audNotes(probe, "OLD DA"); audState(api, probe, "OLD after DA") } })
  if (wide) audLane(lane_id, folder, NULL, function(api, probe) { audDaDefaults(api, probe$lane); probe$clear_notes(); audImport(api, probe$lane, keep$f); audNotes(probe, "OLD import"); audSteps(api, probe); audNotes(probe, "OLD steps"); audState(api, probe, "OLD before DA"); audRunDa(api, probe, F1); audNotes(probe, "OLD DA"); audState(api, probe, "OLD after DA"); aud(lane_id, "| OLD batch class", class(audObject(probe)@design_matrix$batch)); audFit(probe, "OLD", F1) })
} else {
  audLane(lane_id, folder, NULL, function(api, probe) { lane <- probe$lane; audDaDefaults(api, lane); probe$clear_notes(); audTab(api, lane); api$press(if (audProt(lane)) "differential_expression-load_filtered_session" else "de-load_filtered_session"); audNotes(probe, "NEW load"); audState(api, probe, "NEW loaded")
    for (o in c("data_summary", "import_status", "format_detection")) aud(lane_id, "| NEW import page", o, substr(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(unlist(audTry(api$session$rootScope()$getOutput(paste0("proteomics_workflow-setup_import-", o)))), collapse = " "))), 1L, 400L))
    d <- audTry(as.data.frame(audObject(probe)@design_matrix)); if (is.data.frame(d)) aud(lane_id, "| NEW batch held as", class(d$batch), paste(d$batch, collapse = ","))
    f <- audEnv$kit277Box(api, lane); audRunDa(api, probe); audNotes(probe, "NEW DA"); audState(api, probe, "NEW after DA"); audFit(probe, "NEW", f); audRecords(api, probe, "NEW") })
}

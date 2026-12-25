library(testthat)
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
Sys.setenv(AUD_VERSION = tempfile("ver"))
if (!exists("readOmicsDesignFolderFormula")) assign("readOmicsDesignFolderFormula", function(folder) { x <- readLines(file.path(folder, "config.ini"), warn = FALSE); trimws(sub("^[^=]*=", "", grep("^\\s*formula_string\\s*=", x, value = TRUE)[1])) }, globalenv())
# Audit only: a v0.9.2 project (design first formula, last formula run, Summary saved) opened again and again by this commit.
say <- function(...) cat("AUDB", ..., "\n", file = stderr())
.uxb_look <- function(project, app, expected) {
  .uxr_go_da(app); .uxb_clear(app); e2e_click_da_load_session(app$driver, "proteomics", timeout = 120000L); said <- ""
  for (attempt in 1:90) { said <- .uxr_said(app); if (grepl("Session loaded successfully|Error loading session", said)) break; Sys.sleep(2) }
  e2e_wait_for_idle(app$driver, timeout = 240000L); Sys.sleep(3); box <- .uxr_box(app)
  say(app$label, "| want:", expected, "| box:", box, "|", if (identical(box, expected)) "RIGHT" else "WRONG", "| says:", substr(said, 1L, 900L)); grepl("Session loaded", said)
}
for (lane_id in c("prot_lfq", "prot_dia", "prot_dia_limpa")) for (kind in if (lane_id == "prot_lfq") c("samerun", "designrun", "lookonly") else c("samerun", "designrun")) local({
  lane_id <- lane_id; kind <- kind
  test_that(paste("AUDB", lane_id, kind), {
    project <- .uxb_project(lane_id, paste0("old", kind), old = Sys.getenv("UXB1_OLD_LIB"))
    tryCatch({
    .uxb_session(project, function(app) { .uxb_prepare(project, app); .uxb_run(project, app, .uxb_last); .uxb_summary(project, app) }, old = TRUE)
    say(lane_id, kind, "OLD APP WAS", paste(readLines(Sys.getenv("AUD_VERSION")), collapse = " ; ")); f <- list.files(project$root, "^config.ini$", recursive = TRUE, full.names = TRUE); say(lane_id, kind, "config.ini", paste(unlist(lapply(f, function(x) grep("formula", readLines(x), value = TRUE))), collapse = " ; "))
    want <- if (kind == "designrun") .uxb_first else .uxb_last
    .uxb_session(project, function(app) { ok <- .uxb_look(project, app, .uxb_last); if (ok && kind != "lookonly") .uxb_run(project, app, want) })
    .uxb_session(project, function(app) { ok <- .uxb_look(project, app, want); if (ok) { .uxb_run(project, app, want); .uxb_summary(project, app) } })
    .uxb_session(project, function(app) .uxb_look(project, app, want))
    }, error = function(e) say(lane_id, kind, "ERROR", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 500)))
    succeed()
  })
})

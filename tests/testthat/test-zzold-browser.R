library(testthat)
source(testthat::test_path("uxb1-lanes.R"), local = TRUE)
Sys.setenv(AUD_VERSION = tempfile("ver"))
if (!exists("readOmicsDesignFolderFormula")) assign("readOmicsDesignFolderFormula", function(folder) { x <- readLines(file.path(folder, "config.ini"), warn = FALSE); trimws(sub("^[^=]*=", "", grep("^\\s*formula_string\\s*=", x, value = TRUE)[1])) }, globalenv())
# Audit only. Projects written by v0.9.2 itself, then opened by this commit. Lines AUDB are the evidence.
say <- function(...) cat("AUDB", ..., "\n", file = stderr())
F0 <- "~ 0 + group"; F1 <- "~ 0 + group + replicates"; F2 <- "~ 0 + group + as.numeric(replicates)"
forms <- c(F0 = F0, F1 = "~ 0 + group + factor(replicates)", F1num = "~ 0 + group + as.numeric(replicates)")
# Which model a table of results was fitted with: my own limma fits on the matrix and design in the project folder.
fits <- function(app) {
  root <- dirname(dirname(app$source_dir))
  m <- list.files(root, "^normalised_results_cln_with_replicates[.]tsv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(m)) return(NULL)
  t <- as.data.frame(vroom::vroom(m, show_col_types = FALSE)); d <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"), check.names = FALSE)
  runs <- intersect(as.character(d$Run), names(t)); d <- d[match(runs, d$Run), ]; x <- as.matrix(t[, runs]); rownames(x) <- as.character(t[[1]])
  lapply(forms, function(f) { X <- stats::model.matrix(stats::as.formula(f), d); C <- matrix(0, ncol(X), 1, dimnames = list(colnames(X), "k")); C["groupKO", 1] <- 1; C["groupWT", 1] <- -1
    e <- suppressWarnings(limma::eBayes(limma::contrasts.fit(limma::lmFit(x, X), C), trend = TRUE, robust = TRUE)); e$p.value[, 1] })
}
model_of <- function(app, r, refs) {
  if (is.null(r)) return("NOTHING SHOWN")
  p <- intersect(c("raw_pvalue", "P.Value"), names(r))[1]; f <- tryCatch(fits(app), error = function(e) { say(app$label, "fit error", conditionMessage(e)); NULL })
  own <- if (is.null(f)) "n/a" else paste(names(f), vapply(f, function(q) { a <- sort(r[[p]]); b <- sort(unname(q)); if (length(a) != length(b)) return("len") ; format(max(abs(a - b)), digits = 2) }, ""), collapse = ", ")
  ref <- paste(names(refs), vapply(refs, function(q) { a <- sort(r[[p]]); b <- sort(q[[intersect(c("raw_pvalue", "P.Value"), names(q))[1]]]); if (length(a) != length(b)) return("len"); format(max(abs(a - b)), digits = 2) }, ""), collapse = ", ")
  paste0("rows ", nrow(r), " | max p difference to my fits: ", own, " | to the runs: ", ref)
}
page <- function(app) .uxr_js(app, "document.body.innerText")
shown <- function(app, tag) { if (!grepl("Analysis Complete", page(app), fixed = TRUE)) return(NULL); tryCatch(.uxm_results(app, tag), error = function(e) { say(app$label, "download error", substr(conditionMessage(e), 1, 200)); NULL }) }
open_it <- function(project, app, want, tag, pick = NULL) {
  .uxr_go_da(app); .uxb_clear(app); e2e_click_da_load_session(app$driver, "proteomics", timeout = 120000L); said <- ""
  for (attempt in 1:90) { said <- .uxr_said(app); if (grepl("Session loaded successfully|Error loading session", said)) break; Sys.sleep(2) }
  e2e_wait_for_idle(app$driver, timeout = 240000L); Sys.sleep(4); said <- paste(said, "##", .uxr_said(app))
  modal <- gsub("\\s+", " ", .uxr_js(app, "Array.from(document.querySelectorAll('.modal.show, .modal.in')).map(function(e){return e.innerText}).join(' ')"))
  if (nzchar(trimws(modal))) { say(app$label, tag, "ASKED:", substr(modal, 1, 600)); box <- .uxr_box(app); say(app$label, tag, "box while asked:", box)
    if (!is.null(pick)) { e2e_click_optional_input_id(app$driver, e2e_input_id("proteomics", "da", paste0("formula_from_", pick)), timeout = 20000L); e2e_wait_for_idle(app$driver, timeout = 60000L); Sys.sleep(3) } }
  box <- .uxr_box(app); r <- shown(app, paste0(tag, project$sessions)); .uxr_go_da(app)
  say(app$label, tag, "| want:", want, "| box:", box, "|", if (identical(box, want)) "RIGHT" else "WRONG", "| config.ini:", paste(grep("formula", readLines(file.path(app$source_dir, "config.ini")), value = TRUE), collapse = " / "))
  say(app$label, tag, "| shown before any run:", model_of(app, r, project$results))
  say(app$label, tag, "| says:", substr(said, 1L, 2200L))
  grepl("Session loaded", said)
}
run_it <- function(project, app, f, tag) { .uxb_run(project, app, f); say(app$label, tag, "| ran", f, "| shown after the run:", model_of(app, shown(app, paste0(tag, "r", project$sessions)), project$results)) }
rerun_box <- function(project, app, tag) { b <- .uxr_box(app); .uxr_run(app, b); r <- shown(app, paste0(tag, "b", project$sessions)); say(app$label, tag, "| box run as it stood:", b, "| shown after:", model_of(app, r, project$results)) }
old_part <- function(project, steps) { file.create(Sys.getenv("AUD_VERSION")); .uxb_session(project, steps, old = TRUE); say(project$name, project$lane_id, "OLD APP WAS", paste(readLines(Sys.getenv("AUD_VERSION")), collapse = " ; ")); names(project$results) <- paste0(names(project$results), " (v0.9.2)") }
for (lane_id in strsplit(Sys.getenv("AUD_LANES"), ",")[[1]]) for (kind in strsplit(Sys.getenv("AUD_KINDS"), ",")[[1]]) local({
  lane_id <- lane_id; kind <- kind
  test_that(paste("AUDB", lane_id, kind), {
    project <- .uxb_project(lane_id, kind, old = Sys.getenv("UXB1_OLD_LIB"))
    tryCatch({
      if (kind == "main") {
        old_part(project, function(app) { .uxb_prepare(project, app); .uxb_run(project, app, F0); .uxb_summary(project, app) })
        .uxb_session(project, function(app) { open_it(project, app, F0, "open2"); run_it(project, app, F1, "open2") })
        .uxb_session(project, function(app) { if (open_it(project, app, F1, "open3")) { rerun_box(project, app, "open3"); .uxb_summary(project, app) } })
        .uxb_session(project, function(app) { if (open_it(project, app, F1, "open4")) { say(app$label, "remedy: normalised and exported again"); .uxr_qc_norm(app, lane_id); say(app$label, "after the remedy's export box:", { .uxr_go_da(app); .uxr_box(app) }); rerun_box(project, app, "open4"); .uxb_summary(project, app) } })
        .uxb_session(project, function(app) open_it(project, app, F1, "open5"))
      }
      if (kind == "asklast") {
        # design F1, F0 run, Summary; then another formula saved on the Design page: no time decides
        old_part(project, function(app) { .uxb_prepare(project, app); .uxb_run(project, app, F0); .uxb_summary(project, app); .uxb_save(app, F2) })
        .uxb_session(project, function(app) open_it(project, app, F0, "session-picked", "session"))
        .uxb_session(project, function(app) { if (open_it(project, app, F2, "project-picked", "project")) rerun_box(project, app, "project-picked") })
        .uxb_session(project, function(app) open_it(project, app, F2, "after"))
      }
      if (kind == "projectpick") {
        old_part(project, function(app) { .uxb_prepare(project, app); .uxb_run(project, app, F0); .uxb_summary(project, app); .uxb_save(app, F2) })
        .uxb_session(project, function(app) { if (open_it(project, app, F2, "project-picked", "project")) rerun_box(project, app, "project-picked") })
        .uxb_session(project, function(app) open_it(project, app, F2, "after"))
      }
      if (kind == "oldreplicates") {
        lines <- function(app, tag) say(app$label, tag, "| page lines:", gsub("\\s+", " ", .uxr_js(app, "Array.from(document.querySelectorAll('[id$=da_residual_df_lines]')).map(function(e){return e.innerText}).join(' || ')")))
        old_part(project, function(app) { .uxb_prepare(project, app); .uxb_summary(project, app) })
        .uxb_session(project, function(app) { if (open_it(project, app, F1, "open2")) { lines(app, "before a run"); rerun_box(project, app, "open2"); lines(app, "after the run") } })
        .uxb_session(project, function(app) { open_it(project, app, F1, "open3"); lines(app, "before a run") })
      }
      if (kind == "savedsummary") {
        old_part(project, function(app) { .uxb_prepare(project, app); .uxb_run(project, app, F0); .uxb_save(app, F2); .uxb_summary(project, app) })
        .uxb_session(project, function(app) { if (open_it(project, app, F2, "open2")) rerun_box(project, app, "open2") })
        .uxb_session(project, function(app) open_it(project, app, F2, "open3"))
      }
    }, error = function(e) say(lane_id, kind, "ERROR", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 700)))
    succeed()
  })
})

# Audit only: states of the Import page the page's own screenshots do not show. Synthetic data only.
out <- file.path(getwd(), "audit-out"); dir.create(out, showWarnings = FALSE)
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1", TESTTHAT = "true")
library(testthat)
root_pkg <- getwd()
setwd("tests/testthat")
suppressMessages(library(MultiScholaR))
env <- new.env(parent = asNamespace("MultiScholaR"))
for (f in list.files(".", "^helper.*[.]R$")) tryCatch(sys.source(f, env), error = function(e) message("helper ", f, ": ", conditionMessage(e)))
say <- function(...) { l <- sprintf(...); cat(l, "\n", sep = "", file = file.path(out, "said.txt"), append = TRUE); message(l) }
assign("say", say, env); assign("out", out, env)
body_code <- quote({
fx <- function(...) normalizePath(file.path("..", "testdata", "e2e", ...))
FULL <- "(function(){var p=[...document.querySelectorAll('.tab-pane.active')].filter(e=>e.querySelector('.omic-bar')).pop();return p})()"
open_app <- function(case, omic, w = 1366L, h = 768L) {
  root <- tempfile("aud-"); dir.create(root)
  d <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = w, height = h)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(d, omic, timeout = 60000L)
  e2e_complete_project_setup(d, case, root, timeout = 60000L)
  e2e_wait_for_js(d, "document.querySelector('.omic-bar') !== null", timeout = 90000L)
  if (omic == "proteomics") guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case))
  Sys.sleep(3); d
}
js <- function(d, code) d$get_js(code)
txt <- function(d, sel) gsub("[[:space:]]+", " ", paste(js(d, sprintf("[...document.querySelectorAll(\"%s\")].filter(e=>e.getClientRects().length).map(e=>e.innerText).join(' | ')", sel)), collapse = " "))
state <- function(d, tag) {
  say("## %s", tag)
  say("  steps: %s", txt(d, "ul.omic-steps > li > a"))
  say("  next: %s", txt(d, ".omic-next"))
  say("  bar: %s", txt(d, ".omic-bar"))
  say("  card: %s", txt(d, ".omic-card"))
  say("  alerts: %s", txt(d, ".tab-pane.active .alert"))
  say("  notices: %s", txt(d, ".shiny-notification"))
}
shot <- function(d, name, sel = NULL) {
  js(d, "window.scrollTo(0,0)")
  d$get_screenshot(file.path(out, paste0(name, ".png")), selector = "viewport")
  if (!is.null(sel)) { js(d, sprintf("(function(){var e=document.querySelector(\"%s\"); if(e) e.scrollIntoView({block:'center'})})()", sel)); Sys.sleep(1)
    d$get_screenshot(file.path(out, paste0(name, "-part.png")), selector = "viewport"); js(d, "window.scrollTo(0,0)") }
}
idle <- function(d, s = 3) { try(e2e_wait_for_idle(d, timeout = 180000L)); Sys.sleep(s); try(e2e_wait_for_idle(d, timeout = 180000L)) }
pid <- function(x) e2e_input_id("proteomics", "import", x)
put <- function(d, search, fasta = NULL, format = NULL) {
  if (!is.null(search)) e2e_upload_file(d, pid("search_results_standard"), search)
  if (!is.null(fasta)) e2e_upload_file(d, pid("fasta_file_standard"), fasta)
  if (!is.null(format)) e2e_set_input(d, pid("format_override"), format)
  idle(d)
}
watch <- function(d) js(d, "(function(){window.seen=[];var last='';setInterval(function(){var t=[...document.querySelectorAll('.omic-next,[id$=bar_status],[id$=card_head],.modal-title')].filter(e=>e.getClientRects().length).map(e=>e.innerText.replace(/\\s+/g,' ')).join(' # ');if(t!==last){last=t;window.seen.push(Math.round(performance.now())+': '+t)}},50)})()")
press <- function(d, id, tag = NULL) {
  js(d, sprintf("document.getElementById('%s').click()", id))
  if (!is.null(tag)) for (i in 1:4) try(d$get_screenshot(file.path(out, sprintf("%s-running%d.png", tag, i)), selector = "viewport"))
  idle(d)
}
disabled <- function(d, id) isTRUE(js(d, sprintf("document.getElementById('%s').disabled", id)))
run <- function(name, code) tryCatch(force(code), error = function(e) say("!! %s stopped: %s", name, substr(conditionMessage(e), 1, 600)))
stopd <- function(d) try(e2e_stop_driver(d))


newest <- function(dir) { f <- list.files(dir, "[.]msdia[.]tar$", full.names = TRUE, recursive = TRUE); f[which.max(file.mtime(f))] }
until <- function(ready, what, s = 300) { t <- Sys.time() + s; while (!isTRUE(ready())) { if (Sys.time() > t) stop("waited for ", what); Sys.sleep(1) } }
start <- function(label, omic, root) {
  d <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L, width = 1366L, height = 768L)
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L)
  e2e_complete_project_setup(d, label, root, timeout = 60000L); Sys.sleep(3); d
}
shorter <- function(path, drop) { l <- readLines(path); f <- file.path(tempfile("cut-"), basename(path)); dir.create(dirname(f)); writeLines(utils::head(l, length(l) - drop), f); f }
load_and_read <- function(d, omic, prefix, archive) {
  id <- function(x) e2e_input_id(omic, "da", x)
  e2e_switch_workflow_tab(d, omic, "de", timeout = 240000L); idle(d)
  e2e_upload_file(d, id("session_archive_standard"), archive); idle(d)
  until(function() identical(d$get_value(input = id("session_archive_standard"))$name, basename(archive)), "the session file")
  e2e_click_testid(d, paste0(prefix, "-da-load-session"), timeout = 240000L); idle(d, 8)
  for (k in 1:3) { q <- txt(d, ".modal-body"); if (nzchar(q)) say("  question: %s", q)
    for (b in c("confirm_load_session", "confirm_replace_session")) js(d, sprintf("(function(){var b=document.getElementById('%s'); if (b) b.click()})()", id(b))); idle(d, 5) }
  say("  after the load: %s", txt(d, ".shiny-notification"))
  e2e_switch_workflow_tab(d, omic, "import", timeout = 240000L); idle(d)
  state(d, paste(omic, "Import page after the session was loaded")); shot(d, paste0(prefix, "-session-after"), ".omic-card table")
}
for (omic in c("lipidomics", "metabolomics")) local({ omic <- omic; run(omic, {
  prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]; lane <- read_e2e_manifest()[[c(lipidomics = "lipid_canonical", metabolomics = "metab_combined")[[omic]]]]
  root <- tempfile("aud-"); dir.create(root); id <- function(x) e2e_input_id(omic, "import", x)
  d <- start(paste0("aud-", prefix, "-one"), omic, root)
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L); idle(d)
  state(d, paste(omic, "window one: the import that is saved"))
  list(lipidomics = e2e_complete_lipid_design_from_manifest, metabolomics = e2e_complete_metab_design_from_manifest)[[omic]](d, lane, timeout = 180000L)
  e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
  list(lipidomics = e2e_run_lipid_qc_finalize, metabolomics = e2e_run_metab_qc_finalize)[[omic]](d, timeout = 180000L)
  e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 180000L)
  list(lipidomics = e2e_run_lipid_normalization_export, metabolomics = e2e_run_metab_normalization_export)[[omic]](d, timeout = 240000L)
  until(function() length(newest(root)) == 1L, "the export"); idle(d, 10); stopd(d); archive <- newest(root); say("  session: %s, %.0f bytes", basename(archive), file.size(archive))
  d <- start(paste0("aud-", prefix, "-two"), omic, root); e2e_upload_lane_inputs(d, lane); idle(d)
  e2e_upload_file(d, id("assay1_file_std"), shorter(fx(lane$fixture_dir, lane$seed_file), 1L)); idle(d)
  e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L); idle(d)
  state(d, paste(omic, "window two: another import, one row fewer in the first file")); load_and_read(d, omic, prefix, archive); stopd(d)
}) })
run("transcriptomics", {
  h <- new.env(parent = environment()); for (e in parse("test-e2e-trx-journey.R")) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  ref <- trxDeclReference("trx_edge_12", globalenv()); design <- utils::read.delim(file.path(ref$dir, "design_matrix.tab"), stringsAsFactors = FALSE); counts <- file.path(ref$dir, "counts.tsv")
  omic <- "transcriptomics"; root <- tempfile("aud-"); dir.create(root); d <- start("aud-trx-one", omic, root); T <- 300000L
  h$.e2e_trx_import(d, counts, T); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = T); idle(d); state(d, "RNA window one: the import that is saved")
  h$.e2e_trx_design(d, design, T); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = T)
  h$.e2e_trx_qc(d, T); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = T); e2e_switch_workflow_tab(d, omic, "norm", timeout = T)
  e2e_click_testid(d, "trx-norm-run", timeout = T); e2e_wait_for_step_status(d, omic, "normalization", "complete", timeout = T)
  e2e_click_testid(d, "trx-norm-export-session", timeout = T); until(function() length(newest(root)) == 1L, "the export"); idle(d, 10); stopd(d); archive <- newest(root)
  d <- start("aud-trx-two", omic, root); h$.e2e_trx_import(d, shorter(counts, 7L), T); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = T); idle(d)
  state(d, "RNA window two: another import, 7 genes fewer"); load_and_read(d, omic, "trx", archive); stopd(d)
})
# A second import dropped in the organism window: what the page then says was read
run("cancelled second import", {
  d <- open_app("aud-cancel", "proteomics"); f <- fx("prot_lfq_fragpipe", "combined_protein.tsv")
  l <- readLines(fx("prot_lfq_fragpipe", "proteins.fasta")); k <- grep("^>", l); k <- k[seq(1, length(k), 2)]
  l[k] <- sub("OS=Homo sapiens OX=9606", "OS=Mus musculus OX=10090", l[k]); two <- file.path(tempdir(), "two.fasta"); writeLines(l, two)
  put(d, f, fx("prot_lfq_fragpipe", "proteins.fasta")); press(d, pid("process_data")); state(d, "first import, MaxLFQ")
  put(d, shorter(f, 50L), two); e2e_set_input_and_idle(d, pid("fragpipe_use_maxlfq"), FALSE, timeout = 60000L); e2e_set_input_and_idle(d, pid("mixed_species_fasta"), TRUE, timeout = 60000L)
  press(d, pid("process_data")); idle(d); for (k in 1:2) { q <- txt(d, "#shiny-modal"); say("  window: %s", substr(q, 1, 300))
    js(d, "(function(){var b=document.querySelector('#shiny-modal [id$=import_again], #shiny-modal [id$=reimport_confirm]'); if (b) b.click()})()"); idle(d, 5) }
  js(d, "(function(){var b=document.querySelector('#shiny-modal .msr-cancel, #shiny-modal [id$=cancel_organism]'); if (b) b.click()})()"); idle(d)
  state(d, "second import (plain Intensity, 50 rows fewer) cancelled in the organism window"); shot(d, "cancelled", ".omic-card table"); stopd(d)
})
})
eval(body_code, env)

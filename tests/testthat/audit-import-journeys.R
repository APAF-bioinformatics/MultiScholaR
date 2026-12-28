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
# One window: import, analysis, export; another import (some rows fewer); then the exported session is opened again.
go <- function(omic) {
  app <- .uxe_window(omic, paste0("AUD-", .uxe_prefix[[omic]])); d <- app$driver; f <- .uxe_family(omic)
  f$analyse(app); .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json")); idle(d, 10)
  kept <- file.path(app$root, "kept_session.msdia.tar"); Sys.sleep(60); idle(d, 5); all <- list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE, recursive = TRUE)
  say("  session files: %s; the pointer names %s", paste(basename(all), file.size(all), collapse = ", "), paste(unlist(jsonlite::read_json(file.path(app$source_dir, "filtered_session_latest.json"))), collapse = " "))
  file.copy(newest(app$source_dir), kept); say("  copied %.0f bytes", file.size(kept))
  app$tab("import"); idle(d); state(d, paste(omic, "A: the import that is in the session"))
  f$import(app, shorter(f$seed, if (omic == "transcriptomics") 7L else if (omic == "proteomics") 50L else 1L)); idle(d)
  state(d, paste(omic, "B: another import after it, rows fewer"))
  say("  load said: %s", substr(app$load(kept), 1, 900))
  for (k in 1:4) { for (b in c("confirm_load_session", "confirm_replace_session")) app$press(app$input("da", b)); idle(d, 8) }
  say("  after the answers: %s", substr(js(d, "window.__seen.join(' | ')"), 1, 1800))
  app$tab("import"); idle(d); state(d, paste(omic, "C: Import page after the session was opened")); shot(d, paste0(omic, "-after"), ".omic-card table")
}
# A second import dropped in the organism window: what the page then says was read
run("cancelled second import", {
  d <- open_app("aud-cancel", "proteomics"); f <- fx("prot_lfq_fragpipe", "combined_protein.tsv")
  l <- readLines(fx("prot_lfq_fragpipe", "proteins.fasta")); k <- grep("^>", l); k <- k[seq(1, length(k), 2)]
  l[k] <- sub("OS=Homo sapiens OX=9606", "OS=Mus musculus OX=10090", l[k]); two <- file.path(tempdir(), "two.fasta"); writeLines(l, two)
  put(d, f, fx("prot_lfq_fragpipe", "proteins.fasta")); press(d, pid("process_data")); state(d, "first import, MaxLFQ")
  t <- utils::read.delim(f, check.names = FALSE); names(t)[names(t) == "Protein ID"] <- "Protein.ID"; other <- file.path(tempfile("other-"), "combined_protein.tsv"); dir.create(dirname(other)); utils::write.table(utils::head(t, 350), other, sep = "\t", quote = FALSE, row.names = FALSE)
  put(d, other, two); e2e_set_input_and_idle(d, pid("mixed_species_fasta"), TRUE, timeout = 60000L)
  press(d, pid("process_data")); idle(d); for (k in 1:2) { q <- txt(d, "#shiny-modal"); say("  window: %s", substr(q, 1, 300))
    js(d, "(function(){var b=document.querySelector('#shiny-modal [id$=import_again], #shiny-modal [id$=reimport_confirm]'); if (b) b.click()})()"); idle(d, 5) }
  js(d, "(function(){var b=document.querySelector('#shiny-modal .msr-cancel, #shiny-modal [id$=cancel_organism]'); if (b) b.click()})()"); idle(d)
  state(d, "second import (its ID column is headed Protein.ID, 50 rows fewer) cancelled in the organism window"); shot(d, "cancelled", ".omic-card table")
  press(d, pid("process_data")); idle(d); say("  window again: %s", substr(txt(d, "#shiny-modal"), 1, 80)); e2e_set_input(d, pid("filter_to_organism"), TRUE); idle(d); press(d, pid("confirm_organism")); idle(d)
  state(d, "the same second import, confirmed with one organism kept"); shot(d, "confirmed", ".omic-card table")
  put(d, f); state(d, "the first file chosen again after it"); stopd(d)
})
})
eval(body_code, env)

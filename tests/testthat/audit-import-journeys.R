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

# TMT: refused file, right file afterwards, taxon, zoom, contrast, keyboard
run("tmt", {
  d <- open_app("aud-tmt", "proteomics"); watch(d)
  bad <- tempfile(fileext = ".txt"); writeLines(c("Accession\tAbundance: F1: 126, A\tAbundance: F1: 127N, B", "P1\t1,5\t2,5", "P2\t3,5\t2,5"), bad)
  put(d, bad, fx("prot_tmt_pd", "proteins.fasta")); state(d, "TMT decimal-comma file chosen"); shot(d, "tmt-1-bad-chosen")
  if (!disabled(d, pid("process_data"))) press(d, pid("process_data"))
  state(d, "TMT refused"); shot(d, "tmt-2-refused")
  put(d, fx("prot_tmt_pd", "pd_tmt_peptides.tsv")); state(d, "TMT right file chosen after the refusal"); shot(d, "tmt-3-right-file-after-refusal")
  e2e_set_input(d, pid("taxon_id"), -1); idle(d); state(d, "TMT taxon -1"); shot(d, "tmt-4-taxon")
  e2e_set_input(d, pid("taxon_id"), 9606); idle(d)
  press(d, pid("process_data"), "tmt"); say("  seen: %s", paste(unlist(js(d, "window.seen")), collapse = "\n        "))
  state(d, "TMT done"); shot(d, "tmt-5-done", ".omic-card table")
  tab <- "(function(){var o=[];document.querySelectorAll('.omic-bar *, .omic-card *, .omic-import-help *, .omic-import-optional *, .help-block, .tab-pane.active label, .tab-pane.active summary, .omic-next *').forEach(function(e){if(!e.getClientRects().length)return;if(![...e.childNodes].some(n=>n.nodeType==3&&n.textContent.trim()))return;var c=getComputedStyle(e);function p(s){var m=s.match(/[\\d.]+/g);return m.map(Number)}function L(r){var a=r.slice(0,3).map(v=>{v/=255;return v<=.03928?v/12.92:Math.pow((v+.055)/1.055,2.4)});return .2126*a[0]+.7152*a[1]+.0722*a[2]}var b=e,bg=null;while(b){var q=p(getComputedStyle(b).backgroundColor);if(q.length<4||q[3]>.99){bg=q;break}b=b.parentElement}bg=bg||[255,255,255];var x=L(p(c.color)),y=L(bg);var r=(Math.max(x,y)+.05)/(Math.min(x,y)+.05);if(r<4.5)o.push(r.toFixed(2)+' '+c.color+' on '+bg+' <'+e.tagName+'> '+e.textContent.trim().slice(0,50))});return [...new Set(o)].join('\\n')})()"
  js(d, "document.querySelectorAll('details').forEach(e=>e.open=true)")
  for (th in c("light", "dark")) { js(d, sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(th == "dark"))); Sys.sleep(1.5); say("  contrast below 4.5, %s: [%s]", th, js(d, tab)) }
  js(d, "document.body.classList.remove('dark-mode')")
  s <- d$get_chromote_session()
  for (z in list(c(1024, 768), c(1280, 720), c(683, 384))) { s$Emulation$setDeviceMetricsOverride(width = z[1], height = z[2], deviceScaleFactor = 1, mobile = FALSE); Sys.sleep(2)
    say("  at %dx%d: page width %s of %s; main button %s", z[1], z[2], js(d, "document.documentElement.scrollWidth"), js(d, "window.innerWidth"), js(d, sprintf("(function(){window.scrollTo(0,0);var r=document.getElementById('%s').getBoundingClientRect();return [r.top,r.bottom,r.left,r.right].map(Math.round).join(' ')})()", pid("process_data"))))
    shot(d, sprintf("tmt-6-%dx%d", z[1], z[2]), ".omic-card table") }
  s$Emulation$clearDeviceMetricsOverride()
  js(d, "(function(){document.querySelectorAll('.omic-import-help,.omic-import-optional').forEach(e=>e.open=false);document.querySelector('.omic-bar').scrollIntoView();var b=document.querySelector('ul.omic-steps a');b.focus()})()")
  walk <- character(); key <- function(k, code) { s$Input$dispatchKeyEvent(type = "rawKeyDown", key = k, code = k, windowsVirtualKeyCode = code); s$Input$dispatchKeyEvent(type = "keyUp", key = k, code = k, windowsVirtualKeyCode = code) }
  for (i in 1:32) { key("Tab", 9); Sys.sleep(.1); walk <- c(walk, js(d, "(function(){var e=document.activeElement,c=getComputedStyle(e),r=e.getBoundingClientRect();return e.tagName+'#'+(e.id||'').split('-').pop()+' '+(e.innerText||e.value||'').trim().replace(/\\s+/g,' ').slice(0,30)+' ['+c.outlineStyle+' '+c.outlineWidth+(document.elementFromPoint(r.x+r.width/2,r.y+r.height/2)&&!e.contains(document.elementFromPoint(r.x+r.width/2,r.y+r.height/2))?' COVERED':'')+']'})()")) }
  say("  tab order: %s", paste(walk, collapse = " > "))
  stopd(d)
})

# Label-free: FragPipe with a contaminant; MaxQuant with two organisms: Escape, then confirm with the filter
run("fragpipe", {
  d <- open_app("aud-fp", "proteomics")
  t <- utils::read.delim(fx("prot_lfq_fragpipe", "combined_protein.tsv"), check.names = FALSE)
  t[1, "Protein"] <- "contam_sp|P00001|SYN1_HUMAN"; f <- file.path(tempdir(), "combined_protein.tsv"); utils::write.table(t, f, sep = "\t", quote = FALSE, row.names = FALSE)
  put(d, f, fx("prot_lfq_fragpipe", "proteins.fasta")); state(d, "FragPipe ready"); shot(d, "fp-1-ready", "[id$=format_specific_options]")
  say("  options: %s", txt(d, "[id$=format_specific_options]"))
  press(d, pid("process_data")); state(d, "FragPipe done (400 rows in, 1 contaminant)"); shot(d, "fp-2-done", ".omic-card table"); stopd(d)
})
run("maxquant-mixed", {
  d <- open_app("aud-mq", "proteomics")
  l <- readLines(fx("prot_lfq_maxquant", "proteins.fasta")); h <- grep("^>", l); h <- h[seq(1, length(h), 2)]
  l[h] <- sub("OS=Homo sapiens OX=9606", "OS=Mus musculus OX=10090", l[h]); f <- file.path(tempdir(), "two.fasta"); writeLines(l, f)
  put(d, fx("prot_lfq_maxquant", "proteinGroups.txt"), f)
  e2e_set_input_and_idle(d, pid("mixed_species_fasta"), TRUE, timeout = 60000L); state(d, "MaxQuant mixed ready")
  press(d, pid("process_data")); state(d, "organism window open"); d$get_screenshot(file.path(out, "mq-1-window.png"), selector = "viewport")
  s <- d$get_chromote_session()
  js(d, "(function(){var i=document.querySelector('#shiny-modal input[type=search]');i.focus();i.value='mus';i.dispatchEvent(new Event('input',{bubbles:true}))})()"); Sys.sleep(1)
  s$Input$dispatchKeyEvent(type = "rawKeyDown", key = "Escape", code = "Escape", windowsVirtualKeyCode = 27); s$Input$dispatchKeyEvent(type = "keyUp", key = "Escape", code = "Escape", windowsVirtualKeyCode = 27)
  idle(d); say("  window still open after Escape in the search box: %s", js(d, "!!document.getElementById('shiny-modal')")); state(d, "after Escape in the window's search box"); shot(d, "mq-2-after-escape")
  if (!isTRUE(js(d, "!!document.getElementById('shiny-modal')"))) press(d, pid("process_data"))
  e2e_set_input(d, pid("filter_to_organism"), TRUE); idle(d); press(d, pid("confirm_organism")); state(d, "MaxQuant done, one organism kept"); shot(d, "mq-3-done", ".omic-card table"); stopd(d)
})
run("limpa", {
  d <- open_app("aud-li", "proteomics"); e2e_set_input_and_idle(d, pid("dia_route"), "DIA_LIMPA", timeout = 60000L)
  put(d, fx("prot_dia_limpa", "report.tsv"), fx("prot_dia_limpa", "proteins.fasta")); state(d, "limpa ready"); shot(d, "li-1-ready", "[id$=dia_route_panel]")
  press(d, pid("process_data")); state(d, "limpa done"); shot(d, "li-2-done", "[id$=dia_route_panel]"); stopd(d)
})
run("metab", {
  d <- open_app("aud-me", "metabolomics"); lane <- read_e2e_manifest()$metab_combined; id <- function(x) e2e_input_id("metabolomics", "import", x)
  shot(d, "me-0-not-ready"); e2e_upload_lane_inputs(d, lane); idle(d); state(d, "metabolites ready"); shot(d, "me-1-ready", "[id$=is_matches]"); say("  pattern box: %s", txt(d, "[id$=is_matches]"))
  press(d, id("process_import"), "me"); state(d, "metabolites done"); shot(d, "me-2-done", ".omic-card table")
  t <- utils::read.delim(file.path("..", "testdata", "e2e", lane$fixture_dir, lane$assay2_file), check.names = FALSE); i <- grep("^WT_1$", names(t)); say("  second file columns: %s", paste(names(t), collapse = ",")); names(t)[i] <- "WTX_1"
  f <- file.path(tempdir(), "second.tsv"); utils::write.table(t, f, sep = "\t", quote = FALSE, row.names = FALSE); e2e_upload_file(d, id("assay2_file_std"), f); idle(d)
  state(d, "metabolites: second file with another sample name, after an import"); shot(d, "me-3-mismatch", "[id$=validation_summary]"); say("  button off: %s", disabled(d, id("process_import")))
  if (!disabled(d, id("process_import"))) press(d, id("process_import")); if (isTRUE(js(d, "!!document.querySelector('[id$=reimport_confirm]')"))) press(d, js(d, "document.querySelector('[id$=reimport_confirm]').id"))
  state(d, "metabolites: pressed"); shot(d, "me-4-refused"); stopd(d)
})
run("rna", {
  d <- open_app("aud-rna", "transcriptomics"); id <- function(x) e2e_input_id("transcriptomics", "import", x)
  shot(d, "rna-0-not-ready"); t <- utils::read.delim(fx("trx_screen", "counts.tsv"), check.names = FALSE); b <- t; b[[4]] <- b[[4]] + 0.5
  f <- file.path(tempdir(), "tpm.tsv"); utils::write.table(b, f, sep = "\t", quote = FALSE, row.names = FALSE); e2e_upload_file(d, id("assay1_file_std"), f); idle(d)
  state(d, "RNA fractional counts chosen"); shot(d, "rna-1-fractional", "[id$=validation_summary]"); say("  button off: %s", disabled(d, id("process_import")))
  if (!disabled(d, id("process_import"))) press(d, id("process_import")); state(d, "RNA fractional pressed"); shot(d, "rna-2-refused")
  e2e_upload_file(d, id("assay1_file_std"), fx("trx_screen", "counts.tsv")); idle(d); state(d, "RNA right file after the refusal"); shot(d, "rna-3-ready")
  press(d, id("process_import")); state(d, "RNA done"); shot(d, "rna-4-done", ".omic-card table")
  say("  sums: %s", sprintf("%.1f %% zero", 100 * mean(as.matrix(t[-(1:2)]) == 0))); stopd(d)
})
run("restored", {
  bus <- shiny::reactiveValues(tab_status = list(setup_import = "complete", design_matrix = "pending"),
    processing_log = list(setup_import = list(detected_format = "diann", data_type = "peptide", n_rows = 4000, n_runs = 10,
      n_proteins = 400, search_file = "first.tsv", organism = "Homo sapiens", taxon_id = 9606)),
    data_tbl = data.frame(Run = "a"), data_format = "diann", data_type = "peptide")
  shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = bus,
    experiment_paths = list(source_dir = tempdir()), config = omicGuiConfig("proteomics")), {
    session$setInputs(format_override = "auto", taxon_id = 9606, mixed_species_fasta = FALSE, dia_route = "DIA")
    session$flushReact()
    see <- function(tag) for (o in c("card_head", "data_summary", "import_status")) say("%s, %s: %s", tag, o,
      gsub("<[^>]*>|[[:space:]]+", " ", paste(tryCatch(output[[o]]$html, error = function(e) "(empty)"), collapse = " ")))
    see("before the checkpoint")
    bus$data_tbl <- data.frame(Run = c("x", "y")); bus$native_session_restored <- Sys.time(); session$flushReact()
    see("after another project's table was opened")
  })
})
})
eval(body_code, env)

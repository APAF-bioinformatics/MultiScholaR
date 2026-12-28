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
mid <- function(x) e2e_input_id("metabolomics", "import", x)
ID <- mid("metabolite_id_col_custom")
set.seed(1229); n <- 500000L
big <- function(name) { f <- file.path(tempdir(), name); if (!file.exists(f)) { x <- data.frame(LabelA = paste0("a", seq_len(n)), LabelB = paste0("b", seq_len(n)))
  for (k in 1:16) x[[paste0("S", k)]] <- round(runif(n, 1e3, 1e6), 1); data.table::fwrite(x, f, sep = "\t") }; f }
hook <- function(d) d$run_js(sprintf(paste0("window.__m=[];window.__t0=performance.now();var log=function(x){window.__m.push(Math.round(performance.now()-window.__t0)+' '+x)};",
  "$(document).on('shiny:inputchanged',function(e){if(/id_col|vendor_format|assay1_file_std/.test(e.name))log('sent '+e.name.replace(/.*import-/,'')+' '+JSON.stringify(e.value).slice(0,80))});",
  "var last='';setInterval(function(){var s=document.getElementById('%s');var z=s&&s.selectize;var b=document.getElementById('%s');var w=document.querySelector('[data-omic-why=\"%s\"]');",
  "var t='shown='+(z?z.getValue():'?')+' options='+(z?Object.keys(z.options).length:'?')+' locked='+(z?z.isLocked||z.isDisabled:'?')+' reading='+!!document.querySelector('.omics-reading')+' busy='+document.documentElement.classList.contains('shiny-busy')+' off='+(b&&b.disabled)+' why='+(w?w.textContent.trim():'')+' next='+[...document.querySelectorAll('.omic-next')].filter(e=>e.getClientRects().length).map(e=>e.innerText.trim()).join('/');",
  "if(t!==last){last=t;log(t)}},30);"), ID, mid("process_import"), mid("process_import")))
mouse <- function(d, x, y) for (t in c("mouseMoved", "mousePressed", "mouseReleased")) d$get_chromote_session()$Input$dispatchMouseEvent(type = t, x = x, y = y, button = if (t == "mouseMoved") "none" else "left", clickCount = if (t == "mouseMoved") 0 else 1)
at <- function(d, code) js(d, sprintf("(function(){var e=%s; if(!e||!e.getClientRects().length) return null; e.scrollIntoView({block:'center'}); var r=e.getBoundingClientRect(); return [r.left+r.width/2,r.top+r.height/2]})()", code))
pick <- function(d, value) {
  js(d, sprintf("log('person opens the list for %s')", value))
  p <- at(d, sprintf("document.getElementById('%s').selectize.$control[0]", ID)); if (is.null(p)) return(say("  list not visible"))
  mouse(d, p[[1]], p[[2]])
  o <- at(d, sprintf("document.getElementById('%s').selectize.$dropdown[0].querySelector('[data-value=\"%s\"]')", ID, value))
  if (is.null(o)) { js(d, "log('option not in the open list')"); return(say("  option %s not in the list", value)) }
  mouse(d, o[[1]], o[[2]]); js(d, sprintf("log('person clicked %s; list now shows '+document.getElementById('%s').value)", value, ID))
}
ending <- function(d, tag) { idle(d, 6); say("## %s\n%s\n  FINAL list=%s button off=%s alerts=%s notices=%s", tag, js(d, "window.__m.join('\\n')"), js(d, sprintf("document.getElementById('%s').value", ID)), disabled(d, mid("process_import")), substr(txt(d, ".tab-pane.active .alert"), 1, 300), txt(d, ".shiny-notification")); shot(d, gsub("[^a-z0-9]+", "-", tolower(substr(tag, 1, 12)))) }
reading <- function(d) e2e_wait_for_js(d, "!!document.querySelector('.omics-reading')", timeout = 120000L)
fmt <- function(d, v) d$run_js(sprintf("document.getElementById('%s').selectize ? document.getElementById('%s').selectize.setValue('%s') : $('#%s').val('%s').trigger('change')", mid("vendor_format"), mid("vendor_format"), v, mid("vendor_format"), v))
run("A", { d <- open_app("lsta", "metabolomics"); hook(d); e2e_set_input(d, mid("vendor_format"), "custom"); idle(d); e2e_upload_file(d, mid("assay1_file_std"), big("one.tsv")); idle(d); pick(d, "LabelA"); ending(d, "a control: chosen after the read")
  hook(d); e2e_upload_file(d, mid("assay1_file_std"), big("two.tsv"), wait = FALSE); reading(d); pick(d, "LabelB"); ending(d, "b second file: LabelB clicked while it is read"); stopd(d) })
for (i in 1:2) run("C", { d <- open_app(paste0("lstc", i), "metabolomics"); e2e_upload_file(d, mid("assay1_file_std"), big("one.tsv")); idle(d); hook(d)
  fmt(d, "custom"); Sys.sleep(0.6); pick(d, "LabelB"); ending(d, paste0("c", i, " format set to custom, column clicked at once")); stopd(d) })
run("E", { d <- open_app("lste", "metabolomics"); e2e_upload_file(d, mid("assay1_file_std"), big("one.tsv")); idle(d); hook(d)
  fmt(d, "custom"); pick(d, "LabelB"); ending(d, "e as c, without any pause after the format"); 
  hook(d); writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad <- file.path(tempdir(), "unreadable.tsv")); e2e_upload_file(d, mid("assay1_file_std"), bad); ending(d, "f unreadable file: list open again and empty")
  hook(d); e2e_upload_file(d, mid("assay1_file_std"), big("one.tsv")); idle(d); pick(d, "LabelB"); ending(d, "g good file after it, then chosen"); stopd(d) })
run("H", { d <- open_app("lsth", "metabolomics")
  tab <- function(name, cols) { x <- as.data.frame(setNames(lapply(cols, function(c) paste0(c, "_", 1:40)), cols), check.names = FALSE); for (k in c("KO_1","KO_2","WT_1","WT_2")) x[[k]] <- round(runif(40, 1e3, 1e6), 1); f <- file.path(tempdir(), name); write.table(x, f, sep = "\t", row.names = FALSE, quote = FALSE); f }
  up <- function(f) { hook(d); e2e_upload_file(d, mid("assay1_file_std"), f); idle(d) }
  auto <- function(t) say("## %s\n%s\n  recognised list=%s notices=%s", t, js(d, "window.__m.filter(x=>x.indexOf('sent')>=0).join('\\n')"), js(d, sprintf("document.getElementById('%s').value", mid("metabolite_id_col"))), txt(d, ".shiny-notification"))
  one <- tab("one.tsv", c("Alignment ID", "Metabolite name")); two <- tab("two.tsv", c("Code", "Remark"))
  up(one); auto("h1 known file, nobody chose"); up(two); auto("h2 unknown file"); fmt(d, "custom"); idle(d); auto("h3 only the format changed"); fmt(d, "msdial"); idle(d); up(one); auto("h4 known file again")
  js(d, sprintf("document.getElementById('%s').selectize.setValue('Metabolite name')", mid("metabolite_id_col"))); idle(d); up(tab("three.tsv", c("Alignment ID", "Metabolite name"))); auto("h5 chosen by hand, next file has it"); up(two); auto("h6 chosen by hand, next file lacks it"); shot(d, "h6"); stopd(d) })
run("D", { d <- open_app("lstd", "metabolomics"); e2e_set_input(d, mid("vendor_format"), "custom"); idle(d); hook(d); e2e_upload_file(d, mid("assay1_file_std"), big("one.tsv"), wait = FALSE); reading(d); pick(d, "LabelB"); shot(d, "d-while-reading"); ending(d, "d first file: list opened while it is read"); stopd(d) })
})
eval(body_code, env)

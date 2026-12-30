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
xl <- function(f) normalizePath(file.path("audit-xl", f))
wide <- function(rows, cols, ext) { f <- file.path(tempdir(), sprintf("rna_%dx%d.%s", rows, cols, ext)); set.seed(1); m <- as.data.frame(matrix(as.numeric(rnbinom(rows * cols, mu = 300, size = 1)), rows)); names(m) <- sprintf("S%03d", seq_len(cols)); m <- cbind(GeneID = sprintf("ENSG%011d", seq_len(rows)), m)
  if (ext == "xlsx") writexl::write_xlsx(m, f) else data.table::fwrite(m, f, sep = "\t"); f }
child <- function(f, limit = "") { x <- suppressWarnings(system2("bash", c("-c", shQuote(sprintf("%s Rscript audit-mem.R %s; echo \"exit $?\"", if (nzchar(limit)) paste("ulimit -v", limit, ";") else "", f))), stdout = TRUE, stderr = TRUE)); say("  [%s] %s", if (nzchar(limit)) paste(round(as.numeric(limit) / 1048576), "GiB allowed") else "no limit", paste(utils::tail(x, 4), collapse = " / ")) }
run("size", { say("## size: 1, 1.4, 3 and 6 million cells")
  for (s in list(c(5000, 200), c(60000, 24), c(20000, 150), c(60000, 100))) { f <- wide(s[1], s[2], "xlsx"); say("  file %s: %.0f MB", basename(f), file.size(f) / 1e6); child(f) }
  child(wide(60000, 100, "tsv")); big <- file.path(tempdir(), "rna_60000x100.xlsx"); for (l in c(3, 4, 6)) child(big, format(l * 1048576, scientific = FALSE)) })
run("bad files", { d <- open_app("xlbad", "transcriptomics"); tid <- function(x) e2e_input_id("transcriptomics", "import", x)
  for (f in c("cut.xlsx", "protected.xlsx", "badxml.xlsx", "t.parquet", "genedate.xlsx", "notes1.xlsx", "counts.xlsx")) { say("## page after %s", f); try(e2e_upload_file(d, tid("assay1_file_std"), xl(f))); idle(d); say("  page alive: %s", js(d, "!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())")); say("  alerts: %s", txt(d, ".tab-pane.active .alert")); say("  button off: %s", disabled(d, tid("process_import"))) }
  shot(d, "good-after-bad"); stopd(d) })
for (omic in c("metabolomics", "transcriptomics")) run(omic, { say("## journey %s", omic)
  family <- .uxe_family(omic); t <- utils::read.delim(family$seed, check.names = FALSE, sep = if (grepl("[.]csv$", family$seed)) "," else "\t"); book <- file.path(tempdir(), paste0(omic, "_table.xlsx")); openxlsx::write.xlsx(list(Peaks = t, Notes = data.frame(note = "made up")), book)
  label <- paste0("XLA-", omic); app <- .uxe_window(omic, label); steps <- environment(family$analyse); first <- steps$import; steps$import <- function(app, file = NULL) first(app, book)
  family$analyse(app); say("  import_sources: %s", paste(list.files(file.path(app$source_dir, "import_sources")), collapse = " "))
  .uxe_wait_for_file(file.path(app$source_dir, "filtered_session_latest.json")); Sys.sleep(8); e2e_wait_for_idle(app$driver, timeout = 600000L)
  s <- file.path(app$root, "xlsx_session.msdia.tar"); arch <- list.files(app$source_dir, "[.]msdia[.]tar$", full.names = TRUE); say("  exported archives: %d", length(arch)); file.copy(arch[1], s); stopd(app$driver)
  d <- e2e_new_app_driver(case_id = paste0(label, "-2"), launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); app$driver <- d; assign("driver", d, environment(app$tab))
  e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(d, omic, timeout = 60000L); e2e_complete_project_setup(d, label, app$root, timeout = 60000L); e2e_click_testid(d, "btn-reuse-project", timeout = 60000L); Sys.sleep(6); e2e_wait_for_idle(d, timeout = 600000L)
  say("  reopened, notices: %s", txt(d, ".shiny-notification")); said <- app$load(s); say("  loaded, page said: %s", paste(gsub("\\s+", " ", said), collapse = " | ")); say("  import page after loading: %s", { app$tab("import"); txt(d, ".tab-pane.active .alert") })
  p <- dirname(dirname(app$source_dir)); st <- list.files(p, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE); st <- st[basename(dirname(st)) == ".workflow-entities" & !grepl("/.workflow-export/", st, fixed = TRUE)]
  shot(d, paste0("loaded-", omic)); stopd(d); Sys.sleep(5)
  for (x in st) { id <- readSavedStoreIdentity(x); m <- newWorkflowStateOwner(newWorkflowEntityStore(dirname(dirname(x)), id$project_id, id$workflow_id), reopen = TRUE); j <- tempfile(fileext = ".json"); writeWorkflowAnalysisRecord(m, j); closeWorkflowStateOwner(m); say("  record inputs: %s", paste(vapply(jsonlite::read_json(j)$inputs, function(i) paste(i$role, i$basename), ""), collapse = " | ")) } })
})
eval(body_code, env)

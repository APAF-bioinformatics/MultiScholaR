# Throwaway audit script, made-up data only. Rscript tests/audit-imom/run.R <part> <label>
a <- commandArgs(TRUE); part <- a[[1]]; label <- a[[2]]
dir.create("audit-out", showWarnings = FALSE); out <- normalizePath("audit-out")
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(tempdir(), "failure-artifacts"))
package <- normalizePath("."); chooser <- part == "chooser"
suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R")) sys.source(file.path("tests", "testthat", file), envir = h)
h$e2e_launch_spec <- function(launch_surface = "run_app") {
  launch <- function() {
    setwd(app_root); options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    if (chooser) { ns <- asNamespace("MultiScholaR"); unlockBinding("omicImportUsesShinyFiles", ns)
      assign("omicImportUsesShinyFiles", function() TRUE, envir = ns) }
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(list(app_root = package, chooser = chooser), parent = globalenv()); launch
}
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), ..., "\n", sep = ""); flush(stdout()) }
runs <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")
files <- file.path(tempdir(), "made-up"); dir.create(files); files <- normalizePath(files)
tab <- function(samples = runs, id = "Alignment ID", n = 30L, counts = FALSE, seed = 11, name = "Name") {
  set.seed(seed); x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, name))
  for (s in samples) x[[s]] <- if (counts) stats::rpois(n, 200) else round(2^stats::rnorm(n, 18, 1), 1); x }
wr <- function(x, name, sep = "\t", dec = ".", quote = FALSE) { p <- file.path(files, name); utils::write.table(x, p, sep = sep, dec = dec, row.names = FALSE, quote = quote); p }
run_omic <- function(omic, code) {
  prefix <- switch(omic, metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx")
  root <- file.path(tempdir(), paste0(omic, sample(1e6, 1))); dir.create(root); root <- normalizePath(root)
  d <- h$e2e_new_app_driver(case_id = omic, launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L)
  on.exit(try(d$stop(), silent = TRUE))
  h$e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L); h$e2e_select_omics(d, omic, timeout = 60000L)
  h$e2e_complete_project_setup(d, paste0("fx_", prefix), root, timeout = 60000L)
  h$e2e_wait_for_selector(d, paste0(prefix, "-tab-import"), timeout = 120000L)
  base <- h$e2e_project_base_dir(root, paste0("fx_", prefix))
  id <- function(i) h$e2e_input_id(omic, "import", i)
  idle <- function(s = 1) { try(d$wait_for_idle(duration = 500, timeout = 15000), silent = TRUE); Sys.sleep(s) }
  js <- function(code) tryCatch(d$get_js(code, timeout = 20000), error = function(e) paste("JS ERROR", substr(conditionMessage(e), 1, 200)))
  txt <- function(i) js(sprintf("(function(){var e=document.getElementById('%s');return e?e.innerText.replace(/\\s+/g,' ').trim():'(absent)';})()", id(i)))
  ticks <- function() js(sprintf("Array.from(document.querySelectorAll('#%s input')).map(function(e){return (e.checked?'[x]':'[ ]')+e.value;}).join(' ')", id("sample_tick")))
  see <- function(what) { idle(); say("=== ", omic, " | ", what)
    for (i in c("read_error", "format_detection_status", "sample_count", "validation_summary", "import_status")) say("  [", i, "] ", substr(txt(i), 1, 700))
    if (label == "base") say("  [sample box] ", txt("sample_columns_display")) else { say("  [ticks] ", ticks()); say("  [box] ", substr(sub(".*Not used", "Not used", txt("sample_columns_display")), 1, 500)) }
    say("  [process disabled] ", js(sprintf("document.getElementById('%s').disabled", id("process_import"))), " [second name] ",
      js(sprintf("(function(){var e=document.getElementById('%s');return e?e.value:'';})()", id("assay2_name"))),
      " [notices] ", js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' || ')")) }
  shot <- function(n) try(d$get_screenshot(file.path(out, paste0(label, "_", omic, "_", n, ".png")), selector = "body"), silent = TRUE)
  upload <- function(path, slot = "assay1") { h$e2e_upload_file(d, id(paste0(slot, "_file_std")), path); idle() }
  clear_notes <- function() js("(function(){document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();});return 1;})()")
  process <- function() { clear_notes(); js(sprintf("(function(){document.getElementById('%s').click();return 1;})()", id("process_import"))); idle(2) }
  disk <- function(what) { fs <- list.files(base, recursive = TRUE, full.names = TRUE); fs <- fs[grepl("(data_cln_.*\\.tab|column_mapping\\.json|assay_manifest\\.txt|import_summary[^/]*|import_sources/[^/]*)$", fs)]
    say("  DISK ", what); for (f in fs) { l <- readLines(f, warn = FALSE); say("    HASH ", what, " ", basename(f), " ", unname(tools::md5sum(f)), " lines ", length(l)); if (grepl("data_cln|import_sources", f)) say("       ", substr(paste(utils::head(l, 2), collapse = " // "), 1, 400)) }
    unlink(fs[grepl("import_sources|data_cln", fs)]) }
  code(list(d = d, upload = upload, process = process, see = see, disk = disk, id = id, js = js, idle = idle, base = base, shot = shot, ticks = ticks,
    untick = function(name) { js(sprintf("(function(){var e=document.querySelector('#%s input[value=\"%s\"]');if(e){e.click();}return !!e;})()", id("sample_tick"), name)); idle() },
    click = function(i) { js(sprintf("(function(){document.getElementById('%s').click();return 1;})()", id(i))); idle() },
    set = function(i, v) { js(sprintf("(function(){var e=$('#%s');if(e[0].selectize){e[0].selectize.setValue('%s');}else{e.val('%s').trigger('change');}return 1;})()", id(i), v, v)); idle(1.5) },
    raw = function(i, json, event = FALSE) { js(sprintf("(function(){Shiny.setInputValue('%s', %s%s);return 1;})()", id(i), json, if (event) ", {priority:'event'}" else "")); idle(2) }))
}
step <- function(what, code) tryCatch(code, error = function(e) say("STEP FAILED ", what, ": ", substr(conditionMessage(e), 1, 800)))

if (part == "good") {
  mz <- tab(); mz$`Average Mz` <- 200 + seq_len(30); mz$`Average Rt(min)` <- 1.5
  ls <- tab(id = "LipidName", name = "LipidClass"); ls$CalcMz <- 700.5; zero <- tab(); zero$KO_1[3] <- 0; zero$WT_2[4] <- NA
  safe <- tab(c("KO 1", "KO-2", "WT 1", "WT-2"))
  for (omic in c("metabolomics", "lipidomics")) step(omic, run_omic(omic, function(x) {
    set <- list(tsv = wr(mz, "ms.tsv"), csv = wr(mz, "ms.csv", ","), quoted = wr(mz, "msq.csv", ",", quote = TRUE), gaps = wr(zero, "zero.tsv"), names = wr(safe, "safe.tsv"), lipidsearch = wr(ls, "ls.csv", ","), generic = wr(tab(id = "Feature"), "generic.tsv"))
    for (n in names(set)) { x$upload(set[[n]]); if (n %in% c("tsv", "generic")) x$see(n); x$process(); x$see(paste(n, "imported")); x$disk(paste(omic, n)) }
    x$upload(set$tsv); x$upload(wr(tab(seed = 5), "neg.tsv"), "assay2"); x$set("assay2_name", "LCMS_Neg"); x$see("two files"); x$process(); x$see("two imported"); x$disk(paste(omic, "two"))
  }))
  step("trx", run_omic("transcriptomics", function(x) {
    t1 <- tab(id = "GeneID", counts = TRUE, name = "GeneName"); t2 <- tab(id = "GeneID", counts = TRUE, name = "Symbol"); t3 <- tab(id = "gene_id", counts = TRUE, name = "gene_name"); t4 <- t1; t4$GeneID <- 7000 + 1:30
    set <- list(genename = wr(t1, "t1.tsv"), symbol = wr(t2, "t2.csv", ","), lower = wr(t3, "t3.txt"), numeric_id = wr(t4, "t4.tsv"), quoted = wr(t1, "t5.csv", ",", quote = TRUE))
    t6 <- tab(id = "GeneID", counts = TRUE); t6$Name <- 7000 + 1:30; names(t6)[2] <- "EntrezID"; set$entrez <- wr(t6, "t6.tsv"); set$space <- wr(t1, "t7.txt", " ", quote = TRUE)
    for (n in names(set)) { x$upload(set[[n]]); if (n %in% c("entrez", "space")) { x$see(n); x$shot(n) }; x$process(); x$see(paste(n, "imported")); x$disk(paste("trx", n)) }
  }))
}
if (part == "state") {
  step("trx", run_omic("transcriptomics", function(x) {
    t <- tab(c(runs, "Group_mean"), "GeneID", counts = TRUE, name = "GeneName"); p <- wr(t, "means.tsv"); q <- wr(t, "means_copy.tsv")
    x$upload(p); x$untick("Group_mean"); x$see("unticked"); x$upload(p); x$see("same file chosen again"); x$shot("same_again"); x$process(); x$see("processed"); x$disk("same-again")
    x$upload(wr(tab(runs, "GeneID", counts = TRUE, name = "GeneName"), "other.tsv")); x$upload(p); x$untick("Group_mean"); x$upload(q); x$see("identical copy under another name"); x$process(); x$disk("copy")
    e <- file.path(files, "empty.tsv"); file.create(e); x$upload(e); x$see("empty"); x$upload(p); x$see("good after empty")
  }))
  step("metab", run_omic("metabolomics", function(x) {
    t <- tab(c(runs, "Group_mean")); p <- wr(t, "means.tsv")
    x$upload(p); x$untick("Group_mean"); x$upload(p); x$see("same file chosen again"); x$process(); x$disk("metab same-again")
    s <- tab(c("Reference_1", "Reference_2", "Refill_1", "RT", "KO_1", "KO_2")); x$upload(wr(s, "reference.tsv")); x$see("samples named like annotation"); x$shot("reference")
    x$set("vendor_format", "custom"); x$set("metabolite_id_col_custom", "Alignment ID"); x$set("annotation_col_custom", "Name"); x$set("sample_cols_pattern", "^(Ref|RT|KO)"); x$see("added back by pattern"); x$process(); x$see("done"); x$disk("reference pattern")
    x$set("vendor_format", "msdial")
    f <- file.path(files, "decimal.csv"); m <- tab(runs, n = 8); m$Version <- "1.5"; z <- m; for (r in runs) z[[r]] <- sub(".", ",", format(m[[r]], trim = TRUE, digits = 12), fixed = TRUE)
    utils::write.table(z, f, sep = ";", row.names = FALSE, quote = FALSE); x$upload(f); x$see("semicolon, decimal comma, one text column with a dot"); x$shot("decimal"); x$process(); x$see("done"); x$disk("decimal")
    say("   true KO_1: ", paste(m$KO_1[1:4], collapse = " "))
    z$Version <- NULL; f <- file.path(files, "decimal_tab.txt"); utils::write.table(z, f, sep = "\t", row.names = FALSE, quote = FALSE); x$upload(f); x$see("tab, decimal comma (Excel's Text (Tab delimited) in such a country)"); x$process(); x$see("done"); x$disk("decimal tab")
    x$upload(p); x$set("assay2_name", "LCMS_Neg"); x$see("second name without a file"); x$process(); x$see("after Process")
    x$set("assay2_name", ""); x$upload(p, "assay2"); x$see("second file, name filled"); x$set("assay2_name", "LCMS_Pos"); x$see("both named LCMS_Pos"); x$process(); x$see("after Process"); x$disk("same names")
    if (label != "base") { x$click("remove_assay2"); x$see("removed"); x$upload(p, "assay2"); x$see("same second file chosen again after removal") }
  }))
}
if (part == "chooser") {
  for (omic in "metabolomics") step(omic, run_omic(omic, function(x) {
    type <- function(slot, path) x$raw(paste0(slot, "_typed"), jsonlite::toJSON(path, auto_unbox = TRUE), TRUE)
    parts <- function(path) strsplit(sub("^/", "", path), "/")[[1]]
    volumes <- shinyFiles::getVolumes()(); root <- names(volumes)[volumes == "/"][[1]]
    browse <- function(slot, path) x$raw(paste0(slot, "_file"), sprintf('{"files":{"0":%s},"root":"%s"}', jsonlite::toJSON(c("", parts(path))), root))
    first <- function(p) utils::read.delim(p, check.names = FALSE)$KO_1[1:2]
    one <- wr(tab(), "one.tsv"); say("  file one, version 1: ", paste(first(one), collapse = " ")); type("assay1", one); x$see("first file (desktop window)")
    wr(tab(runs, seed = 99), "one.tsv"); say("  file one, version 2: ", paste(first(one), collapse = " ")); type("assay1", one); x$see("corrected on disk under the same name, chosen again")
    x$process(); x$see("processed"); x$disk("first edited in place")
    brw <- wr(tab(c(runs, "Extra")), "brw.tsv"); browse("assay1", brw); x$see("Browse: another first file"); wr(tab(runs), "brw.tsv"); browse("assay1", brw); x$see("Browse: same file after the column was deleted on disk")
    type("assay1", one)
    two <- wr(tab(runs, seed = 6), "two.tsv"); browse("assay2", two); x$see("Browse: second file")
    if (label != "base") { x$click("remove_assay2"); x$see("removed"); browse("assay2", two); x$see("same second file chosen again with Browse after removal"); x$shot("after_removal"); type("assay2", two); x$see("same, desktop window") }
    bad <- file.path(files, "bad.txt"); set.seed(1); writeBin(as.raw(sample(0:255, 5000, TRUE)), bad); browse("assay1", bad); x$see("unreadable first file with Browse"); x$process(); x$disk("after unreadable")
    wr(tab(), "bad.txt"); browse("assay1", bad); x$see("same name saved again as text, Browse"); x$shot("bad_again"); type("assay1", bad); x$see("same, desktop window")
  }))
}
if (part == "names") {
  val <- function(x, i) x$js(sprintf("JSON.stringify([$('#%s').val(), Shiny.shinyapp.$inputValues['%s'], Array.from(document.getElementById('%s').options).map(function(o){return o.value;}), document.getElementById('%s').selectize ? Object.keys(document.getElementById('%s').selectize.options) : 'plain'])", x$id(i), x$id(i), x$id(i), x$id(i), x$id(i)))
  quick <- function(x) { x$js("(function(){document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();});return 1;})()"); Sys.sleep(1)
    x$js(sprintf("(function(){window.__n='';window.__t=setInterval(function(){document.querySelectorAll('.shiny-notification').forEach(function(e){if(window.__n.indexOf(e.innerText)<0){window.__n+=' || '+e.innerText;}});},100);document.getElementById('%s').click();return 1;})()", x$id("process_import"))); Sys.sleep(8); say("  [all notices after Process] ", x$js("window.__n")) }
  setv <- function(x, i, v) tryCatch(h$e2e_set_input_and_idle(x$d, x$id(i), v, timeout = 20000L), error = function(e) say("set failed ", i, " ", substr(conditionMessage(e), 1, 200)))
  step("trx", run_omic("transcriptomics", function(x) {
    named <- wr(tab(id = "GeneID", counts = TRUE, name = "GeneName"), "named.tsv"); t <- tab(id = "GeneID", counts = TRUE); t$Name <- NULL; plain <- wr(t, "plain.tsv")
    x$upload(named); x$see("with names"); say("  [name choice] ", val(x, "annotation_col")); quick(x); x$see("imported"); x$disk("named")
    x$upload(plain); x$see("then without names"); say("  [name choice] ", val(x, "annotation_col")); x$shot("plain_after_named"); quick(x); x$see("processed"); x$disk("plain after named")
    setv(x, "annotation_col", ""); x$see("(None) chosen by hand"); say("  [name choice] ", val(x, "annotation_col")); quick(x); x$see("processed 2"); x$disk("plain after (None)")
    setv(x, "annotation_col", "KO_1"); x$see("a sample chosen as gene name"); setv(x, "annotation_col", ""); x$see("back to none"); quick(x); x$disk("back to none")
  }))
  step("metab", run_omic("metabolomics", function(x) {
    s <- tab(c("Reference_1", "Reference_2", "Refill_1", "RT", "KO_1", "KO_2")); t <- tab(); t$Name <- NULL
    x$upload(wr(tab(), "named.tsv")); say("  [name choice] ", val(x, "annotation_col")); x$upload(wr(t, "plain.tsv")); say("  [name choice] ", val(x, "annotation_col")); quick(x); x$see("table without names after one with names"); x$disk("metab plain")
    x$upload(wr(s, "reference.tsv")); setv(x, "vendor_format", "custom"); setv(x, "metabolite_id_col_custom", "Alignment ID"); setv(x, "annotation_col_custom", "Name"); setv(x, "sample_cols_pattern", "^(Ref|RT|KO)"); x$see("added back by pattern"); quick(x); x$see("done"); x$disk("reference pattern")
  }))
}
say("END")

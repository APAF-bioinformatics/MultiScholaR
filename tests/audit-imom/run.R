# Throwaway audit script, made-up data only. Rscript tests/audit-imom/run.R <part> <label>
a <- commandArgs(TRUE); part <- a[[1]]; label <- a[[2]]
dir.create("audit-out", showWarnings = FALSE); out <- normalizePath("audit-out")
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(tempdir(), "failure-artifacts"))
package <- normalizePath("."); chooser <- part %in% c("chooser", "gone")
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

quick2 <- function(x) { x$js("(function(){document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();});return 1;})()"); Sys.sleep(1)
  x$js(sprintf("(function(){window.__n='';clearInterval(window.__t);window.__t=setInterval(function(){document.querySelectorAll('.shiny-notification').forEach(function(e){if(window.__n.indexOf(e.innerText)<0){window.__n+=' || '+e.innerText;}});},100);document.getElementById('%s').click();return 1;})()", x$id("process_import"))); Sys.sleep(8); say("  [all notices after Process] ", x$js("window.__n")) }
setv2 <- function(x, i, v) tryCatch(h$e2e_set_input_and_idle(x$d, x$id(i), v, timeout = 20000L), error = function(e) say("set failed ", i, " ", substr(conditionMessage(e), 1, 200)))
tickx <- function(x, group, name) { x$js(sprintf("(function(){var e=document.querySelector('#%s input[value=\"%s\"]');if(e){e.click();}return !!e;})()", x$id(group), name)); x$idle() }
extra <- function(x) say("  [extra] ", x$js(sprintf("Array.from(document.querySelectorAll('#%s input')).map(function(e){return (e.checked?'[x]':'[ ]')+e.value;}).join(' ')", x$id("extra_tick"))), " [card] ", x$js(sprintf("(document.getElementById('%s')||{innerText:''}).innerText.replace(/\\s+/g,' ')", x$id("format_detection_status"))))
lines <- function(name, l) { p <- file.path(files, name); writeLines(l, p); p }
if (part == "again") {
  step("metab", run_omic("metabolomics", function(x) {
    s <- wr(tab(c("Reference_1", "Reference_2", "RT", "KO_1", "KO_2")), "reference.tsv")
    x$upload(s); x$see("reference samples left out"); extra(x); quick2(x); x$disk("without reference")
    tickx(x, "extra_tick", "Reference_1"); x$see("Reference_1 ticked"); extra(x); quick2(x); x$see("imported"); x$disk("with Reference_1")
    x$upload(s); x$see("same file again: tick forgotten"); extra(x); quick2(x); x$disk("again without reference")
    tickx(x, "extra_tick", "Reference_1"); x$upload(wr(tab(c("Reference_1", "RT", "KO_1")), "ref2.tsv")); extra(x); quick2(x); x$disk("other file with Reference_1")
    x$upload(wr(tab(), "clean.tsv")); extra(x); quick2(x); x$disk("clean after extra")
    x$untick("KO_1"); x$untick("KO_2"); extra(x); setv2(x, "vendor_format", "custom"); setv2(x, "metabolite_id_col_custom", "Alignment ID"); setv2(x, "annotation_col_custom", "Name"); x$see("unticked, then custom"); quick2(x); x$see("custom done"); x$disk("custom"); setv2(x, "vendor_format", "msdial")
    m <- tab(runs, n = 6); m$KO_1 <- c("1,234", "567", "890", "1,001", "2,002", "12"); for (r in runs[-1]) m[[r]] <- as.character(round(m[[r]]))
    m$Position <- c("9,12", "9", "11", "9", "9,12", "7"); x$upload(wr(m, "posn.txt")); x$see("English thousands, a Position column with 9,12"); x$shot("posn"); x$untick("Position"); x$see("Position unticked"); quick2(x); x$disk("posn")
    p <- wr(tab(), "pair1.tsv"); x$upload(p); x$upload(wr(m, "pair2.txt"), "assay2"); x$see("pair: second file with Position and 1,234"); x$shot("pair"); quick2(x); x$disk("pair")
    x$click("remove_assay2"); m$Position <- NULL; x$upload(wr(m, "thou.txt")); x$see("thousands refused"); quick2(x); x$disk("thou")
    m$KO_1 <- "100.5"; m$PubChem <- "5793,64689"; x$upload(wr(m, "cid.txt")); x$see("points plus PubChem list"); x$shot("cid")
  }))
  step("trx", run_omic("transcriptomics", function(x) {
    x$upload(lines("gid.tsv", c("gene_id\tKO_1\tKO_2\tWT_1", paste(1:6, c(5, 8, 4, 1, 3, 2), c(6, 9, 4, 1, 1, 1), 2, sep = "\t")))); x$see("gene_id 1..6"); extra(x); quick2(x); x$disk("gid")
    x$upload(lines("start.tsv", c("GeneID\tGeneName\tStart\tEnd\tS1", paste0("G", 1:5, "\tn", 1:5, "\t", 1:5, "\t", 6:10, "\t3")))); x$see("samples called Start and End"); extra(x); quick2(x); x$disk("start")
    x$upload(lines("nd.tsv", c("GeneID\tS1\tS2", "A\t1\t3", "B\tn.d.\t4", "C\t5\t6"))); x$see("text in a count column"); quick2(x); x$disk("nd")
    x$upload(lines("one.tsv", c("GeneID\tS1", "A\t1"))); x$see("one gene one sample")
    x$upload(wr(tab(id = "GeneID", counts = TRUE, name = "GeneName"), "ok.tsv")); x$see("good"); for (r in runs) x$untick(r); x$see("all unticked"); extra(x); quick2(x)
    x$upload(wr(tab(id = "GeneID", counts = TRUE, name = "GeneName"), "ok.tsv")); setv2(x, "lipid_id_col", "GeneName"); x$see("ID = GeneName"); setv2(x, "annotation_col", "KO_1"); x$see("name = KO_1"); x$untick("WT_1"); x$see("WT_1 unticked"); quick2(x); x$see("processed"); x$disk("choices")
  }))
}
if (part == "gone") { chooser <- TRUE
  step("metab", run_omic("metabolomics", function(x) {
    type <- function(slot, path) x$raw(paste0(slot, "_typed"), jsonlite::toJSON(path, auto_unbox = TRUE), TRUE)
    one <- wr(tab(), "one.tsv"); type("assay1", one); x$see("read"); wr(tab(runs, seed = 99), "one.tsv"); quick2(x); x$see("Process after an edit on disk"); x$disk("first press"); quick2(x); x$see("second press"); x$disk("second press")
    unlink(one); quick2(x); x$see("Process after the file was deleted")
  }))
}
if (part == "big") {
  big <- function(omic, n, k, id, nm) { set.seed(3); S <- sprintf("S%03d", seq_len(k)); x <- data.table::data.table(sprintf("F%06d", seq_len(n)), paste("Compound", seq_len(n))); data.table::setnames(x, c(id, nm))
    for (s in S) data.table::set(x, j = s, value = if (omic == "transcriptomics") stats::rpois(n, 200) else round(2^stats::rnorm(n, 18, 1), 1)); p <- file.path(files, paste0("big_", omic, "_", n, "_", k, ".tsv")); data.table::fwrite(x, p, sep = "\t"); p }
  ns <- asNamespace("MultiScholaR")
  for (omic in c("metabolomics", "transcriptomics")) for (size in list(c(22000, 500), c(5000, 500), c(200000, 50))) {
    id <- if (omic == "transcriptomics") "GeneID" else "Alignment ID"; nm <- if (omic == "transcriptomics") "GeneName" else "Name"
    p <- big(omic, size[1], size[2], id, nm); cfg <- ns$omicGuiConfig(omic); say("##### ", omic, " ", size[1], " x ", size[2], " MB ", round(file.size(p) / 1e6))
    pv <- NULL; for (i in 1:2) { gc(); t <- system.time(pv <- suppressWarnings(suppressMessages(if (label == "base") cfg$import$preview(p, import = cfg$import) else cfg$import$preview(p, import = cfg$import, format = "msdial"))))[[3]]; say("  preview ", round(t, 2), " s") }
    sc <- if (omic == "transcriptomics") sprintf("S%03d", seq_len(size[2])) else pv$import_result$sample_columns
    req <- list(assay1_name = "LCMS_Pos", assay1_data = pv$assay_data, assay1_file = p, assay2_file = NULL, assay2_name = "", vendor_format = if (omic == "transcriptomics") "trx_counts" else "msdial", detected_format = pv$detected_format, id_col = id, annotation_col = nm, sample_columns = sc, sanitize_names = TRUE, is_pattern = "", negative_handling = "missing", excluded_columns = character(), experiment_paths = list())
    for (i in 1:3) say("  validate ", round(system.time(cfg$import$validate_mapping(pv$assay_data, id, sc))[[3]], 2), " s; whole import check ", tryCatch(round(system.time(suppressWarnings(suppressMessages(cfg$import$process(req, cfg))))[[3]], 2), error = function(e) conditionMessage(e)), " s")
    rm(pv, req); gc()
  }
  options(shiny.maxRequestSize = 1e9)
  for (omic in c("metabolomics", "transcriptomics")) step(omic, run_omic(omic, function(x) {
    wait <- function(what, t0) { repeat { b <- x$js("document.documentElement.classList.contains('shiny-busy')"); Sys.sleep(.1); if (identical(b, FALSE)) { Sys.sleep(.4); if (identical(x$js("document.documentElement.classList.contains('shiny-busy')"), FALSE)) break }; if (as.numeric(Sys.time() - t0, units = "secs") > 280) { say("  gave up"); break } }; say("  TIME ", what, " ", round(as.numeric(Sys.time() - t0, units = "secs") - .5, 1), " s") }
    for (size in list(c(5000, 500), c(22000, 500))) { p <- big(omic, size[1], size[2], if (omic == "transcriptomics") "GeneID" else "Alignment ID", if (omic == "transcriptomics") "GeneName" else "Name")
      say("##### app ", omic, " ", size[1], " x ", size[2], " MB ", round(file.size(p) / 1e6)); t0 <- Sys.time(); try(do.call(x$d$upload_file, c(stats::setNames(list(p), x$id("assay1_file_std")), list(wait_ = FALSE)))); Sys.sleep(1); wait("upload to page ready", t0)
      say("  count: ", x$js(sprintf("(document.getElementById('%s')||{innerText:''}).innerText", x$id("sample_count"))))
      for (s in c("S001", "S002", "S003")) { t0 <- Sys.time(); x$js(sprintf("(function(){document.querySelector('#%s input[value=\"%s\"]').click();return 1;})()", x$id("sample_tick"), s)); wait(paste("one tick", s), t0) }
      t0 <- Sys.time(); for (i in 4:13) { x$js(sprintf("(function(){document.querySelector('#%s input[value=\"S%03d\"]').click();return 1;})()", x$id("sample_tick"), i)); Sys.sleep(.5) }; wait("ten ticks, half a second apart, until idle", t0)
      say("  count: ", x$js(sprintf("(document.getElementById('%s')||{innerText:''}).innerText", x$id("sample_count"))))
      t0 <- Sys.time(); x$js(sprintf("(function(){document.getElementById('%s').click();return 1;})()", x$id("process_import"))); Sys.sleep(1); wait("Process", t0); say("  EVENTS process ", z$js("window.__e.join(' ')")) }
    z$js("(function(){window.__e=[];window.__t0=performance.now();return 1;})()"); t0 <- Sys.time(); try(do.call(z$d$upload_file, c(stats::setNames(list(p), z$id("assay2_file_std")), list(wait_ = FALSE)))); Sys.sleep(1); wait("second file", t0); say("  EVENTS second ", z$js("window.__e.join(' ')"))
    x$see("end")
  }))
}
if (part == "prot") {
  ns <- asNamespace("MultiScholaR"); tx <- function(u) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(u), collapse = " ")))
  sets <- list(diann_ok = c("Protein.Group", "Stripped.Sequence", "Run", "Precursor.Normalised"), diann_norun = c("Protein.Group", "Stripped.Sequence", "Precursor.Id", "Q.Value", "PG.Q.Value"),
    spectronaut_ok = c("PG.ProteinGroups", "PG.Quantity", "R.FileName"), spectronaut_noq = c("PG.ProteinGroups", "R.FileName", "EG.PrecursorId", "PG.ProteinNames"),
    pd_ok = c("Accession", "Description", "Abundance: F1: 126, Sample"), pd_noab = c("Accession", "Description", "# Peptides", "Coverage [%]"),
    maxquant_ok = c("Majority protein IDs", "Protein IDs", "Gene names", "Intensity KO_1", "LFQ intensity KO_1"), maxquant_noint = c("Majority protein IDs", "Protein IDs", "Gene names", "Peptides"),
    maxquant_total_only = c("Majority protein IDs", "Protein IDs", "Gene names", "Intensity", "Peptides"), fragpipe_ok = c("Protein", "Protein ID", "Gene", "KO_1 Intensity", "KO_1 MaxLFQ Intensity"), fragpipe_noint = c("Protein", "Protein ID", "Gene", "KO_1 Spectral Count"), junk = c("a", "b"))
  for (n in names(sets)) step(n, { d <- ns$detectProteomicsFormat(sets[[n]], paste0(n, ".tsv")); f <- d$format; miss <- ns$protImportMissingColumns(sets[[n]], f); say(n, " -> ", f, " ", round(d$confidence, 2), " | ", tx(ns$buildProtImportFormatDetectionUi(f, d$confidence, missing = miss)), if (grepl("alert-success", paste(as.character(ns$buildProtImportFormatDetectionUi(f, d$confidence, missing = miss)), collapse = ""))) " GREEN" else " not green") })
}

if (part == "three") {
  vis <- function(x) say("  [warnings box] ", x$js(sprintf("(function(){var e=document.getElementById('%s'),p=document.getElementById('%s');if(!e||!p)return 'none';var a=e.querySelector('.alert-warning');if(!a)return 'no amber';var r=a.getBoundingClientRect(),q=p.getBoundingClientRect(),s=getComputedStyle(a);return 'amber '+(r.height>0&&s.visibility=='visible'&&s.display!='none'?'visible':'HIDDEN')+' colour '+s.backgroundColor+' bottom '+Math.round(r.bottom)+' Process top '+Math.round(q.top)+' | '+a.innerText.replace(/\\s+/g,' ');})()", x$id("validation_summary"), x$id("process_import"))))
  go <- function(x, what, path, proc = TRUE) { x$upload(path); x$see(what); extra(x); vis(x); x$shot(gsub("[^a-z0-9]+", "_", tolower(what))); if (proc) { quick2(x); x$disk(what) } }
  T <- function(name, sep, ids, cols) { m <- length(cols[[1]]); x <- c(stats::setNames(list(sprintf("F%d", 1:m), paste0("n", 1:m))[seq_along(ids)], ids), cols); lines(name, c(paste(names(x), collapse = sep), do.call(paste, c(unname(x), sep = sep)))) }
  id <- c("Alignment ID", "Name"); n1 <- list(Position = c("9,12", "9", "11"), KO_1 = c("1,234", "567", "890"), KO_2 = c("656122", "90254", "173894"))
  step("metab", run_omic("metabolomics", function(x) {
    go(x, "N1 comma", T("n1.txt", "\t", id, n1)); go(x, "N1 point", T("n1p.txt", "\t", id, list(KO_1 = c("1.100", "567", "25.000"), KO_2 = c("5", "6", "7"))))
    go(x, "log2 three decimals with fragments", T("frag.txt", "\t", id, list(Fragments = c("184,104,125", "184,104,130", "184,125,300"), KO_1 = c("18,234", "19,101", "22,456"), KO_2 = c("17,120", "20,300", "21,001"))))
    go(x, "thousands", T("thou.txt", "\t", id, list(KO_1 = c("1,234,567", "567", "890"), KO_2 = c("1,234", "5", "6"))))
    go(x, "N6 space", T("space.txt", "\t", id, list(KO_1 = c("1 234", "2 567", "3 890"), KO_2 = c("4", "5", "6"))))
    go(x, "N3 PubChem", T("cid.txt", "\t", id, list(PubChem = c("5793,64689", "12", "13"), KO_1 = c("100.5", "2", "3"), KO_2 = c("4", "5", "6"))))
    go(x, "N5 reference semicolon", T("ref.csv", ";", id, list(Reference_1 = c("1.100", "2.200", "712"), KO_1 = c("5", "6", "7"), KO_2 = c("4", "5", "6"))))
    go(x, "N5 reference comma", T("refc.txt", "\t", id, list(Reference_1 = c("1,100", "2,200", "712"), RT_1 = c("1", "2", "3"), RT = c("1,100", "2,300", "1"), KO_1 = c("5,5", "6", "7"), KO_2 = c("4", "5", "6"))), FALSE)
    tickx(x, "extra_tick", "Reference_1"); x$see("Reference_1 ticked"); vis(x); quick2(x); x$disk("ref ticked")
    x$upload(wr(tab(), "pair1.tsv")); x$upload(T("pair2.txt", "\t", id, c(n1, list(KO_3 = c("1", "2", "3"), WT_1 = c("1", "2", "3"), WT_2 = c("1", "2", "3"), WT_3 = c("1", "2", "3")))), "assay2"); x$see("pair with different marks"); vis(x); x$shot("pair"); quick2(x); x$disk("pair")
  }))
  step("trx", run_omic("transcriptomics", function(x) {
    go(x, "N2 gene_id", T("gid.tsv", "\t", "gene_id", list(KO_1 = c(5, 8, 4), KO_2 = c(6, 9, 4), WT_1 = c(1, 1, 2)))); lines("gid.tsv", "")
    go(x, "N2 gene_id 1..n", lines("gidn.tsv", c("gene_id\tKO_1\tKO_2\tWT_1", "1\t5\t6\t2", "2\t8\t9\t2", "3\t4\t4\t2")))
    go(x, "entrez beside GeneID", lines("ent.tsv", c("GeneID\tEntrezID\tKO_1\tKO_2", "E1\t7157\t5\t6", "E2\t672\t8\t9", "E3\t1\t4\t4")))
    go(x, "X row numbers", lines("x.tsv", c("X\tGeneID\tGeneName\tKO_1\tKO_2", "1\tE1\ta\t5\t6", "2\tE2\tb\t8\t9", "3\tE3\tc\t4\t4")))
    go(x, "samples Start Index length", lines("st.tsv", c("GeneID\tGeneName\tStart\tIndex\tLength\tKO_1", "E1\ta\t5\t6\t1\t1", "E2\tb\t8\t9\t2\t1", "E3\tc\t4\t4\t2\t1")), FALSE)
    for (n in c("Start", "Index", "Length")) tickx(x, "extra_tick", n); x$see("ticked"); quick2(x); x$disk("ticked by hand")
    go(x, "N4 semicolon", lines("semi.csv", c("GeneID;S1;S2", "A;1.000;5", "B;25.000;6")))
    x$upload(wr(tab(id = "GeneID", counts = TRUE, name = "GeneName"), "ok.tsv")); for (r in runs) x$untick(r); x$see("no ticks"); quick2(x)
  }))
}
if (part == "slow") {
  options(shiny.maxRequestSize = 1e9); ns <- asNamespace("MultiScholaR"); set.seed(3); n <- 22000; k <- 500
  x <- data.table::data.table(sprintf("F%06d", 1:n), paste("Compound", 1:n)); data.table::setnames(x, c("Alignment ID", "Name")); for (s in sprintf("S%03d", 1:k)) data.table::set(x, j = s, value = round(2^stats::rnorm(n, 18, 1), 1))
  p <- file.path(files, "comma.txt"); data.table::fwrite(x, p, sep = "\t", dec = ","); pd <- file.path(files, "point.txt"); data.table::fwrite(x, pd, sep = "\t")
  thr <- file.path(files, "three.txt"); y <- data.table::copy(x); for (s in sprintf("S%03d", 1:k)) data.table::set(y, j = s, value = sprintf("%.3f", stats::runif(n, 10, 30))); data.table::fwrite(y, thr, sep = "\t", quote = FALSE); cfg <- ns$omicGuiConfig("metabolomics")
  for (f in c(p, pd, thr)) for (i in 1:2) { gc(); t <- system.time(pv <- suppressWarnings(suppressMessages(if (label == "base") cfg$import$preview(f, import = cfg$import) else cfg$import$preview(f, import = cfg$import, format = "msdial"))))[[3]]; say("  preview ", basename(f), " MB ", round(file.size(f) / 1e6), " ", round(t, 2), " s; S001 ", paste(utils::head(pv$assay_data$S001, 3), collapse = " "), " truth ", paste(utils::head(x$S001, 3), collapse = " ")) }
  rm(pv, y); gc()
  step("app", run_omic("metabolomics", function(z) {
    z$js("(function(){window.__e=[];window.__t0=performance.now();var log=function(k){window.__e.push(k+'@'+((performance.now()-window.__t0)/1000).toFixed(1));};window.__log=log;var up=false;setInterval(function(){var e=document.querySelector('.omics-reading');var v=!!e&&e.getBoundingClientRect().height>0&&e.getBoundingClientRect().bottom<=window.innerHeight&&getComputedStyle(e).visibility=='visible';if(v!==up){up=v;log(v?'LINE-UP':'LINE-GONE');}},50);$(document).on('shiny:busy',function(){log('busy')});$(document).on('shiny:idle',function(){log('idle')});$(document).on('shiny:value',function(ev){if(/sample_columns_display|validation_summary$/.test(ev.name))log(ev.name.replace(/.*import-/,''));});return 1;})()")
    wait <- function(what, t0) { repeat { b <- z$js("document.documentElement.classList.contains('shiny-busy')"); Sys.sleep(.1); if (identical(b, FALSE)) { Sys.sleep(.4); if (identical(z$js("document.documentElement.classList.contains('shiny-busy')"), FALSE)) break }; if (as.numeric(Sys.time() - t0, units = "secs") > 280) { say("gave up"); break } }; say("  TIME ", what, " ", round(as.numeric(Sys.time() - t0, units = "secs") - .5, 1), " s") }
    for (f in c(p, pd, thr)) { z$js("(function(){window.__e=[];window.__t0=performance.now();return 1;})()"); t0 <- Sys.time(); try(do.call(z$d$upload_file, c(stats::setNames(list(f), z$id("assay1_file_std")), list(wait_ = FALSE)))); Sys.sleep(1); if (basename(f) == "comma.txt") { Sys.sleep(8); try(z$d$get_screenshot(file.path(out, paste0(label, "_reading.png")), selector = "viewport")); say("  other controls while reading: ", z$js("(function(){var r=[];document.querySelectorAll('a[data-bs-toggle=tab],a[data-toggle=tab]').forEach(function(e){r.push(e.innerText.trim().slice(0,20));});return r.slice(0,12).join(' | ');})()")) }
      wait(paste("upload", basename(f)), t0); say("  EVENTS ", z$js("window.__e.join(' ')")); z$js("(function(){window.__e=[];window.__t0=performance.now();return 1;})()")
      t0 <- Sys.time(); z$js(sprintf("(function(){document.getElementById('%s').click();return 1;})()", z$id("process_import"))); Sys.sleep(1); wait("Process", t0); say("  EVENTS process ", z$js("window.__e.join(' ')")) }
    z$js("(function(){window.__e=[];window.__t0=performance.now();return 1;})()"); t0 <- Sys.time(); try(do.call(z$d$upload_file, c(stats::setNames(list(p), z$id("assay2_file_std")), list(wait_ = FALSE)))); Sys.sleep(1); wait("second file", t0); say("  EVENTS second ", z$js("window.__e.join(' ')"))
  }))
}


if (part %in% c("race", "pages")) {
  brief <- function(x, what) { x$idle(2); say(what, " | ", x$ticks(), " | ", x$js(sprintf("(document.getElementById('%s')||{innerText:''}).innerText", x$id("sample_count")))); extra(x) }
  now <- function(x, group, name) x$js(sprintf("(function(){var e=document.querySelector('#%s input[value=\"%s\"]');if(e){e.click();}return !!e;})()", x$id(group), name))
  raise <- function(x, path, slot = "assay1") try(do.call(x$d$upload_file, c(stats::setNames(list(path), x$id(paste0(slot, "_file_std"))), list(wait_ = FALSE))), silent = TRUE)
  # Click a box the moment a new drawing appears, from inside the page.
  arm <- function(x, name) x$js(sprintf("(function(){var box=document.getElementById('%s');window.__armed=0;var o=new MutationObserver(function(){var e=document.querySelector('#%s input[value=\"%s\"]');if(e){o.disconnect();setTimeout(function(){document.querySelector('#%s input[value=\"%s\"]').click();window.__armed=1;},%d);}});o.observe(box,{childList:true,subtree:true});return 1;})()", x$id("sample_columns_display"), x$id("sample_tick"), name, x$id("sample_tick"), name, 1L))
}
if (part == "race") {
  for (omic in c("transcriptomics", "metabolomics", "lipidomics")) step(omic, run_omic(omic, function(x) {
    counts <- omic == "transcriptomics"; idn <- if (counts) "GeneID" else "Alignment ID"; nm <- if (counts) "GeneName" else "Name"; idi <- if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"
    p <- wr(tab(id = idn, counts = counts, name = nm), "a.tsv"); p2 <- wr(tab(id = idn, counts = counts, name = nm, seed = 5), "b.tsv")
    a <- lines("byid.tsv", c("KO_1\tKO_2", "a\t1", "b\t2"))
    for (i in 1:4) { x$upload(a); x$upload(p); brief(x, paste(omic, i, "small table, then usual (want all ticked)")) }
    quick2(x); x$disk(paste(omic, "after small table"))
    for (i in 1:3) { raise(x, a); Sys.sleep(.3 * i); raise(x, p2); brief(x, paste(omic, i, "both in quick succession (want all ticked)")) }
    for (i in 1:2) { setv2(x, "annotation_col", "KO_1"); setv2(x, idi, "KO_2"); x$upload(if (i == 1) p else p2); brief(x, paste(omic, i, "columns by hand, next file (want all ticked)")) }
    x$untick("WT_3"); setv2(x, "annotation_col", "KO_1"); brief(x, "WT_3 unticked by user, name KO_1"); setv2(x, "annotation_col", nm); brief(x, "name back (want only WT_3 off)")
    setv2(x, idi, "WT_3"); brief(x, "id WT_3"); setv2(x, idi, idn); brief(x, "id back (want only WT_3 off)")
    for (i in 1:3) { arm(x, "KO_2"); raise(x, if (i %% 2) p else p2); Sys.sleep(3); brief(x, paste(omic, i, "KO_2 unticked the moment the boxes appear (page and count must agree)")); say("   armed ", x$js("window.__armed")) }
    quick2(x); x$disk(paste(omic, "unticked at once"))
    if (!counts) {
      x$upload(p); x$untick("WT_3"); x$upload(p2, "assay2"); brief(x, "second file added (want only WT_3 off)"); x$see("pair")
      setv2(x, "vendor_format", "custom"); brief(x, "format custom"); setv2(x, "sample_cols_pattern", "^KO"); brief(x, "pattern ^KO"); setv2(x, "vendor_format", "msdial"); brief(x, "format back (want only WT_3 off)")
      x$click("remove_assay2"); brief(x, "second removed (want only WT_3 off)"); x$upload(a, "assay2"); brief(x, "second = small table"); x$upload(p2, "assay2"); brief(x, "second = usual (want only WT_3 off)"); setv2(x, idi, idn); quick2(x); x$disk(paste(omic, "pair"))
    }
    s <- lines("ex.tsv", c(paste(idn, nm, if (counts) "Length" else "RT", "KO_1", "KO_2", sep = "\t"), "F1\ta\t5\t6.5\t7.5", "F2\tb\t8\t9.5\t2.5", "F3\tc\t1\t9.5\t3.5")); e <- if (counts) "Length" else "RT"
    x$upload(s); tickx(x, "extra_tick", e); brief(x, "extra ticked"); setv2(x, "annotation_col", "KO_1"); setv2(x, "annotation_col", nm); brief(x, "name there and back (want extra kept)"); setv2(x, "annotation_col", e); setv2(x, "annotation_col", nm); brief(x, "extra used as name and back"); quick2(x); x$disk(paste(omic, "extra"))
  }))
}
if (part == "pages") {
  vis <- function(x) say("  [card boxes] ", x$js(sprintf("Array.from(document.querySelectorAll('#%s .alert')).map(function(a){var r=a.getBoundingClientRect(),s=getComputedStyle(a);return a.className+' '+(r.height>0&&s.visibility=='visible'?'visible ':'HIDDEN ')+s.backgroundColor+' '+a.innerText.replace(/\\s+/g,' ');}).join(' ## ')", x$id("validation_summary"))))
  go <- function(x, what, path, proc = TRUE) { x$upload(path); x$see(what); extra(x); vis(x); x$shot(gsub("[^a-z0-9]+", "_", tolower(what))); if (proc) { quick2(x); x$disk(what) } }
  T <- function(name, sep, ids, cols) { m <- length(cols[[1]]); x <- c(stats::setNames(list(sprintf("F%d", 1:m), paste0("n", 1:m))[seq_along(ids)], ids), cols); lines(name, c(paste(names(x), collapse = sep), do.call(paste, c(unname(x), sep = sep)))) }
  id <- c("Alignment ID", "Name"); K <- list(KO_1 = c("18,234", "19,101", "22,456"), KO_2 = c("17,120", "20,300", "21,001"))
  step("metab", run_omic("metabolomics", function(x) {
    go(x, "fragments all ticked", T("frag.txt", "\t", id, c(list(Fragments = c("184,104,125", "184,104,130", "184,125,300")), K)))
    x$untick("Fragments"); x$see("fragments unticked"); vis(x); x$shot("fragments_unticked"); quick2(x); x$disk("fragments unticked")
    tickx(x, "sample_tick", "Fragments"); x$see("ticked again"); vis(x)
    go(x, "version tab points", T("ver.txt", "\t", id, list(Version = c("1.5", "1.5", "2.0"), KO_1 = c("18.234", "19.101", "712"), KO_2 = c("17.120", "20.300", "21.001"))))
    x$untick("Version"); x$see("version unticked"); vis(x); quick2(x); x$disk("version unticked")
    go(x, "reference semicolon", T("ref.csv", ";", id, list(Reference_1 = c("1.100", "2.200", "712"), KO_1 = c("5", "6", "7"), KO_2 = c("4", "5", "6"))))
    go(x, "reference tab comma", T("reft.txt", "\t", id, list(Reference_1 = c("1,100", "2,200", "712"), KO_1 = c("5", "6", "7"), KO_2 = c("4", "5", "6"))), FALSE)
    x$upload(wr(tab(c("KO_1", "KO_2"), n = 3), "one.tsv")); x$upload(T("two.csv", ";", id, list(Reference_1 = c("1.100", "2.200", "712"), KO_1 = c("5", "6", "7"), KO_2 = c("4", "5", "6"))), "assay2"); x$see("second with reference"); vis(x)
    x$upload(T("two2.txt", "\t", id, c(list(Fragments = c("184,104,125", "184,104,130", "184,125,300")), K)), "assay2"); x$see("second decided by a list"); vis(x); x$shot("second_list"); quick2(x); x$disk("second list")
  }))
  step("trx", run_omic("transcriptomics", function(x) {
    for (n in c("X", "No", "n")) { go(x, paste("first column", n), lines("x.tsv", c(paste0(n, "\tGeneID\tGeneName\tKO_1\tKO_2"), "1\tE1\ta\t5\t6", "2\tE2\tb\t8\t9", "3\tE3\tc\t4\t4")), n == "n") }
    tickx(x, "extra_tick", "n"); x$see("n ticked"); vis(x); quick2(x); x$disk("n ticked")
    go(x, "X beside ensembl_gene_id", lines("x2.tsv", c("X\tensembl_gene_id\tKO_1\tKO_2", "1\tE1\t5\t6", "2\tE2\t8\t9", "3\tE3\t4\t4")), FALSE)
    go(x, "sample X later", lines("x3.tsv", c("GeneID\tX\tNo\tn", "E1\t1\t5\t6", "E2\t2\t8\t9", "E3\t3\t4\t4")))
    go(x, "sample X first with counts", lines("x4.tsv", c("X\tGeneID\tKO_1", "17\tE1\t5", "2\tE2\t8", "3\tE3\t4")), FALSE)
    go(x, "two rows", lines("x5.tsv", c("X\tGeneID\tKO_1", "1\tE1\t5", "2\tE2\t8")), FALSE)
    go(x, "space separated thousands", lines("sp.txt", c("GeneID GeneName KO_1 KO_2", "E1 a 1,100 5", "E2 b 2,200,300 7", "E3 c 2 7")))
  }))
}
say("END")

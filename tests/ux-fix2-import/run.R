# Throwaway: the real app for the import repairs (made-up data only). From the package root:
#   Rscript tests/ux-fix2-import/run.R        (screenshots and copies of written files under ux-fix2-out/)
dir.create("ux-fix2-out", showWarnings = FALSE); out <- normalizePath("ux-fix2-out")
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = file.path(tempdir(), "failure-artifacts"))
package <- normalizePath(".")
suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE))
h <- new.env(parent = asNamespace("MultiScholaR"))
for (file in c("helper-e2e-manifest.R", "helper-e2e-browser.R")) sys.source(file.path("tests", "testthat", file), envir = h)
h$e2e_launch_spec <- function(launch_surface = "run_app") {
  launch <- function() {
    setwd(app_root); options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(list(app_root = package), parent = globalenv())
  launch
}
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S "), ..., "\n", sep = ""); flush(stdout()) }
runs <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")
files <- file.path(tempdir(), "made-up"); dir.create(files)
set.seed(11)
table_of <- function(samples = runs, id = "Alignment ID", n = 30L, counts = FALSE) {
  x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, "Name"))
  for (s in samples) x[[s]] <- if (counts) stats::rpois(n, 200) else round(2^stats::rnorm(n, 18, 1), 1)
  x
}
write_as <- function(x, name, sep = "\t", dec = ".") { p <- file.path(files, name); utils::write.table(x, p, sep = sep, dec = dec, row.names = FALSE, quote = FALSE); p }
random <- function(name) { p <- file.path(files, name); set.seed(1); writeBin(as.raw(sample(0:255, 5000, TRUE)), p); p }
msdial <- function() {
  heads <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Fill %", "Isotope tracking weight number", "S/N average")
  blank <- rep("", length(heads) - 1L); above <- function(label, v, tail) paste(c(blank, label, v, tail), collapse = "\t")
  L <- c(above("Class", rep(c("KO", "WT"), each = 3), rep("NA", 4)), above("File type", rep("Sample", 6), rep("NA", 4)), above("Injection order", 1:6, rep("NA", 4)),
    above("Batch ID", rep(1, 6), c("Average", "Average", "Stdev", "Stdev")), paste(c(heads, runs, "KO", "WT", "KO", "WT"), collapse = "\t"),
    vapply(1:30, function(i) paste(c(i - 1, 1.5, 200 + i, paste("PC", i), "M+H", 1, 0, 9, round(2^stats::rnorm(6, 18, 1)), 100, 101, 1, 2), collapse = "\t"), ""))
  p <- file.path(files, "msdial_alignment.txt"); writeLines(L, p); p
}
run_omic <- function(omic, code) {
  prefix <- switch(omic, metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx")
  root <- file.path(tempdir(), paste0(omic, sample(1e6, 1))); dir.create(root); root <- normalizePath(root)
  d <- h$e2e_new_app_driver(case_id = omic, launch_surface = "run_app", timeout = 90000L, load_timeout = 300000L)
  on.exit(try(d$stop(), silent = TRUE))
  h$e2e_wait_for_selector(d, paste0("tile-", omic), timeout = 60000L)
  h$e2e_select_omics(d, omic, timeout = 60000L)
  h$e2e_complete_project_setup(d, paste0("fx_", prefix), root, timeout = 60000L)
  h$e2e_wait_for_selector(d, paste0(prefix, "-tab-import"), timeout = 120000L)
  base <- h$e2e_project_base_dir(root, paste0("fx_", prefix))
  id <- function(i) h$e2e_input_id(omic, "import", i)
  idle <- function() { t0 <- Sys.time(); r <- try(d$wait_for_idle(duration = 500, timeout = 15000), silent = TRUE); s <- as.numeric(difftime(Sys.time(), t0, units = "secs")); if (inherits(r, "try-error") || s > 5) say("    (idle wait ", round(s), " s)") }
  js <- function(code) tryCatch(d$get_js(code, timeout = 20000), error = function(e) paste("JS ERROR", conditionMessage(e)))
  txt <- function(i) js(sprintf("(function(){var e=document.getElementById('%s');return e?e.innerText.replace(/\\s+/g,' ').trim():'(absent)';})()", id(i)))
  see <- function(label) {
    idle()
    # How often the app turns busy in 3 s without any input: a page that keeps recalculating would show here.
    d$run_js("window.__busy = 0; $(document).off('shiny:busy.fx').on('shiny:busy.fx', function(){ window.__busy++; });")
    Sys.sleep(3); say("  [busy starts in 3 s] ", d$get_js("window.__busy"))
    say("=== ", omic, " | ", label)
    for (i in c("read_error", "validation_summary", "sample_columns_display", "import_status")) say("  [", i, "] ", substr(txt(i), 1, 900))
    say("  [process disabled] ", js(sprintf("document.getElementById('%s').disabled", id("process_import"))),
      " [second name] ", js(sprintf("(function(){var e=document.getElementById('%s');return e?e.value:'';})()", id("assay2_name"))),
      " [notices] ", js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' || ')"),
      " [disconnected] ", js("!!document.getElementById('shiny-disconnected-overlay')"))
    if (grepl("unreadable|unticked|two assays|without gene names|second file with other", label)) try(d$get_screenshot(file.path(out, paste0(omic, "_", gsub("[^A-Za-z0-9]+", "_", label), ".png")), selector = "body"), silent = TRUE)
  }
  upload <- function(path, slot = "assay1") { h$e2e_upload_file(d, id(paste0(slot, "_file_std")), path); idle() }
  process <- function() { js(sprintf("document.getElementById('%s').click()", id("process_import"))); idle(); Sys.sleep(2) }
  disk <- function(label) {
    source <- list.files(base, pattern = "^(data_cln_.*\\.tab|column_mapping\\.json|assay_manifest\\.txt)$", recursive = TRUE, full.names = TRUE)
    copies <- list.files(base, recursive = TRUE, full.names = TRUE); copies <- copies[grepl("import_sources", copies)]
    say("  [disk ", label, "] copies: ", paste(basename(copies), collapse = ", "))
    for (f in source) say("    ", basename(f), ": ", if (grepl("json$", f)) paste(trimws(readLines(f, warn = FALSE)), collapse = "") else
      paste(length(readLines(f)) - 1L, "rows; columns", readLines(f, 1L)))
    dir.create(file.path(out, omic, label), recursive = TRUE, showWarnings = FALSE); file.copy(source, file.path(out, omic, label), overwrite = TRUE)
  }
  code(list(d = d, upload = upload, process = process, see = see, disk = disk, id = id, js = js, idle = idle, base = base,
    untick = function(name) { js(sprintf("(function(){var e=document.querySelector('#%s input[value=\"%s\"]');if(e){e.click();}return !!e;})()", id("sample_tick"), name)); idle() },
    click = function(i) { js(sprintf("document.getElementById('%s').click()", id(i))); idle() },
    set = function(i, v) { h$e2e_set_input_and_idle(d, id(i), v, timeout = 20000L) }))
}
step <- function(label, code) tryCatch(code, error = function(e) say("STEP FAILED ", label, ": ", substr(conditionMessage(e), 1, 800)))
for (omic in "lipidomics") step(omic, run_omic(omic, function(a) {
  good <- write_as(table_of(), "first.tsv"); bin <- random("second.txt")
  a$upload(good); a$see("G1-02 good file")
  a$upload(bin); a$see("G1-02 unreadable file after good"); a$process(); a$see("G1-02 after Process"); a$disk("g102")
  xlsx <- file.path(files, "book.xlsx"); writeBin(c(charToRaw("PK"), as.raw(c(3, 4, 20, 0))), xlsx)
  a$upload(xlsx); a$see("G2-07 xlsx")
  empty <- file.path(files, "empty.csv"); file.create(empty); a$upload(empty); a$see("G2-07 empty")
  a$upload(msdial()); a$see("G2-14 msdial alignment"); a$process(); a$see("G2-14 imported"); a$disk("g214")
  a$upload(write_as(table_of(id = if (omic == "lipidomics") "LipidName" else "Alignment ID"), "semicolon.csv", ";", ",")); a$see("G2-18 semicolon with decimal comma")
  if (omic == "lipidomics") { a$upload(write_as(table_of(id = "LipidName"), "search.tab")); a$see("G2-18 LipidSearch tab") }
  a$upload(write_as(table_of(c(runs, "Group_mean")), "with_mean.tsv")); a$see("G1-03 a group mean column, G3-13 new file after an import")
  a$untick("Group_mean"); a$see("G1-03 unticked"); a$process(); a$see("G1-03 imported without it"); a$disk("g103")
  h$e2e_switch_workflow_tab(a$d, omic, "design", timeout = 60000L); a$idle(); Sys.sleep(3)
  say("  [design run names] ", a$js(sprintf("(function(){var e=document.getElementById('%s');if(!e){return '(absent)';}if(e.selectize){return Object.keys(e.selectize.options).join(', ');}return Array.from(e.options).map(function(o){return o.value;}).join(', ');})()", h$e2e_input_id(omic, "design", "builder-selected_runs"))))
  h$e2e_switch_workflow_tab(a$d, omic, "import", timeout = 60000L); a$idle()
  a$upload(good); a$upload(write_as(table_of(paste0(runs, "_neg")), "negative.tsv"), "assay2"); a$see("G1-11 G2-17 second file with other names")
  a$upload(bin, "assay2"); a$see("G1-11 second file unreadable"); a$click("remove_assay2"); a$see("G1-11 second file removed")
  a$upload(write_as(table_of(), "negative_ok.tsv"), "assay2"); a$see("G1-11 second file named after its file"); a$process(); a$see("G1-11 two assays imported"); a$disk("g111")
  a$click("remove_assay2"); a$set("vendor_format", "custom"); a$set("sample_cols_pattern", "^(KO|WT)_"); a$see("G1-28 pattern")
  a$set("sample_cols_pattern", "nothing_like_this"); a$see("G1-28 pattern with no match")
}))
step("transcriptomics", run_omic("transcriptomics", function(a) {
  counts <- table_of(sprintf("RPMI_%02d_r%d", rep(1:4, each = 3), rep(1:3, 4)), "GeneID", counts = TRUE); counts$Name <- NULL
  good <- write_as(counts, "counts.tsv"); a$upload(good); a$see("G1-10 counts without gene names")
  a$upload(random("second.txt")); a$see("G1-02 unreadable after good"); a$process(); a$disk("g102")
  xlsx <- file.path(files, "book.xlsx"); a$upload(xlsx); a$see("G2-07 xlsx")
  a$upload(good); a$process(); a$see("G1-10 imported"); a$disk("g110")
  h$e2e_switch_workflow_tab(a$d, "transcriptomics", "design", timeout = 60000L); a$idle(); Sys.sleep(3)
  say("  [design run names] ", a$js(sprintf("(function(){var e=document.getElementById('%s');if(!e){return '(absent)';}if(e.selectize){return Object.keys(e.selectize.options).join(', ');}return Array.from(e.options).map(function(o){return o.value;}).join(', ');})()", h$e2e_input_id("transcriptomics", "design", "builder-selected_runs"))))
  h$e2e_switch_workflow_tab(a$d, "transcriptomics", "import", timeout = 60000L); a$idle()
  a$upload(write_as(counts, "counts_again.tsv")); a$see("G3-13 new file after an import")
}))
say("END")

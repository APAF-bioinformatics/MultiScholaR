# Independent audit of the undo lane (test tooling only, throwaway branch). Synthetic fixtures only.
qc_tabset <- function() id("qc", switch(omic, lipidomics = "lipid_qc_tabs", metabolomics = "metab_qc_tabs", "trx_qc_tabs"))
feature_omic <- omic %in% c("lipidomics", "metabolomics", "transcriptomics")
design_tab <- if (omic == "proteomics") "design_matrix" else "design"
import_tab <- if (omic == "proteomics") "setup_import" else "import"
prefix <- switch(omic, proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", "trx")
# the Undo button of the last Quality Control step and the state it takes out
last_qc <- if (limpa) list("protein", "Peptide Count Filter", "protein_qc-peptide_count-revert_peptide_count", "peptide_count_filtered", "protein_qc-peptide_count-apply_peptide_count") else
  if (omic == "proteomics") list("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-revert_protein_replicate_filter", "protein_replicate_filtered", "protein_qc-replicate_filter-apply_protein_replicate_filter") else
  if (omic == "transcriptomics") list("", "Expression Filter", "filter-revert_filter", "trx_qc_complete", "s4_finalize-finalize_qc") else
  list("", "Intensity Filter", "intensity-revert_filter", paste0(prefix, "_qc_complete"), "s4_finalize-finalize_qc")

# what every text, plot and table box holds, after every tab was opened once
boxes <- function(x, label) {
  # what a person can see on each page: the output is on the shown tab, not hidden by Shiny, and holds text or a drawing
  seen <- list()
  look <- function(driver, state) {
    Sys.sleep(1.5)
    now <- tryCatch(jsonlite::fromJSON(js(x, "JSON.stringify(Array.from(document.querySelectorAll('.shiny-bound-output')).filter(function(e){return e.checkVisibility({visibilityProperty:true,opacityProperty:true})&&e.getBoundingClientRect().height>4&&!/shiny-output-error/.test(e.className);}).map(function(e){var i=e.querySelector('img');return [e.id,(e.innerText||'').replace(/\\s+/g,' ').trim().slice(0,200),i&&i.complete&&i.naturalWidth>4?String(i.naturalWidth)+'x'+i.naturalHeight+':'+i.src.length+':'+i.src.slice(-24):'',String(e.querySelectorAll('svg').length)];}))"), simplifyVector = FALSE), error = function(e) list())
    for (one in now) if (nzchar(one[[2L]]) || nzchar(one[[3L]]) || one[[4L]] != "0") seen[[one[[1L]]]] <<- unlist(one[-1L])
  }
  try(uxWalk(x$driver, look))
  jsonlite::write_json(seen, file.path(out, paste0("visible-", label, ".json")), auto_unbox = TRUE, pretty = TRUE)
  settle(x, 60)
  value <- js(x, "JSON.stringify(Array.from(document.querySelectorAll('.shiny-bound-output')).map(function(e){var t=(e.textContent||'').replace(/\\s+/g,' ').trim();return [e.id,(e.className.match(/shiny-(text|html|plot|image)-output|datatables|html-widget/)||[''])[0],t.length,t.slice(0,160),e.querySelectorAll('img,svg,canvas,table').length];}))")
  writeLines(as.character(value), file.path(out, paste0("boxes-", label, ".json")))
}
# the integration input: its manifest and every table by value
integration <- function(x, label) {
  for (manifest in list.files(x$project_root, "^integration_input\\.json$", recursive = TRUE, full.names = TRUE)) {
    rel <- gsub("[^A-Za-z0-9._-]+", "_", dirname(substring(manifest, nchar(x$project_root) + 2L))); target <- file.path(out, "integration", label, rel); dir.create(target, recursive = TRUE, showWarnings = FALSE)
    file.copy(manifest, target, overwrite = TRUE)
    for (one in list.files(dirname(manifest), "parquet$", full.names = TRUE)) utils::write.table(as.data.frame(arrow::read_parquet(one)), file.path(target, paste0(basename(one), ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
tree <- function(x, label) {
  try(integration(x, label))
  all <- list.files(x$project_root, recursive = TRUE, full.names = TRUE)
  writeLines(sprintf("%s\t%s\t%s", unname(tools::md5sum(all)), file.size(all), substring(all, nchar(x$project_root) + 2L)), file.path(out, paste0("tree-", label, ".txt")))
}
report_link <- function(x, label) {
  go(x, tabs$summary)
  note(paste(label, "report link"), js(x, sprintf("(function(){var a=document.getElementById(%s);if(!a||!a.checkVisibility()){return 'not shown';}if(!a.getAttribute('href')){return 'no address';}var r=new XMLHttpRequest();r.open('GET',a.href,false);r.send();return r.status+' '+(r.getResponseHeader('Content-Disposition')||'')+' '+r.responseText.length;})()", q(id("summary", "download_report")))))
}
first_run <- function(x, label = "first", how = "skip", report = TRUE) {
  step(paste(label, "qc"), stages$qc(x)); probe(x, paste0(label, "-qc"))
  step(paste(label, "normalise"), normalise(x, how, label))
  if (limpa) step(paste(label, "covariates"), covariates(x, label))
  if (omic != "transcriptomics") step(paste(label, "export"), export(x, label))
  step(paste(label, "da"), analyse(x, label))
  step(paste(label, "enrichment"), enrich(x, label))
  step(paste(label, "summary"), summarise(x, label, report))
}
# every later button, no matter what was undone
later_buttons <- function(x, label, renormalise = FALSE) {
  if (omic != "transcriptomics") {
    step(paste(label, "skip"), correlation(x, "skip", paste0(label, "-skip")))
    step(paste(label, "apply"), correlation(x, "apply", paste0(label, "-apply")))
    if (limpa) step(paste(label, "covariates"), covariates(x, label))
    step(paste(label, "export"), export(x, label))
  }
  step(paste(label, "da"), analyse(x, label))
  step(paste(label, "enrichment"), enrich(x, label))
  step(paste(label, "summary"), summarise(x, label, TRUE))
}
save_design <- function(x, label) {
  go(x, design_tab)
  press(x, id("design", "builder-save_results"), paste(label, "Save Design"), 300)
  for (i in 1:2) {
    open <- js(x, "Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+'~'+b.innerText.trim();}).join('|')")
    if (!nzchar(open %||% "")) break
    note(paste(label, "window buttons", i), open)
    chosen <- grep("cancel|keep|close|~$|dismiss", strsplit(open, "|", fixed = TRUE)[[1L]], ignore.case = TRUE, value = TRUE, invert = TRUE)
    if (length(chosen) && nzchar(sub("~.*", "", chosen[[1L]]))) press(x, sub("~.*", "", chosen[[1L]]), paste("window:", sub(".*~", "", chosen[[1L]])), 300)
  }
  shot(x, paste0(label, "-design"), "design saved"); probe(x, paste0(label, "-design"))
}
second_import <- function(x, kind) {
  go(x, import_tab)
  if (kind != "same") {
    base_seed <- h$e2e_lane_seed_path
    path <- base_seed(lane)
    lines <- readLines(path, warn = FALSE)
    skip <- if (kind == "broken") rep(FALSE, length(lines)) else seq_along(lines) %% 5L != 0L
    skip[[1L]] <- TRUE
    skip[[length(skip)]] <- FALSE
    folder <- file.path(tempdir(), paste0("other-", kind)); dir.create(folder, showWarnings = FALSE)
    other <- file.path(folder, basename(path))
    writeLines(if (kind == "broken") c(sub("\t[^\t]+", "\tNothing", lines[[1L]]), "a\tb") else lines[skip], other)
    assign("e2e_lane_seed_path", function(...) other, envir = h)
    try(h$e2e_upload_lane_inputs(x$driver, lane)); settle(x, 120)
    assign("e2e_lane_seed_path", base_seed, envir = h)
    note("second file", list(kind = kind, lines_before = length(lines), lines = length(readLines(other, warn = FALSE))))
    probe(x, "after-choosing-second-file")
  }
  button <- js(x, sprintf("(function(){var e=document.querySelector('[data-testid=\"%s-import-process\"]');if(e&&!e.matches('button')){e=e.querySelector('button')||e;}return e?e.id:null;})()", prefix))
  note("import button", button)
  press(x, button, "second import: button", 300)
  shot(x, "second-import-question", "second import asks")
  press(x, h$e2e_input_id(omic, "import", "reimport_confirm"), "second import: Import and start again", 600)
  shot(x, "second-import-done", "second import confirmed")
}
# ---- the installed app's worker route ------------------------------------------------------------------------------
managed_driver <- function(case_id) {
  folder <- file.path(tempdir(), paste0("managed-", sample(1e6, 1L))); dir.create(folder)
  port <- httpuv::randomPort()
  managed$process <- callr::r_bg(function(folder, port, probe_file, probe_dir, panel) {
    options(warn = 1, multischolar.test_mode = TRUE, shiny.testmode = TRUE, multischolar.workflow_launcher = "process")
    if (!panel) options(MultiScholaR.ruv_design_panel = FALSE)
    library(MultiScholaR)
    probe <- new.env(); sys.source(probe_file, envir = probe); probe$uxveInstallProbe(probe_dir)
    MultiScholaR:::launchWorkflowApplication(folder, mode = "gui", port = port)
  }, args = list(folder = folder, port = port, probe_file = file.path(package, "tests/ux-verify-e/probe.R"), probe_dir = probe_dir, panel = panel),
    stdout = file.path(out, "managed-stdout.log"), stderr = file.path(out, "managed-stderr.log"))
  end <- Sys.time() + 180
  while (Sys.time() < end && inherits(try(suppressWarnings(readLines(sprintf("http://127.0.0.1:%d", port), n = 1L, warn = FALSE)), silent = TRUE), "try-error")) Sys.sleep(2)
  if (!managed$process$is_alive()) stop("the managed app stopped: ", paste(utils::tail(readLines(file.path(out, "managed-stderr.log")), 15), collapse = " / "))
  shinytest2::AppDriver$new(sprintf("http://127.0.0.1:%d", port), name = "managed", timeout = 120000, load_timeout = 300000, width = 1440, height = 900)
}
# ---- a project of another version ----------------------------------------------------------------------------------
old_tree <- function(ref) {
  folder <- file.path(tempdir(), paste0("old-tree-", substr(gsub("[^A-Za-z0-9]", "", ref), 1L, 12L)))
  if (!dir.exists(folder)) {
    if (system2("git", c("rev-parse", "--verify", "-q", paste0(ref, "^{commit}")), stdout = FALSE) != 0L) system2("git", if (nchar(ref) == 40L) c("fetch", "--depth=1", "origin", ref) else c("fetch", "origin", "tag", ref, "--no-tags"))
    if (system2("git", c("worktree", "add", "--detach", folder, ref)) != 0L) stop("no tree of ", ref)
  }
  normalizePath(folder)
}
reopen_project <- function(x) {
  d <- x$driver
  tile <- paste0("tile-", omic)
  h$e2e_wait_for_selector(d, tile, timeout = 60000L)
  h$e2e_click_testid(d, tile, timeout = 60000L)
  h$e2e_click_testid(d, "btn-start-analysis", timeout = 60000L); settle(x, 60)
  h$e2e_set_input(d, "experiment_label", x$label, timeout = 30000L)
  h$e2e_set_input(d, "project_dir", x$project_root, timeout = 30000L)
  h$e2e_click_testid(d, "btn-confirm-setup", timeout = 60000L); settle(x, 60)
  h$e2e_click_testid(d, "btn-reuse-project", timeout = 60000L); settle(x, 180, 4000)
  shot(x, "reopened", "project opened again")
}

# ---- the re-audit ---------------------------------------------------------------------------------------------------
da_tables <- function(x, label) {
  all <- list.files(x$project_root, "(_long_annot.*\\.tsv|de_results.*\\.csv)$", recursive = TRUE, full.names = TRUE)
  all <- all[!grepl("backup|publication|results_summary", substring(all, nchar(x$project_root) + 2L))]
  for (f in all) file.copy(f, file.path(out, paste0("da-", label, "-", basename(f), if (!grepl("tsv$", f)) ".tsv")), overwrite = TRUE)
}
open_buttons <- function(x) js(x, "Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+'~'+b.innerText.trim();}).join('|')")
close_window <- function(x, label) { note(paste(label, "window"), js(x, "Array.from(document.querySelectorAll('.modal')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}).join(' || ')")); note(paste(label, "closed with"), js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility()&&/^(Keep|Cancel)/.test(b.innerText.trim());})[0];if(b){b.click();return b.innerText.trim();}return null;})()")); settle(x, 60) }
import_button <- function(x) js(x, sprintf("(function(){var e=document.querySelector('[data-testid=\"%s-import-process\"]');if(e&&!e.matches('button')){e=e.querySelector('button')||e;}return e?e.id:null;})()", prefix))
other_seed <- function(kind) {
  path <- h$e2e_lane_seed_path(lane); lines <- readLines(path, warn = FALSE)
  keep <- seq_along(lines) %% 5L != 0L; keep[[1L]] <- TRUE; keep[[length(keep)]] <- FALSE
  folder <- file.path(tempdir(), paste0("seed-", kind)); dir.create(folder, showWarnings = FALSE)
  other <- file.path(folder, basename(path))
  if (kind == "binary") { set.seed(1224); writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), other); return(other) }
  writeLines(if (kind == "broken") c(sub("\t[^\t]+", "\tNothing", lines[[1L]]), "a\tb") else lines[keep], other)
  other
}
with_seed <- function(path, code) {
  force(path); base_seed <- h$e2e_lane_seed_path
  assign("e2e_lane_seed_path", function(...) path, envir = h); on.exit(assign("e2e_lane_seed_path", base_seed, envir = h)); force(code)
}
foreign_import <- function(x, folder, label, answers = c("foreign", "resave")) {
  go(x, design_tab)
  press(x, id("design", "show_import_modal"), paste(label, "Import Existing Design"), 120)
  set(x, id("design", if (omic == "proteomics") "import_dir_text" else "import_dir"), folder)
  press(x, id("design", "confirm_import"), paste(label, "Import"), 600)
  shot(x, paste0(label, "-question"), "import of another project's folder")
  if (!"foreign" %in% answers) return(close_window(x, label))
  press(x, id("design", "foreign_design_confirm"), paste(label, "Import from this folder"), 600)
  if (!"resave" %in% answers) return(close_window(x, label))
  if (grepl("confirm_design_resave", open_buttons(x) %||% "")) press(x, id("design", "confirm_design_resave"), paste(label, "Save"), 600)
  shot(x, paste0(label, "-imported"), "imported another project's folder")
}
state_check <- function(x, label) { probe(x, label); tree(x, label); boxes(x, label); report_link(x, label) }
make_donor <- function() {
  y <- context("aud_donor")
  with_seed(other_seed("other"), step("the other project", prepare(y)))
  probe(y, "donor"); stop_app(y)
  folder <- dirname(list.files(y$project_root, "^(data_cln\\.tab|assay_manifest\\.txt)$", recursive = TRUE, full.names = TRUE))
  note("donor folder", folder); folder[[1L]]
}
make_old <- function(ref, how) {
  keep <- file.path(tempdir(), "old-project"); dir.create(keep); keep <- normalizePath(keep)
  old <- if (ref == "head") package else old_tree(ref)
  library_dir <- file.path(tempdir(), "old-library"); env <- character()
  if (ref != "head") {
    unlink(file.path(old, "tests", c("ux-verify-e", "ux-capture")), recursive = TRUE)
    file.copy(file.path(package, "tests", c("ux-capture", "ux-verify-e")), file.path(old, "tests"), recursive = TRUE)
    file.copy(file.path(package, "tests/testthat/helper-e2e-browser.R"), file.path(old, "tests/ux-verify-e/newer-helper.R"))
    dir.create(library_dir); paths <- paste(c(library_dir, .libPaths()), collapse = .Platform$path.sep)
    system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-test-load", "--no-docs", paste0("--library=", library_dir), old), env = paste0("R_LIBS=", paths), stdout = FALSE, stderr = FALSE)
    env <- paste0("R_LIBS=", paths)
  }
  setwd(old); on.exit(setwd(package))
  system2(file.path(R.home("bin"), "Rscript"), c("tests/ux-verify-e/run.R", "audit-make", lane_id, how), env = c(env, paste0("UXVE_KEEP=", keep), paste0("MULTISCHOLAR_UX_CAPTURE_DIR=", file.path(out, "made"))))
  keep
}

# protein groups of two accessions whose choice in Accession Cleanup depends on the FASTA file; the checkout is the runner's own copy
rank_fasta <- function(changed) {
  folder <- file.path(h$.e2e_fixture_root(), lane$fixture_dir); file <- file.path(folder, lane$fasta_file)
  if (is.null(rank_base)) rank_base <<- readLines(file, warn = FALSE)
  lines <- rank_base
  for (i in 1:5) {
    head <- grep(sprintf("|P%05d|", i), lines, fixed = TRUE); one <- lines[[head]]; two <- sub(sprintf("P%05d", i), sprintf("P%05d", 900 + i), sub("_HUMAN", "B_HUMAN", one))
    if (changed) lines[[head]] <- sub("PE=1", "PE=4", one) else two <- sub("PE=1", "PE=4", two)
    lines <- c(lines, two, "MSEVICWSYIMRTCIAFCYSRMGIVLCNMCK")
  }
  # changed file only: P00012 belongs to the gene of P00013, so the group P00012;P00013 becomes P00013 and is merged with it
  if (changed) { at <- grep("|P00012|", lines, fixed = TRUE); lines[[at]] <- sub("PE=1", "PE=4", sub("GN=[A-Za-z0-9]+", "GN=GENE13", lines[[at]])) }
  writeLines(lines, file)
  file
}
rank_base <- NULL
rank_report <- function() {
  file <- h$e2e_lane_seed_path(lane); table <- utils::read.delim(file, check.names = FALSE, colClasses = "character", quote = "")
  for (i in c(1:5, 12)) { at <- table$Protein.Group == sprintf("P%05d", i); both <- sprintf("P%05d;P%05d", i, if (i == 12) 13L else 900L + i); table$Protein.Group[at] <- both; table$Protein.Ids[at] <- both }
  utils::write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# a larger synthetic lipid table (60 lipids and 2 internal standards per assay, a batch pattern in the values), and, with the design, a declared batch
# and a control list, so that every RUV diagnostic has something to compute
wide_list <- character(); wide_batch <- list()
wide_data <- function() {
  folder <- file.path(h$.e2e_fixture_root(), lane$fixture_dir)
  if (omic == "transcriptomics") {
    counts <- utils::read.delim(h$e2e_lane_seed_path(lane), check.names = FALSE); design <- utils::read.delim(file.path(folder, "design.tsv"))
    many <- counts[order(-rowMeans(counts[-(1:2)])), 1L]; wide_list <<- as.character(many[seq(5, 150, by = 3)]); wide_batch <<- split(as.character(design$sample), rep(c("A", "B", "B"), length.out = nrow(design)))
  } else {
    set.seed(1227); runs <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3"); batch <- c(0, 1, 0, 0, 1, 1)
    for (assay in 1:2) {
      class <- c(rep(c("PC", "PE", "TG", "SM", "PS", "Cer"), 10), "ISTD", "ISTD"); n <- length(class)
      name <- c(sprintf("%s %d:%d", class[1:60], 30L + seq_len(60) %/% 6L, seq_len(60) %% 6L + assay), paste0(c("PC 33:1-d7 ISTD ", "PE 33:1-d7 ISTD "), assay))
      base <- stats::rnorm(n, 15, 1.5); effect <- ifelse(seq_len(n) %in% 1:8, 1.5, 0); load <- stats::rnorm(n, 0, 0.8); second <- stats::rnorm(n, 0, 0.5); hidden <- stats::rnorm(6)
      amount <- c(0, 0.3, -0.2, 0.5, 0.1, -0.4)
      log <- outer(base, rep(1, 6)) + outer(effect, c(0, 0, 0, 1, 1, 1)) + outer(load, batch) + outer(second, hidden) + outer(rep(1, n), amount) + stats::rnorm(n * 6, 0, 0.15)
      table <- data.frame(LipidName = name, LipidClass = class, FattyAcid = "16:0/18:1", IonType = "[M+H]+", BaseRt = round(5 + seq_len(n) / 20, 2), CalcMz = round(700 + seq_len(n) * 1.1, 3), Grade = "A", check.names = FALSE)
      table[runs] <- as.data.frame(round(2^log))
      if (omic == "metabolomics") table <- data.frame(Feature.Name = name, m.z = table$CalcMz, Retention.Time = table$BaseRt, Adduct = "[M+H]+", table[runs], check.names = FALSE)
      if (grepl("-dups", argument)) { copy <- table[c(3, 9, 15), ]; copy[runs] <- round(copy[runs] * 0.8); table <- rbind(table, copy) } # three names twice
      utils::write.table(table, file.path(folder, if (assay == 1L) lane$seed_file else lane$assay2_file), sep = "\t", quote = FALSE, row.names = FALSE)
      wide_list <<- c(wide_list, name[seq(12, 60, by = 2)])
    }
    wide_batch <<- split(runs, ifelse(batch == 0, "A", "B"))
  }
  old_import <- stages$import; own_click <- h$e2e_click_process_import
  if (omic != "transcriptomics") stages$import <<- function(x) {
    h$e2e_click_process_import <- function(...) { set(x, id("import", "is_pattern"), "ISTD"); note("standards", js(x, sprintf("(document.getElementById(%s)||{}).value", q(id("import", "is_pattern"))))); own_click(...) }
    on.exit(h$e2e_click_process_import <- own_click); old_import(x)
  }
  old_qc <- stages$qc
  if (grepl("-filter", argument)) stages$qc <<- function(x) { qc_tab(x, "", "Intensity Filter"); press(x, id("qc", "intensity-apply_filter"), "Intensity Filter", 300); old_qc(x) }
  if (grepl("-dups", argument)) stages$qc <<- function(x) invisible(NULL)
  if (grepl("-bare", argument)) stages$qc <<- function(x) invisible(NULL) # no Quality Control step before the program
  old_design <- stages$design
  stages$design <<- function(x) {
    go(x, design_tab); set(x, id("design", "ruv_control_list"), paste(wide_list, collapse = "\n"))
    set(x, id("design", "builder-main_tabs"), "Assign Metadata"); note("batches", wide_batch)
    for (name in names(wide_batch)) { h$e2e_set_selectize_values(x$driver, id("design", "builder-selected_runs"), h$e2e_match_available_values(wide_batch[[name]], h$e2e_selectize_option_values(x$driver, id("design", "builder-selected_runs"), timeout = 60000L)), timeout = 60000L); set(x, id("design", "builder-batch_value"), name); press(x, id("design", "builder-assign_batch"), paste("batch", name), 60) }
    old_design(x)
  }
}

run_case <- function() {
  if (identical(case, "audit-ranks")) { rank_report(); rank_fasta(FALSE) }
  x <- context(paste0("aud_", gsub("[^a-z]", "_", case)))
  on.exit(stop_app(x))
  if (grepl("managed", argument)) managed$on <- TRUE
  # with the worker a step's state is there before its last message is gone; a press made meanwhile is not taken
  if (grepl("managed", argument) && identical(lane_id, "prot_dia")) {
    base_click <- h$e2e_click_input_id
    assign("e2e_click_input_id", function(driver, input_id, ...) {
      busy <- "Array.from(document.querySelectorAll('.shiny-notification')).filter(function(e){return /Applying [a-z]+ step|\\.\\.\\.|Running|Preparing/.test(e.innerText||'');}).length>0||!!document.querySelector('.shiny-progress-notification,.shiny-progress')"
      end <- Sys.time() + 240; quiet <- 0L
      while (Sys.time() < end && quiet < 4L) { quiet <- if (isTRUE(try(driver$get_js(busy), silent = TRUE))) 0L else quiet + 1L; Sys.sleep(1) }
      base_click(driver, input_id, ...)
    }, envir = h)
  }
  if (identical(case, "audit-old")) app_tree <<- old_tree("v0.9.2")
  if (grepl("staging", argument)) app_tree <<- old_tree("6fec0c6c98b3bf8bc99dd74167427e4d1c9d7fdf")
  if (grepl("-at[.][0-9a-f]{40}", argument)) app_tree <<- old_tree(sub("^.*-at[.]([0-9a-f]{40}).*$", "\\1", argument))
  if (grepl("-from[.][0-9a-f]{40}", argument)) app_tree <<- old_tree(sub("^.*-from[.]([0-9a-f]{40}).*$", "\\1", argument))
  if (grepl("-wide", argument)) wide_data()
  if (nzchar(Sys.getenv("UXVE_KEEP"))) x$project_root <- normalizePath(Sys.getenv("UXVE_KEEP"))
  if (!case %in% c("audit-reopen", "audit-foreign", "audit-refuse", "audit-noann")) step("prepare", prepare(x))
  switch(case,
    "audit-base" = { first_run(x, "first", if (grepl("apply", argument)) "apply" else "skip"); tree(x, "first"); boxes(x, "first") },
    "audit-same" = {
      first_run(x, "first", "apply", FALSE)
      step("undo last QC step", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo", 6L) })
      step("same step again", {
        qc_tab(x, last_qc[[1L]], if (feature_omic) "Finalize QC" else last_qc[[2L]])
        press(x, id("qc", last_qc[[5L]]), "the same step with the same settings", 600); probe(x, "same-again")
      })
      later_buttons(x, "same")
      step("right", { normalise(x, "apply", "right"); if (limpa) covariates(x, "right"); analyse(x, "right"); summarise(x, "right", TRUE) })
      # only the correlation filter (or covariates) undone, then on
      if (omic != "transcriptomics") {
        step("undo one", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo one step"); probe(x, "one-undone") })
        step("one: da", analyse(x, "one")); step("one: export", export(x, "one"))
        if (limpa) { step("one: covariates", covariates(x, "one")); step("one: da2", analyse(x, "one2")) }
        else { step("one: correlation", correlation(x, "skip", "one")); step("one: da2", analyse(x, "one2")) }
        step("one: summary", summarise(x, "one", FALSE))
      }
    },
    "audit-resave" = {
      first_run(x, "first", "skip", FALSE)
      step("save again", save_design(x, "again"))
      step("undo at floor", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo after the design was saved again"); probe(x, "undo-after-resave") })
      later_buttons(x, "resaved")
      first_run(x, "right", "skip", TRUE)
      # the design changed (one sample taken out) and saved again after the whole analysis
      step("changed design", {
        go(x, design_tab)
        run <- js(x, sprintf("(function(){var e=document.getElementById(%s);if(!e||!e.selectize){return null;}var k=Object.keys(e.selectize.options).filter(function(v){return v;});e.selectize.setValue([k[0]]);return k[0];})()", q(id("design", "builder-samples_to_remove"))))
        note("sample taken out of the design", run); settle(x)
        press(x, id("design", "builder-remove_samples"), "design: remove one sample", 120)
        save_design(x, "changed")
      })
      later_buttons(x, "changed")
      step("undo after a changed design", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo at the changed design"); probe(x, "changed-floor") })
      first_run(x, "changed2", "skip", TRUE)
      step("save again, undone", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo 1"); save_design(x, "third"); qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo at the new floor"); probe(x, "floor3") })
    },
    "audit-reimport" = {
      kind <- strsplit(argument, "-", fixed = TRUE)[[1L]][[1L]]
      first_run(x, "first")
      report_link(x, "first"); boxes(x, "first"); tree(x, "first")
      step("second import", second_import(x, kind)); probe(x, "after-import")
      tree(x, "after-import"); report_link(x, "after"); boxes(x, "after-import")
      step("load old export", if (grepl("load", argument)) { load_session(x, "loaded"); analyse(x, "loaded") })
      later_buttons(x, "early")
      step("early normalise", { go(x, tabs$norm); press(x, id("norm", "run_normalization"), "early normalise", 300); probe(x, "early-normalise") })
      step("design", stages$design(x)); probe(x, "design-again"); boxes(x, "design-again")
      first_run(x, "redo"); report_link(x, "redo"); boxes(x, "redo"); tree(x, "redo")
      step("tables", { go(x, tabs$da); set <- js(x, "(function(){var t=document.querySelector('[id$=\"da_results_table\"]');var p=t&&t.closest('.tab-pane');if(!p){return null;}var a=document.querySelector('a[data-value=\"'+p.getAttribute('data-value')+'\"][data-toggle=tab],a[data-value=\"'+p.getAttribute('data-value')+'\"]');if(a){a.click();}return p.getAttribute('data-value');})()"); note("results table tab", set); settle(x, 90, 4000); shot(x, "redo-table", "the results table after the second analysis"); go(x, design_tab); settle(x, 60); shot(x, "redo-design", "the design tab after the second analysis") })
    },
    # undo everything, Save Design, Quality Control, normalisation, DA: the same tables as the project that was never undone
    "audit-recover" = {
      first_run(x, "first", "skip", FALSE); da_tables(x, "first")
      step("undo everything", undo_everything(x))
      step("save design", save_design(x, "again"))
      first_run(x, "redo", "skip", TRUE); da_tables(x, "redo")
    },
    "audit-make" = {
      if (grepl("stale", argument)) {
        step("qc", stages$qc(x)); step("normalise", normalise(x, "apply"))
        step("stricter", stricter(x, "stricter")); step("covariates", covariates(x, "old"))
      } else {
        step("qc", stages$qc(x)); probe(x, "qc"); step("normalise", normalise(x, "skip", "old"))
        if (grepl("undone", argument)) { step("undo everything", undo_everything(x)); step("floor", normalise(x, "skip", "floor")) }
        if (limpa) step("covariates", covariates(x, "old"))
      }
      if (omic != "transcriptomics") step("export", export(x, "old"))
      step("da", analyse(x, "old")); step("summary", summarise(x, "old", FALSE)); da_tables(x, "old")
    },
    "audit-reopen" = {
      ref <- sub("-[^-]*$", "", argument); how <- sub("^.*-", "", argument)
      kept <- make_old(ref, how)
      x$label <- "aud_audit_make"; x$project_root <- kept
      backup <- file.path(tempdir(), "backup"); dir.create(backup)
      file.copy(list.files(kept, full.names = TRUE, all.files = TRUE, no.. = TRUE), backup, recursive = TRUE)
      for (side in if (ref == "head") "new" else c("base", "new")) {
        unlink(list.files(kept, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE)
        file.copy(list.files(backup, full.names = TRUE, all.files = TRUE, no.. = TRUE), kept, recursive = TRUE)
        app_tree <<- if (side == "base") old_tree("47ae2d9bbb70fa5ec422e56ed3f0895a8d59f1f5") else package
        step(paste(side, "open"), { start(x); reopen_project(x); probe(x, paste0(side, "-reopened")) })
        if (omic != "transcriptomics") step(paste(side, "load"), load_session(x, side))
        step(paste(side, "da"), analyse(x, side)); step(paste(side, "enrichment"), enrich(x, side))
        step(paste(side, "summary"), summarise(x, side, FALSE)); da_tables(x, side)
        if (side == "new" && how != "plain") {
          step("export", export(x, "refused"))
          if (how == "undone") step("save design", save_design(x, "recover"))
          if (how == "undone") step("own folder", { own <- dirname(list.files(x$project_root, "^data_cln\\.tab$", recursive = TRUE, full.names = TRUE)); note("own folder", own); foreign_import(x, own[[1L]], "own"); probe(x, "own-imported") })
          if (how == "undone") first_run(x, "recover", "skip", TRUE) else step("recover", { normalise(x, "apply", "recover"); covariates(x, "recover"); analyse(x, "recover"); summarise(x, "recover", TRUE) })
          da_tables(x, "recover")
        }
        stop_app(x); file.rename(file.path(out, "app-log.txt"), file.path(out, paste0("app-log-", side, ".txt")))
      }
    },
    "audit-foreign" = {
      donor <- make_donor()
      step("prepare", prepare(x))
      first_run(x, "first"); state_check(x, "first")
      if (argument == "groups") {
        file <- file.path(donor, "design_matrix.tab"); design <- utils::read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
        for (one in setdiff(names(design), "Run")) if (is.character(design[[one]])) design[[one]] <- gsub("KO", "MUT", design[[one]], fixed = TRUE)
        utils::write.table(design, file, sep = "\t", row.names = FALSE, quote = FALSE)
        file <- file.path(donor, "contrast_strings.tab"); writeLines(gsub("KO", "MUT", readLines(file), fixed = TRUE), file)
        note("donor design", paste(design$group, collapse = " ")); note("donor contrasts", readLines(file))
      }
      step("import", foreign_import(x, donor, "foreign")); state_check(x, "after-import")
      later_buttons(x, "early")
      first_run(x, "redo"); state_check(x, "redo"); da_tables(x, "redo")
    },
    "audit-refuse" = {
      donor <- make_donor()
      step("prepare", prepare(x))
      first_run(x, "first"); state_check(x, "first")
      step("cancel", { go(x, import_tab); press(x, import_button(x), "cancel: import button", 300); close_window(x, "cancel") }); state_check(x, "cancelled")
      step("foreign cancel", foreign_import(x, donor, "foreign-cancel", character())); state_check(x, "foreign-cancelled")
      step("foreign cancel 2", foreign_import(x, donor, "foreign-cancel2", "foreign")); state_check(x, "foreign-cancelled2")
      step("foreign broken", {
        bad <- file.path(tempdir(), "bad-donor"); dir.create(bad); file.copy(list.files(donor, full.names = TRUE), bad, recursive = TRUE)
        for (f in list.files(bad, "^data_cln.*\\.tab$", full.names = TRUE)) writeLines(c("a\tb", "1\t2"), f)
        foreign_import(x, bad, "foreign-broken")
      }); state_check(x, "foreign-broken")
      if (omic == "proteomics" && argument != "report") {
        step("broken fasta", {
          go(x, import_tab); bad <- file.path(tempdir(), "broken.fasta"); writeLines(c("this is not a FASTA file", "1,2,3"), bad)
          h$e2e_upload_file(x$driver, id("import", "fasta_file_standard"), bad); settle(x, 60)
          press(x, import_button(x), "broken fasta: import button", 300); press(x, id("import", "reimport_confirm"), "broken fasta: start again", 600)
          shot(x, "broken-fasta", "a file that is not a FASTA")
        }); state_check(x, "broken-fasta")
      }
      step("broken report", with_seed(other_seed(if (argument == "binary") "binary" else "broken"), {
        go(x, import_tab); try(h$e2e_upload_lane_inputs(x$driver, lane)); settle(x, 120)
        press(x, import_button(x), "broken file: import button", 300); press(x, id("import", "reimport_confirm"), "broken file: start again", 600)
        shot(x, "broken-file", "a file that cannot be read")
      })); state_check(x, "broken-file")
      if (argument == "report") step("save design after refusal", { save_design(x, "refused"); state_check(x, "design-after-refusal") })
      step("still save", summarise(x, "still", TRUE)); step("still da", analyse(x, "still")); step("still summary", summarise(x, "still2", FALSE)); da_tables(x, "still")
    },
    "audit-figures" = {
      pca <- function(label) {
        go(x, tabs$norm); js(x, "(function(){var a=Array.from(document.querySelectorAll('a[data-toggle=tab],a[data-bs-toggle=tab]')).filter(function(a){return a.checkVisibility()&&a.innerText.trim()==='PCA';})[0];if(a){a.click();}return !!a;})()")
        settle(x, 60, 8000); shot(x, paste0(label, "-pca"), paste("the PCA tab,", label))
      }
      first_run(x, "first", "skip", FALSE); boxes(x, "first"); pca("first")
      step("undo", { for (i in 1:3) { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), paste("undo", i)) } }); probe(x, "undone")
      boxes(x, "after-import"); pca("undone")
      step("second import", second_import(x, "other")); probe(x, "imported"); boxes(x, "redo"); pca("imported")
    },
    # a second proteomics import that is refused after the earlier analysis was set aside, then one whose organism window
    # is cancelled, then one that is completed
    "audit-late" = {
      first_run(x, "first"); state_check(x, "first")
      late <- function(label, fasta) {
        go(x, import_tab); with_seed(other_seed("other"), try(h$e2e_upload_lane_inputs(x$driver, lane))); settle(x, 120)
        if (!is.null(fasta)) { h$e2e_upload_file(x$driver, id("import", "fasta_file_standard"), fasta); settle(x, 60) }
        set(x, id("import", "mixed_species_fasta"), TRUE); settle(x, 60)
        press(x, import_button(x), paste0(label, ": import button"), 300); press(x, id("import", "reimport_confirm"), paste0(label, ": start again"), 600)
        shot(x, label, label)
      }
      bad <- file.path(tempdir(), "broken.fasta"); writeLines(c("this is not a FASTA file", "1,2,3"), bad)
      step("late refusal", late("late-refused", bad)); state_check(x, "late-refused")
      step("late refusal save", summarise(x, "late", FALSE)); da_tables(x, "late")
      step("organism cancel", { late("organism-window", NULL); press(x, id("import", "cancel_organism"), "organism: Cancel", 300) }); state_check(x, "organism-cancelled")
      step("still design", save_design(x, "still")); state_check(x, "still-design")
      step("still save", summarise(x, "still", TRUE)); step("still da", analyse(x, "still")); da_tables(x, "still")
      step("undo", { for (i in 1:3) { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), paste("undo", i)) } }); probe(x, "undone")
      step("again", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); press(x, id("qc", last_qc[[5L]]), "apply again", 600); probe(x, "again-qc"); normalise(x, "skip", "again"); analyse(x, "again") }); da_tables(x, "again"); probe(x, "again")
      step("organism confirm", { late("organism-window2", NULL); press(x, id("import", "confirm_organism"), "organism: Confirm", 600) }); state_check(x, "confirmed")
      later_buttons(x, "early")
    },
    # the project's own design with a changed FASTA file after Accession Cleanup: the steps before the cleanup are kept
    "audit-fasta" = {
      first_run(x, "first", "skip", FALSE); state_check(x, "first")
      step("changed fasta", {
        own <- dirname(list.files(x$project_root, "^data_cln\\.tab$", recursive = TRUE, full.names = TRUE)[[1L]])
        folder <- file.path(dirname(dirname(own)), "own-design-copy"); dir.create(folder)
        file.copy(list.files(own, "^(design_matrix|data_cln.*|contrast_strings|column_mapping|config)\\.(tab|txt|json|ini)$", full.names = TRUE), folder)
        lines <- readLines(file.path(h$.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file), warn = FALSE)
        at <- grep("GN=", lines, fixed = TRUE)[[1L]]; lines[[at]] <- sub("GN=[A-Za-z0-9_.-]+", "GN=GENEX1", lines[[at]])
        writeLines(lines, file.path(folder, "proteins.fasta"))
        go(x, design_tab); press(x, id("design", "show_import_modal"), "fasta Import Existing Design", 120)
        set(x, id("design", "import_dir_text"), folder); press(x, id("design", "confirm_import"), "fasta Import", 600)
        if (grepl("confirm_design_resave", open_buttons(x) %||% "")) press(x, id("design", "confirm_design_resave"), "fasta Save", 600)
      }); state_check(x, "after-import")
    },
    # one sample marked blank: is the record of the removed sample right after the same file is offered again, and after another file?
    "audit-blank" = {
      look <- function(label) {
        go(x, design_tab); settle(x, 60); shot(x, paste0(label, "-design"), "design page")
        note(paste(label, "sample types"), text_of(x, id("design", "builder-sample_role_summary")))
        note(paste(label, "samples listed"), js(x, sprintf("(function(){var e=document.getElementById(%s);return e&&e.selectize?Object.keys(e.selectize.options).join(' '):null;})()", q(id("design", "builder-sample_role_runs")))))
        for (f in list.files(x$project_root, "^config\\.ini$", recursive = TRUE, full.names = TRUE)) note(paste(label, substring(f, nchar(x$project_root) + 2L)), paste(grep("removed_|sampleRoles", readLines(f), value = TRUE), collapse = " / "))
        for (f in list.files(x$project_root, "^design_matrix\\.tab$", recursive = TRUE, full.names = TRUE)) note(paste(label, "saved design"), paste(utils::read.delim(f)$Run, collapse = " "))
        probe(x, label)
      }
      offer <- function(label, seed, confirm) {
        go(x, import_tab)
        if (!is.null(seed)) { with_seed(seed, try(h$e2e_upload_lane_inputs(x$driver, lane))); settle(x, 120) }
        press(x, import_button(x), paste0(label, ": import button"), 300)
        if (confirm) press(x, id("import", "reimport_confirm"), paste0(label, ": start again"), 600) else close_window(x, label)
        shot(x, label, label)
      }
      look("start")
      step("mark", {
        go(x, design_tab)
        note("marked", js(x, sprintf("(function(){var e=document.getElementById(%s);var k=Object.keys(e.selectize.options).filter(function(v){return v;});e.selectize.setValue([k[0]]);return k[0];})()", q(id("design", "builder-sample_role_runs")))))
        set(x, id("design", "builder-sample_role_type"), "blank"); settle(x, 30)
        press(x, id("design", "builder-set_sample_role"), "Set sample type", 120); save_design(x, "marked")
      }); look("marked")
      step("cancel same", offer("same-cancel", NULL, FALSE)); look("same-cancelled")
      step("save", save_design(x, "after-cancel")); look("saved-after-cancel")
      step("confirm same", offer("same-confirm", NULL, TRUE)); look("same-confirmed")
      step("save", save_design(x, "after-same")); look("saved-after-same")
      step("confirm other", offer("other-confirm", other_seed("other"), TRUE)); look("other-confirmed")
      step("design", stages$design(x)); look("other-designed")
    },
    # the whole undo stack with what came in after it: undo each step after the correlation filter and after the analysis, cancelled and refused imports after an undo, a new file after a report
    "audit-final" = {
      steps <- function(label) {
        probe(x, paste0(label, "-top"))
        for (page in if (omic != "proteomics") list(NULL) else if (limpa) list(list("protein", "Peptide Count Filter", "protein_qc-peptide_count-revert_peptide_count"), list("peptide", "Q-Value Filter", "peptide_qc-qvalue_filter-revert_qvalue")) else
          if (lane$workflow_type == "DIA") list(last_qc, list("peptide", "Q-Value Filter", "peptide_qc-qvalue_filter-revert_qvalue")) else list(last_qc, list("protein", "Accession Cleanup", "protein_qc-cleanup-revert_accession_cleanup"))) {
          if (is.null(page)) page <- list("", if (omic == "transcriptomics") "Expression Filter" else "Intensity Filter", if (omic == "transcriptomics") "filter-revert_filter" else "intensity-revert_filter")
          qc_tab(x, page[[1L]], page[[2L]]); undo_until(x, id("qc", page[[3L]]), NULL, paste0(label, "-", if (startsWith(page[[1L]], "pep")) "p" else "q"), 20L)
        }
        shot(x, paste0(label, "-floor"), "every step undone")
      }
      twice <- function(label) if (feature_omic) {
        qc_tab(x, "", if (omic == "transcriptomics") "Expression Filter" else "Intensity Filter")
        press(x, id("qc", if (omic == "transcriptomics") "filter-apply_filter" else "intensity-apply_filter"), paste(label, "Apply Filter a second time"), 300); probe(x, paste0(label, "-second-apply"))
      }
      step("qc", stages$qc(x)); twice("qc"); step("corr", { normalise(x, "apply", "corr"); if (limpa) covariates(x, "corr") }); twice("normalised")
      step("undo after correlation", steps("uc")); state_check(x, "uc-floor")
      first_run(x, "a", "apply"); state_check(x, "a"); da_tables(x, "a")
      step("undo after analysis", steps("ud")); state_check(x, "ud-floor"); files(x, "ud-floor")
      first_run(x, "b", "apply"); state_check(x, "b"); da_tables(x, "b")
      step("undo one", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo one") }); state_check(x, "one")
      step("cancel", { go(x, import_tab); with_seed(other_seed("other"), try(h$e2e_upload_lane_inputs(x$driver, lane))); settle(x, 120); press(x, import_button(x), "cancel: import button", 300); close_window(x, "cancel") }); state_check(x, "cancelled")
      if (omic == "proteomics") {
        step("organism cancel", { set(x, id("import", "mixed_species_fasta"), TRUE); press(x, import_button(x), "organism: import button", 300); press(x, id("import", "reimport_confirm"), "organism: start again", 600); press(x, id("import", "cancel_organism"), "organism: Cancel", 300) }); state_check(x, "organism-cancelled")
      }
      step("refused", with_seed(other_seed("broken"), {
        go(x, import_tab); try(h$e2e_upload_lane_inputs(x$driver, lane)); settle(x, 120)
        press(x, import_button(x), "broken file: import button", 300); press(x, id("import", "reimport_confirm"), "broken file: start again", 600)
      })); state_check(x, "refused")
      step("redo one", { if (limpa) covariates(x, "c") else if (omic == "transcriptomics") normalise(x, "skip", "c") else correlation(x, "apply", "c") })
      step("c da", analyse(x, "c")); step("c enrichment", enrich(x, "c")); step("c summary", summarise(x, "c", TRUE)); state_check(x, "c"); da_tables(x, "c")
      if (omic == "proteomics") { go(x, import_tab); set(x, id("import", "mixed_species_fasta"), FALSE) }
      step("new file", second_import(x, "other")); state_check(x, "new-file"); files(x, "new-file")
      step("new design", stages$design(x)); first_run(x, "d", "apply"); state_check(x, "d"); da_tables(x, "d")
    },
    # DIA without the Q-value filter, analysed to the report, then the Q-value filter
    "audit-lateq" = {
      step("qc without the Q-value filter", {
        qc_tab(x, "peptide", "Precursor Rollup"); press(x, id("qc", "peptide_qc-rollup-apply_rollup"), "rollup", 600); press(x, id("qc", "peptide_qc-rollup-rollup_without_qvalue"), "rollup: go on", 600)
        qc_tab(x, "protein", "IQ Protein Rollup"); press(x, id("qc", "protein_qc-rollup-apply_iq_rollup"), "IQ rollup", 600); probe(x, "iq")
        h$e2e_run_prot_protein_qc_steps(x$driver, h$e2e_prot_protein_qc_steps(x$driver, 300000L), 300000L)
      }); probe(x, "qc")
      step("normalise", normalise(x, "skip", "first")); step("da", analyse(x, "first")); step("enrichment", enrich(x, "first")); step("summary", summarise(x, "first", TRUE)); state_check(x, "first")
      step("late filter", { qc_tab(x, "peptide", "Q-Value Filter"); press(x, id("qc", "peptide_qc-qvalue_filter-apply_qvalue_filter"), "late Q-value filter", 600); shot(x, "late-q", "Q-value filter applied late") }); state_check(x, "after-import")
      go(x, tabs$da); shot(x, "late-da", "differential page after the late filter"); note("da page", text_of(x, id("da", "da_status")))
      step("late da", analyse(x, "late")); step("late summary", summarise(x, "late", TRUE)); state_check(x, "redo")
    },
    # a late Q-value filter and other late steps. argument: redo | normal | steps | renorm, with -managed for the installed app's worker route
    "audit-lf" = {
      marks <- function(label) note(paste(label, "MARKS"), js(x, "Array.from(document.querySelectorAll('#dynamic_tabs *')).filter(function(e){return e.children.length<=3&&/^(Import|Design|QC|Normalize|DE|Enrich|Summary)/.test((e.innerText||'').trim())&&(e.innerText||'').trim().length<40&&e.checkVisibility();}).map(function(e){var c=e;for(var i=0;i<3&&c&&!/complete|pending|disabled|active|current/.test(c.className+' '+(c.getAttribute('style')||''));i++){c=c.parentElement;}return (e.innerText||'').trim().replace(/\\s+/g,' ')+'='+((c&&c.className)||'')+'/'+(((c||e).innerHTML.match(/fa-(check|clock|lock|circle[a-z-]*|spinner|pen[a-z-]*)/g))||[]).join(',');}).filter(function(v,i,a){return a.indexOf(v)===i;}).join(' ; ')"))
      snap <- function(label) { probe(x, label); marks(label); report_link(x, label); boxes(x, label); tree(x, label) }
      answer <- function(label) {
        for (i in 1:2) {
          open <- strsplit(open_buttons(x) %||% "", "|", fixed = TRUE)[[1L]]
          if (!length(open)) break
          note(paste(label, "window", i), open)
          chosen <- grep("cancel|keep|close|~$|dismiss|go back", open, ignore.case = TRUE, value = TRUE, invert = TRUE)
          if (!length(chosen) || !nzchar(sub("~.*", "", chosen[[1L]]))) { js(x, "(function(){var b=Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();})[0];if(b){b.click();}})()"); settle(x, 30); break }
          press(x, sub("~.*", "", chosen[[1L]]), paste(label, "answer:", sub(".*~", "", chosen[[1L]])), 900)
        }
      }
      one <- function(group, name, action, label = name, settings = list()) {
        qc_tab(x, group, name)
        for (key in names(settings)) set(x, id("qc", key), settings[[key]])
        press(x, id("qc", action), label, 900); answer(label); invisible(probe(x, gsub("[^A-Za-z0-9]+", "-", label)))
      }
      S <- if (omic == "proteomics") c(
        list(list("peptide", "Q-Value Filter", "peptide_qc-qvalue_filter-apply_qvalue_filter"), list("peptide", "Precursor Rollup", "peptide_qc-rollup-apply_rollup")),
        if (limpa) list(list("peptide", "Log2 Matrix", "peptide_qc-log2_matrix-apply_log2_matrix"), list("peptide", "Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession"),
          list("protein", "DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant"), list("protein", "Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation"),
          list("protein", "Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count")) else list(
          list("peptide", "Intensity Filter", "peptide_qc-intensity_filter-apply_intensity_filter", list("peptide_qc-intensity_filter-use_strict_mode" = FALSE, "peptide_qc-intensity_filter-min_reps_per_group" = 1, "peptide_qc-intensity_filter-min_groups" = 1, "peptide_qc-intensity_filter-intensity_cutoff_percentile" = 0.1)),
          list("peptide", "Protein Evidence", "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter", list("peptide_qc-protein_peptide_filter-min_peptides_per_protein" = 1, "peptide_qc-protein_peptide_filter-min_peptidoforms_per_protein" = 1)),
          list("peptide", "Sample Quality", "peptide_qc-sample_filter-apply_sample_filter", list("peptide_qc-sample_filter-min_peptides_per_sample" = 1)),
          list("peptide", "Replicate Filter", "peptide_qc-replicate_filter-apply_replicate_filter"),
          list("peptide", "Imputation", "peptide_qc-imputation-apply_imputation", list("peptide_qc-imputation-proportion_missing_values" = 1)),
          list("protein", "IQ Protein Rollup", "protein_qc-rollup-apply_iq_rollup"),
          list("protein", "Accession Cleanup", "protein_qc-cleanup-apply_accession_cleanup"),
          list("protein", "Protein Intensity Filter", "protein_qc-intensity_filter-apply_protein_intensity_filter", list("protein_qc-intensity_filter-use_strict_mode" = FALSE, "protein_qc-intensity_filter-min_reps_per_group" = 1, "protein_qc-intensity_filter-min_groups" = 1, "protein_qc-intensity_filter-proteins_intensity_cutoff_percentile" = 0.1)),
          list("protein", "Duplicate Removal", "protein_qc-duplicate_removal-apply_duplicate_removal"),
          list("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-apply_protein_replicate_filter")))
      if (omic == "proteomics" && lane$workflow_type != "DIA") S <- Filter(function(s) s[[1L]] == "protein" && s[[2L]] != "IQ Protein Rollup", S)
      if (feature_omic) S <- if (omic == "transcriptomics") list(list("", "Expression Filter", "filter-apply_filter"), list("", "Finalize QC", "s4_finalize-finalize_qc")) else
        list(list("", "Intensity Filter", "intensity-apply_filter"), list("", "Duplicate Resolution", "duplicates-resolve_duplicates"), list("", "Finalize QC", "s4_finalize-finalize_qc"))
      do <- function(which, tag) for (s in S) if (s[[2L]] %in% which) one(s[[1L]], s[[2L]], s[[3L]], paste(tag, s[[2L]]), if (length(s) > 3L) s[[4L]] else list())
      names_all <- vapply(S, `[[`, "", 2L)
      rest <- function(label) {
        step(paste(label, "normalise"), { normalise(x, if (omic == "metabolomics") "skip" else "apply", label); if (limpa) covariates(x, label) })
        step(paste(label, "export"), if (omic != "transcriptomics") export(x, label))
        step(paste(label, "da"), analyse(x, label)); step(paste(label, "enrichment"), enrich(x, label)); step(paste(label, "summary"), summarise(x, label, TRUE))
        snap(label); da_tables(x, label)
      }
      note("subtabs", js(x, "Array.from(document.querySelectorAll('a[data-value]')).map(function(a){return a.getAttribute('data-value');}).join('|')"))
      if (grepl("redo", argument)) {
        step("qc", do(setdiff(names_all, "Q-Value Filter"), "first")); rest("first")
        step("late", do("Q-Value Filter", "late")); snap("after-late")
        step("late a second time", do("Q-Value Filter", "again")); marks("again")
        step("qc again", do(setdiff(names_all, "Q-Value Filter"), "redo")); rest("redo")
      } else if (grepl("normal", argument)) {
        marks("before-q"); step("q first", do("Q-Value Filter", "own place")); marks("after-q"); snap("after-q")
        step("qc", do(setdiff(names_all, "Q-Value Filter"), "first")); rest("first")
      } else if (grepl("steps", argument)) {
        least <- if (feature_omic || lane$workflow_type != "DIA") character() else if (limpa) c("Precursor Rollup", "Log2 Matrix", "DPC Quantification") else c("Precursor Rollup", "Imputation", "IQ Protein Rollup")
        step("least qc", if (feature_omic) stages$qc(x) else if (length(least)) do(least, "least") else do("Accession Cleanup", "least")); rest("first")
        for (s in S) if (s[[2L]] != "Q-Value Filter") { step(paste("late", s[[2L]]), do(s[[2L]], "late")); snap(paste0("late-", gsub("[^A-Za-z0-9]+", "-", s[[2L]]))) }
      } else {
        step("qc", stages$qc(x)); rest("first")
        step("again", { go(x, tabs$norm); note("method", js(x, sprintf("(function(){var e=document.getElementById(%s);return e?e.value+' of '+Object.keys(e.selectize?e.selectize.options:{}).join(','):null;})()", q(id("norm", "norm_method")))))
          if (!limpa && omic != "transcriptomics") set(x, id("norm", "norm_method"), if (omic == "proteomics") "none" else "quantile")
          press(x, id("norm", "run_normalization"), "again run", 900); answer("again") }); snap("again-run")
        step("again correlation", if (omic != "transcriptomics") correlation(x, if (omic == "metabolomics") "skip" else "apply", "again")); if (limpa) step("again covariates", covariates(x, "again")); snap("again-correlation")
        step("copy and report without a new analysis", { go(x, tabs$summary); press(x, id("summary", "copy_to_publication"), "stale copy", 300); press(x, id("summary", "generate_report"), "stale report", 900) }); report_link(x, "stale")
      }
    },
    # a normalisation run again with other settings (B) on a finished analysis (A), then redone, and compared with a new project on B
    "audit-second" = {
      part <- strsplit(argument, "-", fixed = TRUE)[[1L]]; A <- part[[2L]]; B <- part[[3L]]; how <- if (omic == "metabolomics") "skip" else "apply"
      marks <- function(label) note(paste(label, "STEPS"), js(x, "Array.from(document.querySelectorAll('[class*=step]')).filter(function(e){return e.checkVisibility()&&(e.innerText||'').trim().length<30;}).map(function(e){return (e.innerText||'').trim()+'='+e.className;}).slice(0,30).join(' ; ')"))
      # the RUV diagnostics in full words, after "Compute" where it is offered
      diagnostics <- function(y, label) {
        go(y, tabs$norm); button <- id("norm", "ruv_diag_compute")
        js(y, "Array.from(document.querySelectorAll('.ruv-diagnostics details')).map(function(e){e.open=true;return 1;}).length"); Sys.sleep(3); settle(y, 60)
        if (isTRUE(js(y, sprintf("(function(){var e=document.getElementById(%s);return !!e;})()", q(button))))) { press(y, button, paste(label, "compute diagnostics"), 600); Sys.sleep(60); settle(y, 120) }
        note(paste(label, "diagnostics"), js(y, sprintf("Array.from(document.querySelectorAll('[id^=\"%s\"]')).filter(function(e){return /assay[0-9]+$/.test(e.id);}).map(function(e){return e.id.replace(/^.*-/,'')+': '+(e.innerText||'');}).join(' ## ')", id("norm", "ruv_diag_"))))
        shot(y, paste0(label, "-diagnostics"), label); probe(y, paste0(label, "-diagnostics"))
      }
      snap <- function(label, y = x) { if (grepl("-diag", argument) && label %in% c("second-ran", "fresh-ran")) return(diagnostics(y, sub("-ran", "", label))); probe(y, label); report_link(y, label); boxes(y, label); tree(y, label); go(y, tabs$summary); note(paste(label, "copy status"), text_of(y, id("summary", "copy_status"))); shot(y, paste0(label, "-summary-page"), label) }
      yes <- function(label) for (i in 1:3) {
        open <- strsplit(open_buttons(x) %||% "", "|", fixed = TRUE)[[1L]]; if (!length(open)) break
        note(paste(label, "window", i), open); chosen <- grep("cancel|keep|close|dismiss|go back|~$", open, ignore.case = TRUE, value = TRUE, invert = TRUE); if (!length(chosen)) break
        press(x, sub("~.*", "", chosen[[1L]]), paste(label, "answer:", sub(".*~", "", chosen[[1L]])), 900)
      }
      choose <- function(y, code) {
        go(y, tabs$norm); if (omic != "transcriptomics" && !limpa) set(y, id("norm", "norm_method"), "none")
        if (code == "0") return(invisible())
        for (one in strsplit(code, "+", fixed = TRUE)[[1L]]) {
          bit <- strsplit(one, ".", fixed = TRUE)[[1L]]
          if (bit[[1L]] == "m") set(y, id("norm", "norm_method"), bit[[2L]])
          if (bit[[1L]] == "i") set(y, id("norm", "apply_itsd"), bit[[2L]] == "TRUE")
          if (bit[[1L]] == "h") { for (assay in c("lcms_pos", "lcms_neg")) js(y, sprintf("(function(){Shiny.setInputValue(%s,%s,{priority:'event'});return true;})()", q(id("norm", paste0("itsd_table_", assay, "_rows_selected"))), jsonlite::toJSON(as.integer(bit[-1L])))); Sys.sleep(2); settle(y, 60) }
          if (bit[[1L]] == "r") set(y, id("norm", "ruv_mode"), bit[[2L]])
          if (bit[[1L]] == "d") { set(y, id("norm", "ruv_design"), bit[[2L]]); if (length(bit) > 2L) { set(y, id("norm", "ruv_k_rule"), "user"); set(y, id("norm", "ruv_k_user"), as.integer(bit[[3L]])) } }
        }
        note("chosen", js(y, sprintf("(function(){return ['ruv_design','ruv_k_rule','ruv_mode'].map(function(n){var e=document.querySelector('input[name=\"%s'+n+'\"]:checked');return n+'='+(e?e.value:null);}).join(' ')+' method='+(document.getElementById(%s)||{}).value+' k='+(document.getElementById(%s)||{}).value;})()", sub("X$", "", id("norm", "X")), q(id("norm", "norm_method")), q(id("norm", "ruv_k_user")))))
      }
      run <- function(y, code, label, look = FALSE) {
        if (grepl("q.skip", code, fixed = TRUE)) how <- "skip"; if (grepl("q.apply", code, fixed = TRUE)) how <- "apply"
        step(paste(label, "run"), { choose(y, code); press(y, id("norm", "run_normalization"), paste(label, "run"), 900); if (grepl("managed", argument) && !limpa) Sys.sleep(150); probe(y, paste0(label, "-run")) }); if (look) snap(paste0(label, "-after-run"), y)
        if (omic != "transcriptomics" && !grepl("q.none", code, fixed = TRUE)) step(paste(label, "correlation"), { correlation(y, how, label); if (grepl("managed", argument) && !limpa) Sys.sleep(60) }); if (look && limpa) snap(paste0(label, "-after-correlation"), y)
        if (limpa) step(paste(label, "covariates"), covariates(y, label)); if (look) snap(paste0(label, "-replaced"), y)
      }
      rest <- function(y, label, render = TRUE) {
        if (grepl("-diag", argument) && label %in% c("second", "fresh")) step(paste(label, "diagnostics"), snap(paste0(label, "-ran"), y))
        step(paste(label, "export"), export(y, label)); step(paste(label, "da"), analyse(y, label))
        step(paste(label, "enrichment"), enrich(y, label)); step(paste(label, "summary"), summarise(y, label, render)); snap(label, y); da_tables(y, label)
      }
      stale <- function(label) { step(paste(label, "copy and report"), { go(x, tabs$summary); press(x, id("summary", "save_workflow_args"), paste(label, "save"), 300); press(x, id("summary", "copy_to_publication"), paste(label, "copy"), 300); press(x, id("summary", "generate_report"), paste(label, "report"), 900) }); report_link(x, label) }
      seen <- function(y, label, from) note(paste0("PRESS ", label), list(control = list(visible = TRUE), seen = jsonlite::fromJSON(js(y, sprintf("JSON.stringify({messages:window.__ve.n.filter(function(m){return m.t>=%s;}).map(function(m){return (m.kind?'['+m.kind+'] ':'')+m.text;}),modals:[]})", format(from, scientific = FALSE, digits = 15))), simplifyVector = FALSE)))
      twice <- function(y, button, label) { js(y, listener); from <- js(y, "Date.now()"); js(y, sprintf("(function(){var e=document.getElementById(%s);e.click();e.click();return true;})()", q(button))); Sys.sleep(3); settle(y, 120); seen(y, label, from) }
      # presses the button and stops the n-th worker process that starts after it (as the system would, for want of memory)
      stopped <- function(y, button, nth, label) {
        js(y, listener); from <- js(y, "Date.now()"); app <- ps::ps_handle(managed$process$get_pid())
        kids <- function() Filter(function(p) identical(tryCatch(ps::ps_ppid(p), error = function(e) NULL), ps::ps_pid(app)) && grepl("workflowWorkerMain", tryCatch(paste(ps::ps_cmdline(p), collapse = " "), error = function(e) "")), tryCatch(ps::ps_children(app), error = function(e) list()))
        key <- function(p) paste(ps::ps_pid(p), format(ps::ps_create_time(p), "%H%M%OS3")); known <- vapply(kids(), key, "")
        js(y, sprintf("(function(){document.getElementById(%s).click();return true;})()", q(button))); met <- character(); end <- Sys.time() + 420; done <- FALSE
        while (Sys.time() < end && !done) { for (p in kids()) { k <- tryCatch(key(p), error = function(e) NULL); if (is.null(k) || k %in% c(known, met)) next
          met <- c(met, k); command <- tryCatch(paste(ps::ps_cmdline(p), collapse = " "), error = function(e) ""); note(paste(label, "worker", length(met)), substr(command, 1, 300))
          if (length(met) == nth) { Sys.sleep(1); try(for (one in ps::ps_children(p, recursive = TRUE)) try(ps::ps_kill(one), silent = TRUE), silent = TRUE); note(paste(label, "killed"), tryCatch({ ps::ps_kill(p); "yes" }, error = function(e) conditionMessage(e))); done <- TRUE } }; Sys.sleep(0.1) }
        Sys.sleep(25); settle(y, 120); seen(y, label, from)
      }
      broken <- function(y, how, code, label) step(label, {
        bit <- strsplit(how, ".", fixed = TRUE)[[1L]]; choose(y, code)
        if (bit[[1L]] == "s") { set(y, id("norm", "ruv_k_user"), as.integer(bit[[2L]])); if (limpa) { correlation(y, "apply", label); covariates(y, label) } else press(y, id("norm", "run_normalization"), paste(label, "run"), 600) }
        if (bit[[1L]] == "k") stopped(y, id("norm", "run_normalization"), as.integer(bit[[2L]]), paste(label, "run"))
        if (bit[[1L]] == "c") { tab(y, id("norm", "norm_qc_tabs"), "Correlation Filtering"); stopped(y, id("norm", "apply_correlation_filter"), as.integer(bit[[2L]]), paste(label, "correlation")) }
        if (bit[[1L]] == "v") { tab(y, id("norm", "norm_qc_tabs"), "Correlation Filtering"); stopped(y, id("norm", "apply_ruv_covariates"), as.integer(bit[[2L]]), paste(label, "covariates")) }
      })
      step("qc", stages$qc(x))
      if (grepl("-early", argument)) {
        if (part[[1L]] == "fail") { broken(x, part[[4L]], A, "early"); snap("early-broken"); stale("early") }
        else { step("early reset", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "early reset without a run", 300); probe(x, "early-none-1"); press(x, id("norm", "reset_normalization"), "early reset without a run, again", 300); probe(x, "early-none-2") }); run(x, A, "early"); step("early reset", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "early reset, nothing analysed", 300); probe(x, "early-run-1"); press(x, id("norm", "reset_normalization"), "early reset, nothing analysed, again", 300) }); snap("early-reset") }
      }
      # a program of actions, then the whole analysis and its files; the same for a new project with the final settings only
      if (part[[1L]] == "line") {
        page <- function(y, label) {
          go(y, tabs$norm); root <- sub("-X$", "", id("norm", "X"))
          js(y, "Array.from(document.querySelectorAll('.ruv-diagnostics details')).map(function(e){e.open=true;return 1;}).length"); Sys.sleep(3); settle(y, 90)
          value <- js(y, sprintf("JSON.stringify({diagnostics:Array.from(document.querySelectorAll('.ruv-diagnostics')).map(function(e){return (e.textContent||'').replace(/\\s+/g,' ').trim();}),visible:Array.from(document.querySelectorAll('.ruv-diagnostics')).map(function(e){return e.checkVisibility();}),outputs:Array.from(document.querySelectorAll('[id^=\"%s-\"].shiny-bound-output')).map(function(e){return [e.id.replace(/^.*-norm-/,''),(e.textContent||'').replace(/\\s+/g,' ').trim().slice(0,3000),e.querySelectorAll('img').length];})})", root))
          writeLines(as.character(value), file.path(out, paste0("page-", label, ".json")))
        }
        finalize_anyway <- function(y, label) {
          press(y, id("qc", "s4_finalize-finalize_qc"), paste(label, "Finalize QC"), 300)
          open <- strsplit(js(y, "Array.from(document.querySelectorAll('.modal button')).filter(function(b){return b.checkVisibility();}).map(function(b){return b.id+'~'+b.innerText.trim();}).join('|')") %||% "", "|", fixed = TRUE)[[1L]]
          go_on <- grep("anyway", open, value = TRUE); if (length(go_on)) press(y, sub("~.*", "", go_on[[1L]]), paste(label, "Finish anyway"), 300)
        }
        play <- function(y, program, name) {
          tokens <- strsplit(program, ",", fixed = TRUE)[[1L]]
          for (i in seq_along(tokens)) {
            token <- tokens[[i]]; label <- sprintf("%s%d", name, i); uxProgress("## %s %s", label, token); note(paste(label, "TOKEN"), token)
            if (token == "R") step(paste(label, "reset"), { go(y, tabs$norm); press(y, id("norm", "reset_normalization"), paste(label, "reset"), 300) })
            else if (grepl("^U[.]", token)) step(paste(label, "undo"), { qc_tab(y, last_qc[[1L]], last_qc[[2L]]); undo_until(y, id("qc", last_qc[[3L]]), NULL, paste0(label, "-undo"), as.integer(sub("U.", "", token, fixed = TRUE))) })
            else if (grepl("^W[.]", token)) { # one Undo at a time; at each point Save, Copy and Report, and what the project then says
              before <- NULL
              for (k in seq_len(as.integer(sub("W.", "", token, fixed = TRUE)))) {
                here <- sprintf("%su%d", label, k)
                step(paste(here, "undo"), { qc_tab(y, last_qc[[1L]], last_qc[[2L]]); undo(y, id("qc", last_qc[[3L]]), paste(here, "undo")) }); now <- probe(y, here)
                if (identical(history(now), before)) break
                before <- history(now); step(paste(here, "da"), analyse(y, here)); step(paste(here, "summary"), summarise(y, here, TRUE)); try(tree(y, here)); step(paste(here, "page"), page(y, here)); probe(y, paste0(here, "-saved"))
              }
            }
            else if (token %in% c("S", "F")) step(paste(label, "correlation"), correlation(y, if (token == "S") "skip" else "apply", label))
            else if (token == "G") step(paste(label, "diagnostics"), diagnostics(y, label))
            else if (token == "D") { step(paste(label, "da"), analyse(y, label)); step(paste(label, "enrichment"), enrich(y, label)); step(paste(label, "summary"), summarise(y, label, FALSE)) }
            else if (token == "E") step(paste(label, "export"), export(y, label))
            else if (token == "L") { step(paste(label, "load"), load_session(y, label)); open <- strsplit(open_buttons(y) %||% "", "|", fixed = TRUE)[[1L]]; chosen <- grep("cancel|keep|close|dismiss|go back|~$", open, ignore.case = TRUE, value = TRUE, invert = TRUE); if (length(chosen)) press(y, sub("~.*", "", chosen[[1L]]), paste(label, "answer:", sub(".*~", "", chosen[[1L]])), 900) }
            else if (token == "O") step(paste(label, "close and open again"), { stop_app(y); app_tree <<- package; start(y); reopen_project(y) })
            else if (grepl("^B[.][0-9a-f]{40}$", token)) step(paste(label, "close and open in another version"), { stop_app(y); app_tree <<- old_tree(sub("^B[.]", "", token)); start(y); reopen_project(y) })
            else if (token %in% c("X", "Y")) step(paste(label, "design saved again"), { # X: one sample taken out first; Y: as it is
              go(y, design_tab)
              if (token == "X") {
                note(paste(label, "sample taken out"), js(y, sprintf("(function(){var e=document.getElementById(%s);if(!e||!e.selectize){return null;}var k=Object.keys(e.selectize.options).filter(function(v){return v;});e.selectize.setValue([k[0]]);return k[0];})()", q(id("design", "builder-samples_to_remove"))))); settle(y)
                press(y, id("design", "builder-remove_samples"), paste(label, "remove one sample"), 120)
              }
              save_design(y, label)
            })
            else if (token == "P") step(paste(label, "duplicates and finalize"), { # the two last Quality Control steps
              qc_tab(y, "", if (omic == "transcriptomics") "Duplicate Genes" else "Duplicate Resolution"); press(y, id("qc", "duplicates-detect_duplicates"), paste(label, "Detect Duplicates"), 300)
              press(y, id("qc", "duplicates-resolve_duplicates"), paste(label, "Resolve Duplicates"), 300)
              qc_tab(y, "", "Finalize QC"); finalize_anyway(y, label)
            })
            else if (token == "Z") step(paste(label, "finalize"), { qc_tab(y, "", "Finalize QC"); finalize_anyway(y, label) })
            else if (token == "J") step(paste(label, "filter again"), { trx <- omic == "transcriptomics"; qc_tab(y, "", if (trx) "Expression Filter" else "Intensity Filter"); press(y, id("qc", if (trx) "filter-apply_filter" else "intensity-apply_filter"), paste(label, "Apply Filter"), 600) })
            else if (token == "K") step(paste(label, "duplicates again"), { qc_tab(y, "", if (omic == "transcriptomics") "Duplicate Genes" else "Duplicate Resolution"); press(y, id("qc", "duplicates-detect_duplicates"), paste(label, "Detect Duplicates"), 300); press(y, id("qc", "duplicates-resolve_duplicates"), paste(label, "Resolve Duplicates"), 300) })
            else if (grepl("^H[.]", token)) step(paste(label, "filter at another threshold"), { go(y, tabs$norm); tab(y, id("norm", "norm_qc_tabs"), "Correlation Filtering"); correlation(y, "apply", label, as.numeric(sub("^H[.]", "", token))) })
            else if (token == "A") step(paste(label, "replay"), { source("tests/ux-verify-e/replay-check.R", local = globalenv()); folder <- dirname(dirname(dirname(list.files(y$project_root, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))); capture <- utils::capture.output(replay_check(folder, label, omicGuiConfig(omic)$binding$binding, file.path(out, paste0("record-", label, ".json")))); writeLines(capture, file.path(out, paste0("replay-", label, ".txt"))); for (l in capture) note(paste(label, "REPLAY"), l) })
            else if (token == "Q") step(paste(label, "qc"), stages$qc(y))
            else if (token == "V") step(paste(label, "save, copy and report only"), summarise(y, label, TRUE))
            else run(y, token, label)
            probe(y, paste0(label, "-done")); step(paste(label, "page"), page(y, label))
          }
        }
        finish <- function(y, label) { rest(y, label); step(paste(label, "page"), page(y, label)) }
        play(x, A, "p"); finish(x, "second"); step("copy folder", tree(x, "second")); stop_app(x)
        app_tree <<- package; y <- context("aud_fresh"); step("fresh prepare", prepare(y)); step("fresh qc", stages$qc(y)); play(y, B, "f"); finish(y, "fresh"); stop_app(y)
        return(invisible())
      }
      run(x, A, "first"); rest(x, "first"); marks("first")
      if (part[[1L]] %in% c("other", "direct")) {
        if (part[[1L]] == "direct") { step("second direct covariates", { choose(x, B); covariates(x, "second") }); snap("second-replaced") } else run(x, B, "second", TRUE); marks("second"); stale("between"); tree(x, "between"); rest(x, "second"); stop_app(x)
        y <- context("aud_fresh"); step("fresh prepare", prepare(y)); step("fresh qc", stages$qc(y)); run(y, B, "fresh"); rest(y, "fresh"); stop_app(y)
      } else if (part[[1L]] == "fail") {
        broken(x, part[[4L]], B, "broken"); snap("broken"); marks("broken"); stale("broken"); tree(x, "between")
        # going on from the saved table, as a person who does not press Run again
        if (grepl("-go", argument)) { bit <- substr(part[[4L]], 1L, 1L); if (omic != "transcriptomics" && bit != "v") { step("went correlation", correlation(x, how, "went")); Sys.sleep(45) }; if (limpa && bit != "v") step("went covariates", covariates(x, "went")); rest(x, "went") }
        note("page of the normalisation", { go(x, tabs$norm); text_of(x, sub("-X$", "", id("norm", "X"))) })
        run(x, B, "second"); rest(x, "second"); stop_app(x)
        y <- context("aud_fresh"); step("fresh prepare", prepare(y)); step("fresh qc", stages$qc(y)); run(y, B, "fresh"); rest(y, "fresh"); stop_app(y)
      } else if (part[[1L]] == "reset") {
        step("double reset", { go(x, tabs$norm); twice(x, id("norm", "reset_normalization"), "double reset") }); snap("after-reset"); marks("reset"); stale("reset"); tree(x, "between")
        step("reset again", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset again", 300) }); snap("after-reset-again")
        step("da after reset", analyse(x, "after-reset"))
        run(x, B, "second"); rest(x, "second"); stop_app(x)
        y <- context("aud_fresh"); step("fresh prepare", prepare(y)); step("fresh qc", stages$qc(y)); run(y, B, "fresh"); rest(y, "fresh"); stop_app(y)
      } else if (part[[1L]] == "resetload") {
        step("reset", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset", 300) }); snap("after-reset"); marks("reset"); stale("reset")
        if (omic != "transcriptomics") { step("load", load_session(x, "loaded")); yes("loaded"); snap("loaded"); marks("loaded"); stale("loaded"); rest(x, "afterload") }
        step("reset after load", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset after load", 300); snap("load-reset"); go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset after load, again", 300); snap("load-reset-again") })
        step("undo after two resets", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo-after-resets", 6L) }); step("reset after undo", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset after undo", 300); probe(x, "reset-after-undo") })
        step("qc again", stages$qc(x)); step("reset after qc", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset after qc", 300); probe(x, "reset-after-qc") })
        run(x, B, "second"); rest(x, "second"); stop_app(x)
        y <- context("aud_fresh"); step("fresh prepare", prepare(y)); step("fresh qc", stages$qc(y)); run(y, B, "fresh"); rest(y, "fresh"); stop_app(y)
      } else if (part[[1L]] == "same") {
        if (omic != "transcriptomics") { step("same correlation", correlation(x, how, "same")); snap("same-after-correlation"); if (limpa) { step("same covariates", covariates(x, "same")); snap("same-after-covariates") } }
        stale("same"); run(x, A, "repeat", TRUE); stale("repeat"); rest(x, "redone"); 
        step("reset", { go(x, tabs$norm); press(x, id("norm", "reset_normalization"), "reset", 300) }); snap("after-reset"); marks("reset"); stale("reset"); step("da after reset", analyse(x, "after-reset"))
        run(x, A, "last"); rest(x, "last")
      } else {
        step("load", load_session(x, "loaded")); yes("loaded"); snap("loaded"); stale("loaded")
        rest(x, "afterload"); step("load again", load_session(x, "loaded2")); yes("loaded2"); snap("loaded2")
        run(x, B, "second", TRUE); stale("between"); rest(x, "second")
      }
    },
    # as audit-fasta, with groups the cleanup resolves by the FASTA file; the steps set aside are done again, and compared with a new project on the changed file
    "audit-ranks" = {
      first_run(x, "first", "skip", FALSE); state_check(x, "first"); files(x, "first"); da_tables(x, "first")
      step("changed fasta", {
        own <- dirname(list.files(x$project_root, "^data_cln\\.tab$", recursive = TRUE, full.names = TRUE)[[1L]])
        folder <- file.path(dirname(dirname(own)), "own-design-copy"); dir.create(folder)
        file.copy(list.files(own, "^(design_matrix|data_cln.*|contrast_strings|column_mapping|config)\\.(tab|txt|json|ini)$", full.names = TRUE), folder)
        file.copy(rank_fasta(TRUE), file.path(folder, "proteins.fasta"))
        go(x, design_tab); press(x, id("design", "show_import_modal"), "fasta Import Existing Design", 120)
        set(x, id("design", "import_dir_text"), folder); press(x, id("design", "confirm_import"), "fasta Import", 600)
        if (grepl("confirm_design_resave", open_buttons(x) %||% "")) press(x, id("design", "confirm_design_resave"), "fasta Save", 600)
      }); state_check(x, "after-import")
      again <- if (limpa) list(c("peptide", "Peptide Accession Cleanup", "peptide_qc-accession_cleanup-apply_peptide_accession"), c("protein", "DPC Quantification", "protein_qc-dpc_quant-apply_dpc_quant"),
        c("protein", "Between-Sample Normalisation", "protein_qc-normalisation-apply_protein_normalisation"), c("protein", "Peptide Count Filter", "protein_qc-peptide_count-apply_peptide_count")) else
        list(c("protein", "Accession Cleanup", "protein_qc-cleanup-apply_accession_cleanup"), c("protein", "Protein Intensity Filter", "protein_qc-intensity_filter-apply_protein_intensity_filter"),
        c("protein", "Duplicate Removal", "protein_qc-duplicate_removal-apply_duplicate_removal"), c("protein", "Protein Replicate Filter", "protein_qc-replicate_filter-apply_protein_replicate_filter"))
      step("redo qc", for (one in again) { qc_tab(x, one[[1L]], one[[2L]]); press(x, id("qc", one[[3L]]), paste("redo", one[[2L]]), 600); probe(x, paste("redo", gsub(" ", "-", one[[2L]]))) })
      step("redo normalise", normalise(x, "skip", "redo")); if (limpa) step("redo covariates", covariates(x, "redo"))
      step("redo da", analyse(x, "redo")); step("redo summary", summarise(x, "redo", TRUE)); state_check(x, "redo"); files(x, "redo"); da_tables(x, "redo")
      stop_app(x); y <- context("aud_fresh"); step("fresh prepare", prepare(y)); first_run(y, "fresh", "skip", TRUE); files(y, "fresh"); da_tables(y, "fresh"); stop_app(y)
    },
    # an import cancelled after an Undo: the differential analysis the Undo took away must not come back
    "audit-stale" = {
      first_run(x, "first", "skip", FALSE); state_check(x, "first")
      cancel <- function(label) {
        go(x, import_tab); with_seed(other_seed("other"), try(h$e2e_upload_lane_inputs(x$driver, lane))); settle(x, 120)
        set(x, id("import", "mixed_species_fasta"), TRUE); settle(x, 60)
        press(x, import_button(x), paste0(label, ": import button"), 300); press(x, id("import", "reimport_confirm"), paste0(label, ": start again"), 600)
        press(x, id("import", "cancel_organism"), paste0(label, ": Cancel"), 300)
        go(x, tabs$da); shot(x, paste0(label, "-da"), "differential abundance page after the cancelled import"); note(paste(label, "da page"), text_of(x, id("da", "da_status")))
      }
      step("undo one", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), "undo 1") }); probe(x, "undone-1")
      step("cancel one", cancel("one")); state_check(x, "cancelled-1")
      step("undo more", { for (i in 2:3) { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo(x, id("qc", last_qc[[3L]]), paste("undo", i)) } }); probe(x, "undone-3")
      step("cancel three", cancel("three")); state_check(x, "cancelled-3")
      step("again", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); press(x, id("qc", last_qc[[5L]]), "apply again", 600); normalise(x, "skip", "again"); if (limpa) covariates(x, "again"); analyse(x, "again") }); probe(x, "again"); da_tables(x, "again")
    },
    # the report link after the files were copied a second time, without a new report
    "audit-copy" = {
      first_run(x, "first"); report_link(x, "first")
      step("second copy", summarise(x, "second", FALSE)); report_link(x, "second"); go(x, tabs$summary); shot(x, "second-copy", "summary page after the second copy"); files(x, "second")
      note("summary page", js(x, "Array.from(document.querySelectorAll('.tab-pane.active')).map(function(e){return e.innerText;}).pop().replace(/\\s+/g,' ').slice(0,1500)"))
    },
    # a second file that cannot be read, right after the design is saved: does the app stay open, and is the project kept?
    "audit-unreadable" = {
      probe(x, "before")
      path <- h$e2e_lane_seed_path(lane); folder <- file.path(tempdir(), "unreadable"); dir.create(folder); other <- file.path(folder, basename(path))
      if (argument == "binary") other <- other_seed("binary")
      if (argument == "xlsx") { one <- tempfile(fileext = ".xlsx"); openxlsx::write.xlsx(utils::read.delim(path, check.names = FALSE), one); file.copy(one, other) }
      if (argument == "latin1") { lines <- readLines(path, warn = FALSE); lines[[1L]] <- sub("^([^\t,]+)", "Verbindung (\u00b5M)", lines[[1L]]); con <- file(other, "wb"); writeBin(charToRaw(iconv(paste0(paste(lines, collapse = "\n"), "\n"), "UTF-8", "latin1")), con); close(con) }
      step("unreadable", { go(x, import_tab); note("upload", tryCatch({ with_seed(other, h$e2e_upload_lane_inputs(x$driver, lane)); "done" }, error = function(e) substr(iconv(conditionMessage(e), "UTF-8", "UTF-8", sub = "?"), 1, 200))); settle(x, 60) })
      note("page after the upload", tryCatch(js(x, "(function(){var d=document.getElementById('shiny-disconnected-overlay');return JSON.stringify({connected:!!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected()),overlay:!!d});})()"), error = function(e) "no answer from the page"))
      try(shot(x, "after-upload", "after the upload")); probe(x, "after-upload")
      press(x, import_button(x), "import button", 300); press(x, id("import", "reimport_confirm"), "start again", 600)
      try(shot(x, "after-confirm", "after the confirmation")); probe(x, "after-confirm")
    },
    # a design folder saved from data without an annotation column, or with an emptied entry of column_mapping.json, opened in a new project
    "audit-noann" = {
      y <- context("aud_donor"); step("donor setup", { start(y); stages$setup(y) })
      if (argument == "none") step("donor import without annotation", {
        reduced <- function(path) {
          table <- utils::read.table(path, header = TRUE, sep = if (grepl("csv$", path)) "," else "\t", quote = "\"", check.names = FALSE, comment.char = "", colClasses = "character")
          note(paste("columns of", basename(path)), paste(names(table), collapse = " | "))
          table <- table[setdiff(names(table), c("LipidClass", "GeneName"))]
          folder <- file.path(tempdir(), "no-annotation"); dir.create(folder, showWarnings = FALSE); other <- file.path(folder, basename(path))
          utils::write.table(table, other, sep = if (grepl("csv$", path)) "," else "\t", quote = FALSE, row.names = FALSE); other
        }
        first <- reduced(h$e2e_lane_seed_path(lane))
        if (omic == "transcriptomics") h$e2e_upload_file(y$driver, id("import", "assay1_file_std"), first) else {
          with_seed(first, h$e2e_upload_lane_inputs(y$driver, lane))
          if (!is.null(lane$assay2_file)) h$e2e_upload_file(y$driver, id("import", "assay2_file_std"), reduced(file.path(h$.e2e_fixture_root(), lane$fixture_dir, lane$assay2_file)))
        }
        settle(y, 60); note("annotation chosen", js(y, sprintf("'['+document.getElementById(%s).value+']'", q(id("import", "annotation_col")))))
        press(y, import_button(y), "import without annotation", 300); shot(y, "donor-import", "import without an annotation column"); probe(y, "donor-import")
        if (omic == "transcriptomics") { stop_app(y); start(x); return(invisible()) }
      }) else step("donor import", stages$import(y))
      step("donor design", stages$design(y)); probe(y, "donor-design")
      folder <- dirname(list.files(y$project_root, "^assay_manifest\\.txt$", recursive = TRUE, full.names = TRUE))[[1L]]
      if (argument == "none") { first_run(y, "donor", "skip", FALSE); da_tables(y, "donor") }
      stop_app(y)
      file <- file.path(folder, "column_mapping.json"); mapping <- jsonlite::read_json(file); note("mapping", paste(readLines(file), collapse = " "))
      key <- if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"
      drop <- switch(argument, noid = key, nosamples = "sample_columns", noannotation = "annotation_col", character())
      if (length(drop)) { mapping[[drop]] <- structure(list(), names = character()); jsonlite::write_json(mapping, file, auto_unbox = TRUE); note("mapping changed", paste(readLines(file), collapse = " ")) }
      step("new project", { start(x); stages$setup(x) })
      step("open the folder", foreign_import(x, folder, "opened")); probe(x, "opened")
      if (argument == "none") { first_run(x, "again", "skip", FALSE); da_tables(x, "again") } else { step("qc", stages$qc(x)); probe(x, "opened-qc") }
    },
    # every protein step undone, then only the duplicate and replicate steps applied again: what do the parameters and the report say?
    "audit-settings" = {
      words <- function(label) {
        for (f in list.files(x$project_root, "^(study_parameters\\.txt|analysis_record\\.json|config\\.ini)$", recursive = TRUE, full.names = TRUE))
          if (grepl("scripts", f)) file.copy(f, file.path(out, paste0("words-", label, "-", basename(f), if (grepl("txt$", f)) "" else ".txt")), overwrite = TRUE)
        all <- list.files(x$project_root, "_report_.*\\.docx$", recursive = TRUE, full.names = TRUE)
        note(paste(label, "reports"), paste(substring(all, nchar(x$project_root) + 2L), format(file.mtime(all), "%H:%M:%S")))
        for (f in all[order(file.mtime(all), decreasing = TRUE)][1L])
          if (!is.na(f)) rmarkdown::pandoc_convert(normalizePath(f), to = "plain", output = file.path(normalizePath(out), paste0("words-", label, "-report.txt")), options = "--wrap=none")
      }
      first_run(x, "first"); words("first")
      step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), "protein_accession_cleaned", "undo", 10L) }); probe(x, "undone")
      step("again", { qc_tab(x, "protein", "Duplicate Removal"); press(x, id("qc", "protein_qc-duplicate_removal-apply_duplicate_removal"), "duplicates again", 600)
        qc_tab(x, "protein", "Protein Replicate Filter"); press(x, id("qc", last_qc[[5L]]), "replicates again", 600); probe(x, "again-qc") })
      step("normalise", normalise(x, "skip", "again")); step("export", export(x, "again")); step("da", analyse(x, "again")); step("summary", summarise(x, "again", TRUE)); words("again"); probe(x, "again")
    },
    "audit-load" = {
      first_run(x, "first", "skip", FALSE)
      if (grepl("undo", argument)) step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), last_qc[[4L]], "undo", 6L) })
      else step("second import", { second_import(x, "same"); probe(x, "after-import") })
      step("load the earlier export", load_session(x, "loaded"))
      step("analyse", analyse(x, "loaded"))
    },
    "audit-managed" = {
      first_run(x, "first", "apply", FALSE)
      step("stricter", stricter(x, "stricter"))
      later_buttons(x, "stale")
      step("right", { normalise(x, "apply", "right"); if (limpa) covariates(x, "right"); analyse(x, "right"); summarise(x, "right", TRUE) })
      step("second import", second_import(x, "same")); probe(x, "after-import")
      step("design", stages$design(x)); first_run(x, "redo", "apply", FALSE)
    },
    "audit-old" = {
      step("qc", stages$qc(x)); probe(x, "qc")
      step("normalise", normalise(x, "apply"))
      if (grepl("undone", argument)) {
        step("undo everything", undo_everything(x))
        step("normalise floor", normalise(x, "skip", "floor"))
        if (limpa) step("covariates", covariates(x, "floor"))
      } else {
        step("stricter", stricter(x, "stricter"))
        if (limpa) step("covariates", covariates(x, "old")) else step("correlation", correlation(x, "skip", "old"))
      }
      step("export", export(x, "old")); step("da", analyse(x, "old")); step("summary", summarise(x, "old", FALSE))
      tree(x, "old"); stop_app(x)
      app_tree <<- package
      step("new version", { start(x); reopen_project(x); probe(x, "reopened") })
      step("load", load_session(x, "new")); shot(x, "new-loaded", "loaded in the new version"); note("alerts", visible_alerts(x))
      step("da", analyse(x, "new")); step("enrichment", enrich(x, "new")); step("summary", summarise(x, "new", TRUE))
      step("export", export(x, "new"))
      if (limpa) step("covariates", covariates(x, "new"))
      step("normalise", normalise(x, "apply", "repair")); if (limpa) step("covariates", covariates(x, "repair"))
      step("da", analyse(x, "repair")); step("summary", summarise(x, "repair", FALSE))
      step("undo", { qc_tab(x, last_qc[[1L]], last_qc[[2L]]); undo_until(x, id("qc", last_qc[[3L]]), NULL, "new-undo", 20L) })
    },
    stop("unknown case"))
}

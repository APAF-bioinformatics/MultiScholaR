twelve <- function() stats::setNames(group12, runs12)
rename_one <- function(x, from, to) { set(x, b("main_tabs"), "Rename Samples"); pick(x, b("sample_to_rename"), from, FALSE); set(x, b("new_sample_name"), to); press(x, b("rename_sample")) }
reset <- function(x, scope) { set(x, b("main_tabs"), "Settings"); pick(x, b("reset_scope"), scope, FALSE); press(x, b("reset_changes")); say(x, paste("reset question:", scope)); press(x, b("confirm_reset")); say(x, paste("after reset:", scope)) }
table_file <- function() {
  if (omic != "transcriptomics") return(feature_table(file.path(files, "table_A.txt")))
  set.seed(11); n <- 400; mu <- 2^runif(n, 4, 11); up <- c(rep(2.5, 40), rep(1, n - 40))
  m <- sapply(1:12, function(i) rnbinom(n, mu = mu * (if (group12[i] == "KO") up else 1), size = 20)); colnames(m) <- runs12
  p <- file.path(files, "counts_A.tsv"); utils::write.table(data.frame(GeneID = sprintf("TRXG%05d", seq_len(n)), GeneName = sprintf("SYM%05d", seq_len(n)), m), p, sep = "\t", row.names = FALSE, quote = FALSE); p
}

case_rename <- function() {      # design-01, design-05, lipid-15, metabA-16 and 17
  x <- new_app("rename"); on.exit(close_app(x))
  import_table(x, table_file()); say(x, "imported"); design_tab(x)
  step("reset Sample Names Only with groups assigned", { assign_groups(x, twelve()); rec("design table before the reset", table = table_text(x)); reset(x, "sample_names"); rec("design table after 'Sample Names Only'", table = table_text(x)) })
  step("one sample renamed, then saved", {
    rename_one(x, "KO_1", "Mutant_1"); say(x, "renamed KO_1 to Mutant_1"); g <- twelve(); names(g)[1] <- "Mutant_1"; assign_groups(x, g); contrast(x)
    rec("design table before the save", table = table_text(x)); save_design(x, "save with one renamed sample", TRUE); status(x, "after the save with one renamed sample") })
  step("renamed back, then saved", { rename_one(x, "Mutant_1", "KO_1"); save_design(x, "save after renaming back"); status(x, "after the save with the old name back") })
  step("renamed after a good save", { rename_one(x, "KO_2", "Mutant_2"); save_design(x, "second save with a renamed sample"); status(x, "after it"); rename_one(x, "Mutant_2", "KO_2") })
  step("a sample removed, saved, All Changes, saved", {
    set(x, b("main_tabs"), "Remove Samples"); pick(x, b("samples_to_remove"), "KO_6"); press(x, b("remove_samples")); say(x, "removed KO_6"); save_design(x, "save without KO_6"); status(x, "after the save without KO_6")
    reset(x, "all"); rec("after All Changes", table = table_text(x), runs = options_of(x, b("selected_runs")), removed = text(x, b("removed_samples_display")))
    g <- twelve(); runs <- options_of(x, b("selected_runs")); g <- g[vapply(names(g), function(r) grepl(paste0("\"", r, "\""), runs), NA)]
    assign_groups(x, g); contrast(x); save_design(x, "save after All Changes", TRUE); status(x, "after the save after All Changes") })
  step("way out: Removed Samples Only", { reset(x, "removed_samples"); rec("runs offered", runs = options_of(x, b("selected_runs")), table = table_text(x)); save_design(x, "save after Removed Samples Only") })
  step("way out: import the data again", { tab(x, "import"); h$e2e_click_testid(x$d, paste0(prefix, "-import-process"), timeout = 60000L); say(x, "imported again", wait = 60000); design_tab(x); say(x, "design page after importing again")
    rec("after importing again", runs = options_of(x, b("selected_runs")), table = table_text(x)); assign_groups(x, twelve()); contrast(x); save_design(x, "save after importing again"); status(x, "after the save after importing again") })
  step("bulk rename to equal names", {
    set(x, b("main_tabs"), "Rename Samples"); pick(x, b("samples_to_transform"), runs12[1:6]); press(x, b("bulk_rename")); say(x, "bulk rename pressed"); rec("after the bulk rename", table = table_text(x), rename_box = options_of(x, b("sample_to_rename")))
    save_design(x, "save with equal names"); rename_one(x, "KO", "KO_x"); say(x, "followed the advice: renamed KO to KO_x"); rec("after following the advice", table = table_text(x)); save_design(x, "save after following the advice") })
}

design_with_batch <- function(x, formula, groups = twelve(), batches = stats::setNames(batch12, runs12)) {
  design_tab(x); assign_groups(x, groups); assign_batches(x, batches); say(x, "batches typed"); contrast(x); if (!is.null(formula)) formula_tab(x, formula)
  save_design(x, "design saved", TRUE); until(x, "design"); rec("design table saved", table = table_text(x))
}
BATCHED <- "~ 0 + group + batch"
case_model <- function() {       # design-02, design-06
  prot <- omic == "proteomics"
  lane <- if (prot) h$read_e2e_manifest()[["prot_lfq"]]
  load_data <- function(x) if (prot) { h$e2e_upload_lane_inputs(x$d, lane); h$e2e_click_process_import(x$d, omic); until(x, "import") } else import_table(x, table_file())
  ten <- c(paste0("KO_", 1:5), paste0("WT_", 1:5)); six <- stats::setNames(rep(c("KO", "WT"), each = 5), ten); six_batch <- stats::setNames(c(1, 1, 2, 2, 3, 1, 2, 3, 3, 3), ten)
  g <- if (prot) six else twelve(); k <- if (prot) six_batch else stats::setNames(batch12, runs12)
  real <- function(x, v) { design_tab(x); o <- h$e2e_selectize_option_values(x$d, b("selected_runs"), timeout = 30000L); names(v) <- h$e2e_match_available_values(names(v), o); rec("run names used for the design", used = as.list(names(v))); v }
  saved <- file.path(tempdir(), "saved-folder"); only <- file.path(tempdir(), "design-file-only"); dir.create(only)
  step("session A: formula with batch typed on the Design page, analysis page untouched", {
    x <- new_app("A"); tryCatch({
      load_data(x); say(x, "imported"); g <- real(x, g); k <- real(x, k); design_with_batch(x, BATCHED, g, k)
      file.copy(x$paths$source_dir, tempdir(), recursive = TRUE); file.rename(file.path(tempdir(), basename(x$paths$source_dir)), saved)
      utils::write.table(data.frame(Run = names(g), group = unname(g), batch = unname(k[names(g)]), replicates = stats::ave(seq_along(g), g, FUN = seq_along)), file.path(only, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
      if (file.exists(file.path(saved, "contrast_strings.tab"))) file.copy(file.path(saved, "contrast_strings.tab"), only)
      rec("the saved folder", files = as.list(list.files(saved)), design = as.list(readLines(file.path(saved, "design_matrix.tab"))[1:3]), config = as.list(grep("formula", if (file.exists(file.path(saved, "config.ini"))) readLines(file.path(saved, "config.ini")) else "", value = TRUE)))
      qc_norm(x); say(x, "normalised"); run_da(x, "A1 box untouched"); report(x, "A1")
      da_tab(x); set(x, id("da", "formula_string"), BATCHED); run_da(x, "A2 batch typed on the analysis page"); report(x, "A2")
    }, finally = close_app(x)) })
  step("session B: the same design, Load Filtered Session pressed before the run", {
    x <- new_app("B"); tryCatch({
      load_data(x); design_with_batch(x, BATCHED, real(x, g), real(x, k)); qc_norm(x); da_tab(x); rec("B box before Load", box = value(x, id("da", "formula_string")))
      h$e2e_click_da_load_session(x$d, omic, timeout = 60000L); say(x, "B after Load Filtered Session", TRUE, wait = 120000, duration = 3000); rec("B box after Load", box = value(x, id("da", "formula_string")))
      run_da(x, "B1 after Load, box untouched")
      design_tab(x); formula_tab(x, "~ 0 + group"); save_design(x, "B formula alone changed to group only"); formula_tab(x, BATCHED); save_design(x, "B formula alone changed back to batch"); da_tab(x); say(x, "B analysis page after the later saves"); rec("B box after a later save of the formula", box = value(x, id("da", "formula_string")))
    }, finally = close_app(x)) })
  step("session C: the saved folder opened in a new project", {
    x <- new_app("C"); tryCatch({
      import_folder(x, saved, "C saved folder"); rec("C design table", table = table_text(x)); qc_norm(x); da_tab(x); say(x, "C analysis page"); rec("C box", box = value(x, id("da", "formula_string")))
      if (!prot) set(x, id("da", "formula_string"), BATCHED); run_da(x, "C1 saved folder reopened, formula with batch"); if (!prot) report(x, "C1")
    }, finally = close_app(x)) })
  step("session D: data imported, then a design file alone", {
    x <- new_app("D"); tryCatch({
      load_data(x); import_folder(x, only, "D design file"); rec("D design table", table = table_text(x)); qc_norm(x); da_tab(x); rec("D box", box = value(x, id("da", "formula_string")))
      set(x, id("da", "formula_string"), BATCHED); run_da(x, "D1 design file imported, formula with batch")
    }, finally = close_app(x)) })
}

look_import <- function(x, label, shot = TRUE) {
  say(x, label, shot, wait = 45000)
  rec(paste(label, "- the page"), format = text(x, id("import", "format_detection_status")), id_column = value(x, id("import", if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col")),
    samples_box = text(x, id("import", "sample_columns_display")), card = text(x, id("import", "validation_summary")), path = text(x, id("import", "assay1_path")), second_path = text(x, id("import", "assay2_path")))
}
process <- function(x, label) { js(x, "(function(){var e=document.querySelector('[data-testid=\"%s-import-process\"]');e=e&&(e.matches('button')?e:e.querySelector('button')||e);if(e){e.click();}return !!e;})()", prefix); say(x, paste(label, "- after Process"), TRUE, wait = 60000, duration = 2500)
  rec(paste(label, "- result box"), result = text(x, id("import", "import_status"))); status(x, paste(label, "- state")) 
  s <- x$paths$source_dir; m <- file.path(s, "assay_manifest.txt"); d <- list.files(s, "^data_cln_", full.names = TRUE)
  rec(paste(label, "- written"), assays = if (file.exists(m)) as.list(readLines(m)) else "none", sources = as.list(list.files(file.path(s, "import_sources"))), tables = as.list(vapply(d, function(f) paste(basename(f), length(readLines(f)) - 1L, "rows; columns", substr(readLines(f, 1), 1, 400)), ""))) }
upload <- function(x, slot, path) { h$e2e_upload_file(x$d, id("import", paste0(slot, "_file_std")), path); uxIdle(x$d, timeout = 45000) }
case_imports <- function() {     # metabA-01, 03, 04, 06, 07, 08 and lipid-04, 05, 06, 13
  source(file.path("tests", "ux-verify-c", "vendor-files.R"), local = TRUE); v <- vendor_files(files)
  step("vendor files", { x <- new_app("vendor"); tryCatch({ for (n in names(v)) step(n, { upload(x, "assay1", v[[n]]); look_import(x, n); process(x, n) })
    upload(x, "assay1", v[["xcms"]]); process(x, "xcms again"); design_tab(x); say(x, "design page after the XCMS table", TRUE); rec("runs offered on the Design page", runs = options_of(x, b("selected_runs")))
    step("m/z and RT left without a group", { real <- stats::setNames(rep(c("KO", "WT"), each = 3), paste0(c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3"), "_mz_ml")); o <- unlist(jsonlite::fromJSON(options_of(x, b("selected_runs")))); names(real) <- vapply(sub("_mz_ml", "", names(real)), function(r) grep(r, o, value = TRUE, ignore.case = TRUE)[1], ""); assign_groups(x, real); contrast(x); save_design(x, "XCMS design saved, extra columns without a group", TRUE); status(x, "after it")
      f <- file.path(x$paths$source_dir, "design_matrix.tab"); rec("the saved design", design = if (file.exists(f)) as.list(readLines(f)) else "none") })
  }, finally = close_app(x)) })
  A <- feature_table(file.path(files, "first_experiment.txt"))
  step("failed second choice of the first file", { x <- new_app("failed"); tryCatch({ upload(x, "assay1", A); look_import(x, "good first file"); e <- file.path(files, "new_experiment.txt"); file.create(e); upload(x, "assay1", e); look_import(x, "then an empty file new_experiment.txt"); process(x, "after the failed file") }, finally = close_app(x)) })
  pos <- feature_table(file.path(files, "pos.txt"), runs = paste0(runs12, "_pos")); neg <- feature_table(file.path(files, "neg.txt"), runs = paste0(runs12, "_neg"), seed = 8); neg_same <- feature_table(file.path(files, "neg_same_names.txt"), seed = 8)
  noid <- file.path(files, "neg_no_id.txt"); writeLines(sub("^Alignment ID", "Feature number", readLines(neg_same)), noid)
  two <- function(name, first, second, second_name, note) step(note, { x <- new_app(name); tryCatch({ set(x, id("import", "sanitize_names"), FALSE); upload(x, "assay1", first); set(x, id("import", "assay2_name"), second_name); upload(x, "assay2", second); look_import(x, note); process(x, note) }, finally = close_app(x)) })
  two("names", pos, neg, "LCMS_Neg", "two files with different sample names")
  two("noid", A, noid, "LCMS_Neg", "second file without the ID column")
  two("noname", A, neg_same, "", "second file, no name for it")
  bad <- file.path(files, "bad_second.txt"); file.create(bad); two("badsecond", A, bad, "LCMS_Neg", "second file that cannot be read")
  case_custom(v) }

case_custom <- function(v = NULL) {   # metabA-08, 09
  if (is.null(v)) { source(file.path("tests", "ux-verify-c", "vendor-files.R"), local = TRUE); v <- vendor_files(files) }
  step("a pattern under Other/Custom", { x <- new_app("custom"); tryCatch({ upload(x, "assay1", v[["xcms"]]); set(x, id("import", "vendor_format"), "custom"); set(x, id("import", "sample_cols_pattern"), "mzML$"); set(x, id("import", if (omic == "metabolomics") "metabolite_id_col_custom" else "lipid_id_col_custom"), "feature_id"); look_import(x, "custom pattern mzML$"); process(x, "custom pattern") }, finally = close_app(x)) })
}

case_binary <- function() {      # metabA-02, lipid-03
  make <- function(seed, n = 4096) { p <- file.path(files, sprintf("random_%d.tsv", seed)); set.seed(seed); writeBin(as.raw(sample(0:255, n, TRUE)), p); p }
  source(file.path("tests", "ux-verify-c", "vendor-files.R"), local = TRUE); v <- vendor_files(files); zip <- file.path(files, "book.xlsx"); 
  if (requireNamespace("openxlsx", quietly = TRUE)) openxlsx::write.xlsx(utils::read.csv(v[["xcms"]]), zip) else if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(utils::read.csv(v[["xcms"]]), zip) else { o <- setwd(files); utils::zip("book.xlsx", basename(v[["xcms"]]), flags = "-q"); setwd(o) }
  parquet <- file.path(files, "table.parquet"); con <- DBI::dbConnect(duckdb::duckdb()); try(DBI::dbExecute(con, sprintf("COPY (SELECT range AS id, random() AS a FROM range(50)) TO '%s' (FORMAT PARQUET)", parquet))); DBI::dbDisconnect(con, shutdown = TRUE)
  probe <- function(path, name, patch = FALSE) step(name, { Sys.setenv(UXVC_PATCH = if (patch) "1" else ""); x <- new_app(name); tryCatch({ msg <- tryCatch({ previewOmicsImport(path, omicGuiConfig(omic)$import); "read without an error" }, error = function(e) conditionMessage(e))
    rec(paste(name, "- the reader's own answer"), valid_utf8 = validUTF8(msg), text = substr(iconv(msg, "", "ASCII", sub = "byte"), 1, 200))
    t0 <- Sys.time(); tryCatch(h$e2e_upload_file(x$d, id("import", "assay1_file_std"), path, wait = FALSE), error = function(e) rec(paste(name, "- upload"), error = conditionMessage(e))); look_import(x, name); rec(paste(name, "- seconds"), seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")))); process(x, name) }, finally = { close_app(x); Sys.setenv(UXVC_PATCH = "") }) })
  probe(zip, "xlsx"); probe(parquet, "parquet"); for (s in 1:5) probe(make(s), paste0("seed", s)); probe(make(3), "seed3_message_cleaned", TRUE); probe(make(1), "seed1_message_cleaned", TRUE)
}

case_revert <- function() {      # metabA-28, 29, lipid-19
  x <- new_app("revert"); on.exit(close_app(x)); import_table(x, table_file()); design_tab(x); assign_groups(x, twelve()); contrast(x); save_design(x, "design saved"); until(x, "design"); qc_norm(x); run_da(x, "before any revert"); status(x, "all steps done")
  go <- function(title) { tab(x, "qc"); js(x, "(function(){var a=Array.from(document.querySelectorAll('a[data-toggle=\"tab\"],a[data-bs-toggle=\"tab\"]')).filter(function(e){return e.offsetParent&&e.innerText.trim()===%s;})[0];if(a){a.click();}return !!a;})()", q(title)); uxIdle(x$d) }
  back <- function(suffix, label) { js(x, "(function(){var e=document.querySelector('button[id$=\"-%s\"]');if(e){e.click();}return !!e;})()", suffix); say(x, label); status(x, label) }
  go("Intensity Filter"); say(x, "Intensity Filter page", TRUE); for (i in 1:7) back("revert_filter", paste("Revert on Intensity Filter, press", i)); say(x, "after the reverts", TRUE)
  tab(x, "norm"); h$e2e_click_testid(x$d, paste0(prefix, "-norm-run"), timeout = 60000L); say(x, "Run Normalization after the reverts", TRUE, wait = 120000); da_tab(x); say(x, "analysis page after the reverts", TRUE)
  design_tab(x); say(x, "design page after the reverts"); save_design(x, "Save Design pressed again"); status(x, "after saving the design again")
}

case_restore <- function() {     # design-05, "Removed Samples Only" straight after the save, and the ways back
  x <- new_app("restore"); on.exit(close_app(x)); import_table(x, table_file()); design_tab(x); assign_groups(x, twelve()); contrast(x)
  out_of <- function(note) { set(x, b("main_tabs"), "Remove Samples"); pick(x, b("samples_to_remove"), "KO_6"); press(x, b("remove_samples")); save_design(x, note); status(x, note) }
  out_of("saved without KO_6"); reset(x, "removed_samples"); rec("runs offered after 'Removed Samples Only' straight after the save", runs = options_of(x, b("selected_runs")))
  save_design(x, "saved after 'Removed Samples Only'"); f <- file.path(x$paths$source_dir, "design_matrix.tab"); rec("runs in the saved design", runs = as.list(sub("\t.*", "", readLines(f)))); rec("KO_6 in the saved design", line = as.list(grep("^KO_6", readLines(f), value = TRUE)))
}

case_trxformula <- function() {  # design-03
  x <- new_app("trxformula"); on.exit(close_app(x)); import_table(x, table_file()); design_with_batch(x, "~ 0 + batch + group"); rec("comparisons shown", shown = text(x, b("defined_contrasts_display"))); qc_norm(x); da_tab(x); say(x, "analysis page", TRUE); h$e2e_click_testid(x$d, "trx-da-run", timeout = 60000L); say(x, "Run with ~ 0 + batch + group saved", TRUE, wait = 240000, duration = 3000); snapshot(x, "odd_formula"); status(x, "after the run")
  design_tab(x); formula_tab(x, BATCHED); save_design(x, "formula changed to group + batch"); if (!isTRUE(tryCatch({ qc_norm(x); TRUE }, error = function(e) FALSE))) status(x, "after the formula save"); da_tab(x); h$e2e_click_testid(x$d, "trx-da-run", timeout = 60000L); say(x, "Run with ~ 0 + group + batch saved", TRUE, wait = 240000, duration = 3000); snapshot(x, "batched_formula"); status(x, "after the second run")
}

case_applet <- function() {      # design-04, with the real setupDirectories()
  report <- normalizePath(h$e2e_lane_seed_path(h$read_e2e_manifest()[["prot_dia"]]))
  start <- function(force, tag) callr::r_bg(function(package, report, root, force) {
    suppressMessages(pkgload::load_all(package, quiet = TRUE, export_all = TRUE, helpers = FALSE)); options(shiny.port = 7461, shiny.host = "127.0.0.1", browser = function(url) invisible(NULL))
    project_dirs <- setupDirectories(base_dir = root, omic_types = "proteomics", label = "ux", force = TRUE); cat("ENTRIES:", names(project_dirs), "| output_dir present:", "output_dir" %in% names(project_dirs[[1]]), "\n")
    data_tbl <- utils::read.delim(report, check.names = FALSE); config_list <- list()
    r <- tryCatch(RunApplet("designMatrix", "proteomics", "ux", force = force), error = function(e) { cat("RUNAPPLET ERROR:", conditionMessage(e), "\n"); NULL })
    cat("RETURNED:", if (is.null(r)) "nothing" else names(r), "| design_matrix in the session:", exists("design_matrix", inherits = FALSE), "\n"); src <- project_dirs[[1]]$source_dir; cat("FILES:", list.files(src), "\n")
  }, args = list(package = package, report = report, root = { r <- file.path(tempdir(), tag); dir.create(r); r }, force = force), stdout = file.path(out, paste0("applet-", tag, ".log")), stderr = "2>&1")
  first <- start(FALSE, "default"); first$wait(180000); first$kill(); rec("default call", log = as.list(utils::tail(readLines(file.path(out, "applet-default.log")), 12)))
  p <- start(TRUE, "force"); for (i in 1:180) { Sys.sleep(1); if (!p$is_alive() || !inherits(try(suppressWarnings(readLines("http://127.0.0.1:7461", n = 1L)), silent = TRUE), "try-error")) break }
  if (p$is_alive()) { x <- new.env(); x$name <- "applet"; x$d <- shinytest2::AppDriver$new("http://127.0.0.1:7461", name = "applet", width = 1440L, height = 900L, load_timeout = 180000L, timeout = 60000L); .ux$console_seen <- 0L; b <<- function(i) paste0("designBuilder-", i)
    say(x, "applet open", TRUE); o <- unlist(jsonlite::fromJSON(options_of(x, b("selected_runs")))); g <- ifelse(grepl("KO", o), "KO", "WT"); names(g) <- o; step("adding a group label, three ways", { Sys.sleep(15); shown <- function(l) rec(paste("labels", l), box = value(x, b("new_factor")), page = text(x, b("available_factors_display")), connected = js(x, "!!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected())"), clicks = js(x, "JSON.stringify(Object.entries(Shiny.shinyapp.$inputValues).filter(function(e){return /factor/.test(e[0]);}))"))
      set(x, b("main_tabs"), "Factors"); shown("before"); set(x, b("new_factor"), "KO"); shown("after typing KO"); press(x, b("add_factor")); Sys.sleep(5); shown("after pressing Add group label")
      js(x, "(function(){var e=document.getElementById(%s);e.value='WT';e.dispatchEvent(new Event('input',{bubbles:true}));e.dispatchEvent(new Event('change',{bubbles:true}));return true;})()", q(b("new_factor"))); Sys.sleep(3); shown("after typing WT as key events"); x$d$click(selector = paste0("#", b("add_factor")), wait_ = FALSE); Sys.sleep(5); shown("after the driver's own click"); uxPng(x$d, file.path(out, "applet_labels.png"), 1440L, 1400L) })
    step("design in the applet", { Sys.sleep(5); assign_groups(x, g); rec("applet after the first assignment", table = table_text(x), info = substr(js(x, "document.body.innerText"), 1, 1200)); if (!grepl("KO | KO", table_text(x), fixed = TRUE)) assign_groups(x, g); rec("applet before the save", table = table_text(x)); contrast(x); press(x, b("save_results"), 60000L); say(x, "after Save in the applet", TRUE, wait = 30000) }); Sys.sleep(5); rec("applet process alive after Save", alive = p$is_alive()); try(x$d$stop(), silent = TRUE) }
  p$wait(20000); p$kill(); rec("force = TRUE", log = as.list(utils::tail(readLines(file.path(out, "applet-force.log")), 25)))
}

library(testthat)

# Audit corrections that only a real browser shows: tick boxes, a drop-down list and the file choosers. Made-up data.

audit_app <- function(omic, desktop = FALSE) {
  skip_if_no_e2e_browser()
  package <- normalizePath(testthat::test_path("..", ".."))
  launch <- function() {
    setwd(app_root)
    options(multischolar.test_mode = TRUE)
    pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
    if (desktop) {
      # The desktop app's file chooser and path box, in place of the upload box of test mode.
      namespace <- asNamespace("MultiScholaR")
      unlockBinding("omicImportUsesShinyFiles", namespace)
      assign("omicImportUsesShinyFiles", function() TRUE, envir = namespace)
    }
    run_app(test_mode = TRUE)
  }
  environment(launch) <- list2env(list(app_root = package, desktop = desktop), parent = globalenv())
  driver <- shinytest2::AppDriver$new(app_dir = launch, name = paste0("ux-fix2-", omic), seed = 1L, timeout = 90000L,
    load_timeout = 300000L, height = 1100L, width = 1440L,
    options = list(multischolar.test_mode = TRUE, shiny.testmode = TRUE))
  prefix <- switch(omic, metabolomics = "metab", lipidomics = "lipid", transcriptomics = "trx", proteomics = "prot")
  root <- tempfile("project")
  dir.create(root)
  root <- normalizePath(root)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, paste0("fx_", prefix), root, timeout = 60000L)
  if (omic == "proteomics") {
    driver$wait_for_js(sprintf("document.getElementById('%s') !== null",
        e2e_input_id(omic, "import", "search_results_standard")), timeout = 120000)
  } else {
    e2e_wait_for_selector(driver, paste0(prefix, "-tab-import"), timeout = 120000L)
  }
  id <- function(input) e2e_input_id(omic, "import", input)
  # The test-mode state digest redraws every 250 ms, so the app is never idle for 500 ms.
  settle <- function() Sys.sleep(3)
  js <- function(code, ...) driver$get_js(sprintf(code, ...), timeout = 20000)
  source_dir <- file.path(e2e_project_base_dir(root, paste0("fx_", prefix)), "scripts", omic)
  list(driver = driver, id = id, js = js, settle = settle, source_dir = source_dir,
    upload = function(path, slot = "assay1") {
      e2e_upload_file(driver, id(paste0(slot, "_file_std")), path)
      settle()
    },
    click = function(input) {
      js("document.getElementById('%s').click(); true", id(input))
      settle()
    },
    tick = function(group, value) {
      js("document.querySelector('#%s input[value=\"%s\"]').click(); true", id(group), value)
      settle()
    },
    ticked = function(group) unlist(js("Array.from(document.querySelectorAll('#%s input:checked')).map(e => e.value)", id(group))),
    boxes = function(group) unlist(js("Array.from(document.querySelectorAll('#%s input')).map(e => e.value)", id(group))),
    choose = function(input, value) {
      js("$('#%s')[0].selectize.setValue('%s'); true", id(input), value)
      settle()
    },
    send = function(input, value_json, event = FALSE) {
      js("Shiny.setInputValue('%s', %s%s); true", id(input), value_json, if (event) ", {priority: 'event'}" else "")
      settle()
    },
    text = function(input) js("(document.getElementById('%s') || {innerText: ''}).innerText.replace(/\\s+/g, ' ')", id(input)),
    mapping = function() jsonlite::read_json(file.path(source_dir, "column_mapping.json"), simplifyVector = TRUE),
    saved = function(assay) utils::read.delim(file.path(source_dir, paste0("data_cln_", assay, ".tab")), check.names = FALSE))
}

app_table <- function(samples, id = "Alignment ID", name = "Name", seed = 3L, n = 12L) {
  set.seed(seed)
  x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, name))
  for (s in samples) x[[s]] <- stats::rpois(n, 200)
  x
}

app_write <- function(x, name, dir) {
  path <- file.path(dir, name)
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

app_runs <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

test_that("B1, M1: after any new choice of a file the boxes show exactly what is imported", {
  app <- audit_app("metabolomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  first <- app_write(app_table(c(app_runs, "Group_mean")), "means.tsv", dir)
  copy <- app_write(app_table(c(app_runs, "Group_mean")), "means_copy.tsv", dir)
  app$upload(first)
  app$tick("sample_tick", "Group_mean")
  expect_false("Group_mean" %in% app$ticked("sample_tick"))
  for (again in c(first, copy)) {
    app$upload(again)
    ticked <- app$ticked("sample_tick")
    app$click("process_import")
    Sys.sleep(5)
    expect_setequal(app$mapping()$sample_columns, tolower(ticked))
    app$tick("sample_tick", "Group_mean")
  }
  # A browser sends nothing when the same file is picked again unless the box is emptied on the click.
  app$upload(first)
  app$js("$('#%s').triggerHandler('click'); true", app$id("assay1_file_std"))
  expect_identical(app$js("document.getElementById('%s').value", app$id("assay1_file_std")), "")
})

test_that("Left-out number columns are unticked boxes, and a sample called like annotation can be ticked", {
  app <- audit_app("metabolomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  app$upload(app_write(app_table(c("Reference_1", "Reference_2", "RT", "KO_1", "KO_2")), "reference.tsv", dir))
  expect_setequal(app$boxes("extra_tick"), c("Reference_1", "Reference_2", "RT"))
  expect_length(app$ticked("extra_tick"), 0L)
  app$tick("extra_tick", "Reference_1")
  app$click("process_import")
  Sys.sleep(5)
  expect_setequal(app$mapping()$sample_columns, c("reference_1", "ko_1", "ko_2"))
})

test_that("B3: choosing (None) for the gene names reaches the app", {
  app <- audit_app("transcriptomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  named <- app_table(app_runs, "GeneID", "GeneName")
  app$upload(app_write(named, "named.tsv", dir))
  app$choose("annotation_col", "KO_1")
  app$choose("annotation_col", "(none)")
  expect_identical(app$js("$('#%s').val()", app$id("annotation_col")), "(none)")
  expect_match(app$text("validation_summary"), "No gene-name column is chosen", fixed = TRUE)
  app$click("process_import")
  Sys.sleep(5)
  expect_true("KO_1" %in% toupper(app$mapping()$sample_columns))
})

test_that("M1: the desktop window and the path box read a corrected file again, also after Remove second file", {
  app <- audit_app("metabolomics", desktop = TRUE)
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  dir <- normalizePath(dir)
  volumes <- shinyFiles::getVolumes()()
  root <- names(volumes)[volumes == "/"][[1L]]
  browse <- function(slot, path) {
    parts <- c("", strsplit(sub("^/", "", path), "/")[[1L]])
    app$send(paste0(slot, "_file"), sprintf('{"files":{"0":%s},"root":"%s"}', jsonlite::toJSON(parts), root))
  }
  type <- function(slot, path) app$send(paste0(slot, "_typed"), jsonlite::toJSON(path, auto_unbox = TRUE), TRUE)
  samples <- function() app$boxes("sample_tick")
  # The path box must be on the page before it is typed in; the boxes are waited for, not timed.
  app$driver$wait_for_js(sprintf("document.getElementById('%s') !== null", app$id("assay1_typed")), timeout = 60000)
  shows <- function(expected) {
    wanted <- jsonlite::toJSON(sort(expected))
    try(app$driver$wait_for_js(sprintf(paste0("JSON.stringify(Array.from(document.querySelectorAll('#%s input'))",
      ".map(e => e.value).sort()) === JSON.stringify(%s)"), app$id("sample_tick"), wanted), timeout = 60000), silent = TRUE)
    expect_setequal(samples(), expected)
  }

  one <- app_write(app_table(app_runs), "one.tsv", dir)
  type("assay1", one)
  shows(app_runs)
  app_write(app_table(c(app_runs, "Extra_1")), "one.tsv", dir)
  type("assay1", one)
  shows(c(app_runs, "Extra_1"))

  two <- app_write(app_table(c(app_runs, "Extra")), "two.tsv", dir)
  browse("assay1", two)
  shows(c(app_runs, "Extra"))
  app_write(app_table(app_runs), "two.tsv", dir)
  browse("assay1", two)
  shows(app_runs)

  second <- app_write(app_table(app_runs, seed = 9L), "neg.tsv", dir)
  browse("assay2", second)
  app$click("remove_assay2")
  browse("assay2", second)
  expect_match(app$text("validation_summary"), "neg", fixed = TRUE)

  # Changed on disk and not chosen again: Process reads it again and imports nothing.
  app_write(app_table(app_runs, seed = 21L), "two.tsv", dir)
  app$click("process_import")
  Sys.sleep(5)
  expect_false(file.exists(file.path(app$source_dir, "column_mapping.json")))
  app$click("process_import")
  Sys.sleep(5)
  expect_identical(app$saved("LCMS_Pos")$ko_1, app_table(app_runs, seed = 21L)$KO_1)
})

test_that("F2: a column stays ticked after a table that used its name for the gene IDs", {
  app <- audit_app("transcriptomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  by_id <- app_write(data.frame(KO_1 = c("a", "b"), KO_2 = 1:2), "byid.tsv", dir)
  usual <- app_table(app_runs, "GeneID", "GeneName")
  # F5: note whether the reading line is ever put on the page.
  app$js(paste0("window.omicsSeen = false; new MutationObserver(function() { if (document.querySelector(",
    "'.omics-reading')) window.omicsSeen = true; }).observe(document.body, {childList: true}); true"))
  app$upload(by_id)
  app$upload(app_write(usual, "usual.tsv", dir))
  expect_setequal(app$ticked("sample_tick"), app_runs)
  expect_true(app$js("window.omicsSeen"))
  expect_identical(app$js("document.querySelectorAll('.omics-reading').length"), 0L)
  app$click("process_import")
  Sys.sleep(5)
  expect_setequal(toupper(app$mapping()$sample_columns), app_runs)
})

test_that("N1, N2 in the app: a left-out column that is chosen gets its line", {
  app <- audit_app("metabolomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  app$upload(app_write(data.frame(`Alignment ID` = c("F1", "F2"), Name = c("a", "b"), RT = c("25.000", "3.000"),
    KO_1 = c("5", "7"), check.names = FALSE), "hand.tsv", dir))
  line <- "25.000 in column RT is read as 25. Check that this is right."
  expect_no_match(app$text("validation_summary"), line, fixed = TRUE)
  app$tick("extra_tick", "RT")
  expect_match(app$text("validation_summary"), line, fixed = TRUE)

  app$upload(app_write(data.frame(`Alignment ID` = c("F1", "F2"), Name = c("a", "b"),
    Reference_1 = c("1.100", "2.200"), KO_1 = c("5,25", "7,5"), check.names = FALSE), "pattern.tsv", dir))
  line <- "1.100 in column Reference_1 is read as 1.1. Check that this is right."
  expect_no_match(app$text("validation_summary"), line, fixed = TRUE)
  expect_true(app$js("document.querySelector('input[name=\"%s\"][value=\"custom\"]').click(); true",
    app$id("vendor_format")))
  app$settle()
  app$send("metabolite_id_col_custom", '"Alignment ID"')
  app$send("sample_cols_pattern", '"Ref|KO"')
  expect_match(app$text("validation_summary"), line, fixed = TRUE)
})

# A table whose column names hold a Latin-1 "\u00b5" (one byte, not UTF-8), as Excel saves it.
app_write_latin1 <- function(x, name, dir, header) {
  path <- app_write(x, name, dir)
  lines <- readLines(path)
  lines[[1L]] <- paste(header, collapse = "\t")
  writeBin(unlist(lapply(lines, function(line) c(charToRaw(iconv(line, "UTF-8", "latin1")), as.raw(10L)))), path)
  path
}

app_alive <- function(app) {
  isTRUE(app$js("!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())"))
}

for (omic in c("metabolomics", "lipidomics", "transcriptomics")) local({
  omic <- omic
  test_that(sprintf("S1: a Latin-1 column name does not end the %s session", omic), {
    app <- audit_app(omic)
    on.exit(app$driver$stop(), add = TRUE)
    dir <- tempfile("made-up")
    dir.create(dir)
    if (omic == "transcriptomics") {
      x <- app_table(app_runs, "GeneID", "length")
      header <- c("GeneID", "length (\u00b5m)", app_runs)
    } else {
      x <- app_table(app_runs, "Alignment ID", "Metabolite name")
      x$extra <- "a"
      x <- x[c("Alignment ID", "extra", "Metabolite name", app_runs)]
      if (omic == "lipidomics") x[["Metabolite name"]] <- paste0("PC ", 30 + seq_len(nrow(x)), ":1")
      header <- c("Alignment ID", "Conc (\u00b5M)", "Metabolite name", app_runs)
    }
    app$upload(app_write_latin1(x, "latin1.tsv", dir, header))
    expect_true(app_alive(app))
    app$click("process_import")
    Sys.sleep(8)
    expect_true(app_alive(app))
    expect_setequal(toupper(app$mapping()$sample_columns), app_runs)
  })
})

test_that("S1: a proteomics file whose column names are not UTF-8 gets a message and the session stays", {
  app <- audit_app("proteomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  x <- data.frame(a = "P1", b = "PEPTIDEK", c = 1)
  path <- app_write_latin1(x, "report.tsv", dir, c("Protein.Group", "Stripped.Sequence", "Conc (\u00b5M)"))
  e2e_upload_file(app$driver, app$id("search_results_standard"), path)
  app$settle()
  expect_true(app_alive(app))
  expect_match(app$text("format_detection"), "are not UTF-8 text", fixed = TRUE)
})

test_that("S2: a count table without a gene name column keeps every sample and says so", {
  app <- audit_app("transcriptomics")
  on.exit(app$driver$stop(), add = TRUE)
  dir <- tempfile("made-up")
  dir.create(dir)
  samples <- paste0(rep(c("KO_", "WT_"), each = 6L), 1:6)
  x <- app_table(samples, "GeneID", "drop")
  x$drop <- NULL
  app$upload(app_write(x, "counts.tsv", dir))
  status <- app$js("document.body.innerText")
  expect_match(status, "No gene name column was found, so the gene IDs are used as names", fixed = TRUE)
  expect_match(status, "12 samples", fixed = TRUE)
  expect_identical(app$js("$('#%s').val()", app$id("annotation_col")), "(none)")
  app$click("process_import")
  Sys.sleep(8)
  expect_setequal(toupper(app$mapping()$sample_columns), samples)
  saved <- utils::read.delim(Sys.glob(file.path(app$source_dir, "data_cln_*.tab"))[[1L]], check.names = FALSE)
  expect_true(all(samples %in% toupper(names(saved))))
})

test_that("a featureCounts table imports with and without a gene_name column", {
    ids <- paste0("ENSG", 1:12)
    for (with_name in c(FALSE, TRUE)) {
        app <- audit_app("transcriptomics")
        dir <- tempfile("made-up")
        dir.create(dir)
        x <- data.frame(Geneid = ids, Chr = "chr1", Start = 1:12, End = 1:12 + 50L, Strand = "+", Length = 1000L + 1:12)
        for (s in app_runs) x[[s]] <- stats::rpois(12L, 200)
        if (with_name) x$gene_name <- paste0("name", 1:12)
        app$upload(app_write(x, "counts.tsv", dir))
        expect_match(app$js("document.body.innerText"), "12 genes, 6 samples", fixed = TRUE)
        expect_identical(app$js("$('#%s').val()", app$id("annotation_col")), if (with_name) "gene_name" else "(none)")
        app$click("process_import")
        Sys.sleep(8)
        expect_setequal(toupper(app$mapping()$sample_columns), app_runs)
        app$driver$stop()
    }
})

# Windows-1252 letters in sample names, through to a finished differential analysis.
for (route in c("typed", "folder")) local({
    route <- route
    test_that(sprintf("sample names with \u00b5 and \u2013 reach a finished analysis, design %s", route), {
        skip_if_no_e2e_browser()
        samples <- c("KO_\u00b5_1", "KO_\u00b5_2", "KO\u20133", "WT_\u00b5_1", "WT\u20132", "WT\u20133")
        groups <- rep(c("KO", "WT"), each = 3L)
        dir <- tempfile("made-up")
        dir.create(dir)
        set.seed(11L)
        x <- data.frame(id = sprintf("F%03d", 1:60), Name = paste("Compound", 1:60))
        for (i in seq_along(samples)) x[[samples[[i]]]] <- round(exp(stats::rnorm(60L, 8, 0.2)) * (1 + (i > 3L)), 2)
        names(x)[1L] <- "Alignment ID"
        path <- file.path(dir, "cp1252.tsv")
        lines <- c(paste(names(x), collapse = "\t"), apply(x, 1L, paste, collapse = "\t"))
        writeBin(unlist(lapply(lines, function(line) c(charToRaw(iconv(line, "UTF-8", "WINDOWS-1252")), as.raw(10L)))), path)
        root <- tempfile("project")
        dir.create(root)
        label <- paste0("enc-", route)
        driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 90000L,
            load_timeout = 300000L)
        on.exit(e2e_stop_driver(driver), add = TRUE)
        e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
        e2e_select_omics(driver, "metabolomics", timeout = 60000L)
        e2e_complete_project_setup(driver, label, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
        input <- function(step, name) e2e_input_id("metabolomics", step, name)
        e2e_upload_file(driver, input("import", "assay1_file_std"), path)
        e2e_wait_for_idle(driver, timeout = 60000L)
        e2e_set_input_and_idle(driver, input("import", "sanitize_names"), FALSE, timeout = 60000L)
        # A click on the button before the file is read does nothing, so it is waited for.
        ready <- sprintf(paste0("(function(){var b=document.querySelector('[data-testid=\\\"metab-import-process\\\"]'),",
            "i=document.getElementById('%s'); return !!(b && !b.disabled && i && i.value",
            " && document.querySelectorAll('#%s input').length > 0);})()"),
            input("import", "metabolite_id_col"), input("import", "sample_tick"))
        waited <- tryCatch(driver$wait_for_js(ready, timeout = 120000), error = function(e) e)
        if (inherits(waited, "error")) {
            stop("The import page did not become ready: ", driver$get_js(paste0(
                "JSON.stringify({button: (document.querySelector('[data-testid=\"metab-import-process\"]') || {}).disabled,",
                " notices: Array.from(document.querySelectorAll('.shiny-notification, .alert')).map(e => e.innerText)})")))
        }
        e2e_click_process_import(driver, "metabolomics")
        e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 120000L)
        source_dir <- file.path(e2e_project_base_dir(root, label), "scripts", "metabolomics")
        mapping <- jsonlite::read_json(file.path(source_dir, "column_mapping.json"), simplifyVector = TRUE)
        expect_setequal(mapping$sample_columns, samples)
        e2e_switch_workflow_tab(driver, "metabolomics", "design", timeout = 120000L)
        e2e_wait_for_selector(driver, "metab-tab-design", timeout = 120000L)
        builder <- function(name) input("design", paste0("builder-", name))
        if (route == "typed") {
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Factors", timeout = 60000L)
            for (group in c("KO", "WT")) {
                e2e_set_input_and_idle(driver, builder("new_factor"), group, timeout = 60000L)
                e2e_click_input_id(driver, builder("add_factor"), timeout = 60000L)
            }
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Assign Metadata", timeout = 60000L)
            available <- e2e_selectize_option_values(driver, builder("selected_runs"), timeout = 60000L)
            for (group in c("KO", "WT")) {
                e2e_set_selectize_values(driver, builder("selected_runs"),
                    e2e_match_available_values(samples[groups == group], available), timeout = 60000L)
                e2e_wait_for_input_id(driver, builder("replicate_start"), timeout = 60000L)
                e2e_set_selectize_values(driver, builder("factor1_select"), group, timeout = 60000L, multiple = FALSE)
                e2e_click_input_id(driver, builder("assign_metadata"), timeout = 60000L)
            }
            e2e_set_input_and_idle(driver, builder("main_tabs"), "Contrasts", timeout = 60000L)
            e2e_set_selectize_values(driver, builder("contrast_group1"), "KO", timeout = 60000L, multiple = FALSE)
            e2e_set_selectize_values(driver, builder("contrast_group2"), "WT", timeout = 60000L, multiple = FALSE)
            e2e_click_input_id(driver, builder("add_contrast"), timeout = 60000L)
            e2e_click_input_id(driver, builder("save_results"), timeout = 60000L)
        } else {
            folder <- file.path(dir, "design")
            dir.create(folder)
            design <- c("Run\tgroup\treplicates", paste(samples, groups, rep(1:3, 2L), sep = "\t"))
            writeBin(charToRaw(enc2utf8(paste0(paste(design, collapse = "\n"), "\n"))),
                file.path(folder, "design_matrix.tab"))
            writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
            e2e_click_input_id(driver, input("design", "show_import_modal"), timeout = 60000L)
            e2e_wait_for_input_id(driver, input("design", "import_dir"), timeout = 60000L)
            e2e_set_input_and_idle(driver, input("design", "import_dir"), folder, timeout = 60000L)
            e2e_click_input_id(driver, input("design", "confirm_import"), timeout = 60000L)
        }
        e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
        e2e_run_metab_qc_finalize(driver, timeout = 120000L)
        e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 120000L)
        e2e_run_metab_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "metabolomics", "normalization", "complete", timeout = 240000L)
        e2e_run_metab_da(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, "metabolomics", "differential_analysis", "complete", timeout = 240000L)
        tables <- list.files(e2e_metabolomics_project_paths(root, label)$da_output_dir, pattern = "_long_annot\\.tsv$",
            full.names = TRUE)
        expect_gt(length(tables), 0L)
        header <- names(utils::read.delim(tables[[1L]], check.names = FALSE, nrows = 1L, fileEncoding = "UTF-8"))
        expect_true(all(paste0("intensity.", samples, ".", groups) %in% header), info = paste(header, collapse = " | "))
    })
})

for (omic in c("metabolomics", "lipidomics", "transcriptomics")) local({
  omic <- omic
  test_that(sprintf("Process is off until a file is read, %s", omic), {
    app <- audit_app(omic)
    on.exit(app$driver$stop(), add = TRUE)
    off <- function() app$js("document.getElementById('%s').disabled", app$id("process_import"))
    expect_true(off())
    dir <- tempfile("made-up")
    dir.create(dir)
    x <- if (omic == "transcriptomics") app_table(app_runs, "GeneID", "GeneName") else {
      app_table(app_runs, "Alignment ID", "Metabolite name")
    }
    if (omic == "lipidomics") x[["Metabolite name"]] <- paste0("PC ", seq_len(nrow(x)), ":1")
    app$upload(app_write(x, "table.tsv", dir))
    expect_false(off())
  })
})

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
    e2e_wait_for_selector(driver, e2e_input_id(omic, "import", "search_results_standard"), timeout = 120000L)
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

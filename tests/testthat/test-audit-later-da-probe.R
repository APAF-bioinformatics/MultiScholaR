library(testthat)
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R",
  "test-workflow-native-session.R", "test-ux-fix2-later-da-heatmap.R", "test-ux-fix2-later-da-refusals.R",
  "test-ux-fix2-later-da-export-line.R")) {
  for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  }
}
say <- function(...) message("AUD ", ...)
small_disk <- function(size, envir = parent.frame()) {
  dir <- tempfile("small-disk-"); dir.create(dir)
  code <- system2("sudo", c("-n", "mount", "-t", "tmpfs", "-o", paste0("size=", size, ",mode=777"), "tmpfs", dir))
  if (code != 0L) testthat::skip("no small disk")
  withr::defer(system2("sudo", c("-n", "umount", "-l", dir)), envir = envir)
  dir
}
png_ok <- function(file) tryCatch({ dim(png::readPNG(file)); TRUE }, error = function(e) FALSE)
save_map <- function(graphs, prefix) {
  seen <- ldaNotes(parent.frame())
  suppressWarnings(saveOmicDaHeatmap(ldaInput, list(current_heatmap_plot = ldaMap(), current_row_clusters = c(a = 1, b = 2)),
    list(publication_graphs_dir = graphs), ldaDa(prefix)))
  seen
}

test_that("H1 earlier files that cannot be overwritten are not called saved", {
  for (prefix in ldaPrefixes) {
    graphs <- withr::local_tempdir()
    first <- save_map(graphs, prefix)
    files <- list.files(file.path(graphs, "Heatmap"), full.names = TRUE)
    before <- tools::md5sum(files)
    Sys.chmod(files, "444")
    again <- save_map(graphs, prefix)
    say("H1 ", prefix, " type ", again$types, " : ", again$notes)
    expect_identical(again$types, "error")
    for (f in basename(files)) expect_match(again$notes, f, fixed = TRUE)
  }
})

test_that("H2 full disk: saved only for readable files", {
  for (size in c("8k", "16k", "32k", "64k", "128k")) {
    graphs <- small_disk(size)
    seen <- save_map(graphs, "prot_")
    files <- list.files(file.path(graphs, "Heatmap"), full.names = TRUE)
    pngs <- grep("png$", files, value = TRUE)
    pdfs <- grep("pdf$", files, value = TRUE)
    readable <- length(pngs) && png_ok(pngs)
    pdf_end <- length(pdfs) && any(grepl("%%EOF", utils::tail(readLines(pdfs, warn = FALSE, skipNul = TRUE), 3), useBytes = TRUE))
    say("H2 ", size, " png readable ", readable, " pdf complete ", pdf_end, " sizes ",
      paste(basename(files), file.size(files), collapse = "; "), " | ", seen$types, " : ", seen$notes)
    if (!readable) expect_false(grepl("^Saved", seen$notes) || !grepl("heatmap.png", seen$notes, fixed = TRUE), info = size)
    if (!pdf_end) expect_false(grepl("^Saved", seen$notes) || !grepl("heatmap.pdf", seen$notes, fixed = TRUE), info = size)
  }
})

test_that("E1 the export line does not come back by itself", {
  seen <- lelPage()
  config <- omicGuiConfig("lipidomics")
  shiny::testServer(function(input, output, session) {}, {
    normData <- shiny::reactiveValues(normalization_complete = FALSE)
    exportOmicNormSession(input, shiny::reactiveValues(state_manager = list()), list(), "lipidomics", normData,
      function(...) NULL, config)
    session$flushReact()
    id <- paste0(config$norm$export$button, "_blocked")
    read <- function() paste(as.character(output[[id]]$html), collapse = "")
    say("E1 pressed early: ", read())
    normData$normalization_complete <- TRUE; session$flushReact()
    say("E1 after normalisation: '", read(), "'")
    normData$normalization_complete <- FALSE; session$flushReact()
    say("E1 normalisation started again, Export not pressed: '", read(), "'")
    expect_false(grepl("Nothing was exported", read()))
  })
  shiny::testServer(function(input, output, session) {}, {
    normData <- shiny::reactiveValues(correlation_filtering_complete = FALSE, correlation_filtered_obj = NULL)
    runProtNormExportObserver(input, shiny::reactiveValues(), normData, list(), messageFn = function(...) NULL)
    session$flushReact()
    read <- function() paste(as.character(output$export_filtered_session_blocked$html), collapse = "")
    normData$correlation_filtering_complete <- TRUE; session$flushReact()
    say("E1 prot after the filter: '", read(), "'")
    normData$correlation_filtering_complete <- FALSE; session$flushReact()
    say("E1 prot normalised again: '", read(), "'")
    expect_false(grepl("Nothing was exported", read()))
  })
})

tree <- function(dir) { f <- list.files(dir, recursive = TRUE, all.files = TRUE, full.names = TRUE); stats::setNames(unname(tools::md5sum(f)), f) }

test_that("S1 real session archive: cut at several places, one byte changed, full disk, missing file", {
  uxfShiny()
  fixture <- uxpExported()
  size <- file.size(fixture$archive)
  bytes <- readBin(fixture$archive, "raw", n = size)
  root <- withr::local_tempdir()
  texts <- trxSessionRefusalTexts("proteomics")
  which_text <- function(note) paste(names(texts)[vapply(texts, identical, logical(1), note)], collapse = ",")
  make <- function(name, b) { f <- file.path(root, name); writeBin(b, f); f }
  changed <- bytes; at <- size %/% 2L; changed[at] <- xor(changed[at], as.raw(255L))
  files <- c(cut10 = make("cut10.msdia.tar", bytes[seq_len(size %/% 10L)]), cut50 = make("cut50.msdia.tar", bytes[seq_len(size %/% 2L)]),
    cut99 = make("cut99.msdia.tar", bytes[seq_len(as.integer(size * .99))]), byte = make("byte.msdia.tar", changed),
    empty = make("empty.msdia.tar", raw(0)))
  for (kind in names(files)) {
    source_dir <- withr::local_tempdir()
    writeLines("mine", file.path(source_dir, "study_parameters.txt"))
    before <- tree(source_dir)
    note <- ldrLoad(files[[kind]], source_dir)
    say("S1 ", kind, " -> [", which_text(note), "] ", paste(note, collapse = " || "))
    expect_identical(tree(source_dir), before, info = kind)
  }
  for (disk in c("64k", paste0(ceiling(size / 1024 * 0.7), "k"), paste0(ceiling(size / 1024 * 1.3), "k"))) {
    source_dir <- small_disk(disk)
    note <- ldrLoad(fixture$archive, source_dir)
    say("S1 disk ", disk, " archive ", size, " -> [", which_text(note), "] ", paste(note, collapse = " || "), " left: ",
      paste(list.files(source_dir, all.files = TRUE, no.. = TRUE), collapse = " "))
    refused <- tryCatch(suppressMessages(openDIAPeptideCheckpoint(fixture$archive, new.env(), list(userData = new.env()),
      list(source_dir = source_dir))), error = identity)
    say("S1 checkpoint disk ", disk, " -> ", conditionMessage(refused))
    expect_match(note, "disk space", fixed = TRUE)
  }
  # The session opened as a peptide checkpoint.
  source_dir <- withr::local_tempdir()
  workflow <- new.env()
  refused <- tryCatch(suppressMessages(openDIAPeptideCheckpoint(fixture$archive, workflow, list(userData = new.env()),
    list(source_dir = source_dir))), error = identity)
  say("S1 session as checkpoint -> ", conditionMessage(refused), " left: ", paste(list.files(source_dir, all.files = TRUE, no.. = TRUE), collapse = " "))
  expect_identical(ls(workflow), character())
  # The project's newest file is gone, or cut, and none is chosen.
  copy <- withr::local_tempdir()
  file.copy(list.files(fixture$paths$source_dir, "filtered_session_latest.json", full.names = TRUE), copy)
  none <- function(dir) {
    seen <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) { seen <<- c(seen, paste(as.character(ui), collapse = " ")); invisible("n") },
      withProgress = function(expr, ...) expr, incProgress = function(...) NULL, .package = "shiny")
    utils::capture.output(suppressMessages(shiny::testServer(function(input, output, session) {
      da_server_load_session_handler(input, output, session, shiny::reactiveValues(), shiny::reactiveValues(state_manager = NULL), list(source_dir = dir))
    }, session$setInputs(load_filtered_session = 1))))
    seen
  }
  note <- none(copy)
  say("S1 newest file missing -> [", which_text(note), "] ", paste(note, collapse = " || "))
  writeBin(bytes[seq_len(size %/% 2L)], file.path(copy, basename(fixture$archive)))
  note <- none(copy)
  say("S1 newest file cut -> [", which_text(note), "] ", paste(note, collapse = " || "))
  expect_identical(note, texts$damaged)
  # An .rds that is cut or text.
  rds <- file.path(root, "s.rds"); saveRDS(as.list(1:5000), rds); b <- readBin(rds, "raw", n = file.size(rds))
  writeBin(b[seq_len(length(b) %/% 2L)], rds)
  say("S1 cut rds -> ", paste(ldrLoad(rds, withr::local_tempdir()), collapse = " || "))
})

test_that("S2 a peptide checkpoint chosen as a session", {
  recipe <- readWorkflowCheckpointRecipe("small")
  recipe$n_proteins <- 8L; recipe$n_samples <- 8L; recipe$peptides_per_protein <- 4L; recipe$forms_per_peptide <- 2L
  object <- makeWorkflowCheckpointPeptide(recipe)
  root <- withr::local_tempdir()
  save_paths <- makeKit013CheckpointPaths(root, "save")
  native <- WorkflowState$new(audit_enabled = FALSE); native$setWorkflowType("DIA")
  native$saveState("sample_filtered", object, list(), "x")
  archive <- NULL
  shiny::testServer(function(input, output, session) {}, {
    session$userData$peptide_checkpoint_design <- function() list(design_matrix = object@design_matrix,
      groups = unique(object@design_matrix$group), factors = character(), contrasts = data.frame(), removed_samples = character(),
      formula = "~ 0 + group")
    archive <<- saveDIAPeptideCheckpoint(makeKit013CheckpointWorkflow(native, object), session, save_paths)$archive_path
  })
  source_dir <- withr::local_tempdir()
  say("S2 checkpoint as session -> ", paste(ldrLoad(archive, source_dir), collapse = " || "), " left: ",
    paste(list.files(source_dir, all.files = TRUE, no.. = TRUE), collapse = " "))
  succeed()
})

test_that("W1 import files", {
  root <- withr::local_tempdir()
  f <- function(name, x) { p <- file.path(root, name); if (is.raw(x)) writeBin(x, p) else writeLines(x, p); p }
  cases <- c(pdf = f("a.tsv", charToRaw("%PDF-1.7 abc")), xlsx = f("b.txt", as.raw(c(80, 75, 3, 4, 1, 2))),
    prose = f("c.tsv", c("hello", "there")), badx = f("d.xlsx", "not a workbook"), empty = f("e.tsv", raw(0)),
    noint = f("proteinGroups.txt", c("Protein IDs\tGene names", "P1\tG1")))
  for (n in names(cases)) for (fmt in c("diann", "maxquant")) {
    out <- tryCatch(suppressMessages(importProteomicsData(cases[[n]], fmt)), error = conditionMessage)
    say("W1 ", n, " ", fmt, ": ", if (is.character(out)) out else class(out)[[1L]])
  }
  say("W1 args ", paste(names(formals(importProteomicsData)), collapse = ","))
  succeed()
})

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


ldrLoad <- function(file, source_dir) {
  seen <- new.env(); seen$notes <- character(); asked <- character()
  testthat::local_mocked_bindings(is_test_mode = function() TRUE)
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " ")); invisible("n") },
    showModal = function(ui, ...) { asked <<- c(asked, gsub("<[^>]+>|\\s+", " ", paste(as.character(ui), collapse = " "))); invisible(NULL) }, removeModal = function(...) NULL,
    withProgress = function(expr, ...) expr, incProgress = function(...) NULL, .package = "shiny")
  workflow <- shiny::reactiveValues(state_manager = NULL, design_matrix = NULL, contrasts_tbl = NULL, marker = "kept")
  da_data <- shiny::reactiveValues()
  utils::capture.output(suppressMessages(shiny::testServer(function(input, output, session) {
    da_server_load_session_handler(input, output, session, da_data, workflow, list(source_dir = source_dir))
  }, {
    session$setInputs(session_archive_standard = data.frame(name = basename(file), datapath = file))
    session$setInputs(load_filtered_session = 1)
    session$setInputs(confirm_load_session = 1)
    session$setInputs(confirm_replace_session = 1)
  })))
  if (length(asked)) say("  asked first: ", substr(paste(asked, collapse = " || "), 1, 400))
  say("  bus after: ", paste(setdiff(names(Filter(Negate(is.null), shiny::isolate(shiny::reactiveValuesToList(workflow)))), "marker"), collapse = ","))
  seen$notes
}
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


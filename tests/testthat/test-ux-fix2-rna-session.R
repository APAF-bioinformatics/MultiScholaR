library(testthat)

# VAL-1254 after its audit: what a loaded transcriptomics session puts back, what a session file may write, what a load
# may do to a project that already holds work, and what an export takes. Synthetic counts, as test-ux-fix-trx-session.R.

trx_fix <- local({
  helpers <- new.env(parent = globalenv())
  for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
  }
  number <- 0L
  helpers$project <- function(root, ruv = FALSE) {
    number <<- number + 1L
    directory <- file.path(root, paste0("p", number))
    corpus <- file.path(directory, "corpus")
    dir.create(corpus, recursive = TRUE)
    design <- helpers$trxSessionCorpus(corpus)
    fixture <- helpers$trxSessionNormalised(directory, corpus, design, ruv)
    fixture$paths <- lapply(fixture$paths, normalizePath)
    fixture$source_dir <- fixture$paths$source_dir
    fixture
  }
  helpers
})

archive_of <- function(fixture) {
  files <- list.files(fixture$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
  files[order(file.mtime(files), decreasing = TRUE)][1L]
}
load_into <- function(project, chosen = NULL, replace = FALSE) {
  arguments <- list(project$session, project$workflow, new.env(), project$paths, chosen = chosen)
  if (replace) arguments$replace <- TRUE
  shiny::isolate(do.call(loadTrxDaSession, arguments))
}
tree <- function(paths) {
  found <- unlist(lapply(names(paths), function(name) {
    files <- list.files(paths[[name]], recursive = TRUE, all.files = TRUE)
    files <- files[!grepl("dia-native|workflow-e|workflow-export", files)]
    if (length(files)) stats::setNames(tools::md5sum(file.path(paths[[name]], files)), paste(name, files, sep = "/"))
  }))
  if (length(found)) found[order(names(found))] else character()
}
travelling <- function(archive) {
  directory <- withr::local_tempdir()
  utils::untar(archive, "manifest.json", exdir = directory)
  vapply(jsonlite::read_json(file.path(directory, "manifest.json"))$dependencies, function(x) x$destination, "")
}
# The archive with its manifest (and hash inventory) edited: what somebody else's file can hold.
crafted <- function(archive, edit) {
  directory <- tempfile("craft")
  dir.create(directory)
  utils::untar(archive, exdir = directory)
  manifest <- edit(directory, jsonlite::read_json(file.path(directory, "manifest.json")))
  jsonlite::write_json(manifest, file.path(directory, "manifest.json"), auto_unbox = TRUE, pretty = TRUE, null = "null",
    digits = NA)
  out <- tempfile(fileext = ".msdia.tar")
  files <- list.files(directory, recursive = TRUE, all.files = TRUE)
  system2("tar", c("--create", "--format=pax", "--no-recursion", "--file", out, "--directory", directory,
    "manifest.json", setdiff(files, "manifest.json")))
  out
}
with_file <- function(destination) function(directory, manifest) {
  text <- tempfile()
  writeLines("system('id')", text)
  hash <- digest::digest(file = text, algo = "sha256")
  dir.create(file.path(directory, "files"), showWarnings = FALSE)
  file.copy(text, file.path(directory, "files", hash))
  member <- paste0("files/", hash)
  manifest$files[[member]] <- list(bytes = file.size(text), sha256 = hash)
  manifest$dependencies[[paste0("x_", length(manifest$dependencies) + 1L)]] <- list(member = member,
    destination = destination, source_provenance = "x")
  manifest
}

test_that("B1: the settings of the saved differential analysis go back on the tab", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  runTrxReferenceDaAnalysis(exported$owner, getWorkflowStateReference(exported$owner),
    list(da_q_val_thresh = 0.1, treat_lfc_cutoff = 0, da_test = "limma_voom"), exported$workflow$contrasts_tbl)
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  loaded <- load_into(empty, archive_of(exported))
  expect_identical(loaded$status, "success", info = loaded$message)
  sent <- empty$session$userData$sent_inputs
  expect_identical(sent$da_test, "limma_voom")
  expect_equal(sent$da_q_val_thresh, 0.1)
  expect_equal(sent$treat_lfc_cutoff, 0)
  expect_match(loaded$message, "limma-voom (significance threshold 0.1, fold-change line ", fixed = TRUE)
  expect_match(readLines(file.path(exported$source_dir, "filtered_session_summary.txt")), "had been run", all = FALSE)
})

test_that("B1: a test the user chose survives a session load; without one the recommendation runs", {
  trx_fix$trxSessionSkip()
  recommended <- "wilcoxon"
  testthat::local_mocked_bindings(trxDaRecommendation = function(...) list(test = recommended),
    trxDaRunRecorded = function(manager) FALSE)
  sent <- character()
  testthat::local_mocked_bindings(updateSelectInput = function(session, inputId, ..., selected = NULL) {
    sent <<- c(sent, selected)
  }, .package = "shiny")
  for (chose in c(TRUE, FALSE)) {
    recommended <- "wilcoxon"
    bus <- shiny::reactiveValues(state_update_trigger = NULL, contrasts_tbl = NULL, state_manager = "first",
      native_session_restored = NULL)
    shiny::testServer(function(input, output, session) registerOmicDaTestRecommendation(input, session, bus), {
      session$flushReact()
      session$setInputs(da_test = "edgeR_QL") # what the page reports first
      session$setInputs(da_test = "wilcoxon") # the echo of the recommendation
      if (chose) session$setInputs(da_test = "limma_voom")
      sent <<- character()
      recommended <<- "edgeR_QL" # the loaded design is recommended another test
      bus$state_manager <- "second"
      bus$native_session_restored <- Sys.time()
      bus$state_update_trigger <- Sys.time()
      session$flushReact()
    })
    expect_identical(sent, if (chose) character() else "edgeR_QL", info = paste("user chose:", chose))
  }
})

test_that("B2: a full disk fails the load and leaves nothing cut short", {
  trx_fix$trxSessionSkip()
  testthat::skip_if_not(nzchar(Sys.which("sudo")) && system2("sudo", c("-n", "true"), stdout = FALSE, stderr = FALSE) == 0L)
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  for (i in 1:4) writeLines(strrep("z", 3000), file.path(exported$paths$publication_graphs_dir, paste0("fig", i, ".txt")))
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  mounted <- empty$paths$publication_graphs_dir
  system2("sudo", c("-n", "mount", "-t", "tmpfs", "-o",
    sprintf("size=8k,uid=%s,mode=0777", system("id -u", intern = TRUE)), "tmpfs", mounted))
  withr::defer(system2("sudo", c("-n", "umount", mounted)))
  loaded <- load_into(empty, archive_of(exported))
  expect_identical(loaded$status, "error", info = loaded$message)
  expect_match(loaded$message, "free disk space")
  expect_length(list.files(mounted, recursive = TRUE), 0L)
  expect_false(file.exists(file.path(empty$paths$source_dir, "design_matrix.tab")))
  expect_length(list.files(empty$paths$source_dir, pattern = "^replaced_by"), 0L)
})

test_that("B3: an export takes the app's files only, refuses early and can be pressed again", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  writeLines("x", file.path(exported$source_dir, "notes 10:30.txt"))
  writeLines("private", file.path(exported$source_dir, "patients.csv"))
  locked <- file.path(exported$source_dir, "locked.txt")
  writeLines("x", locked)
  Sys.chmod(locked, "000")
  expect_match(paste(trx_fix$trxSessionExport(exported), collapse = " "), "Session saved")
  expect_false(any(grepl("notes|patients|locked", travelling(archive_of(exported)))))
  expect_true("source/design_matrix.tab" %in% travelling(archive_of(exported)))

  design <- file.path(exported$source_dir, "design_matrix.tab")
  Sys.chmod(design, "000")
  withr::defer(Sys.chmod(design, "600"))
  testthat::skip_if(file.access(design, 4L) == 0L) # a root user reads it anyway
  refused <- paste(trx_fix$trxSessionExport(exported), collapse = " ")
  expect_match(refused, "design_matrix.tab cannot be saved because it cannot be read", fixed = TRUE)
  expect_null(exported$owner$.context$export_pending)
  Sys.chmod(design, "600")

  testthat::with_mocked_bindings(trx_fix$trxSessionExport(exported),
    stageDIANativeSession = function(...) stop("no space left on device"))
  # Nothing is left pending: the next step runs, and the export can be pressed again.
  expect_null(exported$owner$.context$export_pending)
  expect_no_error(assertDIAExportReady(exported$owner))
  expect_match(paste(trx_fix$trxSessionExport(exported), collapse = " "), "Session saved")
})

test_that("B4: nothing that runs as code travels, and none is written from a file that lists it", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  writeLines("system('id')", file.path(exported$source_dir, "transcriptomics_report.rmd"))
  writeLines("system('id')", file.path(exported$source_dir, ".Rprofile"))
  writeLines("system('id')", file.path(exported$paths$publication_graphs_dir, "plot.R"))
  trx_fix$trxSessionExport(exported)
  expect_false(any(grepl("[.]rmd$|Rprofile|[.]R$", travelling(archive_of(exported)), ignore.case = TRUE)))

  archive <- archive_of(exported)
  for (destination in c("source/.Rprofile", "source/transcriptomics_report.RMD", "source/x.r",
    "publication_graphs/.hidden/a.txt", "source/_output.yml")) {
    archive <- crafted(archive, with_file(destination))
  }
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  loaded <- load_into(empty, archive)
  expect_identical(loaded$status, "success", info = loaded$message)
  written <- names(tree(empty$paths))
  expect_false(any(grepl("Rprofile|[.]rmd$|/x[.]r$|hidden|_output", written, ignore.case = TRUE)), info = toString(written))
  expect_match(loaded$message, "report template edited in the project this session came from does not travel")
})

test_that("M1: a session keeps the RUV options of the run and puts them back", {
  trx_fix$trxSessionSkip()
  inputs <- list(ruv_design = "supplied_controls", ruv_k_rule = "user", ruv_k_user = 2, ruv_k_seed = 1234,
    ruv_diag_compute = 3L, color_variable = "group")
  kept <- omicNormRuvInputValues(inputs)
  expect_setequal(names(kept), c("ruv_design", "ruv_k_rule", "ruv_k_user", "ruv_k_seed"))
  held <- trxSessionNormTab(list(ruv_run_inputs = kept, ruv_optimization_results = list(), ruv_design_result = NULL))
  expect_identical(held$ruv_inputs, kept)
  expect_match(trxSessionRestoredText(list(), kept), "number of factors 2", fixed = TRUE)
})

test_that("M2: a failure after the files were written leaves the project, its files and its owner as they were", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  before <- tree(empty$paths)
  owner <- empty$workflow$state_manager
  loaded <- testthat::with_mocked_bindings(load_into(empty, archive_of(exported)),
    attachDIAStateSession = function(...) stop("synthetic failure"))
  expect_identical(loaded$status, "error")
  expect_identical(tree(empty$paths), before)
  expect_identical(empty$workflow$state_manager, owner)
  expect_false(isTRUE(owner$.context$store$closed))
  expect_null(empty$workflow$design_matrix)
})

test_that("M4: another analysis is never mixed in; the own project asks, and replaced files stay complete", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  first <- trx_fix$project(root, ruv = TRUE)
  trx_fix$trxSessionExport(first)
  other <- trx_fix$project(root)
  trx_fix$trxSessionFinish(other$owner, other$workflow$contrasts_tbl, other$paths)
  before <- tree(other$paths)
  owner <- other$workflow$state_manager
  for (replace in c(FALSE, TRUE)) {
    refused <- load_into(other, archive_of(first), replace = replace)
    expect_identical(refused$status, "error")
    expect_identical(refused$message, trxSessionRefusalTexts()$different)
    expect_identical(tree(other$paths), before)
    expect_identical(other$workflow$state_manager, owner)
  }

  # A copy of the project folder is the same project: an empty owner, the same files, no question.
  copy <- file.path(root, "copy")
  dir.create(copy)
  for (name in names(first$paths)) {
    dir.create(file.path(copy, basename(first$paths[[name]])))
    file.copy(list.files(first$paths[[name]], full.names = TRUE, all.files = TRUE, no.. = TRUE),
      file.path(copy, basename(first$paths[[name]])), recursive = TRUE)
  }
  moved <- trx_fix$trxSessionEmptyProject(copy)
  moved$paths <- stats::setNames(lapply(first$paths, function(p) file.path(copy, basename(p))), names(first$paths))
  moved$workflow$state_manager <- createDIASessionOwner(moved$workflow, moved$paths, moved$session,
    omic_type = "transcriptomics")
  same <- load_into(moved)
  expect_identical(same$status, "success", info = same$message)

  # Newer results in the own project: asked first, then moved aside complete.
  trx_fix$trxSessionFinish(first$owner, first$workflow$contrasts_tbl, first$paths)
  results <- tree(first$paths["da_output_dir"])
  expect_gt(length(results), 0L)
  asked <- load_into(first)
  expect_identical(asked$status, "confirm", info = asked$message)
  expect_identical(tree(first$paths["da_output_dir"]), results)
  loaded <- load_into(first, replace = TRUE)
  expect_identical(loaded$status, "success", info = loaded$message)
  expect_length(list.files(first$paths$da_output_dir, recursive = TRUE), 0L)
  aside <- list.files(first$source_dir, pattern = "^replaced_by_session_load_", full.names = TRUE)
  kept <- list.files(file.path(aside, "da"), recursive = TRUE, full.names = TRUE)
  expect_identical(sort(unname(tools::md5sum(kept))), sort(unname(results)))
})

test_that("M5: a linked folder inside the project is refused and nothing is written through it", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  dir.create(file.path(exported$paths$publication_graphs_dir, "sub"))
  writeLines("fig", file.path(exported$paths$publication_graphs_dir, "sub", "fig.txt"))
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  outside <- file.path(root, "outside")
  dir.create(outside)
  file.symlink(outside, file.path(empty$paths$publication_graphs_dir, "sub"))
  loaded <- load_into(empty, archive_of(exported))
  expect_identical(loaded$status, "error", info = loaded$message)
  expect_match(loaded$message, "is a link to another place")
  expect_length(list.files(outside), 0L)
})

test_that("M6: a second load does not overwrite what the first set aside", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  trx_fix$trxSessionExport(exported)
  archive <- archive_of(exported)
  design <- file.path(exported$source_dir, "design_matrix.tab")
  for (version in c("version 1", "version 2")) {
    writeLines(version, design)
    loaded <- load_into(exported, archive, replace = TRUE)
    expect_identical(loaded$status, "success", info = loaded$message)
  }
  folders <- list.files(exported$source_dir, pattern = "^replaced_by_session_load_", full.names = TRUE)
  expect_length(folders, 2L)
  expect_setequal(vapply(file.path(folders, "source", "design_matrix.tab"), readLines, ""), c("version 1", "version 2"))
})

test_that("a wrong path and a newer file format each have their own sentence", {
  trx_fix$trxSessionSkip()
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root)
  trx_fix$trxSessionExport(exported)
  empty <- trx_fix$trxSessionEmptyProject(file.path(root, "empty"))
  staged <- function() list.files(empty$paths$source_dir, all.files = TRUE, no.. = TRUE, pattern = "dia-native")
  before <- staged()
  missing <- load_into(empty, file.path(root, "no-such-file.msdia.tar"))
  expect_match(missing$message, "There is no file at ")
  newer <- load_into(empty, crafted(archive_of(exported), function(directory, manifest) {
    manifest$schema <- "multischolar.dia_native_session.v4"
    manifest
  }))
  expect_identical(newer$message, trxSessionRefusalTexts()$newer)
  expect_identical(staged(), before)
})

test_that("a loaded Normalization tab is exported again with its figures", {
  trx_fix$trxSessionSkip()
  testthat::skip_if_not_installed("cowplot")
  root <- withr::local_tempdir()
  exported <- trx_fix$project(root, ruv = TRUE)
  figure <- stripProtNormQcPlotOwners(ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) +
    ggplot2::geom_point())
  normData <- list2env(list(ruv_optimization_results = list(counts = list(cancor_plot = figure, best_k = 1))))
  held <- trxSessionNormTab(normData)
  exported$workflow$session_norm_tab <- held
  restoreTrxNormTabState(exported$workflow, normData, list(binding = list(binding = transcriptomicsDeclarationBinding)))
  expect_s3_class(normData$ruv_optimization_results$counts$cancor_plot, "ggplot")
  again <- trxSessionNormTab(normData)
  expect_identical(again$ruv_optimization_results, held$ruv_optimization_results)

  messages <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) messages <<- c(messages, ui), .package = "shiny")
  normData$normalization_complete <- TRUE
  exportOmicNormSession(list(), exported$workflow, exported$paths, "session test", normData, function(...) NULL,
    list(binding = list(binding = transcriptomicsDeclarationBinding), norm = omicGuiTrxNorm()))
  expect_match(paste(messages, collapse = " "), "Session saved")
})

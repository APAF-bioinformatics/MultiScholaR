library(testthat)

# VAL-1254 (owner's P-1; G1-35 point 7): the transcriptomics session export and load. Synthetic counts: two groups of
# four biological samples, each sequenced twice (technical replicates, summed by the design step). One project is
# exported after normalisation and loaded in a new R process into a new project folder; another is run without
# interruption. Every table of the differential analysis, the counts, the design with its unwanted factors and the
# record are compared.

trxSessionCorpus <- function(dir) {
  set.seed(20261224)
  bio <- paste0(rep(c("R", "S"), each = 4), 1:4)
  runs <- paste0(rep(bio, each = 2), c("a", "b"))
  group <- rep(c("RPMI", "Sera"), each = 8)
  genes <- sprintf("GENE%04d", 1:600)
  base <- stats::rgamma(length(genes), shape = 2, rate = 0.01)
  batch <- rep(rep(c(0, 1), 4), each = 2)
  loading <- stats::rnorm(length(genes), 0, 0.5)
  effect <- c(rep(1.2, 40), rep(0, length(genes) - 40))
  counts <- vapply(seq_along(runs), function(j) {
    mu <- base * exp(loading * batch[j] + effect * (group[j] == "Sera"))
    stats::rnbinom(length(genes), mu = mu, size = 8)
  }, numeric(length(genes)))
  colnames(counts) <- runs
  utils::write.table(data.frame(GeneID = genes, GeneName = paste0("n", genes), counts), file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE,
    row.names = FALSE)
  design <- data.frame(Run = runs, group = group, tech_rep_group = rep(bio, each = 2), stringsAsFactors = FALSE)
  utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c("contrasts", "Sera_vs_RPMI=groupSera-groupRPMI"), file.path(dir, "contrast_strings.tab"))
  design
}

#' A project at the end of its normalisation: design (replicates summed), filter, finalise, TMM and RUVs or no RUV.
trxSessionNormalised <- function(root, corpus, design, ruv) {
  fixture <- trxDeclarationsOwner(file.path(root, "project"), corpus, design = design,
    technical_replicate_id = "tech_rep_group", sum_technical = TRUE)
  owner <- fixture$owner
  config <- fixture$workflow$config_list
  fixture$workflow$design_matrix <- fixture$object@design_matrix
  runTrxReferenceExpressionFilter(owner, config)
  commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", config, "QC processing complete")
  if (ruv) {
    runTrxReferenceRuvs(owner, trxRuvGridParameters(), config)
  } else {
    runTrxReferenceRuvs(owner, NULL, config, design_parameters = trxRuvDesignParameters("none"))
  }
  fixture
}

#' The differential analysis on a project and everything it saves, without ids and times.
trxSessionFinish <- function(owner, contrasts, paths) {
  runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1),
    contrasts)
  runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, owner, "trx_da_publication", list(), paths)
  object <- withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_ruvs"))
  inputs <- trxAssayInputs(object)
  # Stored products are named by content ids that differ between two runs of one analysis.
  strip <- function(x) {
    if (is.character(x)) x[grepl("^[0-9a-f]{64}$", x)] <- "<stored>"
    if (!is.list(x)) return(x)
    if (!is.null(names(x))) {
      x <- x[!grepl("entity_id|_at$|^products$|^store_identity$|^generated", names(x))]
    }
    lapply(x, strip)
  }
  record <- strip(buildWorkflowAnalysisRecord(owner))
  files <- list.files(paths$da_output_dir, pattern = "[.]csv$", recursive = TRUE, full.names = TRUE)
  list(
    da_files = stats::setNames(lapply(files, function(f) digest::digest(file = f, algo = "sha256")), basename(files)),
    counts = digest::digest(as.matrix(inputs$counts)),
    design = as.data.frame(object@design_matrix),
    summed = object@args$technical_replicates_summed,
    state_history = as.character(unlist(owner$getHistory())),
    steps = record$steps, design_record = record$design, analyses = record$analyses
  )
}

#' An empty project for the load: its folders, a pending owner and a bus.
trxSessionEmptyProject <- function(root) {
  paths <- list(source_dir = file.path(root, "source"), gene_qc_dir = file.path(root, "gene_qc"),
    da_output_dir = file.path(root, "da_genes"), publication_graphs_dir = file.path(root, "publication_graphs"),
    integration_dir = file.path(root, "integration"))
  for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  session <- omicsOwnerSession()
  workflow <- list2env(list(state_update_trigger = NULL, config_list = list(), contrasts_tbl = NULL,
    tab_status = list(setup_import = "pending", design_matrix = "disabled", quality_control = "disabled",
      normalization = "disabled", differential_analysis = "disabled", session_summary = "disabled")))
  workflow$state_manager <- createDIASessionOwner(workflow, paths, session, omic_type = "transcriptomics")
  list(paths = paths, session = session, workflow = workflow, tab = new.env())
}

trxSessionExport <- function(fixture) {
  messages <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) messages <<- c(messages, ui), .package = "shiny")
  normData <- list(normalization_complete = TRUE, assay_names = "counts")
  exportOmicNormSession(list(), fixture$workflow, fixture$paths, "session test", normData, function(...) NULL,
    list(binding = list(binding = transcriptomicsDeclarationBinding), norm = omicGuiTrxNorm()))
  messages
}

trxSessionSkip <- function() {
  for (package in c("edgeR", "RUVSeq", "EDASeq", "ruv", "callr", "pkgload")) testthat::skip_if_not_installed(package)
  testthat::skip_if_not(workflowOwnerCapable())
}

for (ruv in c(TRUE, FALSE)) {
  test_that(sprintf("a loaded transcriptomics session continues exactly (RUVs %s)", if (ruv) "on" else "off"), {
    trxSessionSkip()
    root <- withr::local_tempdir()
    corpus <- file.path(root, "corpus")
    dir.create(corpus)
    design <- trxSessionCorpus(corpus)

    uninterrupted <- trxSessionNormalised(file.path(root, "a"), corpus, design, ruv)
    expected <- trxSessionFinish(uninterrupted$owner, uninterrupted$workflow$contrasts_tbl, uninterrupted$paths)

    exported <- trxSessionNormalised(file.path(root, "b"), corpus, design, ruv)
    messages <- trxSessionExport(exported)
    expect_match(paste(messages, collapse = " "), "Session saved")
    done_before <- buildWorkflowAnalysisRecord(exported$owner)$steps
    expect_true(file.exists(file.path(exported$source_dir, "filtered_session_latest.json")))
    expect_true(file.exists(file.path(exported$source_dir, "filtered_session_summary.txt")))

    # A new project folder holding the two session files only, opened by a new R process.
    target <- file.path(root, "c")
    dir.create(file.path(target, "source"), recursive = TRUE)
    files <- list.files(exported$source_dir, pattern = "^filtered_session.*(tar|json)$", full.names = TRUE)
    expect_length(files, 2L)
    file.copy(files, file.path(target, "source"))

    actual <- callr::r(function(package, target) {
      pkgload::load_all(package, export_all = TRUE, helpers = TRUE, quiet = TRUE)
      helpers <- new.env(parent = globalenv())
      expressions <- parse(file.path(package, "tests", "testthat", "test-ux-fix-trx-session.R"))
      for (e in expressions) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
      project <- helpers$trxSessionEmptyProject(target)
      loaded <- shiny::isolate(loadTrxDaSession(project$session, project$workflow, project$tab, project$paths))
      owner <- project$workflow$state_manager
      before <- if (!is.null(owner)) buildWorkflowAnalysisRecord(owner)$steps
      list(before = before, status = loaded$status, message = loaded$message, tab_status = project$workflow$tab_status,
        marked = length(project$session$userData$exported_work),
        sources = list.files(project$paths$source_dir),
        result = helpers$trxSessionFinish(owner, project$workflow$contrasts_tbl, project$paths))
    }, list(package = trxDeclRoot(), target = target))

    expect_identical(actual$status, "success")
    # The record of the loaded analysis is the exporting project's, step for step, values and ids alike.
    expect_identical(actual$before, done_before)
    # The desktop window's shared "exported" signal, where the application has it.
    if (!is.null(get0("markSessionExported", mode = "function"))) expect_identical(actual$marked, 1L)
    expect_match(actual$message, "loaded. Next: press 'Run Differential Expression'")
    expect_identical(actual$tab_status$normalization, "complete")
    expect_identical(actual$tab_status$differential_analysis, "pending")
    expect_true("design_matrix.tab" %in% actual$sources)
    expect_true(length(expected$da_files) > 0L)
    expect_identical(nrow(expected$design), 8L)
    expect_false(is.null(expected$summed))
    expect_identical(any(startsWith(names(expected$design), "W_")), ruv)
    for (name in names(expected)) expect_identical(actual$result[[name]], expected[[name]], info = name)
  })
}

test_that("a damaged or foreign session file is refused in a sentence and the open project is untouched", {
  trxSessionSkip()
  root <- withr::local_tempdir()
  corpus <- file.path(root, "corpus")
  dir.create(corpus)
  design <- trxSessionCorpus(corpus)
  exported <- trxSessionNormalised(file.path(root, "a"), corpus, design, FALSE)
  trxSessionExport(exported)
  archive <- list.files(exported$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)

  open <- trxSessionNormalised(file.path(root, "b"), corpus, design, FALSE)
  owner <- open$workflow$state_manager
  head <- getWorkflowStateReference(owner)
  listing <- function() {
    files <- list.files(open$source_dir, recursive = TRUE, all.files = TRUE)
    stats::setNames(tools::md5sum(file.path(open$source_dir, files)), files)
  }
  before <- listing()

  bytes <- readBin(archive, "raw", n = file.size(archive))
  cut <- file.path(root, "cut.msdia.tar")
  writeBin(bytes[seq_len(length(bytes) %/% 2L)], cut)
  text <- file.path(root, "text.msdia.tar")
  writeLines("not a session", text)
  # Bytes inside the largest member (not a tar header or padding, where a change alters nothing that is read).
  changed <- file.path(root, "changed.msdia.tar")
  listing_lines <- system2("tar", c("--list", "--verbose", "--block-number", "--file", shQuote(archive)), stdout = TRUE)
  fields <- strsplit(grep("^block [0-9]+: -", listing_lines, value = TRUE), " +")
  size <- vapply(fields, function(x) as.numeric(x[[5L]]), 0)
  block <- vapply(fields, function(x) as.numeric(sub(":", "", x[[2L]])), 0)
  stopifnot(max(size) > 128)
  at <- (block[[which.max(size)]] + 1) * 512 + 32 + seq_len(64L)
  writeBin(replace(bytes, at, as.raw(255L - as.integer(bytes[at]))), changed)
  for (file in c(cut, text, changed)) {
    loaded <- shiny::isolate(loadTrxDaSession(open$session, open$workflow, new.env(), open$paths, chosen = file))
    expect_identical(loaded$status, "error", info = file)
    expect_identical(loaded$message, trxSessionRefusalTexts()$damaged, info = file)
  }

  # A proteomics session (the same format) is refused by its omic.
  native <- new.env()
  for (e in parse(testthat::test_path("test-workflow-native-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name("makeDIANativeSessionFixture"))) {
      native$make <- eval(e[[3L]], environment())
    }
  }
  prot <- native$make(withr::local_tempdir())
  withr::defer(closeDIAStateAdapter(prot$manager))
  other <- runDIANativeSessionExport(prot$manager, prot$metadata, withr::local_tempdir())
  loaded <- shiny::isolate(loadTrxDaSession(open$session, open$workflow, new.env(), open$paths,
    chosen = other$publication$archive_path))
  expect_identical(loaded$message, sprintf(trxSessionRefusalTexts()$other, "proteomics"))

  expect_identical(open$workflow$state_manager, owner)
  expect_identical(getWorkflowStateReference(owner), head)
  expect_identical(listing(), before)

  # No session in the project, and none chosen.
  empty <- trxSessionEmptyProject(file.path(root, "empty"))
  loaded <- shiny::isolate(loadTrxDaSession(empty$session, empty$workflow, empty$tab, empty$paths))
  expect_identical(loaded$status, "missing")
  expect_identical(loaded$message, trxSessionRefusalTexts()$none)

  # A project file that differs from the session's is asked about, then moved aside, not lost.
  writeLines("changed after the export", file.path(exported$source_dir, "design_matrix.tab"))
  asked <- shiny::isolate(loadTrxDaSession(exported$session, exported$workflow, new.env(), exported$paths))
  expect_identical(asked$status, "confirm", info = asked$message)
  expect_identical(readLines(file.path(exported$source_dir, "design_matrix.tab")), "changed after the export")
  loaded <- shiny::isolate(loadTrxDaSession(exported$session, exported$workflow, new.env(), exported$paths,
    replace = TRUE))
  expect_identical(loaded$status, "success", info = loaded$message)
  expect_match(loaded$message, "files? (was|were) moved out of this project to ")
  aside <- list.files(exported$source_dir, pattern = "^replaced_by_session_load_", full.names = TRUE)
  expect_identical(readLines(file.path(aside, "source", "design_matrix.tab")), "changed after the export")
})

test_that("the proteomics load refuses a transcriptomics session", {
  trxSessionSkip()
  root <- withr::local_tempdir()
  corpus <- file.path(root, "corpus")
  dir.create(corpus)
  design <- trxSessionCorpus(corpus)
  exported <- trxSessionNormalised(file.path(root, "a"), corpus, design, FALSE)
  trxSessionExport(exported)
  archive <- list.files(exported$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
  imported <- openDIANativeSession(archive, root)
  workflow <- list2env(list(state_manager = NULL))
  expect_error(adoptDIANativeSession(imported, workflow, omicsOwnerSession(), root), "not from proteomics",
    class = "workflow_session_unsupported")
  expect_null(workflow$state_manager)
})

test_that("a session loaded over a finished analysis in the same window replaces it and runs again", {
  trxSessionSkip()
  root <- withr::local_tempdir()
  corpus <- file.path(root, "corpus")
  dir.create(corpus)
  design <- trxSessionCorpus(corpus)
  open <- trxSessionNormalised(file.path(root, "a"), corpus, design, TRUE)
  trxSessionExport(open)
  first <- trxSessionFinish(open$owner, open$workflow$contrasts_tbl, open$paths)
  loaded <- shiny::isolate(loadTrxDaSession(open$session, open$workflow, new.env(), open$paths, replace = TRUE))
  expect_identical(loaded$status, "success", info = loaded$message)
  again <- trxSessionFinish(open$workflow$state_manager, open$workflow$contrasts_tbl, open$paths)
  for (name in names(first)) expect_identical(again[[name]], first[[name]], info = name)
})

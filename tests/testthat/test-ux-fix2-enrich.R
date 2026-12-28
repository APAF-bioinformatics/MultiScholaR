# UX review, round two, lane "enrich" (CONSOLIDATED-FULL G1-17..21, G3-35..38, G3-41). Synthetic values only; no
# service is called (g:Profiler's `gost` is replaced).

# --- G1-18: a negative fold-change cutoff is refused, never flipped --------------------------------------------------

test_that("G1-18: a negative cutoff is refused by the parameter check, naming the box", {
  expect_error(validateProtEnrichProcessParameters("9606", 0, -1, 0.05),
    "Enter the down cutoff without a minus sign", class = "workflow_enrichment_input")
  expect_error(validateProtEnrichProcessParameters("9606", -0.5, 0, 0.05),
    "Enter the up cutoff without a minus sign", class = "workflow_enrichment_input")
  ok <- validateProtEnrichProcessParameters("9606", 0, 1, 0.05)
  expect_identical(c(ok$up_cutoff, ok$down_cutoff), c(0, 1))
})

test_that("G1-18: processEnrichments refuses a negative cutoff before any list is formed", {
  expect_error(processEnrichments(NULL, "9606", down_cutoff = -1, pathway_dir = tempdir()),
    class = "workflow_enrichment_input")
})

test_that("G1-18: the page says so under the box, and the labels say which way each cutoff goes", {
  html <- as.character(mod_omic_enrich_ui("x", omicGuiConfig("proteomics")$enrichment))
  expect_match(html, "Up list: log2 fold change above", fixed = TRUE)
  expect_match(html, "Down list: log2 fold change below minus", fixed = TRUE)
  expect_match(html, "input[&#39;x-down_cutoff&#39;] &lt; 0", fixed = TRUE)
  expect_match(html, "Enter the down cutoff without a minus sign", fixed = TRUE)
})

test_that("G1-18: a step recorded with a negative cutoff replays to its tables and says so; a new run refuses it", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("clusterProfiler")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  work <- withr::local_tempdir()
  annotations <- goPropAnnotate(goPropT7Raw(), file.path(work, "cache"))
  run_with <- function(root) {
    utils::capture.output(result <- suppressMessages(suppressWarnings(
      goPropRunProject(root, annotations, down_cutoff = -4))))
    result
  }
  expect_error(run_with(file.path(work, "new")), "Enter the down cutoff without a minus sign")
  made_before <- local({
    testthat::local_mocked_bindings(checkEnrichmentCutoffs = function(...) invisible(TRUE))
    run_with(file.path(work, "project"))
  })
  record <- jsonlite::read_json(made_before$record, simplifyVector = FALSE)
  said <- character()
  utils::capture.output(replayed <- withCallingHandlers(suppressMessages(
    goPropReplay(file.path(work, "project"), record, file.path(work, "replay"))),
    workflow_replay_earlier_rule = function(warning) said <<- c(said, conditionMessage(warning)),
    warning = function(warning) invokeRestart("muffleWarning")))
  expect_length(said, 1L)
  expect_match(said, "was recorded with a negative fold-change cutoff", fixed = TRUE)
  before <- goPropRunEvidence(made_before$state, made_before$paths$pathway_dir)
  again <- goPropRunEvidence(replayed$state, replayed$pathway_dir)
  expect_gt(sum(grepl("\\.tsv$", before$files$file)), 0L)
  expect_identical(again$tables, before$tables)
  expect_identical(again$files, before$files)
  expect_null(getOption("MultiScholaR.enrichment_cutoff_sign"))
})

# --- G1-20: a dot stands at the height of its own p-value ----------------------------------------------------------

test_that("G1-20: every dot of both plots is at minus log10 of its value", {
  p <- c(0.03, 1, 1, 0.5)
  gost <- list(result = data.frame(source = c("GO:BP", "GO:BP", "KEGG", "REAC"), term_name = letters[1:4],
    term_id = LETTERS[1:4], term_size = 10:13, intersection_size = 2:5, p_value = p, stringsAsFactors = FALSE),
    meta = list(query_metadata = list(user_threshold = 0.05)))
  plot <- buildEnrichmentGgplot(gost, "B_vs_A", "up")
  dots <- ggplot2::layer_data(plot, 2L)
  expect_equal(sort(dots$y), sort(-log10(p)), tolerance = 1e-12)

  skip_if_not_installed("clusterProfiler")
  cp <- suppressMessages(clusterProfiler::enricher(gene = paste0("P", 1:12), universe = paste0("P", 1:100),
    TERM2GENE = data.frame(term = rep(c("GO:1", "GO:2"), each = 20), gene = paste0("P", c(1:20, 8:27))),
    pvalueCutoff = 1, qvalueCutoff = 1))
  cp_plot <- buildEnrichmentGgplot(cp, "B_vs_A", "up")
  cp_dots <- ggplot2::layer_data(cp_plot, 2L)
  expect_equal(sort(cp_dots$y), sort(-log10(cp@result$qvalue)), tolerance = 1e-12)
})

# --- G1-21: the files of earlier runs leave the pathway folder; nothing else does ----------------------------------

test_that("G1-21: after a run without terms no table of an earlier run stays, and other files are untouched", {
  dir <- withr::local_tempdir()
  pathway <- file.path(dir, "pathway_enrichment")
  dir.create(file.path(pathway, "string_db"), recursive = TRUE)
  earlier <- c("B_vs_A_up_enrichment_results.tsv", "B_vs_A_up_enrichment_plot.html",
    "B_vs_A_up_enrichment_plot.png", "B_vs_A_down_enrichment_results.tsv")
  mine <- c("notes.txt", "my_figure.png", "string_db/x_up_enrichment_results.tsv")
  writeLines("old", file.path(pathway, "B_vs_A_down_enrichment_results.tsv"))
  for (file in c(earlier, mine)) writeLines(file, file.path(pathway, file))
  results <- createEnrichmentResults(tibble::tibble(contrasts = "B_vs_A"))
  results@enrichment_data <- list(B_vs_A = list(up = NULL, down = list(result = data.frame(term_id = "GO:1"))))

  moved_to <- archiveEarlierEnrichmentFiles(pathway, results)

  expect_setequal(list.files(pathway, recursive = TRUE), c("B_vs_A_down_enrichment_results.tsv", mine))
  expect_setequal(list.files(moved_to), earlier[1:3])
  expect_identical(dirname(moved_to), paste0(pathway, "_earlier_runs"))
  expect_null(archiveEarlierEnrichmentFiles(pathway, results))
})

# --- G1-17: a tested term is not a found term ----------------------------------------------------------------------

test_that("G1-17: a list with no significant term shows 0 of the tested number in status, summary, table and zip", {
  skip_if_not_installed("clusterProfiler")
  # Three sets of 20 of 100 proteins; the lists are spread evenly over them, so nothing is significant.
  sets <- data.frame(term = rep(c("GO:1", "GO:2", "GO:3"), each = 20), gene = paste0("P", 1:60))
  one <- function(genes) {
    result <- suppressMessages(clusterProfiler::enricher(gene = genes, universe = paste0("P", 1:100), TERM2GENE = sets,
      pvalueCutoff = 0.05))
    result <- addEnrichmentFamilyAdjustment(result, "bh_whole_family")
    attr(result, "enrichment_plot_inputs") <- list(q_cutoff = 0.05, significance_rule = "bh_whole_family")
    result
  }
  stored <- createEnrichmentResults(tibble::tibble(contrasts = "B_vs_A"))
  stored@enrichment_data <- list(B_vs_A = list(up = one(paste0("P", c(1:2, 21:22, 61:66))),
    down = one(paste0("P", c(3, 23, 67:74)))))
  shown <- buildProtEnrichAllContrastResults(stored, list(method = "clusterprofiler"))$B_vs_A$clusterprofiler_results

  rows <- nrow(shown)
  expect_gt(rows, 0L)
  expect_identical(shown$Significant, rep("no", rows))
  expect_identical(which(names(shown) == "Significant"), which(names(shown) == "Description") + 1L)
  status <- formatProtEnrichStatusText(TRUE, list(method = "clusterprofiler", species_name = "Taxon ID 1"), "B_vs_A",
    0, 0, 0.05, clusterprofilerResults = shown)
  expect_match(status, "[WARNING] The analysis finished and found no significant term", fixed = TRUE)
  summary <- formatProtEnrichClusterProfilerSummaryText(shown, selectedContrast = "B_vs_A")
  zip <- withr::local_tempfile(fileext = ".zip")
  writeProtEnrichResultsDownloadArchive(zip, "B_vs_A", list(method = "clusterprofiler", species_name = "Taxon ID 1"), "1",
    0, 0, 0.05, clusterprofilerResults = shown, tempDir = withr::local_tempdir())
  out <- withr::local_tempdir()
  utils::unzip(zip, exdir = out)
  text <- paste(readLines(file.path(out, "enrichment_analysis_summary.txt")), collapse = "\n")
  for (place in list(status, summary, text)) {
    expect_match(place, "Up list: 0 of 3 terms significant.", fixed = TRUE)
    expect_match(place, "Down list: 0 of 3 terms significant.", fixed = TRUE)
  }
  table <- utils::read.delim(file.path(out, "clusterProfileR_results.tsv"))
  expect_identical(table$Significant, rep("no", rows))
})

# --- G3-35: the tab the run did not use has no figure --------------------------------------------------------------

test_that("G3-35: the unused tab shows the sentence and draws no plot, and no table", {
  gost <- list(result = data.frame(source = "GO:BP", term_name = "a", term_id = "GO:1", term_size = 10,
    intersection_size = 2, p_value = 0.01, stringsAsFactors = FALSE),
    meta = list(query_metadata = list(user_threshold = 0.05)))
  results <- createEnrichmentResults(tibble::tibble(contrasts = "B_vs_A"))
  results@enrichment_data <- list(B_vs_A = list(up = gost, down = NULL))
  shown <- function(input, output, session) {
    output$plot <- renderProtEnrichClusterProfilerPlot(TRUE, results, "B_vs_A",
      unusedMessage = function() omicEnrichUnusedTabMessage("gprofiler2", "clusterprofiler"))
  }
  shiny::testServer(shown, {
    expect_error(output$plot, "This run used g:Profiler, so this tab is empty", fixed = TRUE)
  })
  expect_null(omicEnrichUnusedTabMessage("gprofiler2", "gprofiler2"))
  expect_null(omicEnrichUnusedTabMessage(NULL, "gprofiler2"))
})

# --- G3-41: g:Profiler not reached ---------------------------------------------------------------------------------

test_that("G3-41: a list that g:Profiler answered with no terms is asked once", {
  skip_if_not_installed("gprofiler2")
  calls <- 0L
  testthat::local_mocked_bindings(gost = function(...) {
    calls <<- calls + 1L
    NULL
  }, .package = "gprofiler2")
  suppressMessages(perform_enrichment(data.frame(gene_name = c("A", "B")), species = "hsapiens", threshold = 0.05,
    sources = "GO:BP", domain_scope = "custom", custom_bg = c("A", "B", "C"), wait_time = 0,
    protein_id_column = "gene_name"))
  expect_identical(calls, 1L)
})

# --- G3-37: the settings as entered, and the correction ------------------------------------------------------------

test_that("G3-37: status and zip hold the same settings, unrounded, with the g:Profiler correction", {
  table <- data.frame(term_name = "a", directionality = "positive", stringsAsFactors = FALSE)
  status <- formatProtEnrichStatusText(TRUE, list(method = "gprofiler2", species_name = "Homo sapiens"), "B_vs_A",
    0.585, 0.25, 0.0123, gprofilerResults = table, correctionMethod = "gSCS")
  for (line in c("Up log2FC cutoff: 0.585", "Down log2FC cutoff: 0.25", "Q-value cutoff: 0.0123", "Correction: g:SCS")) {
    expect_match(status, line, fixed = TRUE)
  }
  zip <- withr::local_tempfile(fileext = ".zip")
  writeProtEnrichResultsDownloadArchive(zip, "B_vs_A", list(method = "gprofiler2", species_name = "Homo sapiens"),
    "9606", 0.585, 0.25, 0.0123, gprofilerResults = table, tempDir = withr::local_tempdir(), correctionMethod = "gSCS")
  out <- withr::local_tempdir()
  utils::unzip(zip, exdir = out)
  text <- readLines(file.path(out, "enrichment_analysis_summary.txt"))
  expect_true(all(c("Up log2FC Cutoff: 0.585", "Down log2FC Cutoff: 0.25", "Adjusted p-value cutoff: 0.0123",
    "Correction: g:SCS") %in% text))
})

# --- G3-38: readable p-values, no repeated column on screen ----------------------------------------------------------

test_that("G3-38: p-value columns are formatted by three figures and the repeated g:Profiler columns are not shown", {
  table <- data.frame(term_name = "a", p_value = 3.2e-08, intersection_size = 3L, source = "GO:BP",
    Description = "a", p.adjust = 3.2e-08, Count = 3L, data_source = "GO:BP", stringsAsFactors = FALSE)
  shown <- protEnrichGprofilerScreenTable(table)
  expect_identical(names(shown), c("term_name", "p_value", "intersection_size", "source"))
  widget <- formatEnrichmentPValueColumns(DT::datatable(shown, rownames = FALSE), "p_value")
  definition <- widget$x$options$columnDefs[[length(widget$x$options$columnDefs)]]
  expect_identical(definition$targets, 1L)
  expect_match(as.character(definition$render), "toExponential(2)", fixed = TRUE)
  expect_identical(widget$x$data$p_value, 3.2e-08) # the value itself is untouched
})

# --- Second pass: what a run without terms says, the screen tables, and a project opened again ----------------------

test_that("a clusterProfiler run with nothing to test names its two lists and no other method", {
  text <- formatProtEnrichStatusText(TRUE, list(method = "clusterprofiler", species_name = "Taxon ID 1"), "B_vs_A",
    0, 0, 0.05, noList = data.frame(comparison = "B_vs_A", direction = c("up", "down")))
  expect_no_match(text, "gprofiler2", fixed = TRUE)
  expect_match(text, "Up list: no list (no protein passed the cutoffs)", fixed = TRUE)
  expect_match(text, "Down list: no list (no protein passed the cutoffs)", fixed = TRUE)
})

test_that("the g:Profiler screen table names the term before its numbers", {
  table <- data.frame(query = "q", significant = TRUE, p_value = 0.01, term_id = "GO:1", source = "GO:BP",
    term_name = "a term", data_source = "GO:BP")
  expect_identical(names(protEnrichGprofilerScreenTable(table)),
    c("query", "significant", "term_name", "p_value", "term_id", "source"))
})

test_that("the clusterProfiler screen table rounds the ratio columns like the p-values", {
  table <- data.frame(ID = "GO:1", RichFactor = 1 / 3, FoldEnrichment = 10 / 3, zScore = sqrt(2), pvalue = 0.01)
  formatted <- NULL
  renderProtEnrichClusterProfilerResultsTable(table, renderDtFn = function(expr, ...) expr,
    datatableFn = function(data, ...) data,
    formatRoundFn = function(shown, columns) {
      formatted <<- columns
      shown
    })
  expect_identical(formatted, c("pvalue", "RichFactor", "FoldEnrichment", "zScore"))
})

test_that("a project opened again says where the earlier run's tables are; a new project says nothing", {
  dir <- withr::local_tempdir()
  empty <- list(analysis_complete = FALSE)
  expect_null(omicEnrichEarlierRunNote(empty, dir))
  writeLines("x", file.path(dir, "B_vs_A_up_enrichment_results.tsv"))
  note <- omicEnrichEarlierRunNote(empty, dir)
  expect_match(note, dir, fixed = TRUE)
  # Without a differential analysis the Run is off, so that step is named first.
  expect_match(note, "Run the analysis up to the differential analysis (Differential abundance tab).", fixed = TRUE)
  expect_match(note, "press 'Run Enrichment Analysis'", fixed = TRUE)
  expect_match(omicEnrichEarlierRunNote(list(analysis_complete = FALSE, da_results_data = list()), dir),
    "Press 'Run Enrichment abundance' to run again", fixed = TRUE)
  expect_null(omicEnrichEarlierRunNote(list(analysis_complete = TRUE), dir))
})

test_that("the download before any run says so and claims no failure", {
  written <- NULL
  write <- function(note) writeProtEnrichResultsDownloadArchive(file = tempfile(), selectedContrast = "",
    methodInfo = list(method = "clusterprofiler", species_name = "s"), organismTaxid = "1", upCutoff = 0,
    downCutoff = 0, qCutoff = 0.05, writeLinesFn = function(text, path) written <<- text,
    zipFn = function(zipfile, files, flags) NULL, notRunNote = note)
  write("No enrichment analysis has finished on this page, so there are no results to download.")
  expect_match(written, "No enrichment analysis has finished on this page", fixed = TRUE)
  expect_no_match(written, "may have failed", fixed = TRUE)
  expect_no_match(written, "terms:", fixed = TRUE)
  write(NULL)
  expect_match(written, "No result files: there are no terms to save.", fixed = TRUE)
  expect_no_match(written, "gprofiler2 terms", fixed = TRUE)
})

# --- The audit's corrections ---------------------------------------------------------------------------------------

test_that("M1: under the q-value rule the tested number is the number of terms in the result and its saved table", {
  skip_if_not_installed("clusterProfiler")
  terms <- data.frame(term = rep(paste0("GO:", 1:3), each = 20), gene = paste0("P", c(1:20, 8:27, 60:79)))
  result <- suppressMessages(clusterProfiler::enricher(gene = paste0("P", 1:12), universe = paste0("P", 1:100),
    TERM2GENE = terms, pvalueCutoff = 1, qvalueCutoff = 1))
  # The third term holds no protein of the list, so it has no row although it is one of the gene sets.
  expect_identical(c(nrow(result@result), length(result@geneSets)), c(2L, 3L))
  expect_identical(enrichmentTermSignificance(result)$tested, 2L)
})

test_that("L2: a file of the user whose name ends like the app's stays; L3: nothing movable leaves no dated folder", {
  dir <- withr::local_tempdir()
  pathway <- file.path(dir, "pathway_enrichment")
  dir.create(pathway)
  mine <- c("my_checked_copy_B_vs_A_up_enrichment_results.tsv", "Figure3_up_enrichment_plot.png")
  earlier <- c("B_vs_A_up_enrichment_results.tsv", "C_vs_A_down_enrichment_plot.png")
  for (file in c(mine, earlier)) writeLines(file, file.path(pathway, file))
  results <- createEnrichmentResults(tibble::tibble(contrasts = "B_vs_A"))
  results@enrichment_data <- list(B_vs_A = list(up = NULL, down = NULL))
  Sys.chmod(pathway, "555")
  withr::defer(Sys.chmod(pathway, "755"))
  skip_if(file.access(pathway, 2L) == 0L, "the folder stays writable for this user")
  warned <- tryCatch(archiveEarlierEnrichmentFiles(pathway, results, "C_vs_A"),
    workflow_enrichment_earlier_files = conditionMessage)
  expect_match(warned, "pathway_enrichment", fixed = TRUE)
  expect_false(dir.exists(paste0(pathway, "_earlier_runs")))
  Sys.chmod(pathway, "755")
  moved_to <- archiveEarlierEnrichmentFiles(pathway, results, "C_vs_A")
  expect_setequal(list.files(moved_to), earlier)
  expect_setequal(list.files(pathway), mine)
})

test_that("L4: a service that fails is not put down to the user's connection", {
  expect_match(omicEnrichUnreachableText(), "g:Profiler did not answer or could not be reached", fixed = TRUE)
  expect_match(omicEnrichUnreachableText(), "try again later", fixed = TRUE)
})

test_that("L5: a reply without a result field is asked again; an empty result is an answer", {
  skip_if_not_installed("gprofiler2")
  calls <- 0L
  reply <- NULL
  testthat::local_mocked_bindings(get_version_info = function(...) list(gprofiler_version = "e111_eg58_p18"),
    gprofiler_request = function(url, payload) {
      calls <<- calls + 1L
      reply
    }, .package = "gprofiler2")
  ask <- function() {
    calls <<- 0L
    failed <- FALSE
    value <- suppressMessages(withCallingHandlers(perform_enrichment(data.frame(id = c("A", "B")), species = "hsapiens",
      threshold = 0.05, sources = "GO:BP", domain_scope = "custom", custom_bg = c("A", "B", "C"), max_retries = 2,
      wait_time = 0, protein_id_column = "id"), multischolar_enrichment_service_failure = function(c) failed <<- TRUE))
    list(value = value, calls = calls, failed = failed)
  }
  reply <- list(message = "internal error")
  expect_identical(ask(), list(value = NULL, calls = 2L, failed = TRUE))
  reply <- list(result = list(), meta = list())
  expect_identical(ask(), list(value = NULL, calls = 1L, failed = FALSE))
})

test_that("N1: a list without any returned term gives no count", {
  expect_identical(protEnrichSignificantLines(list(), character()[c("up", "down")], "up"),
    "Up list: the run returned no terms for this list.")
})

test_that("N2: an empty cutoff box is named in plain words", {
  expect_error(validateProtEnrichProcessParameters("9606", NA_real_, 0, 0.05), "Enter a number in the up cutoff box.",
    fixed = TRUE)
  expect_error(validateProtEnrichProcessParameters("9606", 0, 0, NULL), "Enter a number in the Q-value cutoff box.",
    fixed = TRUE)
})

test_that("N3: the notice of out-of-date results is one the next Run takes down", {
  session <- list(userData = new.env())
  testthat::local_mocked_bindings(showNotification = function(...) "stale-1",
    removeNotification = function(...) NULL, .package = "shiny")
  testthat::local_mocked_bindings(omicEnrichManifestCurrent = function(...) FALSE)
  utils::capture.output(runOmicEnrichAnalysis(list(selected_contrast = "B_vs_A", organism_taxid = "9606",
    up_cutoff = 0, down_cutoff = 0), list(da_results_data = list()), NULL, NULL, list(), session = session))
  expect_identical(session$userData$omicEnrichNotices, "stale-1")
})

test_that("a notice is shown when there is no session to remember it in", {
  shown <- FALSE
  omicEnrichRememberNotice(NULL, {
    shown <- TRUE
    "n"
  })
  expect_true(shown)
})

test_that("N4: a very large cutoff is shown in powers of ten", {
  expect_identical(protEnrichValue(1e300), "1e+300")
  expect_identical(c(protEnrichValue(0.05), protEnrichValue(0), protEnrichValue(1e6)), c("0.05", "0", "1000000"))
})

test_that("G1-27: the tables' buttons name the page they save, and the page says where the whole table is", {
  table <- data.frame(ID = "GO:1", pvalue = 0.01)
  options <- NULL
  capture <- function(data, ...) {
    options <<- list(...)$options
    data
  }
  renderProtEnrichClusterProfilerResultsTable(table, renderDtFn = function(expr, ...) expr, datatableFn = capture,
    formatRoundFn = function(shown, columns) shown)
  labels <- c("Copy this page", "CSV (this page)", "Excel (this page)")
  expect_identical(vapply(options$buttons, function(button) button$text, ""), labels)
  options <- NULL
  renderProtEnrichGprofilerResultsTable(data.frame(p_value = 0.01, term_name = "a"), renderDtFn = function(expr, ...) expr,
    datatableFn = capture, formatRoundFn = function(shown, columns) shown)
  expect_identical(vapply(options$buttons, function(button) button$text, ""), labels)
  html <- as.character(mod_omic_enrich_ui("x", omicGuiConfig("proteomics")$enrichment))
  expect_match(html, "buttons save the page on screen", fixed = TRUE)
})

# --- Third pass: no differential analysis, the g:Profiler counts, the download's name, the way back ------------------

test_that("Run without a differential analysis says what is missing and where to go", {
  shown <- list()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) {
    shown[[length(shown) + 1L]] <<- as.character(ui)
    "id"
  }, .package = "shiny")
  input <- list(selected_contrast = NULL, organism_taxid = "9606")
  utils::capture.output(runOmicEnrichAnalysis(input, list(da_results_data = NULL), NULL, list(), list()))
  expect_length(shown, 1L)
  expect_match(shown[[1L]], "There is no differential analysis to test yet", fixed = TRUE)
  expect_match(shown[[1L]], "Differential abundance tab", fixed = TRUE)
})

test_that("the Run button is off and the status says why until a differential analysis is held", {
  enabled <- logical()
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) enabled <<- c(enabled, on))
  source_dir <- withr::local_tempdir()
  writeLines("{}", file.path(source_dir, "filtered_session_latest.json"))
  config <- omicGuiConfig("proteomics")$enrichment
  shiny::testServer(function(input, output, session) {
    tab <<- runOmicEnrichServer(input, output, session, "x", shiny::reactiveValues(),
      list(source_dir = source_dir, pathway_dir = withr::local_tempdir()), config, NULL)
  }, {
    session$flushReact()
    expect_identical(enabled, FALSE)
    expect_match(output$enrichment_status, "'Run Enrichment Analysis' is off", fixed = TRUE)
    expect_match(output$enrichment_status, "press 'Load Filtered Session'", fixed = TRUE)
    tab$da_results_data <- list()
    session$flushReact()
    expect_identical(enabled, c(FALSE, TRUE))
    expect_match(output$enrichment_status, "[WAITING] Ready for analysis", fixed = TRUE)
  })
})

test_that("the way back names Load Filtered Session only when normalised data were saved", {
  dir <- withr::local_tempdir()
  expect_no_match(omicEnrichNoDaText(dir), "Load Filtered Session", fixed = TRUE)
  writeLines("x", file.path(dir, "filtered_session_data_latest.rds"))
  expect_match(omicEnrichNoDaText(dir), "press 'Load Filtered Session', and if no results appear there, 'Run differential abundance'", fixed = TRUE)
  expect_match(omicEnrichNoDaText(dir), "If loading stops with an error, run the analysis again from the import.",
    fixed = TRUE)
  writeLines("x", file.path(dir, "B_vs_A_up_enrichment_results.tsv"))
  expect_match(omicEnrichEarlierRunNote(list(analysis_complete = FALSE), dir, dir), "Load Filtered Session", fixed = TRUE)
})

test_that("a g:Profiler run reports no clusterProfiler count, on the page and in the download", {
  method <- list(method = "gprofiler2", species_name = "Homo sapiens")
  found <- data.frame(term_id = c("a", "b"))
  status <- formatProtEnrichStatusText(TRUE, method, "B_vs_A", 0, 0, 0.05, gprofilerResults = found)
  expect_match(status, "* gprofiler2: 2 terms", fixed = TRUE)
  expect_no_match(status, "clusterProfileR", fixed = TRUE)
  written <- NULL
  writeProtEnrichResultsDownloadArchive(file = tempfile(), selectedContrast = "B_vs_A", methodInfo = method,
    organismTaxid = "9606", upCutoff = 0, downCutoff = 0, qCutoff = 0.05, gprofilerResults = found,
    writeLinesFn = function(text, path) written <<- text, writeTsvFn = function(...) NULL,
    zipFn = function(zipfile, files, flags) NULL)
  expect_match(written, "gprofiler2 terms: 2", fixed = TRUE)
  expect_no_match(written, "clusterProfileR", fixed = TRUE)
})

test_that("the download before any differential analysis has a proper name", {
  for (none in list(NULL, "")) {
    expect_identical(buildProtEnrichResultsDownloadFilename(none, date = as.Date("2026-01-02")),
      "Enrichment_results_no_run_2026-01-02.zip")
  }
})

# --- The second audit's corrections ---------------------------------------------------------------------------------

test_that("M1: a data-version reply without a version, or a null result, is no answer", {
  skip_if_not_installed("gprofiler2")
  calls <- 0L
  version <- list(message = "maintenance")
  testthat::local_mocked_bindings(get_version_info = function(...) version,
    gprofiler_request = function(url, payload) {
      calls <<- calls + 1L
      list(result = NULL, message = "maintenance")
    }, .package = "gprofiler2")
  ask <- function() {
    calls <<- 0L
    failed <- FALSE
    value <- suppressMessages(withCallingHandlers(perform_enrichment(data.frame(id = c("A", "B")), species = "hsapiens",
      threshold = 0.05, sources = "GO:BP", domain_scope = "custom", custom_bg = c("A", "B", "C"), max_retries = 2,
      wait_time = 0, protein_id_column = "id"), multischolar_enrichment_service_failure = function(c) failed <<- TRUE))
    list(value = value, calls = calls, failed = failed)
  }
  # No version: the list is never sent.
  expect_identical(ask(), list(value = NULL, calls = 0L, failed = TRUE))
  version <- list(gprofiler_version = "e111_eg58_p18")
  expect_identical(ask(), list(value = NULL, calls = 2L, failed = TRUE))
})

test_that("N1: when only some files move, the warning names the folder the others went to", {
  root <- withr::local_tempdir()
  pathway <- file.path(root, "pathway_enrichment")
  dir.create(pathway)
  files <- c("B_vs_A_up_enrichment_results.tsv", "B_vs_A_down_enrichment_results.tsv")
  for (file in files) writeLines("x", file.path(pathway, file))
  # The down file cannot be moved: the function sees its own `file.rename`.
  archive <- archiveEarlierEnrichmentFiles
  own <- new.env(parent = environment(archive))
  own$file.rename <- function(from, to) if (grepl("_up_", from)) base::file.rename(from, to) else FALSE
  environment(archive) <- own
  said <- tryCatch(archive(pathway, methods::new("EnrichmentResults"), "B_vs_A"),
    workflow_enrichment_earlier_files = conditionMessage)
  expect_match(said, "The others were moved to", fixed = TRUE)
  expect_match(said, "pathway_enrichment_earlier_runs", fixed = TRUE)
})

test_that("N2: a download without a run does not say there were no terms to save", {
  written <- NULL
  writeProtEnrichResultsDownloadArchive(file = tempfile(), selectedContrast = "",
    methodInfo = list(method = "clusterprofiler", species_name = "s"), organismTaxid = "1", upCutoff = 0,
    downCutoff = 0, qCutoff = 0.05, writeLinesFn = function(text, path) written <<- text,
    zipFn = function(zipfile, files, flags) NULL, notRunNote = "No enrichment analysis has finished.")
  expect_match(written, "* No result files.", fixed = TRUE)
  expect_no_match(written, "there are no terms to save", fixed = TRUE)
})

test_that("the Run button's state is sent again when a tab is opened", {
  enabled <- logical()
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) enabled <<- c(enabled, on))
  config <- omicGuiConfig("proteomics")$enrichment
  opened <- shiny::reactiveVal("setup")
  shiny::testServer(function(input, output, session) {
    runOmicEnrichServer(input, output, session, "x", shiny::reactiveValues(), list(), config, opened)
  }, {
    session$flushReact()
    opened("enrichment_analysis")
    session$flushReact()
    expect_identical(enabled, c(FALSE, FALSE))
  })
})

# --- The third audit's corrections ----------------------------------------------------------------------------------

test_that("N2: a result that is not a list or a table is no answer", {
  skip_if_not_installed("gprofiler2")
  testthat::local_mocked_bindings(get_version_info = function(...) list(gprofiler_version = "e111_eg58_p18"),
    gprofiler_request = function(url, payload) list(result = "maintenance"), .package = "gprofiler2")
  failed <- FALSE
  suppressMessages(withCallingHandlers(perform_enrichment(data.frame(id = c("A", "B")), species = "hsapiens",
    threshold = 0.05, sources = "GO:BP", domain_scope = "custom", custom_bg = c("A", "B", "C"), max_retries = 2,
    wait_time = 0, protein_id_column = "id"), multischolar_enrichment_service_failure = function(c) failed <<- TRUE))
  expect_true(failed)
})

# One case per state the normalised table is held in, asked the way the Run asks.
heldNotice <- function(state, type = "DIA", bus = list(), design = data.frame(Run = "s1"), env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  writeLines("x", file.path(dir, "filtered_session_data_latest.rds"))
  shown <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) {
    shown <<- c(shown, as.character(ui))
    "id"
  }, .package = "shiny")
  testthat::local_mocked_bindings(readDIAStateGuiMetadata = function(...) list(design_matrix = design))
  manager <- list2env(list(current_state = state, workflow_type = type))
  utils::capture.output(runOmicEnrichAnalysis(list(), list(da_results_data = NULL),
    c(list(state_manager = manager), bus), list(source_dir = dir), list()))
  shown
}
filter_step <- "press 'Apply Correlation Filter' or 'Skip the correlation filter (keep all samples)'"
ruv_step <- "press 'Compute RUV-III Covariates', or choose 'No removal of unwanted variation'"
run_step <- "press 'Run differential abundance'"

expectWay <- function(text, filter, ruv) {
  expect_match(text, run_step, fixed = TRUE)
  expect_no_match(text, "Load Filtered Session", fixed = TRUE)
  expect_identical(grepl(filter_step, text, fixed = TRUE), filter)
  expect_identical(grepl("Compute RUV-III Covariates", text, fixed = TRUE), ruv)
  if (filter || ruv) expect_lt(regexpr("Normalisation tab", text), regexpr(run_step, text, fixed = TRUE))
}

test_that("N1, normalized (DIA): the correlation filter is named before 'Run differential abundance'", {
  expectWay(heldNotice("normalized"), filter = TRUE, ruv = FALSE)
})

test_that("N1, ruv_corrected (DIA): the correlation filter is named before 'Run differential abundance'", {
  expectWay(heldNotice("ruv_corrected"), filter = TRUE, ruv = FALSE)
})

test_that("N1, ruv_covariates: 'Run differential abundance' alone", {
  expectWay(heldNotice("ruv_covariates", "DIA_LIMPA", list(ruv_correction_selected = TRUE)),
    filter = FALSE, ruv = FALSE)
})

test_that("N1, correlation_filtered: 'Run differential abundance' alone", {
  expectWay(heldNotice("correlation_filtered"), filter = FALSE, ruv = FALSE)
})

test_that("N1, ruv_corrected on DIA with limpa: nothing is missing", {
  expectWay(heldNotice("ruv_corrected", "DIA_LIMPA", list(ruv_correction_selected = TRUE)),
    filter = FALSE, ruv = FALSE)
})

test_that("N1, normalized on DIA with limpa and a RUV choice: the filter, then the covariates", {
  text <- heldNotice("normalized", "DIA_LIMPA", list(ruv_correction_selected = TRUE))
  expectWay(text, filter = TRUE, ruv = TRUE)
  expect_match(text, paste0(filter_step, "; then ", ruv_step), fixed = TRUE)
})

test_that("N1, correlation_filtered on DIA with limpa and a RUV choice: the RUV-III covariates are named", {
  text <- heldNotice("correlation_filtered", "DIA_LIMPA", list(ruv_correction_selected = TRUE))
  expectWay(text, filter = FALSE, ruv = TRUE)
  expect_match(text, ruv_step, fixed = TRUE)
})

test_that("N1, a RUV-III request that failed is said so, with the confirming press", {
  text <- heldNotice("correlation_filtered", "DIA_LIMPA", list(ruv_run_failed = TRUE))
  expectWay(text, filter = FALSE, ruv = TRUE)
  expect_match(text, "The RUV-III step did not run.", fixed = TRUE)
  expect_match(text, "to confirm that you go on without the correction", fixed = TRUE)
})

test_that("N1, a table with no sample left: the differential analysis' own sentence comes first", {
  text <- heldNotice("correlation_filtered", design = data.frame(Run = character()))
  expect_match(text, "No samples are left: the correlation filter removed all of them.", fixed = TRUE)
  expect_match(text, run_step, fixed = TRUE)
})

test_that("N1, a session without a normalised table is still sent to the saved session", {
  expect_match(heldNotice("initial"), "press 'Load Filtered Session'", fixed = TRUE)
})

# The note as the download writes it, from the module itself.
downloadedNote <- function(source_dir, bus = shiny::reactiveValues(),
                           boxes = list(organism_taxid = "9606", up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05)) {
  config <- omicGuiConfig("proteomics")$enrichment
  paths <- list(source_dir = source_dir, pathway_dir = file.path(source_dir, "pathway_enrichment"))
  note <- NULL
  shiny::testServer(function(input, output, session) {
    runOmicEnrichServer(input, output, session, "x", bus, paths, config, shiny::reactiveVal("enrichment_analysis"))
  }, {
    # The tab's own boxes, which the application fills from the start.
    if (length(boxes)) do.call(session$setInputs, boxes)
    out <- withr::local_tempdir()
    utils::unzip(output$download_enrichment_results, exdir = out)
    note <<- paste(unlist(lapply(list.files(out, recursive = TRUE, full.names = TRUE), readLines, warn = FALSE)),
      collapse = "\n")
  })
  note
}

test_that("N1: the download before a run names the next step without tables of an earlier run", {
  skip_if_not_installed("zip")
  note <- downloadedNote(withr::local_tempdir())
  expect_match(note, "No enrichment analysis has finished on this page", fixed = TRUE)
  expect_match(note, "Run the analysis up to the differential analysis (Differential abundance tab).", fixed = TRUE)
})

test_that("N1: the download note names the missing Normalisation step", {
  skip_if_not_installed("zip")
  manager <- list2env(list(current_state = "normalized", workflow_type = "DIA"))
  testthat::local_mocked_bindings(readDIAStateGuiMetadata = function(...) list(design_matrix = data.frame(Run = "s1")))
  note <- downloadedNote(withr::local_tempdir(), shiny::reactiveValues(state_manager = manager))
  expect_match(note, "press 'Apply Correlation Filter'", fixed = TRUE)
})

test_that("N2: 'Load Filtered Session' is offered with what it brings back", {
  dir <- withr::local_tempdir()
  writeLines("x", file.path(dir, "filtered_session_data_latest.rds"))
  expect_match(omicEnrichNoDaText(dir), paste("Loading brings the data back as saved at the last export from the",
    "Normalisation tab, without changes made since."), fixed = TRUE)
})

test_that("the download note needs nothing from the boxes: no organism, no cutoffs, no comparison", {
  skip_if_not_installed("zip")
  emptied <- list(organism_taxid = "", up_cutoff = NA_real_, down_cutoff = NA_real_, q_cutoff = NA_real_,
    selected_contrast = "")
  for (boxes in list(list(), list(organism_taxid = ""), emptied)) {
    note <- downloadedNote(withr::local_tempdir(), boxes = boxes)
    expect_no_match(note, "Error creating download", fixed = TRUE)
    expect_match(note, "No enrichment analysis has finished on this page", fixed = TRUE)
    expect_match(note, "Run the analysis up to the differential analysis", fixed = TRUE)
  }
})

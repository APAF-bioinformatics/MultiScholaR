# KIT-345: proteomics fixes from the screenshot review. Each row fails on the base by value.

k345Quiet <- function(code) suppressWarnings(suppressMessages(code))

k345Press <- function(bus, choice, correlation = FALSE) {
  testthat::local_mocked_bindings(
    omicNormRuvDesignChoice = choice,
    workflowOmicsManagedActions = function(...) NULL,
    runDIAReferenceRuvCovariates = function(...) stop("must not run"),
    protNormLimpaRebuildAtCorrelation = function(manager) FALSE
  )
  output <- new.env()
  notes <- list()
  k345Quiet(runProtNormRuvCovariatesObserver(list(ruv_mode = "covariates"), output, bus,
    list2env(list(correlation_filtering_complete = correlation)), list(), "proteomics", "k345", function(reference) NULL,
    function() "group", renderTextFn = function(text) text,
    showNotificationFn = function(message, ...) invisible(NULL), messageFn = function(...) NULL))
  output
}

k345Bus <- function() list2env(list(state_manager = list(workflow_type = "DIA_LIMPA"), design_matrix = data.frame(),
  tab_status = list(normalization = "complete", differential_expression = "pending")))

test_that("KIT-345 P02: a refused RUV press (filter still running) with a RUV design selected closes the differential analysis", {
  bus <- k345Bus()
  output <- k345Press(bus, function(...) list(ruv_design = "groups_all_features", legacy = FALSE))
  expect_true(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$differential_expression, "disabled")
  expect_match(output$ruv_covariates_summary, "apply or skip the correlation filter first", fixed = TRUE)
  expect_true(protNormRuvFailed(bus))
})

test_that("KIT-345 P02 (guard): with the design none, a refused press is not a failure", {
  bus <- k345Bus()
  k345Press(bus, function(...) list(ruv_design = "none", legacy = FALSE))
  expect_false(isTRUE(bus$ruv_run_failed))
  expect_identical(bus$tab_status$differential_expression, "pending")
})

k345Fasta <- function(headers) {
  path <- tempfile(fileext = ".fasta")
  writeLines(unlist(lapply(headers, function(h) c(h, "MKV"))), path)
  path
}

test_that("KIT-345 P01/P03: the FASTA's OX= taxon is inferred when unanimous only", {
  ecoli <- "OS=Escherichia coli (strain K12) OX=83333 GN=abc PE=1 SV=1"
  one <- k345Fasta(c(paste0(">sp|P1|A_ECOLI A ", ecoli), paste0(">tr|P2|B_ECOLI B ", ecoli)))
  got <- inferProtImportFastaOrganism(one)
  expect_identical(got$taxon_id, 83333L)
  expect_identical(got$organism_name, "Escherichia coli (strain K12)")
  mixed <- k345Fasta(c(paste0(">sp|P1|A A ", ecoli), ">sp|P3|C C OS=Homo sapiens OX=9606 GN=x PE=1 SV=1"))
  expect_null(inferProtImportFastaOrganism(mixed))
  absent <- k345Fasta(c(">ref|WP_000001.1| hypothetical protein", paste0(">sp|P1|A A ", ecoli)))
  expect_null(inferProtImportFastaOrganism(absent))
  expect_null(inferProtImportFastaOrganism(file.path(tempdir(), "no-such.fasta")))
})

test_that("KIT-345 P01/P03: untouched organism boxes take the FASTA's taxon each import; a touched value or a mixed import is kept", {
  fasta <- k345Fasta(">sp|P1|A A OS=Escherichia coli OX=562 GN=a PE=1 SV=1")
  got <- resolveProtImportOrganism(9606, "Homo sapiens", fasta)
  expect_identical(got$taxon_id, 562L)
  expect_identical(got$source, "fasta")
  # touched by the user: kept, also when it is exactly the default
  expect_identical(resolveProtImportOrganism(10090, "Mus musculus", fasta, touched = TRUE)$taxon_id, 10090)
  expect_identical(resolveProtImportOrganism(9606, "Homo sapiens", fasta, touched = TRUE)$source, "user")
  expect_identical(resolveProtImportOrganism(9606, "Homo sapiens", fasta, mixedSpecies = TRUE)$source, "mixed")
  # a second import with another FASTA re-infers while untouched; one without OX= empties the boxes (VAL-1263)
  other <- k345Fasta(">sp|P2|B B OS=Mus musculus OX=10090 GN=b PE=1 SV=1")
  expect_identical(resolveProtImportOrganism(562, "Escherichia coli", other, inferredBefore = TRUE)$taxon_id, 10090L)
  none <- k345Fasta(">ref|WP_1| x")
  back <- resolveProtImportOrganism(562, "Escherichia coli", none, inferredBefore = TRUE)
  expect_identical(back, list(taxon_id = NA_real_, organism_name = "", source = "default"))
  expect_identical(resolveProtImportOrganism(9606, "Homo sapiens", none)$source, "default")
})

test_that("KIT-345 P01/P03: the summary warns while the organism is the unchecked default (recorded by earlier versions)", {
  log <- list(detected_format = "diann", data_type = "peptide", n_rows = 10, n_runs = 2, n_proteins = 3, n_peptides = 5,
    organism = "Homo sapiens", taxon_id = 9606, organism_source = "default")
  html <- as.character(buildProtImportDataSummaryUi(data.frame(a = 1), log))
  expect_match(html, "Organism is set to Homo sapiens (9606): check it matches your data", fixed = TRUE)
  log$organism_source <- "fasta"
  expect_false(grepl("check it matches your data", as.character(buildProtImportDataSummaryUi(data.frame(a = 1), log)), fixed = TRUE))
})

test_that("KIT-345 P01: a finished enrichment with zero terms is a warning, not OK", {
  text <- formatProtEnrichStatusText(TRUE, list(method = "gprofiler2", species_name = "Homo sapiens"), "A_vs_B", 0, 0, 0.05,
    gprofilerResults = data.frame())
  expect_match(text, "[WARNING]", fixed = TRUE)
  expect_false(grepl("[OK] Analysis Complete", text, fixed = TRUE))
  ok <- formatProtEnrichStatusText(TRUE, list(method = "gprofiler2", species_name = "Homo sapiens"), "A_vs_B", 0, 0, 0.05,
    gprofilerResults = data.frame(term = "go:1"))
  expect_match(ok, "[OK] Analysis Complete", fixed = TRUE)
})

test_that("KIT-345 P08: an empty results tab names the method that ran", {
  tab <- list(analysis_complete = TRUE, gprofiler_results = data.frame(term = "go:1"), clusterprofiler_results = NULL)
  expect_match(omicEnrichEmptyTabMessage(tab, "clusterprofiler"), "This run used g:Profiler", fixed = TRUE)
  expect_match(omicEnrichEmptyTabMessage(list(analysis_complete = TRUE), "gprofiler2"), "no enrichment terms", fixed = TRUE)
  expect_null(omicEnrichEmptyTabMessage(list(analysis_complete = FALSE), "gprofiler2"))
})

test_that("KIT-345 P22: an accession cleanup that changed nothing says so", {
  same <- paste0("Protein groups before / after: 393 / 393\nPeptide rows before / after: 6851 / 6851\n")
  expect_match(notifyPeptideAccessionNoChange(same, function(...) NULL), "No change: every peptide already had one protein accession (393 proteins).", fixed = TRUE)
  changed <- "Protein groups before / after: 393 / 390\nPeptide rows before / after: 6851 / 6800\n"
  expect_null(notifyPeptideAccessionNoChange(changed, function(...) NULL))
})

test_that("KIT-345 F-01: the differential analysis waits for the RUV-III result of the current data when a design is selected", {
  bus <- function(selected, state, type = "DIA_LIMPA") list2env(list(ruv_correction_selected = selected,
    state_manager = list(workflow_type = type, current_state = state)))
  # button never pressed (head: correlation filter), and the filter applied again after RUV (also correlation_filtered)
  expect_true(protNormRuvPendingForDa(bus(TRUE, "correlation_filtered")))
  # a restored session at a RUV head is current; one restored before RUV is not
  expect_false(protNormRuvPendingForDa(bus(TRUE, "ruv_covariates")))
  expect_false(protNormRuvPendingForDa(bus(TRUE, "ruv_corrected")))
  expect_true(protNormRuvPendingForDa(bus(TRUE, "normalised")))
  # design none, nothing published, another route
  expect_false(protNormRuvPendingForDa(bus(FALSE, "correlation_filtered")))
  expect_false(protNormRuvPendingForDa(list2env(list(state_manager = list(workflow_type = "DIA_LIMPA", current_state = "x")))))
  expect_false(protNormRuvPendingForDa(bus(TRUE, "correlation_filtered", type = "DIA")))
  expect_match(protNormRuvPendingText(), "press 'Compute RUV-III Covariates' on the Normalisation tab, or choose 'No removal of unwanted variation' at the top of the Normalisation tab", fixed = TRUE)
})

test_that("KIT-345 F-05: the zero-term warning says nothing was tested when nothing was", {
  method <- list(method = "gprofiler2", species_name = "Homo sapiens")
  tested <- formatProtEnrichStatusText(TRUE, method, "A_vs_B", 0, 0, 0.05, gprofilerResults = data.frame())
  expect_match(tested, "among the proteins tested", fixed = TRUE)
  expect_match(tested, "organism", fixed = TRUE)
  none <- data.frame(comparison = "A_vs_B", direction = c("up", "down"))
  empty <- formatProtEnrichStatusText(TRUE, method, "A_vs_B", 0, 0, 0.05, gprofilerResults = data.frame(), noList = none)
  expect_match(empty, "nothing was tested", fixed = TRUE)
  expect_false(grepl("organism", strsplit(empty, "\n")[[1L]][1L], fixed = TRUE))
})

test_that("KIT-345 R-2: the boxes' first values are not edits; a later edit is", {
  state <- new.env()
  state$touched <- FALSE
  state$app_taxon <- NULL
  state$app_name <- NULL
  module <- function(id) shiny::moduleServer(id, function(input, output, session) {
    registerProtImportOrganismTouched(input, state)
    NULL
  })
  fasta <- k345Fasta(">sp|P1|A A OS=Escherichia coli OX=562 GN=a PE=1 SV=1")
  shiny::testServer(module, {
    session$setInputs(taxon_id = 9606, organism_name = "Homo sapiens")
    expect_false(state$touched)
    expect_identical(resolveProtImportOrganism(9606, "Homo sapiens", fasta, touched = state$touched)$source, "fasta")
    session$setInputs(taxon_id = 10090)
    expect_true(state$touched)
  })
})

test_that("KIT-345 R-3: the DA run refuses while a RUV design is selected and the head has no RUV-III result", {
  run <- function(selected, state) {
    notes <- character()
    ran <- 0L
    testthat::local_mocked_bindings(
      showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
                                  type = c("default", "message", "warning", "error"), session = NULL) {
        notes <<- c(notes, paste(type[[1L]], ui)); invisible(id)
      },
      removeNotification = function(id, session = NULL) invisible(id), .package = "shiny")
    testthat::local_mocked_bindings(
      installWorkflowManagedStep = function(...) list(apply = function(...) stop("no managed step in process")),
      workflowSessionApplication = function(session) NULL,
      getDIAActiveManager = function() NULL,
      withDIAStateScope = function(manager, operation) operation(),
      runDIAReferenceDaAnalysis = function(settings, da_data, workflow_data, experiment_paths, contrasts, annotations, publish) {
        ran <<- ran + 1L
        list(contrasts = data.frame(friendly_names = "B_vs_A"), results = list(list(qvalue_warnings = NULL)))
      }, .package = "MultiScholaR")
    da_data <- shiny::reactiveValues(current_s4_object = list(entity_id = "in-process"))
    workflow_data <- shiny::reactiveValues(contrasts_tbl = data.frame(contrasts = "groupB-groupA"), uniprot_dat_cln = NULL,
      ruv_correction_selected = selected, state_manager = list(workflow_type = "DIA_LIMPA", current_state = state))
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
      da_server_run_analysis_handler(input, output, session, session$ns, da_data, workflow_data, list())
      da_data
    })
    utils::capture.output(shiny::testServer(module, {
      session$setInputs(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
      session$setInputs(run_da_analysis = 1)
    }))
    list(ran = ran, notes = notes)
  }
  refused <- run(TRUE, "correlation_filtered")
  expect_identical(refused$ran, 0L)
  expect_true(paste("error", protNormRuvPendingText()) %in% refused$notes)
  expect_identical(run(TRUE, "ruv_covariates")$ran, 1L)
  expect_identical(run(FALSE, "correlation_filtered")$ran, 1L)
})

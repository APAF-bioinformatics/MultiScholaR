library(testthat)

# The model fitted is the model asked for:
#   - the formula typed or saved on the Design page is the analysis page's, on every route (session, saved folder, design
#     file alone, reopened session), and a formula fitted after an edit is what the record files name;
#   - batch, group and factor columns are labels in a model, whatever they look like ("01", 1, 2, 10, dates, TRUE/FALSE),
#     while another column of a design file (age) stays a number.
# Made-up data only. Fits are compared with a separate limma fit of the intended model on the same table.

.uxm_batched <- "~ 0 + group + batch"

.uxm_design <- function() {
  data.frame(Run = paste0("S", 1:12), group = rep(c("KO", "WT"), each = 6L), batch = rep(c(1, 2, 10), 4L),
    age = c(31, 45, 52, 38, 60, 41, 33, 47, 55, 36, 62, 43), replicates = c(1:6, 1:6), stringsAsFactors = FALSE)
}

.uxm_values <- function(n = 40L) {
  set.seed(7)
  design <- .uxm_design()
  values <- matrix(stats::rnorm(n * 12L, 20, 0.3), n, 12L, dimnames = list(sprintf("F%02d", seq_len(n)), design$Run))
  shift <- matrix(stats::rnorm(n * 3L, 0, 1.2), n, 3L)
  values + outer(c(rep(1.5, 8L), rep(0, n - 8L)), as.numeric(design$group == "KO")) + shift[, match(design$batch, c(1, 2, 10))]
}

# limma's own route: the batch as a factor.
.uxm_reference <- function(values, design, trend = TRUE, robust = TRUE) {
  x <- stats::model.matrix(~ 0 + group + batch, data.frame(group = design$group, batch = factor(as.character(design$batch))))
  fit <- limma::contrasts.fit(limma::lmFit(values, x), limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(x)))
  list(x = x, fit = limma::eBayes(fit, trend = trend, robust = robust))
}

.uxm_folder <- function(design, config_formula = .uxm_batched, type = "LFQ", env = parent.frame()) {
  folder <- withr::local_tempdir(.local_envir = env)
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = nrow(design)), Run = rep(design$Run, 2L),
    Intensity = seq_len(2L * nrow(design)))
  utils::write.table(data, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  ini::write.ini(list(globalParameters = list(workflow_type = type),
    deAnalysisParameters = list(formula_string = config_formula)), file.path(folder, "config.ini"))
  folder
}

.uxm_load <- function(folder, env = parent.frame()) {
  source_dir <- withr::local_tempdir(.local_envir = env)
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
  workflow <- new.env(parent = emptyenv())
  artifacts <- suppressMessages(loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
    file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"), file.path(folder, "contrast_strings.tab"),
    readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL))
  list(workflow = workflow, artifacts = artifacts, source_dir = source_dir)
}

test_that("a saved proteomics folder opened in a new project keeps its formula, on all four routes", {
  for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT")) {
    loaded <- .uxm_load(.uxm_folder(.uxm_design(), type = type))
    expect_identical(loaded$workflow$config_list$deAnalysisParameters$formula_string, .uxm_batched, info = type)
  }
})

test_that("the proteomics design reader keeps labels as typed and numbers as numbers", {
  design <- data.frame(Run = c("001", "002", "003", "004"), group = c("1", "2", "10", "1"),
    factor1 = c("TRUE", "FALSE", "TRUE", "FALSE"), factor2 = c("2024-01-02", "2024-02-03", "2024-01-02", ""),
    batch = c("01", "02", "10", ""), age = c(31, 45, 52, 38), replicates = c(1, 1, 1, 2))
  read <- .uxm_load(.uxm_folder(design))$artifacts$importedDesign
  for (column in c("Run", "group", "factor1", "factor2", "batch")) expect_type(read[[column]], "character")
  expect_identical(read$batch, c("01", "02", "10", NA))
  expect_identical(read$group, c("1", "2", "10", "1"))
  expect_identical(read$factor1, design$factor1)
  expect_identical(read$factor2, c("2024-01-02", "2024-02-03", "2024-01-02", NA))
  expect_type(read$age, "double")
  expect_type(read$replicates, "double")
})

test_that("a saved lipid or metabolite folder keeps labels as text", {
  design <- .uxm_design()
  design$batch <- rep(c("01", "02", "10"), 4L)
  design$group <- rep(c("1", "2"), each = 6L)
  folder <- .uxm_folder(design)
  writeLines("A", file.path(folder, "assay_manifest.txt"))
  table <- data.frame(id = c("a", "b"), matrix(1:24, 2L, dimnames = list(NULL, design$Run)))
  utils::write.table(table, file.path(folder, "data_cln_A.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  jsonlite::write_json(list(lipid_id_col = "id", metabolite_id_col = "id", sample_columns = design$Run),
    file.path(folder, "column_mapping.json"), auto_unbox = TRUE)
  for (omic in c("lipidomics", "metabolomics")) {
    imported <- suppressMessages(readOmicsDesignImport(folder, omicGuiConfig(omic)))
    expect_identical(imported$design_matrix$batch, design$batch, info = omic)
    expect_identical(imported$design_matrix$group, design$group, info = omic)
    expect_type(imported$design_matrix$age, "double")
    expect_identical(imported$config_list$deAnalysisParameters$formula_string, .uxm_batched, info = omic)
  }
})

test_that("a design file alone takes the formula its folder records", {
  design <- .uxm_design()
  folder <- .uxm_folder(design)
  unlink(file.path(folder, "data_cln.tab"))
  workflow <- new.env(parent = emptyenv())
  workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  workflow$column_mapping <- list(lipid_id_col = "id", sample_columns = design$Run)
  table <- data.frame(id = c("a", "b"), matrix(1:24, 2L, dimnames = list(NULL, design$Run)))
  testthat::local_mocked_bindings(omicsDesignSessionData = function(...) list(runs = design$Run, data = list(A = table),
    column_mapping = workflow$column_mapping))
  results <- suppressMessages(buildOmicsDesignOnlyResults(workflow, omicGuiConfig("lipidomics"),
    file.path(folder, "design_matrix.tab"), file.path(folder, "contrast_strings.tab")))
  expect_identical(results$config_list$deAnalysisParameters$formula_string, .uxm_batched)
  expect_identical(results$design_matrix$batch, rep(c("1", "2", "10"), 4L))
})

# A session file as v0.9.0 to v0.9.2 wrote it: the formula under `deAnalysisParameters`.
test_that("a reopened lipid or metabolite session shows the formula it holds", {
  for (omic in c("lipid", "metab")) {
    fixture <- omicsDaCoreLikeFixture(omic, list(formula_string = .uxm_batched))
    out <- suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), loadWorkflowOmicsDaSession(fixture$binding,
      fixture$bus, new.env(parent = emptyenv()), fixture$paths, fixture$session_load, replace = TRUE)))
    expect_identical(out$status, "success", info = omic)
    expect_identical(out[["formula"]], .uxm_batched, info = omic)
  }
})

# The session and the project's config.ini differ: what is recorded in the files decides, else the user is asked.
# A copied, unzipped or synchronised project has new file dates, which decide nothing.
.uxm_reopen <- function(omic, saved_time, recorded_time = NULL, keep = function(bus) NULL) {
  fixture <- omicsDaCoreLikeFixture(omic, list(formula_string = "~ 0 + group"))
  path <- file.path(fixture$paths$source_dir, fixture$session_load$file)
  data <- readRDS(path)
  data$export_timestamp <- saved_time
  saveRDS(data, path)
  Sys.setFileTime(path, Sys.time() - 3600)
  config <- file.path(fixture$paths$source_dir, "config.ini")
  writeLines(c("[deAnalysisParameters]", paste("formula_string =", .uxm_batched)), config)
  if (!is.null(recorded_time)) stampOmicsDaFormulaTime(config, recorded_time)
  out <- suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), loadWorkflowOmicsDaSession(fixture$binding,
    fixture$bus, new.env(parent = emptyenv()), fixture$paths, fixture$session_load, replace = TRUE)))
  keep(fixture$bus)
  out
}

test_that("the formula saved later, as the files record it, wins, whatever the files' dates", {
  now <- Sys.time()
  for (omic in c("lipid", "metab")) {
    later <- .uxm_reopen(omic, saved_time = now - 60, recorded_time = now)
    expect_identical(later[["formula"]], .uxm_batched, info = omic)
    expect_null(later$ask_formula, info = omic)
    earlier <- .uxm_reopen(omic, saved_time = now, recorded_time = now - 60)
    expect_identical(earlier[["formula"]], "~ 0 + group", info = omic)
    expect_null(earlier$ask_formula, info = omic)
  }
})

test_that("when nothing recorded decides, neither formula is taken and both are offered", {
  for (omic in c("lipid", "metab")) {
    for (times in list(list(Sys.time(), NULL), list(NULL, Sys.time()))) {
      out <- .uxm_reopen(omic, saved_time = times[[1L]], recorded_time = times[[2L]])
      expect_identical(out$status, "success", info = omic)
      expect_null(out[["formula"]], info = omic)
      expect_identical(out$ask_formula, list(session = "~ 0 + group", project = .uxm_batched), info = omic)
    }
  }
})

test_that("a saved formula records its time in config.ini, which the readers skip", {
  source_dir <- withr::local_tempdir()
  config <- list(deAnalysisParameters = list(formula_string = .uxm_batched), other = list(x = "1"))
  writeOmicsDaFormulaIni(source_dir, config, create = TRUE)
  first <- readOmicsDaFormulaTime(source_dir)
  expect_s3_class(first, "POSIXct")
  expect_identical(readOmicsDesignFolderFormula(source_dir), .uxm_batched)
  Sys.sleep(0.02)
  writeOmicsDaFormulaIni(source_dir, config)
  expect_gt(as.numeric(readOmicsDaFormulaTime(source_dir)), as.numeric(first))
  expect_length(grep("^; formula saved:", readLines(file.path(source_dir, "config.ini"))), 1L)
  expect_identical(ini::read.ini(file.path(source_dir, "config.ini"))$other$x, "1")
  expect_identical(reopenedDaFormula(.uxm_batched, NULL, source_dir), list(formula = .uxm_batched, choice = NULL))
})

test_that("the dialog shows both formulas and applies the one the user picks", {
  picked <- character()
  shown <- NULL
  testthat::local_mocked_bindings(showModal = function(ui, ...) shown <<- as.character(ui),
    removeModal = function(...) NULL, .package = "shiny")
  server <- function(input, output, session) askOmicsDaFormula(input, session,
    list(session = "~ 0 + group", project = .uxm_batched), function(formula) picked <<- c(picked, formula))
  shiny::testServer(server, {
    session$flushReact()
    session$setInputs(formula_from_project = 1L)
  })
  expect_identical(picked, .uxm_batched)
  expect_match(shown, "Saved session: ", fixed = TRUE)
  expect_match(shown, "~ 0 + group + batch", fixed = TRUE)
  expect_match(shown, "Use the session", fixed = TRUE)
})

test_that("the analysis page's box takes the formula at the first design save and keeps a later edit", {
  bus <- shiny::reactiveValues(state_manager = NULL, design_formula_saved = NULL,
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
  seen <- character()
  testthat::local_mocked_bindings(updateTextAreaInput = function(session, inputId, value = NULL, ...) {
    seen <<- c(seen, value)
  }, .package = "shiny")
  shiny::testServer(function(input, output, session) registerOmicDaDesignFormula(session, bus), {
    session$flushReact()
    bus$config_list <- list(deAnalysisParameters = list(formula_string = .uxm_batched))
    session$flushReact()
    bus$config_list <- list(deAnalysisParameters = list(formula_string = .uxm_batched), other = 1)
    session$flushReact()
  })
  expect_identical(seen, c("~ 0 + group", .uxm_batched))
})

test_that("the fitted formula goes to the configuration and config.ini, changing nothing else there", {
  source_dir <- withr::local_tempdir()
  path <- file.path(source_dir, "config.ini")
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), path)
  before <- readLines(path)
  workflow <- new.env(parent = emptyenv())
  workflow$config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  recordFittedDaFormula(workflow, source_dir, .uxm_batched)
  after <- readLines(path)
  expect_identical(workflow$config_list$deAnalysisParameters$formula_string, .uxm_batched)
  # The one other line added is the time the formula was saved.
  stamp <- grepl("^; formula saved:", after)
  expect_identical(sum(stamp), 1L)
  expect_length(after[!stamp], length(before))
  expect_identical(after[!stamp][after[!stamp] != before], paste("formula_string =", .uxm_batched))
})

test_that("study_parameters' settings name the formula the analysis record says was fitted", {
  record <- list(analyses = list(differential_abundance = list(parameters = list(list(name = "formula",
    value = encodeWorkflowRecordValue(.uxm_batched))))))
  sections <- list(deAnalysisParameters = list(formula_string = "~ 0 + group", x = 1),
    daAnalysisUI = list(formula_string = "~ 0 + group"), aPlot = list(formula_string = "analysis_type ~ comparison"))
  out <- setStudyParameterFormula(sections, studyParameterFittedFormula(record))
  expect_identical(out$deAnalysisParameters, list(formula_string = .uxm_batched, x = 1))
  expect_identical(out$daAnalysisUI$formula_string, .uxm_batched)
  expect_identical(out$aPlot, sections$aPlot)
  expect_identical(setStudyParameterFormula(sections, studyParameterFittedFormula(NULL)), sections)
})

# A project saved by an earlier version can hold a batch as a number: every fit takes it as a label.
test_that("lipid, metabolite and protein fits take a batch held as a number as a label (limma's own result)", {
  design <- .uxm_design()
  values <- .uxm_values()
  reference <- .uxm_reference(values, design)
  for (fitter in list(lipid = fitLipidDaAssayModel, metab = fitMetabDaAssayModel)) {
    fit <- suppressMessages(fitter(values, design, .uxm_batched, "Run"))
    expect_identical(colnames(fit$design), colnames(reference$x))
    expect_identical(nrow(fit$design) - qr(fit$design)$rank, 8L)
    expect_equal(fit$coefficients, limma::lmFit(values, reference$x)$coefficients)
  }
  results <- suppressMessages(runTestsContrasts(values, "groupKO-groupWT", `rownames<-`(design, design$Run),
    .uxm_batched, eBayes_trend = TRUE, eBayes_robust = TRUE))
  fit <- results$fit.eb
  expect_equal(unname(fit$df.residual[[1L]]), 8)
  expect_equal(unname(fit$coefficients[, 1L]), unname(reference$fit$coefficients[, 1L]))
  expect_equal(unname(fit$p.value[, 1L]), unname(reference$fit$p.value[, 1L]))
})

test_that("text labels and ~ 0 + group fit as before", {
  design <- .uxm_design()
  values <- .uxm_values()
  text <- design
  text$batch <- as.character(text$batch)
  text$replicates <- as.character(text$replicates) # a label too (VAL-1259)
  expect_identical(asOmicsDesignLabels(text), text)
  a <- suppressMessages(fitLipidDaAssayModel(values, design, "~ 0 + group", "Run"))
  b <- limma::lmFit(values, stats::model.matrix(~ 0 + group, design))
  expect_equal(a$coefficients, b$coefficients)
  expect_type(asOmicsDesignLabels(design)$age, "double")
  # labels sort as text (1, 10, 2); the group columns, and so the comparisons, are unchanged by it.
  expect_identical(colnames(stats::model.matrix(~ 0 + group + batch, asOmicsDesignLabels(design))),
    c("groupKO", "groupWT", "batch10", "batch2"))
})

test_that("a formula naming no column of the design is refused with the reason", {
  design <- .uxm_design()
  checked <- validateOmicsDesignContrasts(design, data.frame(contrasts = "groupKO-groupWT"),
    omicsDesignRules("lipidomics"), formulaString = "~ 0 + group + nosuch")
  expect_false(checked$valid)
  expect_match(paste(checked$errors, collapse = " "), "nosuch")
})

# The DIA-limpa route: limpa's own dpcDE on the quantified EList, against dpcDE on a factor batch built here.
test_that("the DIA-limpa fit takes a batch held as a number as a label (limpa's own result)", {
  skip_if_not_installed("limpa")
  design <- .uxm_design()
  design$tech_rep_group <- paste0("u", seq_len(nrow(design)))
  rownames(design) <- design$Run
  x <- .uxm_values()
  counts <- matrix(2L, nrow(x), ncol(x), dimnames = dimnames(x))
  elist <- methods::new("EList", list(E = x,
    genes = data.frame(NPrec = rep(2L, nrow(x)), PropObs = rep(1, nrow(x)), row.names = rownames(x)),
    other = list(standard.error = matrix(stats::runif(length(x), 0.1, 0.4), nrow(x), ncol(x), dimnames = dimnames(x)),
      n.observations = counts)))
  quant <- data.frame(Protein.Group = rownames(x), x, check.names = FALSE, row.names = NULL)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
    protein_id_table = data.frame(Protein.Group = rownames(x)), design_matrix = design, sample_id = "Run",
    group_id = "group", technical_replicate_id = "tech_rep_group",
    args = list(limpa_dpc_quant_results = list(quantified_elist = elist, standard_errors = elist$other$standard.error,
      n_observations = counts)))
  result <- NULL
  utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
    contrasts_tbl = data.frame(contrasts = "KO_vs_WT=groupKO-groupWT"), formula_string = .uxm_batched,
    da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
    args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
  intended <- stats::model.matrix(~ 0 + group + batch,
    data.frame(group = design$group, batch = factor(as.character(design$batch)), row.names = design$Run))
  fit <- limpa::dpcDE(elist, intended, plot = FALSE)
  fit <- limma::eBayes(limma::contrasts.fit(fit, limma::makeContrasts(contrasts = "groupKO-groupWT",
    levels = colnames(intended))), trend = TRUE, robust = TRUE)
  table <- result$contrasts_results_table
  table <- table[match(rownames(x), table$Protein.Group), ]
  expect_identical(result$da_model$model, "dpcDE")
  expect_identical(result$da_model$da_residual_df$residual_df, 8L)
  expect_equal(table$raw_pvalue, unname(fit$p.value[, 1L]))
})

# A folder saved without an annotation column (or internal-standard pattern) records the empty choice as `{}`.
for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("a saved design folder without an annotation column or pattern opens (%s)", omic), {
    for (empty in list(c("annotation_col"), c("is_pattern"), c("annotation_col", "is_pattern"))) {
      fixture <- designImportRefusalFixture(omic)
      run <- designImportRefusalRun(omic, fixture, function(root) {
        path <- file.path(root, "column_mapping.json")
        mapping <- jsonlite::read_json(path)
        for (key in empty) mapping[[key]] <- stats::setNames(list(), character())
        jsonlite::write_json(mapping, path, auto_unbox = TRUE)
        expect_match(paste(readLines(path), collapse = ""), "{}", fixed = TRUE)
      })
      expect_false(inherits(run$result, "error"), info = paste(empty, collapse = "+"))
      expect_true(all(file.exists(file.path(fixture$paths$source_dir, c("design_matrix.tab", "contrast_strings.tab")))),
        info = paste(empty, collapse = "+"))
      expect_identical(tail(fixture$workflow$state_manager$getHistory(), 1L),
        sprintf("%s_raw_data_s4", if (omic == "lipidomics") "lipid" else "metab"), info = paste(empty, collapse = "+"))
    }
  })
})

test_that("a design folder whose object cannot be built leaves the page as it was", {
  fixture <- designImportRefusalFixture("metabolomics")
  before <- designImportRefusalWritten(fixture)
  config <- validateOmicGuiConfig(omicGuiConfig("metabolomics"))
  config$design$build_object <- function(...) stop("cannot build")
  root <- withr::local_tempdir()
  fixture$write(root, fixture$payload)
  expect_error(shiny::withReactiveDomain(omicsOwnerSession(), {
    imported <- readOmicsDesignImport(root, config, fixture$paths$source_dir)
    suppressWarnings(suppressMessages(commitOmicsDesignImport(fixture$workflow, imported, fixture$paths$source_dir, config)))
  }), "design file and data tables do not fit together", class = "omics_design_refused")
  expect_identical(designImportRefusalWritten(fixture), before)
})

# A project started from "Import Existing Design" has imported no data: the import binds the pending session owner to the
# folder's type, so the states and a session file can be made.
for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT")) local({
  type <- type
  test_that(sprintf("the folder import binds the pending session owner to the folder's type (%s)", type), {
    folder <- .uxm_folder(.uxm_design(), type = type)
    data <- utils::read.delim(file.path(folder, "data_cln.tab"))
    if (type %in% c("DIA", "DIA_LIMPA")) {
      data$Precursor.Id <- paste0(data$Protein.Ids, "AAK2")
      data$Precursor.Charge <- 2L
      data$Stripped.Sequence <- paste0(data$Protein.Ids, "AAK")
      data$Precursor.Quantity <- data$Intensity
      data$Q.Value <- data$PG.Q.Value <- data$Global.Q.Value <- data$Global.PG.Q.Value <- data$Lib.Q.Value <- 0.001
    } else if (type == "TMT") data$Abundance <- data$Intensity
    utils::write.table(data, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
    source_dir <- withr::local_tempdir()
    file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
    session <- omicsOwnerSession()
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- createDIASessionOwner(workflow, list(source_dir = source_dir), session)
    expect_true(isDIASessionOwnerPending(workflow$state_manager))
    shiny::withReactiveDomain(session, suppressMessages({
      artifacts <- loadProtDesignImportedConfigAndTables(workflow, list(source_dir = source_dir),
        file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"), file.path(folder, "contrast_strings.tab"),
        readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
      initializeProtDesignImportedWorkflowState(workflow, artifacts$importedDesign, artifacts$importedDataCln,
        artifacts$importedContrasts, 9606L, "Homo sapiens")
      state <- buildProtDesignStateCheckpoint(workflow, type, "Import", validateColumnMapping = TRUE)
    }))
    manager <- workflow$state_manager
    expect_false(isDIASessionOwnerPending(manager))
    expect_identical(manager$.context$store$identity$workflow_id, type)
    expect_identical(manager$workflow_type, type)
    expect_identical(tail(manager$getHistory(), 1L), state)
  })
})

test_that("the design files of a folder imported from the project's own directory are left as they are", {
  source_dir <- withr::local_tempdir()
  design <- file.path(source_dir, "design_matrix.tab")
  writeLines("Run\tgroup\nS1\tA", design)
  writeOmicsImportedDesignFiles(source_dir, design, data.frame(Run = "S1", group = "A", tech_rep_group = "A_1"),
    data.frame(contrasts = "groupA-groupB"))
  expect_identical(readLines(design), c("Run\tgroup", "S1\tA"))
  expect_false(file.exists(file.path(source_dir, "contrast_strings.tab")))
})

test_that("an imported design's numeric batch column merges with the data's Batch column", {
  merge <- eval(formals(registerProtDesignInitialStateSyncObserver)$mergeBatchAssignmentsFn)
  design <- data.frame(Run = c("S1", "S2", "S3"), batch = c(1, NA, 10), stringsAsFactors = FALSE)
  assignments <- data.frame(Run = c("S1", "S2", "S3"), Batch = c("b1", "2", "b3"), stringsAsFactors = FALSE)
  expect_identical(merge(design, assignments)$batch, c("1", "2", "10"))
  expect_identical(merge(data.frame(Run = c("S1", "S2"), batch = c("", "x")), assignments)$batch, c("", "x"))
})

# A sample with no value in a column the formula uses is not left out without a word: every engine stops before fitting
# with a sentence naming the sample and the column.
.uxm_gap <- function(value = NA) {
  design <- .uxm_design()
  design$batch <- as.character(design$batch)
  design$batch[c(3L, 9L)] <- value
  design
}
.uxm_gap_text <- "no value in 'batch' for S3, S9, and the model formula uses that column"

test_that("the proteomics engines and their preflight stop on a design value that is missing", {
  values <- .uxm_values()
  design <- .uxm_gap()
  rownames(design) <- design$Run
  for (engine in list(runTestsContrasts, runProtRuvModelContrasts)) {
    expect_error(suppressMessages(engine(values, "groupKO-groupWT", design, .uxm_batched)), .uxm_gap_text,
      class = "omics_da_design_values_missing")
  }
  quant <- data.frame(Protein.Ids = rownames(values), values)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Ids",
    design_matrix = .uxm_gap(), sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list())
  contrasts <- data.frame(contrasts = "groupKO-groupWT")
  expect_error(validateProtDaModelAndContrasts(object, .uxm_batched, contrasts), .uxm_gap_text,
    class = "omics_da_design_values_missing")
  expect_no_error(validateProtDaModelAndContrasts(object, "~ 0 + group", contrasts))
})

test_that("the transcriptomics model stops on a design value that is missing", {
  design <- .uxm_gap()
  rownames(design) <- design$Run
  expect_error(trxDaModelMatrix(design, "~ 0 + group + batch"), .uxm_gap_text, class = "omics_da_design_values_missing")
})

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("the %s analysis stops before fitting on a design value that is missing", omic), {
    lipid <- identical(omic, "lipidomics")
    object <- if (lipid) module_ci_lipid_da_object() else module_ci_metab_da_object()
    binding <- if (lipid) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
    contrasts <- (if (lipid) module_ci_lipid_da_contrasts else module_ci_metab_da_contrasts)("multi_group")
    design <- object@design_matrix
    design$batch <- rep_len(c("b1", "b2"), nrow(design))
    design$batch[[2L]] <- NA
    object@design_matrix <- design
    said <- sprintf("no value in 'batch' for %s, and the model formula uses that column", design[[object@sample_id]][[2L]])
    expect_error(binding$da_preflight(object, contrasts, "~ 0 + group + batch"), said, fixed = TRUE)
    run <- if (lipid) runLipidsDA else runMetabolitesDA
    expect_error(suppressMessages(run(object, contrasts_tbl = contrasts, formula_string = "~ 0 + group + batch")), said,
      fixed = TRUE)
  })
})

test_that("a missing value stops nothing when the sample is not in the data or the formula does not use the column", {
  design <- .uxm_gap()
  expect_true(assertOmicsDaDesignValues(design, "~ 0 + group", design$Run, "Run"))
  expect_true(assertOmicsDaDesignValues(design, .uxm_batched, design$Run[-c(3L, 9L)], "Run"))
})

test_that("the formula decided at a session load is the one the box keeps after the load's own state update", {
  source_dir <- withr::local_tempdir()
  object <- module_ci_prot_da_object()
  session_data <- module_ci_prot_da_session_payload()
  session_data$export_timestamp <- Sys.time() - 3600
  saveRDS(session_data, file.path(source_dir, "filtered_session_data_latest.rds"))
  writeOmicsDaFormulaIni(source_dir, list(deAnalysisParameters = list(formula_string = .uxm_batched)), create = TRUE)

  da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)
  manager <- new.env(parent = emptyenv())
  manager$getState <- function(state) object
  workflow_data <- shiny::reactiveValues(state_manager = manager, tab_status = list(), state_update_trigger = NULL,
    design_formula_saved = NULL)
  box <- character()
  testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
    incProgress = function(...) NULL, showNotification = function(...) NULL,
    updateTextAreaInput = function(session, inputId, value = NULL, ...) box <<- c(box, value), .package = "shiny")

  shiny::testServer(function(input, output, session) {
    da_server_load_session_handler(input, output, session, da_data, workflow_data, list(source_dir = source_dir))
    # The analysis tab's own state-update observer, which refills the box after the load.
    da_server_init_handlers(input, output, session, da_data, workflow_data, NULL)
  }, {
    session$setInputs(load_filtered_session = 1)
    session$flushReact()
  })

  expect_identical(utils::tail(box, 1L), .uxm_batched)
  expect_false("~ 0 + group" %in% box)
})

test_that("a refill of the proteomics box takes the configured formula and leaves a typed one alone", {
  object <- module_ci_prot_da_object()
  selected_tab <- shiny::reactiveVal(NULL)
  bus <- shiny::reactiveValues(state_manager = list(current_state = "normalized", getState = function(state) object),
    state_update_trigger = NULL, design_formula_saved = NULL, contrasts_tbl = NULL,
    config_list = list(deAnalysisParameters = list(formula_string = .uxm_batched)))
  box <- character()
  testthat::local_mocked_bindings(updateTextAreaInput = function(session, inputId, value = NULL, ...) {
    box <<- c(box, value)
  }, showNotification = function(...) NULL, .package = "shiny")

  shiny::testServer(function(input, output, session) {
    da_data <- shiny::reactiveValues()
    da_server_init_handlers(input, output, session, da_data, bus, selected_tab)
  }, {
    session$setInputs(formula_string = "~ 0 + group")
    selected_tab("da")
    session$flushReact()
    # The box holds the configured formula, not the saved object's older one.
    expect_identical(box, .uxm_batched)
    session$setInputs(formula_string = "~ 0 + group + typed")
    # Normalisation run again: nothing was saved since, so the box (perhaps edited) is not written.
    bus$state_update_trigger <- Sys.time()
    session$flushReact()
    selected_tab("qc")
    session$flushReact()
    selected_tab("da")
    session$flushReact()
    expect_identical(box, .uxm_batched)
    # A design saved again, with the same formula, writes it.
    countOmicsDesignFormula(bus, .uxm_batched)
    bus$state_update_trigger <- Sys.time() + 1
    session$flushReact()
    expect_identical(box, c(.uxm_batched, .uxm_batched))
  })
})

test_that("with no configured formula the proteomics box takes the saved object's", {
  written <- character()
  testthat::local_mocked_bindings(updateTextAreaInput = function(session, inputId, value = NULL, ...) {
    written <<- c(written, value)
  }, .package = "shiny")
  showProtDaFormula(list(), list(ns = identity, userData = new.env()), shiny::reactiveValues(),
    shiny::reactiveValues(config_list = list()),
    list(deAnalysisParameters = list(formula_string = "~ 0 + group + batch")))
  expect_identical(written, "~ 0 + group + batch")
})

# F3: batch names that are not R names, and an interaction term, give model columns limma's contrast step refuses.
.uxm_named_batches <- function(values) {
  design <- .uxm_design()
  design$batch <- values[match(as.character(design$batch), c("1", "2", "10"))]
  design
}

test_that("lipid, metabolite and protein fits take batch names that are not R names, and interaction terms", {
  values <- .uxm_values()
  cases <- list(list(c("2024-01-05", "2024-01-06", "2024-02-01"), "~ 0 + group + batch"),
    list(c("plate-1", "plate-2", "plate-10"), "~ 0 + group + batch"), list(c("day 1", "day 2", "day 10"), "~ 0 + group + batch"),
    list(c("a", "b", "c"), "~ 0 + group + group:batch"))
  for (case in cases) {
    design <- `rownames<-`(.uxm_named_batches(case[[1L]]), .uxm_design()$Run)
    x <- stats::model.matrix(stats::as.formula(case[[2L]]), asOmicsDesignLabels(design))
    plain <- x
    colnames(plain) <- make.names(colnames(x))
    expected <- limma::eBayes(limma::contrasts.fit(limma::lmFit(values, plain),
      limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(plain))), trend = TRUE, robust = TRUE)
    lipid <- suppressMessages(applyLipidDaContrasts(fitLipidDaAssayModel(values, design, case[[2L]], "Run"),
      "groupKO-groupWT", eBayes_trend = TRUE, eBayes_robust = TRUE))
    expect_identical(colnames(lipid$fit.eb$design %||% x), colnames(x), info = case[[2L]])
    expect_equal(unname(lipid$fit.eb$p.value[, 1L]), unname(expected$p.value[, 1L]), info = case[[2L]])
    prot <- suppressMessages(runTestsContrasts(values, "KO_vs_WT=groupKO-groupWT", design, case[[2L]],
      eBayes_trend = TRUE, eBayes_robust = TRUE))
    expect_equal(unname(prot$fit.eb$p.value[, 1L]), unname(expected$p.value[, 1L]), info = case[[2L]])
    matrix <- makeOmicsContrasts("KO_vs_WT=groupKO-groupWT", colnames(x))
    expect_identical(dimnames(matrix), list(Levels = colnames(x), Contrasts = "KO_vs_WT=groupKO-groupWT"))
  }
})

test_that("comparisons over names that already worked are limma's own matrix", {
  columns <- c("groupKO", "groupWT", "batch10", "batch2")
  expect_identical(makeOmicsContrasts("groupKO-groupWT", columns),
    limma::makeContrasts(contrasts = "groupKO-groupWT", levels = columns))
})

test_that("a group name that cannot be written in a comparison is named at the design save", {
  design <- .uxm_design()
  design$group <- sub("KO", "day 1", design$group)
  checked <- validateOmicsDesignContrasts(design, data.frame(contrasts = "groupday 1-groupWT"),
    omicsDesignRules("lipidomics"))
  expect_false(checked$valid)
  expect_match(paste(checked$errors, collapse = " "), "the group name 'day 1' cannot be used in a comparison", fixed = TRUE)
})

test_that("an unusable formula is refused at the design save with a plain sentence", {
  design <- .uxm_design()
  check <- function(formula) paste(validateOmicsDesignContrasts(design, data.frame(contrasts = "groupKO-groupWT"),
    omicsDesignRules("lipidomics"), formulaString = formula)$errors, collapse = " ")
  expect_match(check("~ 0 + group + nosuch"), "the design has no column named 'nosuch'", fixed = TRUE)
  expect_match(check("~ 0 + group +"), "it is not a complete formula", fixed = TRUE)
  expect_identical(check("~ 0 + group + batch"), "")
})

test_that("numbered replicates are labels: a formula naming them gives the paired design", {
  design <- .uxm_design()
  design$group <- rep(c("KO", "WT"), each = 6L)
  design$replicates <- rep(c(1, 2, 10, 11, 12, 13), 2L)
  rownames(design) <- design$Run # runTestsContrasts reads the samples from the row names, as the object's table has them
  values <- .uxm_values()
  x <- stats::model.matrix(~ 0 + group + pair, data.frame(group = design$group, pair = factor(rep(1:6, 2L))))
  expected <- limma::eBayes(limma::contrasts.fit(limma::lmFit(values, x),
    limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(x))), trend = TRUE, robust = TRUE)
  fitted <- fitLipidDaAssayModel(values, design, "~ 0 + group + replicates", "Run")
  expect_identical(ncol(fitted$design), 7L)
  lipid <- suppressMessages(applyLipidDaContrasts(fitted, "groupKO-groupWT", eBayes_trend = TRUE, eBayes_robust = TRUE))
  expect_equal(unname(lipid$fit.eb$p.value[, 1L]), unname(expected$p.value[, 1L]))
  prot <- suppressMessages(runTestsContrasts(values, "KO_vs_WT=groupKO-groupWT", design, "~ 0 + group + replicates",
    eBayes_trend = TRUE, eBayes_robust = TRUE))
  expect_equal(unname(prot$fit.eb$p.value[, 1L]), unname(expected$p.value[, 1L]))
  # a formula that does not name them is as before, and the design file reader still reads them as numbers
  expect_identical(colnames(fitLipidDaAssayModel(values, design, "~ 0 + group", "Run")$design), c("groupKO", "groupWT"))
  expect_false("replicates" %in% omicsDesignColTypes()$cols)
  expect_true(is.numeric(asOmicsDesignLabels(design)$age))
})

test_that("a numeric column of the formula is said to be used as labels or as a number", {
  design <- .uxm_design()
  lines <- function(formula) daModelNoteLines(daModelResidualDf(design, formula))
  expect_identical(lines("~ 0 + group"), character())
  factors <- design
  factors$W1 <- stats::rnorm(nrow(factors))
  expect_identical(daModelNoteLines(daModelResidualDf(factors, "~ 0 + group + W1")), character()) # the app's own factors
  expect_match(lines("~ 0 + group + replicates"), "'replicates' holds numbers and is used as labels", fixed = TRUE)
  expect_match(lines("~ 0 + group + age"), "'age' is used as a number", fixed = TRUE)
  shown <- as.character(daPlannedResidualDfTags(design, "~ 0 + group + age", "lipids"))
  expect_match(paste(shown, collapse = ""), "To use it as labels", fixed = TRUE)
})

# VAL-1258: C was measured only in batch 2, A and B only in batch 1: A-B can be estimated, A-C cannot.
.uxm_confounded <- function() {
  set.seed(11)
  design <- data.frame(Run = paste0("S", 1:12), group = rep(c("A", "B", "C"), each = 4L),
    batch = rep(c(1, 2), c(8L, 4L)), replicates = paste0("R", 1:12), stringsAsFactors = FALSE)
  values <- matrix(stats::rnorm(40L * 12L, 20, 0.4), 40L, 12L, dimnames = list(sprintf("F%02d", 1:40), design$Run))
  list(design = design, values = values)
}
.uxm_sentence <- "A and C were never measured in the same batch, so their difference cannot be separated from the batch"
.uxm_quiet <- function(expr) {
  value <- NULL
  utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
  value
}
.uxm_limma <- function(data) {
  x <- stats::model.matrix(~ 0 + group + batch, data.frame(group = data$design$group, batch = factor(data$design$batch)))
  x <- x[, qr(x)$pivot[seq_len(qr(x)$rank)]]
  limma::eBayes(limma::contrasts.fit(limma::lmFit(data$values, x),
    limma::makeContrasts(contrasts = "groupB-groupA", levels = colnames(x))), trend = TRUE, robust = TRUE)
}

test_that("lipidomics and metabolomics test the comparisons the model can estimate and name the others", {
  data <- .uxm_confounded()
  table <- tibble::add_column(tibble::as_tibble(as.data.frame(data$values)), database_identifier = rownames(data$values),
    name = rownames(data$values), .before = 1L)
  contrasts <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA"), friendly_names = c("B_vs_A", "C_vs_A"),
    stringsAsFactors = FALSE)
  for (omic in c("lipid", "metabolite")) {
    object <- if (omic == "lipid") {
      methods::new("LipidomicsAssayData", lipid_data = list(pos = table), lipid_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = data$design, sample_id = "Run", group_id = "group", args = list())
    } else {
      methods::new("MetaboliteAssayData", metabolite_data = list(pos = table), metabolite_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = data$design, sample_id = "Run", group_id = "group", args = list())
    }
    run <- if (omic == "lipid") runLipidsDA else runMetabolitesDA
    result <- .uxm_quiet(run(object, contrasts, "~ 0 + group + batch", 0.05, 0, TRUE, TRUE))
    expect_identical(names(result$contrasts_results$pos$results), "groupB-groupA", info = omic)
    expect_equal(unname(result$contrasts_results$pos$results[[1L]][rownames(data$values), "P.Value"]),
      unname(.uxm_limma(data)$p.value[, 1L]), info = omic)
    expect_identical(result$not_estimable[[1L]]$comparison, "C_vs_A", info = omic)
    expect_identical(result$not_estimable[[1L]]$reason, .uxm_sentence, info = omic)
  }
})

test_that("proteomics tests the comparisons the model can estimate, records the others and stops when none is left", {
  data <- .uxm_confounded()
  design <- data$design
  object <- ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Ids = rownames(data$values), data$values,
      row.names = NULL), design_matrix = design, sample_id = "Run", group_id = "group",
    technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
    protein_id_table = data.frame(Protein.Ids = rownames(data$values), gene_names = rownames(data$values)), args = list())
  da <- function(contrasts) .uxm_quiet(differentialAbundanceAnalysis(object, contrasts_tbl = data.frame(contrasts = contrasts),
    formula_string = "~ 0 + group + batch", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE,
    eBayes_robust = TRUE, args_row_id = "Protein.Ids", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))
  result <- da(c("B_vs_A=groupB-groupA", "C_vs_A=groupC-groupA"))
  expect_identical(unique(result$da_proteins_long$comparison), "B_vs_A")
  expect_identical(result$da_model$not_estimable, list(list(comparison = "C_vs_A", reason = .uxm_sentence)))
  expect_error(da("C_vs_A=groupC-groupA"), "The comparison C_vs_A was not tested", fixed = TRUE)
})

test_that("a comparison not tested and a model column left out are written in the report", {
  data <- .uxm_confounded()
  model <- list(da_residual_df = daModelResidualDf(data$design, "~ 0 + group + batch"),
    not_estimable = list(list(comparison = "C_vs_A", reason = .uxm_sentence)))
  text <- daResidualDfReportText(model, omicGuiRuvTexts("lipids"), "lipids")
  expect_match(text, "The comparison C_vs_A was not tested: A and C", fixed = TRUE)
  expect_match(text, "The model column 'batch2' repeats what the other columns of the model already hold", fixed = TRUE)
})

test_that("the project's comparisons file is always the session's after an import", {
  design <- .uxm_design()
  source_dir <- withr::local_tempdir()
  path <- file.path(source_dir, "contrast_strings.tab")
  target <- file.path(source_dir, "design_matrix.tab")
  for (design_file in list(file.path(withr::local_tempdir(), "design.tab"), target)) {
    writeLines("groupKO-groupWT", path) # an earlier design's comparison
    writeOmicsImportedDesignFiles(source_dir, design_file, design, NULL)
    expect_false(file.exists(path), info = design_file)
  }
  writeOmicsImportedDesignFiles(source_dir, "elsewhere.tab", design, data.frame(contrasts = "groupWT-groupKO"))
  expect_identical(readLines(path), "groupWT-groupKO")
})

test_that("renames recorded in a folder's column mapping are never applied again", {
  design <- .uxm_design()
  folder <- .uxm_folder(design, type = "lipidomics")
  data <- data.frame(Lipid = c("L1", "L2"))
  for (run in design$Run) data[[run]] <- c(1.5, 2.5)
  utils::write.table(data, file.path(folder, "data_cln_pos.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("pos", file.path(folder, "assay_manifest.txt"))
  jsonlite::write_json(list(lipid_id_col = "Lipid", sample_columns = design$Run,
    sample_renames = list(S1 = "S2", S2 = "S1")), file.path(folder, "column_mapping.json"), auto_unbox = TRUE)
  imported <- suppressMessages(readOmicsDesignImport(folder, omicGuiConfig("lipidomics")))
  expect_null(imported$column_mapping$sample_renames)
  expect_identical(imported$column_mapping$lipid_id_col, "Lipid")
})

test_that("a reopened lipid or metabolite session hands the page its design table", {
  for (omic in c("lipid", "metab")) {
    bus <- NULL
    testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) list(design_matrix = .uxm_design()))
    testthat::local_mocked_bindings(getWorkflowStateReference = function(...) "head")
    .uxm_reopen(omic, saved_time = Sys.time(), recorded_time = NULL, keep = function(held) bus <<- held)
    expect_s3_class(bus$design_matrix, "data.frame")
  }
})

test_that("an analysis with the formula config.ini holds writes nothing; a session's copy differs in the formula alone", {
  source_dir <- withr::local_tempdir()
  path <- file.path(source_dir, "config.ini")
  copy <- withr::local_tempfile()
  writeLines(c("[deAnalysisParameters]", "formula_string = ~ 0 + group", "[other]", "x = 1"), path)
  workflow <- new.env(parent = emptyenv())
  before <- readLines(path)
  file.copy(path, copy)
  # a file of an earlier version records no time: it gets one, nothing else, and the next run writes nothing
  recordFittedDaFormula(workflow, source_dir, "~ 0 + group")
  expect_identical(grep("^; formula saved:", readLines(path), value = TRUE, invert = TRUE), before)
  expect_true(diaNativeFormulaOnlyChange(copy, path))
  stamped <- readLines(path)
  recordFittedDaFormula(workflow, source_dir, "~ 0 + group")
  expect_identical(readLines(path), stamped)
  # a file the app never wrote a time in is not the app's work
  writeLines(sub("~ 0 + group", .uxm_batched, before, fixed = TRUE), path)
  expect_false(diaNativeFormulaOnlyChange(copy, path))
  writeLines(before, path)
  recordFittedDaFormula(workflow, source_dir, .uxm_batched)
  expect_true(diaNativeFormulaOnlyChange(copy, path))
  write("y = 2", path, append = TRUE)
  expect_false(diaNativeFormulaOnlyChange(copy, path))
  expect_false(diaNativeFormulaOnlyChange(copy, copy))
})

test_that("a lipid or metabolite folder with no formula keeps the project's own and says so", {
  folder <- withr::local_tempdir()
  writeLines(c("[deAnalysisParameters]", "formula_string = "), file.path(folder, "config.ini"))
  said <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, ui), .package = "shiny")
  workflow <- new.env(parent = emptyenv())
  workflow$config_list <- list(deAnalysisParameters = list(formula_string = .uxm_batched))
  imported <- list(config_list = list(deAnalysisParameters = list(formula_string = "")))
  for (omic in c("lipidomics", "metabolomics")) {
    out <- keepOmicsDesignFormula(imported, folder, workflow, list(shell = list(omic_type = omic)))
    expect_identical(out$config_list$deAnalysisParameters$formula_string, .uxm_batched)
  }
  expect_length(said, 2L)
  expect_match(said[[1L]], "records no model formula", fixed = TRUE)
})

# A reopened proteomics session takes the formula last analysed or last saved. A file rewritten from the Summary tab can
# hold the first export's configuration under a new time (`da_ui_params` marks such a file).
test_that("a reopened proteomics session takes the formula run or saved last, not the first export's", {
  first <- "~ 0 + group + batch"
  last <- "~ 0 + group"
  project <- function(formula, stamped) {
    folder <- withr::local_tempdir(.local_envir = parent.frame())
    ini::write.ini(list(deAnalysisParameters = list(formula_string = formula)), file.path(folder, "config.ini"))
    if (stamped) stampOmicsDaFormulaTime(file.path(folder, "config.ini"), Sys.time() - 60)
    folder
  }
  session <- function(held, run = FALSE) c(list(config_list = list(deAnalysisParameters = list(formula_string = held)),
    export_timestamp = Sys.time()), if (run) list(da_ui_params = list(formula_string = last)))
  ran <- list(daAnalysisUI = list(formula_string = last), deAnalysisParameters = list(formula_string = first))
  saved_only <- list(deAnalysisParameters = list(formula_string = last))
  cases <- list(
    "run, then saved from Summary" = list(session(first, TRUE), ran, project(last, TRUE)),
    "saved, then saved from Summary" = list(session(first), saved_only, project(last, TRUE)),
    "an earlier version: run, then saved from Summary" = list(session(first, TRUE), ran, project(first, FALSE)),
    "an earlier version: run, then exported" = list(session(first), ran, project(first, FALSE)),
    "an earlier version, reopened and saved from Summary" = list(session(first), ran, project(first, FALSE)),
    "normalised again after a saved formula" = list(session(last),
      list(deAnalysisParameters = list(formula_string = first)), project(last, TRUE)))
  for (name in names(cases)) {
    case <- cases[[name]]
    reopened <- reopenedProtDaFormula(case[[1L]], case[[2L]], case[[3L]])
    expect_null(reopened$choice, info = name)
    expect_identical(reopened$formula, last, info = name)
  }
})

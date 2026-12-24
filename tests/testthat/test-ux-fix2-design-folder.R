library(testthat)

# A saved proteomics design folder opened in a new project: the Design page's builder lists the folder's samples with
# their groups and comparisons, on all four routes, each value with its own sample name. Made-up data only.

.uxdf_folder <- function(type, env = parent.frame()) {
  runs <- c("s_ko2", "s_wt1", "s_ko1", "s_wt2")
  folder <- withr::local_tempdir(.local_envir = env)
  design <- data.frame(Run = runs, group = c("KO", "WT", "KO", "WT"), factor1 = c("KO", "WT", "KO", "WT"),
    replicates = c(2L, 1L, 1L, 2L), stringsAsFactors = FALSE)
  data <- data.frame(Protein.Ids = rep(c("P1", "P2"), each = 4L), Run = rep(runs, 2L), stringsAsFactors = FALSE)
  value <- c(10, 11, 20, 21, 30, 31, 40, 41)
  if (type %in% c("DIA", "DIA_LIMPA")) {
    data$Precursor.Id <- paste0(data$Protein.Ids, "AAK2")
    data$Precursor.Charge <- 2L
    data$Stripped.Sequence <- paste0(data$Protein.Ids, "AAK")
    data$Precursor.Quantity <- value
    data$Q.Value <- data$PG.Q.Value <- data$Global.Q.Value <- data$Global.PG.Q.Value <- data$Lib.Q.Value <- 0.001
  } else data[[if (identical(type, "TMT")) "Abundance" else "Intensity"]] <- value
  utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  utils::write.table(data, file.path(folder, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
  ini::write.ini(list(globalParameters = list(workflow_type = type),
    deAnalysisParameters = list(formula_string = "~ 0 + group")), file.path(folder, "config.ini"))
  list(folder = folder, design = design, data = data)
}

for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT")) local({
  type <- type
  test_that(sprintf("the Design page of a new project lists a saved folder's samples (%s)", type), {
    saved <- .uxdf_folder(type)
    source_dir <- withr::local_tempdir()
    file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(source_dir, "config.ini"))
    paths <- list(source_dir = source_dir, results_dir = withr::local_tempdir())
    workflow <- shiny::reactiveValues()
    signal <- shiny::reactiveVal(NULL)
    reference <- shiny::reactive(workflow$data_tbl)
    provider <- function() resolveDIAOwnedValue(reference())
    attr(provider, "dia_reference") <- reference
    args <- list(data_tbl = provider, config_list = shiny::reactive(workflow$config_list),
      column_mapping = shiny::reactive(workflow$column_mapping), design_imported = signal)
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
      removeNotification = function(...) invisible(NULL), removeModal = function(...) invisible(NULL), .package = "shiny")

    shiny::testServer(mod_prot_design_builder_server, args = args, {
      suppressMessages(shiny::isolate({
        workflow$state_manager <- createDIASessionOwner(workflow, paths, session)
        session$flushReact()
        artifacts <- loadProtDesignImportedConfigAndTables(workflow, paths,
          file.path(saved$folder, "design_matrix.tab"), file.path(saved$folder, "data_cln.tab"),
          file.path(saved$folder, "contrast_strings.tab"),
          readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)
        runProtDesignImportConfirmationFlowNow(workflow, paths, list(importPath = saved$folder,
          designFile = file.path(saved$folder, "design_matrix.tab"), fastaPath = NULL), artifacts, 9606L,
          "Homo sapiens", session, NULL, "", "importing_design",
          hydrateFastaSidecar = function(...) NULL, hydrateUniprotSidecar = function(...) NULL,
          initializeWorkflowState = initializeProtDesignImportedWorkflowState,
          buildStateCheckpointFn = buildProtDesignStateCheckpoint, completePostCheckpointFn = function(...) NULL,
          designImported = signal)
      }))
      session$flushReact()

      shown <- shiny::isolate(design_matrix())
      expect_false(is.null(shown))
      expect_setequal(shown$Run, saved$design$Run)
      at <- match(saved$design$Run, shown$Run)
      expect_identical(as.character(shown$group[at]), saved$design$group)
      expect_identical(as.integer(shown$replicates[at]), saved$design$replicates)
      expect_setequal(shiny::isolate(groups()), c("KO", "WT"))
      expect_identical(nrow(shiny::isolate(contrasts())), 1L)
      # The values are the folder's, each with its own sample name.
      quantity <- shiny::isolate(workflow$column_mapping)$quantity_col
      held <- as.data.frame(shiny::isolate(resolveDIAOwnedValue(workflow$data_tbl)))
      key <- function(data) paste(data$Protein.Ids, data$Run)
      expect_equal(held[[quantity]][match(key(saved$data), key(held))], saved$data[[quantity]])
    })
  })
})

test_that("a refused import of a saved folder leaves the session's imported table as it was", {
  workflow <- new.env(parent = emptyenv())
  workflow$data_tbl <- "the session's table"
  expect_error(suppressMessages(runProtDesignImportConfirmationFlowNow(workflow, list(source_dir = tempdir()),
    list(importPath = tempdir(), designFile = "design_matrix.tab", fastaPath = NULL), list(), 9606L, "Homo sapiens",
    NULL, NULL, "", "importing_design", hydrateFastaSidecar = function(...) NULL,
    hydrateUniprotSidecar = function(...) NULL, initializeWorkflowState = function(...) stop("refused"),
    buildStateCheckpointFn = function(...) NULL, completePostCheckpointFn = function(...) NULL)), "refused")
  expect_identical(workflow$data_tbl, "the session's table")
})

test_that("the Import tab says nothing about a table that came from a saved design folder", {
  expect_null(buildProtImportStatusUi(FALSE, data.frame(Run = "S1"), NULL, NULL))
  expect_match(as.character(buildProtImportStatusUi(FALSE, data.frame(Run = "S1"), "diann", "peptide")),
    "Data imported successfully", fixed = TRUE)
})

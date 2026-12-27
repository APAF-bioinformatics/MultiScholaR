# A run without a replicate number is never joined to the other runs of its group. An imported design in which that
# would happen is refused, naming the runs; a design in which nothing would be joined is accepted as before.

missingNumberDesign <- function(replicates, ...) {
  design <- data.frame(Run = paste0("s", 1:8), group = rep(c("KO", "WT"), each = 4), replicates = replicates,
    stringsAsFactors = FALSE)
  extra <- list(...)
  design[names(extra)] <- extra
  design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
  design
}

missingNumberRefused <- function(design) MultiScholaR:::omicsDesignSaveRefusal(design, unmarkedWithoutColumn = FALSE)

test_that("runs that would be joined for want of a number are refused and named", {
  refusal <- missingNumberRefused(missingNumberDesign(c(NA, NA, NA, NA, 1:4)))
  expect_identical(refusal, paste("Runs s1, s2, s3, s4 have no replicate number, so runs of the same group would be",
    "analysed as one sample. Give each its replicate number on the Design page or in the design file."))
  expect_match(missingNumberRefused(missingNumberDesign(c("", "", 3, 4, 1:4))), "Runs s1, s2 have no replicate number")
  # marked in two steps, then emptied
  expect_match(missingNumberRefused(missingNumberDesign(c(NA, NA, NA, NA, 1:4), tech_reps = c(1, 2, 1, 2, NA, NA, NA, NA))),
    "Runs s1, s2, s3, s4 have no replicate number")
})

test_that("no number in any group is refused too", {
  expect_match(missingNumberRefused(missingNumberDesign(rep(NA, 8))),
    "Runs s1, s2, s3, s4, s5, s6, s7, s8 have no replicate number", fixed = TRUE)
})

test_that("a number written as NaN, N/A, a dash or nothing is a missing number", {
  for (written in c("NaN", "N/A", "-", "", " ", "na", "n/a", "Na", "N/a")) {
    expect_match(missingNumberRefused(missingNumberDesign(c(written, written, 3, 4, 1:4))),
      "Runs s1, s2 have no replicate number", fixed = TRUE, info = sprintf("'%s'", written))
  }
  expect_match(missingNumberRefused(missingNumberDesign(c(NaN, NaN, 3, 4, 1:4))), "Runs s1, s2 have no replicate number")
})

test_that("the peptide replicate filter names the runs that have no number", {
  design <- data.frame(Run = c("s1", "s2", "pool1"), replicates = c(1L, 2L, NA))
  refusal <- tryCatch(MultiScholaR:::.validatePeptideRunDesign(data.frame(Run = design$Run), design, "Run", "Run",
    "replicates", "removePeptidesWithOnlyOneReplicateHelper"), error = conditionMessage)
  expect_identical(refusal, paste("design replicate-group identity is missing for runs pool1. Give each a replicate",
    "number on the Design page, save the design, and run Quality Control again."))
})

test_that("a missing number that joins nothing is accepted", {
  expect_null(missingNumberRefused(missingNumberDesign(c(NA, 2:4, 1:4))))
  expect_null(missingNumberRefused(missingNumberDesign(rep(1L, 8))))
  expect_null(missingNumberRefused(missingNumberDesign(c(NA, 2:4, NA, 2:4))))
  # one marking action is the user's own statement that the runs are one sample
  expect_null(missingNumberRefused(missingNumberDesign(c(NA, NA, 3, 4, 1:4), tech_reps = c(1, 2, NA, NA, NA, NA, NA, NA))))
  # pooled, QC, blank and empty samples, as declared or as their names suggest
  pooled <- missingNumberDesign(c(1:2, NA, NA, 1:4), sample_role = c("sample", "sample", "pooled", "qc", rep("sample", 4)))
  expect_null(missingNumberRefused(pooled))
  named <- missingNumberDesign(c(NA, NA, NA, NA, 1:4))
  named$group[1:4] <- "Pool"
  named$tech_rep_group <- paste(named$group, named$replicates, sep = "_")
  expect_null(missingNumberRefused(named))
})

# The real folder: a transcriptomics design saved by the Design page, edited by hand, imported into a new project.
test_that("a transcriptomics folder import never sums runs for want of a number", {
  testthat::skip_if_not(workflowOwnerCapable())
  testthat::skip_if_not_installed("edgeR")
  source <- module_ci_trx_fixture_owner()
  suppressMessages(suppressWarnings(module_ci_trx_designed(source)))
  run <- function(edit) {
    root <- withr::local_tempdir(pattern = "missing-number-", .local_envir = parent.frame())
    file.copy(list.files(source$paths$source_dir, full.names = TRUE), root, recursive = TRUE)
    path <- file.path(root, "design_matrix.tab")
    design <- utils::read.delim(path, check.names = FALSE)
    design$tech_reps <- NULL
    utils::write.table(edit(design), path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    target <- module_ci_trx_fixture_owner(env = parent.frame())
    config <- validateOmicGuiConfig(omicGuiConfig("transcriptomics"))
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    result <- tryCatch(suppressWarnings(suppressMessages(shiny::withReactiveDomain(target$session, {
      imported <- readOmicsDesignImport(root, config, target$paths$source_dir)
      commitOmicsDesignImport(target$workflow, imported, target$paths$source_dir, config)
    }))), error = function(error) error)
    list(result = result, target = target, design = design)
  }

  # technical replicates declared by a shared number are summed, by value
  numbered <- run(identity)
  expect_false(inherits(numbered$result, "error"),
    info = if (inherits(numbered$result, "error")) conditionMessage(numbered$result))
  object <- numbered$target$workflow$state_manager$getState()
  counts <- object@count_data[[1L]]
  unit <- paste(numbered$design$group, numbered$design$replicates, sep = "_")
  input <- utils::read.delim(file.path(source$paths$source_dir, "data_cln_counts.tab"), check.names = FALSE)
  expect_identical(length(unit) > length(unique(unit)), TRUE)
  for (one in unique(unit)) {
    expect_equal(unname(counts[[one]]), unname(rowSums(input[numbered$design$Run[unit == one]])), info = one)
  }

  # a project made before the import refused: its counts are already added together, and the analysis says so
  made <- testthat::with_mocked_bindings(run(function(design) {
    design$replicates[design$group == "Sera"] <- NA
    design
  }), omicsDesignSaveRefusal = function(...) NULL, .package = "MultiScholaR")
  expect_false(inherits(made$result, "error"),
    info = if (inherits(made$result, "error")) conditionMessage(made$result))
  sera_runs <- made$design$Run[made$design$group == "Sera"]
  expect_match(MultiScholaR:::workflowMissingNumberRefusal(made$target$workflow$state_manager),
    paste0("^The counts of runs ", paste(sera_runs, collapse = ", "), " were added together"))

  every <- run(function(design) {
    design$replicates <- NA
    design
  })
  expect_s3_class(every$result, "omics_design_refused")
  expect_match(conditionMessage(every$result),
    sprintf("Runs %s have no replicate number", paste(every$design$Run, collapse = ", ")), fixed = TRUE)

  emptied <- run(function(design) {
    design$replicates[design$group == "Sera"] <- NA
    design
  })
  expect_s3_class(emptied$result, "omics_design_refused")
  sera <- emptied$design$Run[emptied$design$group == "Sera"]
  expect_match(conditionMessage(emptied$result), sprintf("Runs %s have no replicate number", paste(sera, collapse = ", ")),
    fixed = TRUE)
  expect_length(emptied$target$workflow$state_manager$getHistory(), 1L)
  expect_null(emptied$target$workflow$design_matrix)
})

test_that("a proteomics folder whose design file has no replicates column is refused by the column's name", {
  folder <- withr::local_tempdir()
  utils::write.table(data.frame(Run = c("s1", "s2"), group = c("KO", "WT")), file.path(folder, "design_matrix.tab"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines("", file.path(folder, "config.ini"))
  bus <- new.env()
  testthat::local_mocked_bindings(readProtDesignSavedWorkflowType = function(...) "LFQ",
    readOmicsDesignFolderFormula = function(...) NULL, setOmicsDesignFormula = function(config, ...) config,
    .package = "MultiScholaR")
  expect_error(suppressMessages(MultiScholaR:::loadProtDesignImportedConfigAndTables(bus, list(source_dir = folder),
    file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
    file.path(folder, "contrast_strings.tab"), readConfig = function(...) list(globalParameters = list()),
    showNotification = function(...) NULL)), paste("Invalid proteomics design import: design_matrix.tab has no column",
    "named replicates. Add it, or save the design again in MultiScholaR and import that folder."), fixed = TRUE)
})

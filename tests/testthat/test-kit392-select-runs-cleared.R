# KIT-392: the design builder shared by every omic kept the "Select Runs" selection after a successful metadata Assign,
# so the next group had to be preceded by deleting every run from the box (a run left in by mistake was silently
# re-assigned). The selection is now emptied after every successful Assign; a refused Assign keeps it; Assign Batch is
# unchanged. What the server sends is read from the GUI-entry browser double (helper-gui-entry.R), as in
# test-kit256-tech-rep-selection-cleared.R, whose helpers are copied here. E1 and E2 fail on the base commit; E3, G1
# and G2 are guard rows that pass on base and on head (E3 and the second halves of E2 and G1 catch a flag that is set
# unconditionally, set before the refusal returns, or never reset).
library(testthat)

kit392Last <- function(log, inputId, from = 1L) {
  updates <- log$updates[seq_along(log$updates) >= from]
  hits <- Filter(function(update) identical(sub("^.*-", "", update$id), inputId), updates)
  if (length(hits) == 0L) return(NULL)
  hits[[length(hits)]]$value
}

kit392NewLog <- function() {
  log <- new.env(parent = emptyenv())
  log$updates <- list(); log$notes <- list(); log$modals <- integer(); log$choices <- list()
  log
}

kit392Groups <- function(set) {
  set(new_factor = "Ctrl"); set(add_factor = 1L)
  set(new_factor = "Trt"); set(add_factor = 2L)
}

kit392SharedInputs <- function(omic, runs) {
  switch(omic,
    lipidomics = list(assays = module_ci_lipid_design_assays(layout = "single", samples = runs),
      mapping = module_ci_lipid_design_column_mapping(runs)),
    transcriptomics = list(assays = list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
      as.data.frame(matrix(1:16, nrow = 2L, dimnames = list(NULL, runs))))),
      mapping = list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)))
}

# The shared builder under the browser double; `clicks(api)` drives it.
kit392SharedBuilder <- function(omic, clicks, runs = paste0("S", 1:8)) {
  input_data <- kit392SharedInputs(omic, runs)
  log <- kit392NewLog()
  guiEntryInstallBrowserDouble(log)
  suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() input_data$assays,
    config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
    column_mapping = shiny::reactive(input_data$mapping), config = omicGuiConfig(omic)), {
    session$flushReact()
    api <- list(log = log, set = function(...) session$setInputs(...), mark = function() length(log$updates) + 1L,
      design = function() shiny::isolate(design_matrix()))
    clicks(api)
  }))
  log
}

test_that("KIT-392 E1: after a successful Assign 'Select Runs' is emptied (lipidomics, transcriptomics)", {
  for (omic in c("lipidomics", "transcriptomics")) {
    log <- kit392SharedBuilder(omic, function(api) {
      kit392Groups(api$set)
      api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
        replicate_start = 1L)
      mark <- api$mark()
      api$set(assign_metadata = 1L)
      cat(sprintf("KIT392-OBS E1 %s: %s\n", omic, paste(kit392Last(api$log, "selected_runs", mark), collapse = " ")))
      expect_identical(kit392Last(api$log, "selected_runs", mark), character(0), label = paste(omic, "last update"))
    })
  }
})

test_that("KIT-392 E2: an Assign that leaves the design unchanged also empties the box", {
  kit392SharedBuilder("lipidomics", function(api) {
    kit392Groups(api$set)
    api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
      replicate_start = 1L)
    api$set(assign_metadata = 1L)
    before <- api$design()
    mark <- api$mark()
    api$set(assign_metadata = 2L)
    expect_identical(api$design(), before)
    expect_identical(kit392Last(api$log, "selected_runs", mark), character(0))
    # Then an unrelated design change keeps a new selection (the flag was not left set by the unchanged Assign).
    api$set(selected_runs = c("S6", "S7"))
    mark <- api$mark()
    api$set(sample_to_rename = "S8", new_sample_name = "S8b")
    api$set(rename_sample = 1L)
    expect_identical(kit392Last(api$log, "selected_runs", mark), c("S6", "S7"))
  })
})

test_that("KIT-392 E3: after an Assign, a later unrelated design change does not bring the old selection back", {
  kit392SharedBuilder("lipidomics", function(api) {
    kit392Groups(api$set)
    api$set(selected_runs = paste0("S", 1:5), factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
      replicate_start = 1L)
    api$set(assign_metadata = 1L)
    api$set(selected_runs = c("S6", "S7"))
    mark <- api$mark()
    api$set(sample_to_rename = "S8", new_sample_name = "S8b")
    api$set(rename_sample = 1L)
    expect_identical(kit392Last(api$log, "selected_runs", mark), c("S6", "S7"))
  })
})

test_that("KIT-392 G1: a refused Assign keeps the selection (nothing is sent to the box)", {
  kit392SharedBuilder("lipidomics", function(api) {
    kit392Groups(api$set)
    # Replicate numbers from names: "S1" and "T8" are both offered but do not share a stem, so the Assign is refused.
    api$set(selected_runs = c("S1", "T8"), factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
      replicate_start = 1L, replicate_from_names = TRUE)
    before <- api$design()
    mark <- api$mark()
    api$set(assign_metadata = 1L)
    expect_identical(api$design(), before)
    expect_null(kit392Last(api$log, "selected_runs", mark))
    # The refusal set no flag: the next design change re-sends the user's selection.
    mark <- api$mark()
    api$set(sample_to_rename = "S7", new_sample_name = "S7b")
    api$set(rename_sample = 1L)
    expect_identical(kit392Last(api$log, "selected_runs", mark), c("S1", "T8"))
  }, runs = c(paste0("S", 1:7), "T8"))
})

test_that("KIT-392 G2: Assign Batch keeps the selection", {
  kit392SharedBuilder("lipidomics", function(api) {
    kit392Groups(api$set)
    api$set(selected_runs = c("S1", "S2"), batch_value = "B1")
    mark <- api$mark()
    api$set(assign_batch = 1L)
    expect_identical(kit392Last(api$log, "selected_runs", mark), c("S1", "S2"))
  })
})

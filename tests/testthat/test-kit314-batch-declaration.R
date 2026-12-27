# KIT-314 Part A (VAL-559, VAL-560, VAL-561): the optional batch, plate or plex entry of the design builders (T1) and
# `omicBatchDeclaration` (T2). Predictions: docs/qa/workflow-execution/kit/kit-314/predictions.md. Every T2 test and the T1
# rows that need the new input fail on base; the "guard" rows hold on both.

# ------------------------------------------------------------------------------------------------------------------
# T2: omicBatchDeclaration.
# ------------------------------------------------------------------------------------------------------------------

kit314Design <- function(group, batch, group_column = "group") {
  design <- data.frame(Run = paste0("S", seq_along(group)), batch = batch, stringsAsFactors = FALSE)
  design[[group_column]] <- group
  design
}

kit314Pairs <- function(declaration) {
  paste(declaration$inestimable_pairs$group_a, declaration$inestimable_pairs$group_b, sep = "-")
}

test_that("T2 the six fields are returned in the frozen order and types", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_identical(names(declaration), c("declared", "n_levels", "class", "group_df_added", "residual_df",
    "inestimable_pairs"))
  expect_type(declaration$declared, "logical")
  expect_type(declaration$n_levels, "integer")
  expect_type(declaration$class, "character")
  expect_type(declaration$group_df_added, "integer")
  expect_type(declaration$residual_df, "integer")
  expect_s3_class(declaration$inestimable_pairs, "data.frame")
  expect_identical(names(declaration$inestimable_pairs), c("group_a", "group_b"))
})

test_that("T2 not declared: no column, all missing, one level, partly entered, blank values", {
  group <- rep(c("A", "B"), each = 3)
  cases <- list(
    one_level = kit314Design(group, rep("b1", 6)),
    all_na = kit314Design(group, rep(NA_character_, 6)),
    partial = kit314Design(group, c("b1", "b2", "b1", NA, "b2", "b1")),
    blank = kit314Design(group, c("b1", "b2", "b1", "", "b2", "b1")),
    spaces = kit314Design(group, c("b1", "b2", "b1", "  ", "b2", "b1")))
  for (name in names(cases)) {
    declaration <- omicBatchDeclaration(cases[[name]], "group")
    expect_false(declaration$declared, label = name)
    expect_true(is.na(declaration$class), label = name)
    expect_true(is.na(declaration$group_df_added), label = name)
    expect_true(is.na(declaration$residual_df), label = name)
    expect_identical(nrow(declaration$inestimable_pairs), 0L, label = name)
  }
  expect_identical(omicBatchDeclaration(cases$one_level, "group")$n_levels, 1L)
  expect_identical(omicBatchDeclaration(cases$partial, "group")$n_levels, 2L)
  expect_identical(omicBatchDeclaration(cases$blank, "group")$n_levels, 2L)
  nocolumn <- kit314Design(group, "x")[, c("Run", "group")]
  expect_false(omicBatchDeclaration(nocolumn, "group")$declared)
  expect_identical(omicBatchDeclaration(nocolumn, "group")$n_levels, 0L)
  expect_false(omicBatchDeclaration(NULL, "group")$declared)
  expect_false(omicBatchDeclaration(cases$partial, "no_such_column")$declared)
})

test_that("T2 only the lower-case batch column is read", {
  design <- kit314Design(rep(c("A", "B"), each = 4), rep(c("b1", "b2"), 4))
  names(design)[names(design) == "batch"] <- "Batch"
  expect_false(omicBatchDeclaration(design, "group")$declared)
})

test_that("T2 balanced crossing is estimable with its residual degrees of freedom", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_true(declaration$declared)
  expect_identical(declaration$n_levels, 3L)
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$group_df_added, 1L)
  expect_identical(declaration$residual_df, 8L)
  expect_identical(nrow(declaration$inestimable_pairs), 0L)
})

test_that("T2 partly confounded batches are estimable and get no threshold", {
  # The S8 layout: 4 + 2 against 2 + 4.
  design <- kit314Design(rep(c("A", "B"), each = 6), c(rep(c("b1", "b2"), c(4, 2)), rep(c("b1", "b2"), c(2, 4))))
  declaration <- omicBatchDeclaration(design, "group")
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$group_df_added, 1L)
  expect_identical(declaration$residual_df, 9L)
  # 5 : 1 against 1 : 5.
  strong <- kit314Design(rep(c("A", "B"), each = 6), c(rep(c("b1", "b2"), c(5, 1)), rep(c("b1", "b2"), c(1, 5))))
  expect_identical(omicBatchDeclaration(strong, "group")$class, "estimable")
})

test_that("T2 every batch inside one group is aliased and names the pair", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 4), c("b1", "b1", "b2", "b2", "b3", "b3", "b4", "b4")),
    "group")
  expect_true(declaration$declared)
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
  expect_identical(declaration$residual_df, 4L)
  expect_identical(kit314Pairs(declaration), "A-B")
})

test_that("T2 a batch that is the group is aliased", {
  declaration <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 3), rep(c("b1", "b2"), each = 3)), "group")
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
  expect_identical(kit314Pairs(declaration), "A-B")
})

test_that("T2 a batch coarser than the groups, holding whole groups, is aliased and names only the pairs it cannot separate", {
  # Three groups; one batch holds A and B whole, the other holds C.
  coarse <- omicBatchDeclaration(kit314Design(rep(c("A", "B", "C"), each = 2), rep(c("b1", "b2"), c(4, 2))), "group")
  expect_identical(coarse$class, "aliased")
  expect_identical(coarse$group_df_added, 1L)
  expect_identical(kit314Pairs(coarse), c("A-C", "B-C"))
  # Four groups, two whole groups per batch.
  several <- omicBatchDeclaration(kit314Design(rep(c("A", "B", "C", "D"), each = 2), rep(c("b1", "b2"), each = 4)), "group")
  expect_identical(several$class, "aliased")
  expect_identical(several$group_df_added, 2L)
  expect_identical(kit314Pairs(several), c("A-C", "A-D", "B-C", "B-D"))
})

test_that("T2 run ids as batch are aliased", {
  design <- kit314Design(rep(c("A", "B"), each = 4), paste0("run", 1:8))
  declaration <- omicBatchDeclaration(design, "group")
  expect_identical(declaration$n_levels, 8L)
  expect_identical(declaration$class, "aliased")
  expect_identical(declaration$group_df_added, 0L)
})

test_that("T2 too_few_df is about the batch term alone: residual_df below one, and equal to n - rank(X1)", {
  # Four samples; A is in batches 1 and 2, B in batches 1 and 3: the groups are estimable, no residual degree remains.
  none <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b3")), "group")
  expect_identical(none$class, "too_few_df")
  expect_identical(none$residual_df, 0L)
  expect_identical(none$group_df_added, 1L)
  expect_identical(nrow(none$inestimable_pairs), 0L)
  # One residual degree of freedom is the package's threshold: estimable.
  one <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b2")), "group")
  expect_identical(one$class, "estimable")
  expect_identical(one$residual_df, 1L)
  # residual_df = n - rank(X1) on a larger layout, from a direct rank computation.
  group <- rep(c("A", "B", "C"), each = 4)
  batch <- c("b1", "b1", "b2", "b3", "b1", "b2", "b2", "b3", "b1", "b2", "b3", "b3")
  declaration <- omicBatchDeclaration(kit314Design(group, batch), "group")
  x1 <- cbind(stats::model.matrix(~ 0 + factor(group)), stats::model.matrix(~ 0 + factor(batch)))
  expect_identical(declaration$residual_df, as.integer(length(group) - qr(x1)$rank))
})

test_that("T2 class and residual_df do not involve k: the combined option's availability is stated separately", {
  one <- omicBatchDeclaration(kit314Design(c("A", "A", "B", "B"), c("b1", "b2", "b1", "b2")), "group")
  # `class` is estimable at the batch term alone; one factor beside the batch would leave residual_df - 1 = 0, below the
  # package's one residual degree of freedom, which is the combined option's own row (Part B), not `class`.
  expect_identical(one$class, "estimable")
  expect_false(one$residual_df - 1L >= 1L)
  wide <- omicBatchDeclaration(kit314Design(rep(c("A", "B"), each = 6), rep(c("b1", "b2", "b3"), 4)), "group")
  expect_true(wide$residual_df - 1L >= 1L)
})

test_that("T2 the group is read from the group column given, not the literal group", {
  design <- kit314Design(rep(c("A", "B"), each = 4), c("b1", "b1", "b2", "b2", "b3", "b3", "b4", "b4"), "condition")
  design$group <- "same"
  declaration <- omicBatchDeclaration(design, "condition")
  expect_identical(declaration$class, "aliased")
  expect_identical(kit314Pairs(declaration), "A-B")
  # With the literal group (one value) the same design has one group and nothing to separate.
  expect_identical(omicBatchDeclaration(design, "group")$class, "estimable")
})

test_that("T2 samples without a group are not part of the declaration", {
  design <- kit314Design(c(rep(c("A", "B"), each = 6), NA, NA), c(rep(c("b1", "b2", "b3"), 4), NA, NA))
  declaration <- omicBatchDeclaration(design, "group")
  expect_true(declaration$declared)
  expect_identical(declaration$class, "estimable")
  expect_identical(declaration$residual_df, 8L)
})

# ------------------------------------------------------------------------------------------------------------------
# T1: the builders.
# ------------------------------------------------------------------------------------------------------------------

test_that("T1 the batch assignment sets, clears and creates the column, and nothing else changes", {
  design <- tibble::tibble(Run = paste0("S", 1:4), group = c("A", "A", "B", "B"))
  assigned <- applyOmicsDesignBatchAssignment(design, c("S1", "S3"), " plate 1 ")
  expect_identical(assigned$batch, c("plate 1", NA, "plate 1", NA))
  expect_identical(assigned[c("Run", "group")], design)
  cleared <- applyOmicsDesignBatchAssignment(assigned, c("S1"), "")
  expect_identical(cleared$batch, c(NA, NA, "plate 1", NA))
  # IA-04: an empty value on a design without the column leaves the design unchanged (no all-missing column).
  expect_identical(applyOmicsDesignBatchAssignment(design, c("S1", "S3"), ""), design)
  expect_identical(applyOmicsDesignBatchAssignment(design, c("S1", "S3"), "   "), design)
  numeric <- tibble::tibble(Run = "S1", batch = NA)
  expect_identical(applyOmicsDesignBatchAssignment(numeric, "S1", "b")$batch, "b")
})

test_that("T1 the partial-entry rule counts only the runs a save would keep", {
  design <- tibble::tibble(Run = paste0("S", 1:5), group = c("A", "A", "B", "B", NA),
    batch = c("b1", "b2", "b1", NA, NA))
  expect_identical(omicsDesignBatchMissingRuns(design), "S4")
  expect_identical(omicsDesignBatchMissingRuns(design, removedSamples = "S4"), character(0))
  expect_identical(omicsDesignBatchMissingRuns(design[1:4, ] |> dplyr::mutate(batch = NA_character_)), character(0))
  expect_identical(omicsDesignBatchMissingRuns(design[c("Run", "group")]), character(0))
})

kit314Runs <- paste0("S", 1:8)

kit314SharedInputs <- function(runs = kit314Runs) {
  list(assays = list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")),
    as.data.frame(matrix(1:16, nrow = 2L, dimnames = list(NULL, runs))))),
    mapping = list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs))
}

# The shared builder (transcriptomics configuration): `clicks(set, design)` drives it, `set` writes inputs by name and
# `design()` reads the working design; returns the saved result, the final working design and the notifications.
kit314SharedBuilder <- function(clicks, existing = NULL, envir = parent.frame()) {
  inputs <- kit314SharedInputs()
  seen <- new.env(parent = emptyenv())
  seen$notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
    seen$notes <- c(seen$notes, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
    invisible(NULL)
  }, .package = "shiny", .env = envir)
  suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() inputs$assays,
    config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
    column_mapping = shiny::reactive(inputs$mapping), existing_design_matrix = existing,
    config = omicGuiConfig("transcriptomics")), {
    session$flushReact()
    clicks(function(...) session$setInputs(...), function() shiny::isolate(design_matrix()))
    seen$design <- shiny::isolate(design_matrix())
    seen$saved <- shiny::isolate(session$returned())
  }))
  list(saved = seen$saved, design = seen$design, notes = seen$notes)
}

kit314GroupClicks <- function(set) {
  set(new_factor = "Ctrl"); set(add_factor = 1L)
  set(new_factor = "Trt"); set(add_factor = 2L)
  set(selected_runs = paste0("S", 1:4), factor1_select = "Ctrl", factor2_select = "", factor3_select = "",
    replicate_start = 1L)
  set(assign_metadata = 1L)
  set(selected_runs = paste0("S", 5:8), factor1_select = "Trt", replicate_start = 1L)
  set(assign_metadata = 2L)
}

kit314SaveClicks <- function(set) {
  set(contrast_group1 = "Trt", contrast_group2 = "Ctrl")
  set(add_contrast = 1L)
  set(formula_string = "~ 0 + group")
  set(save_results = 1L)
}

# Two plates crossing the groups: S1, S2, S5, S6 on plate 1 and the others on plate 2.
kit314BatchClicks <- function(set) {
  set(selected_runs = c("S1", "S2", "S5", "S6"), batch_value = "plate1")
  set(assign_batch = 1L)
  set(selected_runs = c("S3", "S4", "S7", "S8"), batch_value = "plate2")
  set(assign_batch = 2L)
}

test_that("T1 the shared builder saves an entered batch into the design's batch column", {
  result <- kit314SharedBuilder(function(set, design) {
    kit314GroupClicks(set)
    kit314BatchClicks(set)
    kit314SaveClicks(set)
  })
  expect_type(result$saved, "list")
  saved <- result$saved$design_matrix
  expect_identical(stats::setNames(saved$batch, saved$Run),
    c(S1 = "plate1", S2 = "plate1", S3 = "plate2", S4 = "plate2", S5 = "plate1", S6 = "plate1", S7 = "plate2", S8 = "plate2"))
  declaration <- omicBatchDeclaration(saved, "group")
  expect_identical(declaration$class, "estimable")
  expect_match(result$notes[grepl("^message: Batch", result$notes)][[1L]], "Batch assigned to 4 sample(s).", fixed = TRUE)
})

test_that("T1 a batch entered for some samples only is refused at save, naming the samples", {
  result <- kit314SharedBuilder(function(set, design) {
    kit314GroupClicks(set)
    set(selected_runs = paste0("S", 1:4), batch_value = "plate1")
    set(assign_batch = 1L)
    kit314SaveClicks(set)
  })
  expect_null(result$saved)
  refusal <- result$notes[grepl("^error: ", result$notes)]
  expect_length(refusal, 1L)
  for (run in paste0("S", 5:8)) expect_match(refusal, run, fixed = TRUE)
  for (run in paste0("S", 1:4)) expect_no_match(refusal, paste0(run, ","), fixed = TRUE)
})

test_that("T1 guard: with no entry, or an entry cleared again, the saved design is the design without the new controls", {
  without <- kit314SharedBuilder(function(set, design) {
    kit314GroupClicks(set)
    kit314SaveClicks(set)
  })
  cleared <- kit314SharedBuilder(function(set, design) {
    kit314GroupClicks(set)
    set(selected_runs = kit314Runs, batch_value = "plate1")
    set(assign_batch = 1L)
    set(batch_value = "")
    set(assign_batch = 2L)
    kit314SaveClicks(set)
  })
  expect_type(without$saved, "list")
  expect_true(all(is.na(without$saved$design_matrix$batch)))
  expect_type(without$saved$design_matrix$batch, "character")
  expect_identical(cleared$saved$design_matrix, without$saved$design_matrix)
})

test_that("T1 guard: a design loaded with a batch column keeps it", {
  existing <- tibble::tibble(Run = kit314Runs, group = rep(c("Ctrl", "Trt"), each = 4), factor1 = rep(c("Ctrl", "Trt"), each = 4),
    factor2 = NA_character_, factor3 = NA_character_, batch = rep(c("b1", "b2"), 4), replicates = rep(1:4, 2),
    tech_reps = NA_integer_)
  seen <- NULL
  result <- kit314SharedBuilder(function(set, design) seen <<- design(), existing = existing)
  expect_identical(seen$batch, rep(c("b1", "b2"), 4))
})

test_that("T1 a loaded or prefilled batch is editable through the new input", {
  existing <- tibble::tibble(Run = kit314Runs, group = rep(c("Ctrl", "Trt"), each = 4), factor1 = rep(c("Ctrl", "Trt"), each = 4),
    factor2 = NA_character_, factor3 = NA_character_, batch = rep(c("b1", "b2"), 4), replicates = rep(1:4, 2),
    tech_reps = NA_integer_)
  result <- kit314SharedBuilder(function(set, design) {
    set(selected_runs = c("S1", "S2"), batch_value = "plex9")
    set(assign_batch = 1L)
    set(contrast_group1 = "Trt", contrast_group2 = "Ctrl")
    set(add_contrast = 1L)
    set(formula_string = "~ 0 + group")
    set(save_results = 1L)
  }, existing = existing)
  expect_identical(result$saved$design_matrix$batch, c("plex9", "plex9", rep(c("b1", "b2"), 3)))
})

kit314ProtOwner <- function(runs, envir = parent.frame(), import_batch = NULL) {
  owner <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = envir), "kit314-prot", "DIA"),
    WorkflowState$new(audit_enabled = FALSE))
  owner$.context$reference_states <- TRUE
  withr::defer(closeDIAStateAdapter(owner), envir = envir)
  rows <- sprintf("%s\tP1\t%d%s", runs, seq_along(runs), if (is.null(import_batch)) "" else paste0("\t", import_batch))
  table <- prepareDIAParserTable(readr::read_tsv(I(paste0("Run\tProtein.Group\tPrecursor.Normalised",
    if (!is.null(import_batch)) "\tBatch", "\n", paste(rows, collapse = "\n"), "\n")), show_col_types = FALSE))
  mapping <- list(run_col = "Run", protein_col = "Protein.Group", quantity_col = "Precursor.Normalised")
  settings <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  references <- prepareDIAGUIReferences(owner, list(data_tbl = table, data_cln = table, data_type = "peptide",
    column_mapping = mapping, config_list = settings))
  owner$.context$design_adoption_pending <- NULL
  list(manager = owner, reference = references$data_tbl, mapping = mapping, settings = settings)
}

kit314ProtBuilder <- function(runs, clicks, envir = parent.frame(), import_batch = NULL) {
  owner <- kit314ProtOwner(runs, envir, import_batch)
  reference <- shiny::reactiveVal(owner$reference)
  provider <- function() resolveDIAOwnedValue(reference())
  attr(provider, "dia_reference") <- reference
  seen <- new.env(parent = emptyenv())
  seen$notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
    seen$notes <- c(seen$notes, sprintf("%s: %s", type, paste(as.character(ui), collapse = " ")))
    invisible(NULL)
  }, .package = "shiny", .env = envir)
  suppressMessages(shiny::testServer(mod_prot_design_builder_server, args = list(data_tbl = provider,
    config_list = shiny::reactiveVal(owner$settings), column_mapping = shiny::reactiveVal(owner$mapping)), {
    session$userData$dia_capacity_manager <- owner$manager
    session$flushReact()
    clicks(function(...) session$setInputs(...))
    seen$saved <- shiny::isolate(session$returned())
  }))
  list(saved = seen$saved, notes = seen$notes)
}

test_that("T1 the proteomics builder saves an entered batch into the design's batch column", {
  result <- kit314ProtBuilder(kit314Runs, function(set) {
    kit314GroupClicks(set)
    kit314BatchClicks(set)
    kit314SaveClicks(set)
  })
  expect_type(result$saved, "list")
  saved <- result$saved$design_matrix
  expect_identical(stats::setNames(saved$batch, saved$Run),
    c(S1 = "plate1", S2 = "plate1", S3 = "plate2", S4 = "plate2", S5 = "plate1", S6 = "plate1", S7 = "plate2", S8 = "plate2"))
})

test_that("T1 the proteomics builder refuses a partly entered batch at save, naming the samples", {
  result <- kit314ProtBuilder(kit314Runs, function(set) {
    kit314GroupClicks(set)
    set(selected_runs = paste0("S", 1:4), batch_value = "plate1")
    set(assign_batch = 1L)
    kit314SaveClicks(set)
  })
  expect_null(result$saved)
  refusal <- result$notes[grepl("^error: ", result$notes)]
  expect_length(refusal, 1L)
  for (run in paste0("S", 5:8)) expect_match(refusal, run, fixed = TRUE)
})

test_that("T1 guard: the proteomics builder with no entry saves an all-missing batch column", {
  result <- kit314ProtBuilder(kit314Runs, function(set) {
    kit314GroupClicks(set)
    kit314SaveClicks(set)
  })
  expect_type(result$saved, "list")
  expect_true(all(is.na(result$saved$design_matrix$batch)))
})

test_that("T1 (IA-02) the proteomics builder keeps an import-time Batch (TMT prefill) and an entry overwrites it for the selected runs", {
  result <- kit314ProtBuilder(kit314Runs, function(set) {
    kit314GroupClicks(set)
    set(selected_runs = c("S1", "S2"), batch_value = "plex9")
    set(assign_batch = 1L)
    kit314SaveClicks(set)
  }, import_batch = rep(c("b1", "b2"), each = 4))
  expect_type(result$saved, "list")
  saved <- result$saved$design_matrix
  expect_identical(stats::setNames(saved$batch, saved$Run),
    c(S1 = "plex9", S2 = "plex9", S3 = "b1", S4 = "b1", S5 = "b2", S6 = "b2", S7 = "b2", S8 = "b2"))
})

test_that("an empty model formula is refused at the design save, and nothing is saved", {
  result <- kit314SharedBuilder(function(set, design) {
    kit314GroupClicks(set)
    set(contrast_group1 = "Trt", contrast_group2 = "Ctrl")
    set(add_contrast = 1L)
    set(formula_string = "  ")
    set(save_results = 1L)
  })
  expect_null(result$saved)
  expect_true(any(grepl("the model formula is empty", result$notes, fixed = TRUE)))
})

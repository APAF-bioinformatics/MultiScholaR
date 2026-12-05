# KIT-319 (VAL-596, VAL-601, VAL-603): a display-only hint at the lipidomics and metabolomics intensity filter step when
# an assay looks like concentrations. T-conf-1 and T-conf-2 are guards on the filter itself (they pass on the base: the
# cutoff is a percentile of the assay's own values, so a compound that is low in most samples is removed whatever the
# unit); T1 to T4, T5, T7 call the new detector, reader or note and fail on the base by absence; T6 is a guard that the
# hint changes nothing the filter does.

# ---- Fixtures --------------------------------------------------------------------------------------------------------

k319Samples <- paste0("S", 1:6)
k319Multipliers <- c(1, 1.2, 0.8, 1.1, 0.9, 1.05)

# A matrix of features (rows) over samples: a geometric ladder of feature scales times a per-sample factor.
k319Ladder <- function(low, high, n = 40L, samples = 6L) {
  scale <- exp(seq(log(low), log(high), length.out = n))
  outer(scale, rep_len(k319Multipliers, samples))
}

k319Table <- function(values, ids = paste0("F", seq_len(nrow(values))), samples = paste0("S", seq_len(ncol(values)))) {
  colnames(values) <- samples
  cbind(data.frame(feature = ids, annotation = paste0("a_", ids), stringsAsFactors = FALSE),
    as.data.frame(values, check.names = FALSE))
}

k319Design <- function(samples) {
  data.frame(Run = samples, group = rep(c("A", "B"), length.out = length(samples)), tech_rep_group = samples,
    stringsAsFactors = FALSE)
}

k319Object <- function(omic, tables, design) {
  if (identical(omic, "lipid")) {
    methods::new("LipidomicsAssayData", lipid_data = tables, design_matrix = design,
      lipid_id_column = "feature", annotation_id_column = "annotation", sample_id = "Run", group_id = "group",
      technical_replicate_id = "tech_rep_group", database_identifier_type = "Unknown", internal_standard_regex = "^IS_",
      args = list())
  } else {
    methods::new("MetaboliteAssayData", metabolite_data = tables, design_matrix = design,
      metabolite_id_column = "feature", annotation_id_column = "annotation", sample_id = "Run", group_id = "group",
      technical_replicate_id = "tech_rep_group", database_identifier_type = "Unknown", internal_standard_regex = "^IS_",
      args = list())
  }
}

k319Single <- function(omic, values) {
  samples <- paste0("S", seq_len(ncol(values)))
  k319Object(omic, list(LCMS_Pos = k319Table(values)), k319Design(samples))
}

k319Slot <- function(omic) if (identical(omic, "lipid")) "lipid_data" else "metabolite_data"

# The filter's kept feature ids by the S4 method at the defaults (percentile 10, share 0.5; counts 2 and 1).
k319Kept <- function(omic, object) {
  filtered <- suppressWarnings(suppressMessages(if (identical(omic, "lipid")) {
    lipidIntensityFiltering(object, lipids_intensity_cutoff_percentile = 10,
      lipids_proportion_of_samples_below_cutoff = 0.5)
  } else {
    metaboliteIntensityFiltering(object, metabolites_intensity_cutoff_percentile = 10,
      metabolites_proportion_of_samples_below_cutoff = 0.5)
  }))
  as.character(methods::slot(filtered, k319Slot(omic))[[1L]][["feature"]])
}

# ---- T-conf-1: the filter is scale invariant (guard) ------------------------------------------------------------------

for (omic in c("lipid", "metab")) {
  test_that(sprintf("KIT-319 T-conf-1 (%s): multiplying an assay by 2^-10 or 2^10 changes no filter decision", omic), {
    values <- k319Ladder(1, 10000)
    kept <- k319Kept(omic, k319Single(omic, values))
    expect_true(length(kept) > 0L && length(kept) < nrow(values))
    expect_identical(k319Kept(omic, k319Single(omic, values * 2^-10)), kept)
    expect_identical(k319Kept(omic, k319Single(omic, values * 2^10)), kept)
  })
}

# ---- T-conf-2: a well-measured compound that is low in every sample is removed (guard; the stop rule) -----------------

# 24 compounds, no missing value; the target's maximum (1.05) is below every other compound's minimum (8 or more) and its
# coefficient of variation is under 10 %. Percentile 10, share 0.5: the cutoff lies above all of the target's values.
for (omic in c("lipid", "metab")) {
  test_that(sprintf("KIT-319 T-conf-2 (%s): the low-scale, well-measured target is removed at the defaults", omic), {
    others <- k319Ladder(10, 10000, n = 23L)
    target <- c(0.95, 1, 1.05, 1, 0.97, 1.03)
    values <- rbind(target, others)
    ids <- c("T_low", paste0("F", seq_len(nrow(others))))
    expect_true(stats::sd(target) / mean(target) <= 0.1)
    expect_true(max(target) < min(others))
    cutoff <- unname(stats::quantile(as.vector(values), 0.1, type = 7))
    expect_true(all(target < cutoff))
    object <- k319Object(omic, list(LCMS_Pos = k319Table(values, ids)), k319Design(k319Samples))
    kept <- k319Kept(omic, object)
    expect_false("T_low" %in% kept)
    expect_true("F23" %in% kept)
  })
}

# ---- T1 to T4: the detector --------------------------------------------------------------------------------------------

k319PeakAreas <- function() {
  values <- k319Ladder(1e3, 1e8)
  values[3L, 2L] <- NA
  values[5L, 1L] <- NA
  values
}

test_that("KIT-319 T1: a peak-area-like assay is not flagged", {
  hint <- omicsConcentrationHint(k319PeakAreas())
  expect_false(hint$looks_like_concentrations)
  expect_equal(hint$n_values, 238)
  expect_true(hint$median > 100)
})

test_that("KIT-319 T2: a concentration-like assay is flagged, with its median and ratio", {
  hint <- omicsConcentrationHint(k319Ladder(0.01, 1000))
  expect_true(hint$looks_like_concentrations)
  expect_true(hint$median < 100)
  expect_true(hint$ratio > 100)
  expect_equal(hint$n_values, 240)
})

test_that("KIT-319 T3: the same values log2-transformed are not flagged (assumption 3)", {
  hint <- omicsConcentrationHint(log2(k319PeakAreas()))
  expect_false(hint$looks_like_concentrations)
  expect_true(hint$ratio < 100)
})

test_that("KIT-319 T3b: peak areas divided by the per-sample total are flagged (the known false positive)", {
  values <- k319PeakAreas()
  shares <- sweep(values, 2L, colSums(values, na.rm = TRUE), "/")
  expect_true(omicsConcentrationHint(shares)$looks_like_concentrations)
})

test_that("KIT-319 T4: too few values, too few features, zeros and all-missing give the stated outcome, no error", {
  expect_no_error(few_values <- omicsConcentrationHint(k319Ladder(0.01, 1000, n = 5L, samples = 5L)))
  expect_false(few_values$looks_like_concentrations)
  expect_equal(few_values$n_values, 25)
  expect_no_error(few_features <- omicsConcentrationHint(k319Ladder(0.01, 1000, n = 4L, samples = 10L)))
  expect_false(few_features$looks_like_concentrations)
  expect_equal(few_features$n_values, 40)
  with_zeros <- k319Ladder(0.01, 1000)
  with_zeros[1:10, 1:2] <- 0
  expect_no_error(zeros <- omicsConcentrationHint(with_zeros))
  expect_true(zeros$looks_like_concentrations)
  expect_equal(zeros$n_values, 220)
  expect_no_error(none <- omicsConcentrationHint(matrix(NA_real_, nrow = 40L, ncol = 6L)))
  expect_false(none$looks_like_concentrations)
  expect_equal(none$n_values, 0)
})

test_that("KIT-319 T4b: the frozen constants (VAL-603) are M = 100, R = 100, 30 values, 5 features, 5000 rows, 64 MiB", {
  expect_identical(CONCENTRATION_HINT_MEDIAN, 100)
  expect_identical(CONCENTRATION_HINT_RATIO, 100)
  expect_identical(CONCENTRATION_HINT_MIN_VALUES, 30L)
  expect_identical(CONCENTRATION_HINT_MIN_FEATURES, 5L)
  expect_identical(CONCENTRATION_HINT_ROW_CAP, 5000L)
  expect_identical(CONCENTRATION_HINT_MAX_BYTES, 67108864)
})

# 61 values of one column: sorted positions 1-30 hold `low` (the 5th percentile, type 7, is position 4), 31 holds `middle`
# (the median) and 32-61 hold `high` (the 95th percentile is position 58).
k319Sorted <- function(low, middle, high) matrix(c(rep(low, 30L), middle, rep(high, 30L)), ncol = 1L)

test_that("KIT-319 T4c: boundaries of M, R, the comparisons, the minimum values and the minimum features", {
  # The median at M is not below it; just under it is, over a wide range.
  expect_false(omicsConcentrationHint(k319Sorted(1, 100, 1e4))$looks_like_concentrations)
  expect_true(omicsConcentrationHint(k319Sorted(1, 99, 1e4))$looks_like_concentrations)
  # The ratio at R is not above it; just over it is, with a median below M.
  expect_equal(omicsConcentrationHint(k319Sorted(1, 50, 100))$ratio, 100)
  expect_false(omicsConcentrationHint(k319Sorted(1, 50, 100))$looks_like_concentrations)
  expect_true(omicsConcentrationHint(k319Sorted(1, 50, 100.5))$looks_like_concentrations)
  # 30 values over 30 features are judged; 29 are not.
  expect_true(omicsConcentrationHint(k319Ladder(0.01, 1000, n = 30L, samples = 1L))$looks_like_concentrations)
  expect_false(omicsConcentrationHint(k319Ladder(0.01, 1000, n = 29L, samples = 1L))$looks_like_concentrations)
  # 5 features are judged; 4 (with 32 values) are not.
  expect_true(omicsConcentrationHint(k319Ladder(0.01, 1000, n = 5L, samples = 6L))$looks_like_concentrations)
  expect_false(omicsConcentrationHint(k319Ladder(0.01, 1000, n = 4L, samples = 8L))$looks_like_concentrations)
})

# ---- The module: T5 (display), T6 (hint only), T7 (bounded read) -----------------------------------------------------

k319Tab <- function(workflow, body) {
  suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(function(input, output, session) {
    session$userData$trigger <- shiny::reactiveVal(TRUE)
    context <- list(workflow_data = workflow, experiment_paths = list(), omic_type = "lipidomics",
      experiment_label = "kit319", qc_trigger = session$userData$trigger, selected_tab = NULL)
    omicGuiComponentServer("lipid_qc", "qc", context)
  }, body(session)))))
  invisible(NULL)
}

k319Html <- function(output) if (is.null(output)) "" else paste(as.character(output$html), collapse = "")

# The tab on `object` (the raw state selected, as before the filter): the hint's html, then Apply at the defaults.
k319Apply <- function(object, apply = TRUE) {
  workflow <- module_ci_lipid_qc_workflow(object)
  owner <- workflow$state_manager
  selectWorkflowStateReference(owner, "lipid_raw_data_s4")
  out <- new.env(parent = emptyenv())
  k319Tab(workflow, function(session) {
    session$setInputs(`qc-intensity-intensity_cutoff_percentile` = 10L, `qc-intensity-proportion_below_cutoff` = 0.5)
    session$flushReact()
    out$html <- k319Html(session$getOutput("qc-intensity-concentration_hint"))
    if (apply) {
      session$setInputs(`qc-intensity-apply_filter` = 1L)
      session$flushReact()
    }
  })
  record <- buildWorkflowAnalysisRecord(owner)
  step <- Filter(function(s) identical(s$state, "lipid_intensity_filtered"), record$steps)
  list(html = out$html, history = owner$getHistory(),
    kept = as.character(owner$getState("lipid_intensity_filtered")@lipid_data[[1L]][["feature"]]),
    parameters = lapply(step, function(s) lapply(s$parameters, function(p) p[c("name", "source", "value")])))
}

test_that("KIT-319 T5: the note shows for a flagged head, not otherwise, and not when the reader errors", {
  skip_if_not(workflowOwnerCapable())
  flagged <- k319Apply(k319Single("lipid", k319Ladder(0.01, 1000)), apply = FALSE)
  expect_match(flagged$html, "mostly small, over a wide range", fixed = TRUE)
  expect_match(flagged$html, "LCMS_Pos", fixed = TRUE)
  expect_match(flagged$html, "currently 10%", fixed = TRUE)
  # The advice points the right way: a lower percentile, or a higher share allowed below it.
  expect_match(flagged$html, "raise the share of samples allowed below it", fixed = TRUE)
  expect_match(flagged$html, "only a lower percentile keeps it", fixed = TRUE)
  expect_false(grepl("lower the percentile or the share", flagged$html, fixed = TRUE))
  plain <- k319Apply(k319Single("lipid", k319Ladder(1e3, 1e8)), apply = FALSE)
  expect_false(grepl("mostly small", plain$html, fixed = TRUE))
  # The reader fails: no note, the error is logged, and Apply still works.
  logged <- character()
  testthat::local_mocked_bindings(
    omicsConcentrationHint = function(...) stop("kit319 reader failure"),
    .package = "MultiScholaR")
  testthat::local_mocked_bindings(
    log_error = function(...) logged <<- c(logged, paste(..., collapse = " ")),
    .package = "logger")
  failed <- k319Apply(k319Single("lipid", k319Ladder(0.01, 1000)))
  expect_false(grepl("mostly small", failed$html, fixed = TRUE))
  expect_true(any(grepl("kit319 reader failure", logged, fixed = TRUE)))
  expect_true("lipid_intensity_filtered" %in% failed$history)
})

test_that("KIT-319 T5b: the note follows a head change made elsewhere (state_update_trigger)", {
  skip_if_not(workflowOwnerCapable())
  flagged <- k319Single("lipid", k319Ladder(0.01, 1000))
  plain <- k319Single("lipid", k319Ladder(1e3, 1e8))
  workflow <- module_ci_lipid_qc_workflow(flagged)
  owner <- workflow$state_manager
  selectWorkflowStateReference(owner, "lipid_raw_data_s4")
  bus <- shiny::reactiveValues(state_update_trigger = 0L)
  for (name in ls(workflow)) bus[[name]] <- workflow[[name]]
  owner$saveState("kit319_plain", plain, workflow$config_list, "KIT-319 T5b: a table of peak areas")
  selectWorkflowStateReference(owner, "lipid_raw_data_s4")
  seen <- list()
  k319Tab(bus, function(session) {
    session$flushReact()
    seen$before <- k319Html(session$getOutput("qc-intensity-concentration_hint"))
    selectWorkflowStateReference(owner, "kit319_plain")
    bus$state_update_trigger <- 1L
    session$flushReact()
    seen$after <- k319Html(session$getOutput("qc-intensity-concentration_hint"))
  })
  expect_match(seen$before, "mostly small, over a wide range", fixed = TRUE)
  expect_false(grepl("mostly small", seen$after, fixed = TRUE))
})

test_that("KIT-319 T6: with the hint shown or forced off, the filter keeps the same features, history and parameters", {
  skip_if_not(workflowOwnerCapable())
  object <- k319Single("lipid", k319Ladder(0.01, 1000))
  shown <- k319Apply(object)
  expect_match(shown$html, "mostly small", fixed = TRUE)
  testthat::local_mocked_bindings(omicQcConcentrationHints = function(...) NULL, .package = "MultiScholaR")
  off <- k319Apply(object)
  expect_false(grepl("mostly small", off$html, fixed = TRUE))
  expect_identical(off$kept, shown$kept)
  expect_identical(off$history, shown$history)
  expect_true(length(shown$parameters) > 0L)
  expect_identical(off$parameters, shown$parameters)
})

test_that("KIT-319 T7: the reader is bounded: first 5000 rows, only the design's sample columns, none of it kept", {
  skip_if_not(workflowOwnerCapable())
  samples <- paste0("S", 1:70)
  positive <- k319Table(k319Ladder(1e3, 1e8, n = 60L, samples = 70L), samples = samples)
  negative <- k319Table(k319Ladder(0.01, 1000, n = 5200L, samples = 70L), samples = samples)
  # A numeric column that is not a design sample: it must not be read.
  positive$S_extra <- 5
  negative$S_extra <- 5
  object <- k319Object("lipid", list(LCMS_Pos = positive, LCMS_Neg = negative), k319Design(samples))
  owner <- omicsTestOwner(object, "raw", config = list(qc = list(mode = "kit319")))$state_manager
  calls <- list()
  original <- readSavedWorkflowTable
  testthat::local_mocked_bindings(
    readSavedWorkflowTable = function(store, reference, columns, ...) {
      arguments <- list(...)
      calls[[length(calls) + 1L]] <<- list(columns = columns, limit = arguments$limit, offset = arguments$offset,
        max_rows = arguments$max_rows, max_columns = arguments$max_columns)
      original(store, reference, columns, ...)
    },
    .package = "MultiScholaR")
  open_before <- owner$.context$store$open_resources
  hints <- omicQcConcentrationHints(omicGuiConfig("lipidomics"), owner)
  # One of two assays is flagged; nothing but the names comes back; no read scope stays open.
  expect_identical(hints, "LCMS_Neg")
  expect_identical(owner$.context$store$open_resources, open_before)
  expect_length(calls, 2L)
  expect_identical(vapply(calls, function(call) call$limit, numeric(1)), c(60, 5000))
  for (call in calls) {
    expect_identical(sort(call$columns), sort(samples))
    expect_false("S_extra" %in% call$columns)
    expect_identical(call$offset, 0L)
    expect_identical(call$max_rows, 5000L)
    expect_identical(call$max_columns, 70L)
  }
})

test_that("KIT-319 T7b: an assay whose page would pass the byte ceiling is not read; it is logged and gets no note", {
  skip_if_not(workflowOwnerCapable())
  samples <- paste0("S", 1:70)
  negative <- k319Table(k319Ladder(0.01, 1000, n = 60L, samples = 70L), samples = samples)
  object <- k319Object("lipid", list(LCMS_Neg = negative), k319Design(samples))
  owner <- omicsTestOwner(object, "raw", config = list(qc = list(mode = "kit319")))$state_manager
  reads <- 0L
  logged <- character()
  original <- readSavedWorkflowTable
  testthat::local_mocked_bindings(
    readSavedWorkflowTable = function(...) {
      reads <<- reads + 1L
      original(...)
    },
    .package = "MultiScholaR")
  testthat::local_mocked_bindings(
    log_info = function(...) logged <<- c(logged, paste(..., collapse = " ")),
    .package = "logger")
  config <- omicGuiConfig("lipidomics")
  # 60 rows x 70 samples x 8 bytes = 33,600 bytes: over a ceiling of 1,000, under the default.
  expect_identical(omicQcConcentrationHints(config, owner, max_bytes = 1000), character(0))
  expect_identical(reads, 0L)
  expect_true(any(grepl("Concentration hint skipped for assay LCMS_Neg", logged, fixed = TRUE)))
  expect_identical(omicQcConcentrationHints(config, owner), "LCMS_Neg")
  expect_identical(reads, 1L)
})

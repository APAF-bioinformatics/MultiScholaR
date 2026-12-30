# VAL-1203: the 'scale' (median absolute value) between-sample method is withdrawn from every menu; records and scripts
# that name it still run, with one warning; every between-sample normalisation menu offers None; the help text states
# what each choice estimates.
library(testthat)

val1203Samples <- sprintf("S%02d", 1:6)

val1203Design <- function() {
  data.frame(Run = val1203Samples, group = rep(c("A", "B"), each = 3L), tech_rep_group = val1203Samples, stringsAsFactors = FALSE)
}

val1203Assay <- function(n_features = 30L, seed = 11L) {
  values <- withr::with_seed(seed, matrix(rnorm(n_features * 6L, 15, 2), nrow = n_features))
  colnames(values) <- val1203Samples
  assay <- tibble::as_tibble(values)
  assay[["feature"]] <- sprintf("F%03d", seq_len(n_features))
  assay[c("feature", val1203Samples)]
}

val1203Objects <- function() {
  list(
    metabolomics = methods::new("MetaboliteAssayData", metabolite_data = list(one = val1203Assay()), design_matrix = val1203Design(),
      sample_id = "Run", group_id = "group", metabolite_id_column = "feature", technical_replicate_id = "tech_rep_group", args = list()),
    lipidomics = methods::new("LipidomicsAssayData", lipid_data = list(one = val1203Assay()), design_matrix = val1203Design(),
      sample_id = "Run", group_id = "group", lipid_id_column = "feature", technical_replicate_id = "tech_rep_group", args = list()),
    proteomics = {
      values <- as.data.frame(val1203Assay()[val1203Samples])
      methods::new("ProteinQuantitativeData", protein_quant_table = data.frame(Protein.Ids = sprintf("P%03d", 1:30), values, check.names = FALSE),
        design_matrix = val1203Design()[c("Run", "group")], sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", protein_id_column = "Protein.Ids", args = list())
    })
}

val1203Run <- function(object, method) normaliseBetweenSamples(object, normalisation_method = method)

test_that("VAL-1203: no between-sample menu offers scale, and each offers None", {
  for (omic in c("proteomics", "lipidomics", "metabolomics")) {
    choices <- omicGuiConfig(omic)$norm$panels$between_sample$methods
    expect_false("scale" %in% choices, info = omic)
    expect_false(any(grepl("Scale|Median Absolute", names(choices))), info = omic)
    expect_true("none" %in% choices, info = omic)
    expect_identical(omicGuiConfig(omic)$norm$panels$between_sample$default, "cyclicloess", info = omic)
  }
  # Transcriptomics has no between-sample choice today. Offering None there is not built: an open scope decision under
  # VAL-1203 (1), because TMM is used by the filter, the logCPM, the RUV steps and the differential expression.
  expect_null(omicGuiConfig("transcriptomics")$norm$panels$between_sample)
})

test_that("VAL-1203: the DIA with limpa protein QC menu offers none and no scale", {
  html <- as.character(mod_prot_qc_protein_normalisation_ui("x"))
  values <- sub('^<option value="([^"]+)".*$', "\\1", regmatches(html, gregexpr('<option value="[^"]+"', html))[[1L]])
  values <- sub('^<option value="([^"]+)"$', "\\1", values)
  expect_identical(values, c("none", "cyclicloess", "quantile"))
  expect_false(grepl("scale", html, ignore.case = TRUE))
})

test_that("VAL-1203: a record or script that names scale still runs, with one warning", {
  for (omic in names(val1203Objects())) {
    object <- val1203Objects()[[omic]]
    warned <- list()
    result <- withCallingHandlers(suppressMessages(val1203Run(object, "scale")), omics_normalisation_scale_not_offered = function(w) {
      warned[[length(warned) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }, warning = function(w) invokeRestart("muffleWarning"))
    expect_s4_class(result, class(object))
    expect_length(warned, 1L)
    expect_match(conditionMessage(warned[[1L]]), "no longer offered", fixed = TRUE)
    expect_match(conditionMessage(warned[[1L]]), "rescales fold changes", fixed = TRUE)
  }
})

test_that("VAL-1203: the other methods do not raise the scale warning", {
  for (omic in names(val1203Objects())) {
    for (method in c("none", "quantile", "cyclicloess")) {
      expect_no_warning(suppressMessages(val1203Run(val1203Objects()[[omic]], method)), class = "omics_normalisation_scale_not_offered")
    }
  }
})

test_that("VAL-1203: the help text states what each proteomics choice estimates and the lipid and metabolite order", {
  protein <- omicGuiConfig("proteomics")$norm$panels$between_sample$help
  expect_match(protein, "relative to the typical protein", fixed = TRUE)
  expect_match(protein, "None applies no further normalisation; values from DIA-NN, MaxQuant or other software may already be normalised by that software.", fixed = TRUE)
  expect_false(grepl("leaves the intensities as measured", protein, fixed = TRUE))
  expect_match(protein, "changes in measured intensity", fixed = TRUE)
  expect_match(protein, "Reading them as changes in the amount of the protein assumes that the amount loaded", fixed = TRUE)
  expect_match(protein, "alone cannot tell you which", fixed = TRUE)
  limpa <- as.character(mod_prot_qc_protein_normalisation_ui("x"))
  expect_match(limpa, "relative to the typical protein", fixed = TRUE)
  expect_match(limpa, "None applies no further normalisation; values from DIA-NN, MaxQuant or other software may already be normalised by that software.", fixed = TRUE)
  expect_false(grepl("leaves the intensities as measured", limpa, fixed = TRUE))
  expect_match(limpa, "changes in measured intensity", fixed = TRUE)
  for (omic in c("lipidomics", "metabolomics")) {
    text <- omicGuiConfig(omic)$norm$panels$between_sample$help
    expect_match(text, "Recommended where your samples contain internal standards", fixed = TRUE)
    # The page shows the figures of its own omic only.
    expect_match(text, if (identical(omic, "lipidomics")) "quantile 0.053, cyclic loess 0.068" else
        "quantile 0.059, cyclic loess 0.045", fixed = TRUE)
    expect_false(grepl(if (identical(omic, "lipidomics")) "metabolomics" else "lipidomics", text, fixed = TRUE))
    expect_false(grepl("scale", text, ignore.case = TRUE))
  }
})

test_that("VAL-1203 correction: the ITSD checkbox help, the estimand help and the standards tolerance are in the UI text", {
  panels <- as.character(shiny::tagList(omicNormOptionSections(shiny::NS("x"), omicGuiConfig("lipidomics")$norm)$itsd))
  expect_match(panels, "Recommended where your samples contain internal standards", fixed = TRUE)
  expect_match(panels, "are not affected by your groups", fixed = TRUE)
  for (omic in c("lipidomics", "metabolomics")) {
    text <- omicGuiConfig(omic)$norm$panels$between_sample$help
    expect_match(text, "Apply ITSD normalisation", fixed = TRUE)
    expect_match(text, "worse at 0.10", fixed = TRUE)
    expect_match(text, "None without internal standards ranked last", fixed = TRUE)
    expect_match(text, "extra false findings among the findings", fixed = TRUE)
    expect_false(grepl("one design|false discovery proportion", text))
  }
  protein <- omicGuiConfig("proteomics")$norm$panels$between_sample$help
  expect_match(protein, "typical protein of similar intensity", fixed = TRUE)
  expect_match(protein, "instrument's response", fixed = TRUE)
  expect_match(protein, "share of the total protein", fixed = TRUE)
})

test_that("VAL-1203 correction: reopening a classic proteomics project recorded with scale shows one notice, other methods none", {
  shown <- character()
  show <- function(text, ...) shown <<- c(shown, text)
  expect_true(noticeProtNormScaleNoLongerOffered("scale", showFn = show))
  expect_length(shown, 1L)
  expect_match(shown, "no longer offers", fixed = TRUE)
  for (method in list("cyclicloess", "quantile", "none", NULL)) expect_false(noticeProtNormScaleNoLongerOffered(method, showFn = show))
  # A session saved with the selector on scale but never normalised shows no notice.
  expect_false(noticeProtNormScaleNoLongerOffered("scale", showFn = show, normalised = FALSE))
  expect_length(shown, 1L)
})

test_that("VAL-1203 R1-b: a restored session passes `normalised` for a limpa project that ended QC, a classic normalised one, and not otherwise", {
  seen <- list()
  run <- function(history, workflow_type) {
    captured <- NULL
    testthat::local_mocked_bindings(
      withDIAStateScope = function(manager, operation) operation(),
      getDIAStateReference = function(...) NULL,
      diaStateHistory = function(manager) history,
      resolveDIAStateValue = function(context, reference) list(normalization_method = "scale"),
      noticeProtNormScaleNoLongerOffered = function(method, showFn, normalised = TRUE) {
        captured <<- list(method = method, normalised = normalised)
        invisible(FALSE)
      }
    )
    bus <- new.env()
    bus$ruv_run_failed <- FALSE
    bus$state_manager <- list(workflow_type = workflow_type, .context = list(native_metadata_reference = "metadata"))
    normData <- list2env(list(plot_refresh_trigger = 0L))
    suppressMessages(suppressWarnings(restoreProtNormTabState(NULL, bus, normData)))
    captured
  }
  limpa <- run(c("raw_data_s4", "peptide_count_filtered", "protein_normalised"), "DIA_LIMPA")
  expect_identical(limpa$method, "scale")
  expect_true(limpa$normalised)
  expect_true(run(c("raw_data_s4", "normalized"), "DIA")$normalised)
  expect_false(run(c("raw_data_s4", "peptide_count_filtered"), "DIA")$normalised)
})

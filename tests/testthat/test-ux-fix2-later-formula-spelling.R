# `~ 0 + group`, `~ group + 0` and `~ group - 1` are one model: a Design page Save writes the same comparisons under
# each, in every omic. A comparison saved for another formula is refused in plain words.

.uxfs_same <- c("~ 0 + group", "~ group + 0", "~ group - 1", "~ -1 + group")

.uxfs_design <- data.frame(Run = paste0("S", 1:6), group = rep(c("WT", "KO"), each = 3),
  batch = rep(c("b1", "b2"), 3), age = c(30, 41, 52, 33, 44, 55), stringsAsFactors = FALSE)

.uxfs_builder_save <- function(omic, assays, mapping, formula) {
  config <- validateOmicGuiConfig(omicGuiConfig(omic))
  settings <- list(deAnalysisParameters = list(formula_string = formula))
  state <- buildOmicsDesignInitialState(assays, settings, mapping, config)
  design <- applyOmicsDesignMetadataAssignment(state$design_matrix, c("WT_1", "WT_2", "WT_3"), "WT", "", "", 1L)
  design <- applyOmicsDesignMetadataAssignment(design, c("KO_1", "KO_2", "KO_3"), "KO", "", "", 1L)
  buildOmicsDesignSavePayload(design, character(), state$data_cln, mapping,
    appendOmicsDesignContrast(state$contrasts, "KO", "WT"), settings, formula, config$design$id_mapping_key)
}

test_that("the prefix follows the model matrix, not the spelling", {
  for (formula in c(.uxfs_same, "~0+group+batch", "~ 0 + age + group", "~ group + batch + 0")) {
    expect_true(omicsDesignContrastsUseGroupPrefix(formula, .uxfs_design), info = formula)
  }
  for (formula in c("~ group", "~ batch + group", "~ 0 + batch + group", "~ 1 + group")) {
    expect_false(omicsDesignContrastsUseGroupPrefix(formula, .uxfs_design), info = formula)
  }
  # No group assigned yet: the formula's terms decide.
  for (formula in .uxfs_same) expect_true(omicsDesignContrastsUseGroupPrefix(formula), info = formula)
  expect_false(omicsDesignContrastsUseGroupPrefix("~ group"))
  expect_false(omicsDesignContrastsUseGroupPrefix("~ 0 +"))
})

test_that("lipidomics, metabolomics and transcriptomics: a Design Save writes the same comparisons under each spelling", {
  samples <- c("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")
  lipid <- list(module_ci_lipid_design_assays("lc_pair", samples = samples), module_ci_lipid_design_column_mapping(samples))
  metab <- list(module_ci_metab_design_assays("lc_pair", samples = samples), module_ci_metab_design_column_mapping(samples))
  omics <- list(lipidomics = lipid, metabolomics = metab, transcriptomics = lipid)
  for (omic in names(omics)) {
    today <- .uxfs_builder_save(omic, omics[[omic]][[1L]], omics[[omic]][[2L]], "~ 0 + group")
    expect_identical(today$contrasts_tbl$contrasts, "groupKO-groupWT", info = omic)
    for (formula in .uxfs_same[-1L]) {
      saved <- .uxfs_builder_save(omic, omics[[omic]][[1L]], omics[[omic]][[2L]], formula)
      expect_identical(saved$contrasts_tbl, today$contrasts_tbl, info = paste(omic, formula))
    }
    plain <- .uxfs_builder_save(omic, omics[[omic]][[1L]], omics[[omic]][[2L]], "~ group")
    expect_identical(plain$contrasts_tbl$contrasts, "KO-WT", info = omic)
    check <- if (identical(omic, "metabolomics")) validateMetabDesignContrasts else validateLipidDesignContrasts
    if (!identical(omic, "transcriptomics")) {
      saved <- .uxfs_builder_save(omic, omics[[omic]][[1L]], omics[[omic]][[2L]], "~ group + 0")
      expect_true(check(saved$design_matrix, saved$contrasts_tbl, "~ group + 0")$valid, info = omic)
    }
  }
})

test_that("proteomics: a Design Save writes the same comparisons under each spelling", {
  testthat::local_mocked_bindings(getDIAActiveManager = function() NULL, getDIAImportMetadata = function(...) list(),
    transformDIADesignTable = function(manager, reference, ...) reference)
  save <- function(formula) {
    design <- .uxfs_design
    design$replicates <- rep(1:3, 2)
    buildProtDesignSaveResultsPayload(design, character(0), design,
      appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), "KO", "WT"),
      list(deAnalysisParameters = list()), formula)
  }
  today <- save("~ 0 + group")
  expect_identical(today$contrasts_tbl$contrasts, "groupKO-groupWT")
  for (formula in .uxfs_same[-1L]) expect_identical(save(formula)$contrasts_tbl, today$contrasts_tbl, info = formula)
  expect_identical(save("~ group")$contrasts_tbl$contrasts, "KO-WT")
})

test_that("the builder's note and its stale comparisons follow the same rule", {
  texts <- list(contrast_group_prefix = "prefixed", contrast_as_is = "as is")
  for (formula in .uxfs_same) {
    expect_identical(formatOmicsDesignContrastFactorsInfo(formula, texts, .uxfs_design), "prefixed", info = formula)
    stale <- omicsDesignStaleContrasts(.uxfs_design, paste0("S", 4:6),
      appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), "KO", "WT"), formula)
    expect_length(stale, 1L)
  }
  expect_identical(formatOmicsDesignContrastFactorsInfo("~ group", texts, .uxfs_design), "as is")
})

test_that("a comparison saved for another formula is refused with the comparison, the formula and what to do", {
  table <- data.frame(contrasts = "KO-WT", friendly_names = "KO_vs_WT", stringsAsFactors = FALSE)
  absent <- function(terms) paste("DA contrast 'KO-WT' references terms absent from the model matrix:", terms)
  said <- daRunReason(absent("KO, WT"), table, "~ 0 + group", .uxfs_design)
  expect_match(said, "KO_vs_WT (KO-WT)", fixed = TRUE)
  expect_match(said, "formula ~ 0 + group", fixed = TRUE)
  expect_match(said, "On the Design page, set the formula to ~ 0 + group, press Save", fixed = TRUE)
  # A formula with an intercept keeps its other terms in the advice.
  for (formula in c("~ group + batch", "~ batch + group", "~ 0 + batch + group")) {
    expect_match(daRunReason(absent("KO"), table, formula, .uxfs_design), "set the formula to ~ 0 + group + batch,",
      fixed = TRUE, info = formula)
  }
  expect_match(daRunReason(absent("KO"), table, "~ group", .uxfs_design), "set the formula to ~ 0 + group,", fixed = TRUE)
  expect_match(daRunReason(paste("Lipidomics", absent("KO")), table, "~ group", .uxfs_design), "press Save", fixed = TRUE)
  # A group no sample is in keeps its own message.
  gone <- "DA contrast 'groupZ-groupWT' references terms absent from the model matrix: groupZ"
  expect_identical(daRunReason(gone, table, "~ 0 + group", .uxfs_design), gone)
})

test_that("proteomics Run: the refusal is said, stays on the status line, and a saved comparison of this formula runs", {
  object <- module_ci_prot_da_object()
  old <- data.frame(contrasts = "B-A", full_format = "B_vs_A=B-A", friendly_names = "B_vs_A", stringsAsFactors = FALSE)
  saved <- buildProtDesignSaveResultsContrastsTable(
    appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), "B", "A"), "~ group + 0", object@design_matrix)
  for (case in list(list(contrasts = old, runs = FALSE), list(contrasts = saved, runs = TRUE))) {
    da_data <- withDaRunState(shiny::reactiveValues(da_results_list = NULL, contrasts_available = case$contrasts$contrasts,
      analysis_complete = FALSE, current_s4_object = object))
    workflow_data <- module_ci_prot_da_workflow(object)
    shiny::isolate({
      workflow_data$contrasts_tbl <- case$contrasts
      workflow_data$design_matrix <- object@design_matrix
    })
    reached <- FALSE
    captured <- module_ci_prot_da_shiny_mocks()
    module_ci_prot_da_with_globals(list(contrasts_tbl = case$contrasts), {
      module_ci_prot_da_with_namespace_bindings(list(
        # The run itself needs a saved state; its comparison check is the real one.
        runDIAReferenceDaAnalysis = function(settings, da_data, workflow_data, experiment_paths, contrasts, ...) {
          validateProtDaModelAndContrasts(object, settings$formula_string, contrasts)
          reached <<- TRUE
          stop("the statistics were reached", call. = FALSE)
        },
        .capture_checkpoint = function(value, checkpoint_id, label) invisible(value)), {
        testServer(module_ci_prot_da_run_module(da_data, workflow_data, module_ci_prot_da_paths()), {
          session$setInputs(formula_string = "~ group + 0", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
          session$setInputs(run_da_analysis = 1)
          session$flushReact()
          expect_identical(reached, case$runs)
          if (!case$runs) {
            expect_match(shiny::isolate(daRunState(da_data)$refusal$reason),
              "the comparison B_vs_A (B-A) cannot be tested with the formula ~ group + 0", fixed = TRUE)
          }
        })
      })
    })
  }
})

# The refusals are read by their words: the page's own sentences follow from the messages the run raises today.
test_that("the page's plain reasons are read from the messages as they are worded now", {
  design <- data.frame(group = c("A", "A", "B", "B"))
  contrasts <- data.frame(contrasts = "B-A", friendly_names = "B_vs_A")
  raised <- tryCatch(stop(sprintf("Differential abundance contrast '%s' references terms absent from the model matrix: %s",
    "B-A", "B, A")), error = conditionMessage)
  expect_match(daFormulaMismatchReason(raised, contrasts, "~ group + 0", design),
    "the comparison B_vs_A (B-A) cannot be tested with the formula ~ group + 0", fixed = TRUE)
  one <- data.frame(group = rep("A", 4))
  single <- "Differential abundance formula variable 'group' has a single level in the design; a model term needs at least two."
  expect_false(identical(omicsDaPlainGroupErrors(single, one, "group", contrasts), single))
})

library(testthat)

# A differential analysis recorded before batch, group and factor columns were read as labels replays with its numbers
# as they were (the column as a number), and says so; a new one records the label rule.

# The record, table and fixture functions of the TREAT moderation replay test.
.uxmr <- new.env(parent = environment())
for (.uxmr_call in parse(testthat::test_path("test-kit201-treat-moderation.R"))) {
  if (is.call(.uxmr_call) && identical(.uxmr_call[[1L]], as.name("<-"))) eval(.uxmr_call, .uxmr)
}

.uxmr_formula <- "~ 0 + group + batch"
.uxmr_as_read <- list(MultiScholaR.design_columns = "as_read")

.uxmr_lipid <- function(root, options) {
  object <- lipidDeclarationsObject()
  object@design_matrix$batch <- rep(c(1, 2, 10), length.out = nrow(object@design_matrix))
  for (assay in names(object@lipid_data)) {
    table <- object@lipid_data[[assay]]
    table <- table[!duplicated(table$LipidName), , drop = FALSE]
    table[object@design_matrix$Run] <- log2(table[object@design_matrix$Run])
    object@lipid_data[[assay]] <- table
  }
  fixture <- lipidDeclarationsOwner(root, object = object)
  owner <- fixture$owner
  .uxmr$kit201Quiet(withr::with_options(options, runLipidReferenceDaAnalysis(owner, getWorkflowStateReference(owner),
    list(formula_string = .uxmr_formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), fixture$workflow$contrasts_tbl)))
  store_root <- dirname(dirname(list.files(fixture$source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE,
    full.names = TRUE)[[1L]]))
  list(manager = owner, long_table = "da_lipids_long", paths = fixture$paths,
    preconditions = c("initial", "lipid_raw_data_s4"), source_dir = fixture$source_dir, store_root = store_root,
    inputs = c(lipid_assay_1 = file.path(fixture$source_dir, "import_sources", "LCMS_Neg_export.txt"),
      lipid_assay_2 = file.path(fixture$source_dir, "import_sources", "LCMS_Pos_export.txt"),
      design_file = file.path(fixture$source_dir, "design_matrix.tab")))
}

.uxmr_prot <- function(root, options) {
  fixture <- .uxmr$kit201Matrix()
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, basename(root), "LFQ"), WorkflowState$new(audit_enabled = FALSE))
  manager$.context$reference_states <- TRUE
  manager$setWorkflowType("LFQ")
  wide <- data.frame(Protein.Ids = rownames(fixture$x), fixture$x, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(wide) <- NULL
  design <- fixture$design
  rownames(design) <- NULL
  design$tech_rep_group <- design$Run
  design$batch <- rep(c(1, 2, 10), length.out = nrow(design))
  object <- ProteinQuantitativeData(protein_quant_table = wide, protein_id_column = "Protein.Ids",
    protein_id_table = data.frame(Protein.Ids = wide$Protein.Ids, stringsAsFactors = FALSE), design_matrix = design,
    sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
  setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x); 0 missing"))
  manager$saveState("protein_s4_initial", object, list(), "design")
  workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
  contrasts <- data.frame(contrasts = "B.vs.A", full_format = "B.vs.A=groupB-groupA", friendly_names = "B.vs.A",
    stringsAsFactors = FALSE)
  .uxmr$kit201Quiet(withr::with_options(options, withDIAStateScope(manager, function() {
    da_data <- new.env(parent = emptyenv())
    da_data$current_s4_object <- getDIAStateReference(manager)
    da_data$contrasts_available <- contrasts$contrasts
    workflow$contrasts_tbl <- contrasts
    runDIAReferenceDaAnalysis(list(formula_string = .uxmr_formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
      da_data, workflow, list(), contrasts = contrasts, publish = FALSE)
  })))
  list(manager = manager, long_table = "da_proteins_long", preconditions = c("initial", "protein_s4_initial"),
    inputs = character())
}

# The record of the session, replayed into a copy that holds only the preconditions; the messages the replay gave.
.uxmr_replay <- function(session, root) {
  json <- file.path(root, "analysis_record.json")
  writeWorkflowAnalysisRecord(session$manager, json)
  record <- jsonlite::read_json(json, simplifyVector = FALSE)
  origin <- .uxmr$kit201DaTables(session$manager, session$long_table)
  source_root <- session$source_dir %||% root
  store_root <- session$store_root %||% root
  copy <- withr::local_tempdir(.local_envir = parent.frame())
  stopifnot(system2("cp", c("-a", file.path(source_root, "."), copy)) == 0L)
  copy_root <- if (identical(store_root, root)) copy else file.path(copy, substring(store_root, nchar(source_root) + 2L))
  h <- new.env(parent = globalenv())
  sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
  api <- function(name) get(name, asNamespace("MultiScholaR"))
  prepared <- h$kitPrepareReplayProject(copy_root, session$preconditions, api)
  replayed <- NULL
  said <- character()
  utils::capture.output(withCallingHandlers(replayWorkflowAnalysisRecord(record, prepared, session$inputs,
    session$paths %||% list(), withr::local_tempdir(.local_envir = parent.frame()), on_step = function(step, manager) {
      if (identical(step$operation, record$analyses$differential_abundance$operation))
        replayed <<- .uxmr$kit201DaTables(manager, session$long_table)
    }), message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    }, warning = function(w) invokeRestart("muffleWarning")))
  list(record = record, origin = origin, replayed = replayed, said = paste(gsub("[[:space:]]+", " ", said), collapse = " "))
}

test_that("a DA recorded before the label rule replays its own numbers and says so; a new one records the rule", {
  skip_if_not(workflowOwnerCapable())
  expect_identical(workflowDaReplayRuleOptions(list())$MultiScholaR.design_columns, "as_read")
  expect_identical(workflowDaReplayRuleOptions(list(design_columns = "labels"))$MultiScholaR.design_columns, "labels")
  for (omic in c("proteomics", "lipidomics")) {
    make <- if (identical(omic, "proteomics")) .uxmr_prot else .uxmr_lipid
    root_old <- withr::local_tempdir()
    old <- make(root_old, .uxmr_as_read)
    withr::defer(closeDIAStateAdapter(old$manager))
    replay_old <- .uxmr_replay(old, root_old)
    expect_null(replay_old$record$analyses$differential_abundance$model$design_columns, label = paste(omic, "old record"))
    expect_identical(replay_old$replayed$tables, replay_old$origin$tables, label = paste(omic, "old replayed tables"))
    expect_match(replay_old$said, "replayed with the rule it was recorded under: the design column", fixed = TRUE,
      info = omic)

    root_new <- withr::local_tempdir()
    new <- make(root_new, list())
    withr::defer(closeDIAStateAdapter(new$manager))
    replay_new <- .uxmr_replay(new, root_new)
    expect_identical(unlist(replay_new$record$analyses$differential_abundance$model$design_columns), "labels",
      label = paste(omic, "new record"))
    expect_identical(replay_new$replayed$tables, replay_new$origin$tables, label = paste(omic, "new replayed tables"))
    expect_false(grepl("rule it was recorded under: the design column", replay_new$said, fixed = TRUE), info = omic)
    expect_false(isTRUE(all.equal(.uxmr$kit201PValues(replay_old$origin$tables), .uxmr$kit201PValues(replay_new$origin$tables))),
      label = paste(omic, "the two rules differ"))
  }
})

test_that("under the earlier rule the design is as read and an empty value stops nothing", {
  design <- data.frame(Run = c("S1", "S2"), group = c("A", "B"), batch = c(1, NA))
  expect_error(assertOmicsDaDesignValues(design, "~ 0 + group + batch", c("S1", "S2"), "Run"),
    class = "omics_da_design_values_missing")
  withr::with_options(.uxmr_as_read, {
    expect_identical(asOmicsDesignLabels(design), design)
    expect_true(assertOmicsDaDesignValues(design, "~ 0 + group + batch", c("S1", "S2"), "Run"))
    expect_identical(omicsDesignLabelsRecord(design, "~ 0 + group + batch"), list())
  })
  expect_identical(omicsDesignLabelsRecord(design, "~ 0 + group + batch"), list(design_columns = "labels"))
  expect_identical(omicsDesignLabelsRecord(design, "~ 0 + group"), list())
})

test_that("an analysis recorded before comparisons were refused replays testing it, and says so", {
  design <- data.frame(group = rep(c("KO", "WT"), each = 4L), batch = rep(c(1, 2), each = 4L))
  expect_identical(workflowDaReplayRuleOptions(list())$MultiScholaR.estimability_rule, "tested")
  expect_identical(workflowDaReplayRuleOptions(list(estimability = "refused"))$MultiScholaR.estimability_rule, "refused")
  split <- function() daSplitEstimableDesign(design, "~ 0 + group + batch", "KO_vs_WT=groupKO-groupWT")
  expect_length(split()$contrasts, 0L)
  expect_message(old <- withr::with_options(list(MultiScholaR.estimability_rule = "tested"), split()),
    "replayed with the rule it was recorded under", fixed = TRUE)
  expect_identical(old$contrasts, "KO_vs_WT=groupKO-groupWT")
  expect_identical(old$not_estimable, list())
})

test_that("replicate numbers are under the same label rule: recorded when used, numbers again on replay", {
  design <- data.frame(group = rep(c("KO", "WT"), each = 3L), replicates = rep(1:3, 2L))
  expect_identical(omicsDesignLabelsRecord(design, "~ 0 + group + replicates"), list(design_columns = "labels"))
  expect_true(is.numeric(withr::with_options(.uxmr_as_read, asOmicsDesignLabels(design))$replicates))
  expect_true(is.character(asOmicsDesignLabels(design)$replicates))
})

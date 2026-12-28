# Replay from the record, and what the record keeps of the model. Setup: helper-integration-record.R.

test_that("KIT-142: reopened and replayed from its record, the same model; refusals and warnings in plain words", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    root <- dirname(manager$.context$store$directory)
    # KIT-148: the recorded model as held outside its store (the weights read from it before it is closed).
    recorded <- integrationModelComparable(manager, withWorkflowStateScope(manager, function()
        hydrateSavedWorkflowEntity(manager$.context$store, manager$.context$snapshot$exports$integration_mofa_model$reference)$value))
    closeWorkflowStateOwner(manager)
    t <- integrationRecordTexts()
    scratch <- file.path(project$root, "replay")
    replay <- suppressWarnings(replayIntegrationProject(root, scratch, trainer = intRecTrainer(), current_versions = intRecVersions))
    expect_true(replay$comparison$equal)
    expect_true(replay$comparison$identical)
    expect_identical(replay$comparison$largest_relative, 0)
    expect_identical(replay$replayed$factors, recorded$factors)
    expect_identical(replay$parameters$sample_match, replay$record$analyses$integration_mofa_model$integration$matching$sample_match_sha256)
    expect_true(all(replay$versions$same))
    recorded_results <- replay$record$analyses$integration_mofa_model$integration$results
    expect_identical(replay$results$association$r2_percent, recorded_results$association$r2_percent)
    expect_identical(replay$results$parameters, integrationResolveResultsParameters(list(), replay$results$factors))
    # From the record read back from JSON, the same.
    json <- file.path(project$root, "record.json")
    jsonlite::write_json(replay$record, json, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
    from_json <- suppressWarnings(replayIntegrationRecord(jsonlite::read_json(json, simplifyVector = FALSE), scratch,
        recorded = recorded, trainer = intRecTrainer(), current_versions = intRecVersions))
    expect_identical(from_json$comparison$largest_relative, 0)
    # KIT-349 (F2, VAL-864): a record without `support_check` (saved before the check) replays not assessed, with a note.
    counting <- function() {
        env <- new.env()
        env$calls <- 0L
        env$trainer <- function(views, options) {
            env$calls <- env$calls + 1L
            intRecTrainer()(views, options)
        }
        env
    }
    with_check <- counting()
    current <- suppressWarnings(replayIntegrationRecord(replay$record, scratch, trainer = with_check$trainer, current_versions = intRecVersions))
    expect_identical(current$parameters$support_check, TRUE)
    expect_false(t[["replay_support_check_not_recorded"]] %in% current$notes)
    old <- replay$record
    old$analyses$integration_mofa_model$parameters <- Filter(\(parameter) !identical(parameter$name, "support_check"),
        old$analyses$integration_mofa_model$parameters)
    without_check <- counting()
    legacy <- suppressWarnings(replayIntegrationRecord(old, scratch, trainer = without_check$trainer, current_versions = intRecVersions))
    expect_identical(legacy$parameters$support_check, FALSE)
    expect_true(t[["replay_support_check_not_recorded"]] %in% legacy$notes)
    expect_lt(without_check$calls, with_check$calls)
    # Other software versions: a warning in words, the comparison kept.
    expect_warning(other <- replayIntegrationRecord(replay$record, scratch, recorded = recorded, trainer = intRecTrainer(),
        current_versions = utils::modifyList(intRecVersions, list(MOFA2 = "1.0.0"))), class = "integration_replay_versions_differ")
    expect_identical(other$versions$same, c(FALSE, TRUE, TRUE, TRUE))
    expect_true(other$comparison$equal)
    # MOFA2 absent: refused before anything is trained.
    absent <- tryCatch(replayIntegrationRecord(replay$record, scratch, probe = function() list(available = FALSE, reason = "none")),
        error = function(error) error)
    expect_s3_class(absent, "integration_mofa_unavailable")
    expect_identical(conditionMessage(absent), t[["replay_mofa_unavailable"]])
    # An input not where it was: refused, and accepted at its new place.
    moved <- file.path(project$root, "moved", "proteomics")
    dir.create(moved, recursive = TRUE)
    file.copy(list.files(file.path(journey$paths$integration_dir, "proteomics"), full.names = TRUE), moved)
    unlink(file.path(journey$paths$integration_dir, "proteomics"), recursive = TRUE)
    missing <- tryCatch(replayIntegrationRecord(replay$record, scratch, trainer = intRecTrainer()), error = function(error) error)
    expect_s3_class(missing, "integration_replay_input_missing")
    expect_match(conditionMessage(missing), "The saved data of proteomics is no longer at", fixed = TRUE)
    found <- suppressWarnings(replayIntegrationRecord(replay$record, scratch, recorded = recorded, trainer = intRecTrainer(),
        manifests = c(proteomics = file.path(moved, "integration_input.json"))))
    expect_identical(found$comparison$largest_relative, 0)
    # An input changed since the record (its samples renamed once more): refused.
    intRecRewrite(file.path(journey$paths$integration_dir, "transcriptomics"), rename = TRUE)
    changed <- tryCatch(replayIntegrationRecord(replay$record, scratch, trainer = intRecTrainer(),
        manifests = c(proteomics = file.path(moved, "integration_input.json"))), error = function(error) error)
    expect_s3_class(changed, "integration_replay_input_changed")
    expect_identical(conditionMessage(changed), sprintf(t[["replay_input_changed"]], "transcriptomics"))
    expect_identical(integrationRefusalText(changed)$sentence, conditionMessage(changed))
    # A record without an integration model.
    expect_error(replayIntegrationRecord(list(analyses = list()), scratch), class = "integration_replay_no_model")
})

test_that("KIT-413 (R2-02): the record holds the model's own batch-share limit and largest left-out share; an older model gives null", {
    project <- intRecProject()
    journey <- intRecJourney(project)
    manager <- journey$manager
    model <- withWorkflowStateScope(manager, function()
        hydrateSavedWorkflowEntity(manager$.context$store, manager$.context$snapshot$exports$integration_mofa_model$reference)$value)
    record <- buildWorkflowAnalysisRecord(manager)
    support <- record$analyses$integration_mofa_model$integration$model$support
    expect_identical(integrationRecordScalar(support$max_batch_share), model$support$rule$max_batch_share)
    expect_identical(integrationRecordScalar(support$left_out_max), model$support$left_out_max)
    expect_gt(model$support$left_out_max, 0)
    # A record of a model trained before the two values were stored: they are absent (as the replay test deletes support_check),
    # and the tables and the Methods text read exactly as before.
    old <- record
    for (key in c("max_batch_share", "left_out_max")) old$analyses$integration_mofa_model$integration$model$support[[key]] <- NULL
    expect_null(old$analyses$integration_mofa_model$integration$model$support$left_out_max)
    expect_identical(integrationRecordTables(old), integrationRecordTables(record))
    expect_identical(integrationMethodsText(old), integrationMethodsText(record))
    closeWorkflowStateOwner(manager)
})

test_that("KIT-349 (F3, VAL-864): trained with the support check off, the record, the Methods and a replay all say not assessed", {
    project <- intRecProject()
    journey <- intRecJourney(project, model_inputs = list(param_support_check = FALSE))
    manager <- journey$manager
    root <- dirname(manager$.context$store$directory)
    record <- buildWorkflowAnalysisRecord(manager)
    support <- record$analyses$integration_mofa_model$integration$model$support
    expect_identical(as.logical(integrationRecordScalar(support$enabled)), FALSE)
    expect_identical(integrationRecordParameter(record$analyses$integration_mofa_model$parameters, "support_check"), FALSE)
    t <- integrationRecordTexts()
    expect_true(grepl("not assessed (turned off by the user)", integrationMethodsText(record), fixed = TRUE))
    closeWorkflowStateOwner(manager)
    replay <- suppressWarnings(replayIntegrationProject(root, file.path(project$root, "replay"), trainer = intRecTrainer(),
        current_versions = intRecVersions))
    expect_identical(replay$parameters$support_check, FALSE)
    expect_false(t[["replay_support_check_not_recorded"]] %in% replay$notes)
    expect_identical(as.logical(integrationRecordScalar(
        replay$record$analyses$integration_mofa_model$integration$model$support$enabled)), FALSE)
})

test_that("KIT-142: the comparison tells a different model apart", {
    # KIT-148: models as the comparison holds them (`integrationModelComparable`: the weights as one table).
    a <- list(factors = data.frame(biological_sample = "x", Factor1 = 1, Factor2 = 2, stringsAsFactors = FALSE),
        weights = data.frame(view = "v", feature_id = "f", Factor1 = 0.5, Factor2 = -0.5, stringsAsFactors = FALSE),
        variance_explained = data.frame(factor = c("Factor1", "Factor2"), view = "v", r2_percent = 1, stringsAsFactors = FALSE),
        variance_total = data.frame(view = "v", r2_percent = 2, stringsAsFactors = FALSE),
        samples = data.frame(biological_sample = "x", stringsAsFactors = FALSE), view_summary = data.frame(view = "v"))
    b <- a
    b$factors$Factor1 <- 1 + 1e-9
    near <- integrationCompareModels(a, b)
    expect_true(near$equal)
    expect_false(near$identical)
    expect_equal(near$largest_relative, 1e-9 / 2, tolerance = 1e-6)
    b$factors$Factor1 <- 1.5
    expect_false(integrationCompareModels(a, b)$equal)
    b <- a
    b$factors$biological_sample <- "y"
    expect_identical(integrationCompareModels(a, b)$largest_relative, Inf)
})

# KIT-239 (INT-28): the report's "Limitations" section, after the Methods draft, read from the record. Every sentence is
# read from the wording tables at test time (a computed one built with sprintf() from its entry and the record's counts);
# on a tree without the entries or the helpers these tests fail at their first assertion.

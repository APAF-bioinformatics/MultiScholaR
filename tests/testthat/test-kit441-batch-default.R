# KIT-441 (VAL-1003): the two batch options are offered whenever the design declares a batch (no test-features switch), and a
# multi-plex TMT design opens on the batch in the model. Labels: GUARD = passes on the base too (a regression guard);
# every other test fails on the base. User texts are DRAFT wording for the owner.

kit441Batch <- c("batch_in_model", "groups_all_features_batch")

kit441Declaration <- function(kind = c("estimable", "aliased", "too_few_df", "narrow", "single")) {
  kind <- match.arg(kind)
  design <- switch(kind,
    estimable = data.frame(group = rep(c("A", "B"), each = 6), batch = rep(c("b1", "b2", "b3"), 4)),
    aliased = data.frame(group = rep(c("A", "B", "C"), each = 2), batch = rep(c("b1", "b2"), c(4, 2))),
    too_few_df = data.frame(group = c("A", "A", "B", "B"), batch = c("b1", "b2", "b1", "b3")),
    narrow = data.frame(group = c("A", "A", "B", "B"), batch = c("b1", "b2", "b1", "b2")),
    single = data.frame(group = rep(c("A", "B"), each = 3), batch = "plex1"))
  omicBatchDeclaration(design, "group")
}

kit441Ids <- function(table) vapply(table$options, `[[`, character(1), "id")
kit441Option <- function(table, id) Find(\(option) identical(option$id, id), table$options)

# The tables as the panel shows them (the config's), by name.
kit441Tables <- function() {
  c(unlist(lapply(c("proteomics", "transcriptomics"), \(omic) omicGuiConfig(omic)$norm$ruv_design$tables), recursive = FALSE),
    stats::setNames(lapply(c("lipidomics", "metabolomics"), \(omic) omicGuiConfig(omic)$norm$ruv_design$tables$features),
      c("lipidomics", "metabolomics")))
}

test_that("T1 with the option unset, a declared estimable batch offers both batch options in every table; none declared or an aliased one: absent or closed", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  tables <- kit441Tables()
  expect_gte(length(tables), 6L)
  for (name in names(tables)) {
    table <- tables[[name]]
    open <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit441Declaration("estimable"))
    expect_true(all(kit441Batch %in% kit441Ids(open)), info = name)
    for (id in kit441Batch) expect_null(kit441Option(open, id)$unavailable_now, info = paste(name, id))
    for (kind in c("single")) {
      expect_false(any(kit441Batch %in% kit441Ids(omicNormRuvMarkTable(table, technical = FALSE, batch = kit441Declaration(kind)))),
        info = paste(name, kind))
    }
    expect_false(any(kit441Batch %in% kit441Ids(omicNormRuvMarkTable(table, technical = FALSE, batch = NULL))), info = name)
    closed <- omicNormRuvMarkTable(table, technical = FALSE, batch = kit441Declaration("aliased"))
    for (id in kit441Batch) expect_match(kit441Option(closed, id)$unavailable_now, "cannot be separated", fixed = TRUE, info = paste(name, id))
    # the legacy setting (panel off) still offers nothing
    withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE),
      expect_false(any(kit441Batch %in% kit441Ids(omicNormRuvMarkTable(table, technical = FALSE, batch = kit441Declaration("estimable")))),
        info = name))
  }
})

test_that("T1 the head reader returns the declaration with the option unset, and NULL without a state adapter or with the panel off", {
  design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), treatment = rep(c("A", "B"), each = 6), batch = rep(c("p1", "p2", "p3"), 4))
  adapter <- structure(new.env(), class = "DIAStateAdapter")
  for (group in c("treatment", "group")) {
    names(design)[2L] <- group
    local({
      testthat::local_mocked_bindings(
        withWorkflowStateScope = function(manager, operation) operation(),
        getWorkflowStateReference = function(manager, state_name = NULL) "reference",
        readWorkflowStateMetadata = function(manager, reference = NULL) list(data = list(
          components = list(design_matrix = "design"), slots = list(group_id = group))),
        materializeWorkflowTable = function(context, reference, ...) design, .package = "MultiScholaR")
      withr::local_options(MultiScholaR.ruv_design_panel = NULL)
      declared <- omicNormRuvHeadBatchDeclaration(adapter)
      expect_identical(declared[c("declared", "class", "n_levels")], list(declared = TRUE, class = "estimable", n_levels = 3L), info = group)
      expect_null(withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE), omicNormRuvHeadBatchDeclaration(adapter)))
    })
  }
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  expect_null(omicNormRuvHeadBatchDeclaration(new.env()))
  expect_null(omicNormRuvHeadBatchDeclaration(NULL))
})

test_that("T2 multi-plex TMT: the TMT table opens on the batch in the model; the precedence is supplied list, batch, technical replicates, default", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  expect_identical(omicGuiConfig("proteomics")$norm$ruv_design$route_tables, c(DIA_LIMPA = "dia_limpa", TMT = "tmt"))
  tmt <- omicGuiConfig("proteomics")$norm$ruv_design$tables$tmt
  estimable <- kit441Declaration("estimable")
  expect_identical(omicNormRuvMarkTable(tmt, technical = FALSE, batch = estimable)$selected, "batch_in_model")
  # the batch precedes the technical-replicate default (tmt_tech: units nested in plexes, three injections per mixture)
  expect_identical(omicNormRuvMarkTable(tmt, technical = TRUE, batch = estimable)$selected, "batch_in_model")
  # a supplied control list closes the batch option and selects the list's design
  expect_identical(omicNormRuvMarkTable(tmt, technical = FALSE, batch = estimable, controls = TRUE)$selected, "supplied_controls")
  expect_identical(omicNormRuvMarkTable(tmt, technical = TRUE, batch = estimable, controls = TRUE)$selected, "supplied_controls")
  # GUARD: a single plex, an aliased or too-few-df batch, no declared batch: today's default
  for (kind in c("single", "aliased", "too_few_df")) {
    for (technical in c(FALSE, TRUE)) {
      expect_identical(omicNormRuvMarkTable(tmt, technical = technical, batch = kit441Declaration(kind))$selected, "none", info = kind)
    }
  }
  expect_identical(omicNormRuvMarkTable(tmt, technical = FALSE, batch = NULL)$selected, "none")
  expect_identical(omicNormRuvMarkTable(tmt, technical = TRUE, batch = NULL)$selected, "none")
  # the route's table is the TMT one, only for the TMT workflow type
  design <- omicGuiConfig("proteomics")$norm$ruv_design
  expect_identical(omicNormRuvTableName(design, list2env(list(workflow_type = "TMT"))), "tmt")
  for (type in c("LFQ", "DIA")) expect_identical(omicNormRuvTableName(design, list2env(list(workflow_type = type))), "classic")
  expect_identical(omicNormRuvTableName(design, list2env(list(workflow_type = "DIA_LIMPA"))), "dia_limpa")
})

test_that("T3 GUARD: every other table keeps its default with a declared batch (limpa, LFQ and DIA with IQ, transcriptomics, lipidomics, metabolomics)", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  expected <- c(classic = "none", dia_limpa = "groups_all_features", genes = "none", lipidomics = "none", metabolomics = "none")
  tables <- kit441Tables()
  names(tables) <- sub("^(proteomics|transcriptomics)\\.", "", names(tables))
  for (name in names(expected)) {
    expect_identical(omicNormRuvMarkTable(tables[[name]], technical = FALSE, batch = kit441Declaration("estimable"))$selected,
      expected[[name]], info = name)
  }
  expect_identical(omicNormRuvMarkTable(tables$dia_limpa, technical = TRUE, batch = kit441Declaration("estimable"))$selected,
    "technical_replicates")
})

test_that("T4 the note of the batch default is its own sentence; the none row does not say that the app starts there", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  tmt <- omicGuiConfig("proteomics")$norm$ruv_design$tables$tmt
  marked <- omicNormRuvMarkTable(tmt, technical = FALSE, batch = kit441Declaration("estimable"))
  expect_match(marked$texts[["default_batch_in_model"]], "includes it in the statistical model by default", fixed = TRUE)
  expect_false(grepl("By default no RUV is applied", marked$texts[["default_batch_in_model"]], fixed = TRUE))
  expect_false(grepl("This is where the app starts", kit441Option(marked, "none")$note, fixed = TRUE))
  # GUARD: with no batch the TMT table starts on none and says so
  plain <- omicNormRuvMarkTable(tmt, technical = FALSE, batch = NULL)
  expect_match(kit441Option(plain, "none")$note, "This is where the app starts.", fixed = TRUE)
})

test_that("T4 the batch rows are measured, with no figure or simulation word in the note; the owner's 'Not advised' notes stand where the figures were poor", {
  tables <- kit441Tables()
  for (name in names(tables)) {
    for (id in kit441Batch) {
      option <- kit441Option(tables[[name]], id)
      expect_identical(option$status, as.character("measured"), info = paste(name, id))
      expect_true(all(c("fdp", "fdp_where", "power") %in% names(option)), info = paste(name, id))
      expect_false(grepl("false discover|simulat|power|%|[0-9]", option$note, ignore.case = TRUE), info = paste(name, id))
      expect_match(option$source, "scored-means.tsv", fixed = TRUE, info = paste(name, id))
    }
  }
  expect_match(kit441Option(tables$proteomics.dia_limpa, "batch_in_model")$note, "^Not advised for DIA with limpa", info = "limpa")
  expect_false(grepl("^Not advised", kit441Option(tables$proteomics.dia_limpa, "groups_all_features_batch")$note))
  for (name in c("lipidomics", "metabolomics")) for (id in kit441Batch) {
    expect_match(kit441Option(tables[[name]], id)$note, "^Not advised for", info = paste(name, id))
  }
  for (name in c("proteomics.classic", "proteomics.tmt", "transcriptomics.genes")) for (id in kit441Batch) {
    expect_false(grepl("^Not advised", kit441Option(tables[[name]], id)$note), info = paste(name, id))
  }
})

test_that("T5b a run on the default of a multi-plex TMT design records the batch design and the batch column", {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL)
  tmt <- omicGuiConfig("proteomics")$norm$ruv_design$tables$tmt
  default <- omicNormRuvMarkTable(tmt, technical = FALSE, batch = kit441Declaration("estimable"))$selected
  choice <- omicNormRuvDesignChoice(list(ruv_design = default), tmt, "proteomics")
  expect_identical(choice$ruv_design, "batch_in_model")
  expect_identical(choice$ruv_batch_column, "batch")
})

kit441Tmt <- function(env = parent.frame()) {
  withr::local_options(MultiScholaR.ruv_design_panel = NULL, .local_envir = env)
  updates <- new.env()
  updates$list <- list()
  testthat::local_mocked_bindings(updateRadioButtons = function(session, inputId, label = NULL, choices = NULL,
      selected = NULL, inline = FALSE, choiceNames = NULL, choiceValues = NULL) {
    updates$list[[length(updates$list) + 1L]] <- list(id = inputId, selected = selected)
  }, showNotification = function(ui, ...) NULL, .package = "shiny", .env = env)
  head <- new.env()
  head$batch <- NULL
  head$technical <- FALSE
  testthat::local_mocked_bindings(omicNormRuvHeadTechnicalReplicates = function(manager) head$technical,
    omicNormRuvHeadBatchDeclaration = function(manager) head$batch, .package = "MultiScholaR", .env = env)
  list(updates = updates, head = head)
}

test_that("T6 TMT state changes: the default opens on the batch; a change that keeps the selection keeps the user's choice; a re-saved declaration re-applies the default", {
  context <- kit441Tmt()
  updates <- context$updates
  head <- context$head
  bus <- shiny::reactiveValues(state_manager = list2env(list(workflow_type = "TMT")), design_matrix = NULL, config_list = list(),
    tab_status = list(normalization = "pending"), state_update_trigger = NULL)
  last <- function() updates$list[[length(updates$list)]]$selected
  suppressWarnings(suppressMessages(shiny::testServer(mod_omic_norm_server, args = list(id = "norm", workflow_data = bus,
    experiment_paths = list(), omic_type = "proteomics", experiment_label = "kit441",
    config = omicGuiConfig("proteomics")$norm), {
    session$flushReact()
    # (a) a multi-plex TMT head opens on the batch in the model, and says so
    head$batch <- kit441Declaration("estimable")
    bus$state_update_trigger <- 1
    session$flushReact()
    expect_identical(last(), "batch_in_model")
    note <- as.character(output$ruv_default_note$html)
    expect_match(note, "includes it in the statistical model by default", fixed = TRUE)
    expect_false(grepl("By default no RUV is applied", note, fixed = TRUE))
    # (b) the same name, closed reasons and selected (the combined option closes): the user's choice is kept
    session$setInputs(ruv_design = "first_pass_nulls")
    head$batch <- kit441Declaration("narrow")
    bus$state_update_trigger <- 2
    session$flushReact()
    expect_identical(last(), "first_pass_nulls")
    # (c) a re-saved design whose batch cannot be estimated closes the option: the default is re-applied (none)
    head$batch <- kit441Declaration("aliased")
    bus$state_update_trigger <- 3
    session$flushReact()
    expect_identical(last(), "none")
    # and a re-saved estimable declaration opens on the batch again
    head$batch <- kit441Declaration("estimable")
    bus$state_update_trigger <- 4
    session$flushReact()
    expect_identical(last(), "batch_in_model")
  })))
})

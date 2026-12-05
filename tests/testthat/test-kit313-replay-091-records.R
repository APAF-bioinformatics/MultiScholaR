# KIT-313 T6b (merged head: KIT-312 and KIT-315 included): a record made before this change (no first-pass marker, the earlier rule
# for the first-pass design and for a supplied list) replays bit-identical and is not refused, also when the joint check's value
# exceeds a bound planted in a test limits table. Lipidomics and metabolomics, through the save, reopen and replay journey of
# test-kit224-ruv-feature-levels.R (copied). Transcriptomics and proteomics replay journeys are not built here (stated in
# tickets/kit/KIT-313.md's outcome record).

kit313rQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

kit313rObject <- function(omic, seed = 313L) {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    p <- 60L
    tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        effect <- c(rep(1, 6L), rep(-1, 6L), rep(0, p - 12L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
        tibble::add_column(table, name = rownames(y), .after = 1L)
    })
    if (identical(omic, "lipidomics")) {
        methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name",
            design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    } else {
        methods::new("MetaboliteAssayData", metabolite_data = tables, metabolite_id_column = "database_identifier",
            annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
    }
}

kit313rReplay <- function(owner, source_dir, preconditions, paths, env = parent.frame()) {
    json <- file.path(withr::local_tempdir(.local_envir = env), "analysis_record.json")
    writeWorkflowAnalysisRecord(owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    harness <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), harness)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    copy <- withr::local_tempdir(.local_envir = env)
    stopifnot(system2("cp", c("-a", file.path(source_dir, "."), copy)) == 0L)
    store_root <- dirname(dirname(list.files(source_dir, "^store[.]json$", recursive = TRUE, all.files = TRUE, full.names = TRUE)[[1L]]))
    copy_root <- file.path(copy, substring(store_root, nchar(source_dir) + 2L))
    prepared <- harness$kitPrepareReplayProject(copy_root, preconditions, api)
    files <- list.files(source_dir, recursive = TRUE, full.names = TRUE)
    inputs <- Filter(function(input) is.character(input$basename) && any(basename(files) == input$basename), record$inputs)
    inputs <- stats::setNames(vapply(inputs, function(input) files[basename(files) == input$basename][[1L]], ""),
        vapply(inputs, function(input) input$role, ""))
    replay <- kit313rQuiet(harness$kitReplayJourney(record, prepared, store_root, inputs, paths, withr::local_tempdir(.local_envir = env), api))
    list(record = record, replay = replay)
}

kit313rLimits <- function(omic, samples_per_group, groups, k, warn_above, refuse_above) {
    data.frame(omic = omic, estimator = "RUV-III", samples_per_group = samples_per_group, groups = groups, k = k, warn_above = warn_above,
        refuse_above = refuse_above, basis = "simulator", setting_run = "test", acceptance_run = "test", warn_acceptance_outcome = "accepted",
        refuse_acceptance_outcome = "accepted", stringsAsFactors = FALSE)
}

kit313rParameters <- function(design) {
    base <- list(ruv_design = design, ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL)
    if (identical(design, "supplied_controls")) base$ruv_control_ids <- c(sprintf("pos_f%03d", 1:20), sprintf("neg_f%03d", 1:20))
    base
}

# The earlier rules of 0.9.1: the first-pass rule and, for a supplied list, KIT-312's (tested, not removed).
kit313rEarlier <- list(MultiScholaR.ruv_first_pass_controls = "drop_top_25", MultiScholaR.ruv_supplied_controls = "tested")

for (omic in c("lipidomics", "metabolomics")) {
    for (design in c("first_pass_nulls", "supplied_controls")) {
        test_that(paste("(T6b)", omic, design, "a record made at the earlier rules replays bit-identical and is not refused, also past a planted bound"), {
            skip_if_not_installed("ruv")
            binding <- omicsDeclarationBindings()[[omic]]
            object <- kit313rObject(omic)
            root <- withr::local_tempdir()
            fixture <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(root, object = object) else
                metabDeclarationsOwner(root, object = object)
            withr::defer(closeDIAStateAdapter(fixture$owner))
            withr::with_options(kit313rEarlier, kit313rQuiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, kit313rParameters(design),
                fixture$workflow$config_list)))
            preconditions <- unlist(fixture$owner$.context$snapshot$state_history)[1:2]
            # a bound that the current rule would refuse at (every design is inside this stratum), planted AFTER the record was made:
            # the limits table changes after records exist, and such a record must replay identically and never be refused
            planted <- kit313rLimits(omic, 3L, 2L, 1L, 0, 0)
            local_mocked_bindings(ruvDesignCorrelationLimits = function() planted, .package = "MultiScholaR")
            saved <- kit313rReplay(fixture$owner, fixture$source_dir, preconditions, fixture$paths)
            expect_identical(saved$replay$states, unlist(fixture$owner$.context$snapshot$state_history))
            expect_identical(as.character(saved$replay$mismatches), character())
            # the record carries no first-pass marker (it was made at the earlier rule)
            step <- Filter(function(step) identical(step$operation, paste0(binding$prefix, "_ruv")), saved$record$steps)[[1L]]
            expect_length(Filter(function(p) identical(p$name, "ruv_first_pass_controls"), step$parameters), 0L)
            # KIT-313 (decision of 2026-12-05): the earlier rule runs no check and records none of its fields, nor the share and floor
            expect_identical(grep("^ruv_design_correlation|^ruv_design_se_inflation|^ruv_first_pass_control", names(step$outcomes), value = TRUE),
                character())
            # non-vacuity: a first-pass run at the current rules does refuse at that bound
            if (identical(design, "first_pass_nulls")) {
                current_root <- withr::local_tempdir()
                current <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(current_root, object = object) else
                    metabDeclarationsOwner(current_root, object = object)
                withr::defer(closeDIAStateAdapter(current$owner))
                expect_error(kit313rQuiet(runWorkflowOmicsReferenceRuv(binding, current$owner, kit313rParameters(design),
                    current$workflow$config_list)), "follow your groups")
            }
        })
    }
}

# KIT-313 (decision of 2026-12-05): a step run at the current rule records the check's bounds; its replay uses the recorded bounds
# and never reads the live limits table, so a table that changes after the record gives the same states and no refusal.
for (omic in c("lipidomics", "metabolomics")) {
    test_that(paste("(T3, T6b)", omic, "first_pass_nulls: a record made under limits table A replays identically under table B, which would refuse"), {
        skip_if_not_installed("ruv")
        binding <- omicsDeclarationBindings()[[omic]]
        object <- kit313rObject(omic)
        fixture <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(withr::local_tempdir(), object = object) else
            metabDeclarationsOwner(withr::local_tempdir(), object = object)
        withr::defer(closeDIAStateAdapter(fixture$owner))
        table_a <- kit313rLimits(omic, 3L, 2L, 1L, 1, 1)
        table_b <- kit313rLimits(omic, 3L, 2L, 1L, 0, 0)
        live <- table_a
        local_mocked_bindings(ruvDesignCorrelationLimits = function() live, .package = "MultiScholaR")
        kit313rQuiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, kit313rParameters("first_pass_nulls"), fixture$workflow$config_list))
        preconditions <- unlist(fixture$owner$.context$snapshot$state_history)[1:2]
        live <- table_b
        saved <- kit313rReplay(fixture$owner, fixture$source_dir, preconditions, fixture$paths)
        step <- Filter(function(step) identical(step$operation, paste0(binding$prefix, "_ruv")), saved$record$steps)[[1L]]
        expect_true(length(grep("^ruv_design_correlation", names(step$outcomes))) > 0L)
        expect_identical(saved$replay$states, unlist(fixture$owner$.context$snapshot$state_history))
        expect_identical(as.character(saved$replay$mismatches), character())
        # non-vacuity: a fresh run under table B refuses
        other <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(withr::local_tempdir(), object = object) else
            metabDeclarationsOwner(withr::local_tempdir(), object = object)
        withr::defer(closeDIAStateAdapter(other$owner))
        expect_error(kit313rQuiet(runWorkflowOmicsReferenceRuv(binding, other$owner, kit313rParameters("first_pass_nulls"),
            other$workflow$config_list)), "follow your groups")
    })
}

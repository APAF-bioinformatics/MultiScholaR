# Owner decision, 29 Dec 2026 (S-19): a group left with one sample is warned about and named where the sample is removed;
# the analysis refuses only the comparisons that use it and runs the others. All omics.

one_group_design <- function(groups = c("A", "A", "B", "B", "C"), units = NULL) {
    design <- data.frame(Run = paste0("s", seq_along(groups)), group = groups)
    if (!is.null(units)) design$tech_rep_group <- units
    design
}

test_that("only the comparisons that use a group of one sample are left out, with the reason", {
    contrasts <- c("AvsB=groupA-groupB", "AvsC=groupA-groupC", "BvsC=groupB-groupC")
    split <- daSplitEstimableDesign(one_group_design(), "~ 0 + group", contrasts)
    expect_identical(split$contrasts, contrasts[1L])
    expect_identical(vapply(split$not_estimable, `[[`, "", "comparison"), c("AvsC", "BvsC"))
    for (item in split$not_estimable) expect_match(item$reason, "group C has one biological sample", fixed = TRUE)
})

test_that("two technical runs of one biological sample are one sample", {
    design <- one_group_design(c("A", "A", "B", "B", "C", "C"), c("a1", "a2", "b1", "b2", "c1", "c1"))
    split <- daSplitEstimableDesign(design, "~ 0 + group", c("AvsB=groupA-groupB", "AvsC=groupA-groupC"))
    expect_identical(split$contrasts, "AvsB=groupA-groupB")
    expect_identical(vapply(split$not_estimable, `[[`, "", "comparison"), "AvsC")
})

test_that("RNA: a design with one group of one sample can be saved while another group has two", {
    design <- data.frame(Run = paste0("s", 1:5), group = c("A", "A", "B", "B", "C"), replicates = c(1, 2, 1, 2, 1))
    check <- trxDesignCheck(list(design_matrix = design, group_levels = c("A", "B", "C")),
        list(sample_columns = design$Run))
    expect_true(check$valid)
    # with no group of two there is nothing to estimate the variation from: still refused
    each <- design[c(1L, 3L, 5L), ]
    expect_false(trxDesignCheck(list(design_matrix = each, group_levels = c("A", "B", "C")),
        list(sample_columns = each$Run))$valid)
})

test_that("RNA: the sample quality check may leave a group with one sample", {
    skip_if_not(workflowOwnerCapable())
    object <- trxDeclarationsOwner(withr::local_tempdir(), module_ci_trx_corpus())$object
    design <- object@design_matrix
    members <- design$Run[design$group == names(which.max(table(design$group)))]
    removed <- omicsSampleRemovalApply(transcriptomicsDeclarationBinding, object, members[-1L])
    expect_false(any(members[-1L] %in% removed@design_matrix$Run))
})

test_that("removing samples on the Design page names the group that is left with one sample", {
    state <- list(design_matrix = shiny::reactiveVal(one_group_design(c("A", "A", "B", "B"))),
        removed_samples = shiny::reactiveVal(character()))
    said <- new.env(parent = emptyenv())
    said$text <- character()
    shiny::testServer(function(input, output, session) {
        session$sendNotification <- function(type, message) if (identical(type, "show")) {
            said$text <- c(said$text, paste(as.character(message$html), collapse = ""))
        }
        registerOmicsDesignEdits(input, session, state, list())
    }, {
        session$setInputs(samples_to_remove = "s4", remove_samples = 1L)
    })
    expect_match(paste(said$text, collapse = " "), "Group B now has one biological sample", fixed = TRUE)
})

test_that("a design without any replication keeps what the analysis does for it", {
    contrasts <- "AvsB=groupA-groupB"
    split <- daSplitEstimableDesign(one_group_design(c("A", "B", "C")), "~ 0 + group", contrasts)
    expect_identical(split$contrasts, contrasts)
})

test_that("a model with an intercept: a group's own coefficient uses the reference group", {
    design <- one_group_design(c("A", "B", "B", "C", "C"))
    split <- daSplitEstimableDesign(design, "~ group", c("BvsA=groupB", "BvsC=groupB-groupC"))
    expect_identical(split$contrasts, "BvsC=groupB-groupC")
    expect_match(split$not_estimable[[1L]]$reason, "group A has one biological sample", fixed = TRUE)
})

test_that("an analysis recorded before the rule replays as it was run", {
    options <- workflowDaReplayRuleOptions(list(estimability = "refused"))
    expect_identical(options$MultiScholaR.one_sample_group_rule, "tested")
    contrasts <- "AvsC=groupA-groupC"
    split <- withr::with_options(options, suppressMessages(
        daSplitEstimableDesign(one_group_design(), "~ 0 + group", contrasts)))
    expect_identical(split$contrasts, contrasts)
    expect_identical(workflowDaReplayRuleOptions(list(one_sample_group = "refused"))$MultiScholaR.one_sample_group_rule,
        "refused")
})

test_that("proteomics without a saved comparison: the list and the status say so, not that Run can be pressed", {
    bus <- shiny::reactiveValues(contrasts_tbl = NULL, state_update_trigger = 0, design_matrix = one_group_design())
    tab <- shiny::reactiveValues(contrasts_available = NULL, current_s4_object = list(), analysis_complete = FALSE)
    shiny::testServer(function(input, output, session) {
        registerOmicDaPluginTextOutputs(output, tab, omicGuiConfig("proteomics")$da, bus)
    }, {
        sentence <- "No comparison is saved. Go to Design"
        expect_match(output$contrasts_display, sentence, fixed = TRUE)
        expect_match(output$da_status, sentence, fixed = TRUE)
        expect_false(grepl("Click 'Run", output$da_status, fixed = TRUE))
    })
})

test_that("a removal that leaves every group with one sample is named too", {
    before <- one_group_design(c("A", "A", "B", "B"))
    said <- daOneSampleRemovalNotice(before, before[c(1L, 3L), ])
    expect_match(said, "Group A now has one biological sample", fixed = TRUE)
    expect_match(said, "Group B now has one biological sample", fixed = TRUE)
    expect_match(said, "no comparison can be tested", fixed = TRUE)
    expect_null(daOneSampleRemovalNotice(one_group_design(c("A", "B")), one_group_design(c("A", "B"))))
})

test_that("any saved step that removes samples names the group left with one", {
    skip_if_not(workflowOwnerCapable())
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    design <- fixture$object@design_matrix
    members <- design$Run[design$group == "Sera"]
    keep <- members[design$replicates[design$group == "Sera"] == 1]
    said <- new.env(parent = emptyenv())
    said$text <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) {
        said$text <- c(said$text, paste(as.character(ui), collapse = ""))
    }, getDefaultReactiveDomain = function() fixture$session, .package = "shiny")
    step <- omicsSampleRemovalStep(transcriptomicsDeclarationBinding, setdiff(members, keep))
    runWorkflowOmicsReferenceStep(fixture$owner, step, list())
    expect_match(paste(said$text, collapse = " "), "Group Sera now has one biological sample", fixed = TRUE)
})

for (omic in c("lipid", "metab")) {
    test_that(paste(omic, "analysis: a comparison with a group of one sample is named, the others are tested as before"), {
        skip_if_not(workflowOwnerCapable())
        run_omic <- function(design, contrasts) {
            object <- omicsDaContrastsFixture(omic)
            object@design_matrix <- design
            workflow <- omicsTestOwner(object, "da_input", env = parent.frame())
            manager <- workflow$state_manager
            wrapper <- if (identical(omic, "lipid")) runLipidReferenceDaAnalysis else runMetabReferenceDaAnalysis
            suppressWarnings(suppressMessages(utils::capture.output(out <- wrapper(manager, getWorkflowStateReference(manager),
                list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0),
                omicsDaContrastsTable(contrasts)))))
            c(out, list(manager = manager))
        }
        design <- omicsDaContrastsFixture(omic)@design_matrix
        design$group <- c(rep("A", 6L), rep("B", 5L), "C")
        out <- run_omic(design, c("groupC-groupA", "groupB-groupA"))
        refused <- out$manifest$results[["groupC-groupA"]]
        expect_length(refused$assays, 0L)
        expect_match(paste(unlist(refused$errors), collapse = " "), "group C has one biological sample", fixed = TRUE)
        long <- out$results[[if (identical(omic, "lipid")) "da_lipids_long" else "da_metabolites_long"]]
        expect_identical(unique(long$comparison), "groupB-groupA")
        expect_identical(nrow(long), 120L)
        expect_identical(vapply(out$manifest$model$not_estimable, `[[`, "", "comparison"), "C_vs_A")
        file <- tempfile(fileext = ".csv")
        binding <- if (identical(omic, "lipid")) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
        writeWorkflowOmicsDaDownload(binding, out$manager, out$manifest, vapply(long, typeof, character(1)), file)
        expect_identical(nrow(utils::read.csv(file)), 120L)
    })
}

test_that("a weight in a comparison is not read as a group of the same name", {
    design <- one_group_design(c("1", "1", "3", "3", "2"))
    split <- daSplitEstimableDesign(design, "~ 0 + group", c("x=(group1+group3)/2-group1", "y=group2-group1"))
    expect_identical(split$contrasts, "x=(group1+group3)/2-group1")
})

test_that("results of an old run without saved comparisons still say what they compare", {
    bus <- shiny::reactiveValues(contrasts_tbl = NULL, state_update_trigger = 0, design_matrix = one_group_design())
    tab <- shiny::reactiveValues(contrasts_available = NULL, current_s4_object = list(), analysis_complete = TRUE,
        da_results_list = list(schema = "dia.da_results.v1",
            contrasts = data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")))
    testthat::local_mocked_bindings(omicDaComparisonsChanged = function(...) FALSE, .package = "MultiScholaR")
    shiny::testServer(function(input, output, session) {
        registerOmicDaPluginTextOutputs(output, tab, omicGuiConfig("proteomics")$da, bus)
    }, {
        expect_match(output$contrasts_display, "The results shown compare: B_vs_A.", fixed = TRUE)
        expect_match(output$contrasts_display, "No comparison is saved", fixed = TRUE)
    })
})

test_that("the rule the removal button asks allows a group of one sample and refuses an emptied group, in every omic", {
    design <- one_group_design(c("A", "A", "B", "B"))
    refusal <- function(omic, chosen) omicsSampleRemovalRefusal(omic, design, "Run", "group", chosen)
    for (omic in c("transcriptomics", "lipidomics", "metabolomics")) {
        expect_null(refusal(omic, "s1"), info = omic)
        expect_match(refusal(omic, c("s1", "s2")), "no sample in the group A", fixed = TRUE, info = omic)
    }
    # no group left with two samples: the RNA analysis has nothing to estimate the variation from
    expect_match(refusal("transcriptomics", c("s1", "s3")), "no group with two samples", fixed = TRUE)
    expect_null(refusal("lipidomics", c("s1", "s3")))
    expect_null(refusal("metabolomics", c("s1", "s3")))
    expect_identical(omicQcSamplesGroupWarning(design, "Run", "group", "s1"),
        "Group A will have 1 biological sample: comparisons that use it will not be tested.")
})

test_that("pooled samples are not a group with two: RNA refuses a removal that leaves only single ordinary samples", {
    design <- data.frame(Run = paste0("s", 1:5), group = c("P", "P", "A", "A", "B"),
        sample_role = c("pooled", "pooled", "sample", "sample", "sample"))
    expect_match(omicsSampleRemovalRefusal("transcriptomics", design, "Run", "group", "s3"), "no group with two samples",
        fixed = TRUE)
    # lipids and metabolites have no such refusal; their analysis does not count the pooled pair either
    expect_null(omicsSampleRemovalRefusal("lipidomics", design, "Run", "group", "s3"))
    expect_null(omicsSampleRemovalRefusal("metabolomics", design, "Run", "group", "s3"))
    expect_identical(daGroupSizes(design[-3L, ]), c(A = 1L, B = 1L))
    expect_identical(daOneSampleGroups(design[-3L, ]), character())
})

test_that("RNA: a run's files are those of its tested comparisons and the saved heat maps of its comparisons", {
    manifest <- list(contrasts = data.frame(contrasts = "A_vs_B"), results = list(
        list(comparison = "A_vs_B", assays = list(1), products = list(da_contrast = "tested")),
        list(comparison = "A_vs_C", assays = list(), products = list(da_contrast = "refused"))))
    testthat::local_mocked_bindings(resolveWorkflowStateValue = function(...) manifest, .package = "MultiScholaR")
    manager <- list(.context = list(snapshot = list(da_results = "results")))
    files <- basename(workflowDaMadeFiles(manager, list(da_output_dir = "da", publication_graphs_dir = "graphs"),
        "transcriptomics"))
    expect_true(basename(trxDaPublicationNames("A_vs_B")$table) %in% files)
    expect_false(basename(trxDaPublicationNames("A_vs_C")$table) %in% files)
    expect_true(paste0(omicDaHeatmapSavePrefix("trx_", "A_vs_B"), "_heatmap.png") %in% files)
})

# KIT-312 correction pass: VAL-560 A (the held list pre-selects supplied controls), the trx result line, and the
# lipid/metab legacy RUV route's refusal of a held list.

test_that("(KIT-312 K1) a held control list makes supplied_controls the selection wherever a table offers it; no list leaves the default", {
    tables <- unlist(lapply(stats::setNames(c("proteomics", "lipidomics", "metabolomics", "transcriptomics"),
        c("proteomics", "lipidomics", "metabolomics", "transcriptomics")),
        function(omic) omicGuiConfig(omic)$norm$ruv_design$tables), recursive = FALSE)
    offered <- 0L
    for (name in names(tables)) {
        for (technical in c(FALSE, TRUE)) {
            plain <- omicNormRuvMarkTable(tables[[name]], technical)
            held <- omicNormRuvMarkTable(tables[[name]], technical, controls = TRUE)
            open <- Filter(function(option) is.null(option$unavailable_now) && !identical(option$status, "unavailable"), held$options)
            if ("supplied_controls" %in% vapply(open, `[[`, "", "id")) {
                offered <- offered + 1L
                expect_identical(held$selected, "supplied_controls", info = paste(name, technical))
            } else {
                expect_identical(held$selected, plain$selected, info = paste(name, technical))
            }
            expect_identical(omicNormRuvMarkTable(tables[[name]], technical, controls = FALSE)$selected, plain$selected)
        }
    }
    expect_gt(offered, 0L)
})

test_that("(KIT-312 K2) the trx result line carries the supplied list's counts and the controls kept through the filters", {
    value <- list(ruv_design = list(id = "supplied_controls", method = "RUVg", k = 2L, k_rule = "user", applied = TRUE,
        reason = NA_character_, control_rule = "supplied_list", unmatched = "zz"), k_record = list(k_estimate = 1L, k_seed = 7L),
        k_estimate = list(k = 1L), settings = list(ruv_control_ids = c("g1", "g2", "g3", "g3")))
    result <- trxRuvDesignResult(value, list(ruv_control_count_kept_by_exemption = 2L))
    expect_identical(result$control_list, list(listed = 3L, unmatched = 1L, kept = 2L))
    # no filter kept any: no kept count; another design carries no list at all
    expect_identical(trxRuvDesignResult(value, list())$control_list, list(listed = 3L, unmatched = 1L))
    other <- value
    other$ruv_design$control_rule <- "groups_all_features"
    expect_null(trxRuvDesignResult(other, list())$control_list)
})

setClass("K312LegacyObject", representation(args = "list"))

test_that("(KIT-312 K3) the lipid and metabolite legacy RUV route refuses a held protected list; a state without one is not refused", {
    for (binding in list(lipidomicsDeclarationBinding, metabolomicsDeclarationBinding)) {
        kernel <- omicsRuvOperation(binding)$kernel
        held <- methods::new("K312LegacyObject", args = stats::setNames(list(c("a", "b")), QC_PROTECTED_ARGS_KEY))
        expect_error(kernel(held, list(), NULL), class = "workflow_execution_invalid", info = binding$prefix)
        # guard: without a list the check passes and the kernel goes on to its own work (which this stub cannot do)
        free <- methods::new("K312LegacyObject", args = list())
        error <- tryCatch(kernel(free, list(), NULL), error = function(e) e)
        expect_false(inherits(error, "workflow_execution_invalid"), info = binding$prefix)
        emptied <- methods::new("K312LegacyObject", args = stats::setNames(list(character()), QC_PROTECTED_ARGS_KEY))
        error <- tryCatch(kernel(emptied, list(), NULL), error = function(e) e)
        expect_false(inherits(error, "workflow_execution_invalid"), info = binding$prefix)
        # a record made under the earlier rule is not checked
        withr::local_options(MultiScholaR.ruv_supplied_controls = "tested")
        error <- tryCatch(kernel(held, list(), NULL), error = function(e) e)
        expect_false(inherits(error, "workflow_execution_invalid"), info = binding$prefix)
    }
})

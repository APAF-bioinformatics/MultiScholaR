# "Final proteins for DE analysis" in the proteomics reports: what each report's reader finds in a study_parameters.txt
# written by the writer, and whether the tracked count is that of the table the differential analysis would read.
library(testthat)

for (expression in parse(testthat::test_path("test-kit225-prot-norm-reset-source.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

# The template's own reader and extraction, run on a file that holds the writer's lines.
reportCountSeen <- function(template, extract, lines) {
    path <- system.file("reports", "proteomics", template, package = "MultiScholaR")
    code <- withr::local_tempfile(fileext = ".R")
    utils::capture.output(knitr::purl(path, output = code, quiet = TRUE))
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (expression in parse(code)) {
        if (is.call(expression) && identical(expression[[1L]], as.name("<-")) && is.call(expression[[3L]]) &&
            identical(expression[[3L]][[1L]], as.name("function"))) eval(expression, env)
    }
    file <- withr::local_tempfile(fileext = ".txt")
    writeLines(c("Basic Information:", "-----------------", "Workflow Name: probe", "", lines), file)
    parsed <- env$ReadStudyParamsNew(file)
    list(section = parsed[["Protein Filtering Summary"]], count = env[[extract]](parsed)$protein_count_final)
}

for (case in list(c("DIANN_report.rmd", "ExtractStudyParametersNew"), c("LFQ_report.rmd", "ExtractStudyParametersLFQ"),
    c("TMT_report.rmd", "ExtractStudyParametersTMT"))) {
    test_that(sprintf("%s: the report reads the final protein count the writer wrote", case[[1L]]), {
        lines <- studyParameterProteinCountLines(list(after_qc_filtering = 40L, final_for_de = 38L), NULL)
        seen <- reportCountSeen(case[[1L]], case[[2L]], lines)
        cat("\nREPORT-COUNT", case[[1L]], "section:", paste(utils::capture.output(dput(seen$section)), collapse = ""),
            "count seen:", paste(seen$count, collapse = ""), "\n")
        expect_identical(as.character(seen$count), "38")
    })
}

# The correlation filter records the count. A later normalisation without the filter leaves that record, and the
# differential analysis accepts the normalised table (`valid_state` in utils_workflow_dia_da.R).
test_that("the tracked final count is that of the table in use after a Reset, another filter and a normalisation", {
    skip_if_not(workflowOwnerCapable())
    fixture <- kit225Owner("LFQ", envir = environment())
    kit225LabelFreeChain(fixture)
    norm <- new.env(parent = emptyenv())
    kit225Click(fixture, norm, "skip")
    # The run, then what the module edge does with its result (`completeProtNormCorrelationWorkflow`).
    final <- kit225Correlation(fixture, norm)
    kit225Quiet(finalizeProtNormCorrelationWorkflowState(final, fixture$workflow, 0.5, messageFn = function(...) NULL,
        catFn = function(...) NULL))
    head <- function() withDIAStateScope(fixture$manager, function() readDIAStateMetadata(fixture$manager)$data$metadata$proteins)
    said <- function(at) cat("\nREPORT-COUNT", at, "head:", fixture$manager$current_state, "proteins in it:", head(),
        "tracked final_for_de:", fixture$workflow$protein_counts$final_for_de, "DA tab:",
        paste(fixture$workflow$tab_status$differential_expression, collapse = ""), "\n")
    said("after the correlation filter")
    expect_identical(as.integer(fixture$workflow$protein_counts$final_for_de), as.integer(head()))
    kit225Reset(fixture, norm)
    fewer <- fixture$original
    ids <- fewer@protein_quant_table[[fewer@protein_id_column]]
    fewer@protein_quant_table <- fewer@protein_quant_table[ids != ids[[1L]], ]
    row.names(fewer@protein_quant_table) <- NULL
    kit225Commit(fixture, "duplicates_removed", fewer)
    kit225Click(fixture, norm, "skip")
    said("after the second normalisation")
    expect_true(fixture$manager$current_state %in% c("normalized", "ruv_corrected"))
    expect_identical(as.integer(fixture$workflow$protein_counts$final_for_de), as.integer(head()))
})

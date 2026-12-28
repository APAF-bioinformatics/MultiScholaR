# "Final proteins for DE analysis": what the writer states must be the protein count of the table the differential
# analysis reads (or nothing while there is none), and each proteomics report's reader must find it.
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
    test_that(sprintf("%s: the report reads the final protein count under either label", case[[1L]]), {
        lines <- c("Protein Filtering Summary:", "-------------------------", "* Final proteins for DE analysis: 38", "")
        expect_identical(as.character(reportCountSeen(case[[1L]], case[[2L]], lines)$count), "38")
        older <- sub("for DE analysis", "for DA analysis", lines)
        expect_identical(as.character(reportCountSeen(case[[1L]], case[[2L]], older)$count), "38")
    })
}

# The count lines the writer puts in study_parameters.txt for the fixture's session.
rcWritten <- function(fixture, at) {
    out <- withr::local_tempdir()
    utils::capture.output(kit225Quiet(createWorkflowArgsFromConfig("probe", source_dir_path = out,
        workflow_data = fixture$workflow, omic_type = "proteomics")))
    lines <- grep("Final proteins|Proteins after (QC|RUV)", readLines(file.path(out, "study_parameters.txt")), value = TRUE)
    cat("\nREPORT-COUNT", at, "head:", fixture$manager$current_state, "written:", paste(lines, collapse = " | "),
        "tracked:", fixture$workflow$protein_counts$final_for_de, fixture$workflow$protein_counts$after_ruv_filtering, "\n")
    lines
}
rcHead <- function(fixture) withDIAStateScope(fixture$manager, function()
    readDIAStateMetadata(fixture$manager)$data$metadata$proteins)
rcFinal <- function(fixture) paste("* Final proteins for DE analysis:", rcHead(fixture))
rcFinish <- function(fixture, norm) {
    final <- kit225Correlation(fixture, norm)
    kit225Quiet(finalizeProtNormCorrelationWorkflowState(final, fixture$workflow, 0.5, messageFn = function(...) NULL,
        catFn = function(...) NULL))
}
rcFewer <- function(fixture, norm) {
    kit225Reset(fixture, norm)
    fewer <- fixture$original
    ids <- fewer@protein_quant_table[[fewer@protein_id_column]]
    fewer@protein_quant_table <- fewer@protein_quant_table[ids != ids[[1L]], ]
    row.names(fewer@protein_quant_table) <- NULL
    kit225Commit(fixture, "duplicates_removed", fewer)
}

test_that("plain run, Reset with one protein fewer, unpublished filter and Undo state the table's count or none", {
    skip_if_not(workflowOwnerCapable())
    fixture <- kit225Owner("LFQ", envir = environment())
    # One pooled sample: the count is of proteins, whatever the samples are.
    fixture$original@design_matrix$group <- as.character(fixture$original@design_matrix$group)
    fixture$original@design_matrix$group[[1L]] <- "QC"
    kit225LabelFreeChain(fixture)
    norm <- new.env(parent = emptyenv())
    kit225Click(fixture, norm, "skip")
    expect_false(any(grepl("Final proteins", rcWritten(fixture, "normalised, filter pending"))))
    rcFinish(fixture, norm)
    first <- rcHead(fixture)
    expect_identical(grep("Final|RUV", rcWritten(fixture, "plain run"), value = TRUE), rcFinal(fixture))

    rcFewer(fixture, norm)
    kit225Click(fixture, norm, "skip")
    expect_false(any(grepl("Final proteins", rcWritten(fixture, "run 2, filter pending"))))
    # The filter is committed and nothing after it runs, as when publishing its outputs fails.
    kit225Correlation(fixture, norm)
    expect_lt(rcHead(fixture), first)
    expect_identical(grep("Final|RUV", rcWritten(fixture, "run 2, filter not published"), value = TRUE), rcFinal(fixture))

    previous <- utils::tail(diaStateHistory(fixture$manager), 2L)[[1L]]
    withDIAStateScope(fixture$manager, function() selectDIAStateReference(fixture$manager, previous))
    expect_false(any(grepl("Final proteins", rcWritten(fixture, "Undo after the filter"))))
})

test_that("a count after RUV is stated for the run that applied it, and not for the run that skipped it", {
    skip_if_not(workflowOwnerCapable())
    fixture <- kit225Owner("LFQ", envir = environment())
    kit225LabelFreeChain(fixture)
    norm <- new.env(parent = emptyenv())
    kit225Click(fixture, norm, "manual")
    expect_identical(fixture$manager$current_state, "ruv_corrected")
    ruv <- rcHead(fixture)
    rcFinish(fixture, norm)
    expect_identical(grep("Final|RUV", rcWritten(fixture, "RUV run"), value = TRUE),
        c(paste("* Proteins after RUV filtering:", ruv), rcFinal(fixture)))

    rcFewer(fixture, norm)
    kit225Click(fixture, norm, "skip")
    rcFinish(fixture, norm)
    expect_identical(grep("Final|RUV", rcWritten(fixture, "run 2 skips RUV"), value = TRUE), rcFinal(fixture))
})

test_that("the organism filter's counts are written only with the enrichment of the current table", {
    skip_if_not(workflowOwnerCapable())
    fixture <- kit225Owner("LFQ", envir = environment())
    kit225LabelFreeChain(fixture)
    fixture$workflow$enrichment_organism_filter <- list(enabled = TRUE, filter_applied = TRUE, target_taxon_id = "9606",
        proteins_before = 120, proteins_after = 96, proteins_removed = 24)
    section <- function() {
        out <- withr::local_tempdir()
        utils::capture.output(kit225Quiet(createWorkflowArgsFromConfig("probe", source_dir_path = out,
            workflow_data = fixture$workflow, omic_type = "proteomics")))
        grep("Organism Filtering|Proteins (Before|After) Filtering", readLines(file.path(out, "study_parameters.txt")),
            value = TRUE)
    }
    expect_identical(section(), character(0))
    testthat::local_mocked_bindings(diaEnrichmentProduct = function(manager) list(state = "enrichment_completed"))
    expect_true("* Proteins After Filtering: 96" %in% section())
})

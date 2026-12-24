# A report sentence that states an action or a finding says what the analysis did, read from the saved record: a
# quality-control step that was not run is said not to be applied, a step that removed nothing says so, and without a
# record it is said to be not recorded. Each case runs the shipped template's own Main on files in the application's shape.

uxsTemplates <- list(DIANN = c("proteomics", "DIANN_report.rmd"), limpa = c("proteomics", "DIANN_limpa_report.rmd"),
    LFQ = c("proteomics", "LFQ_report.rmd"), TMT = c("proteomics", "TMT_report.rmd"),
    lipid = c("lipidomics", "lipidomics_report.rmd"), metab = c("metabolomics", "metabolomics_report.rmd"),
    trx = c("transcriptomics", "transcriptomics_report.rmd"))

uxsChunks <- function(name) {
    spec <- uxsTemplates[[name]]
    lines <- readLines(system.file("reports", spec[[1L]], spec[[2L]], package = "MultiScholaR"), warn = FALSE,
        encoding = "UTF-8")
    lapply(grep("^```\\{r", lines), function(start) {
        end <- start + which(grepl("^```[[:space:]]*$", lines[-seq_len(start)]))[[1L]]
        list(header = lines[[start]], code = if (end > start + 1L) lines[(start + 1L):(end - 1L)] else character())
    })
}

uxsEnv <- function(name, root) {
    spec <- uxsTemplates[[name]]
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (chunk in uxsChunks(name)) {
        for (e in parse(text = chunk$code, keep.source = FALSE)) {
            if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.call(e[[3L]]) &&
                identical(e[[3L]][[1L]], as.name("function"))) eval(e, env)
        }
    }
    env$`%||%` <- function(a, b) if (!is.null(a)) a else b
    env$d66_log <- function(...) invisible(NULL)
    env$tibble <- tibble::tibble
    env$params <- list(omic_type = spec[[1L]], experiment_label = "uxs", workflow_name = "uxs")
    env$report_source_dir <- file.path(root, "scripts")
    env$report_results_summary_dir <- file.path(root, "summary")
    env$report_qc_figures_dir <- file.path(root, "summary", "QC_figures")
    env$report_publication_figures_dir <- file.path(root, "summary", "Publication_figures")
    env$report_publication_tables_dir <- file.path(root, "summary", "Publication_tables")
    for (dir in c(env$report_source_dir, env$report_qc_figures_dir, env$report_publication_figures_dir,
        env$report_publication_tables_dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    env
}

uxsParam <- function(name, value) list(name = name, source = "provenance",
    value = encodeWorkflowRecordValue(value), provenance = "default")

uxsStep <- function(state, rows = 10L, columns = 9L, parameters = list(), outcomes = list(), operation = state) {
    list(state = state, operation = operation, dimensions = list(rows = rows, columns = columns),
        outcomes = c(list(rows = rows, columns = columns), outcomes),
        parameters = unname(Map(uxsParam, names(parameters), parameters)))
}

# The report's content through the template's Main, whitespace collapsed
uxsReport <- function(name, steps = NULL, s4 = character(), sections = character()) {
    root <- withr::local_tempdir()
    env <- uxsEnv(name, root)
    writeLines(c("Study Parameters", "================", "", "Basic Information:", "-----------------",
        "Workflow Name: uxs", "Description: text", "", sections, "Workflow Parameters:", "-------------------", "",
        "  Parameters from Final S4 Object:", "  --------------------------------", "[deAnalysisParameters]",
        "  formula_string = ~ 0 + group", s4, "", "Contrasts:", "----------", "   KO_vs_WT=groupKO-groupWT"),
        file.path(env$report_source_dir, "study_parameters.txt"))
    runs <- c("KO_1", "KO_2", "WT_1", "WT_2")
    utils::write.table(data.frame(Run = runs, group = sub("_.*", "", runs), replicates = c(1L, 2L, 1L, 2L),
        tech_rep_group = runs), file.path(env$report_source_dir, "design_matrix.tab"), sep = "\t", quote = FALSE,
        row.names = FALSE)
    if (!is.null(steps)) jsonlite::write_json(list(steps = steps, analyses = setNames(list(), character())),
        file.path(env$report_source_dir, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
    content <- suppressWarnings(suppressMessages(env$Main()))$content
    k <- function(x) trimws(gsub("[[:space:]]+", " ", paste(as.character(x), collapse = " ")))
    list(method = k(content$method_details), env = env,
        enrichment = k(content$pathway_enrichment))
}

uxsExpect <- function(text, has = character(), not = character(), info = "") {
    for (phrase in has) expect_true(grepl(phrase, text, fixed = TRUE), info = paste(info, "missing:", phrase))
    for (phrase in not) expect_false(grepl(phrase, text, fixed = TRUE), info = paste(info, "printed:", phrase))
}

uxsDiaNone <- list(uxsStep("raw_data_s4"), uxsStep("precursor_rollup"), uxsStep("protein_s4_created"))
uxsOldClaims <- c("low-confidence peptide identifications were removed", "Intensity threshold filtering was applied",
    "were identified and removed", "replicate across all groups were also excluded", "Protein filtering was then applied",
    "cleaned and validated", "validated against the provided")

test_that("DIA: skipped quality-control steps are not reported as done", {
    text <- uxsReport("DIANN", uxsDiaNone)$method
    uxsExpect(text, not = uxsOldClaims, has = c("The q-value and proteotypic peptide filter was not applied",
        "The peptide intensity filter was not applied", "The sample quality filter was not applied",
        "The peptide replicate filter was not applied", "The protein missing-value filter was not applied",
        "Protein accession cleanup was not applied"))
})

test_that("DIA: applied steps are reported, with the samples removed or none", {
    steps <- c(uxsDiaNone[1L], lapply(c("qvalue_filtered", "protein_peptide_filtered", "precursor_rollup",
        "intensity_filtered", "sample_filtered", "replicate_filtered", "protein_s4_created",
        "protein_intensity_filtered"), uxsStep))
    none <- uxsReport("DIANN", steps, s4 = c("[filterMinNumPeptidesPerSample]", "  peptides_per_sample_cutoff = 50",
        "  samples_removed_count = 0", "  samples_before_count = 4", "  samples_after_count = 4"))$method
    uxsExpect(none, has = c("low-confidence peptide identifications were removed", "Of 4 samples, 4 were retained.",
        "No sample was removed.", "Protein filtering was then applied"), not = "were identified and removed")
    one <- uxsReport("DIANN", steps, s4 = c("[filterMinNumPeptidesPerSample]", "  peptides_per_sample_cutoff = 50",
        "  samples_removed_count = 1", "  samples_before_count = 5", "  samples_after_count = 4",
        "  samples_removed = KO_3"))$method
    uxsExpect(one, has = "Of 5 samples, 4 were retained. 1 sample was removed: KO_3.")
    unknown <- uxsReport("DIANN", steps)$method
    uxsExpect(unknown, has = "The number of samples it removed is not recorded.", not = "No sample was removed")
})

test_that("without a record no quality-control step is claimed", {
    for (name in c("DIANN", "limpa", "LFQ", "TMT")) {
        text <- uxsReport(name)$method
        uxsExpect(text, not = c(uxsOldClaims, "Duplicate protein entries were removed"),
            has = "is not recorded for this analysis", info = name)
    }
})

test_that("an accession cleanup run without a saved outcome gives the protein counts", {
    steps <- list(uxsStep("protein_s4_initial", rows = 12L), uxsStep("protein_accession_cleaned", rows = 11L))
    uxsExpect(uxsReport("LFQ", steps)$method, has = "Protein accession cleanup was run: 12 proteins before, 11 after.")
})

test_that("LFQ and TMT: duplicate removal and the replicate filter say what they did", {
    base <- list(uxsStep("protein_s4_initial", rows = 12L))
    for (name in c("LFQ", "TMT")) {
        none <- uxsReport(name, base)$method
        uxsExpect(none, info = name, not = c(uxsOldClaims, "Duplicate protein entries were removed",
            "identifications were filtered to ensure"), has = c("No protein quality filter was applied",
            "Duplicate Removal was not applied", "The protein replicate filter was not applied"))
        merged <- uxsReport(name, c(base, list(uxsStep("duplicates_removed", rows = 10L),
            uxsStep("protein_replicate_filtered", rows = 9L))))$method
        uxsExpect(merged, info = name, has = c("12 rows before, 10 after",
            "at least two values in each of at least 2 experimental groups"))
        zero <- uxsReport(name, c(base, list(uxsStep("duplicates_removed", rows = 12L))))$method
        uxsExpect(zero, info = name, has = "found no protein ID on more than one row, so it removed none")
        rule <- uxsReport(name, c(base, list(uxsStep("protein_intensity_filtered", parameters = list(
            replicate_filter_groups = "intensity_filter", strict_mode = FALSE, min_groups = 3L)),
            uxsStep("protein_replicate_filtered"))))$method
        uxsExpect(rule, info = name, has = "at least two values in each of at least 3 experimental groups")
    }
})

test_that("DIA with limpa: accession cleanup, peptide count and correlation filter say what they did", {
    base <- list(uxsStep("raw_data_s4"), uxsStep("precursor_rollup"), uxsStep("log2_matrix"),
        uxsStep("protein_dpc_quant", columns = 9L, outcomes = list(engine = "limpa", engine_version = "1.0")))
    none <- uxsReport("limpa", base)$method
    uxsExpect(none, has = c("Peptide accession cleanup was not applied", "The peptide count filter was not applied",
        "The sample-correlation filter was not applied"), not = c("fell below the configured threshold were removed",
        "one protein accession was chosen", "Proteins were required to have at least"))
    done <- uxsReport("limpa", c(base[1:3], list(
        uxsStep("peptide_accession_cleaned", outcomes = list(cleanup_applied = TRUE, protein_groups_before = 30L,
            protein_groups_after = 28L))), base[4L], list(
        uxsStep("peptide_count_filtered", outcomes = list(proteins_removed = 3L, proteins_after = 25L)),
        uxsStep("correlation_filtered", columns = 8L,
            parameters = list(min_pearson_correlation_threshold = 0.5)))))$method
    uxsExpect(done, has = c("30 protein groups before, 28 after", "3 proteins removed, 25 retained",
        "(threshold 0.5). It removed 1 sample."))
})

test_that("lipidomics and metabolomics: the enrichment section states no finding and no method it cannot know", {
    for (name in c("lipid", "metab")) {
        report <- uxsReport(name, sections = c("Assay Information:", "------------------", "Number of Assays: 1",
            "Assay Names: positive", ""))
        uxsExpect(report$enrichment, info = name, not = c("Key findings", "was performed on the differentially",
            "Benjamini-Hochberg"), has = c("does not run pathway enrichment", "No term is listed"))
    }
})

test_that("transcriptomics: a skipped expression filter is not described as run", {
    root <- withr::local_tempdir()
    chunks <- uxsChunks("trx")
    hit <- Filter(function(chunk) any(grepl("filterByExpr", chunk$code, fixed = TRUE)), chunks)
    expect_length(hit, 1L)
    run <- function(states) {
        jsonlite::write_json(list(steps = lapply(states, uxsStep)), file.path(root, "analysis_record.json"),
            auto_unbox = TRUE, null = "null")
        env <- list2env(list(report_source_dir = root, filter_outcomes = list(), value = function(x) "not recorded"),
            parent = asNamespace("MultiScholaR"))
        paste(utils::capture.output(eval(parse(text = hit[[1L]]$code), env)), collapse = " ")
    }
    uxsExpect(run("protein_s4_initial"), has = "The expression filter was not applied in this analysis.",
        not = "filterByExpr")
    uxsExpect(run(c("protein_s4_initial", "trx_expression_filtered")), has = "Genes were filtered with edgeR")
})

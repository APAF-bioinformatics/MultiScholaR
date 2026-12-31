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
    list(method = k(content$method_details), env = env, all = k(unlist(content)), comments = k(content$comments),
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
    uxsExpect(one, has = "Of 5 samples, 4 were retained. 1 sample was removed: KO\\_3.")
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

test_that("an accession cleanup step claims a result only where its outcome or description says one", {
    base <- list(uxsStep("protein_s4_initial", rows = 12L))
    silent <- uxsReport("LFQ", c(base, list(uxsStep("protein_accession_cleaned", rows = 11L))))$method
    uxsExpect(silent, not = "cleanup was run", has = paste("Whether protein accession cleanup changed the protein",
        "identifiers is not recorded"))
    skipped <- uxsReport("LFQ", c(base, list(uxsStep("protein_accession_cleaned",
        outcomes = list(cleanup_applied = FALSE)))))$method
    uxsExpect(skipped, not = c("cleanup was run", "were resolved by selecting"),
        has = "Protein accession cleanup made no change to the protein identifiers")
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
    uxsExpect(done, has = c("(protein groups: 30 before, 28 after)", "3 proteins removed, 25 retained",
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
    hit <- Filter(function(chunk) any(grepl("reportTrxExpressionFilterText", chunk$code, fixed = TRUE)), chunks)
    expect_length(hit, 1L)
    run <- function(states) {
        jsonlite::write_json(list(steps = lapply(states, uxsStep)), file.path(root, "analysis_record.json"),
            auto_unbox = TRUE, null = "null")
        env <- list2env(list(report_source_dir = root, filter_outcomes = list(), value = function(x) "not recorded",
            facts = reportStepFacts(root), ruv_recorded = FALSE), parent = asNamespace("MultiScholaR"))
        paste(utils::capture.output(eval(parse(text = hit[[1L]]$code), env)), collapse = " ")
    }
    uxsExpect(run("protein_s4_initial"), has = "The expression filter was not applied in this analysis.",
        not = "filterByExpr")
    uxsExpect(run(c("protein_s4_initial", "trx_expression_filtered")), has = "Genes were filtered with edgeR")
})

# ----------------------------------------------------------------------------------------------------------------
# Each sentence against what the code does: the filter, roll-up or imputation runs on made-up values, and the
# sentence built from the same settings must state the rule the result shows.
# ----------------------------------------------------------------------------------------------------------------

uxsFacts <- function(..., complete = TRUE) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    steps <- c(if (complete) list(uxsStep("raw_data_s4")), list(...))
    jsonlite::write_json(list(steps = steps), file.path(root, "analysis_record.json"), auto_unbox = TRUE,
        null = "null", digits = NA)
    reportStepFacts(root)
}

test_that("the peptide intensity sentence states the rule the filter applies", {
    design <- data.frame(Run = c("a1", "a2", "b1", "b2"), group = c("a", "a", "b", "b"))
    peptides <- expand.grid(Run = design$Run, Stripped.Sequence = c("KEPTK", "GONEK"), stringsAsFactors = FALSE)
    peptides$Protein.Ids <- "P1"
    observed <- paste(peptides$Stripped.Sequence, peptides$Run) %in%
        c("KEPTK a1", "KEPTK a2", "GONEK a1", "GONEK b1")
    peptides$Peptide.Normalised <- ifelse(observed, 10, 1) # the threshold is 10: at it counts as observed
    kept <- suppressWarnings(suppressMessages(peptideIntensityFilteringHelper(peptides, design,
        min_peptide_intensity_threshold = 10, min_reps_per_group = 2, min_groups = 1)))
    expect_identical(unique(as.character(kept$Stripped.Sequence)), "KEPTK")
    text <- reportPeptideIntensityText(uxsFacts(uxsStep("intensity_filtered", parameters = list(strict_mode = FALSE,
        min_reps_per_group = 2L, min_groups = 1L, peptides_intensity_cutoff_percentile = 1))))
    uxsExpect(text, has = c("at the 1st percentile", "at or above it",
        "in at least 2 runs of a group, in at least 1 group"), not = "50%")
    uxsExpect(reportPeptideIntensityText(uxsFacts(uxsStep("intensity_filtered", parameters = list(strict_mode = TRUE,
        peptides_intensity_cutoff_percentile = 2)))), has = c("2nd percentile", "in every run of every group"))
    uxsExpect(reportPeptideIntensityText(uxsFacts(uxsStep("intensity_filtered"))),
        has = c("the percentile is not recorded", "had to be observed is not recorded"))
    expect_identical(c(reportOrdinal(3), reportOrdinal(11), reportOrdinal(22), reportOrdinal(0.5)),
        c("3rd", "11th", "22nd", "0.5th"))
})

test_that("the peptide roll-up sentence says what the roll-up sums", {
    precursors <- data.frame(Protein.Ids = "P1", Stripped.Sequence = "PEPK", Modified.Sequence = c("PEPK", "PEPK(ox)"),
        Precursor.Id = c("PEPK2", "PEPKox2"), Precursor.Charge = 2L, Run = "S1", Precursor.Quantity = c(10, 30),
        Precursor.Normalised = c(10, 30), identification_peptide_count = 1L, identification_peptidoform_count = 2L)
    rolled <- suppressMessages(rollUpPrecursorToPeptideHelper(precursors, Run, Protein.Ids, Stripped.Sequence,
        Modified.Sequence, Precursor.Quantity, Precursor.Normalised, core_utilisation = 1))
    expect_identical(nrow(rolled), 1L)
    expect_equal(rolled$Peptide.RawQuantity, 40)
    uxsExpect(reportPeptideRollupText(uxsFacts(uxsStep("precursor_rollup"))), has = c("summed",
        "not kept as separate entries"), not = "keeping different")
    for (name in c("DIANN", "limpa")) {
        method <- uxsReport(name, list(uxsStep("raw_data_s4"), uxsStep("precursor_rollup")))$method
        uxsExpect(method, info = name, has = "not kept as separate entries", not = "keeping different modified")
    }
})

test_that("the minimum-peptide and replicate sentences state both thresholds and the two runs in one group", {
    protein <- data.frame(Protein.Ids = c("BOTH", "BOTH", "FORMS", "FORMS"),
        Stripped.Sequence = c("AAK", "CCK", "DDK", "DDK"), Modified.Sequence = c("AAK", "CCK", "DDK", "DDK(ox)"),
        stringsAsFactors = FALSE)
    kept <- filterMinNumPeptidesPerProteinHelper(protein, num_peptides_per_protein_thresh = 2,
        num_peptidoforms_per_protein_thresh = 2, protein_id_column = Protein.Ids,
        peptide_sequence_column = Stripped.Sequence, modified_peptide_sequence_column = Modified.Sequence,
        core_utilisation = NA)
    expect_identical(unique(kept$Protein.Ids), "BOTH")
    uxsExpect(reportMinPeptideText(uxsFacts(uxsStep("protein_peptide_filtered", parameters = list(
        num_peptides_per_protein_thresh = 2L, num_peptidoforms_per_protein_thresh = 3L)))),
        has = c("at least 2 distinct peptide sequence(s) and at least 3 peptidoform(s)"))
    design <- data.frame(Run = c("a1", "a2", "b1", "b2"), replicates = c("a", "a", "b", "b"))
    peptides <- data.frame(Run = c("a1", "a2", "a1", "b1"), Protein.Ids = "P1",
        Stripped.Sequence = c("TWOK", "TWOK", "ONEK", "ONEK"))
    kept <- suppressMessages(removePeptidesWithOnlyOneReplicateHelper(peptides, design, Run, Run, replicates,
        Protein.Ids, Stripped.Sequence, core_utilisation = NA))
    expect_identical(unique(kept$Stripped.Sequence), "TWOK")
    uxsExpect(reportPeptideReplicateText(uxsFacts(uxsStep("replicate_filtered",
        parameters = list(replicate_group_column = "replicates")))),
        has = c("at least two runs in at least one group", "'replicates'"))
})

test_that("the imputation sentence states the rule the imputation applies", {
    design <- data.frame(Run = c("a1", "a2", "a3"), replicate_group = "a")
    peptides <- data.frame(Run = c("a1", "a2", "a1"), Protein.Ids = "P1",
        Stripped.Sequence = c("TWOK", "TWOK", "ONEK"), Peptide.Normalised = c(10, 20, 5))
    imputed <- suppressMessages(peptideMissingValueImputationHelper(peptides, design, Run, Run, replicate_group,
        Protein.Ids, Stripped.Sequence, Peptide.Normalised, Peptide.Imputed, proportion_missing_values = 0.5))
    expect_equal(imputed$Peptide.Imputed[imputed$Stripped.Sequence == "TWOK" & imputed$Run == "a3"], 15)
    expect_false(any(imputed$Stripped.Sequence == "ONEK" & imputed$Run != "a1" & !is.na(imputed$Peptide.Imputed)))
    text <- reportImputationText(uxsFacts(uxsStep("imputed", parameters = list(proportion_missing_values = 0.5),
        outcomes = list(imputed_rows = 1L, imputation_status = "applied"))))
    uxsExpect(text, has = c("mean of the runs of its group", "at most 50%", "1 value was imputed."))
    for (step in list(uxsStep("imputed", outcomes = list(imputation_status = "skipped")),
        uxsStep("imputed", outcomes = list(skipped = TRUE)))) {
        uxsExpect(reportImputationText(uxsFacts(step)), has = "was not applied", not = "were imputed within")
    }
})

test_that("DIA: every recorded step that removes or adds data has its sentence", {
    steps <- lapply(c("raw_data_s4", "qvalue_filtered", "precursor_rollup", "intensity_filtered",
        "protein_peptide_filtered", "sample_filtered", "replicate_filtered", "imputed", "protein_s4_created",
        "protein_accession_cleaned", "protein_intensity_filtered", "duplicates_removed",
        "protein_replicate_filtered", "normalized", "correlation_filtered"), uxsStep)
    for (name in c("DIANN", "limpa")) {
        uxsExpect(uxsReport(name, steps)$method, info = name, has = c("from technical replicates was run; the number of values filled is not recorded",
            "Duplicate Removal", "protein replicate filter", "sample-correlation filter was applied"),
            not = "log (base 2) transformed and")
    }
    for (name in c("LFQ", "TMT")) {
        method <- uxsReport(name, list(uxsStep("protein_s4_initial", parameters = list(transform = "log2(x); 0 missing")),
            uxsStep("correlation_filtered")))$method
        uxsExpect(method, info = name, has = c("sample-correlation filter was applied",
            "At import the protein intensities were log2-transformed"), not = "log (base 2) transformed and")
    }
})

test_that("lipidomics and metabolomics: the intensity filter, duplicates and correlation filter are reported as run", {
    group <- c("a", "a", "b", "b")
    values <- rbind(one_group = c(100, 100, 1, 1), none = c(1, 1, 1, 1))
    keep <- omicsIntensityFilterKeep(values, group, threshold = 10, proportion = 0.5, min_values_per_group = 2L,
        min_groups = 1L)
    expect_identical(unname(as.vector(keep)), c(TRUE, FALSE))
    for (spec in list(c("lipid", "lipids", "lipid"), c("metab", "metabolites", "metabolite"))) {
        parameters <- stats::setNames(list(1, 0.5, 2L, 1L, "group_counts", "group_aware"), c(paste0(spec[[2L]],
            c("_intensity_cutoff_percentile", "_proportion_of_samples_below_cutoff", "_min_values_per_group",
                "_min_groups")), "intensity_filter_missing", "intensity_filter_share"))
        intensity <- reportOmicsIntensityText(uxsFacts(uxsStep(paste0(spec[[1L]], "_intensity_filtered"), rows = 1L,
            parameters = parameters)), spec[[1L]], spec[[2L]], spec[[3L]])
        uxsExpect(intensity, has = c("1st percentile", "at least one experimental group", "fewer than 50%",
            "at least 2 value(s)", "at least 1 group(s)", paste0("Of 10 ", spec[[3L]], "s, 1 remained.")))
        steps <- list(uxsStep("raw_data_s4"), uxsStep(paste0(spec[[1L]], "_intensity_filtered"), rows = 8L,
            parameters = parameters), uxsStep(paste0(spec[[1L]], "_duplicates_resolved"), rows = 7L,
            parameters = list(duplicate_resolution_rank = "measured_then_mean")),
            uxsStep(paste0(spec[[1L]], "_normalized"), outcomes = list(normalisation_samples_removed = list("s_9"))),
            uxsStep(paste0(spec[[1L]], "_correlation_filtered"), parameters = list(
                min_pearson_correlation_threshold = 0.5, correlation_exclusion = "within_assay"),
                outcomes = list(correlation_removed_from_design = list("s_1"),
                    correlation_excluded_per_assay = list(positive = list(s_2 = list())))))
        method <- uxsReport(if (spec[[1L]] == "lipid") "lipid" else "metab", steps, sections = c("Assay Information:",
            "------------------", "Number of Assays: 1", "Assay Names: positive", ""))$method
        uxsExpect(method, info = spec[[1L]], has = c("row measured in the most design samples",
            "Of 8 rows, 7 remained.", "1 sample without any value was removed at normalisation: s\\_9.",
            "1 sample was removed from the analysis: s\\_1.", "Set to missing in assay positive: s\\_2.",
            "Whether the intensities were log-transformed is not recorded"),
            not = c("cyclicloess", "normalization", "optimization"))
    }
})

test_that("no default is stated as the project's setting", {
    for (name in c("DIANN", "limpa", "LFQ", "TMT")) {
        report <- uxsReport(name, list(uxsStep("raw_data_s4")))
        uxsExpect(report$method, info = name, has = "normalisation method is not recorded", not = "cyclicloess")
        details <- report$env$FormatDEDetails(list(report_facts = list()))
        uxsExpect(paste(details), info = name, has = c("model formula is not recorded",
            "trended and robust settings is not recorded"), not = c("~ 0 + group", "less than 0.05"))
    }
})

test_that("the volcano sentence names the fold-change threshold that was tested, and only with a figure", {
    plots <- withr::local_tempdir()
    text <- function(state, dir) reportVolcanoText(3, "q-value", 0.05, list(state = state),
        " and an absolute log2 fold change of at least 1", dir, "proteins")
    uxsExpect(text("treat", dir = plots), has = "No volcano plot is included", not = "Figure 3")
    file.create(file.path(plots, "volcano_plot_a.png"))
    uxsExpect(text("treat", plots), has = "q-value < 0.05 and an absolute log2 fold change of at least 1.")
    uxsExpect(text("zero", plots), has = "and no log fold-change threshold.")
})

test_that("names are escaped, the FASTA sentence claims no validation and the STRING section only what is recorded", {
    expect_identical(reportEscapeMarkdown(c("a_b*c", "x[1]")), c("a\\_b\\*c", "x&#91;1&#93;"))
    facts <- uxsFacts(uxsStep("protein_accession_cleaned", outcomes = list(cleanup_applied = TRUE)))
    uxsExpect(reportFastaText(facts, "standard_uniprot", 900), not = "validated",
        has = c("Protein annotation", "the file holds 900 sequences", "choose one accession per protein group"))
    none <- reportStringDbText(facts, "No STRING result table is in the publication folder.")
    uxsExpect(none, not = c("12.0", "differentially abundant", "differentially expressed"),
        has = "are not recorded for this analysis")
    facts$resources <- list(list(service = "string-db", release = "12.0",
        query_summary = "valuesranks enrichment submit, species 9606"))
    uxsExpect(reportStringDbText(facts, "files"), has = c("STRING version 12.0", "species 9606"),
        not = c("differentially abundant", "differentially expressed"))
    expect_identical(reportAccessionCounts(400, 400), ". The number of protein groups did not change (400)")
})

test_that("a cleanup known only to the analysis record still writes its Cleanup Applied line", {
    record <- list(steps = list(uxsStep("peptide_accession_cleaned", operation = "peptide_accession_cleanup",
        parameters = list(delimiter = ";", aggregation_method = "sum"),
        outcomes = list(cleanup_applied = TRUE, protein_groups_before = 30L, protein_groups_after = 28L))))
    results <- studyParameterRecordCleanup(record)
    expect_true(results$cleanup_applied)
    expect_identical(c(results$delimiter_used, results$aggregation_method), c(";", "sum"))
    expect_equal(c(results$proteins_before, results$proteins_after), c(30, 28))
    expect_null(studyParameterRecordCleanup(list(steps = list(uxsStep("precursor_rollup")))))
})

test_that("transcriptomics: RUVs, TMM and duplicate rows are described only when recorded", {
    code <- readLines(system.file("reports", "transcriptomics", "transcriptomics_report.rmd", package = "MultiScholaR"),
        warn = FALSE)
    expect_false(any(grepl("Your_fancy_self", code, fixed = TRUE)))
    chunk <- Filter(function(chunk) any(grepl("reportTrxExpressionFilterText", chunk$code, fixed = TRUE)), uxsChunks("trx"))[[1L]]
    root <- withr::local_tempdir()
    env <- list2env(list(filter_outcomes = list(), value = function(x) "not recorded", ruv_recorded = FALSE,
        facts = uxsFacts(uxsStep("trx_expression_filtered"))), parent = asNamespace("MultiScholaR"))
    output <- paste(utils::capture.output(eval(parse(text = chunk$code), env)), collapse = " ")
    uxsExpect(output, has = "The resolution of duplicate rows was not applied", not = "TMM normalisation factors")
})

test_that("the differential paragraph names the matrix the model was fitted to, never an adjusted one without a correction", {
    for (name in c("DIANN", "limpa", "LFQ", "TMT", "lipid", "metab")) {
        report <- uxsReport(name, list(uxsStep("raw_data_s4")))
        base <- list(s4_formula_string = "~ 0 + group", normalisation_method = "none", report_facts = list())
        de <- function(...) gsub("[[:space:]]+", " ", paste(report$env$FormatDEDetails(utils::modifyList(base,
            list(...))), collapse = " "))
        uxsExpect(de(ruv_applied = FALSE), info = name, not = "adjusted abundance matrix",
            has = "using the abundance matrix without between-sample normalisation, with no RUV-III correction")
        uxsExpect(de(ruv_applied = FALSE, normalisation_method = "cyclicloess"), info = name,
            has = "using the normalised abundance matrix, with no RUV-III correction")
        uxsExpect(de(ruv_applied = TRUE), info = name, has = "using the RUV-III corrected abundance matrix",
            not = "adjusted abundance matrix")
        uxsExpect(de(report_facts = list(ruv_declared = list(design = "none"))), info = name,
            has = "with no RUV factors (the declared RUV design 'none')", not = "on the normalised abundance matrix")
    }
})

test_that("a RUV correction that was not applied says nothing about normalised data", {
    for (name in c("DIANN", "limpa", "LFQ", "TMT", "lipid", "metab")) {
        text <- uxsReport(name, list(uxsStep("raw_data_s4")), s4 = character(), sections = c("RUV-III Batch Correction:",
            "-----------------", "  * Status: Not Applied", "", "Between-Sample Normalization:",
            "-----------------------------", "  * Method: none", ""))$method
        uxsExpect(text, info = name, not = "proceeded directly with normalised data")
    }
})

test_that("lipidomics and metabolomics: a normalisation step with no method applied is not listed in the feature counts", {
    for (name in c("lipid", "metab")) {
        prefix <- if (name == "lipid") "lipid" else "metab"
        steps <- function(applied) list(uxsStep(paste0(prefix, "_raw"), operation = "design_builder"),
            uxsStep(paste0(prefix, "_normalized"), operation = paste0(prefix, "_between_sample_normalisation"),
                outcomes = list(normalisation_applied_per_assay = list(applied, applied))))
        uxsExpect(uxsReport(name, steps(FALSE))$comments, info = name, has = "import and design 10",
            not = "between-sample normalisation 10")
        uxsExpect(uxsReport(name, steps(TRUE))$comments, info = name, has = "between-sample normalisation 10")
    }
})

test_that("no report prints source-code fields that hold nothing", {
    for (name in c("DIANN", "limpa", "LFQ", "TMT", "lipid", "metab")) {
        spec <- uxsTemplates[[name]]
        path <- system.file("reports", spec[[1L]], spec[[2L]], package = "MultiScholaR")
        lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
        expect_false(any(grepl("^(Branch|Commit|Git Timestamp): `r ", lines)), info = name)
        chunk <- Filter(function(x) grepl("^```\\{r version_information", x$header), uxsChunks(name))[[1L]]
        env <- uxsEnv(name, withr::local_tempdir())
        printed <- function(numbers) {
            env$results_data <- list(numbers = numbers)
            paste(utils::capture.output(for (e in parse(text = chunk$code)) eval(e, env)), collapse = "\n")
        }
        uxsExpect(printed(list(repository = "MultiScholaR", branch = "N/A", commit = "N/A", git_timestamp = "N/A")),
            info = name, not = c("N/A", "Branch", "Git Timestamp"))
        uxsExpect(printed(list(repository = "MultiScholaR", branch = "main", commit = "abc123", git_timestamp = "N/A")),
            info = name, has = c("Branch: main", "Source code id: abc123"), not = "N/A")
    }
})

test_that("a FASTA file the user supplied is not called a standard database", {
    text <- reportFastaText(uxsFacts(), "standard_uniprot", 20413L, NULL)
    uxsExpect(text, not = "a standard UniProt FASTA database", has = paste0("read from the headers of the supplied ",
        "FASTA file, which are in the standard UniProt format; the file holds 20413 sequences."))
})

test_that("transcriptomics: figures that were never due print nothing, and k = 0 names no W_1..W_0", {
    chunks <- uxsChunks("trx")
    one <- function(label) Filter(function(x) grepl(paste0("^```\\{r ", label, "[,}]"), x$header), chunks)[[1L]]
    env <- uxsEnv("trx", withr::local_tempdir())
    for (chunk in chunks) for (e in parse(text = chunk$code, keep.source = FALSE)) {
        if (is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]], as.name("show_figure"))) eval(e, env)
    }
    env$report_results_summary_dir <- withr::local_tempdir()
    env$summary_file <- function(...) file.path(env$report_results_summary_dir, ...)
    env$no_ruv <- TRUE
    env$export <- NULL
    env$ruv <- list()
    for (label in c("cca-panels", "ruviii-figure")) {
        header <- one(label)$header
        due <- if (grepl("eval = ", header, fixed = TRUE)) eval(parse(text = sub(", fig.cap.*$", "",
            sub("^.*eval = ", "", sub("[}]$", "", header)))), env) else TRUE
        out <- if (isTRUE(due)) utils::capture.output(for (e in parse(text = one(label)$code)) eval(e, env)) else character()
        expect_identical(out, character(), info = label)
    }
    # a figure that is due and missing is named as a sentence, not as a line of program output
    missing <- env$show_figure(file.path(env$report_results_summary_dir, "normalization_comparison_grid.png"))
    expect_s3_class(missing, "knit_asis")
    expect_identical(as.character(missing), "Figure not available: normalization_comparison_grid.png\n")
    none <- trxRuvsDescription(list(chosen = list(k = 0L)))
    expect_false(grepl("W_1..W_0", none, fixed = TRUE), info = none)
    expect_identical(trxNormRuvsStep("a", "b", 0L)$description, "TMM normalisation; no unwanted variation removed")
    expect_identical(trxNormRuvsStep("a", "b", 2L)$description, "RUVs: W_1..W_2 added to the design")
})

# The record's note on steps it can no longer name is about quality control only: a normalisation step it does not list
# was not applied (one that cannot be identified refuses the report), with or without the note.
test_that("with the note, only a missing quality-control step is not recorded", {
    note <- reportEarlierStepsNote()
    facts <- function(states, noted = TRUE) {
        folder <- withr::local_tempdir()
        # A record that starts at the design step, as the application writes it.
        record <- list(steps = lapply(states, function(state) list(state = state,
            operation = if (grepl("_raw_data_s4$", state)) "design_builder" else state)))
        if (noted) {
            record$quality_control_note <- note
            record$quality_control_unrecorded <- as.list(setdiff(c("lipid_intensity_filtered", "lipid_duplicates_resolved",
                "metab_intensity_filtered", "metab_duplicates_resolved", "trx_expression_filtered",
                "trx_duplicates_resolved"), states))
        }
        jsonlite::write_json(record, file.path(folder, "analysis_record.json"), auto_unbox = TRUE)
        reportStepFacts(folder)
    }
    omics <- list(
        lipid = list(quality = c("lipid_intensity_filtered", "lipid_duplicates_resolved"),
            other = paste0("lipid_", c("itsd_norm", "log2", "normalized", "ruv_corrected", "correlation_filtered",
                "norm_complete"))),
        metab = list(quality = c("metab_intensity_filtered", "metab_duplicates_resolved"),
            other = paste0("metab_", c("itsd_norm", "log2", "normalized", "ruv_corrected", "correlation_filtered",
                "norm_complete"))),
        trx = list(quality = c("trx_expression_filtered", "trx_duplicates_resolved"), other = "trx_ruvs"))
    for (omic in names(omics)) {
        raw <- paste0(omic, "_raw_data_s4")
        none <- facts(raw)
        expect_identical(none$note, note)
        for (state in omics[[omic]]$other) {
            expect_false(reportStep(none, state)$applied, info = state)
            expect_true(reportStep(facts(c(raw, state)), state)$applied, info = state)
        }
        for (state in omics[[omic]]$quality) {
            expect_identical(reportStep(none, state)$applied, NA, info = state)
            expect_true(reportStep(facts(c(raw, state)), state)$applied, info = state)
            expect_false(reportStep(facts(raw, noted = FALSE), state)$applied, info = state)
        }
    }
    # The sentences the three templates print from these.
    for (omic in c("lipid", "metab")) {
        none <- facts(paste0(omic, "_raw_data_s4"))
        expect_identical(reportOmicsCorrelationText(none, omic),
            "The sample-correlation filter was not applied in this analysis.")
        expect_match(reportOmicsCorrelationText(facts(paste0(omic, c("_raw_data_s4", "_correlation_filtered"))), omic),
            "The sample-correlation filter was applied.", fixed = TRUE)
        expect_match(reportOmicsIntensityText(none, omic, "lipids", "lipid"), "is not recorded", fixed = TRUE)
        expect_match(reportOmicsDuplicateText(none, omic, "lipid"), "is not recorded", fixed = TRUE)
    }
    none <- facts("trx_raw_data_s4")
    expect_match(reportOmicsDuplicateText(none, "trx", "gene"), "is not recorded", fixed = TRUE)
    expect_identical(reportStepText(none, "trx_expression_filtered", "Filtered.", "The expression filter"),
        "Whether the expression filter was applied is not recorded for this analysis.")
})

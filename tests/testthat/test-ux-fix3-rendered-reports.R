# Every report template, rendered to Word and read back as text, with: every step run; the optional steps skipped; a step
# undone; no analysis record. The records are the steps of synthetic-data runs of the application
# (tests/testdata/ux-fix3/records.json), completed by hand where a run did not have a step.

ux3_templates <- list(dia = c("proteomics", "DIANN_report.rmd"), limpa = c("proteomics", "DIANN_limpa_report.rmd"),
    lfq = c("proteomics", "LFQ_report.rmd"), tmt = c("proteomics", "TMT_report.rmd"),
    lipid = c("lipidomics", "lipidomics_report.rmd"), metab = c("metabolomics", "metabolomics_report.rmd"),
    trx = c("transcriptomics", "transcriptomics_report.rmd"))

ux3_param <- function(name, value) list(name = name, value = list(type = typeof(value), value = value, length = 1L))
ux3_step <- function(state, outcomes = list(), ..., description = "Applied") list(state = state, operation = state,
    description = description, outcomes = outcomes, parameters = unname(Map(ux3_param, names(list(...)), list(...))))

ux3_steps <- function(kind) {
    records <- jsonlite::read_json(testthat::test_path("..", "testdata", "ux-fix3", "records.json"),
        simplifyVector = FALSE)
    base <- if (kind %in% c("lfq", "tmt")) list(ux3_step("protein_s4_initial", transform = "log2(x); 0 missing"),
        ux3_step("protein_intensity_filtered"), ux3_step("duplicates_removed"), ux3_step("protein_replicate_filtered"),
        ux3_step("normalized"), ux3_step("correlation_filtered")) else records[[if (kind == "limpa") "dia" else kind]]
    names(base) <- vapply(base, `[[`, "", "state")
    if (!kind %in% c("dia", "limpa", "lfq", "tmt")) return(base)
    accession <- ux3_step("protein_accession_cleaned", list(protein_groups_before = 389L, protein_groups_after = 389L,
        cleanup_applied = TRUE), delimiter = ";", aggregation_method = "mean")
    extra <- list(intensity_filtered = ux3_step("intensity_filtered", peptides_intensity_cutoff_percentile = 1L,
            strict_mode = FALSE, min_reps_per_group = 2L, min_groups = 2L),
        protein_peptide_filtered = ux3_step("protein_peptide_filtered", num_peptides_per_protein_thresh = 2L,
            num_peptidoforms_per_protein_thresh = 2L),
        replicate_filtered = ux3_step("replicate_filtered", replicate_group_column = "group"),
        protein_accession_cleaned = accession,
        protein_intensity_filtered = ux3_step("protein_intensity_filtered"),
        duplicates_removed = ux3_step("duplicates_removed"),
        protein_replicate_filtered = ux3_step("protein_replicate_filtered"))
    if (kind %in% c("dia", "limpa")) base[names(extra)] <- extra else base$protein_accession_cleaned <- accession
    if (identical(kind, "limpa")) {
        base$protein_s4_created <- base$imputed <- base$protein_accession_cleaned <- NULL
        base$peptide_accession_cleaned <- ux3_step("peptide_accession_cleaned", list(protein_groups_before = 389L,
            protein_groups_after = 380L, cleanup_applied = TRUE))
        base$protein_dpc_quant <- ux3_step("protein_dpc_quant")
    } else if (identical(kind, "dia")) {
        base$protein_s4_created$outcomes$dropped_samples <- list("KO_[9]")
    }
    order <- c("raw_data_s4", "protein_s4_initial", "qvalue_filtered", "precursor_rollup", "intensity_filtered",
        "protein_peptide_filtered", "sample_filtered", "replicate_filtered", "peptide_accession_cleaned", "imputed",
        "protein_dpc_quant", "protein_s4_created", "protein_accession_cleaned", "protein_intensity_filtered",
        "duplicates_removed", "protein_replicate_filtered", "normalized", "correlation_filtered")
    base[intersect(order, names(base))]
}

ux3_optional <- "intensity_filtered|peptide_filtered|sample_filtered|replicate_filtered|imputed|accession_cleaned|duplicate|correlation_filtered|expression_filtered"

ux3_study <- function(kind, ruv, itsd, method, settings = character(), itsd_removed = "Yes") c("Study Parameters", "================", "", "Basic Information:",
    "-----------------", "Workflow Name: synthetic", "Description: synthetic", "", "Workflow Parameters:",
    "-------------------", "", "  Parameters from Final S4 Object:", "  --------------------------------",
    "[deAnalysisParameters]", "  formula_string = ~ 0 + group", "[normaliseBetweenSamples]",
    paste("  normalisation_method =", method), settings, "",
    if (itsd) c("ITSD Normalization:", "-------------------", "* Applied: Yes", "* Method Type: median",
        "* Aggregation: sum", paste("* ITSD Removed After Normalization:", itsd_removed), ""),
    if (ruv) c("RUV-III Batch Correction:", "-------------------------", "* Status: Applied",
        "* Grouping Variable: group", "* k value: 2", "* Control features: 30", ""),
    if (kind %in% c("dia", "lfq", "tmt")) c("Protein Accession Cleanup:", "--------------------------",
        "Cleanup Applied: Yes", "Delimiter Used: ;", "Aggregation Method: mean", "Proteins Before Cleanup: 389",
        "Proteins After Cleanup: 389", ""),
    # the settings groups the writer appends; one has the title of an earlier section
    "Additional Configuration Parameters:", "-----------------------------------", "Protein Accession Cleanup:",
    "  Delimiter: ;", "", "Contrasts:", "----------", "  KO_vs_WT=groupKO-groupWT")

ux3_render <- function(kind, scenario, ruv = FALSE, itsd = FALSE, method = "cyclicloess", steps = NULL,
                       record = !scenario %in% c("norecord", "failedrecord", "readonly"), settings = character(), da = TRUE,
                       itsd_removed = "Yes", rich = FALSE, study = ux3_study, model = NULL) {
    spec <- ux3_templates[[kind]]
    omic <- spec[[1L]]
    root <- tempfile("ux3-")
    paths <- list(base_dir = root)
    for (name in c("results_dir", "results_summary_dir", "publication_graphs_dir", "time_dir", "qc_dir",
        "da_output_dir", "pathway_dir", "feature_qc_dir", "protein_qc_dir")) paths[[name]] <- file.path(root, name)
    paths$source_dir <- file.path(root, "scripts", omic)
    paths$qc_figures_dir <- file.path(paths$results_summary_dir, "QC_figures")
    paths$publication_figures_dir <- file.path(paths$results_summary_dir, "Publication_figures")
    paths$publication_tables_dir <- file.path(paths$results_summary_dir, "Publication_tables")
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    writeLines(study(kind, ruv, itsd, method, settings, itsd_removed), file.path(paths$source_dir, "study_parameters.txt"))
    # the result table a differential analysis writes (a project without a record is an older one that has results)
    if (da) file.create(file.path(paths$da_output_dir,
        if (identical(kind, "trx")) "de_results_KO_vs_WT.csv" else "da_proteins_long_annot.xlsx"))
    runs <- paste0(rep(c("KO_", "WT_"), each = 3L), 1:3)
    # a design with two assays, technical replicates and an enrichment result folder
    if (rich) {
        cat(c("", "Assay Information:", "-------------------", "* Number of Assays: 2", "* Assay Names: LCMS_Pos, LCMS_Neg"),
            file = file.path(paths$source_dir, "study_parameters.txt"), sep = "\n", append = TRUE)
        dir.create(file.path(paths$publication_figures_dir, "Enrichment_Plots"))
        writeLines("plot", file.path(paths$publication_figures_dir, "Enrichment_Plots", "terms.txt"))
    }
    utils::write.table(data.frame(Run = runs, group = rep(c("KO", "WT"), each = 3L), replicates = rep(1:3, 2L),
        tech_rep_group = if (rich) rep(runs[c(1L, 2L, 4L, 5L)], c(2L, 1L, 2L, 1L)) else runs), file.path(paths$source_dir, "design_matrix.tab"), sep = "\t", quote = FALSE,
        row.names = FALSE)
    if (record) {
        steps <- steps %||% ux3_steps(kind)
        if (ruv && kind != "trx") {
            state <- switch(kind, lipid = "lipid_ruv_corrected", metab = "metab_ruv_corrected", "ruv_corrected")
            steps[[state]] <- ux3_step(state, list(ruv_applied = TRUE, k = 2L, negative_control_percentage = 10,
                negative_control_count = 30L))
        }
        if (scenario == "skipped") steps <- lapply(steps, function(step) {
            if (grepl(ux3_optional, step$state)) step$outcomes$skipped <- TRUE
            step
        })
        if (scenario == "undone") steps <- steps[!grepl(ux3_optional, names(steps))]
        analyses <- list(differential_abundance = list(model = model %||% list(model = if (kind == "trx") "edgeR_QL" else "limma",
            eBayes_trend = TRUE, eBayes_robust = TRUE, treat_applied = FALSE)))
        if (!da || scenario == "stopped") analyses <- NULL
        if (scenario == "refused") {
            reason <- "the difference between KO and WT cannot be separated from the batch"
            line <- paste0("The comparison KO_vs_WT was not tested: ", reason, ".")
            analyses <- list(differential_abundance = list(operation = paste0(omic, "_da_contrast"),
                model = list(model = "limma", not_estimable = list(list(comparison = "KO_vs_WT", reason = reason))),
                results = list(), failures = list(list(contrast = "KO_vs_WT", assay = "LCMS_Pos", error = line),
                    list(contrast = "Other", assay = "LCMS_Pos", error = "no residual degrees of freedom"))))
        }
        jsonlite::write_json(Filter(length, list(omic_type = omic, steps = unname(steps), analyses = analyses)),
            file.path(paths$source_dir, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
    }
    if (scenario == "failedrecord") file.create(file.path(paths$source_dir, ".report_without_record"))
    template <- system.file("reports", omic, spec[[2L]], package = "MultiScholaR")
    if (!nzchar(template)) template <- testthat::test_path("..", "..", "inst", "reports", omic, spec[[2L]])
    file.copy(template, file.path(paths$source_dir, spec[[2L]]))
    # a folder that takes no new file holds no marker: the render is told by the option
    if (scenario == "readonly") withr::local_options(MultiScholaR.report_without_record = paths$source_dir)
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    on.exit(if (had) assign("project_dirs", old, envir = .GlobalEnv) else rm("project_dirs", envir = .GlobalEnv))
    assign("project_dirs", stats::setNames(list(paths), omic), envir = .GlobalEnv)
    out <- NULL
    log <- utils::capture.output(suppressWarnings(suppressMessages(
        out <- RenderReport(omic, "synthetic", rmd_filename = spec[[2L]], output_format = "word_document"))))
    if (is.null(out)) return(structure(character(), log = utils::tail(log, 30L)))
    plain <- tempfile(fileext = ".md")
    rmarkdown::pandoc_convert(normalizePath(out), to = "plain", output = plain, options = "--wrap=none")
    lines <- readLines(plain, warn = FALSE, encoding = "UTF-8")
    if (nzchar(Sys.getenv("UX3_PRINT"))) cat(paste0("UX3|", kind, "-", scenario, "| ", lines[nzchar(trimws(lines))]),
        sep = "\n")
    lines
}

ux3_clean <- function(lines, label) {
    expect_true(length(lines) > 0L, info = paste(c(label, attr(lines, "log")), collapse = "\n"))
    text <- paste(lines, collapse = "\n")
    for (bad in c("'NA'", "\u2018NA\u2019", "''", "\u2018\u2019", "\"\"", "\u201c\u201d", "\\bNULL\\b", "= NA\\b", ": NA\\b",
        "\\ba adjusted\\b", "\\(not recorded\\)%", "Error running")) {
        expect_false(grepl(bad, text, perl = TRUE), info = paste(label, "has", bad, ":",
            paste(grep(bad, lines, value = TRUE, perl = TRUE), collapse = " / ")))
    }
    sentences <- trimws(unlist(strsplit(lines[nzchar(trimws(lines))], "(?<=[.])\\s+(?=[A-Z])", perl = TRUE)))
    sentences <- sentences[nchar(sentences) > 60L]
    expect_identical(unique(sentences[duplicated(sentences)]), character(), info = label)
}

for (kind in names(ux3_templates)) for (scenario in c("all", "skipped", "undone", "norecord")) {
    # a transcriptomics report is not rendered without its record
    if (kind == "trx" && scenario == "norecord") next
    local({
        kind <- kind
        scenario <- scenario
        test_that(paste("rendered report:", kind, scenario), ux3_clean(ux3_render(kind, scenario),
            paste(kind, scenario)))
    })
}

test_that("rendered report: RUV-III, internal standards and no normalisation", {
    for (kind in c("dia", "lfq", "tmt", "limpa")) {
        ux3_clean(ux3_render(kind, "all", ruv = TRUE), paste(kind, "ruv"))
    }
    for (kind in c("lipid", "metab")) ux3_clean(ux3_render(kind, "all", ruv = TRUE, itsd = TRUE), paste(kind, "ruv"))
    for (kind in names(ux3_templates)) ux3_clean(ux3_render(kind, "all", method = "none"), paste(kind, "none"))
})

test_that("rendered report: transcriptomics with manual RUVs and with k = 0", {
    steps <- ux3_steps("trx")
    manual <- steps
    manual$trx_ruvs$outcomes[c("ruv_mode", "percentage_min", "percentage_max", "percentage_step", "k_penalty_weight",
        "max_acceptable_k", "separation_score", "composite_score")] <- NULL
    manual$trx_ruvs$outcomes$ruv_mode <- "manual"
    ux3_clean(ux3_render("trx", "all", steps = manual), "trx manual")
    ux3_clean(ux3_render("trx", "undone", steps = manual), "trx manual, filter undone")
    zero <- steps
    design <- Filter(function(option) !identical(option$id, "none"), MultiScholaR:::omicGuiRuvTableTrx()$options)[[1L]]
    zero$trx_ruvs$outcomes <- list(k = 0L, ruv_applied = FALSE, ruv_design = design$id,
        ruv_k_rule = names(MultiScholaR:::omicGuiRuvKRules())[[1L]], ruv_not_applied_reason = "the rule found no factor")
    ux3_clean(ux3_render("trx", "all", steps = zero), "trx k = 0")
})

test_that("the accession paragraph reads the record, and a returning heading does not empty the first section", {
    for (kind in c("dia", "lfq", "tmt")) for (record in c(TRUE, FALSE)) {
        text <- paste(ux3_render(kind, if (record) "all" else "norecord"), collapse = " ")
        expect_match(text, "separated by .;. delimiters", info = paste(kind, record))
        expect_match(text, "using the .mean. method", info = paste(kind, record))
        expect_match(text, "did not change \\(389\\)", info = paste(kind, record))
    }
})

test_that("the DIA report names the samples the roll-up left out", {
    text <- paste(ux3_render("dia", "all"), collapse = " ")
    expect_match(text, "One sample had too few peptides to quantify at the protein roll-up", fixed = TRUE)
    expect_match(text, "KO_[9]", fixed = TRUE)
})

test_that("a DIA report without a record does not state the roll-up or the batch checks as facts", {
    text <- paste(ux3_render("dia", "norecord"), collapse = " ")
    expect_match(text, "How protein quantities were calculated is not recorded", fixed = TRUE)
    expect_match(text, "Which batch-effect checks were run is not recorded", fixed = TRUE)
    expect_no_match(text, "were checked for batch effects")
    for (kind in c("lfq", "tmt", "limpa")) {
        text <- paste(ux3_render(kind, "norecord"), collapse = " ")
        expect_match(text, "Which batch-effect checks were run is not recorded", fixed = TRUE, info = kind)
        expect_no_match(text, "were checked for batch effects", info = kind)
    }
})

test_that("Figure 1 claims no between-sample normalisation when the method is not recorded", {
    for (kind in c("lfq", "tmt")) {
        text <- paste(ux3_render(kind, "all", method = "N/A", ruv = TRUE), collapse = " ")
        expect_match(text, "its method is not recorded", fixed = TRUE, info = kind)
        expect_no_match(text, "after between-sample normalisation", info = kind)
    }
})

test_that("RUVs on genes: \"filtered\" only when the expression filter is recorded as applied", {
    applied <- paste(ux3_render("trx", "all"), collapse = " ")
    undone <- paste(ux3_render("trx", "undone"), collapse = " ")
    expect_match(applied, "percentage of the filtered genes", fixed = TRUE)
    expect_match(undone, "percentage of the genes", fixed = TRUE)
    expect_no_match(undone, "filtered genes")
})

test_that("the import transformation sentence follows the recorded transformation", {
    facts <- function(transform) list(complete = TRUE, states = "protein_s4_initial",
        steps = list(ux3_step("protein_s4_initial", transform = transform)))
    expect_match(MultiScholaR:::reportImportLog2Text(facts("log2(x); 0 missing")), "zero was read as a missing value")
    old <- MultiScholaR:::reportImportLog2Text(facts("log2(x + 1)"))
    expect_match(old, "1 was added", fixed = TRUE)
    expect_no_match(old, "missing")
})

test_that("internal standards without a record are not recorded; eBayes settings come from the record", {
    for (kind in c("lipid", "metab")) {
        none <- paste(ux3_render(kind, "norecord"), collapse = " ")
        expect_match(none, "Whether internal standard normalisation was applied is not recorded", fixed = TRUE)
        all <- paste(ux3_render(kind, "all"), collapse = " ")
        expect_match(all, "A trended and robust empirical Bayes analysis was performed", fixed = TRUE)
        expect_no_match(all, "trended and robust settings is not recorded")
    }
})

test_that("the metabolomics publication copy takes the significant-metabolite counts", {
    root <- tempfile("ux3-copy-")
    paths <- list(base_dir = root)
    for (name in c("source_dir", "results_dir", "results_summary_dir", "publication_graphs_dir", "time_dir", "qc_dir",
        "da_output_dir", "pathway_dir", "feature_qc_dir", "protein_qc_dir")) paths[[name]] <- file.path(root, name)
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    counts <- file.path(paths$publication_graphs_dir, "NumSigDeMolecules")
    dir.create(counts)
    writeLines("contrast\tup_regulated\tdown_regulated", file.path(counts, "metabolites_num_sig_de_molecules.tab"))
    testthat::local_mocked_bindings(getProjectPaths = function(...) paths, .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(copyToResultsSummary("metabolomics", "ux3",
        force = TRUE))))
    expect_true(file.exists(file.path(paths$results_summary_dir, "Publication_tables",
        "da_metabolomics_num_sig_de_molecules.tab")))
})

# The configuration copy a project holds has a default for every step, run or not. These are the sections of the shipped
# config.ini as the settings writer prints them for a run that recorded no RUV-III k, with values no report would state
# by chance.
ux3_default_settings <- function() {
    ini <- system.file("config", "config.ini", package = "MultiScholaR")
    if (!nzchar(ini)) ini <- testthat::test_path("..", "..", "inst", "config", "config.ini")
    sections <- list()
    name <- NULL
    for (line in trimws(readLines(ini, warn = FALSE))) {
        if (grepl("^\\[.*\\]$", line)) {
            name <- gsub("^\\[|\\]$", "", line)
        } else if (!is.null(name) && grepl("^[A-Za-z_0-9]+\\s*=", line)) {
            sections[[name]][[trimws(sub("=.*$", "", line))]] <- trimws(sub("^[^=]*=", "", line))
        }
    }
    distinct <- c(peptides_intensity_cutoff_percentile = "17.37", peptides_proportion_of_samples_below_cutoff = "0.8317",
        peptides_per_sample_cutoff = "4321", peptides_per_protein_cutoff = "9173", peptidoforms_per_protein_cutoff = "8263",
        groupwise_percentage_cutoff = "67.19", max_groups_percentage_cutoff = "68.23",
        proteins_intensity_cutoff_percentile = "13.57", metabolites_intensity_cutoff_percentile = "19.31",
        metabolites_proportion_of_samples_below_cutoff = "0.7129", lipids_intensity_cutoff_percentile = "23.41",
        lipids_proportion_of_samples_below_cutoff = "0.6143", ruv_number_k = "77")
    sections <- lapply(sections, function(section) {
        hit <- intersect(names(section), names(distinct))
        section[hit] <- distinct[hit]
        section
    })
    sections <- MultiScholaR:::studyParameterUsedValues(sections,
        list(normaliseBetweenSamplesFn = list(normalisation_method = "none")))
    lines <- lapply(sections, function(section) sprintf("  %s = %s", names(section), unlist(section)))
    # the first lines belong to the [normaliseBetweenSamples] section the study file has already opened
    c(lines$normaliseBetweenSamples, unlist(lapply(setdiff(names(lines), c("deAnalysisParameters",
        "normaliseBetweenSamples")), function(section) c(paste0("[", section, "]"), lines[[section]]))))
}

# The record of a run whose between-sample normalisation was "none" and that ran no RUV-III: as the application
# records it, the protein normalisation step holds `ruv_k` as NA.
ux3_without_normalisation <- function(steps) lapply(steps, function(step) {
    if (identical(step$state, "normalized")) {
        step$operation <- "normalization-ruv"
        step$parameters <- c(step$parameters, list(ux3_param("ruv_k", NA)))
    }
    step$parameters <- lapply(step$parameters, function(parameter) {
        if (parameter$name %in% c("norm_method", "normalisation_method")) ux3_param(parameter$name, "none") else parameter
    })
    if (!is.null(step$outcomes$norm_method)) step$outcomes$norm_method <- "none"
    step
})

test_that("a run without RUV-III, normalisation, imputation or filters prints no default and no unused value", {
    settings <- ux3_default_settings()
    expect_false(any(grepl("ruv_number_k|cyclicloess", settings)))
    for (kind in setdiff(names(ux3_templates), "trx")) for (scenario in c("skipped", "undone")) {
        lines <- ux3_render(kind, scenario, method = "none", settings = settings,
            steps = ux3_without_normalisation(ux3_steps(kind)))
        ux3_clean(lines, paste(kind, scenario, "defaults"))
        text <- paste(lines, collapse = "\n")
        for (bad in c("default shown", "ruv_number_k", "cyclicloess", "17\\.37", "0\\.8317", "\\b4321\\b", "\\b9173\\b",
            "\\b8263\\b", "67\\.19", "68\\.23", "13\\.57", "19\\.31", "0\\.7129", "23\\.41", "0\\.6143")) {
            expect_false(grepl(bad, text), info = paste(kind, scenario, "has", bad, ":",
                paste(grep(bad, lines, value = TRUE), collapse = " / ")))
        }
    }
})

# A project without a differential analysis (every comparison refused, never run, or removed by a new import, an undo or a
# new normalisation): no result table and no DA block in the record.
ux3_da_claims <- c("Differential (abundance|expression)[^.]*(was|were) (tested|performed)", "lmFit", "edgeR quasi",
    "adjusted p-value", "[Vv]olcano", "[Ee]nrichment", "[Ss]ignificant(ly)? (differentially|terms|proteins|lipids|metabolites)", "called significant",
    "empirical Bayes", "fold-change threshold",
    "contrast table", "differential abundance model", "differential abundance results",
    "differential expression model", "differential expression results")

for (kind in names(ux3_templates)) for (record in c(TRUE, FALSE)) {
    if (kind == "trx" && !record) next
    local({
        kind <- kind
        record <- record
        label <- paste(kind, if (record) "with a record" else "without a record")
        test_that(paste("a project without a differential analysis claims none:", label), {
            lines <- ux3_render(kind, "all", record = record, da = FALSE)
            expect_true(length(lines) > 0L, info = paste(c(label, attr(lines, "log")), collapse = "\n"))
            text <- paste(lines, collapse = " ")
            expect_true(grepl("No differential analysis result is in this project", text, fixed = TRUE), info = label)
            for (claim in ux3_da_claims) {
                expect_false(grepl(claim, text, perl = TRUE), info = paste(label, "has", claim, ":",
                    paste(grep(claim, lines, value = TRUE, perl = TRUE), collapse = " / ")))
            }
        })
        test_that(paste("a project with result tables keeps the differential analysis text:", label), {
            text <- paste(ux3_render(kind, "all", record = record), collapse = " ")
            expect_false(grepl("No differential analysis result is in this project", text, fixed = TRUE), info = label)
        })
    })
}

test_that("a report made because the record could not be made states no setting it does not know", {
    skip_if_not(rmarkdown::pandoc_available())
    definite <- c("RUV-III (batch )?correction was not applied", "with no RUV-III correction",
        "No correction for unwanted variation was applied", "no correction for unwanted variation was applied",
        "tested for any difference from zero", "q-values less than [0-9]", "below 0\\.05", "< 0\\.05",
        "were retained in the dataset", "edgeR quasi-likelihood", "estimated as q-values",
        "residual degrees of freedom (were|was) [0-9]", "is exported beside this report")
    for (kind in names(ux3_templates)) {
        lines <- ux3_render(kind, "failedrecord", itsd = kind %in% c("lipid", "metab"))
        ux3_clean(lines, paste(kind, "without a record"))
        text <- paste(lines, collapse = " ")
        for (claim in definite) expect_false(grepl(claim, text, perl = TRUE), info = paste(kind, "states:",
            paste(grep(claim, lines, value = TRUE, perl = TRUE), collapse = " / ")))
        expect_match(text, "not recorded", info = kind)
        if (kind != "trx") expect_match(text, "residual degrees of freedom of the model are not recorded", info = kind)
    }
})

test_that("internal standards whose removal is not recorded are not reported as retained", {
    skip_if_not(rmarkdown::pandoc_available())
    for (kind in c("lipid", "metab")) {
        text <- paste(ux3_render(kind, "record", itsd = TRUE, itsd_removed = "Not recorded",
            steps = c(ux3_steps(kind), list(itsd = ux3_step(paste0(kind, "_itsd_normalisation"), list(itsd_applied = TRUE))))), collapse = " ")
        expect_match(text, "Whether internal standard features were removed is not recorded", info = kind)
        expect_false(grepl("were retained in the dataset", text), info = kind)
    }
})

test_that("the settings writer does not turn an unknown ITSD removal into No", {
    args <- list(ITSDNormalization = list(applied = TRUE))
    object <- methods::new("MetaboliteAssayData", metabolite_data = list(a = data.frame(id = "m1", S1 = 1)),
        metabolite_id_column = "id", annotation_id_column = "id", database_identifier_type = "x",
        internal_standard_regex = "IS", design_matrix = data.frame(Run = "S1", group = "A"), sample_id = "Run",
        group_id = "group", technical_replicate_id = "Run", args = args)
    params <- suppressMessages(MultiScholaR:::extractMetabS4Params(object))
    expect_true(is.na(params$itsd_normalization$removed_after_norm))
})

test_that("a report made without the record of a project with no differential analysis claims none", {
    skip_if_not(rmarkdown::pandoc_available())
    for (kind in names(ux3_templates)) {
        text <- paste(ux3_render(kind, "failedrecord", da = FALSE), collapse = " ")
        expect_match(text, "No differential analysis result is in this project", info = kind)
        expect_false(grepl("residual degrees of freedom|technical replicates were modelled", text), info = kind)
    }
})

test_that("without the record, two assays, technical replicates and RUV: no rule, test or check is stated as known", {
    skip_if_not(rmarkdown::pandoc_available())
    claims <- c("q-value \\(Storey, 2002\\) was below", "clusterProfiler R package", "simulat", "dpcDE", "samples were checked for batch effects using", "correction was not applied", "covariates of the differential")
    for (kind in names(ux3_templates)) for (ruv in c(FALSE, TRUE)) {
        lines <- ux3_render(kind, "failedrecord", ruv = ruv, rich = TRUE)
        ux3_clean(lines, paste(kind, "rich without a record"))
        text <- paste(lines, collapse = " ")
        for (claim in claims) {
            expect_false(grepl(claim, text, perl = TRUE), info = paste(kind, ruv, "states:",
                paste(grep(claim, lines, value = TRUE, perl = TRUE), collapse = " / ")))
        }
        if (kind == "limpa") expect_false(grepl("lmFit|eBayes|TREAT", text), info = kind)
        if (kind %in% c("dia", "limpa", "lfq", "tmt")) expect_match(text,
            "the term family and the significance rule are not recorded", info = kind)
        if (kind %in% c("lipid", "metab")) expect_match(text, "Which batch-effect checks were run is not recorded", info = kind)
    }
})

test_that("a marker left beside a record does not speak for the report", {
    folder <- withr::local_tempdir()
    file.create(file.path(folder, ".report_without_record"))
    expect_true(MultiScholaR:::reportMadeWithoutRecord(folder))
    writeLines("{}", file.path(folder, "analysis_record.json"))
    expect_false(MultiScholaR:::reportMadeWithoutRecord(folder))
    expect_identical(MultiScholaR:::daResidualDfReportParagraph(folder, "proteins"), "")
})

# DIA with limpa: the record names the quantification engine and the RUV step in one of its two modes.
ux3_limpa_steps <- function(mode) c(ux3_steps("limpa"), list(ux3_step("protein_dpc_quant", list(engine = "limpa")),
    ux3_step("protein_ruv_covariates", list(k = 2L, percentage_as_neg_ctrl = 10, control_count = 30L,
        replicate_structure = "group", ruv_mode = mode))))

ux3_no_da_claims <- c("processed and tested for differential", "differential abundance model", "differential expression model",
    "differential model", "modelled as a block", "replicates were averaged", "lmFit", "dpcDE")

test_that("without a differential analysis, two assays, technical replicates and RUV claim none", {
    skip_if_not(rmarkdown::pandoc_available())
    methods <- paste("Unwanted variation was estimated with RUV-III, using group as replicate sets and all features as",
        "negative controls. 2 factor(s) were used (rule) and included as covariates in the differential model fitted to",
        "the uncorrected values; the corrected matrix was used for figures and export only. Standard errors: s. Test: t.")
    design_section <- c("", "Unwanted variation (RUV):", "-------------------------", paste("* Methods text:", methods))
    check <- function(lines, label) {
        text <- paste(lines, collapse = " ")
        expect_true(grepl("No differential analysis result is in this project", text, fixed = TRUE), info = label)
        for (claim in c(ux3_da_claims, ux3_no_da_claims)) expect_false(grepl(claim, text, perl = TRUE),
            info = paste(label, "has", claim, ":", paste(grep(claim, lines, value = TRUE, perl = TRUE), collapse = " / ")))
    }
    for (kind in names(ux3_templates)) for (ruv in c(FALSE, TRUE)) {
        check(ux3_render(kind, "failedrecord", ruv = ruv, rich = TRUE, da = FALSE), paste(kind, ruv, "without the record"))
        check(ux3_render(kind, "all", ruv = ruv, rich = TRUE, da = FALSE), paste(kind, ruv, "with a record"))
        # the transcriptomics report is not made for a project without any record
        if (kind != "trx") check(ux3_render(kind, "norecord", ruv = ruv, rich = TRUE, da = FALSE), paste(kind, ruv, "older project"))
    }
    for (mode in c("covariates", "correction")) check(ux3_render("limpa", "all", rich = TRUE, da = FALSE,
        steps = ux3_limpa_steps(mode)), paste("limpa", mode))
    expect_identical(MultiScholaR:::reportRuvDesignWithoutDa(methods), paste("Unwanted variation was estimated with RUV-III,",
        "using group as replicate sets and all features as negative controls. 2 factor(s) were used (rule)."))
})

test_that("a readable record without a differential analysis decides, whatever files are left in the folder", {
    root <- withr::local_tempdir()
    paths <- list(da_output_dir = root)
    file.create(file.path(root, "da_proteins_long_annot.xlsx"))
    expect_true(MultiScholaR:::reportHasDa(root, paths, "proteomics"))
    writeLines('{"analyses": {}}', file.path(root, "analysis_record.json"))
    expect_false(MultiScholaR:::reportHasDa(root, paths, "proteomics"))
})

test_that("comparisons that could not be estimated are no result, and a failure without an assay keeps its reason", {
    root <- withr::local_tempdir()
    paths <- list(da_output_dir = root)
    writeLines(paste0('{"analyses": {"differential_abundance": {"model": {"not_estimable": [{"comparison": "A_vs_B", ',
        '"reason": "no samples"}]}, "results": []}}}'), file.path(root, "analysis_record.json"))
    expect_false(MultiScholaR:::reportHasDa(root, paths, "proteomics"))
    writeLines(paste0('{"analyses": {"differential_abundance": {"model": {}, "results": [], "failures": [',
        '{"contrast": "A_vs_B", "error": "too few values"}]}}}'), file.path(root, "analysis_record.json"))
    text <- MultiScholaR:::reportNoDaText(root)
    expect_match(text, "The comparison A_vs_B was not tested: too few values", fixed = TRUE)
    expect_no_match(text, "NA")
})

for (kind in names(ux3_templates)) local({
    kind <- kind
    test_that(paste("a run in which every comparison was refused is no result and names each with its reason:", kind), {
        skip_if_not(rmarkdown::pandoc_available())
        lines <- ux3_render(kind, "refused", da = FALSE)
        expect_true(length(lines) > 0L, info = paste(c(kind, attr(lines, "log")), collapse = "\n"))
        text <- paste(lines, collapse = " ")
        expect_true(grepl("No differential analysis result is in this project", text, fixed = TRUE), info = kind)
        expect_match(text, "comparison KO_vs_WT was not tested: the difference between KO and WT cannot be separated", info = kind)
        expect_match(text, "comparison Other (assay LCMS_Pos) was not tested: no residual degrees of freedom", fixed = TRUE, info = kind)
        for (claim in ux3_da_claims) expect_false(grepl(claim, text, perl = TRUE), info = paste(kind, "has", claim))
    })
})

# Every optional or undoable step, in its three cases. Applied: the record lists the step. Never applied, and applied
# then undone: the record does not list it (undo takes the step out of the record, so the two records are the same), and
# the settings file may still hold the step's settings.
ux3_stale_study <- function(kind, ruv, itsd, ...) {
    lines <- ux3_study(kind, FALSE, itsd, "quantile")
    filters <- c("[removeRowsWithMissingValuesPercent]", "  groupwise_percentage_cutoff = 60",
        "  max_groups_percentage_cutoff = 60", "  proteins_intensity_cutoff_percentile = 1",
        "[srlQvalueProteotypicPeptideClean]", "  qvalue_threshold = 0.01", "[filterMinNumPeptidesPerSample]",
        "  peptides_per_sample_cutoff = 500")
    sections <- c("Log Transformation:", "------------------", "* Applied: Yes", "* Offset: 1", "",
        "Between-Sample Normalization:", "-----------------------------", "* Method: quantile", "",
        "Automatic RUV Optimization Results:", "-----------------------------------", "* Best percentage: 40.0%",
        "* Best k value: 2", "", "Sample removal:", "---------------", "* Samples removed: KO_9 (group KO)",
        "* Methods text: At the sample quality check the analyst removed 1 sample(s) before normalisation, namely KO_9.",
        "", "Unwanted variation (RUV):", "-------------------------", "* Methods text: Stale RUV methods text.", "",
        "Assay Information:", "-------------------", "* Number of Assays: 1", "* Assay Names: LCMS_Pos", "")
    at <- grep("^Additional Configuration", lines)
    append(append(lines, filters, grep("formula_string", lines)), sections, at - 1L + length(filters))
}
ux3_lipid_steps <- function(kind) {
    steps <- ux3_steps(kind)
    operation <- function(name) paste0(kind, "_", name)
    steps$itsd <- ux3_step(operation("itsd_normalisation"), list(itsd_applied = TRUE))
    steps$ruv <- ux3_step(operation("ruv"), list(ruv_applied = TRUE, k = 2L, negative_control_percentage = 10,
        negative_control_count = 30L))
    steps
}
# state (or operation) = what the report says when the record does not list it
ux3_unrun <- function(kind) {
    lipid <- c(intensity_filtered = "The intensity filter was not applied", duplicates_resolved = "resolution of duplicate rows was not applied",
        itsd_normalisation = "Internal standard normalisation was not applied",
        log2 = "original intensity scale without log transformation",
        between_sample_normalisation = "No between-sample normalisation was applied",
        ruv = "RUV-III batch correction was not applied", correlation_filtered = "sample-correlation filter was not applied")
    protein <- c(protein_accession_cleaned = "Protein accession cleanup was not applied", duplicates_removed = "Duplicate Removal was not applied",
        protein_intensity_filtered = "protein missing-value filter was not applied", protein_replicate_filtered = "protein replicate filter was not applied")
    peptide <- c(qvalue_filtered = "q-value and proteotypic peptide filter was not applied", intensity_filtered = "peptide intensity filter was not applied",
        protein_peptide_filtered = "minimum-peptide filter on proteins was not applied", sample_filtered = "sample quality filter was not applied",
        replicate_filtered = "peptide replicate filter was not applied", imputed = "Imputation of missing peptide values from technical replicates was not applied",
        correlation_filtered = "sample-correlation filter was not applied")
    switch(kind, lfq = , tmt = c(protein, correlation_filtered = "sample-correlation filter was not applied"),
        dia = c(peptide, protein), # the limpa route words only the steps it has; the others are not mentioned (the claims below)
        limpa = c(peptide[c("qvalue_filtered", "correlation_filtered")], peptide_accession_cleaned = "Peptide accession cleanup was not applied"),
        trx = c(expression_filtered = "expression filter was not applied", duplicates = "resolution of duplicate rows was not applied"),
        lipid = lipid, metab = lipid)
}
ux3_claims <- c("were removed using q-value", "Protein accessions were cleaned", "Duplicate protein entries were removed",
    "filtered on missing values", "Samples with fewer than 500", "one replicate across all groups", "ITSD\\) normalisation was applied",
    "transformed as log2", "Between-sample normalisation was performed using the .quantile", "\\(RUVIII-C\\) method was used",
    "analyst removed 1 sample", "Stale RUV methods text", "40.0%")

for (kind in names(ux3_templates)) local({
    kind <- kind
    lipid <- kind %in% c("lipid", "metab")
    test_that(paste("a step is reported as done only when the record lists it:", kind), {
        skip_if_not(rmarkdown::pandoc_available())
        render <- function(steps, stale) {
            lines <- ux3_render(kind, "all", itsd = lipid, steps = steps, study = if (stale) ux3_stale_study else ux3_study)
            expect_true(length(lines) > 0L, info = paste(c(kind, attr(lines, "log")), collapse = "\n"))
            paste(lines, collapse = " ")
        }
        unrun <- ux3_unrun(kind)
        all_steps <- if (lipid) ux3_lipid_steps(kind) else ux3_steps(kind)
        # the limpa report is the one whose record names the quantification engine: that step is always there
        if (kind == "limpa") all_steps$protein_dpc_quant <- ux3_step("protein_dpc_quant", list(engine = "limpa"))
        first <- if (kind == "limpa") c("raw_data_s4", "protein_dpc_quant") else 1L
        listed <- function(name) which(endsWith(vapply(all_steps, `[[`, "", "operation"), name) |
            endsWith(vapply(all_steps, `[[`, "", "state"), name))
        # applied: nothing the record lists is said not to have run
        text <- render(all_steps, FALSE)
        # (the record of the DIA fixture lists imputation as skipped, which reads "not applied")
        for (name in setdiff(names(unrun), "imputed")) if (length(listed(name))) expect_false(grepl(unrun[[name]], text), info = paste(kind, "applied", name))
        # never applied: the import alone
        text <- render(all_steps[first], TRUE)
        for (name in names(unrun)) expect_true(grepl(unrun[[name]], text), info = paste(kind, "never applied", name))
        # a proteomics report is made only after normalisation, so its normalisation and RUV step is always listed
        claims <- if (lipid || kind == "trx") ux3_claims else if (kind == "limpa") setdiff(ux3_claims, "40.0%") else
            setdiff(ux3_claims, c("Between-sample normalisation was performed using the .quantile", "\\(RUVIII-C\\) method was used",
                "Stale RUV methods text", "40.0%"))
        for (claim in claims) expect_false(grepl(claim, text), info = paste(kind, "never applied, states:", claim))
        # applied then undone: one step at a time
        for (name in names(unrun)) if (length(listed(name))) {
            text <- render(all_steps[-listed(name)], TRUE)
            expect_true(grepl(unrun[[name]], text), info = paste(kind, "undone", name))
        }
    })
})

test_that("without a marker file, the option alone tells a package template that the record is missing", {
    skip_if_not(rmarkdown::pandoc_available())
    for (kind in c("dia", "lipid")) {
        lines <- ux3_render(kind, "readonly")
        ux3_clean(lines, paste(kind, "told by the option"))
        expect_match(paste(lines, collapse = " "), "not recorded", info = kind)
        expect_false(grepl("q-value \\(Storey, 2002\\) was below", paste(lines, collapse = " ")), info = kind)
        expect_false(grepl("trended and robust empirical Bayes analysis was performed", paste(lines, collapse = " ")),
            info = kind)
    }
})

# A proteomics report: what is in force after RUV was left out, reverted and normalised again without it, normalised
# with "none", or left without the correlation filter. The settings file may still hold the earlier choices.
ux3_in_force <- function(kind, ruv = FALSE, method = "cyclicloess", correlation = TRUE) {
    steps <- ux3_steps(kind)
    steps$correlation_filtered <- if (correlation) ux3_step("correlation_filtered", threshold = 0.5)
    if (kind == "limpa") {
        steps$normalized <- NULL
        steps$protein_dpc_quant <- ux3_step("protein_dpc_quant", list(engine = "limpa"))
        steps$protein_normalised <- list(state = "protein_normalised", operation = "protein_between_sample_normalisation",
            description = "Normalised", outcomes = list(norm_method = method), parameters = list())
        steps$ruv_covariates <- list(state = "ruv_covariates", operation = "protein_ruv_covariates",
            description = "Covariates", outcomes = if (ruv) list(ruv_applied = TRUE, ruv_mode = "covariates", k = 2L,
                percentage_as_neg_ctrl = 10, control_count = 30L) else list(ruv_applied = FALSE, ruv_mode = "none"),
            parameters = list())
        return(steps[!vapply(steps, is.null, logical(1))])
    }
    steps$normalized <- NULL
    state <- if (ruv) "ruv_corrected" else "normalized"
    final <- list(state = state, operation = "normalization-ruv", description = "Normalised",
        outcomes = if (ruv) list(ruv_applied = TRUE, k = 2L, negative_control_percentage = 10, negative_control_count = 30L) else
            list(ruv_applied = FALSE), parameters = unname(Map(ux3_param, c("norm_method", "ruv_mode"),
            list(method, if (ruv) "manual" else "skip"))))
    at <- match("correlation_filtered", names(steps), nomatch = length(steps) + 1L)
    steps <- append(steps, stats::setNames(list(final), state), at - 1L)
    steps[!vapply(steps, is.null, logical(1))]
}
# the settings file as a first run with quantile normalisation, RUV and the correlation filter left it
ux3_earlier_study <- function(kind, ...) c(ux3_stale_study(kind, FALSE, FALSE), "RUV-III Batch Correction:",
    "-------------------------", "* Status: Applied", "* Grouping Variable: group", "* k value: 2",
    "* Control features: 30", "")

for (kind in c("dia", "limpa", "lfq", "tmt")) local({
    kind <- kind
    test_that(paste("a proteomics report describes only the normalisation, RUV and correlation filter in force:", kind), {
        skip_if_not(rmarkdown::pandoc_available())
        render <- function(label, steps) {
            lines <- ux3_render(kind, "all", steps = steps, study = ux3_earlier_study)
            expect_true(length(lines) > 0L, info = paste(c(kind, label, attr(lines, "log")), collapse = "\n"))
            text <- paste(lines, collapse = " ")
            if (nzchar(Sys.getenv("UX3_PRINT"))) cat(paste0("IN|", kind, "|", label, "| ", lines[nzchar(trimws(lines))]), sep = "\n")
            text
        }
        ruv_claims <- c("RUVIII-C\\) method was used", "Stale RUV methods text", "40\\.0%", "unwanted components? w(ere|as) removed",
            "after RUVIII-C correction", "after RUV-III correction", "RUV-III corrected abundance matrix", "appended to the design")
        for (label in c("no RUV", "none", "no correlation filter")) {
            text <- render(label, ux3_in_force(kind, method = if (label == "none") "none" else "cyclicloess",
                correlation = label != "no correlation filter"))
            for (claim in ruv_claims) expect_false(grepl(claim, text), info = paste(kind, label, "states:", claim))
            expect_false(grepl(".quantile. method", text), info = paste(kind, label, "names the earlier method"))
            if (label == "none") {
                expect_match(text, "No between-sample normalisation was applied", info = kind)
                expect_false(grepl("Between-sample normalisation was performed|cyclicloess|after between-sample normalisation",
                    text), info = paste(kind, "none"))
            }
            if (label == "no correlation filter") expect_match(text, "sample-correlation filter was not applied", info = kind)
        }
        text <- render("RUV", ux3_in_force(kind, ruv = TRUE))
        expect_false(grepl("RUV-III batch correction was not applied|RUV-III was not run", text), info = kind)
    })
})

# A RUV design that ran: the last RUV step and the model of the differential analysis, as the record holds them, beside
# a study_parameters.txt that still holds an earlier run's sentence.
ux3_design_run <- function(kind, k, design = "groups_all_features", rule = "num_sv_be", da = TRUE, count = FALSE, tested = NULL) {
    batch <- design %in% c("batch_in_model", "groups_all_features_batch")
    trx <- identical(kind, "trx")
    lipid <- kind %in% c("lipid", "metab")
    operation <- switch(kind, limpa = "protein_ruv_covariates", lipid = "lipid_ruv", metab = "metab_ruv", trx = "trx_ruvs", "normalization-ruv")
    per_assay <- list(LCMS_Pos = k, LCMS_Neg = 0L)
    outcomes <- c(list(ruv_design = design, ruv_k_rule = if (design != "batch_in_model") rule, ruv_applied = k > 0L,
        ruv_replicate_structure = "group", ruv_grouping_variable = "group",
        ruv_not_applied_reason = if (k == 0L) "the rule found no factor"),
        if (batch) list(ruv_batch_column = "batch"), if (trx) list(ruv_method = "RUVs", ruv_control_rule = "all_features"),
        if (lipid) list(ruv_k_per_assay = per_assay) else list(ruv_k = k, k = if (k > 0L) k))
    steps <- ux3_steps(kind)
    slot <- if (trx) "trx_ruvs" else "ruv"
    steps[[slot]] <- ux3_step(if (trx) steps$trx_ruvs$state else "ruv_step", outcomes)
    steps[[slot]]$operation <- operation
    factors <- paste0(if (trx) "W_" else "W", seq_len(k), recycle0 = TRUE)
    formula <- if (lipid) "~ 0 + group" else paste(c("~ 0 + group", if (batch) "batch", factors), collapse = " + ")
    model <- list(model = if (kind == "limpa") "dpcDE" else if (trx) "edgeR_QL" else "limma", formula_used = formula, eBayes_trend = TRUE,
        eBayes_robust = TRUE, treat_applied = FALSE)
    if (!lipid && !trx) model <- c(model, list(w_terms = as.list(factors), k = k, ruv_mode = if (k > 0L) "covariates" else "none",
        tested_matrix = if (k > 0L) "uncorrected" else "normalised"))
    study <- function(...) c(ux3_study(...), "", "Unwanted variation (RUV):", "-------------------------",
        "* Methods text: Stale sentence of an earlier run.",
        if (count) c("", "Protein Filtering Summary:", "--------------------------", "* Proteins after RUV filtering: 321",
            if (!is.null(tested)) paste("* Final proteins for DE analysis:", tested)))
    paste(ux3_render(kind, "all", steps = steps, model = model, study = study, rich = lipid, da = da), collapse = " ")
}

test_that("each report tells a RUV design that found no factor from one that was applied and from no RUV", {
    applied <- "Unwanted variation was estimated with"
    none_found <- "could not be applied (the rule found no factor); no correction was made."
    for (kind in setdiff(names(ux3_templates), "trx")) {
        lipid <- kind %in% c("lipid", "metab")
        never <- paste(ux3_render(kind, "all"), collapse = " ")
        zero <- ux3_design_run(kind, 0L)
        two <- ux3_design_run(kind, 2L)
        for (text in list(never, zero, two)) expect_no_match(text, "Stale sentence", info = kind)
        expect_no_match(never, "could not be applied", info = kind)
        expect_no_match(never, applied, info = kind)
        expect_match(zero, none_found, fixed = TRUE, info = kind)
        expect_no_match(zero, "RUV-III was not run", info = kind)
        expect_no_match(zero, "RUV factors as covariates|plus each assay|RUV-III corrected abundance", info = kind)
        expect_match(two, applied, fixed = TRUE, info = kind)
        expect_no_match(two, "could not be applied|RUV-III corrected abundance|with no RUV factors", info = kind)
        if (kind == "limpa") {
            expect_match(two, "2 RUV-III factor(s) of unwanted variation (W) entered", fixed = TRUE)
            expect_match(two, "group + W1 + W2", fixed = TRUE)
        } else if (lipid) {
            expect_match(zero, "with no RUV factors (none was estimated", fixed = TRUE, info = kind)
            expect_match(two, "plus each assay", fixed = TRUE, info = kind)
            expect_match(two, "LCMS_Pos: 2 factors; LCMS_Neg: 0 factors", fixed = TRUE, info = kind)
        } else {
            expect_match(zero, "with no RUV factors (none was estimated", fixed = TRUE, info = kind)
            expect_match(two, "uncorrected abundance matrix", fixed = TRUE, info = kind)
            expect_match(two, "group + W1 + W2", fixed = TRUE, info = kind)
        }
    }
})

test_that("with factors in the model the RUV sentence gives the number tested, not the number after RUV", {
    for (kind in c("dia", "lfq", "tmt")) {
        text <- ux3_design_run(kind, 2L, count = TRUE, tested = 389L)
        expect_match(text, "389 proteins remained for differential abundance analysis. Their uncorrected values were tested",
            fixed = TRUE, info = kind)
        expect_no_match(text, "321 proteins remained", info = kind)
    }
})

# The grid search of earlier versions, which no new design ran.
ux3_grid_words <- "preliminary group-only|composite score|grid tested|no grid of percentages|percentages was searched"

test_that("the RNA report of a new RUV design that ran describes that design, not the earlier grid search", {
    for (rule in c("num_sv_be", "user")) for (k in 1:2) {
        text <- ux3_design_run("trx", k, rule = rule)
        info <- paste(rule, k)
        expect_match(text, "Unwanted variation was estimated with RUVs (Risso et al., 2014), using", fixed = TRUE, info = info)
        expect_match(text, paste(k, "factor(s) were used"), fixed = TRUE, info = info)
        expect_match(text, "included as covariates in the differential model", fixed = TRUE, info = info)
        expect_match(text, paste0("group + W_1", if (k == 2L) " + W_2"), fixed = TRUE, info = info)
        expect_no_match(text, ux3_grid_words, info = info)
        expect_no_match(text, "Stale sentence|inferred empirical", info = info)
        alone <- ux3_design_run("trx", k, rule = rule, da = FALSE)
        expect_match(alone, "Unwanted variation was estimated with", fixed = TRUE, info = info)
        expect_match(alone, "used for display only", fixed = TRUE, info = info)
        expect_no_match(alone, paste0(ux3_grid_words, "|included as covariates"), info = info)
    }
})

test_that("a batch design prints the batch that was fitted, and the batch alone does not read as a failure", {
    term <- "The batch entered in the design is a term of the differential model."
    failed <- "could not be applied|no correction was made|none was estimated|found no unwanted factor|batch_in_model"
    for (kind in names(ux3_templates)) {
        lipid <- kind %in% c("lipid", "metab")
        alone <- ux3_design_run(kind, 0L, design = "batch_in_model")
        expect_match(alone, "group + batch", fixed = TRUE, info = kind)
        expect_match(alone, "No removal of unwanted variation was asked for", fixed = TRUE, info = kind)
        expect_match(alone, term, fixed = TRUE, info = kind)
        expect_no_match(alone, failed, info = kind)
        if (kind != "trx" && kind != "limpa") expect_match(alone, "none were asked for; the batch entered in the design is in the model", fixed = TRUE, info = kind)
        both <- ux3_design_run(kind, 2L, design = "groups_all_features_batch")
        expect_match(both, "group + batch", fixed = TRUE, info = kind)
        expect_match(both, term, fixed = TRUE, info = kind)
        expect_no_match(both, ux3_grid_words, info = kind)
        if (lipid) expect_match(both, "group \\+ batch. plus each assay", info = kind)
        without <- ux3_design_run(kind, 0L, design = "batch_in_model", da = FALSE)
        expect_match(without, "No removal of unwanted variation was asked for", fixed = TRUE, info = kind)
        expect_no_match(without, "is a term of the differential model|no correction was made", info = kind)
    }
})

test_that("the protein count after RUV does not call factors in the model a batch correction", {
    for (kind in c("dia", "lfq", "tmt")) {
        in_model <- ux3_design_run(kind, 2L, count = TRUE, tested = 321L)
        expect_match(in_model, "321 proteins remained", fixed = TRUE, info = kind)
        expect_match(in_model, "Their uncorrected values were tested, with the factors in the model.", fixed = TRUE, info = kind)
        expect_no_match(in_model, "Following RUV-III batch correction", info = kind)
        # the number tested is not known: no count, and the sentence on what was tested stays
        unknown <- ux3_design_run(kind, 2L, count = TRUE)
        expect_match(unknown, "The uncorrected values were tested, with the factors in the model.", fixed = TRUE, info = kind)
        expect_no_match(unknown, "proteins remained for differential abundance analysis", info = kind)
    }
})

test_that("the limpa report does not place a figure stage after a sample-correlation filter that was skipped", {
    run <- function(skipped) {
        steps <- ux3_steps("limpa")
        at <- which(vapply(steps, function(step) identical(step$state, "correlation_filtered"), logical(1)))
        steps[[at]]$outcomes$skipped <- skipped
        steps$protein_dpc_quant$outcomes$engine <- "fastlimpadpc"
        steps$ruv <- ux3_step("ruv_step", list(ruv_design = "groups_all_features", ruv_applied = TRUE, k = 1L, ruv_k = 1L,
            ruv_mode = "covariates"))
        steps$ruv$operation <- "protein_ruv_covariates"
        paste(ux3_render("limpa", "all", steps = steps), collapse = " ")
    }
    applied <- run(FALSE)
    skipped <- run(TRUE)
    expect_match(applied, "Figure 1 shows four", fixed = TRUE)
    expect_match(applied, "after the sample-correlation filter", fixed = TRUE)
    expect_match(skipped, "Figure 1 shows four", fixed = TRUE)
    expect_match(skipped, "filter was not applied", fixed = TRUE)
    expect_no_match(skipped, "(after|before) the sample-correlation filter")
})

test_that("one factor in an assay is printed in the singular", {
    text <- ux3_design_run("metab", 1L)
    expect_match(text, "LCMS_Pos: 1 factor;", fixed = TRUE)
    expect_no_match(text, "\\b1 factors\\b")
})

# A run that stops because every comparison is refused saves no differential analysis block, while a table of an earlier
# run can still be in the results folder.
for (kind in names(ux3_templates)) local({
    kind <- kind
    test_that(paste("a stopped run beside an earlier result table is reported as no result:", kind), {
        skip_if_not(rmarkdown::pandoc_available())
        lines <- ux3_render(kind, "stopped")
        expect_true(length(lines) > 0L, info = paste(c(kind, attr(lines, "log")), collapse = "\n"))
        text <- paste(lines, collapse = " ")
        expect_match(text, "No differential analysis result is in this project", fixed = TRUE, info = kind)
        for (claim in ux3_da_claims) expect_false(grepl(claim, text, perl = TRUE), info = paste(kind, "has", claim))
    })
})

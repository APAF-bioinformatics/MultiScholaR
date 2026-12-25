# Audit probe (synthetic data only). Lines starting AUD are the evidence. Functions copied from the lane test.
`%||%` <- function(a, b) if (is.null(a)) b else a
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
                       itsd_removed = "Yes", rich = FALSE, study = ux3_study) {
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
        analyses <- list(differential_abundance = list(model = list(model = if (kind == "trx") "edgeR_QL" else "limma", eBayes_trend = TRUE,
            eBayes_robust = TRUE, treat_applied = FALSE)))
        if (!da) analyses <- NULL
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
    hook <- getOption("aud_hook"); if (is.function(hook)) hook(paths, kind, omic)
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

ux3_steps_base <- ux3_steps
# DIA with limpa as the application records it: its own normalisation step, no normalization-ruv
ux3_steps <- function(kind) { steps <- ux3_steps_base(kind)
    if (kind == "limpa") { steps$normalized$state <- "protein_normalised"; steps$normalized$operation <- "protein_between_sample_normalisation"
        steps$normalized$outcomes <- list(norm_method = "quantile"); steps$normalized$parameters <- list(ux3_param("norm_method", "quantile"))
        steps$protein_dpc_quant$outcomes <- list(engine = "fastlimpadpc", dpc_engine = "fastlimpadpc", dpc_intercept = -4, dpc_slope = 0.8) }
    steps }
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

au_show <- function(tag, lines) {
    if (!length(lines)) return(cat("AUD|", tag, "| RENDER FAILED", utils::tail(attr(lines, "log"), 8), "\n", sep = " "))
    cat(paste0("AUD|", tag, "| ", lines[nzchar(trimws(lines))]), sep = "\n")
}
au_png <- function(path) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); grDevices::png(path, 200, 200); graphics::plot(1); grDevices::dev.off() }
# the copied publication folder of a finished analysis
au_publication <- function(paths, kind, omic) {
    f <- paths$publication_figures_dir; t <- paths$publication_tables_dir
    if (kind == "trx") {
        au_png(file.path(f, "Volcano_Plots", "volcano_plot_KO_vs_WT.png")); au_png(file.path(f, "NumSigDeMolecules", "summary_barplot_KO_vs_WT.png"))
        utils::write.csv(data.frame(GeneID = 1:4, logFC = c(1, -1, 2, .1), FDR = c(.001, .001, .2, .9)), file.path(t, "de_results_KO_vs_WT.csv"), row.names = FALSE)
        utils::write.table(data.frame(comparison = "KO_vs_WT", regulation = "up", GeneID = 1, logFC = 1, FDR = .001), file.path(t, "top_de_genes.tsv"), sep = "\t", row.names = FALSE)
        au_png(file.path(paths$qc_figures_dir, "normalization_comparison_grid.png"))
        return(invisible())
    }
    au_png(file.path(f, "Volcano_Plots", "KO_vs_WT.png"))
    for (d in c("NumSigDaMolecules", "NumSigDeMolecules")) for (n in c("da_proteins_num_sig_da_molecules.png", "lipids_num_sig_barplot.png")) au_png(file.path(f, d, n))
    au_png(file.path(f, "Enrichment_Plots", "KO_vs_WT_up_enrichment_plot.png")); au_png(file.path(f, "Heatmap", "KO_vs_WT_heatmap.png"))
    au_png(file.path(f, "Heatmaps", "KO_vs_WT_heatmap.png"))
    au_png(file.path(paths$qc_figures_dir, paste0(omic, "_composite_QC_figure.png")))
    counts <- data.frame(comparison = "KO_vs_WT", contrast = "KO_vs_WT", analysis_type = "RUV applied", status = c("Significant and Up", "Significant and Down", "Not significant"), counts = c(11, 12, 300), up_regulated = 11, down_regulated = 12)
    for (n in c("_num_sig_da_molecules.tab", "_num_sig_de_molecules.tab")) utils::write.table(counts, file.path(t, paste0("da_", omic, n)), sep = "\t", quote = FALSE, row.names = FALSE)
    openxlsx::write.xlsx(data.frame(a = 1), file.path(t, paste0("DA_results_", omic, ".xlsx")))
    openxlsx::write.xlsx(list(Enrichment_Index = data.frame(Sheet = "Enrich_Sheet1", Contrast = "KO_vs_WT", Direction = "up"),
        Enrich_Sheet1 = data.frame(term_name = "made up term", p_value = .001, significant = TRUE, family_size = 9)), file.path(t, paste0("Pathway_enrichment_results_", omic, ".xlsx")))
}
# technical replicates in the design table
au_techreps <- function(paths) {
    runs <- paste0(rep(c("KO_", "WT_"), each = 4L), 1:4)
    utils::write.table(data.frame(Run = runs, group = rep(c("KO", "WT"), each = 4L), replicates = rep(c(1, 1, 2, 2), 2L),
        tech_reps = rep(1:2, 4L), tech_rep_group = paste0(rep(c("KO_", "WT_"), each = 4L), rep(c(1, 1, 2, 2), 2L))),
        file.path(paths$source_dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
}
# a settings file in which every value is one nobody would choose
au_odd <- function(paths, kind) {
    s <- ux3_default_settings()
    odd <- c("Study Parameters", "================", "", "Basic Information:", "-----------------", "Workflow Name: synthetic", "Description: synthetic", "",
        "Workflow Parameters:", "-------------------", "", "  Parameters from Final S4 Object:", "  --------------------------------",
        "[deAnalysisParameters]", "  formula_string = ~ 0 + oddformula", "  de_q_val_thresh = 0.0341", "  treat_lfc_cutoff = 0.7713", "  eBayes_trend = TRUE", "  eBayes_robust = FALSE",
        "[ITSDNormalization]", "  applied = TRUE", "  method_type = oddmethod", "  itsd_aggregation = oddagg", "  removed_after_norm = FALSE",
        "[normaliseBetweenSamples]", "  normalisation_method = oddnorm", s[!grepl("normalisation_method|^\\[normaliseBetweenSamples", s)],
        "[srlQvalueProteotypicPeptideClean]", "  qvalue_threshold = 0.0273", "  global_qvalue_threshold = 0.0274", "  choose_only_proteotypic_peptide = 1",
        "[limpaDPCQuantResults]", "  dpc_slope = 0.8765", "  dpc_intercept = -4.321",
        "  User Interface Parameters:", "  -------------------------",
        "[Differential Expression UI Parameters]", "  q_value_threshold = 0.0342", "  log_fold_change_cutoff = 0.7714", "  treat_enabled = TRUE", "",
        "[Enrichment Analysis UI Parameters]", "  up_log2fc_cutoff = 1.2345", "  down_log2fc_cutoff = -1.2346", "  q_value_cutoff = 0.0343", "  organism_selected = 98765", "  database_source = odddatabase", "",
        "Automatic RUV Optimization Results:", "-----------------------------------", "* Best percentage: 43.2%", "* Best k value: 78", "* Separation score: 0.4444", "* Composite score: 0.5555", "* Control genes: 7654", "* RUV grouping variable: oddgroup", "* Separation metric: oddmetric", "",
        "RUV-III Batch Correction:", "-------------------------", "* Status: Not applied", "* Grouping Variable: oddgroup", "* Per-Assay Parameters:", "  - LCMS_Pos: k=79, controls=7655", "",
        "ITSD Normalization:", "-------------------", "* Applied: Yes", "* Method Type: oddmethod", "* Aggregation: oddagg", "* ITSD Removed After Normalization: No", "",
        "Log Transformation:", "-------------------", "* Applied: Yes", "* Offset: 7.531", "", "Between-Sample Normalization:", "-------------------", "* Method: oddnorm", "",
        "Assay Information:", "-------------------", "* Number of Assays: 1", "* Assay Names: LCMS_Pos", "",
        "Protein Accession Cleanup:", "--------------------------", "Cleanup Applied: Yes", "Delimiter Used: ;", "Aggregation Method: oddaggregation", "Proteins Before Cleanup: 3891", "Proteins After Cleanup: 3890", "",
        "Protein Filtering Summary:", "--------------------------", "* Proteins after QC filtering: 3331", "* Proteins after RUV filtering: 3332", "* Final proteins for DA analysis: 3333", "",
        "Mixed Species FASTA Analysis:", "--------------------------", "* Multi-Species FASTA Used: Yes", "* Selected Primary Organism: Odd organism", "* Selected Taxon ID: 98766", "* Filtered at Import: Yes", "",
        "Enrichment Analysis - Organism Filtering:", "--------------------------", "* Filter Applied: Yes", "* Proteins Before: 2221", "* Proteins After: 2220", "",
        "Contrasts:", "----------", "  KO_vs_WT=groupKO-groupWT")
    writeLines(odd, file.path(paths$source_dir, "study_parameters.txt"))
}
au_edit <- function(paths, change) {
    path <- file.path(paths$source_dir, "analysis_record.json")
    record <- change(jsonlite::read_json(path, simplifyVector = FALSE))
    jsonlite::write_json(record, path, auto_unbox = TRUE, null = "null", digits = NA)
}
au_names <- c("KO_vs_WT", "HET_vs_WT")
au_results <- function(kind, failures = FALSE, refused = FALSE) function(record) {
    da <- record$analyses$differential_abundance
    da$contrasts <- lapply(au_names, function(n) list(contrasts = sub("_vs_", "-group", paste0("group", n)), friendly_names = n, full_format = paste0(n, "=group", sub("_vs_", "-group", n))))
    tested <- if (failures || refused) au_names[1] else au_names
    da$results <- lapply(tested, function(n) list(contrast = n, assay = if (kind %in% c("lipid", "metab")) "LCMS_Pos", rows = 300L, fdr_method = "BH_decides"))
    if (failures) da$failures <- list(list(contrast = "HET_vs_WT", assay = "LCMS_Pos", error = "the comparison cannot be estimated"))
    if (refused) da$model$not_estimable <- list(list(comparison = "HET_vs_WT", reason = "its groups were measured in different batches"))
    k <- record$steps[[length(record$steps)]]$outcomes$ruv_k
    prot <- kind %in% c("dia", "lfq", "tmt", "limpa") && !is.null(k)
    da$model$formula_used <- if (prot && k > 0L) "~ 0 + group + W1 + W2" else "~ 0 + group"
    if (prot) da$model$tested_matrix <- if (k > 0L) "uncorrected" else "normalised"
    record$analyses$differential_abundance <- da
    record
}
au_case <- function(tag, kind, hook, ...) {
    withr::local_options(aud_hook = hook)
    au_show(paste0(kind, "-", tag), tryCatch(ux3_render(kind, ...), error = function(e) structure(character(), log = conditionMessage(e))))
}
r3_file <- function(p) file.path(p$source_dir, "study_parameters.txt")
r3_odd <- "odd|17\\.37|0\\.8317|\\b4321\\b|\\b9173\\b|\\b8263\\b|67\\.19|68\\.23|13\\.57|19\\.31|0\\.7129|23\\.41|0\\.6143|0\\.034|0\\.77|1\\.234|98765|98766|\\b7[789]\\b|765[45]|43\\.2|0\\.4444|0\\.5555|7\\.531|389[01]|333[123]|222[01]|0\\.8765|4\\.321|0\\.027|EARLIER"
r3_design_text <- "RUV-III (Molania et al., 2019) was applied EARLIER."
r3_earlier <- function(p, k) { au_odd(p, k); cat(c("", "Unwanted variation (RUV):", "-------------------------", "* Approach: EARLIER approach",
    paste("* Methods text:", r3_design_text), "", "Sample removal:", "---------------", "* Methods text: EARLIER removal of samples.", ""), file = r3_file(p), sep = "\n", append = TRUE) }
r3_render <- function(kind, hook, ...) { withr::local_options(aud_hook = hook)
    tryCatch(ux3_render(kind, ...), error = function(e) structure(character(), log = conditionMessage(e))) }
r3_text <- function(lines) if (length(lines)) lines[nzchar(trimws(lines))] else c("RENDER FAILED", attr(lines, "log"))
r3_out <- function(tag, lines, base = NULL) {
    lines <- r3_text(lines)
    if (is.null(base)) return(cat(paste0("R3|", tag, "| ", lines), sep = "\n"))
    split <- function(x) unlist(strsplit(x, "(?<=[.:;)]) ", perl = TRUE))
    a <- split(base); b <- split(lines)
    cat(paste0("R3|", tag, "|LOST| ", setdiff(a, b)), sep = "\n"); cat(paste0("R3|", tag, "|NEW| ", setdiff(b, a)), sep = "\n")
    odd <- grep(r3_odd, b, value = TRUE); cat(paste0("R3|", tag, "|ODD| ", odd), sep = "\n")
}
r3_ruv <- function(kind) {
    state <- switch(kind, lipid = "lipid_ruv_corrected", metab = "metab_ruv_corrected", "ruv_corrected")
    step <- ux3_step(state, list(ruv_applied = TRUE, k = 2L, negative_control_percentage = 10, negative_control_count = 30L))
    step$operation <- switch(kind, lipid = "lipid_ruv", metab = "metab_ruv", limpa = "protein_ruv_covariates", "normalization-ruv")
    if (kind == "limpa") { step$state <- "ruv_covariates"; step$outcomes <- list(k = 2L, percentage_as_neg_ctrl = 27, control_count = 106L, replicate_structure = "group", ruv_mode = "covariates") }
    step
}
for (kind in names(ux3_templates)) local({
    kind <- kind
    testthat::test_that(paste("r3 steps", kind), {
        steps <- ux3_steps(kind)
        if (kind %in% c("lipid", "metab")) steps <- append(steps, list(itsd = { s <- ux3_step(paste0(kind, "_itsd_normalised"), list(itsd_applied = TRUE,
            itsd_removed_after_norm = TRUE), method_type = "median", itsd_aggregation = "sum"); s$operation <- paste0(kind, "_itsd_normalisation"); s }), length(steps) - 3L)
        if (kind %in% c("lipid", "metab", "limpa")) steps$ruv <- r3_ruv(kind)
        if (kind %in% c("dia", "lfq", "tmt")) { steps$normalized$operation <- "normalization-ruv"; steps$normalized$outcomes <- r3_ruv(kind)$outcomes
            steps$normalized$parameters <- list(ux3_param("norm_method", "quantile")) }
        cat("R3STATES|", kind, "|", paste(names(steps), vapply(steps, `[[`, "", "operation"), collapse = "; "), "\n")
        hook <- function(p, k, o) { r3_earlier(p, k); au_edit(p, au_results(k)) }
        base <- r3_text(r3_render(kind, hook, "all", steps = steps)); r3_out(paste0(kind, "-base"), base)
        cat(paste0("R3|", kind, "-base|ODD| ", grep(r3_odd, base, value = TRUE)), sep = "\n")
        for (n in names(steps)[-1L]) r3_out(paste0(kind, "-without-", n), r3_render(kind, hook, "all", steps = steps[names(steps) != n]), base)
        for (n in grep(ux3_optional, names(steps), value = TRUE)) { s <- steps; s[[n]]$outcomes$skipped <- TRUE
            r3_out(paste0(kind, "-skipped-", n), r3_render(kind, hook, "all", steps = s), base) }
        none <- ux3_without_normalisation(steps[names(steps) != "ruv"])
        if (kind %in% c("dia", "lfq", "tmt")) none$normalized$outcomes <- list(ruv_applied = FALSE, k = NULL)
        r3_out(paste0(kind, "-none"), r3_render(kind, hook, "all", steps = none), base)
        testthat::succeed()
    })
    testthat::test_that(paste("r3 declared design", kind), {
        steps <- ux3_steps(kind)
        s <- if (kind == "trx") steps$trx_ruvs else if (kind %in% c("dia", "lfq", "tmt")) { x <- steps$normalized; x$operation <- "normalization-ruv"; x } else r3_ruv(kind)
        s$outcomes <- list(ruv_applied = FALSE, k = NULL, ruv_design = "groups_all_features", ruv_replicate_structure = "group", ruv_grouping_variable = "group",
            ruv_k_rule = names(MultiScholaR:::omicGuiRuvKRules())[[1L]], ruv_k = 0L, ruv_not_applied_reason = "the rule found no factor above noise", ruv_control_rule = "all_features", ruv_control_count = 300L)
        nm <- if (kind == "trx") "trx_ruvs" else if (kind %in% c("dia", "lfq", "tmt")) "normalized" else "ruv"
        steps[[nm]] <- s
        lines <- function(p, k, o) { r <- jsonlite::read_json(file.path(p$source_dir, "analysis_record.json"), simplifyVector = FALSE)
            add <- MultiScholaR:::workflowRuvDesignStudyLines(r); cat(paste0("R3SET|", k, "| ", add), sep = "\n"); cat(c("", add), file = r3_file(p), sep = "\n", append = TRUE); au_edit(p, au_results(k)) }
        zero <- r3_text(r3_render(kind, lines, "all", steps = steps)); cat(paste0("R3|", kind, "-design-k0| ", grep("RUV|unwanted", zero, value = TRUE)), sep = "\n")
        steps[[nm]]$outcomes[c("ruv_applied", "k", "ruv_k")] <- list(TRUE, 2L, 2L); steps[[nm]]$outcomes$ruv_not_applied_reason <- NULL
        steps[[nm]]$outcomes[c("ruv_se_method", "ruv_test_method")] <- list("contrasts_fit", if (kind == "trx") "edger_qlf" else "limma_da_settings")
        two <- r3_text(r3_render(kind, lines, "all", steps = steps)); cat(paste0("R3|", kind, "-design-k2| ", grep("RUV|unwanted", two, value = TRUE)), sep = "\n")
        two <- r3_text(r3_render(kind, lines, "all", steps = steps, da = FALSE)); cat(paste0("R3|", kind, "-design-k2-noda| ", grep("RUV|unwanted", two, value = TRUE)), sep = "\n")
        testthat::succeed()
    })
    testthat::test_that(paste("r3 results", kind), {
        pub <- function(p, k, o) { au_publication(p, k, o); r3_earlier(p, k) }
        base <- r3_text(r3_render(kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k)) }, "all"))
        all_bad <- function(field) function(p, k, o) { pub(p, k, o); au_edit(p, function(record) { record <- au_results(k)(record); da <- record$analyses$differential_abundance; da$results <- list()
            if (field == "failures") da$failures <- lapply(au_names, function(n) list(contrast = n, assay = if (k %in% c("lipid", "metab")) "LCMS_Pos", error = "it cannot be estimated"))
            da$model$not_estimable <- lapply(au_names, function(n) list(comparison = n, reason = "its groups were measured in different batches"))
            record$analyses$differential_abundance <- da; record }) }
        r3_out(paste0(kind, "-allrefused"), r3_render(kind, all_bad("failures"), "all"))
        r3_out(paste0(kind, "-allrefused-model"), r3_render(kind, all_bad("model"), "all"), base)
        r3_out(paste0(kind, "-one-refused"), r3_render(kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k, failures = TRUE, refused = TRUE)) }, "all"), base)
        r3_out(paste0(kind, "-norecord"), r3_render(kind, function(p, k, o) { pub(p, k, o); au_techreps(p) }, "failedrecord"))
        r3_out(paste0(kind, "-norecord-noda"), r3_render(kind, function(p, k, o) { pub(p, k, o); au_techreps(p) }, "failedrecord", da = FALSE))
        r3_out(paste0(kind, "-marker-beside-record"), r3_render(kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k)); file.create(file.path(p$source_dir, ".report_without_record")) }, "all"), base)
        r3_out(paste0(kind, "-incomplete-history"), r3_render(kind, function(p, k, o) { pub(p, k, o); au_edit(p, function(r) { r <- au_results(k)(r); r$steps <- r$steps[-1]; r }) }, "all"), base)
        testthat::succeed()
    })
})

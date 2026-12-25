# Audit probe (synthetic data only). Lines starting AUD are the evidence. Functions copied from the lane's test.
`%||%` <- function(a, b) if (is.null(a)) b else a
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
                       record = !scenario %in% c("norecord", "failedrecord"), settings = character(), da = TRUE,
                       itsd_removed = "Yes") {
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
    writeLines(ux3_study(kind, ruv, itsd, method, settings, itsd_removed), file.path(paths$source_dir, "study_parameters.txt"))
    # the result table a differential analysis writes (a project without a record is an older one that has results)
    if (da) file.create(file.path(paths$da_output_dir,
        if (identical(kind, "trx")) "de_results_KO_vs_WT.csv" else "da_proteins_long_annot.xlsx"))
    runs <- paste0(rep(c("KO_", "WT_"), each = 3L), 1:3)
    utils::write.table(data.frame(Run = runs, group = rep(c("KO", "WT"), each = 3L), replicates = rep(1:3, 2L),
        tech_rep_group = runs), file.path(paths$source_dir, "design_matrix.tab"), sep = "\t", quote = FALSE,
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
        jsonlite::write_json(Filter(length, list(steps = unname(steps), analyses = analyses)),
            file.path(paths$source_dir, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
    }
    if (scenario == "failedrecord") file.create(file.path(paths$source_dir, ".report_without_record"))
    hook <- getOption("aud_hook"); if (is.function(hook)) hook(paths, kind, omic)
    template <- system.file("reports", omic, spec[[2L]], package = "MultiScholaR")
    if (!nzchar(template)) template <- testthat::test_path("..", "..", "inst", "reports", omic, spec[[2L]])
    file.copy(template, file.path(paths$source_dir, spec[[2L]]))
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
    if (FALSE) cat(paste0("UX3|", kind, "-", scenario, "| ", lines[nzchar(trimws(lines))]),
        sep = "\n")
    lines
}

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
    "contrast table", "differential expression model", "differential expression results")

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
    da$model$formula_used <- "~ 0 + group"
    da$model$da_residual_df <- 4
    record$analyses$differential_abundance <- da
    record
}
au_case <- function(tag, kind, hook, ...) {
    withr::local_options(aud_hook = hook)
    au_show(paste0(kind, "-", tag), tryCatch(ux3_render(kind, ...), error = function(e) structure(character(), log = conditionMessage(e))))
}
for (kind in names(ux3_templates)) local({
    kind <- kind
    testthat::test_that(paste("audit renders", kind), {
        is_itsd <- kind %in% c("lipid", "metab")
        pub <- function(paths, kind, omic) au_publication(paths, kind, omic)
        pub_tech <- function(paths, kind, omic) { au_publication(paths, kind, omic); au_techreps(paths) }
        au_case("rec-full", kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k)) }, "all", ruv = TRUE, itsd = is_itsd)
        au_case("rec-tech", kind, function(p, k, o) { pub_tech(p, k, o); au_edit(p, au_results(k)) }, "all", ruv = FALSE, itsd = is_itsd)
        au_case("rec-default", kind, pub, "skipped", method = "none", settings = ux3_default_settings(), steps = ux3_without_normalisation(ux3_steps(kind)))
        if (kind != "trx") au_case("norec-old", kind, pub_tech, "norecord", ruv = TRUE, itsd = is_itsd, settings = ux3_default_settings())
        au_case("failed-odd", kind, function(p, k, o) { pub_tech(p, k, o); au_odd(p, k) }, "failedrecord")
        au_case("failed-ruvapplied", kind, function(p, k, o) { pub_tech(p, k, o); au_odd(p, k); f <- file.path(p$source_dir, "study_parameters.txt")
            writeLines(sub("Status: Not applied", "Status: Applied", readLines(f)), f) }, "failedrecord")
        au_case("noda-rec", kind, pub_tech, "all", ruv = TRUE, itsd = is_itsd, da = FALSE)
        au_case("noda-failed", kind, function(p, k, o) { pub_tech(p, k, o); au_odd(p, k) }, "failedrecord", da = FALSE)
        if (kind != "trx") au_case("noda-old", kind, function(p, k, o) { pub_tech(p, k, o); au_odd(p, k) }, "norecord", da = FALSE)
        au_case("noda-stale", kind, function(p, k, o) { pub_tech(p, k, o)
            file.create(file.path(p$da_output_dir, if (k == "trx") "de_results_KO_vs_WT.csv" else "da_proteins_long_annot.xlsx")) }, "all", ruv = TRUE, da = FALSE)
        au_case("refused-failures", kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k, failures = TRUE)) }, "all")
        au_case("refused-model", kind, function(p, k, o) { pub(p, k, o); au_edit(p, au_results(k, refused = TRUE)) }, "all")
        testthat::succeed()
    })
})

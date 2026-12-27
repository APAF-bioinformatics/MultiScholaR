# KIT-327 part D (VAL-775): the reports describe the row of the estimated RUV factors against the study design exactly
# when the factor figure is in the QC figures folder of the results summary, and the results summary carries the figure
# when the run wrote one. T10: one cell per template (seven), by the mechanism of test-kit236-report-sentences.R (the
# template's own functions in an environment with the report's paths). T11: the copy, per omic. With no factor figure
# every text is the text without this ticket's insertions, and the copy lists and fails nothing more.

k327rRest <- paste("Left: the value of each factor in each sample, by group. Middle: how strongly each factor follows the groups,",
    "from 0 to 1; a line marks the detection limit where one was checked in simulation for the approach used, and no line is",
    "drawn where none was. Right: how strongly each factor follows each column of the design, such as batch or replicate",
    "number; the dashed line in a column is the value that a factor unrelated to that column stays below 95 times in 100.",
    "A factor that follows the groups can mean that unwanted variation is mixed up with the groups, or that the factor has",
    "picked up real differences between the groups; these numbers cannot tell the two apart. The figure describes the data",
    "and changed no result.")
k327rProtParagraph <- paste("The last row of Figure 1 (panel n) shows the unwanted factors estimated in this analysis against the study design.",
    k327rRest)
k327rProtClause <- "; the last row (panel n) shows the estimated unwanted factors against the study design"
k327rAssayParagraph <- paste("The row across the full width below an assay's rows in Figure 1 shows the unwanted factors estimated for that assay",
    "in this analysis against the study design.", k327rRest)
k327rAssayClause <- paste("; below each assay's rows, where unwanted factors were estimated for it, one row across the full width shows",
    "those factors against the study design")
k327rTrxParagraph <- paste("Below the PCA and RLE plots, the figure above shows the unwanted factors estimated in this analysis against the study design.",
    k327rRest)

k327rLines <- function(dir, file) readLines(system.file("reports", dir, file, package = "MultiScholaR"), warn = FALSE, encoding = "UTF-8")

#' The template's functions (every `name <- function` of every chunk) in one environment, with the report's paths
k327rEnv <- function(dir, file, omic, root) {
    lines <- k327rLines(dir, file)
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (start in grep("^```\\{r", lines)) {
        end <- start + which(grepl("^```[[:space:]]*$", lines[-seq_len(start)]))[[1L]]
        code <- if (end > start + 1L) lines[(start + 1L):(end - 1L)] else character()
        for (e in parse(text = code, keep.source = FALSE)) {
            if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.call(e[[3L]]) &&
                identical(e[[3L]][[1L]], as.name("function"))) eval(e, env)
        }
    }
    env$`%||%` <- function(a, b) if (!is.null(a)) a else b
    env$params <- list(omic_type = omic, experiment_label = "kit327", workflow_name = "kit327")
    env$report_qc_figures_dir <- file.path(root, "summary", "QC_figures")
    dir.create(env$report_qc_figures_dir, recursive = TRUE, showWarnings = FALSE)
    env
}

k327rText <- function(value) paste(as.character(value), collapse = "")
k327rCount <- function(text, phrase) {
    hits <- gregexpr(phrase, text, fixed = TRUE)[[1L]]
    sum(hits > 0L)
}
#' What a text with the factor figure must be: the text without it plus the insertions, each exactly once.
k327rExpectInserted <- function(with, without, insertions, info) {
    stripped <- with
    for (insertion in insertions) {
        expect_identical(k327rCount(with, insertion), 1L, info = paste(info, substr(insertion, 1L, 40L)))
        expect_identical(k327rCount(without, insertion), 0L, info = paste(info, substr(insertion, 1L, 40L)))
        stripped <- sub(insertion, "", stripped, fixed = TRUE)
    }
    expect_identical(stripped, without, info = info)
}

test_that("T10 the three classic proteomics templates: the paragraph and the Figure 1 clause exactly when the factor figure is there; panel n in the replaced panels", {
    for (file in c("DIANN_report.rmd", "LFQ_report.rmd", "TMT_report.rmd")) {
        env <- k327rEnv("proteomics", file, "proteomics", withr::local_tempdir())
        states <- list(applied = TRUE, not_recorded = NA, not_applied = FALSE)
        texts <- function() lapply(states, function(state) k327rText(env$FormatResults(list(), ruv_applied = state)))
        without <- texts()
        expect_identical(env$FormatRuvFactorsDesignRow(), list(clause = "", paragraph = ""), info = file)
        file.create(file.path(env$report_qc_figures_dir, "ruv_factors_design.png"))
        with <- texts()
        for (state in c("applied", "not_recorded")) {
            k327rExpectInserted(with[[state]], without[[state]], c(paste0(k327rProtParagraph, "  \n\n"), k327rProtClause), paste(file, state))
        }
        expect_true(grepl(paste0("(right column: c, f, i, l)", k327rProtClause, "."), with$applied, fixed = TRUE), info = file)
        # the paragraph stands before the closing sentence, which is unchanged
        expect_true(grepl(paste0(k327rProtParagraph, "  \n\nWhether technical variation was reduced"), with$applied, fixed = TRUE), info = file)
        # a report of a run without RUV names no such row
        expect_identical(with$not_applied, without$not_applied, info = file)
        # the replaced panels: panel n is described
        qc <- env$report_qc_figures_dir
        file.create(file.path(qc, "proteomics_composite_QC_figure.png"))
        writeLines("n\truv_factors_design", file.path(qc, "proteomics_composite_QC_figure.placeholders"))
        expect_identical(env$FormatPlaceholderPanels(qc, "proteomics"), paste0("In Figure 1, panel n (the estimated unwanted factors against ",
            "the study design) could not be drawn by the application; it shows a note giving the reason instead of the plot."), info = file)
    }
})

test_that("T10 the DIA with limpa template: the paragraph and the clause in every state with a RUV column or an unrecorded one, none in the two-column states", {
    env <- k327rEnv("proteomics", "DIANN_limpa_report.rmd", "proteomics", withr::local_tempdir())
    calls <- list(
        limpa_three = function() env$FormatResults(list(), limpa_norm = "none"),
        limpa_correction = function() env$FormatResults(list(), limpa_norm = "quantile", ruv_column = "after RUV-III correction"),
        classic_three = function() env$FormatResults(list()),
        not_recorded = function() env$FormatResults(list(), ruv_applied = NA),
        limpa_two = function() env$FormatResults(list(), ruv_applied = FALSE, limpa_norm = "none"),
        classic_two = function() env$FormatResults(list(), ruv_applied = FALSE))
    texts <- function() lapply(calls, function(call) k327rText(call()))
    without <- texts()
    file.create(file.path(env$report_qc_figures_dir, "ruv_factors_design.png"))
    with <- texts()
    for (state in c("limpa_three", "limpa_correction", "classic_three", "not_recorded")) {
        k327rExpectInserted(with[[state]], without[[state]], c(paste0(k327rProtParagraph, "  \n\n"), k327rProtClause), state)
    }
    for (state in c("limpa_three", "limpa_correction", "classic_three")) {
        expect_true(grepl(paste0("(right column: c, f, i, l)", k327rProtClause, "."), with[[state]], fixed = TRUE), info = state)
    }
    for (state in c("limpa_two", "classic_two")) expect_identical(with[[state]], without[[state]], info = state)
    qc <- env$report_qc_figures_dir
    file.create(file.path(qc, "proteomics_composite_QC_figure.png"))
    writeLines("n\truv_factors_design", file.path(qc, "proteomics_composite_QC_figure.placeholders"))
    expect_identical(env$FormatPlaceholderPanels(qc, "proteomics"), paste0("In Figure 1, panel n (the estimated unwanted factors against ",
        "the study design) could not be drawn by the application; it shows a note giving the reason instead of the plot."))
})

test_that("T10 the lipidomics and metabolomics templates: the paragraph and the clause name each assay's row exactly when a factor figure is there", {
    cases <- list(lipidomics = "lipidomics_report.rmd", metabolomics = "metabolomics_report.rmd")
    numbers <- list(normalisation_method = "cyclicloess", itsd_applied = FALSE, log_transform_applied = TRUE,
        report_facts = list(normalisation_recorded = TRUE))
    for (omic in names(cases)) {
        env <- k327rEnv(omic, cases[[omic]], omic, withr::local_tempdir())
        qc <- env$report_qc_figures_dir
        file.create(file.path(qc, paste0(omic, "_composite_QC_figure.png")))
        states <- list(applied = TRUE, not_recorded = NA, not_applied = FALSE)
        texts <- function() lapply(states, function(state) k327rText(env$FormatResults(list(), ruv_applied = state, numbers = numbers)))
        without <- texts()
        expect_true(grepl("after RUVIII-C correction (right). Whether technical variation", without$applied, fixed = TRUE), info = omic)
        file.create(file.path(qc, "lcms_pos_ruv_factors_design.png"))
        with <- texts()
        k327rExpectInserted(with$applied, without$applied, c(paste0("\n\n", k327rAssayParagraph), k327rAssayClause), paste(omic, "applied"))
        expect_true(grepl(paste0("after RUVIII-C correction (right)", k327rAssayClause, ". Whether technical variation"), with$applied,
            fixed = TRUE), info = omic)
        k327rExpectInserted(with$not_recorded, without$not_recorded, paste0("\n\n", k327rAssayParagraph), paste(omic, "not recorded"))
        expect_identical(with$not_applied, without$not_applied, info = omic)
        # without the combined figure the report says it was not produced, and describes no row of it
        unlink(file.path(qc, paste0(omic, "_composite_QC_figure.png")))
        absent <- k327rText(env$FormatResults(list(), ruv_applied = TRUE, numbers = numbers))
        expect_identical(k327rCount(absent, k327rAssayParagraph), 0L, info = omic)
    }
})

test_that("T10 the transcriptomics template: the caption's clause and the paragraph exactly when the factor figure is there and RUV was applied", {
    lines <- k327rLines("transcriptomics", "transcriptomics_report.rmd")
    header <- grep("^```\\{r stage-grid,", lines, value = TRUE)
    expect_identical(length(header), 1L)
    caption_code <- sub("^```\\{r stage-grid, fig.cap = (.*)\\}$", "\\1", header)
    caption <- function(no_ruv, factors_design) eval(parse(text = caption_code), list(no_ruv = no_ruv, factors_design = factors_design,
        no_record = FALSE))
    plain <- "PCA and RLE of the raw, TMM and RUVs-corrected logCPM (the last for display only)."
    expect_identical(caption(FALSE, FALSE), plain)
    expect_identical(caption(FALSE, TRUE), paste0("PCA and RLE of the raw, TMM and RUVs-corrected logCPM (the last for display only)",
        "; below them, the estimated unwanted factors against the study design."))
    expect_identical(caption(TRUE, FALSE), paste("PCA and RLE of the raw and TMM logCPM; no correction for unwanted variation was applied,",
        "so the third column shows the TMM logCPM again."))
    # the flag: the figure's copy in the results summary, in a report of a run with RUV
    flag_code <- grep("^factors_design <- ", lines, value = TRUE)
    expect_identical(length(flag_code), 1L)
    root <- withr::local_tempdir()
    dir.create(file.path(root, "QC_figures"))
    flag <- function(no_ruv) {
        env <- list2env(list(no_ruv = no_ruv, summary_file = function(...) file.path(root, ...)))
        eval(parse(text = flag_code), env)
        env$factors_design
    }
    expect_false(flag(FALSE))
    file.create(file.path(root, "QC_figures", "ruv_factors_design.png"))
    expect_true(flag(FALSE))
    expect_false(flag(TRUE))
    # the paragraph's chunk: evaluated on the flag, directly after the figure's chunk
    start <- grep("^```\\{r factors-design, results = \"asis\", eval = factors_design\\}$", lines)
    expect_identical(length(start), 1L)
    grid <- which(lines == header)
    expect_identical(lines[(grid + 1L):(start - 1L)], c("show_figure(summary_file(\"QC_figures\", \"normalization_comparison_grid.png\"))", "```", ""))
    end <- start + which(lines[-seq_len(start)] == "```")[[1L]]
    printed <- utils::capture.output(eval(parse(text = lines[(start + 1L):(end - 1L)]), new.env()))
    expect_identical(paste(printed, collapse = "\n"), k327rTrxParagraph)
})

# ---- T11: the results summary carries the figure when the run wrote one, and misses nothing when it did not

k327rCopy <- function(paths, omic) {
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    testthat::local_mocked_bindings(getProjectPaths = function(...) paths, .package = "MultiScholaR")
    failures <- NULL
    utils::capture.output(failures <- suppressWarnings(suppressMessages(copyToResultsSummary(omic, "k327",
        contrasts_tbl = data.frame(contrasts = "groupB-groupA"), design_matrix = data.frame(Run = "S1", group = "A"),
        force = TRUE))))
    list(failed = vapply(failures, function(failure) basename(as.character(failure$source %||% "")), ""),
        qc = sort(list.files(file.path(paths$results_summary_dir, "QC_figures"))))
}

k327rCopyPaths <- function(root) {
    list(results_dir = file.path(root, "results"), results_summary_dir = file.path(root, "results_summary"),
        publication_graphs_dir = file.path(root, "pub"), time_dir = file.path(root, "time"), qc_dir = file.path(root, "qc"),
        da_output_dir = file.path(root, "da"), pathway_dir = file.path(root, "pathway"), source_dir = file.path(root, "source"),
        feature_qc_dir = file.path(root, "feature_qc"))
}

test_that("T11 proteomics, lipidomics and metabolomics: the copy holds the factor figure when the QC folder has it, and names no failure for it when it has not", {
    figures <- list(proteomics = "ruv_factors_design.png", lipidomics = c("pos_ruv_factors_design.png", "neg_ruv_factors_design.png"),
        metabolomics = c("lcms_pos_ruv_factors_design.png", "gcms_ruv_factors_design.png"))
    for (omic in names(figures)) {
        paths <- k327rCopyPaths(withr::local_tempdir())
        without <- k327rCopy(paths, omic)
        expect_false(any(grepl("ruv_factors_design", c(without$qc, without$failed), fixed = TRUE)), info = omic)
        for (figure in figures[[omic]]) png::writePNG(array(0.5, c(4L, 6L, 3L)), file.path(paths$feature_qc_dir, figure))
        with <- k327rCopy(paths, omic)
        expect_true(all(figures[[omic]] %in% with$qc), info = paste(omic, paste(with$qc, collapse = ",")))
        expect_identical(sort(setdiff(with$qc, figures[[omic]])), without$qc, info = omic)
        expect_identical(sort(with$failed), sort(without$failed), info = omic)
    }
})

test_that("T11 transcriptomics: the factor figure is an optional entry of the results-summary files, listed only when it exists", {
    root <- withr::local_tempdir()
    paths <- list(publication_graphs_dir = file.path(root, "graphs"), gene_qc_dir = file.path(root, "qc"), da_output_dir = file.path(root, "da"))
    for (path in paths) dir.create(path)
    names_of <- function(specs) vapply(specs, function(spec) basename(spec$source), "")
    without <- transcriptomicsResultsSummaryFiles(paths)
    expect_false("ruv_factors_design.png" %in% names_of(without))
    # a required figure is listed although it is absent
    expect_true("normalization_comparison_grid.png" %in% names_of(without))
    png::writePNG(array(0.5, c(4L, 6L, 3L)), file.path(paths$publication_graphs_dir, "ruv_factors_design.png"))
    with <- transcriptomicsResultsSummaryFiles(paths)
    expect_identical(with[seq_along(without)], without)
    expect_identical(length(with), length(without) + 1L)
    added <- with[[length(with)]]
    expect_identical(added[c("source", "dest", "is_dir")], list(source = file.path(paths$publication_graphs_dir, "ruv_factors_design.png"),
        dest = "QC_figures", is_dir = FALSE))
})

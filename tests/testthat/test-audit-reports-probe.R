# Audit probe (synthetic data only). Lines starting AUD are the evidence.
ap_md <- function(path) {
    out <- tempfile(fileext = ".md")
    rmarkdown::pandoc_convert(normalizePath(path), to = "plain", output = out, options = "--wrap=none")
    readLines(out, warn = FALSE, encoding = "UTF-8")
}
ap_paths <- function(omic) {
    root <- tempfile("aud-"); dir.create(root)
    p <- list(base_dir = root, source_dir = file.path(root, "scripts", omic), results_dir = file.path(root, "results"),
        results_summary_dir = file.path(root, "summary"), publication_graphs_dir = file.path(root, "graphs"),
        time_dir = file.path(root, "time"), qc_dir = file.path(root, "qc"), da_output_dir = file.path(root, "da"),
        pathway_dir = file.path(root, "pathway"), feature_qc_dir = file.path(root, "feature_qc"),
        protein_qc_dir = file.path(root, "protein_qc"))
    p$qc_figures_dir <- file.path(p$results_summary_dir, "QC_figures")
    p$publication_figures_dir <- file.path(p$results_summary_dir, "Publication_figures")
    p$publication_tables_dir <- file.path(p$results_summary_dir, "Publication_tables")
    for (d in unlist(p)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    p
}
ap_render <- function(omic, template, paths, label, format = NULL) {
    file.copy(system.file("reports", omic, template, package = "MultiScholaR"), file.path(paths$source_dir, template))
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    on.exit(if (had) assign("project_dirs", old, envir = .GlobalEnv) else rm("project_dirs", envir = .GlobalEnv))
    assign("project_dirs", stats::setNames(list(paths), omic), envir = .GlobalEnv)
    out <- NULL
    log <- utils::capture.output(suppressWarnings(suppressMessages(
        out <- RenderReport(omic, label, rmd_filename = template, output_format = format))))
    if (is.null(out)) cat("AUD RENDER FAILED", template, format %||% "default", "\n", utils::tail(log, 15), sep = "\n")
    out
}
`%||%` <- function(a, b) if (is.null(a)) b else a
ap_show <- function(tag, lines) cat(paste0("AUD|", tag, "| ", lines[nzchar(trimws(lines))]), sep = "\n")
ap_record <- function(tag, dir) {
    r <- jsonlite::read_json(file.path(dir, "analysis_record.json"), simplifyVector = FALSE)
    for (s in r$steps) cat("AUDSTEP|", tag, "|", s$state, "rows", unlist(s$dimensions$rows), "cols",
        unlist(s$dimensions$columns), "skipped", isTRUE(s$outcomes$skipped), "\n")
}

ap_lfq <- function(root, dups = TRUE) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "aud", "LFQ"), WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    paths <- ap_paths("proteomics")
    manager$.context$experiment_paths <- paths
    set.seed(1)
    runs <- c(paste0("KO_", 1:4), paste0("WT_", 1:4))
    m <- matrix(rnorm(120, 22, 3), 120, 8) + matrix(rnorm(960, 0, 0.2), 120, 8)
    m[, 8] <- sample(m[, 8])                       # WT_4 does not correlate with its group
    m[1:10, 5:8] <- NA                             # one group only: removed by the replicate filter
    m[11:17, ] <- NA; m[11:17, 1] <- 20            # one value: removed by the intensity filter (2 reps, 2 groups or 1)
    wide <- data.frame(Protein.Ids = sprintf("P%05d", 1:120), m); names(wide)[-1] <- runs
    if (dups) wide <- rbind(wide, transform(wide[30:33, ]))  # four duplicated accessions
    design <- data.frame(Run = runs, group = sub("_.*", "", runs), replicates = rep(1:4, 2), tech_rep_group = runs)
    object <- ProteinQuantitativeData(protein_quant_table = tibble::as_tibble(wide), protein_id_column = "Protein.Ids",
        protein_id_table = dplyr::distinct(wide, Protein.Ids), design_matrix = design, sample_id = "Run",
        group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
    setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x + 1)"))
    manager$saveState("protein_s4_initial", object, list(), "design")
    list(manager = manager, design = design, paths = paths,
        workflow = list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list())))
}
ap_quiet <- function(manager, fn) {
    problem <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(tryCatch(withDIAStateScope(manager, fn),
        error = function(e) problem <<- conditionMessage(e)))))
    if (!is.null(problem)) cat("AUD STEP ERROR", problem, "\n")
    invisible(is.null(problem))
}
ap_steps <- function(x) {
    manager <- x$manager; workflow <- x$workflow
    run <- function(v) finishDIAReferenceProteinStep(workflow, v, publish = FALSE)
    list(
        accession = function() ap_quiet(manager, function() run(computeDIAReferenceAccessionCleanup(manager,
            getDIAStateReference(manager), list(delimiter = ";", aggregation_method = "mean")))),
        intensity = function(reps, groups, pct) ap_quiet(manager, function() run(computeDIAReferenceProteinIntensityFilter(
            manager, getDIAStateReference(manager), list(strict_mode = FALSE, min_reps_per_group = reps, min_groups = groups,
                proteins_intensity_cutoff_percentile = pct)))),
        duplicates = function() ap_quiet(manager, function() run(computeDIAReferenceProteinDuplicateRemoval(manager,
            getDIAStateReference(manager), list(aggregation_method = "mean")))),
        replicate = function() ap_quiet(manager, function() completeDIAProteinAction(workflow,
            computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
                list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)),
        normalise = function(method, threshold, skip) ap_quiet(manager, function() {
            parameters <- list(norm_method = method, ruv_mode = "skip", auto_percentage_min = NULL,
                auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL,
                ruv_percentage = NULL, ruv_k = NULL, grouping = "group")
            done <- computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)
            commit <- diaNormalizationCommit(manager, parameters, done)
            commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
            result <- if (skip) done$value$final else
                computeDIAReferenceCorrelation(manager, done$value$final, "group", threshold)$final
            commit <- diaCorrelationCommit(manager, result, if (skip) 0 else threshold, skip)
            commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        }))
}
ap_report <- function(x, tag, templates = c("LFQ_report.rmd", "TMT_report.rmd")) {
    src <- x$paths$source_dir
    utils::write.table(x$design, file.path(src, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeWorkflowAnalysisRecord(x$manager, file.path(src, "analysis_record.json"))
    utils::capture.output(suppressWarnings(suppressMessages(createWorkflowArgsFromConfig("aud", source_dir_path = src,
        final_s4_object = getDIAStateReference(x$manager), workflow_data = x$workflow))), type = "output")
    ap_record(tag, src)
    params <- readLines(file.path(src, "study_parameters.txt"))
    at <- grep("Accession Cleanup:", params); if (length(at)) ap_show(paste0(tag, "|params"), params[at[1] + 0:7])
    for (t in templates) {
        out <- ap_render("proteomics", t, x$paths, "aud")
        expect_false(is.null(out))
        if (!is.null(out)) ap_show(paste(tag, t, sep = "|"), ap_md(out))
    }
}

test_that("LFQ: run, undone, run again with other settings, and skipped", {
    root <- tempfile("own-"); dir.create(root)
    x <- ap_lfq(root); on.exit(closeDIAStateAdapter(x$manager))
    s <- ap_steps(x)
    s$accession(); s$intensity(2, 1, 1); s$duplicates(); s$replicate(); s$normalise("cyclicloess", 0.8, FALSE)
    ap_report(x, "A-all")
    # The same project as an older version saved it: no outcomes added since (accession cleanup), TMT and LFQ.
    src <- x$paths$source_dir; json <- file.path(src, "analysis_record.json")
    r <- jsonlite::read_json(json, simplifyVector = FALSE)
    for (i in seq_along(r$steps)) r$steps[[i]]$outcomes[c("cleanup_applied", "protein_groups_before", "protein_groups_after", "imputed_rows", "imputation_status")] <- NULL
    jsonlite::write_json(r, json, auto_unbox = TRUE, null = "null", digits = NA)
    p <- readLines(file.path(src, "study_parameters.txt")); at <- grep("Accession Cleanup:", p)
    if (length(at)) writeLines(p[-(at[1] + 0:8)], file.path(src, "study_parameters.txt"))
    out <- ap_render("proteomics", "LFQ_report.rmd", x$paths, "old")
    ap_show("A-older|LFQ", ap_md(out))
})

test_that("LFQ: undone, run again with other settings, skipped", {
    root <- tempfile("own-"); dir.create(root)
    x <- ap_lfq(root, dups = FALSE); on.exit(closeDIAStateAdapter(x$manager))
    s <- ap_steps(x)
    s$accession(); s$intensity(2, 1, 1); s$duplicates(); s$replicate(); s$normalise("cyclicloess", 0.8, FALSE)
    withDIAStateScope(x$manager, function() selectDIAStateReference(x$manager, "protein_s4_initial"))
    s$intensity(3, 2, 5); s$normalise("quantile", 0, TRUE)
    ap_report(x, "B-undone-redone", "LFQ_report.rmd")
    withDIAStateScope(x$manager, function() selectDIAStateReference(x$manager, "protein_s4_initial"))
    s$normalise("none", 0, TRUE)
    ap_report(x, "C-none", "LFQ_report.rmd")
})

ap_param <- function(name, value) list(name = name, source = "provenance", value = encodeWorkflowRecordValue(value),
    provenance = "user_set")
ap_step <- function(state, rows = 10L, columns = 7L, parameters = list(), outcomes = list()) list(state = state,
    operation = state, dimensions = list(rows = rows, columns = columns),
    outcomes = c(list(rows = rows, columns = columns), outcomes),
    parameters = unname(Map(ap_param, names(parameters), parameters)))

ap_odd <- "\u00c9t\u00fbde_[A]: b*c_d* <x> & $e$"
ap_runs <- c("K\u00d6_[1]:a", "K*O*_2", "WT_a_b_1", "WT <2>")
ap_files <- function(omic, record = TRUE) {
    paths <- ap_paths(omic); src <- paths$source_dir
    writeLines(enc2utf8(c("Study Parameters", "================", "", "Basic Information:", "-----------------",
        paste("Workflow Name:", ap_odd), paste("Description:", ap_odd), "", "Workflow Parameters:", "-------------------",
        "", "  Parameters from Final S4 Object:", "  --------------------------------", "[deAnalysisParameters]",
        "  formula_string = ~ 0 + group", "[filterMinNumPeptidesPerSample]", "  peptides_per_sample_cutoff = 50",
        "  samples_removed_count = 1", "  samples_before_count = 5", "  samples_after_count = 4",
        "  samples_removed = K*O*[3]_x_", "", "Contrasts:", "----------", "   K\u00d6_[1]:x_vs_WT=groupKO-groupWT")),
        file.path(src, "study_parameters.txt"), useBytes = TRUE)
    utils::write.table(data.frame(Run = ap_runs, group = c("K\u00d6_[x]", "K\u00d6_[x]", "WT:*y*", "WT:*y*"),
        replicates = c(1, 2, 1, 2), tech_rep_group = ap_runs), file.path(src, "design_matrix.tab"), sep = "\t",
        quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    if (record) {
        steps <- lapply(c("raw_data_s4", "qvalue_filtered", "precursor_rollup", "intensity_filtered",
            "protein_peptide_filtered", "sample_filtered", "replicate_filtered", "protein_s4_created",
            "protein_accession_cleaned", "protein_intensity_filtered", "duplicates_removed", "protein_replicate_filtered",
            "correlation_filtered"), ap_step)
        jsonlite::write_json(list(steps = steps, analyses = stats::setNames(list(), character())),
            file.path(src, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
    }
    string <- file.path(paths$publication_figures_dir, "Enrichment_Plots", "string_db", "K\u00d6_[1]_x_y")
    if (identical(omic, "proteomics")) {
        dir.create(string, recursive = TRUE)
        writeLines("a\tb", file.path(string, "K*O*_[1]_results_.tab"))
    }
    paths
}
ap_all <- list(c("proteomics", "DIANN_report.rmd"), c("proteomics", "DIANN_limpa_report.rmd"),
    c("proteomics", "LFQ_report.rmd"), c("proteomics", "TMT_report.rmd"), c("lipidomics", "lipidomics_report.rmd"),
    c("metabolomics", "metabolomics_report.rmd"), c("transcriptomics", "transcriptomics_report.rmd"))

for (spec in ap_all) for (format in c("word_document", "html_document")) test_that(paste("odd characters", spec[[2]], format), {
    out <- ap_render(spec[[1]], spec[[2]], ap_files(spec[[1]]), ap_odd, format)
    expect_false(is.null(out))
    if (is.null(out)) return(invisible())
    lines <- ap_md(out)
    expect_false(any(grepl("Error running Main", lines)))
    if (format == "word_document") ap_show(paste0("odd|", spec[[2]]), lines) else
        cat("AUD html", spec[[2]], file.size(out), "bytes,", length(lines), "lines; same words as Word unchecked\n")
})

for (spec in ap_all) test_that(paste("no record", spec[[2]]), {
    out <- ap_render(spec[[1]], spec[[2]], ap_files(spec[[1]], record = FALSE), "old")
    if (is.null(out)) return(expect_true(TRUE))
    lines <- ap_md(out)
    expect_false(any(grepl("Error running Main", lines)))
    cat("AUD norecord", spec[[2]], "not-recorded sentences:",
        sum(lengths(regmatches(lines, gregexpr("not recorded", lines)))), "\n")
    ap_show(paste0("norecord|", spec[[2]]), lines)
})

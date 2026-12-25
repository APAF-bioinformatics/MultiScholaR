# Audit probe (synthetic data only): the groups' RUV design as the application runs it, with no factor and with factors.
r3e <- new.env(parent = environment())
for (f in c("test-kit243-summary-current-outputs.R", "test-audit-reports-probe.R")) for (e in parse(testthat::test_path(f)))
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, r3e)
r3_declared <- function(rule, k, tag) {
    fx <- r3e$protNormCoreOwner(parent.frame())
    fx$workflow$contrasts_tbl <- r3e$k212ProtContrasts
    fx$paths$da_output_dir <- file.path(fx$root, "results", "proteomics", "da_output"); fx$paths$pathway_dir <- file.path(fx$root, "pathway")
    for (path in fx$paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    protNormCoreQuiet(withDIAStateScope(fx$manager, function() {
        parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL, separation_metric = NULL,
            k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = k, grouping = "group",
            ruv_design = "groups_all_features", ruv_k_rule = rule, ruv_k_seed = 7L)
        done <- computeDIAReferenceNormalization(fx$manager, getDIAStateReference(fx$manager), parameters)
        for (commit in list(diaNormalizationCommit(fx$manager, parameters, done)))
            commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        commit <- diaCorrelationCommit(fx$manager, done$value$final, 0, TRUE)
        commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    r3e$k212ProtDa(fx)
    paths <- r3e$ap_paths("proteomics")
    x <- list(manager = fx$manager, paths = paths, workflow = fx$workflow, design = data.frame(Run = c("a", "b"), group = c("g", "h"), replicates = 1:2, tech_rep_group = c("a", "b")))
    withDIAStateScope(fx$manager, function() r3e$ap_report(x, tag, "LFQ_report.rmd"))
    r <- jsonlite::read_json(file.path(paths$source_dir, "analysis_record.json"), simplifyVector = FALSE)
    for (st in r$steps) if (grepl("ruv|norm", st$state)) cat("R3REC|", tag, "|", st$state, as.character(jsonlite::toJSON(st$outcomes, auto_unbox = TRUE, null = "null")), "\n")
    cat("R3MOD|", tag, "|", as.character(jsonlite::toJSON(r$analyses$differential_abundance$model, auto_unbox = TRUE, null = "null")), "\n")
    cat(paste0("R3SETT|", tag, "|", grep("Methods text|Not applied|factors applied", readLines(file.path(paths$source_dir, "study_parameters.txt")), value = TRUE)), sep = "\n")
}
test_that("declared design, rule", r3_declared("num_sv_be", NULL, "declared-rule"))
test_that("declared design, one factor", r3_declared("user", 1L, "declared-one"))

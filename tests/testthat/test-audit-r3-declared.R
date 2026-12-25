# Audit probe (synthetic data only): the groups' RUV design as the application runs it, with no factor and with two.
for (e in parse(testthat::test_path("test-audit-reports-probe.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
r3_declared <- function(rule, k, tag) {
    root <- tempfile("own-"); dir.create(root)
    x <- ap_lfq(root, dups = FALSE); on.exit(closeDIAStateAdapter(x$manager))
    s <- ap_steps(x)
    s$accession(); s$intensity(2, 1, 1); s$duplicates(); s$replicate()
    ap_quiet(x$manager, function() {
        parameters <- list(norm_method = "cyclicloess", ruv_mode = "automatic", auto_percentage_min = 1, auto_percentage_max = 20,
            separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE, ruv_percentage = 5, ruv_k = k, grouping = "group",
            ruv_design = "groups_all_features", ruv_k_rule = rule)
        done <- computeDIAReferenceNormalization(x$manager, getDIAStateReference(x$manager), parameters)
        commit <- diaNormalizationCommit(x$manager, parameters, done)
        commitDIAReferenceState(x$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        commit <- diaCorrelationCommit(x$manager, done$value$final, 0, TRUE)
        commitDIAReferenceState(x$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    })
    x$paths$da_output_dir <- file.path(root, "da"); dir.create(x$paths$da_output_dir)
    ap_quiet(x$manager, function() {
        data <- new.env(parent = emptyenv()); data$current_s4_object <- getDIAStateReference(x$manager)
        contrasts <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT", full_format = "KO_vs_WT=groupKO-groupWT")
        data$contrasts_available <- contrasts$contrasts
        runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data, x$workflow, x$paths,
            contrasts = contrasts, publish = FALSE)
    })
    ap_report(x, tag, "LFQ_report.rmd")
    r <- jsonlite::read_json(file.path(x$paths$source_dir, "analysis_record.json"), simplifyVector = FALSE)
    for (st in r$steps) if (grepl("ruv|norm", st$state)) cat("R3REC|", tag, "|", st$state, as.character(jsonlite::toJSON(st$outcomes, auto_unbox = TRUE, null = "null")), "\n")
    cat("R3MOD|", tag, "|", as.character(jsonlite::toJSON(r$analyses$differential_abundance$model, auto_unbox = TRUE, null = "null")), "\n")
    cat(paste0("R3SETT|", tag, "|", grep("Methods text|Not applied|factors applied", readLines(file.path(x$paths$source_dir, "study_parameters.txt")), value = TRUE)), sep = "\n")
}
test_that("declared design, rule", r3_declared("num_sv_be", NA, "declared-rule"))
test_that("declared design, two factors", r3_declared("user", 2L, "declared-two"))

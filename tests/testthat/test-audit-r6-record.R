# Audit probe (synthetic data only): the lipid and metabolite record's fitted formula, an older project's record, its replay,
# and a refused run after a successful one. Lines starting R6 are the evidence.
r6 <- new.env(parent = environment())
for (f in c("test-kit320-batch-exact-se.R", "test-kit313-replay-091-records.R", "test-audit-r4-real.R", "test-audit-r5-batch.R"))
    for (e in parse(testthat::test_path(f))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) {
        if (f %in% c("test-audit-r4-real.R", "test-audit-r5-batch.R") && !as.character(e[[2L]])[1L] %in% c("r4_try")) next
        eval(e, r6)
    }
r6_say <- function(...) cat("R6|", ..., "\n")
r6_cases <- list(alone = quote(kit320BatchParameters),
    factor = quote(utils::modifyList(kit320BatchParameters, list(ruv_design = "groups_all_features_batch", ruv_k = 1L, ruv_k_rule = "user"))),
    none = quote(list(ruv_design = "none", ruv_grouping_variable = "group", ruv_k = NULL, ruv_k_rule = NULL, ruv_k_seed = NULL)))
r6_read <- function(owner, dir) { p <- file.path(dir, "analysis_record.json"); writeWorkflowAnalysisRecord(owner, p); jsonlite::read_json(p, simplifyVector = FALSE) }
r6_model <- function(record) record$analyses$differential_abundance$model$formula_used
r6_long <- function(done, omic) { t <- as.data.frame(done$results[[if (omic == "lipidomics") "da_lipids_long" else "da_metabolites_long"]]); t[order(t$assay, t[[grep("_id$", names(t))[1L]]]), ] }
for (omic in c("lipidomics", "metabolomics")) for (case in names(r6_cases)) local({
    omic <- omic; case <- case
    test_that(paste("r6", omic, case), r6$r4_try(paste("r6", omic, case), {
        tag <- paste(omic, case)
        binding <- omicsDeclarationBindings()[[omic]]; q <- r6$kit320Quiet
        env <- environment()
        fx <- r6$kit320OwnerFixture(omic, env)
        pre <- unlist(fx$owner$.context$snapshot$state_history)
        ruv <- q(runWorkflowOmicsReferenceRuv(binding, fx$owner, eval(r6_cases[[case]], r6), list()))
        run <- function(settings = r6$kit320DaSettings, contrasts = fx$contrasts) q(runWorkflowOmicsReferenceDaAnalysis(binding, fx$owner, ruv$reference, settings, contrasts))
        # 1. a project of an earlier build: its manifest holds the typed formula
        old <- with_mocked_bindings(run(), omicsDaFittedFormula = function(formula, args) formula, .package = "MultiScholaR")
        src <- fx$source_dir
        saved <- r6_read(fx$owner, src)
        r6_say(tag, "| older record formula:", r6_model(saved), "| save status in the new build:", workflowSummarySaveStatus(fx$owner, src))
        r6_say(tag, "| DA status:", workflowDaResultStatus(fx$owner), "| older record as the report prints it:",
            reportBatchFormula(r6_model(saved), reportDeclaredRuv(saved$steps, saved$analyses$differential_abundance$model)))
        # 2. replay of the older record under the new code
        store_before <- unlist(fx$owner$.context$snapshot$state_history)
        r6$r4_try(paste(tag, "replay"), {
            replay <- r6$kit313rReplay(fx$owner, src, pre, fx$paths)
            r6_say(tag, "| replay states identical:", identical(replay$replay$states, store_before), "| mismatches:", length(replay$replay$mismatches), paste(replay$replay$mismatches, collapse = "; "),
                "| fields:", paste(names(replay$replay), collapse = ","))
        })
        # 3. the same analysis run again in the new build
        new <- run()
        now <- r6_read(fx$owner, withr::local_tempdir())
        r6_say(tag, "| rerun formula:", r6_model(now), "| results identical:", identical(r6_long(old, omic), r6_long(new, omic)),
            "| save status after the rerun, no other change:", workflowSummarySaveStatus(fx$owner, src))
        a <- saved; b <- now; a$analyses$differential_abundance$model$formula_used <- b$analyses$differential_abundance$model$formula_used <- NULL
        r6_say(tag, "| DA block identical apart from the field:", identical(a$analyses$differential_abundance, b$analyses$differential_abundance))
        r6$r4_try(paste(tag, "replay new"), {
            replay <- r6$kit313rReplay(fx$owner, src, pre, fx$paths)
            r6_say(tag, "| new record replays: states", identical(replay$replay$states, store_before), "mismatches", length(replay$replay$mismatches))
        })
        # 4. the fit: moderated P against a direct limma fit with the printed formula (no missing values in the features compared)
        r6$r4_try(paste(tag, "fit"), {
            object <- readWorkflowOmicsState(binding, fx$owner, ruv$reference); d <- as.data.frame(object@design_matrix)
            long <- r6_long(new, omic); id <- grep("_id$", names(long), value = TRUE)[1L]
            for (assay in c("pos", "neg")) {
                x <- r6$kit320Matrix(assay, 40L, seed = if (assay == "pos") 3202L else 3203L)
                pd <- data.frame(group = factor(d$group), batch = factor(d$batch)); w <- object@args$ruv_factors[[assay]]$W
                f <- r6_model(now); if (!is.null(w)) { pd <- cbind(pd, w); f <- paste(f, "+", paste(colnames(w), collapse = " + ")) }
                full <- rowSums(is.na(x)) == 0L
                for (g in unique(c(f, sub(" + batch", "", f, fixed = TRUE)))) {
                    m <- stats::model.matrix(stats::as.formula(g), pd); L <- limma::lmFit(x[full, ], m)
                    s <- as.data.frame(long)[long$assay == assay, ]; lfc <- stats::setNames(s$logFC, s[[id]])
                    d_fc <- L$coefficients[, 2L] - L$coefficients[, 1L]
                    r6_say(tag, assay, "|", g, "| features", sum(names(d_fc) %in% names(lfc)), "| largest logFC difference", format(max(abs(d_fc - lfc[names(d_fc)]), na.rm = TRUE)))
                }
            }
        })
        # 5. a refused run after the success
        before <- fx$owner$.context$snapshot$da_results$entity_id
        bad <- fx$contrasts; bad$contrasts <- "groupC-groupA"; bad$friendly_names <- "C vs A"; bad$full_format <- "C_vs_A=groupC-groupA"
        for (attempt in list(list("other comparison", r6$kit320DaSettings, bad), list("other formula", utils::modifyList(r6$kit320DaSettings, list(formula_string = "~ group", da_q_val_thresh = 0.01)), fx$contrasts))) {
            message <- tryCatch({ run(attempt[[2L]], attempt[[3L]]); "NOT refused" }, error = conditionMessage)
            after <- r6_read(fx$owner, withr::local_tempdir()); da <- after$analyses$differential_abundance
            r6_say(tag, "| refused:", attempt[[1L]], "|", gsub("\n", " ", substr(message, 1, 200)), "| earlier manifest kept:", identical(before, fx$owner$.context$snapshot$da_results$entity_id),
                "| record says", r6_model(after), paste(vapply(da$contrasts, function(x) as.character(x$friendly_names), ""), collapse = ","), "| DA status", workflowDaResultStatus(fx$owner), "| save status", workflowSummarySaveStatus(fx$owner, src))
        }
        # 6. settings file text before and after
        lines <- workflowRuvDesignStudyLines(now); none <- now; none$analyses$differential_abundance <- NULL
        r6_say(tag, "| settings before a DA:", paste(workflowRuvDesignStudyLines(none), collapse = " / "))
        r6_say(tag, "| settings after a DA:", grep("Methods text", lines, value = TRUE))
    }))
})

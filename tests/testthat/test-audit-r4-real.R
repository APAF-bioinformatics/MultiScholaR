# Audit probe (synthetic data only): real RUV runs of every omic, the record they leave, and the report beside an earlier
# run's settings file and result files. Lines starting R4 are the evidence.
r4 <- new.env(parent = environment())
for (f in c("test-audit-r3-renders.R", "test-kit129-run-path.R", "test-kit243-summary-current-outputs.R", "test-audit-reports-probe.R"))
    for (e in parse(testthat::test_path(f))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, r4)
r4_zero <- function(fn) { code <- paste(deparse(fn), collapse = "\n"); out <- eval(parse(text = gsub("sd = 0.6", "sd = 0", code, fixed = TRUE))); environment(out) <- environment(fn); out }

r4_report <- function(manager, omic, tag, templates, leftover = TRUE) {
    paths <- r4$ap_paths(omic); src <- paths$source_dir
    kind <- c(proteomics = "lfq", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")[[omic]]
    r4$r3_earlier(paths, kind)
    if (leftover) r4$au_publication(paths, kind, omic)
    if (leftover) file.create(file.path(paths$da_output_dir, "da_proteins_long_annot.xlsx"))
    utils::write.table(data.frame(Run = paste0("s", 1:4), group = c("a", "a", "b", "b"), replicates = c(1, 2, 1, 2), tech_rep_group = paste0("s", 1:4)),
        file.path(src, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeWorkflowAnalysisRecord(manager, file.path(src, "analysis_record.json"))
    r <- jsonlite::read_json(file.path(src, "analysis_record.json"), simplifyVector = FALSE)
    for (st in r$steps) if (grepl("ruv|norm", st$operation)) { o <- st$outcomes; cat("R4REC|", tag, "|", st$operation, substr(as.character(jsonlite::toJSON(o[grepl("^ruv_design$|applied|^k|ruv_k|^ruv_mode|batch", names(o))], auto_unbox = TRUE, null = "null")), 1, 900), "\n") }
    m <- r$analyses$differential_abundance$model
    cat("R4MOD|", tag, "|", as.character(jsonlite::toJSON(m[intersect(names(m), c("model", "formula_used", "w_terms", "k", "ruv_mode", "tested_matrix", "ruv_design", "ruv_da_method"))], auto_unbox = TRUE, null = "null")), "\n")
    for (t in templates) {
        out <- r4$ap_render(omic, t, paths, "aud", "word_document")
        if (is.null(out)) { cat("R4|", tag, "|", t, "| RENDER FAILED\n"); next }
        lines <- r4$ap_md(out)
        lines <- lines[grepl("RUV|nwanted|using the formula|abundance matrix|EARLIER|No differential|oddformula|model formula|remained for", lines)]
        cat(paste0("R4|", tag, "|", t, "| ", substr(lines, 1, 900)), sep = "\n")
    }
}
r4_try <- function(tag, code) { problem <- tryCatch({ code; NULL }, error = function(e) conditionMessage(e)); if (!is.null(problem)) cat("R4ERR|", tag, "|", problem, "\n"); testthat::succeed() }

r4_auto <- function(...) { p <- r4$kit129ProtParameters("automatic"); p[c("auto_percentage_min", "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty")] <- list(5, 10, "max_difference", 0.5, TRUE); c(p, list(...)) }
r4_prot_da <- function(fx) r4$k212ProtDa(fx)
r4_prot <- function(tag, sets, mock = FALSE, batch = FALSE) {
    if (mock) testthat::local_mocked_bindings(computeProtRuvModelFactors = function(theObject, ...) list(status = "none", k = 0L,
        reason = "the count found no unwanted factor (k = 0)", ruv_k_rule = "num_sv_be", ruv_k_estimate = 0L, k_estimate = NULL,
        W = NULL, controls = NULL, ruv_controls = "all"), .package = "MultiScholaR")
    fx <- if (batch) {
        real <- protNormCoreOwner
        environment(real) <- list2env(list(makeWorkflowCheckpointProtein = function(recipe) {
            object <- makeWorkflowCheckpointProtein(recipe); d <- object@design_matrix
            unit <- match(d$tech_rep_group, unique(d$tech_rep_group)); object@design_matrix$batch <- paste0("b", unit %% 2L + 1L); object }), parent = environment(protNormCoreOwner))
        real(environment())
    } else protNormCoreOwner(environment())
    fx$workflow$contrasts_tbl <- r4$k212ProtContrasts
    fx$paths$da_output_dir <- file.path(fx$root, "da"); fx$paths$pathway_dir <- file.path(fx$root, "pathway")
    for (path in fx$paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    start <- fx$manager$current_state
    for (p in sets) protNormCoreQuiet(withDIAStateScope(fx$manager, function() {
        selectDIAStateReference(fx$manager, start)
        done <- computeDIAReferenceNormalization(fx$manager, getDIAStateReference(fx$manager), p)
        commit <- diaNormalizationCommit(fx$manager, p, done)
        commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        commit <- diaCorrelationCommit(fx$manager, done$value$final, 0, TRUE)
        commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    r4_prot_da(fx)
    withDIAStateScope(fx$manager, function() r4_report(fx$manager, "proteomics", tag, c("LFQ_report.rmd", "TMT_report.rmd", "DIANN_report.rmd")))
}
r4_declared <- function(design = "groups_all_features", rule = "user", k = 1L, ...) { p <- r4$kit129ProtParameters(); p["ruv_k"] <- list(k); c(p, list(ruv_design = design, ruv_k_rule = rule, ruv_k_seed = 7L, ...)) }
r4_skip <- function() r4$kit129ProtParameters("skip")
test_that("prot k0", r4_try("prot-k0", r4_prot("prot-k0", list(r4_auto(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", ruv_k_seed = NULL)), mock = TRUE)))
test_that("prot rule", r4_try("prot-rule", r4_prot("prot-rule", list(r4_auto(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", ruv_k_seed = NULL)))))
test_that("prot k1", r4_try("prot-k1", r4_prot("prot-k1", list(r4_declared()))))
test_that("prot legacy", r4_try("prot-legacy", r4_prot("prot-legacy", list(r4$kit129ProtParameters("manual")))))
test_that("prot declared then legacy", r4_try("prot-k1-legacy", r4_prot("prot-k1-legacy", list(r4_declared(), r4$kit129ProtParameters("manual")))))
test_that("prot declared then skip", r4_try("prot-k1-skip", r4_prot("prot-k1-skip", list(r4_declared(), r4_skip()))))
test_that("prot skip", r4_try("prot-skip", r4_prot("prot-skip", list(r4_skip()))))
test_that("prot none", r4_try("prot-none", r4_prot("prot-none", list(c(r4$kit129ProtParameters("automatic"), list(ruv_design = "none"))))))
test_that("prot batch", r4_try("prot-batch-model", r4_prot("prot-batch-model", list(c(r4$kit129ProtParameters("automatic"), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))), batch = TRUE)))
test_that("prot factors batch", r4_try("prot-batch-factors", r4_prot("prot-batch-factors", list(r4_declared("groups_all_features_batch", ruv_batch_column = "batch")), batch = TRUE)))

r4_omics <- function(omic, tag, parameters, zero = FALSE, batch = FALSE, da = TRUE, undone = FALSE) {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    made <- r4$kit129OmicsObject; maker <- if (zero) r4_zero(made) else made
    if (batch) { inner <- maker; maker <- function(...) { o <- inner(...); o@design_matrix$batch <- rep(c("b1", "b2"), 6L); o } }
    owner_fn <- r4$kit129OmicsOwner; environment(owner_fn) <- list2env(list(kit129OmicsObject = maker), parent = r4)
    fx <- owner_fn(omic, env = environment())
    binding <- omicsDeclarationBindings()[[omic]]
    begun <- fx$owner$current_state
    first <- withWorkflowStateScope(fx$owner, function() getWorkflowStateReference(fx$owner))
    if (is.null(parameters)) source <- withWorkflowStateScope(fx$owner, function() getWorkflowStateReference(fx$owner)) else {
        ruv <- r4$kit129Quiet(runWorkflowOmicsReferenceRuv(binding, fx$owner, parameters, list())); source <- ruv$reference }
    if (undone) { withWorkflowStateScope(fx$owner, function() selectWorkflowStateReference(fx$owner, begun)); source <- first }
    if (da) r4$kit129Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fx$owner, source, list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), fx$contrasts))
    r4_report(fx$owner, omic, tag, paste0(omic, "_report.rmd"))
}
for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic; q <- function(...) r4$kit129OmicsRuvParameters(...)
    test_that(paste(omic, "real runs"), {
        r4_try(paste0(omic, "-k1"), r4_omics(omic, paste0(omic, "-k1"), q()))
        r4_try(paste0(omic, "-rule"), r4_omics(omic, paste0(omic, "-rule"), q(ruv_k = NULL, ruv_k_rule = "num_sv_be")))
        r4_try(paste0(omic, "-k0"), r4_omics(omic, paste0(omic, "-k0"), q(ruv_k = NULL, ruv_k_rule = "num_sv_be"), zero = TRUE))
        r4_try(paste0(omic, "-none"), r4_omics(omic, paste0(omic, "-none"), utils::modifyList(q("none"), list(ruv_k = NULL, ruv_k_rule = NULL))))
        r4_try(paste0(omic, "-never"), r4_omics(omic, paste0(omic, "-never"), NULL))
        r4_try(paste0(omic, "-k1-undone"), r4_omics(omic, paste0(omic, "-k1-undone"), q(), undone = TRUE))
        r4_try(paste0(omic, "-k1-noda"), r4_omics(omic, paste0(omic, "-k1-noda"), q(), da = FALSE))
        r4_try(paste0(omic, "-batch-model"), r4_omics(omic, paste0(omic, "-batch-model"), c(utils::modifyList(q("batch_in_model"), list(ruv_k = NULL, ruv_k_rule = NULL)), list(ruv_batch_column = "batch")), batch = TRUE))
        r4_try(paste0(omic, "-batch-factors"), r4_omics(omic, paste0(omic, "-batch-factors"), c(q("groups_all_features_batch"), list(ruv_batch_column = "batch")), batch = TRUE))
    })
})

r4_limpa <- function(tag, args, mock = FALSE) {
    fx <- protNormW1LimpaOwner(environment())
    fx$paths$da_output_dir <- file.path(fx$root, "da"); dir.create(fx$paths$da_output_dir)
    fx$workflow <- list2env(as.list(fx$workflow)); fx$workflow$contrasts_tbl <- r4$k212ProtContrasts
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    r4$kit129Quiet(withDIAStateScope(fx$manager, function() {
        commit <- diaCorrelationCommit(fx$manager, getDIAStateReference(fx$manager), 0, TRUE)
        commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        if (is.null(args)) return()
        p <- do.call(resolveDIARuvCovariatesParameters, c(list(list(), "group"), args))
        run <- computeDIAReferenceRuvCovariates(fx$manager, getDIAStateReference(fx$manager), p)
        commit <- diaRuvCovariatesCommit(fx$manager, p, run)
        commitDIAReferenceState(fx$manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    r4_prot_da(fx)
    withDIAStateScope(fx$manager, function() r4_report(fx$manager, "proteomics", tag, "DIANN_limpa_report.rmd"))
}
test_that("limpa", {
    r4_try("limpa-never", r4_limpa("limpa-never", NULL))
    r4_try("limpa-legacy", r4_limpa("limpa-legacy", list()))
    r4_try("limpa-rule", r4_limpa("limpa-rule", list(ruv_control_rule = "all_features", ruv_k_rule = "num_sv_be", ruv_k_seed = 5L)))
    r4_try("limpa-k1", r4_limpa("limpa-k1", list(ruv_control_rule = "all_features", ruv_k_rule = "user", ruv_k = 1L, ruv_k_seed = 5L)))
    r4_try("limpa-correction", r4_limpa("limpa-correction", list(ruv_mode = "correction")))
})
r4_trx <- function(tag, parameters) {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fx <- r4$kit129TrxOwner(env = environment())
    if (!is.null(parameters)) r4$kit129Quiet(runTrxReferenceRuvs(fx$owner, NULL, list(), design_parameters = parameters))
    r4_report(fx$owner, "transcriptomics", tag, "transcriptomics_report.rmd")
}
test_that("trx", {
    r4_try("trx-rule", r4_trx("trx-rule", trxRuvDesignParameters("groups_all_features", NULL, "num_sv_be")))
    r4_try("trx-k2", r4_trx("trx-k2", trxRuvDesignParameters("groups_all_features", 2L, "user")))
    r4_try("trx-none", r4_trx("trx-none", trxRuvDesignParameters("none", NULL, NULL)))
})

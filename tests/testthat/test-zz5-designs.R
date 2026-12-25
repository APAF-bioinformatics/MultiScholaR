library(testthat)
# Audit probe (not for merge): what the record says of RUV for every design, without a load and after an .rds load; the file holds the supplied list as an export writes it.
zz4Assign <- function(files, env) for (f in files) for (e in parse(testthat::test_path(f))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
zz4Assign(c("test-kit129-run-path.R", "test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R", "test-ux-fix2-session-rds.R"), environment())
zz4P <- function(design, k = 1L, rule = "user", grouping = "group", ids = NULL, batch = NULL) { p <- list(ruv_design = design, ruv_grouping_variable = grouping, ruv_k = k, ruv_k_rule = rule, ruv_k_seed = NULL, ruv_control_ids = ids); if (!is.null(batch)) p$ruv_batch_column <- batch; p }
ids <- c(sprintf("pos_f%03d", 11:50), sprintf("neg_f%03d", 11:50))
zz4Designs <- list(list("groups, typed", zz4P("groups_all_features")), list("groups, estimated", zz4P("groups_all_features", NULL, "num_sv_be")), list("first pass, typed", zz4P("first_pass_nulls")), list("first pass, estimated", zz4P("first_pass_nulls", NULL, "num_sv_be")),
  list("technical replicates", zz4P("technical_replicates", grouping = NULL)), list("supplied controls", zz4P("supplied_controls", ids = ids)), list("supplied controls, three not in the data", zz4P("supplied_controls", ids = c(ids, "nope1", "nope2", "Nope3"))),
  list("supplied controls, one removed as internal standard", zz4P("supplied_controls", ids = c(ids, "is_removed")), itsd = "is_removed"), list("supplied controls, only one assay's rows complete", zz4P("supplied_controls", ids = ids), holes = TRUE),
  list("supplied controls, the list on the bus grown since the run", zz4P("supplied_controls", ids = ids), held = c(ids, "pos_f001", "pos_f002", "neg_f001")), list("supplied controls, the list on the bus shortened since the run", zz4P("supplied_controls", ids = ids), held = ids[-1]), list("batch in the model", zz4P("batch_in_model", NULL, NULL, batch = "batch")), list("groups and batch", zz4P("groups_all_features_batch", batch = "batch")), list("typed k of 2", zz4P("groups_all_features", 2L)))
for (omic in c("lipidomics", "metabolomics")) for (x in zz4Designs) test_that(paste(omic, x[[1]]), {
  skip_if_not(workflowOwnerCapable()); withr::local_options(MultiScholaR.ruv_design_panel = TRUE); case <- omicsSessionCase(omic); binding <- omicsDeclarationBindings()[[omic]]
  cat("\n######## ", omic, " | ", x[[1]], "\n", sep = "")
  out <- tryCatch({
    object <- kit129OmicsObject(omic, technical = identical(x[[2]]$ruv_design, "technical_replicates")); if (!is.null(x[[2]]$ruv_batch_column)) object@design_matrix$batch <- rep(c("b1", "b2"), 6L)
    if (length(x[[2]]$ruv_control_ids)) object@args[[QC_PROTECTED_ARGS_KEY]] <- x[[2]]$ruv_control_ids
    if (!is.null(x$itsd)) object@args$ITSDNormalization <- list(removed_itsd = TRUE, itsd_features_per_assay = list(LCMS_Pos = x$itsd))
    if (isTRUE(x$holes)) { sl <- if (identical(omic, "lipidomics")) "lipid_data" else "metabolite_data"; tt <- methods::slot(object, sl); num <- which(vapply(tt[[1L]], is.numeric, NA)); idc <- vapply(tt[[1L]], function(z) any(z %in% ids), NA); rows <- which(tt[[1L]][[which(idc)[1L]]] %in% ids[1:7]); tt[[1L]][rows, num[1L]] <- NA_real_; methods::slot(object, sl) <- tt }
    fixture <- if (identical(omic, "lipidomics")) lipidDeclarationsOwner(withr::local_tempdir(), object = object) else metabDeclarationsOwner(withr::local_tempdir(), object = object); withr::defer(closeDIAStateAdapter(fixture$owner))
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE); da <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    ruv <- kit129Quiet(runWorkflowOmicsReferenceRuv(binding, fixture$owner, x[[2]], list())); first <- kit129Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, ruv$reference, da, contrasts))
    without <- workflowRuvDesignSummary(buildWorkflowAnalysisRecord(fixture$owner))
    deep <- function(v) { if (isSavedWorkflowReference(v)) return(deep(resolveWorkflowStateValue(fixture$owner$.context, v))); if (is.list(v) && !is.data.frame(v)) v[] <- lapply(v, deep); v }
    state <- fixture$owner$getState(); state@args <- deep(state@args); cat("state:", class(state), "; args:", names(state@args), "; share on the file:", state@args$ruv_factors[[1L]]$ruv_first_pass$ruv_first_pass_control_share, "\n")
    root <- withr::local_tempdir(); paths <- h2Project(case, file.path(root, "a")); file <- rdsFile(case, root, object = state, edit = function(value) { value$design_matrix <- state@design_matrix; value$assay_names <- names(methods::slot(state, case$slot)); value$ruv_mode <- x[[2]]$ruv_design; value$ruv_complete <- TRUE; value$ruv_control_list <- x$held %||% x[[2]]$ruv_control_ids; value })
    loaded <- h2Load(case, paths, file); cat("load:", loaded$result$status, substr(loaded$notes, 1, 300), "\n"); owner <- loaded$workflow$state_manager
    second <- kit129Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, owner, getWorkflowStateReference(owner), da, contrasts))
    after <- workflowRuvDesignSummary(buildWorkflowAnalysisRecord(owner)); list(without = without, after = after, da = c(first$manifest$results[[1L]]$model$ruv_da_method, second$manifest$results[[1L]]$model$ruv_da_method))
  }, error = function(e) { cat("!! STOPPED:", conditionMessage(e), "\n"); NULL })
  if (!is.null(out)) { a <- out$without$rows; b <- out$after$rows; line <- function(t) paste0(t$field, " | ", t$value); cat("DA methods:", paste(out$da, collapse = " / "), "\nsame rows:", identical(line(a), line(b)), "\n-- only without a load --\n", paste(setdiff(line(a), line(b)), collapse = "\n"), "\n-- only after the load --\n", paste(setdiff(line(b), line(a)), collapse = "\n"), "\n-- methods without --\n", out$without$methods, "\n-- methods after --\n", out$after$methods, "\n", sep = "") }
  expect_true(TRUE)
})

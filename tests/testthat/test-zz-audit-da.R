scen <- strsplit(Sys.getenv("AUDIT_SCEN"), ",", fixed = TRUE)[[1L]]
all10 <- c(paste0("WT_", 1:5), paste0("KO_", 1:5)); all8 <- c(paste0("WT_", 1:4), paste0("KO_", 1:4))
bal <- function(s) data.frame(sample = s, group = sub("_.*", "", s))
un10 <- data.frame(sample = all10, group = c(rep("WT", 5), rep("KO", 3), rep("RES", 2)))
un8 <- data.frame(sample = all8, group = c(rep("WT", 4), rep("KO", 2), rep("RES", 2)))
c2 <- list(c("KO", "WT"), c("WT", "KO")); c3 <- list(c("KO", "WT"), c("RES", "WT"), c("KO", "RES"))
p <- "differential_expression-"
rerun <- function(dump) list(
  auditStep("again_load", "da", function(api) api$set(stats::setNames(list(3L), paste0(p, "load_filtered_session")))),
  auditStep("again_confirm", "da", function(api) api$set(stats::setNames(list(1L), paste0(p, "confirm_load_session")))),
  dump("loaded"),
  auditStep("again_da", "da", function(api) { api$set(stats::setNames(list(2L), paste0(p, "run_da_analysis"))); api$set(stats::setNames(list(2L), paste0(p, "acknowledge_qvalue_warning"))) }),
  dump("run2"))
lanes <- list(
  dia_bal = function(n) auditProtLane(n, "prot_dia", bal(all8), c2, after = rerun),
  dia_un = function(n) auditProtLane(n, "prot_dia", un8, c3),
  limpa_bal = function(n) auditProtLane(n, "prot_dia_limpa", bal(all8), c2, qc = list(norm_method = "cyclicloess"), after = rerun),
  limpa_un = function(n) auditProtLane(n, "prot_dia_limpa", un8, c3, qc = list(norm_method = "cyclicloess")),
  limpa_default = function(n) auditProtLane(n, "prot_dia_limpa", bal(all8), c2),
  limpa_skip = function(n) auditProtLane(n, "prot_dia_limpa", bal(all8), c2, skip = "normalisation"),
  lfq_bal = function(n) auditProtLane(n, "prot_lfq", bal(all10), c2, after = rerun),
  lfq_un = function(n) auditProtLane(n, "prot_lfq", un10, c3, after = rerun),
  fragpipe_bal = function(n) auditProtLane(n, "prot_lfq_fragpipe", bal(all10), c2),
  tmt_bal = function(n) auditProtLane(n, "prot_tmt", bal(all10), c2, after = rerun),
  tmt_un = function(n) auditProtLane(n, "prot_tmt", un10, c3))

# ---- lipidomics and metabolomics ----
wideLane <- function(n, omic, ids = "text", norm = "cyclicloess", n2 = 60L, contrasts = c3, class = FALSE, more = NULL, one_assay = FALSE) {
  short <- if (omic == "lipidomics") "lipid" else "metab"
  dir <- file.path(tempdir(), paste0("in-", n)); dir.create(dir, showWarnings = FALSE)
  design <- data.frame(sample = c(paste0("WT_", 1:4), paste0("KO_", 1:3), paste0("RES_", 1:3)), group = rep(c("WT", "KO", "RES"), c(4, 3, 3)))
  if (length(contrasts) == 1L) design <- design[design$group != "RES", ]
  auditSave(design, file.path(dir, "design.tsv"))
  make <- function(k, seed) {
    x <- auditWide(k, design$sample, design$group, seed, missing_group = if (k > 20) c(3L, 7L) else 2L)
    number <- seq_len(k); if (k >= 60 && ids != "plain") number[58:60] <- c(100000, 200000, 1000000)
    label <- format(number, scientific = FALSE, trim = TRUE)
    id <- switch(ids, text = paste0("F", label), numeric = label, plain = label, zeros = sprintf("%07d", as.integer(number)))
    if (omic == "lipidomics") data.frame(LipidName = id, LipidClass = rep_len(c("TG", "PC", "PE"), k), FattyAcid = "16:0", IonType = "[M+H]+",
      BaseRt = 5 + seq_len(k) / 100, CalcMz = 700 + seq_len(k), Grade = "A", x, check.names = FALSE) else
      data.frame(Feature.Name = id, Name = ifelse(seq_len(k) %in% c(4, 8), "Leucine", paste0("met", seq_len(k))), m.z = 100 + seq_len(k), Retention.Time = 1 + seq_len(k) / 50, x, check.names = FALSE)
  }
  auditSave(make(120L, 11L), file.path(dir, "a1.tsv")); if (!one_assay) auditSave(make(n2, 12L), file.path(dir, "a2.tsv"))
  auditLanes[[n]] <- list(lane_id = n, omic_type = omic, import_tool = if (omic == "lipidomics") "lipidsearch" else "custom", audit_dir = dir,
    seed_file = "a1.tsv", assay2_file = if (!one_assay) "a2.tsv", assays = if (one_assay) list("LCMS_Pos") else list("LCMS_Pos", "LCMS_Neg"), steps = function(lane) {
      steps <- auditKeep(guiEntryOmicsSteps(lane, short), "refusal|summary|qc_duplicates")
      if (omic == "metabolomics") steps <- auditReplace(steps, "import", local({ old <- Filter(function(s) s$id == "import", steps)[[1]]$run; function(api) {
        # the harness's custom settings, with this study's samples and name column
        api2 <- api; api2$set <- function(values) { if ("import-sample_cols_pattern" %in% names(values)) { values[["import-sample_cols_pattern"]] <- "^(WT|KO|RES)_"; values[["import-annotation_col_custom"]] <- "Name" }; api$set(values) }
        old(api2) } }))
      steps <- auditReplace(steps, "design", function(api) auditDesign(api, design, contrasts, "design-builder-"))
      steps <- auditReplace(steps, "norm", function(api) {
        api$defaults(get(paste0("mod_", short, "_norm_ui"), envir = asNamespace("MultiScholaR")), "norm")
        api$set(list(`norm-apply_itsd` = FALSE, `norm-norm_method` = norm, `norm-ruv_mode` = "skip")); api$set(list(`norm-run_normalization` = 1L)) })
      steps <- auditReplace(steps, "da", function(api) {
        api$defaults(get(paste0("mod_", short, "_da_ui"), envir = asNamespace("MultiScholaR")), "de")
        api$set(list(`de-formula_string` = "~ 0 + group", `de-da_q_val_thresh` = 0.05, `de-treat_lfc_cutoff` = 0)); api$set(list(`de-run_da_analysis` = 1L)) })
      dump <- function(label) auditStep(paste0("dump_", label), "de", function(api) auditDump(api, n, label))
      c(steps, list(dump("run1")), if (is.function(more)) more(dump, short))
    })
}
views <- function(dump, short) c(
  unlist(lapply(c("KO_vs_WT", "RES_vs_WT", "KO_vs_RES"), function(k) lapply(c("Combined", "LCMS_Pos", "LCMS_Neg"), function(a) auditStep(paste("view", k, a), "de", function(api) {
    api$set(stats::setNames(rep(list(k), 3), paste0("de-", c("volcano_contrast", "heatmap_contrast", "table_contrast"))))
    api$set(list(`de-volcano_assay` = a, `de-heatmap_assay` = a, `de-table_assay` = if (a == "Combined") "All" else a, `de-heatmap_show_labels` = TRUE, `de-table_significance` = "all"))
    auditDump(api, Sys.getenv("AUDIT_NOW"), paste0("view_", k, "_", a))
  }))), recursive = FALSE),
  list(auditStep("strict", "de", function(api) { api$set(list(`de-da_q_val_thresh` = 1e-30)); api$set(list(`de-run_da_analysis` = 2L)) }), dump("strict"),
    auditStep("blank_q", "de", function(api) api$set(list(`de-da_q_val_thresh` = NA_real_, `de-table_significance` = "significant"))), dump("blank_q")))
foreign <- function(dump, short) list(
  auditStep("own_again", "de", function(api) api$set(list(`de-load_filtered_session` = 3L))),
  auditStep("make_foreign", "de", function(api) {
    file <- list.files(api$paths$source_dir, pattern = "filtered_session_data_latest[.]rds$", full.names = TRUE)[[1L]]
    file.copy(file, paste0(file, ".own")); v <- readRDS(file); cat("recorded label:", v$experiment_label, format(v$export_timestamp), "\n", file = file.path(auditOut(Sys.getenv("AUDIT_NOW")), "label.txt"))
    v$experiment_label <- "another trial"; v$contrasts_tbl <- v$contrasts_tbl[1L, , drop = FALSE]; saveRDS(v, file) }),
  auditStep("foreign_ask", "de", function(api) api$set(list(`de-load_filtered_session` = 4L))), dump("foreign_asked"),
  auditStep("foreign_yes", "de", function(api) api$set(list(`de-confirm_load_session` = 1L))), dump("foreign_loaded"),
  auditStep("foreign_da", "de", function(api) api$set(list(`de-run_da_analysis` = 5L))), dump("foreign_run"),
  auditStep("bad_file", "de", function(api) { file <- list.files(api$paths$source_dir, pattern = "filtered_session_data_latest[.]rds$", full.names = TRUE)[[1L]]; writeLines("not a session", file); api$set(list(`de-load_filtered_session` = 5L)); api$set(list(`de-confirm_load_session` = 2L)) }), dump("bad_file"),
  auditStep("wrong_omic", "de", function(api) { file <- list.files(api$paths$source_dir, pattern = "filtered_session_data_latest[.]rds$", full.names = TRUE)[[1L]]; v <- readRDS(paste0(file, ".own")); v$omic_type <- "other"; saveRDS(v, file); api$set(list(`de-load_filtered_session` = 6L)); api$set(list(`de-confirm_load_session` = 3L)) }), dump("wrong_omic"),
  auditStep("mismatch", "de", function(api) { file <- list.files(api$paths$source_dir, pattern = "filtered_session_data_latest[.]rds$", full.names = TRUE)[[1L]]; v <- readRDS(paste0(file, ".own")); v$assay_names <- c("LCMS_Pos", "XX"); saveRDS(v, file); api$set(list(`de-load_filtered_session` = 7L)); api$set(list(`de-confirm_load_session` = 4L)) }), dump("mismatch"))
for (o in c("lipidomics", "metabolomics")) local({
  omic <- o; s <- substr(omic, 1, 5)
  lanes[[paste0(s, "_text")]] <<- function(n) wideLane(n, omic, "text", more = views)
  lanes[[paste0(s, "_num")]] <<- function(n) wideLane(n, omic, "numeric")
  lanes[[paste0(s, "_plain")]] <<- function(n) wideLane(n, omic, "plain")
  lanes[[paste0(s, "_numnone")]] <<- function(n) wideLane(n, omic, "numeric", norm = "none")
  lanes[[paste0(s, "_textnone")]] <<- function(n) wideLane(n, omic, "text", norm = "none")
  lanes[[paste0(s, "_zeros")]] <<- function(n) wideLane(n, omic, "zeros", norm = "none")
  lanes[[paste0(s, "_small")]] <<- function(n) wideLane(n, omic, "text", norm = "none", n2 = 6L, more = foreign)
  lanes[[paste0(s, "_one")]] <<- function(n) wideLane(n, omic, "text", contrasts = c3[1], one_assay = TRUE)
})

# ---- transcriptomics ----
trxLane <- function(n, ids = "text", ruv = NULL, test = NULL, k = NULL, design_id = NULL, rule = NULL) {
  options(audit.panel = !is.null(design_id))
  src <- normalizePath(testthat::test_path("..", "testdata", "e2e", "trx_screen")); dir <- file.path(tempdir(), paste0("in-", n)); dir.create(dir, showWarnings = FALSE)
  x <- utils::read.delim(file.path(src, "counts.tsv"), check.names = FALSE)
  if (ids == "plain") x$GeneID <- 1000L + seq_len(nrow(x))
  if (ids == "numeric") { x$GeneID <- seq_len(nrow(x)); x$GeneID[298:300] <- c(100000, 200000, 1000000); x$GeneID <- format(x$GeneID, scientific = FALSE, trim = TRUE) }
  auditSave(x, file.path(dir, "counts.tsv"))
  s <- names(x)[-(1:2)]; design <- data.frame(sample = sort(s)); design$group <- ifelse(grepl("^RPMI", design$sample), "RPMI", ifelse(grepl("Sera_03", design$sample), "Late", "Sera"))
  auditLanes[[n]] <- list(lane_id = n, omic_type = "transcriptomics", import_tool = "trx_counts", audit_dir = dir, seed_file = "counts.tsv", assays = list("counts"), steps = function(lane) {
    steps <- auditKeep(guiEntryTrxSteps(lane), "refusal|summary")
    steps <- auditReplace(steps, "import", function(api) { api$defaults(function(id) mod_omic_import_ui(id, omicGuiConfig("transcriptomics")), "import"); api$upload("import-assay1_file_std", file.path(dir, "counts.tsv")); api$set(list(`import-process_import` = 1L)) })
    steps <- auditReplace(steps, "design", function(api) auditDesign(api, design, list(c("Sera", "RPMI"), c("Late", "RPMI"), c("Sera", "Late")), "design-builder-"))
    steps <- auditReplace(steps, "norm", function(api) { api$defaults(function(id) mod_omic_norm_ui(id, omicGuiConfig("transcriptomics")$norm), "norm"); if (!is.null(ruv)) api$set(list(`norm-ruv_mode` = ruv)); if (!is.null(k)) api$set(list(`norm-ruv_k` = k)); if (!is.null(design_id)) api$set(list(`norm-ruv_design` = design_id)); if (!is.null(rule)) api$set(list(`norm-ruv_k_rule` = rule, `norm-ruv_k_user` = 1)); api$set(list(`norm-run_normalization` = 1L)) })
    da <- function(click) function(api) { if (click == 1L) api$defaults(function(id) mod_omic_da_ui(id, omicGuiConfig("transcriptomics")$da), "de"); if (!is.null(test)) api$set(list(`de-da_test` = test)); api$set(stats::setNames(list(click), "de-run_da_analysis")) }
    steps <- auditReplace(steps, "da", da(1L))
    dump <- function(label) auditStep(paste0("dump_", label), "de", function(api) auditDump(api, n, label))
    i <- which(vapply(steps, `[[`, "", "id") == "norm")
    c(steps[seq_len(i - 1L)], list(dump("before_norm")), steps[i], list(dump("after_norm")), steps[-seq_len(i)], list(dump("run1")))
  })
}
lanes$trx_text <- function(n) trxLane(n); lanes$trx_num <- function(n) trxLane(n, "numeric")
lanes$trx_auto <- function(n) trxLane(n, ruv = "automatic"); lanes$trx_manual <- function(n) trxLane(n, ruv = "manual", k = 1L)
lanes$trx_plain <- function(n) trxLane(n, "plain"); lanes$trx_none <- function(n) trxLane(n, ruv = "skip"); lanes$trx_numnone <- function(n) trxLane(n, "numeric", ruv = "skip")
lanes$trx_dnone <- function(n) trxLane(n, design_id = "none"); lanes$trx_dnonenum <- function(n) trxLane(n, "numeric", design_id = "none")
lanes$trx_dgroups <- function(n) trxLane(n, design_id = "groups_all_features", rule = "user"); lanes$trx_dfirst <- function(n) trxLane(n, design_id = "first_pass_nulls", rule = "user")
renorm <- function(ruv) function(dump) list(
  auditStep("norm2", "normalization", function(api) { api$set(list(`normalization-ruv_mode` = ruv, `normalization-norm_method` = "quantile")); api$set(list(`normalization-run_normalization` = 7L)) }),
  auditStep("corr2", "normalization", function(api) api$set(list(`normalization-apply_correlation_filter` = 7L))),
  auditStep("export2", "normalization", function(api) api$set(list(`normalization-export_filtered_session` = 7L))),
  auditStep("da2", "da", function(api) { api$set(stats::setNames(list(7L), paste0(p, "run_da_analysis"))); api$set(stats::setNames(list(7L), paste0(p, "acknowledge_qvalue_warning"))) }), dump("run2"))
lanes$lfq_renorm <- function(n) auditProtLane(n, "prot_lfq", bal(all10), c2, after = renorm("skip"))
lanes$lfq_ruv <- function(n) auditProtLane(n, "prot_lfq", bal(all10), c2, after = renorm("automatic"))
stale <- function(dump, short) list(auditStep("none_pass", "de", function(api) { api$set(list(`de-da_q_val_thresh` = 1e-300)); api$set(list(`de-run_da_analysis` = 2L)) }), dump("none_pass"))
lanes$metab_stale <- function(n) wideLane(n, "metabolomics", "text", more = stale)
lanes$trx_voom <- function(n) trxLane(n, test = "limma_voom"); lanes$trx_wilcox <- function(n) trxLane(n, test = "wilcoxon")

# ---- second round: refusals, undo, one group, no sample, old identifiers ----
auditMgr <- function(api) shiny::isolate(api$workflow_data$state_manager)
auditScope <- function(api, f) { m <- auditMgr(api); shiny::isolate(withWorkflowStateScope(m, function() f(m))) }
auditRevert <- function(api) auditScope(api, function(m) { h <- guiEntryHistory(m); selectWorkflowStateReference(m, h[[length(h) - 1L]]) })
# keep: samples kept
auditSubset <- function(o, keep) {
  design <- o@design_matrix; col <- o@sample_id
  drop <- setdiff(as.character(design[[col]]), keep)
  cut <- function(t) if (is.data.frame(t) || is.matrix(t)) t[, !colnames(t) %in% drop, drop = FALSE] else t
  for (n in methods::slotNames(o)) { v <- methods::slot(o, n)
    if (n == "design_matrix") v <- v[!as.character(v[[col]]) %in% drop, , drop = FALSE] else if (is.data.frame(v)) v <- cut(v) else if (is.list(v) && !is.null(names(v)) && n %in% c("lipid_data", "metabolite_data", "count_data", "logcpm_data", "assays")) v <- lapply(v, cut)
    methods::slot(o, n, check = FALSE) <- v }
  o }
auditNumericIds <- function(o) {
  num <- function(t) { for (n in names(t)) { v <- t[[n]]; if (is.character(v) && all(grepl("^[0-9]+$", v))) t[[n]] <- as.numeric(v) }; t }
  for (n in intersect(c("lipid_data", "metabolite_data", "count_data"), methods::slotNames(o))) methods::slot(o, n, check = FALSE) <- lapply(methods::slot(o, n), num)
  if (methods::is(o, "ProteinQuantitativeData")) { o@protein_quant_table <- num(o@protein_quant_table); o@protein_id_table <- num(o@protein_id_table) }
  o }
auditPut <- function(api, change, name = NULL) auditScope(api, function(m) { h <- m$current_state; o <- change(m$getState(h)); m$saveState(state_name = name %||% h, s4_data_object = o, config_object = list(audit = TRUE), description = "audit") })
pendW <- function(dump, short) { de <- function(l) stats::setNames(l, paste0("de-", names(l))); norm <- function(l) stats::setNames(l, paste0("norm-", names(l)))
  S <- auditStep
  c(list(S("press_pending", "de", function(api) { api$defaults(get(paste0("mod_", short, "_da_ui"), envir = asNamespace("MultiScholaR")), "de"); api$set(de(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, run_da_analysis = 1L))) }), dump("pending"),
    S("apply", "norm", function(api) { api$set(norm(list(min_pearson_correlation_threshold = 0.3))); api$set(norm(list(apply_correlation_filter = 1L))) }), dump("applied"),
    S("undo", "qc", function(api) { api$defaults(get(paste0("mod_", short, "_qc_intensity_ui"), envir = asNamespace("MultiScholaR")), "qc-intensity"); api$set(list(`qc-intensity-revert_filter` = 1L)) }), dump("undone"),
    S("press_undone", "de", function(api) api$set(de(list(run_da_analysis = 2L)))), dump("undone_pressed"),
    S("skip", "norm", function(api) api$set(norm(list(skip_correlation_filter = 1L)))), dump("skipped"),
    S("press_ok", "de", function(api) api$set(de(list(run_da_analysis = 3L)))), dump("ran"),
    S("undo2", "qc", function(api) api$set(list(`qc-intensity-revert_filter` = 2L))), dump("undone2"),
    S("press3", "de", function(api) api$set(de(list(run_da_analysis = 4L)))), dump("undone2_pressed"),
    S("renorm", "norm", function(api) api$set(norm(list(run_normalization = 2L)))), dump("renormed"),
    S("press4", "de", function(api) api$set(de(list(run_da_analysis = 5L)))), dump("renormed_pressed"),
    S("skip2", "norm", function(api) api$set(norm(list(skip_correlation_filter = 2L)))), S("export2", "norm", function(api) api$set(norm(list(export_session = 9L)))),
    S("press5", "de", function(api) api$set(de(list(run_da_analysis = 6L)))), dump("ran2"),
    # an older version's file, exported before the filter was applied or skipped
    S("old_file", "de", function(api) { file <- list.files(api$paths$source_dir, pattern = "filtered_session_data_latest[.]rds$", full.names = TRUE)[[1L]]; v <- readRDS(file); v$r6_current_state_name <- paste0(short, "_normalized"); v$export_timestamp <- v$export_timestamp - 86400; saveRDS(v, file); api$set(de(list(load_filtered_session = 1L))); api$set(de(list(confirm_load_session = 1L))) }), dump("old_loaded"),
    S("press6", "de", function(api) api$set(de(list(run_da_analysis = 7L)))), dump("old_pressed")))
}
for (o in c("lipidomics", "metabolomics")) local({ omic <- o; s <- substr(omic, 1, 5); short <- if (omic == "lipidomics") "lipid" else "metab"
  strip <- function(n, pattern) { f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) auditKeep(f(lane), pattern) }
  lanes[[paste0(s, "_pend")]] <<- function(n) { wideLane(n, omic, "text", norm = "none", more = pendW); strip(n, "^(correlation|session_export|da_load|da|dump_run1)$") }
  # every sample goes, one group stays, a group goes: by the correlation filter's threshold, and by the Sample Quality tab
  sq <- function(n, gone) { wideLane(n, omic, "text", norm = "none", contrasts = if (gone == "one") c3 else c3); f <- auditLanes[[n]]$steps
    auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "qc_finalize")
      append(x, list(auditStep("remove", "qc", function(api) { api$set(list(`qc-samples-check_samples` = 1L)); all <- c(paste0("WT_", 1:4), paste0("KO_", 1:3), paste0("RES_", 1:3))
        api$set(list(`qc-samples-samples_to_remove` = switch(gone, all = all, one = all[-(1:4)], group = all[8:10], few = all[c(2:4, 6:7, 9:10)]))); api$set(list(`qc-samples-remove_samples` = 1L)) })), i - 1L) } }
  for (g in c("all", "one", "group", "few")) local({ gone <- g; lanes[[paste0(s, "_rm", gone)]] <<- function(n) sq(n, gone) })
  lanes[[paste0(s, "_empty")]] <<- function(n) { wideLane(n, omic, "text", norm = "none", more = function(dump, short) list(
      auditStep("skip3", "norm", function(api) api$set(list(`norm-skip_correlation_filter` = 5L))), auditStep("press2", "de", function(api) api$set(list(`de-run_da_analysis` = 5L))), dump("after_skip")))
    f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) auditReplace(f(lane), "correlation", function(api) { api$set(list(`norm-min_pearson_correlation_threshold` = 1)); api$set(list(`norm-apply_correlation_filter` = 1L)) }) }
  lanes[[paste0(s, "_old")]] <<- function(n) { wideLane(n, omic, "numeric"); f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "norm")
      append(x, list(auditStep("old_ids", "norm", function(api) auditPut(api, auditNumericIds))), i - 1L) } }
})
lanes$lipid_ruv2 <- NULL
P <- function(l) stats::setNames(l, paste0(p, names(l))); N <- function(l) stats::setNames(l, paste0("normalization-", names(l)))
pressP <- function(api, i) { api$set(P(list(run_da_analysis = i))); api$set(P(list(acknowledge_qvalue_warning = i))) }
pendP <- function(dump) { S <- auditStep; list(
  S("press_pending", "da", function(api) { api$defaults(mod_prot_da_ui, "differential_expression"); api$set(P(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))); pressP(api, 1L) }), dump("pending"),
  S("apply", "normalization", function(api) { api$set(N(list(min_pearson_correlation_threshold = 0.3))); api$set(N(list(apply_correlation_filter = 1L))) }), dump("applied"),
  S("undo", "qc", auditRevert), dump("undone"), S("press_undone", "da", function(api) pressP(api, 2L)), dump("undone_pressed"),
  S("skip", "normalization", function(api) api$set(N(list(skip_correlation_filter = 1L)))), dump("skipped"), S("press_ok", "da", function(api) pressP(api, 3L)), dump("ran"),
  S("undo2", "qc", auditRevert), dump("undone2"), S("press3", "da", function(api) pressP(api, 4L)), dump("undone2_pressed"),
  S("renorm", "normalization", function(api) api$set(N(list(run_normalization = 7L)))), dump("renormed"), S("press4", "da", function(api) pressP(api, 5L)), dump("renormed_pressed"),
  S("skip2", "normalization", function(api) api$set(N(list(skip_correlation_filter = 2L)))), S("export2", "normalization", function(api) api$set(N(list(export_filtered_session = 9L)))),
  S("load2", "da", function(api) { api$set(P(list(load_filtered_session = 9L))); api$set(P(list(confirm_load_session = 9L))) }), dump("loaded"), S("press5", "da", function(api) pressP(api, 6L)), dump("ran2")) }
noNorm <- "correlation$|ruv_covariates|session_export|da_load|^da$"
injectP <- function(keep) function(dump) { S <- auditStep; list(S("inject", "da", function(api) auditPut(api, function(o) auditSubset(o, keep))), dump("injected"), S("press_inj", "da", function(api) pressP(api, 8L)), dump("inj_pressed")) }
thrP <- function(dump) { S <- auditStep; list(S("thr1", "normalization", function(api) { api$set(N(list(run_normalization = 7L))); api$set(N(list(min_pearson_correlation_threshold = 1))); api$set(N(list(apply_correlation_filter = 7L))) }), dump("thr1"), S("press_thr", "da", function(api) pressP(api, 8L)), dump("thr1_pressed")) }
originP <- function(dump) { S <- auditStep; list(
  S("origin", "da", function(api) { d <- api$paths$source_dir; a <- readDIANativeLatestPath(file.path(d, "filtered_session_latest.json")); t <- file.path(tempdir(), "ox"); dir.create(t); utils::untar(a, exdir = t); m <- jsonlite::read_json(file.path(t, "manifest.json"))
    writeLines(c(basename(a), jsonlite::toJSON(m$origin, auto_unbox = TRUE)), file.path(auditOut(Sys.getenv("AUDIT_NOW")), "origin.txt")); api$set(P(list(load_filtered_session = 20L))) }), dump("own_asked")) }
for (b in list(c("dia", "prot_dia", 8), c("limpa", "prot_dia_limpa", 8), c("lfq", "prot_lfq", 10), c("tmt", "prot_tmt", 10), c("fragpipe", "prot_lfq_fragpipe", 10))) local({ k <- b[[1]]; base <- b[[2]]; all <- if (b[[3]] == 8) all8 else all10
  lanes[[paste0(k, "_pend")]] <<- function(n) auditProtLane(n, base, bal(all), c2, skip = noNorm, after = pendP)
  lanes[[paste0(k, "_onegroup")]] <<- function(n) auditProtLane(n, base, bal(all), c2, after = injectP(grep("WT", all, value = TRUE)))
  lanes[[paste0(k, "_nosample")]] <<- function(n) auditProtLane(n, base, bal(all), c2, after = injectP(character()))
  lanes[[paste0(k, "_thr1")]] <<- function(n) auditProtLane(n, base, bal(all), c2, after = thrP)
  lanes[[paste0(k, "_origin")]] <<- function(n) auditProtLane(n, base, bal(all), c2, after = originP)
})
lanes$dia_unruv <- function(n) auditProtLane(n, "prot_lfq", un10, c3, after = renorm("automatic"))
lanes$dia_skipun <- function(n) auditProtLane(n, "prot_dia_limpa", un8, c3, skip = "normalisation")
auditNumbered <- function(base, lane_dir, seed) {
  from <- normalizePath(testthat::test_path("..", "testdata", "e2e", lane_dir)); to <- file.path(tempdir(), paste0("num-", base)); dir.create(to, showWarnings = FALSE)
  file.copy(list.files(from, full.names = TRUE), to, overwrite = TRUE)
  for (f in c(seed, "proteins.fasta")) { x <- readLines(file.path(to, f)); ids <- unique(unlist(regmatches(x, gregexpr("P[0-9]{5}", x))))
    new <- as.character(seq_along(ids) + 1000L); new[1:3] <- c("100000", "200000", "1000000"); for (i in seq_along(ids)) x <- gsub(ids[[i]], new[[i]], x, fixed = TRUE); writeLines(x, file.path(to, f)) }
  to }
numbered <- function(scen, base, lane_dir, seed, ...) { auditProtLane(scen, base, ...); auditLanes[[scen]]$audit_dir <- auditNumbered(scen, lane_dir, seed) }
oldP <- function(n) { f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "norm"); append(x, list(auditStep("old_ids", "normalization", function(api) auditPut(api, auditNumericIds))), i - 1L) } }
lanes$dia_num <- function(n) numbered(n, "prot_dia", "prot_dia", "report.tsv", bal(all8), c2, after = rerun)
lanes$limpa_num <- function(n) numbered(n, "prot_dia_limpa", "prot_dia_limpa", "report.tsv", bal(all8), c2, qc = list(norm_method = "cyclicloess"))
lanes$lfq_num <- function(n) numbered(n, "prot_lfq", "prot_lfq_maxquant", "proteinGroups.txt", bal(all10), c2, after = rerun)
lanes$lfq_old <- function(n) { numbered(n, "prot_lfq", "prot_lfq_maxquant", "proteinGroups.txt", bal(all10), c2); oldP(n) }
lanes$limpa_old <- function(n) { numbered(n, "prot_dia_limpa", "prot_dia_limpa", "report.tsv", bal(all8), c2, qc = list(norm_method = "cyclicloess")); oldP(n) }
lanes$limpa_oldskip <- function(n) { numbered(n, "prot_dia_limpa", "prot_dia_limpa", "report.tsv", bal(all8), c2); f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "da_load"); append(x, list(auditStep("old_ids", "normalization", function(api) auditPut(api, auditNumericIds))), i - 1L) } }
lanes$dia_old <- function(n) { numbered(n, "prot_dia", "prot_dia", "report.tsv", bal(all8), c2); oldP(n) }
trxMore <- function(n, gone) { trxLane(n); f <- auditLanes[[n]]$steps
  auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "qc_finalize"); s <- names(utils::read.delim(file.path(lane$audit_dir, "counts.tsv"), check.names = FALSE, nrows = 1))[-(1:2)]
    append(x, list(auditStep("remove", "qc", function(api) { api$set(list(`qc-samples-check_samples` = 1L)); api$set(list(`qc-samples-samples_to_remove` = if (gone == "all") s else if (gone == "one") grep("^RPMI", s, value = TRUE, invert = TRUE) else grep("Sera_03", s, value = TRUE))); api$set(list(`qc-samples-remove_samples` = 1L)) })), i - 1L) } }
for (g in c("all", "one", "group")) local({ gone <- g; lanes[[paste0("trx_rm", gone)]] <<- function(n) trxMore(n, gone) })
for (o in c("lipid", "metab", "trx")) for (g in c("onegroup", "nogroup", "nosample")) local({ pre <- o; gone <- g
  lanes[[paste(pre, gone, sep = "_")]] <<- function(n) { if (pre == "trx") trxLane(n) else wideLane(n, c(lipid = "lipidomics", metab = "metabolomics")[[pre]], "text", norm = "none"); f <- auditLanes[[n]]$steps
    auditLanes[[n]]$steps <- function(lane) c(f(lane), list(auditStep("inject", "de", function(api) auditPut(api, function(o) { all <- as.character(o@design_matrix[[o@sample_id]]); g <- as.character(o@design_matrix$group)
      auditSubset(o, if (gone == "onegroup") all[g == g[[1L]]] else if (gone == "nogroup") all[g != g[[length(g)]]] else character()) })),
      auditStep("dump_injected", "de", function(api) auditDump(api, n, "injected")), auditStep("press_inj", "de", function(api) api$set(list(`de-run_da_analysis` = 9L))), auditStep("dump_inj_pressed", "de", function(api) auditDump(api, n, "inj_pressed")))) } })
lanes$trx_old <- function(n) { trxLane(n, "numeric"); f <- auditLanes[[n]]$steps; auditLanes[[n]]$steps <- function(lane) { x <- f(lane); i <- which(vapply(x, `[[`, "", "id") == "norm"); append(x, list(auditStep("old_ids", "norm", function(api) auditPut(api, auditNumericIds))), i - 1L) } }

# ---- small tables: the interactive volcano, 1 to 10 features per assay ----
auditShrink <- function(n, k, gap = FALSE) { f <- auditLanes[[n]]; for (a in c("a1.tsv", "a2.tsv", "counts.tsv")) { p <- file.path(f$audit_dir, a); if (file.exists(p)) { x <- utils::read.delim(p, check.names = FALSE, colClasses = "character"); keep <- if (a == "counts.tsv") order(-rowSums(sapply(x[-(1:2)], as.numeric)))[seq_len(k)] else (if (gap) seq_len(nrow(x)) else setdiff(seq_len(nrow(x)), c(2, 3, 7)))[seq_len(k)]; auditSave(x[sort(keep), ], p) } } }
glimAsk <- function(n, assays, contrasts) { f <- auditLanes[[n]]$steps
  auditLanes[[n]]$steps <- function(lane) { x <- auditKeep(f(lane), "^dump_|^view"); c(x, unlist(lapply(assays, function(a) lapply(contrasts, function(k) auditStep(paste("dump glimma", k, a), "de", function(api) {
    api$set(list(`de-volcano_interactive` = TRUE)); api$set(list(`de-volcano_contrast` = k, `de-volcano_assay` = a)); 
    get1 <- function(o) tryCatch({ v <- api$root$getOutput(paste0(PFX(api), o)); if (is.list(v) && !is.null(v$html)) as.character(v$html) else if (is.list(v)) paste("plot", v$alt) else paste(v, collapse = " ") }, error = function(e) paste("<ERR>", conditionMessage(e)))
    g <- get1("volcano_glimma"); cat(sprintf("\nGLIM %s | %s | %s | iframe %s chars %d | %s | static: %s\n", n, k, a, grepl("<iframe", g), nchar(g), if (nchar(g) < 1500) gsub("\\s+", " ", g) else "drawn", substr(get1("volcano_static"), 1, 200)),
      file = file.path(auditOut(n), "glim.txt"), append = TRUE)
    if (grepl("<iframe", g)) writeLines(g, file.path(auditOut(n), sprintf("page_%s_%s.html", k, a))) }))), recursive = FALSE)) } }
PFX <- function(api) { o <- names(api$root$.__enclos_env__$private$outs); sub("volcano_glimma$", "", grep("-volcano_glimma$", o, value = TRUE)[[1L]]) }
for (k in c(1, 2, 3, 4, 10)) local({ k <- k
  for (o in c("lipidomics", "metabolomics")) for (m in c("none", "cyclicloess", "quantile")) local({ omic <- o; meth <- m
    lanes[[paste("gl", substr(omic, 1, 5), meth, k, sep = "_")]] <<- function(n) { wideLane(n, omic, "text", norm = meth); auditShrink(n, k); glimAsk(n, c("LCMS_Pos", "LCMS_Neg"), c("KO_vs_WT", "RES_vs_WT")) } })
  for (o in c("lipidomics", "metabolomics")) for (m in c("none", "cyclicloess")) local({ omic <- o; meth <- m
    lanes[[paste("glgap", substr(omic, 1, 5), meth, k, sep = "_")]] <<- function(n) { wideLane(n, omic, "text", norm = meth); auditShrink(n, k, TRUE); glimAsk(n, c("LCMS_Pos", "LCMS_Neg"), c("KO_vs_WT", "RES_vs_WT")) } })
  lanes[[paste("gl_trx", k, sep = "_")]] <<- function(n) { trxLane(n); auditShrink(n, k); glimAsk(n, "counts", c("Sera_vs_RPMI", "Late_vs_RPMI")) }
  lanes[[paste("gl_trxd", k, sep = "_")]] <<- function(n) { trxLane(n, design_id = "none"); auditShrink(n, k); glimAsk(n, "counts", c("Sera_vs_RPMI", "Late_vs_RPMI")) }
  lanes[[paste("gl_trxnone", k, sep = "_")]] <<- function(n) { trxLane(n, ruv = "skip"); auditShrink(n, k); glimAsk(n, "counts", c("Sera_vs_RPMI", "Late_vs_RPMI")) }
})

# ---- third round: sample names ----
nameSets <- list(
  nodigit = list(WT = c("plain", "control", "ctrl a", "mock", "base"), KO = c("treated", "treat", "treat b", "drug", "dosed")),
  mixed = list(WT = c("plain", "s1", "s10", "s.1", "wt 2"), KO = c("s2", "KO", "s_2", "ko late", "x2")),
  number = list(WT = c("1", "10", "2", "30", "4"), KO = c("3", "20", "11", "5", "100")))
auditNamed <- function(scen, base, lane_dir, seed, set, raw, shape = "bal", after = NULL, qc = NULL, skip = "^$") {
  names5 <- nameSets[[set]]; k <- if (grepl("dia", base)) 4L else 5L
  old <- c(paste0("WT_", seq_len(k)), paste0("KO_", seq_len(k))); new <- c(names5$WT[seq_len(k)], names5$KO[seq_len(k)])
  design <- if (shape == "bal") data.frame(sample = new, group = rep(c("WT", "KO"), each = k)) else
    data.frame(sample = new, group = c(rep("WT", k), rep("KO", if (k == 4L) 2L else 3L), rep("RES", 2L)))
  if (!raw) { map <- janitor::make_clean_names(new); design$sample <- map }
  from <- normalizePath(testthat::test_path("..", "testdata", "e2e", lane_dir)); to <- file.path(tempdir(), paste0("name-", scen)); dir.create(to, showWarnings = FALSE)
  file.copy(list.files(from, full.names = TRUE), to, overwrite = TRUE)
  x <- readLines(file.path(to, seed)); for (i in seq_along(old)) x <- gsub(old[[i]], paste0("@", i, "@"), x, fixed = TRUE)
  for (i in seq_along(new)) x <- gsub(paste0("@", i, "@"), new[[i]], x, fixed = TRUE)
  writeLines(x, file.path(to, seed)); options(audit.raw = raw)
  auditProtLane(scen, base, design, if (shape == "bal") c2 else c3, after = after, qc = qc, skip = skip); auditLanes[[scen]]$audit_dir <- to
}
dropOne <- function(dump) list(auditStep("drop", "da", function(api) auditPut(api, function(o) { s <- as.character(o@design_matrix[[o@sample_id]]); auditSubset(o, setdiff(s, s[[1L]])) })),
  auditStep("press_drop", "da", function(api) { api$set(stats::setNames(list(8L), paste0(p, "run_da_analysis"))); api$set(stats::setNames(list(8L), paste0(p, "acknowledge_qvalue_warning"))) }), dump("dropped"))
for (b in list(c("dia", "prot_dia", "prot_dia", "report.tsv"), c("limpa", "prot_dia_limpa", "prot_dia_limpa", "report.tsv"), c("lfq", "prot_lfq", "prot_lfq_maxquant", "proteinGroups.txt"),
  c("fragpipe", "prot_lfq_fragpipe", "prot_lfq_fragpipe", "combined_protein.tsv"), c("tmt", "prot_tmt", "prot_tmt_pd", "pd_tmt_peptides.tsv")))
  for (s in names(nameSets)) for (r in c(TRUE, FALSE)) for (sh in c("bal", "un")) local({ b <- b; s <- s; r <- r; sh <- sh
    lanes[[paste("nm", b[[1]], s, if (r) "raw" else "clean", sh, sep = "_")]] <<- function(n) auditNamed(n, b[[2]], b[[3]], b[[4]], s, r, sh, after = if (sh == "bal") dropOne) })

for (s in scen) local({
  name <- s
  test_that(name, {
    Sys.setenv(AUDIT_NOW = name); auditOut(name)
    lanes[[name]](name)
    record <- tryCatch(guiEntryRunLane(name), error = function(e) { cat("\nLANE-ERROR", name, conditionMessage(e), "\n"); writeLines(conditionMessage(e), file.path(auditOut(name), "LANE-ERROR.txt")); NULL })
    if (!is.null(record)) {
      lines <- unlist(lapply(record$steps, function(st) c(sprintf("== %s | head %s | %s", st$step, st$head, paste(names(st$tab_status), unlist(st$tab_status), sep = "=", collapse = " ")),
        vapply(st$notifications, function(k) sprintf("   [%s] %s", k$type, k$message), ""), {
          o <- st$outputs; o <- o[grepl("da_status$|da_summary_stats$|heatmap_plot$|volcano|contrasts_display$|da_results_table$", names(o))]
          if (grepl("^dump_|view|strict|blank|press", st$step)) sprintf("   {%s} %s", sub("^.*-", "", names(o)), gsub("\n", " / ", unlist(o))) })))
      writeLines(lines, file.path(auditOut(name), "steps.txt")); cat("\nSCEN", name, "\n", paste(lines, collapse = "\n"), "\n")
    }
    expect_true(TRUE)
  })
})

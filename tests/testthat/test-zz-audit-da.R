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

# Probe M2: the same proteomics studies with all-digit protein accessions.
auditNumbered <- function(base, lane_dir, seed) {
  from <- normalizePath(testthat::test_path("..", "testdata", "e2e", lane_dir)); to <- file.path(tempdir(), paste0("num-", base)); dir.create(to, showWarnings = FALSE)
  file.copy(list.files(from, full.names = TRUE), to, overwrite = TRUE)
  for (f in c(seed, "proteins.fasta")) {
    x <- readLines(file.path(to, f))
    ids <- unique(unlist(regmatches(x, gregexpr("P[0-9]{5}", x))))
    new <- as.character(seq_along(ids) + 1000L); new[1:3] <- c("100000", "200000", "1000000")
    for (i in seq_along(ids)) x <- gsub(ids[[i]], new[[i]], x, fixed = TRUE)
    writeLines(x, file.path(to, f))
  }
  to
}
numbered <- function(scen, base, lane_dir, seed, ...) { auditProtLane(scen, base, ...); auditLanes[[scen]]$audit_dir <- auditNumbered(scen, lane_dir, seed) }
lanes$dia_num <- function(n) numbered(n, "prot_dia", "prot_dia", "report.tsv", bal(all8), c2, after = rerun)
lanes$limpa_num <- function(n) numbered(n, "prot_dia_limpa", "prot_dia_limpa", "report.tsv", bal(all8), c2, qc = list(norm_method = "cyclicloess"))
lanes$lfq_num <- function(n) numbered(n, "prot_lfq", "prot_lfq", "proteinGroups.txt", bal(all10), c2)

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
      data.frame(Feature.Name = id, Name = ifelse(seq_len(k) %in% c(4, 8), "Leucine", if (isTRUE(getOption("audit.greek"))) paste0("\u03b1-tocopherol ", seq_len(k)) else paste0("met", seq_len(k))), m.z = 100 + seq_len(k), Retention.Time = 1 + seq_len(k) / 50, x, check.names = FALSE)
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

lanes$metab_greek <- function(n) { options(audit.greek = TRUE); wideLane(n, "metabolomics", "text") }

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
          if (grepl("^dump_|view|strict|blank", st$step)) sprintf("   {%s} %s", sub("^.*-", "", names(o)), gsub("\n", " / ", unlist(o))) })))
      writeLines(lines, file.path(auditOut(name), "steps.txt")); cat("\nSCEN", name, "\n", paste(lines, collapse = "\n"), "\n")
    }
    expect_true(TRUE)
  })
})

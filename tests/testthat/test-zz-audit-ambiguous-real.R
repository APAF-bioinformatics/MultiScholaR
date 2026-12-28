# Audit probe 3: which comparisons the two-meanings rule refuses, and what the others give, against the group means. "AS3" lines.
library(testthat)
as3Quiet <- function(x) suppressWarnings(suppressMessages(x))
as3S <- paste0("S", 1:16); set.seed(31)
as3Y <- matrix(rnorm(25 * 16, 20, .3), 25, 16, dimnames = list(sprintf("F%02d", 1:25), as3S))
as3Y <- as3Y + rep(rep(c(0, 1, 3, 7), each = 4), each = 25) * seq(.5, 1.5, length.out = 25)
as3Sets <- list(near = c("A", "B", "groupA"), four = c("A", "B", "groupA", "groupB"), contain = c("WT", "KO", "WT1"), numbers = c("1", "2", "10"),
  numgroup = c("1", "2", "group1", "group2"), cols = c("dose", "age", "WT"), under = c("KO", "KO_1", "KO.1"), grp = c("1", "grp_1", "KO"), cells = c("C1", "C10", "batch"))
as3Design <- function(g) { n <- length(g) * 4L; data.frame(Run = as3S[seq_len(n)], group = rep(g, each = 4), replicates = rep(1:4, length(g)), batch = rep(c("b1", "b2"), n / 2),
  age = c(31, 45, 52, 60, 33, 41, 58, 47, 39, 62, 28, 50, 44, 37, 49, 55)[seq_len(n)], dose = c(1, 3, 2, 5, 4, 1, 6, 2, 3, 3, 1, 7, 2, 5, 4, 6)[seq_len(n)], stringsAsFactors = FALSE) }
as3Object <- function(omic, d) { y <- as3Y[, d$Run]; row <- rownames(y); a <- as.data.frame(y)
  if (omic == "lipidomics") return(methods::new("LipidomicsAssayData", lipid_data = list(P = cbind(data.frame(lipid_id = row, lipid = row), a)), lipid_id_column = "lipid_id", annotation_id_column = "lipid",
    database_identifier_type = "lipid_id", internal_standard_regex = "^IS_", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list()))
  if (omic == "metabolomics") return(methods::new("MetaboliteAssayData", metabolite_data = list(P = cbind(data.frame(database_identifier = row, Name = row), a)), metabolite_id_column = "database_identifier", annotation_id_column = "Name",
    database_identifier_type = "database_identifier", internal_standard_regex = "^IS_", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list()))
  module_ci_prot_da_object(design = d, protein_quant_table = data.frame(uniprot_acc = row, a, stringsAsFactors = FALSE, row.names = NULL)) }
as3Run <- function(omic, d, table, formula) {
  o <- as3Object(omic, d)
  if (omic == "transcriptomics") {
    entry <- as.character(trxDaContrastEntries(table, d$group)$full_format %||% trxDaContrastEntries(table, d$group))[[1L]]
    counts <- round(2^(as3Y[, d$Run] - 10)); p <- data.frame(d[c("Run", "group")], row.names = d$Run); f <- trxDaFormula(p)
    s <- daSplitEstimableDesign(p, f, entry, names = table$friendly_names); if (!length(s$contrasts)) stop(s$not_estimable[[1L]]$reason, call. = FALSE)
    r <- as.data.frame(trxDaApply(trxDaFit(counts, p, f), entry)$results[[1L]]$top_table); id <- if ("gene_id" %in% names(r)) r$gene_id else rownames(r); return(r[match(rownames(as3Y), id), "logFC"]) }
  if (omic == "proteomics") { table <- normaliseProtDaContrastsTable(table); validateProtDaModelAndContrasts(o, formula, table)
    s <- daSplitEstimableDesign(d, formula, table$full_format, NULL, table$friendly_names); if (!length(s$contrasts)) stop(s$not_estimable[[1L]]$reason, call. = FALSE)
    r <- as.data.frame(differentialAbundanceAnalysis(o, contrasts_tbl = data.frame(contrasts = table$full_format, stringsAsFactors = FALSE), formula_string = formula, da_q_val_thresh = .05, treat_lfc_cutoff = 0,
      eBayes_trend = FALSE, eBayes_robust = FALSE, args_row_id = "uniprot_acc", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue")$contrasts_results$results[[1L]])
    id <- if ("uniprot_acc" %in% names(r)) r$uniprot_acc else rownames(r)
  } else { p <- validateOmicsDesignDaPreflight(d, if (omic == "lipidomics") o@lipid_data else o@metabolite_data, omicsDesignRules(omic), table, formula); if (!p$valid) stop(paste(p$errors, collapse = "; "), call. = FALSE)
    r <- as.data.frame(if (omic == "lipidomics") runLipidsDA(o, table, formula)$da_lipids_long else runMetabolitesDA(o, table, formula)$da_metabolites_long); id <- r[[intersect(c("lipid_id", "metabolite_id", "database_identifier"), names(r))[[1L]]]] }
  r[match(rownames(as3Y), id), intersect(c("logFC", "log2FC"), names(r))[[1L]]] }
as3Truth <- function(d, formula, a, b, y = as3Y[, d$Run]) { d$g <- relevel(factor(d$group), ref = b)
  other <- setdiff(attr(terms(as.formula(formula)), "term.labels"), "group"); m <- model.matrix(as.formula(paste(c("~ g", other), collapse = " + ")), d)
  as.numeric(qr.coef(qr(m), t(y))[match(paste0("g", a), colnames(m)), ]) }
as3Save <- function(omic, d, a, b, formula) {
  data <- appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), a, b)
  if (omic == "proteomics") { testthat::local_mocked_bindings(getDIAActiveManager = function() NULL, getDIAImportMetadata = function(...) list(), transformDIADesignTable = function(manager, reference, ...) reference)
    return(buildProtDesignSaveResultsPayload(d, character(0), d, data, list(deAnalysisParameters = list()), formula)) }
  buildOmicsDesignSavePayload(d, character(0), module_ci_lipid_design_assays("lc_pair", samples = d$Run), module_ci_lipid_design_column_mapping(d$Run), data, list(deAnalysisParameters = list()), formula, "lipid_id_col") }
for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) local({ omic <- omic; test_that(paste("AS3", omic), {
  for (set in names(as3Sets)) { g <- as3Sets[[set]]; d <- as3Design(g)
    for (formula in c("~ 0 + group", "~ -1 + group", "~ group", "~ group + batch", "~ 0 + group + batch", "~ group + age + dose", "~ 0 + group + age + dose")) for (i in seq_along(g)) for (j in seq_along(g)) if (i != j) {
      a <- g[[i]]; b <- g[[j]]; saved <- tryCatch(as3Quiet(as3Save(omic, d, a, b, formula)), error = function(e) paste("SAVE ERROR", conditionMessage(e)))
      bare <- data.frame(contrasts = paste0(a, "-", b), friendly_names = paste0(a, "_vs_", b), full_format = paste0(a, "_vs_", b, "=", a, "-", b), stringsAsFactors = FALSE)
      pre <- transform(bare, contrasts = paste0("group", a, "-group", b), full_format = paste0(a, "_vs_", b, "=group", a, "-group", b))
      for (kind in c("saved", "bare", "prefixed")) {
        table <- switch(kind, saved = if (is.list(saved)) saved$contrasts_tbl, bare = bare, prefixed = pre)
        said <- if (is.null(table)) paste("NOT SAVED:", saved) else { got <- tryCatch(as3Quiet(as3Run(omic, d, table, formula)), error = function(e) conditionMessage(e))
          if (is.character(got)) paste("REFUSED:", daRunReason(got, table, formula, d)) else { truth <- as3Truth(d, if (omic == "transcriptomics") "~ 0 + group" else formula, a, b)
            tol <- if (omic == "transcriptomics") 0.6 else 1e-6; paste0(if (max(abs(got - truth)) < tol) "right" else "WRONG", " ", digest::digest(got)) } }
        message("AS3 ", omic, " | ", set, " | ", formula, " | ", kind, " | ", a, " minus ", b, " | ", if (is.null(table)) "" else table$contrasts[[1L]], " | ", gsub("\\s+", " ", substr(said, 1, 260))) } } }
  expect_true(TRUE) }) })

# Audit probe 2: names holding "group", folders saved earlier, the proteomics analysis function with number names.
library(testthat)
as2Say <- function(...) message("AS2 ", gsub("\\s+", " ", paste0(...)))
as2Quiet <- function(x) suppressWarnings(suppressMessages(x))
as2Reason <- function(got, table, formula, design) if ("design" %in% names(formals(daRunReason))) daRunReason(got, table, formula, design) else daRunReason(got, table)
as2S <- paste0("S", 1:20)
set.seed(77); as2Y <- matrix(rnorm(25 * 20, 20, .3), 25, 20, dimnames = list(sprintf("F%02d", 1:25), as2S))
as2Shift <- rbind(0, 1, 3, 6, 10)  # group 1..5 means
as2Y <- as2Y + rep(rep(as2Shift[, 1], each = 4), each = 25) * seq(.5, 1.5, length.out = 25)
as2Design <- function(groups) data.frame(Run = as2S[seq_len(4 * length(groups))], group = rep(groups, each = 4), replicates = rep(1:4, length(groups)),
  batch = rep(c("b1", "b2"), 2 * length(groups)), stringsAsFactors = FALSE)
as2Object <- function(omic, design) {
  y <- as2Y[, design$Run]
  if (omic == "lipidomics") return(methods::new("LipidomicsAssayData", lipid_data = list(LCMS_Pos = cbind(data.frame(lipid_id = rownames(y), lipid = rownames(y)), as.data.frame(y))),
    lipid_id_column = "lipid_id", annotation_id_column = "lipid", database_identifier_type = "lipid_id", internal_standard_regex = "^IS_",
    design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list()))
  module_ci_prot_da_object(design = design, protein_quant_table = data.frame(uniprot_acc = rownames(y), as.data.frame(y), stringsAsFactors = FALSE, row.names = NULL))
}
as2Run <- function(omic, object, table, formula) {
  if (omic == "lipidomics") {
    p <- validateLipidDaAnalysisPreflight(object, table, formula); if (!isTRUE(p$valid)) stop(paste(p$errors, collapse = "; "), call. = FALSE)
    r <- as.data.frame(runLipidsDA(object, table, formula, eBayes_trend = FALSE, eBayes_robust = FALSE)$da_lipids_long); id <- "lipid_id"
  } else {
    table <- normaliseProtDaContrastsTable(table); validateProtDaModelAndContrasts(object, formula, table)
    r <- as.data.frame(differentialAbundanceAnalysis(object, contrasts_tbl = data.frame(contrasts = table$full_format, stringsAsFactors = FALSE), formula_string = formula,
      da_q_val_thresh = .05, treat_lfc_cutoff = 0, eBayes_trend = FALSE, eBayes_robust = FALSE, args_row_id = "uniprot_acc", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue")$contrasts_results$results[[1L]])
    id <- intersect(c("uniprot_acc", "Protein.Ids"), names(r)); if (length(id)) id <- id[[1]] else { r$.id <- rownames(r); id <- ".id" }
  }
  r <- r[match(rownames(as2Y), r[[id]]), ]; r[[intersect(c("logFC", "log2FC"), names(r))[[1L]]]]
}
as2Check <- function(what, omic, groups, num, den, contrast, formula) {
  design <- as2Design(groups); y <- as2Y[, design$Run]
  table <- data.frame(contrasts = contrast, friendly_names = paste0(num, "_vs_", den), full_format = paste0(num, "_vs_", den, "=", contrast), stringsAsFactors = FALSE)
  got <- tryCatch(as2Quiet(as2Run(omic, as2Object(omic, design), table, formula)), error = function(e) conditionMessage(e))
  truth <- rowMeans(y[, design$group == num]) - rowMeans(y[, design$group == den])
  as2Say(what, " | ", omic, " | ", paste(groups, collapse = ","), " | ", num, " minus ", den, " as ", contrast, " | ", formula, " | ",
    if (is.character(got)) paste("REFUSED", substr(as2Reason(got, table, formula, design), 1, 300)) else sprintf("%s: mean difference shown %.3f, true %.3f", if (max(abs(got - truth)) < 1e-6) "right" else "WRONG", mean(got), mean(truth)))
}
test_that("AS2 names", {
  odd <- c("0ctl", "A", "B", "groupA", "groupB")
  for (omic in c("lipidomics", "proteomics")) {
    for (formula in c("~ group", "~ group + batch", "~ 0 + group", "~ -1 + group")) as2Check("bare, group in name", omic, odd, "groupB", "groupA", "groupB-groupA", formula)
    as2Check("saved now", omic, odd, "groupB", "groupA", buildOmicsDesignSaveContrastsTable(appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), "groupB", "groupA"), "~ group")$contrasts, "~ group")
    for (set in list(c("1", "2", "10"), c("1h", "2h", "24h"), c("1h", "11h", "21h"), c("0", "10", "100"), c("KO", "WT1", "1")))
      for (formula in c("~ 0 + group", "~ group + 0")) for (pair in list(c(2, 1), c(3, 1), c(3, 2)))
        as2Check("number names", omic, set, set[pair[1]], set[pair[2]], paste0("group", set[pair[1]], "-group", set[pair[2]]), formula)
  }
  expect_true(TRUE)
})
test_that("AS2 folders", {
  groups <- c("WT", "KO", "groupX"); design <- as2Design(groups)
  for (line in c("KO-WT", "groupKO-groupWT", "groupX-WT", "groupgroupX-groupWT")) for (formula in c("~ 0 + group", "~ -1 + group", "~ group + 0", "~ group", "~ batch + group")) {
    file <- tempfile(fileext = ".tab"); writeLines(line, file)
    for (omic in c("lipidomics", "proteomics")) {
      table <- if (omic == "lipidomics") readOmicsDesignImportContrasts(file) else readProtDesignImportedContrasts(file)
      got <- tryCatch(as2Quiet(as2Run(omic, as2Object(omic, design), table, formula)), error = function(e) conditionMessage(e))
      state <- buildOmicsDesignContrastState(table, design$group)
      again <- if ("design" %in% names(formals(buildOmicsDesignSaveContrastsTable))) buildOmicsDesignSaveContrastsTable(state, formula, design) else buildOmicsDesignSaveContrastsTable(state, formula)
      num <- sub("^groupgroupX", "groupX", sub("^groupKO", "KO", sub("-.*", "", line)))
      truth <- mean(as2Y[, design$Run[design$group == num]]) - mean(as2Y[, design$Run[design$group == "WT"]])
      as2Say("folder | ", omic, " | ", line, " named ", table$friendly_names, " | ", formula, " | ", if (is.character(got)) paste("REFUSED", substr(as2Reason(got, table, formula, design), 1, 260)) else sprintf("%s %.3f (true %.3f)", if (abs(mean(got) - truth) < 1e-6) "right" else "WRONG", mean(got), truth),
        " | saved again: ", again$contrasts)
    }
  }
  expect_true(TRUE)
})

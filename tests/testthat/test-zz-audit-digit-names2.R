# Audit: group names that start with a digit through the exported analysis function of each omic, against letter names. "DGP" lines.
library(testthat)
dgQuiet <- function(x) { utils::capture.output(v <- suppressWarnings(suppressMessages(x))); v }
dgS <- paste0("S", 1:12); set.seed(8); dgY <- matrix(rnorm(25 * 12, 20, .3), 25, 12, dimnames = list(sprintf("F%02d", 1:25), dgS)) + rep(rep(c(0, 1, 3), each = 4), each = 25) * seq(.5, 1.5, length.out = 25)
dgSets <- list(works = c("1h", "24h", "3d"), works2 = c("1d", "7d", "KO"), plain = c("WT", "KO", "RES"), contain = c("1h", "11h", "21h"), numbers = c("1", "2", "10"), mixed = c("WT1", "1", "KO"), decimal = c("0.5", "1", "5"),
  decimal2 = c("1.5h", "5h", "0h"), under = c("1_h", "h", "1"), clash = c("1", "grp_1", "KO"), clash2 = c("1", "grp_1", "ggrp_1"), clash3 = c("1", "11", "grp_11"), clash4 = c("1", "KOgrp_1", "KO"), tail = c("KO_1", "1", "KO"), prefixed = c("1", "2", "group1"))
dgObj <- function(omic, d) { row <- rownames(dgY); a <- as.data.frame(dgY)
  if (omic == "lipidomics") return(methods::new("LipidomicsAssayData", lipid_data = list(P = cbind(data.frame(lipid_id = row, lipid = row), a)), lipid_id_column = "lipid_id", annotation_id_column = "lipid", database_identifier_type = "lipid_id",
    internal_standard_regex = "^IS_", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list()))
  if (omic == "metabolomics") return(methods::new("MetaboliteAssayData", metabolite_data = list(P = cbind(data.frame(database_identifier = row, Name = row), a)), metabolite_id_column = "database_identifier", annotation_id_column = "Name",
    database_identifier_type = "database_identifier", internal_standard_regex = "^IS_", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = list()))
  module_ci_prot_da_object(design = d, protein_quant_table = data.frame(uniprot_acc = row, a, stringsAsFactors = FALSE, row.names = NULL)) }
dgHits <- function(x, at = "result", depth = 0L) { if (depth > 6L) return(character()); out <- if (any(grepl("grp_[0-9]", names(x)))) paste0(at, "{names}")
  if (is.factor(x)) x <- as.character(x); if (is.character(x) && any(grepl("grp_[0-9]", x))) out <- c(out, at)
  if (is.list(x) && !inherits(x, "ggplot")) for (i in seq_along(x)) out <- c(out, dgHits(x[[i]], paste0(at, "$", names(x)[i] %||% i), depth + 1L)); out }
for (omic in "proteomics") local({ omic <- omic; test_that(paste("DGP", omic), {
  for (set in names(dgSets)) { g <- dgSets[[set]]; for (pair in list(c(2, 1), c(1, 2), c(3, 1), c(3, 2))) {
    a <- g[pair[1]]; b <- g[pair[2]]; d <- data.frame(Run = dgS, group = rep(g, each = 4), replicates = rep(1:4, 3), stringsAsFactors = FALSE)
    table <- buildOmicsDesignSaveContrastsTable(appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), a, b), "~ 0 + group"); full <- table$full_format
    args <- list(dgObj(omic, d), contrasts_tbl = data.frame(contrasts = full, stringsAsFactors = FALSE), formula_string = "~ 0 + group", da_q_val_thresh = .05, treat_lfc_cutoff = 0)
    r <- tryCatch(dgQuiet(do.call(differentialAbundanceAnalysis, args)), error = function(e) conditionMessage(e))
    if (is.character(r)) { said <- paste("REFUSED", gsub("\\s+", " ", substr(r, 1, 200))) } else {
      t <- tryCatch(if (isS4(r)) r@contrasts_results_table else r$contrasts_results_table, error = function(e) NULL); if (is.null(t) && is.list(r)) { t <- r[[1L]]; if (isS4(t)) t <- t@contrasts_results_table }
      if (!is.data.frame(t)) t <- t[[1L]]; id <- intersect(c("uniprot_acc", "lipid_id", "database_identifier"), names(t))[[1L]]; fc <- t$logFC[match(rownames(dgY), t[[id]])]
      truth <- rowMeans(dgY[, d$group == a]) - rowMeans(dgY[, d$group == b]); plain <- if (isS4(r)) lapply(methods::slotNames(r), function(s) methods::slot(r, s)) else r
      said <- paste(if (max(abs(fc - truth)) < 1e-6) "right" else "WRONG", digest::digest(as.data.frame(t)), "| comparison:", paste(unique(as.character(t$comparison)), collapse = ","), "| internal names seen in:", paste(unique(dgHits(plain)), collapse = ",")) }
    message("DGP ", omic, " | ", set, " | ", a, " minus ", b, " | ", full, " | ", said) } }
  expect_true(TRUE) }) })

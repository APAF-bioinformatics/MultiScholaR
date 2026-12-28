# Audit probe: what each formula makes of a comparison, in each omic, against an independent fit. Prints "ASN" lines.
library(testthat)
asnQuiet <- function(x) suppressWarnings(suppressMessages(x))
asnNames <- list(plain = c("WT", "KO", "RES"), word = c("group1", "group2", "group3"), wordpair = c("A", "groupA", "groupB"),
  columns = c("batch", "age", "donor"), digits = c("1h", "2h", "24h"), numbers = c("1", "2", "10"),
  dashes = c("2-day", "7-day", "A-B"), spaces = c("wild type", "knock out", "A+B"), dots = c("A", "A.1", "A_1"),
  covars = c("dose", "age", "WT"))
asnFormulas <- c("~ 0 + group", "~0+group", "~ group + 0", "~ group - 1", "~ -1 + group", "~ 0 + group + batch", "~ group + batch + 0",
  "~ batch + group - 1", "~ 0 + batch + group", "~ 0 + age + group", "~ 0 + group + donor", "~ group + donor - 1", "~ 0 + group + age",
  "~ group + age + 0", "~ group", "~ group + batch", "~ batch + group", "~ group + age", "~ group + age + dose", "~ 0 + group:batch",
  "~ 0 + group * batch", "~ group * batch", "~ 0 + factor1", "~ factor1", "~ 0 + factor1 + group", "~ 0 + group + factor2")
asnSamples <- paste0("S", 1:12)
asnDesign <- function(names) data.frame(Run = asnSamples, group = rep(names, each = 4), replicates = rep(1:4, 3),
  batch = rep(c("b1", "b2"), 6), donor = rep(c("d1", "d2", "d3", "d4"), 3), age = c(31, 45, 52, 60, 33, 41, 58, 47, 39, 62, 28, 50),
  dose = c(1, 3, 2, 5, 4, 1, 6, 2, 3, 3, 1, 7), factor1 = rep(c("x", "y", "z"), each = 4), factor2 = rep(c("p", "p", "q", "q"), 3), stringsAsFactors = FALSE)
set.seed(1228)
asnValues <- matrix(rnorm(30 * 12, 20), 30, 12, dimnames = list(sprintf("F%02d", 1:30), asnSamples))
asnValues[, 5:8] <- asnValues[, 5:8] + seq(-4, 4, length.out = 30)
asnValues[, 9:12] <- asnValues[, 9:12] + seq(6, -6, length.out = 30)
asnValues <- asnValues + outer(seq(0, 1, length.out = 30), rep(c(0, 1.5), 6))
# numerator minus denominator, adjusted for the formula's other additive terms
asnOracle <- function(formula, design, num, den) {
  labels <- attr(terms(as.formula(formula)), "term.labels"); if (!"group" %in% labels) return(NULL)
  design$g <- relevel(factor(design$group), ref = den)
  model <- model.matrix(as.formula(paste("~ g", if (length(setdiff(labels, "group"))) paste("+", paste(gsub("\\bgroup\\b", "g", setdiff(labels, "group")), collapse = " + ")))), design)
  keep <- qr(model); at <- match(paste0("g", num), colnames(model))
  as.numeric(qr.coef(keep, t(asnValues))[at, ])
}
asnSave <- function(which, formula, design, num, den) {
  f <- if (which == "proteomics") buildProtDesignSaveResultsContrastsTable else buildOmicsDesignSaveContrastsTable
  data <- appendOmicsDesignContrast(buildOmicsDesignContrastState(NULL), num, den)
  if ("design" %in% names(formals(f))) f(data, formula, design) else f(data, formula)
}
asnObject <- function(omic, design) {
  wide <- as.data.frame(2^asnValues)
  args <- list(daAnalysisParameters = list(formula_string = "~ 0 + group"), deAnalysisParameters = list(formula_string = "~ 0 + group"))
  if (omic == "lipidomics") return(methods::new("LipidomicsAssayData", lipid_data = list(LCMS_Pos = cbind(data.frame(lipid_id = rownames(asnValues), lipid = rownames(asnValues)), as.data.frame(asnValues))),
    lipid_id_column = "lipid_id", annotation_id_column = "lipid", database_identifier_type = "lipid_id", internal_standard_regex = "^IS_",
    design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = args))
  if (omic == "metabolomics") return(methods::new("MetaboliteAssayData", metabolite_data = list(LCMS_Pos = cbind(data.frame(database_identifier = rownames(asnValues), Name = rownames(asnValues)), as.data.frame(asnValues))),
    metabolite_id_column = "database_identifier", annotation_id_column = "Name", database_identifier_type = "database_identifier", internal_standard_regex = "^IS_",
    design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = NA_character_, args = args))
  module_ci_prot_da_object(design = design, protein_quant_table = data.frame(uniprot_acc = rownames(asnValues), as.data.frame(asnValues), stringsAsFactors = FALSE))
}
asnRun <- function(omic, object, table, formula) {
  if (omic == "lipidomics") {
    p <- validateLipidDaAnalysisPreflight(object, table, formula)
    if (!isTRUE(p$valid)) stop(paste("PRE", paste(p$errors, collapse = "; ")))
    r <- runLipidsDA(object, table, formula, eBayes_trend = FALSE, eBayes_robust = FALSE)$da_lipids_long
    id <- "lipid_id"
  } else if (omic == "metabolomics") {
    p <- validateOmicsDesignDaPreflight(object@design_matrix, object@metabolite_data, omicsDesignRules("metabolomics"), table, formula)
    if (!isTRUE(p$valid)) stop(paste("PRE", paste(p$errors, collapse = "; ")))
    r <- runMetabolitesDA(object, table, formula, eBayes_trend = FALSE, eBayes_robust = FALSE)$da_metabolites_long
    id <- intersect(c("metabolite_id", "database_identifier"), names(r))[[1L]]
  } else {
    tryCatch(validateProtDaModelAndContrasts(object, formula, table), error = function(e) stop(paste("PRE", conditionMessage(e)), call. = FALSE))
    r <- runTestsContrasts(data = asnValues, contrast_strings = normaliseProtDaContrastsTable(table)$full_format, design_matrix = `rownames<-`(object@design_matrix, asnSamples),
      formula_string = formula, eBayes_trend = FALSE, eBayes_robust = FALSE)$results[[1L]]
    r <- as.data.frame(r); r$.id <- rownames(r); id <- ".id"
  }
  r <- as.data.frame(r); r <- r[match(rownames(asnValues), r[[id]]), ]
  fc <- intersect(c("logFC", "log2FC", "log2fc"), names(r))[[1L]]; p <- intersect(c("raw_pvalue", "P.Value", "p_value"), names(r))[[1L]]
  list(fc = r[[fc]], p = r[[p]])
}
asnReason <- function(message, table, formula, design) if (length(formals(daRunReason)) > 2L || TRUE) daRunReason(sub("^PRE ", "", message), table, formula, design)
asnBad <- character()
for (omic in c("lipidomics", "metabolomics", "proteomics")) local({
  omic <- omic
  test_that(paste("ASN", omic), {
    for (set in names(asnNames)) {
      groups <- asnNames[[set]]; design <- asnDesign(groups); object <- asnObject(omic, design); base <- NULL
      for (formula in asnFormulas) for (stored in c("saved", "bare", "prefixed")) {
        num <- groups[[2L]]; den <- groups[[1L]]
        table <- tryCatch(switch(stored, saved = asnSave(omic, formula, design, num, den),
          bare = data.frame(contrasts = paste0(num, "-", den), friendly_names = "n_vs_d", full_format = paste0("n_vs_d=", num, "-", den)),
          prefixed = data.frame(contrasts = paste0("group", num, "-group", den), friendly_names = "n_vs_d", full_format = paste0("n_vs_d=group", num, "-group", den))), error = function(e) conditionMessage(e))
        if (is.character(table)) { message("ASN ", omic, " | ", set, " | ", formula, " | ", stored, " | SAVE ERROR ", table); next }
        got <- tryCatch(asnQuiet(asnRun(omic, object, table, formula)), error = function(e) conditionMessage(e))
        said <- if (is.character(got)) {
          paste("REFUSED:", tryCatch(asnReason(got, table, formula, design), error = conditionMessage))
        } else {
          truth <- tryCatch(asnOracle(formula, design, num, den), error = function(e) NULL)
          if (stored == "saved" && formula == "~ 0 + group") base <- got
          same <- if (is.null(base)) "" else if (identical(got, base)) " identical-to-0+group" else ""
          if (all(is.na(got$fc))) "all NA" else if (is.null(truth)) paste("NUMBERS without the group term, correlation with the plain difference", round(cor(got$fc, rowMeans(asnValues[, 5:8]) - rowMeans(asnValues[, 1:4])), 3))
          else { d <- max(abs(got$fc - truth)); if (d > 1e-8) asnBad <<- c(asnBad, paste(omic, set, formula, stored)); paste0(if (d > 1e-8) "WRONG " else "right ", signif(d, 2), " p-md5 ", substr(digest::digest(signif(got$p, 10)), 1, 8), same) }
        }
        message("ASN ", omic, " | ", set, " | ", formula, " | ", stored, " ", table$contrasts[[1L]], " | ", gsub("\\s+", " ", substr(said, 1, 420)))
      }
    }
    expect_identical(asnBad[startsWith(asnBad, omic)], character())
  })
})
test_that("ASN transcriptomics", {
  set.seed(5); counts <- matrix(rnbinom(200 * 12, mu = rep(exp(runif(200, 3, 7)), 12), size = 20), 200, 12, dimnames = list(sprintf("G%03d", 1:200), asnSamples))
  counts[1:40, 5:8] <- counts[1:40, 5:8] * 4L
  for (set in names(asnNames)) {
    groups <- asnNames[[set]]; design <- asnDesign(groups); pdata <- data.frame(design[c("Run", "group")], row.names = design$Run)
    seen <- NULL
    for (formula in asnFormulas) {
      said <- tryCatch(asnQuiet({
        table <- asnSave("transcriptomics", formula, design, groups[[2L]], groups[[1L]])
        entry <- trxDaContrastEntries(table, design$group)$full_format %||% trxDaContrastEntries(table, design$group)
        top <- as.data.frame(trxDaApply(trxDaFit(counts, pdata, trxDaFormula(pdata)), as.character(entry)[[1L]])$results[[1L]]$top_table)
        if (is.null(seen)) seen <- top
        fc <- grep("logFC", names(top), value = TRUE)[[1L]]; ids <- if ("gene_id" %in% names(top)) top$gene_id else rownames(top)
        paste(table$contrasts, "->", as.character(entry)[[1L]], "| identical to 0+group:", identical(top, seen), "| up genes mean logFC", round(mean(top[[fc]][ids %in% sprintf("G%03d", 1:40)]), 2))
      }), error = function(e) paste("REFUSED:", conditionMessage(e)))
      message("ASN transcriptomics | ", set, " | ", formula, " | ", gsub("\\s+", " ", substr(said, 1, 300)))
    }
  }
  expect_true(TRUE)
})
test_that("ASN what ~ 0 + group writes", {
  for (set in names(asnNames)) for (omic in c("other", "proteomics")) message("ASN bytes | ", omic, " | ", set, " | ",
    digest::digest(asnSave(omic, "~ 0 + group", asnDesign(asnNames[[set]]), asnNames[[set]][[2]], asnNames[[set]][[1]])))
  one <- asnDesign(asnNames$plain); one$group <- "WT"; na <- asnDesign(asnNames$plain); na$group[1:2] <- NA; na$batch[3] <- NA; na$group[4] <- ""
  num <- asnDesign(asnNames$plain); num$group <- rep(1:3, each = 4); fac <- asnDesign(asnNames$plain); fac$group <- factor(fac$group, levels = c(asnNames$plain, "GONE"))
  for (case in list(list("one group", one), list("missing entries", na), list("numeric groups", num), list("unused level", fac), list("no design", NULL)))
    for (formula in c(asnFormulas, "~ 0 + group + absent", "~ 0 + absent", "~ 0 + groupings")) message("ASN rule | ", case[[1L]], " | ", formula, " | ", asnSave("other", formula, case[[2L]], "KO", "WT")$contrasts)
  expect_true(TRUE)
})

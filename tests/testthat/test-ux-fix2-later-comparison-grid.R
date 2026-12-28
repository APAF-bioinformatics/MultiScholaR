# Every ordered pair of small designs, stored with and without the `group` prefix, under each spelling of the formula:
# a comparison whose names can only be read one way runs and gives the least-squares numbers of that reading; one that
# can be read two ways is refused. Each case is printed ("GRID ...") so that two versions of the package can be compared.

.uxgrid_sets <- list(ab = c("A", "B"), one = c("A", "B", "groupA"), two = c("A", "B", "groupA", "groupB"),
  digits = c("1", "2", "group1"), columns = c("dose", "age", "WT"))

.uxgrid_case <- function(groups) {
  set.seed(1)
  n <- 3L * length(groups)
  samples <- paste0("S", seq_len(n))
  design <- data.frame(Run = samples, group = rep(groups, each = 3L), age = round(stats::runif(n, 20, 60)),
    dose = round(stats::runif(n, 0, 9), 1), stringsAsFactors = FALSE)
  rownames(design) <- samples
  values <- matrix(stats::rnorm(20L * n, 20), 20L, dimnames = list(sprintf("P%05d", 1:20), samples))
  values <- values + rep(rep(seq_along(groups), each = 3L), each = 20L)
  list(design = design, values = values)
}

.uxgrid_run <- function(case, formula, contrast) {
  quant <- data.frame(uniprot_acc = rownames(case$values), case$values, row.names = NULL)
  object <- module_ci_prot_da_object(design = case$design, protein_quant_table = quant)
  tryCatch({
    suppressMessages(suppressWarnings(utils::capture.output(result <- differentialAbundanceAnalysis(object,
      contrasts_tbl = data.frame(contrasts = contrast), formula_string = formula, da_q_val_thresh = 0.05,
      treat_lfc_cutoff = 0))))
    table <- result$contrasts_results_table
    if (!is.data.frame(table)) table <- table[[1L]]
    id <- if ("uniprot_acc" %in% names(table)) table$uniprot_acc else rownames(table)
    stopifnot(length(table$logFC) == 20L)
    list(ran = TRUE, logFC = table$logFC[order(id)])
  }, error = function(e) list(ran = FALSE, why = conditionMessage(e)))
}

test_that("the grid: one reading runs with its numbers, two readings are refused", {
  for (set in names(.uxgrid_sets)) {
    groups <- .uxgrid_sets[[set]]
    case <- .uxgrid_case(groups)
    covariates <- if (identical(set, "columns")) "age + dose" else "age"
    formulas <- c("~ 0 + group", "~ group", paste("~ 0 + group +", covariates), paste("~ group +", covariates))
    for (formula in formulas) for (first in groups) for (second in setdiff(groups, first)) {
      for (prefix in c("group", "")) {
        words <- paste0(prefix, c(first, second))
        contrast <- paste(words, collapse = "-")
        x <- stats::model.matrix(stats::as.formula(formula), case$design)
        # Groups that start with a digit are renamed for the fit, which moves `group1` to the reference level, so
        # 1 against 2 is estimable under an intercept formula too; its numbers are those of the formula without one.
        if (set == "digits" && setequal(words, c("group1", "group2")) && !grepl("0 +", formula, fixed = TRUE)) {
          x <- stats::model.matrix(stats::as.formula(sub("~ group", "~ 0 + group", formula, fixed = TRUE)), case$design)
        }
        columns <- all(words %in% colnames(x))
        two_readings <- columns && all(words %in% groups)
        got <- .uxgrid_run(case, formula, contrast)
        label <- paste(set, formula, contrast, sep = " | ")
        cat("GRID ", label, " | ", if (got$ran) paste(sprintf("%.17g", got$logFC), collapse = " ") else "refused",
          "\n", sep = "", file = stderr())
        # 1, 2 and group1 under an intercept formula: the renaming of 1 and 2 makes group1 the reference level, so 2
        # against group1 names a column the fit does not have. Refused before as well.
        renamed_reference <- set == "digits" && !grepl("0 +", formula, fixed = TRUE) &&
          setequal(words, c("group2", "groupgroup1"))
        if (renamed_reference) {
          expect_false(got$ran, info = label)
        } else if (columns && !two_readings) {
          expect_true(got$ran, info = paste(label, got$why))
          if (got$ran) {
            weights <- (colnames(x) == words[[1L]]) - (colnames(x) == words[[2L]])
            truth <- drop(weights %*% stats::lm.fit(x, t(case$values))$coefficients)
            expect_equal(got$logFC, unname(truth[order(rownames(case$values))]), tolerance = 1e-8, info = label)
          }
        } else {
          expect_false(got$ran, info = label)
        }
      }
    }
  }
})

test_that("names that R would change never give another comparison's numbers", {
  for (groups in list(c("KO", "WT 1", "WT.1"), c("KO", "a-b", "a.b"), c("1", "grp_1", "KO"))) {
    case <- .uxgrid_case(groups)
    for (first in groups) for (second in setdiff(groups, first)) {
      contrast <- sprintf("group%s-group%s", first, second)
      got <- .uxgrid_run(case, "~ 0 + group", contrast)
      label <- paste(paste(groups, collapse = ", "), contrast, sep = " | ")
      cat("NAMES ", label, " | ", if (got$ran) paste(sprintf("%.17g", got$logFC), collapse = " ") else
        paste("refused:", gsub("\\s+", " ", got$why)), "\n", sep = "", file = stderr())
      if (got$ran) {
        means <- function(g) rowMeans(case$values[, case$design$group == g, drop = FALSE])
        expect_equal(got$logFC, unname((means(first) - means(second))[order(rownames(case$values))]), tolerance = 1e-8,
          info = label)
      }
    }
  }
})

test_that("transcriptomics: groups whose names R writes alike are not mixed up", {
  set.seed(1)
  counts <- matrix(stats::rpois(1800, 50), 200, dimnames = list(paste0("g", 1:200), paste0("S", 1:9)))
  for (groups in list(c("KO", "WT 1", "WT.1"), c("KO", "a-b", "a.b"))) {
    shifted <- counts
    shifted[1:50, 7:9] <- shifted[1:50, 7:9] * 4L
    pdata <- data.frame(group = rep(groups, each = 3L), W_1 = c(1, -1, 0, 2, -2, 0, 0.5, -0.5, 0),
      row.names = colnames(counts))
    for (second in groups[-1L]) {
      contrast <- sprintf("x=group%s-groupKO", second)
      got <- tryCatch({
        arguments <- list(data.frame(contrasts = contrast, full_format = contrast, friendly_names = "x"), groups)
        entries <- do.call(trxDaContrastEntries, arguments[seq_along(formals(trxDaContrastEntries))])$contrasts
        fit <- trxDaContrasts(shifted, pdata, entries)[[1L]]
        paste("ran, median logFC of the raised genes", format(stats::median(fit$top_table[paste0("g", 1:50), "logFC"],
          na.rm = TRUE)))
      }, error = function(e) paste("refused:", gsub("\\s+", " ", conditionMessage(e))))
      cat("NAMESTRX ", paste(groups, collapse = ", "), " | ", contrast, " | ", got, "\n", sep = "", file = stderr())
      if (startsWith(got, "ran")) expect_identical(grepl("logFC of the raised genes (1\\.|2)", got),
        identical(second, groups[[3L]]), info = paste(contrast, got))
    }
  }
})

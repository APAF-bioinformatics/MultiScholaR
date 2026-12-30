# Probe: digests of the tables of designs that already ran, to compare two versions. `grp_` is removed before the digest.
test_that("table digests of designs that ran before", {
  samples <- paste0("S", 1:9)
  set.seed(1)
  values <- matrix(stats::rnorm(360, 20), 40, dimnames = list(NULL, samples)) + rep(c(0, 2, 5), each = 120)
  canonical <- function(table) {
    table <- as.data.frame(table)
    table <- table[, !vapply(table, is.list, NA), drop = FALSE]
    clean <- function(x) if (is.character(x) || is.factor(x)) gsub("grp_", "", as.character(x)) else x
    table <- as.data.frame(lapply(table, clean), check.names = FALSE, optional = TRUE)
    names(table) <- gsub("grp_", "", names(table))
    table <- table[, sort(names(table)), drop = FALSE]
    text <- do.call(paste, c(lapply(table, function(x) if (is.double(x)) sprintf("%.13g", x) else as.character(x)), sep = "\t"))
    file <- tempfile()
    writeLines(c(paste(names(table), collapse = "\t"), sort(text, method = "radix")), file)
    unname(tools::md5sum(file))
  }
  # Columns by position, headings dropped: shows that only headings differ.
  by_position <- function(table) {
    table <- as.data.frame(table)
    table <- table[, !vapply(table, is.list, NA), drop = FALSE]
    text <- do.call(paste, c(lapply(unname(as.list(table)), function(x) if (is.double(x)) sprintf("%.13g", x) else gsub("grp_", "", as.character(x))), sep = "\t"))
    file <- tempfile()
    writeLines(sort(text, method = "radix"), file)
    unname(tools::md5sum(file))
  }
  for (case in list(list(c("KO", "WT", "RES"), "WT_vs_KO=groupWT-groupKO"), list(c("1h", "24h", "48h"), "24h_vs_1h=group24h-group1h"),
    list(c("7d", "1d", "KO"), "7d_vs_1d=group7d-group1d"), list(c("T11h", "T1h", "T2h"), "T1h_vs_T11h=groupT1h-groupT11h"))) {
    design <- module_ci_prot_da_design(samples)
    design$group <- rep(case[[1L]], each = 3L)
    object <- module_ci_prot_da_object(design = design,
      protein_quant_table = data.frame(uniprot_acc = sprintf("P%05d", 1:40), values))
    object@protein_id_table$low_intensity_groups <- rep_len(case[[1L]], 40L)
    suppressMessages(suppressWarnings(utils::capture.output(result <- differentialAbundanceAnalysis(object,
      contrasts_tbl = data.frame(contrasts = case[[2L]]), formula_string = "~ 0 + group", da_q_val_thresh = 0.05,
      treat_lfc_cutoff = 0))))
    for (name in sort(names(result))) {
      item <- result[[name]]
      tables <- if (is.data.frame(item)) list(item) else if (is.list(item) && !ggplot2::is_ggplot(item) && length(item)) Filter(is.data.frame, item) else list()
      for (i in seq_along(tables)) {
        cat("UXDN ", case[[1L]][[1L]], " ", name, " ", i, " ", canonical(tables[[i]]), "\n", sep = "", file = stderr())
        cat("UXDNVALUES ", case[[1L]][[1L]], " ", name, " ", i, " ", by_position(tables[[i]]), "\n", sep = "", file = stderr())
        if (identical(name, "da_proteins_long")) for (j in seq_along(tables[[i]])) {
          cat("UXDNCOLUMN ", case[[1L]][[1L]], " ", sprintf("%02d", j), " ", by_position(tables[[i]][j]), " ", paste(utils::head(as.character(tables[[i]][[j]]), 2L), collapse = ";"), "\n", sep = "", file = stderr())
        }
        cat("UXDNCOLS ", case[[1L]][[1L]], " ", name, " ", paste(names(tables[[i]]), collapse = ","), "\n", sep = "", file = stderr())
      }
    }
  }
  expect_true(TRUE)
})

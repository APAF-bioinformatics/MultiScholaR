library(testthat)
# Audit probe (not for merge): what the extra design column does, and a design file used with number columns in the data.
ns <- asNamespace("MultiScholaR"); g <- function(n) get(n, envir = ns)
zzAssay <- function(omic, extra) { runs <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3"); id <- if (omic == "lipidomics") "LipidID" else "MetaboliteID"
  d <- data.frame(id = paste0("F", 1:5), Name = paste0("name", 1:5)); names(d)[1] <- id; for (n in names(extra)) d[[n]] <- extra[[n]]; for (r in seq_along(runs)) d[[runs[r]]] <- 100 * r + 1:5
  m <- list(id, "Name", runs, NA_character_); names(m) <- c(if (omic == "lipidomics") "lipid_id_col" else "metabolite_id_col", "annotation_col", "sample_columns", "is_pattern"); list(data = list(Pos = d), mapping = m, runs = runs) }
test_that("ZZJT design file with number columns in the data", {
  for (omic in c("lipidomics", "metabolomics")) for (k in list(none = list(), text = list(Remark = letters[1:5]), known = list("Average Rt(min)" = 1:5 + .5, "Average Mz" = 1:5 + 300), rt = list(Retention.Time = 1:5 + .5), score = list(Score = 1:5 / 10, CalcMz = 1:5 + 300))) {
    a <- zzAssay(omic, k); cfg <- g("omicGuiConfig")(omic); folder <- tempfile(); dir.create(folder); f <- file.path(folder, "design_matrix.tab")
    utils::write.table(data.frame(Run = a$runs, group = rep(c("KO", "WT"), each = 3), factor1 = rep(c("KO", "WT"), each = 3), replicates = c(1:3, 1:3)), f, sep = "\t", quote = FALSE, row.names = FALSE); writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
    bus <- shiny::reactiveValues(data_tbl = a$data, column_mapping = a$mapping, config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group")), state_manager = NULL, ruv_control_list = NULL)
    said <- shiny::isolate(tryCatch({ x <- g("buildOmicsDesignOnlyResults")(bus, cfg, f, file.path(folder, "contrast_strings.tab")); paste("USED; design rows", nrow(x$design_matrix), "; data columns", paste(names(x$data_cln[[1]]), collapse = ",")) }, error = function(e) paste("REFUSED:", conditionMessage(e))))
    cat("\nZZJT", omic, "| number columns:", if (length(k)) paste(names(k), collapse = ", ") else "none", "|", said, "\n")
    # the same data and design entered on the page and saved
    d <- data.frame(Run = a$runs, group = rep(c("KO", "WT"), each = 3), factor1 = rep(c("KO", "WT"), each = 3), factor2 = NA_character_, factor3 = NA_character_, batch = NA_character_, replicates = c(1:3, 1:3), tech_reps = NA_integer_)
    saved <- tryCatch({ x <- g("buildOmicsDesignSavePayload")(d, character(0), a$data, a$mapping, NULL, list(), "~ 0 + group", idKey = cfg$design$id_mapping_key); v <- cfg$design$validate(x, a$mapping); paste("save check valid", v$valid, paste(v$errors, collapse = "; ")) }, error = function(e) paste("error:", conditionMessage(e)))
    cat("     the same design entered on the page:", saved, "\n") }
  expect_true(TRUE)
})
test_that("ZZJT the extra design column is worked out again at the save", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) { a <- zzAssay("lipidomics", list()); cfg <- g("omicGuiConfig")(omic)
    d <- data.frame(Run = a$runs, group = rep(c("KO", "WT"), each = 3), factor1 = NA_character_, factor2 = NA_character_, factor3 = NA_character_, batch = NA_character_, replicates = c(1L, 1L, 2L, 1L, 2L, 3L), tech_reps = c(1L, 2L, NA, NA, NA, NA))
    old <- d; old$tech_rep_group <- c("KO_9", "WT_1", "KO_9", "x", NA, "WT_1")
    one <- function(z) g("buildOmicsDesignSavePayload")(z, character(0), a$data, a$mapping, NULL, list(), "~ 0 + group", idKey = "lipid_id_col")
    x <- one(d); y <- one(old); cat("\nZZJT", omic, "saved design the same with a wrong old column:", isTRUE(all.equal(x$design_matrix[order(names(x$design_matrix))], y$design_matrix[order(names(y$design_matrix))])), "| data the same:", identical(x$data_cln, y$data_cln), "| tech_rep_group:", paste(y$design_matrix$tech_rep_group, collapse = ","), "\n") }
  seen <- g("adoptOmicsDesignImport")(list(design_matrix = data.frame(Run = a$runs), sample_names = a$runs), list(design_matrix = x$design_matrix)); cat("ZZJT columns the page takes from an imported design:", paste(names(seen$design_matrix), collapse = ","), "\n")
  expect_true(TRUE)
})

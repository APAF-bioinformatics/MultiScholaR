# KIT-339: UX quick fixes (T01 p-value display, T02 transcriptomics import words, T03 normalisation log, T05 copy status).

test_that("T01: p and adjusted p are formatted to 3 significant digits and the stored values are unchanged", {
  columns <- omicGuiConfig("transcriptomics")$da$columns
  long <- data.frame(GeneID = c("g1", "g2"), comparison = "A_vs_B", assay = "All", logFC = c(2, -2),
    PValue = c(2.3141e-9, 0.04), FDR = c(4.6e-8, 0.08), significant = c("Up", "NS"), friendly_name = "A_vs_B", stringsAsFactors = FALSE)
  widget <- omicDaTableWidget(long, "A_vs_B", "All", "all", 0.05, 0, 100, columns = columns)
  expect_identical(widget$x$data[[columns$pvalue]], long$PValue)
  rendered <- paste(unlist(widget$x$options), collapse = " ")
  expect_match(rendered, "DTWidget.formatSignif(data, 3,", fixed = TRUE)
  expect_false(grepl("formatRound(data, 6", rendered, fixed = TRUE))
})

test_that("T02: the transcriptomics import has its own noun, count key, notification id and assay-name messages", {
  import <- omicGuiConfig("transcriptomics")$import
  expect_identical(import$validation_noun, "Genes")
  expect_identical(import$count_key, "n_genes")
  expect_identical(import$notification_id, "trx_import_working")
  expect_false(any(grepl("lipid", import$assay_names$messages, ignore.case = TRUE)))
  lipid <- omicGuiConfig("lipidomics")$import
  expect_identical(lipid$validation_noun, "Lipids")
  expect_identical(lipid$notification_id, "lipid_import_working")
  table <- data.frame(id = c("a", "b", "b"), s1 = c(1, 0, 3), s2 = c(4, 5, 6))
  validation <- import$validate_mapping(table, "id", c("s1", "s2"))
  expect_identical(validation$summary$n_genes, 2L)
})

test_that("T03: the log names the CCA panels and grid workbook only when the earlier grid ran", {
  expect_match(trxNormPublicationsLogText(list(ruv_design = NULL)), "CCA panels", fixed = TRUE)
  expect_false(grepl("CCA", trxNormPublicationsLogText(list(ruv_design = list(design = "groups_all_features")))))
})

test_that("T05: files that were not copied give a warning with the count and the names", {
  copied <- list(failed = list(), optional = list(list(display_name = "CCA Panels .png"), list(display_name = "Top DE Genes")))
  expect_identical(omicSummaryCopyStatusWord(copied), "Files copied, but 2 not copied")
  text <- omicSummaryCopyStatusText(copied)
  expect_match(text, "2 files could not be copied: CCA Panels .png; Top DE Genes.", fixed = TRUE)
  expect_match(text, "Warning: 2 files could not be copied", fixed = TRUE)
  expect_identical(omicSummaryCopyStatusWord(list(failed = list(), optional = list())), "Files copied")
  expect_match(omicSummaryCopyStatusText(list(failed = list(), optional = list(list(display_name = "X")))), "1 file could not", fixed = TRUE)
})

test_that("T05: a failure record without a display name is named by its file or type, not '?'", {
  text <- omicSummaryNotCopiedText(list(list(type = "file", source = "/a/b/plots.png"), list(type = "ruv_delivery")))
  expect_match(text, "plots.png; ruv_delivery", fixed = TRUE)
  expect_false(grepl("?", text, fixed = TRUE))
})

test_that("T01 (DIA proteomics): p and adjusted p to 3 significant digits, fold change to 4 decimals", {
  data <- data.frame(Protein.Ids = "P1", log2FC = 1.23456, raw_pvalue = 2.3e-9, fdr_qvalue = 4e-8)
  widget <- diaDaFormatTable(DT::datatable(data, rownames = FALSE), names(data))
  rendered <- paste(unlist(widget$x$options), collapse = " ")
  expect_match(rendered, "DTWidget.formatSignif(data, 3,", fixed = TRUE)
  expect_match(rendered, "DTWidget.formatRound(data, 4,", fixed = TRUE)
  expect_identical(widget$x$data$raw_pvalue, data$raw_pvalue)
})

test_that("T22: the significant column sets white text on its fills", {
  columns <- omicGuiConfig("transcriptomics")$da$columns
  long <- data.frame(GeneID = "g1", comparison = "A_vs_B", assay = "All", logFC = 2, PValue = 1e-9, FDR = 1e-8,
    significant = "Up", friendly_name = "A_vs_B", stringsAsFactors = FALSE)
  widget <- omicDaTableWidget(long, "A_vs_B", "All", "all", 0.05, 0, 100, columns = columns)
  expect_match(paste(unlist(widget$x$options), collapse = " "), "'color':'white'", fixed = TRUE)
})

test_that("the count of files not copied is the number of files named, also where one record names several", {
  one <- list(type = "file", display_name = "Top DE Genes")
  two <- list(type = "enrichment_missing", display_name = "Enrichment results (up.tsv, down.tsv)",
    missing_files = c("up.tsv", "down.tsv"))
  folder <- list(type = "directory", display_name = "Volcano Plots", files = c("/p/v/a.png", "/p/v/b.png", "/p/v/c.png"))
  expected <- list(list(list(two), "2 files"), list(list(one), "1 file"), list(list(one, two, folder), "6 files"))
  for (case in expected) {
    copied <- list(optional = case[[1L]], failed = list())
    for (text in c(omicSummaryNotCopiedText(copied$optional), omicSummaryCopyStatusText(copied))) {
      expect_match(text, paste0(case[[2L]], " could not be copied: "), fixed = TRUE)
    }
    expect_identical(omicSummaryCopyStatusWord(copied),
      sprintf("Files copied, but %s not copied", sub(" files?$", "", case[[2L]])))
  }
})

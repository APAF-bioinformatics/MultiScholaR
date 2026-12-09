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
  expect_identical(omicSummaryCopyStatusWord(copied), "Files copied [WARNING: 2 not copied]")
  text <- omicSummaryCopyStatusText(copied)
  expect_match(text, "2 files could not be copied: CCA Panels .png; Top DE Genes.", fixed = TRUE)
  expect_match(text, "[WARNING]", fixed = TRUE)
  expect_identical(omicSummaryCopyStatusWord(list(failed = list(), optional = list())), "Files copied [OK]")
  expect_match(omicSummaryCopyStatusText(list(failed = list(), optional = list(list(display_name = "X")))), "1 file could not", fixed = TRUE)
})

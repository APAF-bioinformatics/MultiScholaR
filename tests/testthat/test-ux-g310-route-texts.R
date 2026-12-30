# G3-10: a route's sentence is shown on that route only.
test_that("correlation and normalisation texts name limpa on the limpa route only", {
  for (route in list(NULL, "DIA", "TMT", "LFQ")) {
    text <- paste(unlist(omicNormCorrelationHelp(route)), collapse = " ")
    expect_false(grepl("limpa|Compute RUV-III", text))
    if (!identical(route, "TMT")) expect_null(protNormMethodRouteNote(route, "cyclicloess"))
  }
  expect_match(omicNormCorrelationHelp("DIA_LIMPA")$skip, "Compute RUV-III Covariates", fixed = TRUE)
  expect_match(protNormMethodRouteNote("DIA_LIMPA", "quantile"), "Between-Sample Normalisation", fixed = TRUE)
  expect_match(protNormMethodRouteNote("TMT", "none"), "'Abundance:' columns", fixed = TRUE)
})

test_that("only DIA says technical replicates are used for imputation", {
  for (route in list(NULL, "TMT", "LFQ", "DIA_LIMPA")) expect_false(grepl("imputation", protDesignTechnicalUseText(route)))
  expect_match(protDesignTechnicalUseText("DIA"), "imputation", fixed = TRUE)
})

test_that("RNA import names genes, not lipids, and counts the repeated IDs", {
  data <- data.frame(gene = c("g1", "g1", "g1", "g2"), s1 = 1:4, s2 = 4:1)
  checked <- validateTrxCountMapping(data, "gene", c("s1", "s2"))
  expect_false(any(grepl("lipid", checked$warnings, ignore.case = TRUE)))
  expect_match(checked$warnings, "1 gene ID appears on more than one row", fixed = TRUE, all = FALSE)
  expect_match(validateTrxCountMapping(data, "", "s1")$errors, "Gene ID", all = FALSE)
})

test_that("the LFQ and TMT normalisation page states whether the values are already normalised", {
  note <- function(format, used) protNormMethodRouteNote("LFQ", "cyclicloess", list(format = format, quantity_used = used))
  expect_match(note("maxquant", "lfq"), "already normalised between samples by MaxQuant", fixed = TRUE)
  expect_match(note("maxquant", "intensity"), "not normalised", fixed = TRUE)
  expect_match(note("fragpipe", "maxlfq"), "FragPipe normalises them between samples unless", fixed = TRUE)
  expect_match(note("fragpipe", "intensity"), "cannot tell", fixed = TRUE)
  expect_null(protNormMethodRouteNote("LFQ", "cyclicloess"))
  expect_match(protNormMethodRouteNote("TMT", "cyclicloess"), "not its normalised ones", fixed = TRUE)
  expect_no_match(protNormMethodRouteNote("TMT", "cyclicloess"), "None applies")
})

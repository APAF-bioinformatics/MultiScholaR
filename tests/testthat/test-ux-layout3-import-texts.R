# Approved page texts of the Import page (29 Dec 2026: S-12, P-8, D1, D2, D3).
library(testthat)

html_of <- function(tag) gsub("\\s+", " ", paste(as.character(tag), collapse = " "))

test_that("lipid and metabolite imports say one or two files, not log-transformed", {
  for (omic in c("lipidomics", "metabolomics")) {
    html <- html_of(omicImportFileHelp(omic))
    expect_match(html, "peak areas or heights that are not log-transformed", fixed = TRUE, info = omic)
    expect_match(html, "Import one or two files.", fixed = TRUE, info = omic)
  }
})

test_that("the DIA routes are named as approved and the page says what each does, without advice", {
  import <- omicGuiConfig("proteomics")$import
  expect_identical(unname(import$route_choice), c("DIA", "DIA_LIMPA"))
  expect_identical(names(import$route_choice),
    c("DIA, iq MaxLFQ (optional imputation from technical replicates)", "DIA with limpa (models missing values)"))
  html <- html_of(protImportPanelUi(shiny::NS("x"), omicGuiConfig("proteomics")))
  expect_match(html, "DIA, iq MaxLFQ: removes peptides and proteins with too many missing values", fixed = TRUE)
  expect_match(html, "DIA with limpa: models why values are missing", fixed = TRUE)
  expect_no_match(html, "replicate-mean", fixed = TRUE)
  expect_no_match(html, "[Rr]ecommend[^.]*(limpa|iq MaxLFQ)")
})

test_that("a session saved with the earlier words still reads as not imputed", {
  for (description in c("Skipped technical-replicate imputation: none", "Skipped imputation from technical replicates: none")) {
    testthat::local_mocked_bindings(reportStep = function(...) list(applied = TRUE,
      step = list(description = description, outcomes = list())))
    expect_match(reportImputationText(list()), "was not applied in this analysis", fixed = TRUE, info = description)
  }
})

# P-3: true only together with the .xlsx reader (ux-fix3-import-1229).
test_that("lipid, metabolite and RNA imports name the file types the reader reads", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    html <- html_of(omicImportFileHelp(omic))
    expect_match(html, "Excel workbook (.xlsx)", fixed = TRUE, info = omic)
    expect_match(html, "Parquet and old .xls files cannot be read", fixed = TRUE, info = omic)
    expect_no_match(html, "not Excel", fixed = TRUE, info = omic)
    config <- omicGuiConfig(omic)
    ui <- html_of(omicImportFileSection(shiny::NS("x"), config$import, FALSE))
    expect_match(ui, ".xlsx", fixed = TRUE, info = omic)
    expect_no_match(ui, ".parquet", fixed = TRUE, info = omic)
  }
})

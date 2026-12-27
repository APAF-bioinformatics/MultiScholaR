# Saved PDF figures keep the Greek letters of metabolite, lipid, protein and sample names. R's standard PDF device
# writes "." for each of them and only warns.
greekName <- "α-tocopherol"

# The warnings of R's PDF device about characters it cannot write.
greekLost <- function(code) {
  lost <- character()
  withCallingHandlers(code, warning = function(w) {
    if (grepl("conversion failure|mbcsToSbcs|font width unknown|font metrics unknown", conditionMessage(w))) {
      lost <<- c(lost, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
  unique(lost)
}

greekInPdf <- function(files) {
  expect_true(length(files) > 0L && all(file.exists(files)))
  if (!nzchar(Sys.which("pdftotext"))) return(invisible(NULL))
  for (file in files) {
    text <- paste(system2("pdftotext", c("-enc", "UTF-8", shQuote(file), "-"), stdout = TRUE), collapse = "\n")
    expect_match(enc2utf8(text), "α", label = basename(file))
  }
}

pdfPages <- function(file) {
  if (!nzchar(Sys.which("pdfinfo"))) testthat::skip("pdfinfo is not installed")
  info <- system2("pdfinfo", shQuote(file), stdout = TRUE)
  as.integer(sub("^Pages:\\s*", "", grep("^Pages:", info, value = TRUE)))
}

greekPlot <- function() ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) + ggplot2::geom_text(label = greekName) +
  ggplot2::ggtitle(greekName)

test_that("RNA figures' PDF keeps Greek letters", {
  directory <- withr::local_tempdir()
  expect_identical(greekLost(trxSaveFigure(greekPlot(), directory, "figure", 5, 4)), character())
  greekInPdf(file.path(directory, "figure.pdf"))
})

test_that("the saved heat map PDF keeps Greek letters", {
  skip_if_not_installed("ComplexHeatmap")
  directory <- withr::local_tempdir()
  heatmap <- ComplexHeatmap::Heatmap(matrix(1:4, 2L, dimnames = list(c(greekName, "b"), c("s1", "s2"))))
  expect_identical(greekLost(save_heatmap_products(heatmap, NULL, list(), directory, "greek")), character())
  greekInPdf(file.path(directory, "Heatmap", "greek_heatmap.pdf"))
})

test_that("a stored quality-control figure rendered as PDF keeps Greek letters", {
  testthat::local_mocked_bindings(styleWorkflowDiaQcPlot = function(product, style) greekPlot())
  expect_identical(greekLost(renderWorkflowDiaQcProduct(NULL, NULL, "pdf", c(600L, 450L))), character())
})

test_that("the metabolomics differential-analysis PDFs keep Greek letters and every page", {
  directory <- withr::local_tempdir()
  results <- data.frame(metabolite_id = c("M1", "M2"), metabolite_name = c(greekName, "Met Two"), logFC = c(1.8, -0.7),
    raw_pvalue = c(0.001, 0.2), fdr_qvalue = c(0.01, 0.2), significant = c("Up", "NS"), comparison = "groupB-groupA",
    friendly_name = "B_vs_A", numerator = "groupB", denominator = "groupA", assay = "LCMS_Pos",
    intensity.S1.groupA = c(10, 12), intensity.S2.groupB = c(20, 25))
  results <- rbind(results, transform(results, assay = "LCMS_Neg"))
  lost <- greekLost(outputMetabDaResultsAllContrasts(list(da_metabolites_long = results), file.path(directory, "de"),
    file.path(directory, "figures"), da_q_val_thresh = 0.05, lfc_threshold = 1))
  expect_identical(lost, character())
  volcano <- file.path(directory, "figures", "Volcano_Plots")
  greekInPdf(list.files(volcano, "[.]pdf$", full.names = TRUE))
  expect_identical(pdfPages(file.path(volcano, "all_volcano_plots_combined.pdf")), 2L)
})

test_that("a heat map that cannot be drawn leaves no PDF device open", {
  skip_if_not_installed("ComplexHeatmap")
  before <- length(grDevices::dev.list())
  save_heatmap_products(structure(list(), class = "not_a_heatmap"), NULL, list(), withr::local_tempdir(), "bad")
  expect_length(grDevices::dev.list(), before)
})

test_that("every place that opens a figure PDF closes it also when drawing fails", {
  sources <- list.files(testthat::test_path("..", "..", "R"), "[.]R$", full.names = TRUE)
  skip_if(!length(sources), "the source files are not available")
  count <- function(text, pattern) sum(lengths(regmatches(text, gregexpr(pattern, text))))
  # utils_integration_coregulation.R opens a temporary device only to measure label widths.
  for (file in grep("utils_save_figure[.]R$|utils_integration_coregulation[.]R$", sources, value = TRUE, invert = TRUE)) {
    code <- paste(grep("^\\s*#", readLines(file, warn = FALSE), value = TRUE, invert = TRUE), collapse = "\n")
    opened <- count(code, "openFigurePdf\\(")
    if (opened) expect_gte(count(code, "finally\\s*=\\s*(invisible\\()?(grDevices::)?dev\\.off\\(\\)"), opened, label = basename(file))
    expect_identical(count(gsub("(?<![A-Za-z0-9_.])(grDevices::)?pdf\\((?!NULL)", "PLAINPDF", code, perl = TRUE), "PLAINPDF"), 0L, label = basename(file))
  }
})

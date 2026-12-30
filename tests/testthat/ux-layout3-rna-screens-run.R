# Writes the RNA heat map and correlation screenshots (tests/testthat/test-e2e-ux-layout3-rna-screens.R) into
# layout-screens/ (run-tests script).
out <- file.path(getwd(), "layout-screens")
dir.create(out, showWarnings = FALSE)
# the app process runs the installed package: the source tree of a scripts job has no built DuckDB manifest
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
result <- testthat::test_local(".", filter = "e2e-ux-layout3-rna-screens", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
print(as.data.frame(result)[c("test", "nb", "failed", "skipped", "error")])

# The heat map's legends with each omic's feature noun, drawn by the shared renderer at the size of the page's figure.
set.seed(2L)
values <- matrix(stats::rnorm(600L, 5), 50L, 12L, dimnames = list(paste0("g", 1:50), paste0("s", 1:12)))
design <- data.frame(Run = colnames(values), group = rep(c("RPMI", "Sera"), 6L))
rows <- data.frame(id = rownames(values))
product <- MultiScholaR:::daHeatmapProduct(values, rows, "id", design, "Run", "group", "B_vs_A", "row", "euclidean",
    "ward.D2", TRUE, TRUE, "none", 4, 10, 5)
for (noun in c("gene", "protein", "metabolite")) {
    drawn <- MultiScholaR:::renderProtDAHeatmapProduct(c(product, list(noun = noun)), "RdBu", TRUE, TRUE, "row")
    grDevices::png(file.path(out, paste0("legend-", noun, ".png")), width = 776, height = 600, res = 72)
    ComplexHeatmap::draw(drawn$plot)
    grDevices::dev.off()
}

# last, so that the legend pictures above are drawn also after a failed test
source(file.path("tests", "testthat", "ux-layout-run-check.R"))
uxRunEnd(result)

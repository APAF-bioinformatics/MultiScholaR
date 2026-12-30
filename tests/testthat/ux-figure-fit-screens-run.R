# Writes the figure-fit screenshots (the RNA journey of ux-layout3-rna-screens, then the lipid and protein journeys of
# ux-figure-fit-screens) into layout-screens/ (run-tests script).
out <- file.path(getwd(), "layout-screens")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_SCREENS_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1")
library(testthat)
failed <- 0L
for (name in c("e2e-ux-layout3-rna-screens", "e2e-ux-figure-fit-screens")) {
    result <- testthat::test_local(".", filter = name, load_package = "installed", stop_on_failure = FALSE,
        reporter = "summary")
    table <- as.data.frame(result)
    print(table[c("test", "nb", "failed", "skipped", "error")])
    failed <- failed + sum(table$failed) + sum(table$error)
}
if (failed > 0L) quit(status = 1L)

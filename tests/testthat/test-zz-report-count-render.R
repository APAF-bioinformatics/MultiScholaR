# Temporary: renders one report per template with a final protein count of 4321 and prints the text.
library(testthat)
for (expression in parse(testthat::test_path("test-ux-fix3-rendered-reports.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}
for (kind in c("dia", "lfq", "tmt")) {
    test_that(paste(kind, "renders"), {
        study <- function(...) c(ux3_study(...), "", "Protein Filtering Summary:", "-------------------------",
            "* Proteins after QC filtering: 5555", "* Final proteins for DE analysis: 4321", "")
        text <- ux3_render(kind, "all", study = study)
        expect_gt(length(text), 0L)
        cat("\nRCR", kind, "lines:", length(text), "holding 4321:", sum(grepl("4321|4,321", text)), "holding 5555:",
            sum(grepl("5555|5,555", text)), "\n")
        cat(paste0("RCR|", kind, "| ", grep("5555|5,555|4321|4,321", text, value = TRUE)), sep = "\n")
    })
}

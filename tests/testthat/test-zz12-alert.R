# Audit probe: with the earlier alert blocks put back, today's design page has the earlier pinned digests.
library(testthat)
zz12Env <- new.env(parent = asNamespace("MultiScholaR"))
sys.source(testthat::test_path("zz12-old-page.R"), zz12Env)
zz12Html <- function(tag) {
    html <- as.character(htmltools::renderTags(tag)$html)
    html <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"<ID>\"", html)
    gsub("tab-[0-9]+-([0-9]+)", "tab-<ID>-\\1", html)
}
zz12Digest <- function(html) digest::digest(html, algo = "sha256", serialize = FALSE)
zz12Pins <- list(
    lipidomics = c("design", "ca42f6f8b80dab48e490f7a406b8cb8c39d731b972f29d881c8d310b0e6fec15",
        "400f1297964336e51853d6956f47672c3cc95fbc3944f36de7c9bdd52a2da717"),
    transcriptomics = c("design", "755a07b135b29aa941b1e3a85929dcf76d247410db6d5fed7d790acfedb1ca34",
        "9f95c4c02e0f2d902592dc8c886a4d0395e8edb462abfebde976964ef98addcb"),
    metabolomics = c("design", "98c908f095d2197848bbe72b52f76add17ee1ae21a63549f180a0731c2df0c77",
        "8d8d48e31ad3e4313296449be402b93b98519d63c49301260bde03c64bb80c4c"),
    proteomics = c("design_matrix", "b406ce1e6a451896f2eeadabc64b979991d5e93929f4ffa941193b4f0b828b32",
        "63080dcc788413b9a6847fc102d8ec48a7503e74b611c136ee238eb9faecc981"))
for (omic in names(zz12Pins)) local({
    omic <- omic
    test_that(paste("ZZ12 the design page of", omic), {
        pin <- zz12Pins[[omic]]
        old <- zz12Html(zz12Env$mod_omic_design_ui(pin[[1L]], omicGuiConfig(omic)))
        new <- zz12Html(mod_omic_design_ui(pin[[1L]], omicGuiConfig(omic)))
        a <- strsplit(old, "\n", fixed = TRUE)[[1L]]
        b <- strsplit(new, "\n", fixed = TRUE)[[1L]]
        cat("\n##", omic, "lines", length(a), "and", length(b), "\n  only with the earlier blocks:",
            trimws(setdiff(a, b)), "  only now:", trimws(setdiff(b, a)), sep = "\n    ")
        expect_identical(zz12Digest(old), pin[[2L]])
        expect_identical(zz12Digest(new), pin[[3L]])
    })
})

# Audit probe: the kit277 organism scenario, its observations printed (no assertion on the product).
exprs <- parse(testthat::test_path("test-kit277-resave-carried-through.R"), keep.source = FALSE)
for (e in exprs) if (!(is.call(e) && identical(e[[1L]], quote(test_that)))) eval(e, envir = environment())

test_that("audit: the organism scenario before and after the organism Save", {
    out <- kit277OrganismScenario()
    show <- function(name) cat("AUDIT", name, "=", substr(gsub("\\s+", " ", paste(unlist(out[[name]]), collapse = " | ")), 1, 1500), "\n")
    for (name in c("taxon_before", "organism_before", "enrichment_before", "kit449_text_before", "asked", "taxon_after",
        "enrichment_after", "status_enrichment", "notes", "kit449_text_after", "kit449_download_after", "enrichment_before_da",
        "copy_after")) show(name)
    expect_true(TRUE)
})

library(testthat)
if (!exists("e2e_answer_start_again")) e2e_answer_start_again <- function(...) invisible(FALSE)
source(testthat::test_path("zzp.R"), local = TRUE)
zpStag <- function(fam, tag) { a <- zpApp(fam, tag); with(a, {
  d <- start("ZALABbefore"); zpExported(fam)(d, fam$seed, p); Sys.sleep(20); idle(d); first <- strings(); pair <- zaPair(first[1]); B <- list(rev(pair)); say("\nZR ", tag, ": first {", paste(first, collapse = ", "), "}; session files ", paste(basename(c(tars(), rds())), collapse = ", ")); page(d, "first")
  part("1", { typed(d, B, "1. entries before a load of the window's own session"); opened(d, "1. own session, no file chosen"); save(d, "1. Save after it") })
}); expect_true(TRUE) }
test_that("LIPID", zpStag(.uxn_wide("lipidomics"), "staglipid"))
test_that("METAB", zpStag(.uxn_wide("metabolomics"), "stagmetab"))
test_that("RNA", zpStag(.uxn_rna(), "stagrna"))

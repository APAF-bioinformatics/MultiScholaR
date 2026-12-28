library(testthat)
# The first Chrome start can fail on a cold runner: start it before the journey, up to five times.
for (i in 1:5) if (!inherits(try(chromote::default_chromote_object(), silent = TRUE), "try-error")) break else Sys.sleep(10)
for (e in parse(testthat::test_path("test-e2e-audit-li-psm.R"), keep.source = FALSE)) {
  if (is.call(e) && (identical(e[[1L]], as.name("<-")) || (identical(e[[1L]], as.name("test_that")) && is.character(e[[2L]]) && startsWith(e[[2L]], "A1")))) eval(e)
}

library(testthat)
for (i in 1:5) if (!inherits(try(chromote::default_chromote_object(), silent = TRUE), "try-error")) break else Sys.sleep(10)
for (e in parse(testthat::test_path("test-e2e-audit-li-psm.R"), keep.source = FALSE)) {
  if (is.call(e) && (identical(e[[1L]], as.name("<-")) || (identical(e[[1L]], as.name("test_that")) && is.character(e[[2L]]) && startsWith(e[[2L]], "A1")))) eval(e)
}
block <- function(d, on) d$get_chromote_session()$Network$setBlockedURLs(urls = if (on) list("*/upload/*") else list())
broken <- function(d, path, tag) {
  block(d, TRUE); up(d, pid("psm_mapping_standard"), path); Sys.sleep(5); block(d, FALSE)
  s <- state(d); say(tag, J(s))
  expect_match(s$note, "did not arrive"); expect_identical(s$aria, "true")
  press(d); press(d); Sys.sleep(4); expect_identical(result(d), "")
}
finish <- function(d, tag) { press(d); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L); r <- rd(function() result(d), nzchar, 60); say(tag, "RESULT:", r, "| seen", seen(d)); r }
closed <- function(d) d$run_js(sprintf("document.getElementById(%s).dispatchEvent(new Event('cancel',{bubbles:true}));", J(pid("psm_mapping_standard"))))

test_that("R1 a replacement breaks twice, then the same file arrives and is the one used", {
  app("AUD-R1", "proteomics", function(d, root) {
    ready(d, root)
    up(d, pid("psm_mapping_standard"), table_file(root, "first.tsv", c("x", "x"), 10))
    rd(function() state(d), function(s) identical(s$bar, "Upload complete"))
    second <- table_file(root, "second.tsv", c("x", "y"), 10)
    broken(d, second, "R1 broke once"); broken(d, second, "R1 broke twice")
    up(d, pid("psm_mapping_standard"), second)
    s <- rd(function() state(d), function(s) identical(s$bar, "Upload complete") && identical(s$note, "")); say("R1 arrived", J(s))
    expect_identical(s$note, ""); expect_null(s$aria)
    r <- finish(d, "R1"); expect_match(r, "2 experiments"); expect_match(r, "set by the table you gave")
  })
})
test_that("R2 after a failed replacement the file window is closed: no table is used, the first one neither", {
  app("AUD-R2", "proteomics", function(d, root) {
    ready(d, root)
    up(d, pid("psm_mapping_standard"), table_file(root, "first.tsv", c("x", "x"), 10))
    rd(function() state(d), function(s) identical(s$bar, "Upload complete"))
    broken(d, table_file(root, "second.tsv", c("x", "y"), 10), "R2 broke")
    closed(d); Sys.sleep(1); s <- state(d); say("R2 window closed", J(s)); expect_identical(s$note, ""); expect_identical(s$file, "")
    r <- finish(d, "R2"); expect_match(r, "2 experiments"); expect_no_match(r, "set by the table you gave")
  })
})

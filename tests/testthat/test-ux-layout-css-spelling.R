# VAL-1254: British spelling is for what a person reads. CSS is code: a respelled property is ignored by the browser.
test_that("no R or inst source spells a CSS property the British way", {
    dirs <- testthat::test_path("..", "..", c("R", "inst"))
    testthat::skip_if_not(all(dir.exists(dirs)), "package sources are not available")
    files <- list.files(dirs, "[.](R|r|rmd|Rmd|css|js|html)$", recursive = TRUE, full.names = TRUE)
    pattern <- paste0("style *=[^)]*colour *:|[\"';{] *(background-|border-|text-|outline-|--bs-[a-z-]*)?colour *:",
        "|\\b(background|border|text|outline)-colour *:|colour *: *(#|%s|[a-z]+ *[;\"'!])")
    found <- unlist(lapply(files, function(file) {
        lines <- readLines(file, warn = FALSE)
        hit <- grep(pattern, lines, perl = TRUE)
        if (length(hit)) paste0(basename(file), ":", hit)
    }))
    expect_identical(as.character(found), character())
})

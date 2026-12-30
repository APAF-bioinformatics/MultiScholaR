# A next line that cannot be made, or is empty where a page says its state, is an error in the tests (for a user it is
# only logged). The variable also reaches the app a browser journey starts. In a journey, call
# expect_next_line_made(driver) before the driver stops; e2e_stop_driver() does so for every journey that uses it.
Sys.setenv(MULTISCHOLAR_STRICT_NEXT_LINE = "1")

expect_next_line_made <- function(driver) {
    logs <- tryCatch(paste(utils::capture.output(print(driver$get_logs())), collapse = "\n"), error = function(e) NULL)
    if (is.null(logs)) return(invisible())
    testthat::expect_false(grepl("The next line could not be made", logs, fixed = TRUE),
        info = "the app's log says a next line could not be made")
}

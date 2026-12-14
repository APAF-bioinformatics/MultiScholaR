# KIT-375: errors and warnings reach the log file testers send. setup_shiny_logger() adds a second logger appender
# (index 2) that writes INFO and above to stderr, which the desktop shell stores in r-*.log. The panel (index 1) is
# unchanged. These tests fail on 98e1b82c0 (nothing reaches stderr once the panel appender is set up).

# setup_shiny_logger() changes logger's global state; put it back so later tests in the file do not print to stderr.
local_restored_logger <- function(env = parent.frame()) {
  withr::defer({
    logger::log_appender(logger::appender_console)
    logger::log_layout(logger::layout_simple)
    logger::log_formatter(logger::formatter_glue_or_sprintf)
    logger::log_threshold(logger::INFO)
    logger::log_appender(function(lines) invisible(NULL), index = 2)
    logger::log_threshold(logger::INFO, index = 2)
  }, envir = env)
}

test_that("an error, a warning and an INFO line reach stderr; a DEBUG line does not", {
  local_restored_logger()
  MultiScholaR::setup_shiny_logger()

  captured <- utils::capture.output(
    {
      logger::log_error("kit375 error line")
      logger::log_warn("kit375 warning line")
      logger::log_info("kit375 info line")
      logger::log_debug("kit375 debug line")
    },
    type = "message"
  )
  text <- paste(captured, collapse = "\n")

  expect_match(text, "ERROR.*kit375 error line")
  expect_match(text, "WARN.*kit375 warning line")
  expect_match(text, "INFO.*kit375 info line")
  expect_false(grepl("kit375 debug line", text, fixed = TRUE))
})

test_that("the stderr line is formatted as the panel's: braces and percent signs come through verbatim", {
  local_restored_logger()
  MultiScholaR::setup_shiny_logger()

  captured <- utils::capture.output(
    logger::log_info("kit375 {x} %s done"),
    type = "message"
  )

  expect_true(any(grepl("kit375 {x} %s done", captured, fixed = TRUE)))
})

test_that("the panel still receives the lines and nothing is written twice to stderr", {
  local_restored_logger()
  MultiScholaR::setup_shiny_logger()
  shiny::isolate(MultiScholaR:::log_messages(""))

  captured <- utils::capture.output(
    logger::log_info("kit375 once only"),
    type = "message"
  )

  expect_identical(sum(grepl("kit375 once only", captured, fixed = TRUE)), 1L)
  expect_true(grepl("kit375 once only", shiny::isolate(MultiScholaR:::log_messages()), fixed = TRUE))

  # Set up again, as every session does: still one stderr line per message.
  MultiScholaR::setup_shiny_logger()
  captured <- utils::capture.output(
    logger::log_info("kit375 second session"),
    type = "message"
  )
  expect_identical(sum(grepl("kit375 second session", captured, fixed = TRUE)), 1L)
})

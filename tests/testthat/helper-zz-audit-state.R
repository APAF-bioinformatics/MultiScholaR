# Audit probe: every call of e2e_app_state is timed and counted (which journeys call it, how long, how large).
.aud_app_state <- e2e_app_state
e2e_app_state <- function(...) {
  started <- Sys.time()
  text <- .aud_app_state(...)
  cat(sprintf("AUD|e2e_app_state called: %.2f s, %d bytes\n", as.numeric(difftime(Sys.time(), started, units = "secs")),
    nchar(text, "bytes")))
  text
}

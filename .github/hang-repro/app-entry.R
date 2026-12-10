# The tester's start path (packaging/electron/entry.R -> runPackagedApplication, launcher "process" as on win32), with
# two harness-only additions: test mode (browser file inputs instead of the native pickers, stable data-testid
# selectors and the state digest; shinytest2's shiny.testmode) and, for a variant `sleep<seconds>`, the UniProt download
# replaced by a block of that length that sends the same progress messages and then asks UniProt for one chunk only.
# usage: Rscript --vanilla app-entry.R <port> <run folder> <shell pid>   (HANG_VARIANT = network | sleep<seconds>, optional suffix -revisit)
arguments <- commandArgs(trailingOnly = TRUE)
options(multischolar.test_mode = TRUE, shiny.testmode = TRUE)
variant <- Sys.getenv("HANG_VARIANT", "network")
stamp <- function(...) cat(sprintf("HANG-ENTRY %s %s\n", format(Sys.time(), "%H:%M:%OS3"), paste0(...)), file = stderr())
stamp("variant ", variant, "; shiny ", as.character(packageVersion("shiny")), "; httpuv ",
    as.character(packageVersion("httpuv")), "; MultiScholaR ", as.character(packageVersion("MultiScholaR")))
block_seconds <- suppressWarnings(as.integer(sub("^sleep([0-9]+).*$", "\\1", variant)))
if (startsWith(variant, "sleep") && !is.na(block_seconds)) {
    namespace <- asNamespace("MultiScholaR")
    original <- get("directUniprotDownload", envir = namespace)
    blocking <- function(input_tbl, output_path, taxon_id, batch_size = 25, timeout = 600, api_delay = 1,
        progress_callback = NULL, label = NULL) {
        total <- as.integer(block_seconds %/% 5L)
        stamp("mock block start (", total, " x 5 s)")
        for (i in seq_len(total)) {
            Sys.sleep(5)
            message(sprintf("HANG-MOCK chunk %d of %d", i, total))
            if (!is.null(progress_callback) && i %% 5 == 0) progress_callback(i, total)
        }
        stamp("mock block end; one real chunk follows")
        original(input_tbl[seq_len(min(25L, nrow(input_tbl))), , drop = FALSE], output_path, taxon_id,
            batch_size, timeout, api_delay, NULL, label)
    }
    utils::assignInNamespace("directUniprotDownload", blocking, ns = "MultiScholaR")
    stamp("directUniprotDownload replaced")
}
# The shiny session's sends, timed: every websocket message the server writes, its size and its first bytes.
# R6 rebinds a method's environment to the object's (whose parents reach the global environment), so the originals
# are kept as globals.
session_class <- shiny:::ShinySession
hang_original_closed <- session_class$public_methods$wsClosed
hang_original_unhandled <- session_class$public_methods$unhandledError
local({
    session_class$set("private", "write", function(json) {
        cat(sprintf("HANG-SEND %s bytes=%d head=%s\n", format(Sys.time(), "%H:%M:%OS3"), nchar(json, type = "bytes"),
            gsub("[\r\n]", " ", substr(json, 1, 160))), file = stderr())
        if (self$closed) cat(sprintf("HANG-SEND-DROPPED (session closed) %s\n", format(Sys.time(), "%H:%M:%OS3")),
            file = stderr())
        if (self$closed) return()
        private$websocket$send(json)
    }, overwrite = TRUE)
    session_class$set("public", "wsClosed", function() {
        cat(sprintf("HANG-WSCLOSED %s (R learnt of the close)\n", format(Sys.time(), "%H:%M:%OS3")), file = stderr())
        eval(body(hang_original_closed))
    }, overwrite = TRUE)
    session_class$set("public", "close", function() {
        cat(sprintf("HANG-SERVER-CLOSE %s closed=%s; calls: %s\n", format(Sys.time(), "%H:%M:%OS3"), self$closed,
            paste(utils::tail(vapply(sys.calls(), function(call) substr(paste(deparse(call[[1L]]), collapse = ""), 1, 60),
                character(1)), 15), collapse = " <- ")), file = stderr())
        if (!self$closed) private$websocket$close()
    }, overwrite = TRUE)
    session_class$set("public", "unhandledError", function(e, close = TRUE) {
        cat(sprintf("HANG-UNHANDLED-ERROR %s close=%s: %s\n", format(Sys.time(), "%H:%M:%OS3"), close,
            conditionMessage(e)), file = stderr())
        eval(body(hang_original_unhandled))
    }, overwrite = TRUE)
})
stamp("send trace installed")
MultiScholaR:::runPackagedApplication(arguments)

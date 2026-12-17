# KIT-167 record twin with download diagnostics (coordinator ruling on item 3). Runs the harness's own
# `val-run.R record` unchanged, after replacing msrval's download function in this process by one that is
# identical (same handle: user agent, 3,600 s timeout) and also prints, per URL and attempt, the bytes
# received, the elapsed seconds, the HTTP status and any curl error. Inputs are not changed.
# Usage: Rscript record-twin.R record <evidence dir> <label>
# msrval is installed from this checkout exactly as val-run.R's step 1 does (same library folder)
val_lib <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib")
if (!requireNamespace("msrval", lib.loc = val_lib, quietly = TRUE)) {
    dir.create(val_lib, recursive = TRUE, showWarnings = FALSE)
    st <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", paste0("--library=", val_lib),
                  "docs/qa/workflow-execution/kit/kit-159/harness/msrval"), stdout = FALSE, stderr = FALSE)
    if (!identical(as.integer(st), 0L)) stop("msrval did not install", call. = FALSE)
}
.libPaths(c(val_lib, .libPaths()))
suppressMessages(loadNamespace("msrval"))
logged <- function(url, destfile) {
    t0 <- Sys.time()
    h <- curl::new_handle(useragent = "data-fetch/1.0", timeout = 3600)
    err <- NA_character_
    ok <- tryCatch({ curl::curl_download(url, destfile, handle = h, quiet = TRUE); TRUE },
                   error = function(e) { err <<- conditionMessage(e); FALSE })
    status <- tryCatch(curl::handle_data(h)$status_code, error = function(e) NA_integer_)
    size <- if (file.exists(destfile)) file.size(destfile) else NA_real_
    cat(sprintf("KIT167-DL %s | ok=%s | bytes=%s | seconds=%.1f | http=%s | error=%s\n", basename(url), ok,
                format(size, scientific = FALSE), as.numeric(difftime(Sys.time(), t0, units = "secs")), status,
                err), file = stderr())
    if (!ok) stop(err, call. = FALSE)
    invisible(destfile)
}
utils::assignInNamespace("valDownload", logged, "msrval")
source("docs/qa/workflow-execution/kit/kit-159/harness/val-run.R", echo = FALSE)

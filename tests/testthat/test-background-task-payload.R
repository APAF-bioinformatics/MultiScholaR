# The payload of a background task. On Windows, arguments without a key go through a file in the task's private folder
# (R 4.6.1 can die at start when its standard input is a pipe); arguments with a key stay on standard input.

payloadWait <- function(task, seconds = 60) {
    until <- Sys.time() + seconds
    while (task$is_alive() && Sys.time() < until) Sys.sleep(0.05)
    task$collect()
}
payloadCode <- "list(n = length(args$x), sum = sum(args$x), name = args$name)"
payloadArgs <- list(x = as.numeric(seq_len(5e5)), name = "Zoe")

test_that("the pipe is the default; the file route needs Windows and the caller's declaration", {
    expect_false(formals(backgroundTaskStart)$no_key)
    expect_identical(backgroundPayloadRoute(payloadArgs, os = "windows"), "pipe")
    expect_identical(backgroundPayloadRoute(payloadArgs, no_key = TRUE, os = "unix"), "pipe")
    expect_identical(backgroundPayloadRoute(payloadArgs, no_key = TRUE, os = "windows"), "file")
    expect_identical(backgroundPayloadRoute(list(), no_key = TRUE, os = "windows"), "file")
    expect_identical(backgroundPayloadRoute(list(database = "kegg", organism = NULL,
        options = list(keyType = "UNIPROT"), table = data.frame(id = factor("a"))), no_key = TRUE, os = "windows"), "file")
    task <- backgroundTaskStart("Sys.sleep(1); 1", payloadArgs, os = "windows")
    withr::defer(task$cleanup())
    expect_false(file.exists(file.path(task$dir, "payload.rds")))
    expect_identical(payloadWait(task)$value, 1)
})

test_that("a declared payload that visibly holds a key still goes to the pipe", {
    withKey <- list(
        list(api_key = "dummy-key-123"), list(apiKey = NULL), list(string_key = "x"), list(KEY = "x"),
        list(options = list(token = "x")), list(deep = list(list(STRING_API_KEY = "x"))),
        list(table = data.frame(password = "x")), list(url = "https://example.org/get?API_KEY=dummy"),
        list(c(secret = "x")), list(where = new.env()), list(run = function() NULL))
    for (args in withKey) expect_identical(backgroundPayloadRoute(args, no_key = TRUE, os = "windows"), "pipe")
    withr::local_envvar(STRING_API_KEY = "dummy-key-123")
    expect_identical(backgroundPayloadRoute(list(ranked = "x dummy-key-123"), no_key = TRUE, os = "windows"), "pipe")
})

test_that("both routes give the same result, and the payload file is gone once the child has read it", {
    piped <- backgroundTaskStart(payloadCode, payloadArgs)
    filed <- backgroundTaskStart(payloadCode, payloadArgs, no_key = TRUE, os = "windows")
    withr::defer({
        piped$cleanup()
        filed$cleanup()
    })
    result <- payloadWait(filed)
    expect_identical(result, payloadWait(piped))
    expect_identical(result$status, "ok")
    expect_identical(result$value$n, 500000L)
    expect_false(file.exists(file.path(filed$dir, "payload.rds")))
    expect_false(file.exists(file.path(piped$dir, "payload.rds")))
})

test_that("the payload file is gone after a failure and after cancel", {
    failed <- backgroundTaskStart("stop('boom')", list(), no_key = TRUE, os = "windows")
    withr::defer(failed$cleanup())
    expect_identical(payloadWait(failed)$status, "error")
    expect_false(file.exists(file.path(failed$dir, "payload.rds")))
    crashed <- backgroundTaskStart("quit(save = 'no', status = 3L)", list(), no_key = TRUE, os = "windows")
    withr::defer(crashed$cleanup())
    expect_identical(payloadWait(crashed)$status, "crashed")
    expect_false(file.exists(file.path(crashed$dir, "payload.rds")))
    cancelled <- backgroundTaskStart("Sys.sleep(120)", list(), no_key = TRUE, os = "windows")
    withr::defer(cancelled$cleanup())
    cancelled$cancel()
    expect_identical(cancelled$collect()$status, "cancelled")
    expect_false(file.exists(file.path(cancelled$dir, "payload.rds")))
})

test_that("a task with a key puts it in no file", {
    key <- "dummy-key-4f1c9a"
    args <- list(api_key = key)
    task <- backgroundTaskStart("Sys.sleep(1); nchar(args$api_key)", args, no_key = TRUE, os = "windows")
    withr::defer(task$cleanup())
    holdsKey <- function() any(vapply(list.files(task$dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), function(f) {
        length(grepRaw(key, readBin(f, "raw", file.size(f)), fixed = TRUE)) > 0L
    }, logical(1)))
    expect_false(holdsKey())
    result <- payloadWait(task)
    expect_identical(result$value, nchar(key))
    expect_false(holdsKey())
})

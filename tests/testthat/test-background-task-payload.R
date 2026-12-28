# The payload of a background task. On Windows, arguments without a key go through a file in the task's private folder
# (R 4.6.1 can die at start when its standard input is a pipe); arguments with a key stay on standard input.

payloadWait <- function(task, seconds = 60) {
    until <- Sys.time() + seconds
    while (task$is_alive() && Sys.time() < until) Sys.sleep(0.05)
    task$collect()
}
payloadCode <- "list(n = length(args$x), sum = sum(args$x), name = args$name)"
payloadArgs <- list(x = as.numeric(seq_len(5e5)), name = "Zoe")

test_that("the file route is taken on Windows only, and never for arguments that hold a key", {
    expect_identical(backgroundPayloadRoute(payloadArgs, "unix"), "pipe")
    expect_identical(backgroundPayloadRoute(payloadArgs, "windows"), "file")
    expect_identical(backgroundPayloadRoute(list(), "windows"), "file")
    expect_identical(backgroundPayloadRoute(list(database = "kegg", organism = NULL,
        options = list(keyType = "UNIPROT"), table = data.frame(id = factor("a"))), "windows"), "file")
    withKey <- list(
        list(api_key = "dummy-key-123"), list(apiKey = NULL), list(options = list(token = "x")),
        list(deep = list(list(STRING_API_KEY = "x"))), list(table = data.frame(password = "x")),
        list(url = "https://example.org/get?api_key=dummy"), list(c(secret = "x")),
        list(where = new.env()), list(run = function() NULL))
    for (args in withKey) expect_identical(backgroundPayloadRoute(args, "windows"), "pipe")
    withr::local_envvar(STRING_API_KEY = "dummy-key-123")
    expect_identical(backgroundPayloadRoute(list(ranked = "x dummy-key-123"), "windows"), "pipe")
})

test_that("both routes give the same result, and the payload file is gone once the child has read it", {
    piped <- backgroundTaskStart(payloadCode, payloadArgs, route = "pipe")
    filed <- backgroundTaskStart(payloadCode, payloadArgs, route = "file")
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
    failed <- backgroundTaskStart("stop('boom')", list(), route = "file")
    withr::defer(failed$cleanup())
    expect_identical(payloadWait(failed)$status, "error")
    expect_false(file.exists(file.path(failed$dir, "payload.rds")))
    crashed <- backgroundTaskStart("quit(save = 'no', status = 3L)", list(), route = "file")
    withr::defer(crashed$cleanup())
    expect_identical(payloadWait(crashed)$status, "crashed")
    expect_false(file.exists(file.path(crashed$dir, "payload.rds")))
    cancelled <- backgroundTaskStart("Sys.sleep(120)", list(), route = "file")
    withr::defer(cancelled$cleanup())
    cancelled$cancel()
    expect_identical(cancelled$collect()$status, "cancelled")
    expect_false(file.exists(file.path(cancelled$dir, "payload.rds")))
})

test_that("a task with a key puts it in no file", {
    key <- "dummy-key-4f1c9a"
    args <- list(api_key = key)
    task <- backgroundTaskStart("Sys.sleep(1); nchar(args$api_key)", args, route = backgroundPayloadRoute(args, "windows"))
    withr::defer(task$cleanup())
    holdsKey <- function() any(vapply(list.files(task$dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), function(f) {
        length(grepRaw(key, readBin(f, "raw", file.size(f)), fixed = TRUE)) > 0L
    }, logical(1)))
    expect_false(holdsKey())
    result <- payloadWait(task)
    expect_identical(result$value, nchar(key))
    expect_false(holdsKey())
})

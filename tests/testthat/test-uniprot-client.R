# KIT-433 Route A: the UniProt REST client (R/utils_uniprot_client.R). No live call: every request is answered by
# an httr2 double (`httr2::local_mocked_responses`) that behaves as rest.uniprot.org does for ID mapping jobs
# (submit, status, paged results with a `Link` header) and for searches, and that can be told to fail.

k433ErrorBody <- function() {
    as.character(jsonlite::toJSON(list(jobStatus = "ERROR", errors = list(list(code = 50L,
        message = paste0("503 Service Unavailable: \"<!DOCTYPE html PUBLIC \"-//W3C//DTD HTML 4.01//EN\">",
            "<html><head><title>ERROR: The requested URL could not be retrieved</title></head></html>\"")))),
        auto_unbox = TRUE))
}

k433Response <- function(service, status = 200L, body = NULL, headers = list()) {
    if (!is.null(service$release)) headers <- c(list(`X-UniProt-Release` = service$release), headers)
    httr2::response(status_code = status, url = "https://rest.uniprot.org/", method = "GET", headers = headers,
        body = if (is.null(body)) raw() else charToRaw(body))
}

k433Tsv <- function(table) {
    rows <- if (nrow(table)) do.call(paste, c(unname(as.list(table)), sep = "\t")) else character()
    paste0(paste(c(paste(names(table), collapse = "\t"), rows), collapse = "\n"), "\n")
}

#' One page of a table: `page_rows` rows from the cursor, with the `Link` header of the next page when there is one
k433Page <- function(service, table, path, query) {
    start <- if (is.null(query$cursor)) 1L else as.integer(query$cursor)
    end <- min(nrow(table), start + service$page_rows - 1L)
    rows <- if (nrow(table)) seq.int(start, end) else integer()
    headers <- list(`X-Total-Results` = as.character(nrow(table)))
    if (end < nrow(table)) {
        # as the service does: the next page's address repeats the request's own parameters, with the cursor
        query$cursor <- as.character(end + 1L)
        encoded <- vapply(query, function(value) utils::URLencode(as.character(value), reserved = TRUE), "")
        headers$Link <- sprintf("<https://rest.uniprot.org%s?%s>; rel=\"next\"", path,
            paste(sprintf("%s=%s", names(query), encoded), collapse = "&"))
    }
    k433Response(service, 200L, k433Tsv(table[rows, , drop = FALSE]), headers)
}

k433Answer <- function(service, req) {
    url <- httr2::url_parse(req$url)
    path <- url$path
    method <- if (!is.null(req$method)) req$method else if (!is.null(req$body)) "POST" else "GET"
    service$requests[[length(service$requests) + 1L]] <- list(method = method, path = path, query = url$query,
        options = req$options)
    seen <- if (is.null(service$seen[[path]])) 1L else service$seen[[path]] + 1L
    service$seen[[path]] <- seen
    fault <- service$fault(path, seen, method)
    if (inherits(fault, "condition")) stop(fault)
    if (!is.null(fault)) return(fault)
    if (method == "HEAD") return(k433Response(service))
    if (path == "/idmapping/run") {
        data <- req$body$data
        ids <- strsplit(utils::URLdecode(as.character(data$ids)), ",", fixed = TRUE)[[1L]]
        from <- utils::URLdecode(as.character(data$from))
        to <- utils::URLdecode(as.character(data$to))
        key <- paste(c(from, to, ids), collapse = " ")
        if (is.null(service$job_of[[key]])) service$job_of[[key]] <- paste0("job", length(service$job_of) + 1L)
        job <- service$job_of[[key]]
        service$jobs[[job]] <- list(ids = ids, from = from, to = to)
        service$submissions[[job]] <- if (is.null(service$submissions[[job]])) 1L else service$submissions[[job]] + 1L
        service$polls[[job]] <- 0L
        return(k433Response(service, 200L, sprintf("{\"jobId\":\"%s\"}", job)))
    }
    if (startsWith(path, "/idmapping/status/")) {
        job <- sub("^/idmapping/status/", "", path)
        service$polls[[job]] <- service$polls[[job]] + 1L
        state <- service$state(job, service$submissions[[job]], service$polls[[job]])
        if (state == "FINISHED") {
            return(k433Response(service, 303L, "{\"jobStatus\":\"FINISHED\"}",
                list(Location = paste0("https://rest.uniprot.org/idmapping/results/", job))))
        }
        if (state == "ERROR") return(k433Response(service, 400L, k433ErrorBody()))
        return(k433Response(service, 200L, sprintf("{\"jobStatus\":\"%s\"}", state)))
    }
    if (grepl("^/idmapping/([a-z]+/)?results/", path)) {
        job <- service$jobs[[sub("^.*/", "", path)]]
        plain <- startsWith(path, "/idmapping/results/")
        table <- (if (plain) service$mapping else service$entries)(job$ids, job$from, job$to)
        if (is.null(url$query$format)) {
            # the JSON form, as the client reads it: only the identifiers reported as not mapped matter
            return(k433Response(service, 200L, as.character(jsonlite::toJSON(list(results = list(),
                failedIds = as.list(service$failed(job$ids, table)), suggestedIds = service$suggested(job$ids, table)),
                auto_unbox = TRUE))))
        }
        return(k433Page(service, table, path, url$query))
    }
    if (grepl("^/[a-z]+/search$", path)) {
        return(k433Page(service, service$search(sub("^/([a-z]+)/search$", "\\1", path), url$query$query), path, url$query))
    }
    k433Response(service, 404L, "{\"messages\":[\"Resource not found\"]}")
}

#' Install the double for the calling test and return its state (requests, waits, jobs) and its switches
k433Service <- function(env = parent.frame()) {
    service <- new.env(parent = emptyenv())
    service$requests <- list()
    service$seen <- list()
    service$waits <- numeric()
    service$job_of <- list()
    service$jobs <- list()
    service$submissions <- list()
    service$polls <- list()
    service$release <- "2026_04"
    service$page_rows <- 500L
    service$fault <- function(path, seen, method) NULL
    service$state <- function(job, submission, poll) "FINISHED"
    service$mapping <- function(ids, from, to) {
        data.frame(From = ids, To = paste0("T_", ids), stringsAsFactors = FALSE)
    }
    # the pairs as entries of a data set (`/idmapping/<db>/results/`), and the identifiers reported as not mapped
    service$entries <- function(ids, from, to) service$mapping(ids, from, to)
    service$failed <- function(ids, table) setdiff(ids, table$From)
    # identifiers answered with a target of another data set (UniProt's `suggestedIds`): a list of from/to pairs
    service$suggested <- function(ids, table) list()
    service$search <- function(dataset, query) data.frame(Entry = character(), stringsAsFactors = FALSE)
    httr2::local_mocked_responses(function(req) k433Answer(service, req), env = env)
    service
}

k433Client <- function(service, ...) {
    record <- function(seconds) service$waits <- c(service$waits, seconds)
    uniprotClient(uniprotClientOptions(sleep = record, pace_seconds = 0, ...))
}

k433Paths <- function(service) vapply(service$requests, function(r) paste(r$method, r$path), "")

k433TransportError <- function() {
    rlang::error_cnd(c("httr2_failure", "httr2_error"), message = "Failed to perform HTTP request.",
        parent = simpleError("Could not resolve host: rest.uniprot.org"))
}

test_that("a mapping is one job: submitted, polled without following the redirect, read page by page", {
    service <- k433Service()
    service$page_rows <- 2L
    service$state <- function(job, submission, poll) c("NEW", "RUNNING", "FINISHED")[[min(poll, 3L)]]
    client <- k433Client(service)

    pairs <- uniprotMapIds(client, c("B2", "A1", "C3", "A1", "", NA), "UniProtKB_AC-ID", "UniRef90", db = "uniref",
        fields = "id")

    expect_identical(pairs, data.frame(from = c("A1", "B2", "C3"), to = c("T_A1", "T_B2", "T_C3"),
        stringsAsFactors = FALSE))
    expect_identical(k433Paths(service), c("POST /idmapping/run", rep("GET /idmapping/status/job1", 3L),
        rep("GET /idmapping/uniref/results/job1", 2L)))
    expect_identical(service$jobs$job1, list(ids = c("A1", "B2", "C3"), from = "UniProtKB_AC-ID", to = "UniRef90"))
    first_page <- service$requests[[5L]]$query
    expect_identical(first_page$format, "tsv")
    expect_identical(first_page$fields, "id")
    expect_identical(first_page$size, "500")
    expect_identical(service$requests[[6L]]$query$cursor, "3")
    for (request in service$requests) {
        expect_identical(request$options$useragent, "MultiScholaR")
        expect_equal(request$options$timeout_ms, 60000)
    }
    expect_false(service$requests[[2L]]$options$followlocation)
    expect_identical(client$release, "2026_04")
    expect_identical(client$job_submissions, 1L)
    expect_identical(client$total_mismatches, 0L)
    # the status is asked after 3 s, then after waits that grow by half
    expect_equal(service$waits, c(3, 4.5, 6.75))
})

test_that("the plain results address is used without a data set, and an empty identifier set asks nothing", {
    service <- k433Service()
    client <- k433Client(service)
    pairs <- uniprotMapIds(client, c("X1", "X2"), "UniParc", "UniProtKB")
    expect_identical(pairs$to, c("T_X1", "T_X2"))
    expect_identical(k433Paths(service)[[3L]], "GET /idmapping/results/job1")
    expect_null(service$requests[[3L]]$query$fields)

    before <- length(service$requests)
    expect_identical(nrow(uniprotMapIds(client, c(NA, ""), "UniParc", "UniProtKB")), 0L)
    expect_identical(length(service$requests), before)
})

test_that("identifiers are cut into jobs of the chunk size, and the documented job limit cannot be exceeded", {
    service <- k433Service()
    client <- k433Client(service, chunk_size = 3L)
    pairs <- uniprotMapIds(client, sprintf("ID%d", 7:1), "UniParc", "UniProtKB")
    expect_identical(pairs$from, sprintf("ID%d", 1:7))
    expect_identical(unname(lapply(service$jobs, function(job) job$ids)),
        list(c("ID1", "ID2", "ID3"), c("ID4", "ID5", "ID6"), "ID7"))
    expect_identical(UNIPROT_IDMAPPING_MAX_IDS, 100000L)
    expect_error(uniprotClientOptions(chunk_size = 100001L))
    expect_identical(uniprotClientOptions()$chunk_size, 5000L)
})

test_that("a 429 with Retry-After waits as long as it says, up to the cap", {
    service <- k433Service()
    service$search <- function(dataset, query) data.frame(Entry = "UPI1", stringsAsFactors = FALSE)
    service$fault <- function(path, seen, method) {
        if (seen == 1L) return(k433Response(service, 429L, headers = list(`Retry-After` = "7")))
        if (seen == 2L) return(k433Response(service, 503L, headers = list(`Retry-After` = "900")))
        NULL
    }
    client <- k433Client(service)
    found <- uniprotSearch(client, "uniparc", "\"WP_1\"", "upi")
    expect_identical(found$Entry, "UPI1")
    expect_identical(service$waits, c(7, 120))
    expect_identical(length(service$requests), 3L)
    expect_identical(client$retries, 2L)
    expect_identical(client$waited_seconds, 127)
})

test_that("500, 502, 503 and 504 are tried again with exponential backoff and jitter; 400 is not tried again", {
    service <- k433Service()
    statuses <- c(500L, 502L, 503L, 504L)
    service$fault <- function(path, seen, method) if (seen <= 4L) k433Response(service, statuses[[seen]]) else NULL
    client <- k433Client(service, backoff_seconds = c(1, 6))
    uniprotSearch(client, "uniref", "(uniparc:UPI1) AND (identity:0.9)", "id")
    expect_identical(length(service$requests), 5L)
    expect_identical(length(service$waits), 4L)
    ceilings <- c(2, 4, 6, 6)
    expect_true(all(service$waits >= ceilings / 2 & service$waits <= ceilings))

    limits <- c(5, 60)
    waits <- vapply(1:8, function(attempt) uniprotBackoffSeconds(attempt, limits), 0)
    expect_true(all(waits >= pmin(60, 5 * 2^(1:8)) / 2 & waits <= pmin(60, 5 * 2^(1:8))))

    refused <- k433Service()
    refused$fault <- function(path, seen, method) {
        k433Response(refused, 400L, "{\"messages\":[\"'nofield' is not a valid search field\"]}")
    }
    error <- expect_error(uniprotSearch(k433Client(refused), "uniref", "nofield:1", "id"),
        class = "uniprot_request_invalid")
    expect_identical(length(refused$requests), 1L)
    expect_identical(length(refused$waits), 0L)
    expect_identical(error$status, 400L)
    expect_match(conditionMessage(error), "not a valid search field", fixed = TRUE)
})

test_that("a service that stays unavailable is a classed refusal after the last attempt, with nothing returned", {
    service <- k433Service()
    service$fault <- function(path, seen, method) k433Response(service, 503L)
    client <- k433Client(service, max_tries = 4L)
    result <- NULL
    error <- expect_error(result <- uniprotSearch(client, "uniparc", "\"P12345\"", "upi"),
        class = "uniprot_service_unavailable")
    expect_null(result)
    expect_s3_class(error, "uniprot_client_refused")
    expect_identical(length(service$requests), 4L)
    expect_identical(length(service$waits), 3L)
    expect_identical(error$attempts, 4L)
    expect_identical(error$last, "HTTP status 503")
    expect_null(error$parent)
    expect_null(error$call)
    expect_no_match(conditionMessage(error), "P12345", fixed = TRUE)
    expect_no_match(conditionMessage(error), "rest.uniprot.org", fixed = TRUE)
})

test_that("a transport failure is tried again, and refused in the same class when it persists", {
    service <- k433Service()
    service$search <- function(dataset, query) data.frame(Entry = "UPI9", stringsAsFactors = FALSE)
    service$fault <- function(path, seen, method) if (seen <= 2L) k433TransportError() else NULL
    client <- k433Client(service)
    expect_identical(uniprotSearch(client, "uniparc", "\"WP_9\"", "upi")$Entry, "UPI9")
    expect_identical(length(service$requests), 3L)
    expect_identical(length(service$waits), 2L)

    down <- k433Service()
    down$fault <- function(path, seen, method) k433TransportError()
    error <- expect_error(uniprotSearch(k433Client(down, max_tries = 3L), "uniparc", "\"WP_9\"", "upi"),
        class = "uniprot_service_unavailable")
    expect_identical(error$last, "the connection failed")
    expect_identical(length(down$requests), 3L)
})

test_that("a job that ends in ERROR (UniProt's back end answered 503) is submitted again after a wait", {
    service <- k433Service()
    service$state <- function(job, submission, poll) if (submission < 3L) "ERROR" else "FINISHED"
    client <- k433Client(service, job_backoff_seconds = c(5, 60))
    pairs <- uniprotMapIds(client, c("P1", "P2"), "UniProtKB_AC-ID", "UniRef90")
    expect_identical(pairs$to, c("T_P1", "T_P2"))
    expect_identical(service$submissions$job1, 3L)
    expect_identical(client$job_submissions, 3L)
    expect_identical(client$job_errors, 2L)
    # per submission one status wait of 3 s; between submissions a backoff of 5 to 10 s, then 10 to 20 s
    expect_identical(length(service$waits), 5L)
    expect_identical(service$waits[c(1L, 3L, 5L)], c(3, 3, 3))
    expect_true(service$waits[[2L]] >= 5 && service$waits[[2L]] <= 10)
    expect_true(service$waits[[4L]] >= 10 && service$waits[[4L]] <= 20)
})

test_that("a job that fails at every submission is a classed refusal that names the error, not the error page", {
    service <- k433Service()
    service$state <- function(job, submission, poll) "ERROR"
    client <- k433Client(service, job_max_submissions = 3L)
    result <- NULL
    error <- expect_error(result <- uniprotMapIds(client, c("P1", "P2"), "UniProtKB_AC-ID", "UniRef90"),
        class = "uniprot_job_failed")
    expect_null(result)
    expect_s3_class(error, "uniprot_client_refused")
    expect_identical(service$submissions$job1, 3L)
    expect_identical(error$submissions, 3L)
    expect_identical(error$last, "job error 50, 503 Service Unavailable")
    expect_no_match(conditionMessage(error), "DOCTYPE", fixed = TRUE)
    expect_match(conditionMessage(error), "job error 50, 503 Service Unavailable, at each of 3 submissions", fixed = TRUE)
    expect_false(any(grepl("results", k433Paths(service), fixed = TRUE)))
})

test_that("a job that never finishes is refused when its time is up", {
    service <- k433Service()
    service$state <- function(job, submission, poll) "RUNNING"
    client <- k433Client(service, poll_seconds = c(3, 15), job_wait_seconds = 60)
    error <- expect_error(uniprotMapIds(client, "P1", "UniProtKB_AC-ID", "UniRef90"), class = "uniprot_job_timeout")
    expect_s3_class(error, "uniprot_client_refused")
    expect_identical(service$submissions$job1, 1L)
    # 3 + 4.5 + 6.75 + 10.125 + 15 + 15 = 54.375 s, and one more wait of 15 s reaches the 60 s allowed
    expect_equal(service$waits, c(3, 4.5, 6.75, 10.125, 15, 15, 15))
    expect_identical(sum(k433Paths(service) == "GET /idmapping/status/job1"), 7L)
})

test_that("a failed results page refuses the whole mapping: no partial table and nothing stored", {
    cache <- withr::local_tempdir()
    service <- k433Service()
    service$page_rows <- 2L
    service$fault <- function(path, seen, method) {
        if (grepl("results", path, fixed = TRUE) && seen >= 2L) k433Response(service, 503L) else NULL
    }
    client <- k433Client(service, cache_dir = cache, max_tries = 2L)
    result <- NULL
    expect_error(result <- uniprotMapIds(client, sprintf("P%d", 1:5), "UniProtKB_AC-ID", "UniRef90"),
        class = "uniprot_service_unavailable")
    expect_null(result)
    expect_identical(length(list.files(cache)), 0L)
})

test_that("answers are stored per identifier set and release: a rerun asks nothing, a new release asks again", {
    cache <- withr::local_tempdir()
    service <- k433Service()
    client <- k433Client(service, cache_dir = cache)
    first <- uniprotMapIds(client, c("P3", "P1", "P2"), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id")
    asked <- length(service$requests)
    expect_identical(k433Paths(service)[[1L]], "HEAD /configure/idmapping/fields")
    expect_identical(length(list.files(cache, pattern = "^uniprot-2026_04-[0-9a-f]{64}[.]rds$")), 1L)

    # the same set in another order, with a duplicate: no request at all
    again <- uniprotMapIds(client, c("P2", "P1", "P3", "P1"), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id")
    expect_identical(again, first)
    expect_identical(length(service$requests), asked)
    expect_identical(client$cache_hits, 1L)

    # a new session asks only for the release
    later <- k433Client(service, cache_dir = cache)
    expect_identical(uniprotMapIds(later, c("P1", "P2", "P3"), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id"),
        first)
    expect_identical(k433Paths(service)[-seq_len(asked)], "HEAD /configure/idmapping/fields")

    # another identifier set, another target or another release is another answer
    asked <- length(service$requests)
    uniprotMapIds(later, c("P1", "P2"), "UniProtKB_AC-ID", "UniRef90", db = "uniref", fields = "id")
    expect_gt(length(service$requests), asked)
    service$release <- "2026_05"
    service$mapping <- function(ids, from, to) data.frame(From = ids, To = paste0("N_", ids), stringsAsFactors = FALSE)
    newer <- k433Client(service, cache_dir = cache)
    expect_identical(uniprotMapIds(newer, c("P1", "P2", "P3"), "UniProtKB_AC-ID", "UniRef90", db = "uniref",
        fields = "id")$to, c("N_P1", "N_P2", "N_P3"))
    expect_identical(newer$release, "2026_05")
    expect_identical(length(list.files(cache, pattern = "^uniprot-2026_05-")), 1L)
})

test_that("a chunk that finished is kept when a later chunk fails, so the next run asks only for the rest", {
    cache <- withr::local_tempdir()
    service <- k433Service()
    service$state <- function(job, submission, poll) if (job == "job2") "ERROR" else "FINISHED"
    client <- k433Client(service, cache_dir = cache, chunk_size = 2L, job_max_submissions = 2L)
    expect_error(uniprotMapIds(client, sprintf("P%d", 1:4), "UniProtKB_AC-ID", "UniRef90"), class = "uniprot_job_failed")
    expect_identical(length(list.files(cache)), 1L)

    service$state <- function(job, submission, poll) "FINISHED"
    before <- length(service$requests)
    pairs <- uniprotMapIds(client, sprintf("P%d", 1:4), "UniProtKB_AC-ID", "UniRef90")
    expect_identical(pairs$from, sprintf("P%d", 1:4))
    expect_identical(k433Paths(service)[-seq_len(before)],
        c("POST /idmapping/run", "GET /idmapping/status/job2", "GET /idmapping/results/job2"))
    expect_identical(client$cache_hits, 1L)
})

test_that("replies that name two releases refuse the look-up", {
    service <- k433Service()
    service$fault <- function(path, seen, method) {
        if (startsWith(path, "/idmapping/status/")) service$release <- "2026_05"
        NULL
    }
    client <- k433Client(service)
    error <- expect_error(uniprotMapIds(client, "P1", "UniProtKB_AC-ID", "UniRef90"), class = "uniprot_release_changed")
    expect_s3_class(error, "uniprot_client_refused")
    expect_identical(error$releases, c("2026_04", "2026_05"))
})

test_that("a search is read to its last page through the Link header, and stored", {
    cache <- withr::local_tempdir()
    service <- k433Service()
    service$page_rows <- 2L
    queries <- character()
    service$search <- function(dataset, query) {
        queries <<- c(queries, paste(dataset, query))
        data.frame(`Cluster ID` = sprintf("UniRef90_C%d", 1:5), Size = as.character(1:5), check.names = FALSE,
            stringsAsFactors = FALSE)
    }
    client <- k433Client(service, cache_dir = cache)
    found <- uniprotSearch(client, "uniref", "(uniparc:UPI0000000001) AND (identity:0.9)", c("id", "count"))
    expect_identical(names(found), c("Cluster ID", "Size"))
    expect_identical(found[["Cluster ID"]], sprintf("UniRef90_C%d", 1:5))
    expect_identical(k433Paths(service), c("HEAD /configure/idmapping/fields", rep("GET /uniref/search", 3L)))
    expect_identical(unique(queries), "uniref (uniparc:UPI0000000001) AND (identity:0.9)")
    first_page <- service$requests[[2L]]$query
    expect_identical(first_page$fields, "id,count")
    expect_identical(first_page$format, "tsv")
    expect_identical(first_page$size, "500")
    expect_identical(vapply(service$requests[3:4], function(r) r$query$cursor, ""), c("3", "5"))
    expect_identical(client$total_mismatches, 0L)

    asked <- length(service$requests)
    expect_identical(uniprotSearch(client, "uniref", "(uniparc:UPI0000000001) AND (identity:0.9)", c("id", "count")), found)
    expect_identical(length(service$requests), asked)
})

test_that("the backoff does not touch the session's random number stream", {
    set.seed(433)
    expected <- stats::runif(3L)
    set.seed(433)
    uniprotBackoffSeconds(1L, c(1, 30))
    expect_identical(stats::runif(3L), expected)
})

test_that("identifiers UniProt reports as not mapped are accounted for: one job, read once more for that list", {
    service <- k433Service()
    service$mapping <- function(ids, from, to) data.frame(From = "P1", To = "T_P1", stringsAsFactors = FALSE)
    client <- k433Client(service)
    pairs <- uniprotMapIds(client, c("P1", "P2", "P3"), "UniProtKB_AC-ID", "UniRef90")
    expect_identical(pairs, data.frame(from = "P1", to = "T_P1", stringsAsFactors = FALSE))
    expect_identical(k433Paths(service), c("POST /idmapping/run", "GET /idmapping/status/job1",
        rep("GET /idmapping/results/job1", 2L)))
    expect_null(service$requests[[4L]]$query$format)
    expect_identical(service$requests[[4L]]$query$size, "1")
    expect_identical(client$incomplete_jobs, 0L)
})

test_that("a finished job that names no identifier at all is not used: the set is asked again in another order", {
    service <- k433Service()
    # as UniProt's fault does: the job of the first order ends FINISHED with no pair and no identifier reported
    service$mapping <- function(ids, from, to) {
        answered <- if (identical(ids[[1L]], "P1")) character() else setdiff(ids, "P3")
        data.frame(From = answered, To = sprintf("T_%s", answered), stringsAsFactors = FALSE)
    }
    service$failed <- function(ids, table) if (identical(ids[[1L]], "P1")) character() else setdiff(ids, table$From)
    client <- k433Client(service)
    pairs <- uniprotMapIds(client, c("P1", "P2", "P3"), "UniProtKB_AC-ID", "UniRef90")
    expect_identical(pairs, data.frame(from = c("P2", "P1"), to = c("T_P2", "T_P1"), stringsAsFactors = FALSE))
    expect_identical(unname(lapply(service$jobs, function(job) job$ids)),
        list(c("P1", "P2", "P3"), c("P2", "P3", "P1")))
    expect_identical(k433Paths(service), c("POST /idmapping/run", "GET /idmapping/status/job1",
        rep("GET /idmapping/results/job1", 2L), "POST /idmapping/run", "GET /idmapping/status/job2",
        rep("GET /idmapping/results/job2", 2L)))
    expect_identical(client$incomplete_jobs, 1L)
    # the status waits of the two jobs, and between them the wait before the set is asked again
    expect_identical(length(service$waits), 3L)
    expect_equal(service$waits[c(1L, 3L)], c(3, 3))
    expect_gte(service$waits[[2L]], 5)
    expect_lte(service$waits[[2L]], 10)
})

test_that("a job that never accounts for every identifier is a classed refusal, with nothing returned or stored", {
    cache <- withr::local_tempdir()
    service <- k433Service()
    service$mapping <- function(ids, from, to) data.frame(From = "P1", To = "T_P1", stringsAsFactors = FALSE)
    service$failed <- function(ids, table) "P2"
    client <- k433Client(service, cache_dir = cache, incomplete_max_tries = 4L)
    result <- NULL
    error <- expect_error(result <- uniprotMapIds(client, c("P1", "P2", "P3"), "UniProtKB_AC-ID", "UniRef90"),
        class = "uniprot_result_incomplete")
    expect_s3_class(error, "uniprot_client_refused")
    expect_null(result)
    # three identifiers have three orders, so the fourth try allowed is not made
    expect_identical(error$attempts, 3L)
    expect_identical(error$unaccounted, 1L)
    expect_identical(client$incomplete_jobs, 3L)
    expect_identical(length(service$jobs), 3L)
    expect_identical(length(list.files(cache)), 0L)
})

test_that("with a data set, an identifier whose entry is missing there is accounted for by the plain pairs", {
    service <- k433Service()
    service$mapping <- function(ids, from, to) {
        data.frame(From = c("P1", "P2"), To = c("T_P1", "T_P2"), stringsAsFactors = FALSE)
    }
    service$entries <- function(ids, from, to) data.frame(From = "P1", Entry = "E_P1", stringsAsFactors = FALSE)
    client <- k433Client(service)
    pairs <- uniprotMapIds(client, c("P1", "P2", "P3"), "RefSeq_Protein", "UniProtKB", db = "uniprotkb",
        fields = "accession")
    expect_identical(pairs, data.frame(from = "P1", to = "E_P1", stringsAsFactors = FALSE))
    expect_identical(k433Paths(service), c("POST /idmapping/run", "GET /idmapping/status/job1",
        "GET /idmapping/uniprotkb/results/job1", rep("GET /idmapping/results/job1", 2L)))
    expect_identical(length(service$jobs), 1L)
    expect_identical(client$incomplete_jobs, 0L)
})

test_that("an identifier UniProt answers with a suggestion (a target of another data set) is accounted for", {
    service <- k433Service()
    service$mapping <- function(ids, from, to) data.frame(From = "P1", To = "T_P1", stringsAsFactors = FALSE)
    service$failed <- function(ids, table) "P2"
    service$suggested <- function(ids, table) list(list(from = "P3", to = "UPI0000000003"))
    client <- k433Client(service)
    pairs <- uniprotMapIds(client, c("P1", "P2", "P3"), "RefSeq_Protein", "UniProtKB")
    # the suggestion is not a pair of the asked data set: it accounts for the identifier and is not returned
    expect_identical(pairs, data.frame(from = "P1", to = "T_P1", stringsAsFactors = FALSE))
    expect_identical(length(service$jobs), 1L)
    expect_identical(k433Paths(service), c("POST /idmapping/run", "GET /idmapping/status/job1",
        rep("GET /idmapping/results/job1", 2L)))
    expect_identical(client$incomplete_jobs, 0L)
})

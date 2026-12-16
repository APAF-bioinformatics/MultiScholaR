# ----------------------------------------------------------------------------
# KIT-433 Route A: a client for the UniProt REST API (ID mapping jobs and paged searches)
# ----------------------------------------------------------------------------
# Why it is built this way (the diagnosis is in the ticket): an ID mapping job is answered by a second service
# behind rest.uniprot.org, and that service can be unreachable for minutes to hours while every HTTP reply of
# rest.uniprot.org is still 200. A job therefore fails as `jobStatus: ERROR` in the status reply, not as an HTTP
# status, and it has to be submitted again after a wait. The same fault has a silent form: a job that ends
# `FINISHED` with no pair and no `failedIds` at all, although a job that was really answered names every identifier
# in a pair, in `failedIds` or in `suggestedIds` (run 49878403302: no pair for 2,607 and for 5,600 identifiers). UniProt keeps
# that answer under the request's hash and returns it for the same request, so such a job is asked again with the
# identifiers in another order (`uniprotMapChunk()`). The limits used are the documented ones
# (https://www.uniprot.org/help/id_mapping_prog, https://www.uniprot.org/help/api_queries, read 2026-12-17).

#' The most identifiers UniProt accepts in one ID mapping job (documented limit).
#' @noRd
UNIPROT_IDMAPPING_MAX_IDS <- 100000L

#' The page size of every paged request: the documented maximum, and the size UniProt recommends.
#' @noRd
UNIPROT_PAGE_SIZE <- 500L

#' The refusals of the UniProt client. DRAFT sentences: the owner sets the final wording.
#' @noRd
UNIPROT_CLIENT_REFUSALS <- list(
    uniprot_service_unavailable = "UniProt did not answer after repeated attempts, so nothing was looked up. Try again later.",
    uniprot_job_failed = paste("UniProt's identifier mapping service reported an error at every attempt, so nothing was",
        "looked up. Try again later."),
    uniprot_job_timeout = "UniProt's identifier mapping did not finish in the time allowed, so nothing was looked up. Try again later.",
    uniprot_result_incomplete = paste("UniProt's identifier mapping answered without accounting for every identifier, so",
        "nothing was looked up. Try again later."),
    uniprot_request_invalid = "UniProt did not accept the request, so nothing was looked up.",
    uniprot_response_invalid = "UniProt's answer could not be read, so nothing was looked up.",
    uniprot_release_changed = "UniProt changed its release during the look-up, so nothing was kept. Run it again."
)

#' Stop with a classed refusal of the UniProt client (child of `uniprot_client_refused`)
#'
#' The detail passes `redactUniprotDetail()` (no address query, no accession) and the condition carries no parent.
#' @param class A name of `UNIPROT_CLIENT_REFUSALS`.
#' @param detail A short detail, or NULL.
#' @param ... Further fields of the condition (attempts, the last status).
#' @noRd
uniprotRefuse <- function(class, detail = NULL, ...) {
    message <- UNIPROT_CLIENT_REFUSALS[[class]]
    if (length(detail) == 1L && !is.na(detail) && nzchar(detail)) {
        message <- paste0(message, " (", redactUniprotDetail(detail), ")")
    }
    stop(structure(
        class = c(class, "uniprot_client_refused", "error", "condition"),
        c(list(message = message, call = NULL), list(...))
    ))
}

#' The UniProt client's settings
#'
#' @param host The REST address.
#' @param user_agent The user agent: the package's name, no contact data.
#' @param timeout_seconds Time allowed for one HTTP request.
#' @param max_tries Attempts of one HTTP request (a transport failure or a status of `UNIPROT_TRANSIENT_STATUSES`
#'   is tried again).
#' @param backoff_seconds `c(base, cap)` of the wait between those attempts (see `uniprotBackoffSeconds()`).
#' @param retry_after_cap_seconds The longest `Retry-After` that is obeyed as sent; a longer one waits this long.
#' @param chunk_size Identifiers per ID mapping job, at most `UNIPROT_IDMAPPING_MAX_IDS`.
#' @param poll_seconds `c(first, cap)`: the first wait before a job's status is asked, growing by half each time up
#'   to the cap.
#' @param job_wait_seconds How long one submission of a job may stay unfinished.
#' @param job_max_submissions Submissions of one job (a job that ends in `ERROR` is submitted again).
#' @param job_backoff_seconds `c(base, cap)` of the wait before a job is submitted again.
#' @param incomplete_max_tries How often one set of identifiers is asked when the finished job does not account for
#'   every identifier (each time in another order, see `uniprotMapChunk()`).
#' @param pace_seconds Pause after every search, page and job (requests are sequential, never parallel).
#' @param cache_dir A folder for the answers, or NULL for no cache.
#' @param sleep The function that waits (tests pass a recorder).
#' @return A named list.
#' @noRd
uniprotClientOptions <- function(host = "https://rest.uniprot.org", user_agent = "MultiScholaR", timeout_seconds = 60,
    max_tries = 5L, backoff_seconds = c(1, 30), retry_after_cap_seconds = 120, chunk_size = 5000L,
    poll_seconds = c(3, 15), job_wait_seconds = 600, job_max_submissions = 8L, job_backoff_seconds = c(5, 60),
    incomplete_max_tries = 5L, pace_seconds = 0.5, cache_dir = NULL, sleep = Sys.sleep) {
    stopifnot(
        is.numeric(chunk_size), length(chunk_size) == 1L, chunk_size >= 1, chunk_size <= UNIPROT_IDMAPPING_MAX_IDS,
        is.numeric(max_tries), length(max_tries) == 1L, max_tries >= 1,
        is.numeric(job_max_submissions), length(job_max_submissions) == 1L, job_max_submissions >= 1,
        is.numeric(incomplete_max_tries), length(incomplete_max_tries) == 1L, incomplete_max_tries >= 1,
        is.numeric(backoff_seconds), length(backoff_seconds) == 2L,
        is.numeric(job_backoff_seconds), length(job_backoff_seconds) == 2L,
        is.numeric(poll_seconds), length(poll_seconds) == 2L, poll_seconds[[1L]] > 0,
        is.function(sleep)
    )
    list(host = host, user_agent = user_agent, timeout_seconds = timeout_seconds, max_tries = as.integer(max_tries),
        backoff_seconds = backoff_seconds, retry_after_cap_seconds = retry_after_cap_seconds,
        chunk_size = as.integer(chunk_size), poll_seconds = poll_seconds, job_wait_seconds = job_wait_seconds,
        job_max_submissions = as.integer(job_max_submissions), job_backoff_seconds = job_backoff_seconds,
        incomplete_max_tries = as.integer(incomplete_max_tries), pace_seconds = pace_seconds, cache_dir = cache_dir,
        sleep = sleep)
}

#' A UniProt client: its settings, the one release its replies named, and its counters
#' @param options `uniprotClientOptions()`.
#' @return An environment (`options`, `release`, and the counters `requests`, `retries`, `waited_seconds`,
#'   `job_submissions`, `job_errors`, `incomplete_jobs`, `cache_hits`, `total_mismatches`).
#' @noRd
uniprotClient <- function(options = uniprotClientOptions()) {
    client <- new.env(parent = emptyenv())
    client$options <- options
    client$release <- NA_character_
    client$requests <- 0L
    client$retries <- 0L
    client$waited_seconds <- 0
    client$job_submissions <- 0L
    client$job_errors <- 0L
    client$incomplete_jobs <- 0L
    client$cache_hits <- 0L
    client$total_mismatches <- 0L
    client
}

#' The wait before attempt `attempt + 1`: exponential with jitter
#'
#' Between half and the whole of `min(cap, base * 2^attempt)`. The jitter is read from the clock's microseconds, so
#' the session's random number stream (and with it every seeded analysis) is left untouched.
#' @param attempt The number of the attempt that just failed (1 for the first).
#' @param limits `c(base, cap)` in seconds.
#' @return Seconds.
#' @noRd
uniprotBackoffSeconds <- function(attempt, limits) {
    jitter <- ((as.numeric(Sys.time()) * 1e6) %% 1e3) / 1e3
    min(limits[[2L]], limits[[1L]] * 2^attempt) * (0.5 + 0.5 * jitter)
}

#' Wait, through the client's `sleep`
#' @param client A UniProt client.
#' @param seconds Seconds; nothing happens at zero or below.
#' @param counted Whether the wait is added to `waited_seconds` (retry waits are, pacing is not).
#' @noRd
uniprotWait <- function(client, seconds, counted = TRUE) {
    if (!is.numeric(seconds) || length(seconds) != 1L || is.na(seconds) || seconds <= 0) return(invisible(NULL))
    if (counted) client$waited_seconds <- client$waited_seconds + seconds
    client$options$sleep(seconds)
    invisible(NULL)
}

#' Note the release a reply names; refuse when two replies of one client name different releases
#' @param client A UniProt client.
#' @param response An httr2 response.
#' @noRd
uniprotNoteRelease <- function(client, response) {
    release <- httr2::resp_header(response, "X-UniProt-Release")
    if (is.null(release) || !nzchar(release)) return(invisible(NULL))
    if (is.na(client$release)) {
        client$release <- release
    } else if (!identical(client$release, release)) {
        uniprotRefuse("uniprot_release_changed", sprintf("release %s, then %s", client$release, release),
            releases = c(client$release, release))
    }
    invisible(NULL)
}

#' One HTTP exchange with UniProt, tried again on a transient failure
#'
#' A transport failure or a status of `UNIPROT_TRANSIENT_STATUSES` (429, 500, 502, 503, 504) is tried again, at most
#' `max_tries` attempts in all. The wait is the reply's `Retry-After` (up to `retry_after_cap_seconds`) or, without
#' one, `uniprotBackoffSeconds()`. Any other reply is returned as it is: the caller reads its status. The loop is
#' the client's own, not `httr2::req_retry()`: httr2 answers a mocked request before its retry loop, so a policy
#' set with `req_retry()` cannot be tested without live calls, and a job's `ERROR` needs the same loop anyway.
#' @param client A UniProt client.
#' @param request An httr2 request.
#' @param what A few words naming the request, for the refusal.
#' @return An httr2 response whose status is not transient; refuses `uniprot_service_unavailable` otherwise.
#' @noRd
uniprotPerform <- function(client, request, what) {
    options <- client$options
    request <- request |>
        httr2::req_user_agent(options$user_agent) |>
        httr2::req_timeout(options$timeout_seconds) |>
        httr2::req_error(is_error = function(response) FALSE)
    last <- "no answer"
    for (attempt in seq_len(options$max_tries)) {
        client$requests <- client$requests + 1L
        response <- tryCatch(httr2::req_perform(request), httr2_failure = function(e) e)
        if (inherits(response, "httr2_failure")) {
            last <- "the connection failed"
            wait <- uniprotBackoffSeconds(attempt, options$backoff_seconds)
        } else {
            uniprotNoteRelease(client, response)
            status <- httr2::resp_status(response)
            if (!(status %in% UNIPROT_TRANSIENT_STATUSES)) return(response)
            last <- sprintf("HTTP status %d", status)
            after <- suppressWarnings(as.numeric(httr2::resp_retry_after(response)))
            wait <- if (length(after) == 1L && !is.na(after) && after >= 0) {
                min(after, options$retry_after_cap_seconds)
            } else {
                uniprotBackoffSeconds(attempt, options$backoff_seconds)
            }
        }
        if (attempt < options$max_tries) {
            client$retries <- client$retries + 1L
            uniprotWait(client, wait)
        }
    }
    uniprotRefuse("uniprot_service_unavailable", sprintf("%s: %s at each of %d attempts", what, last, options$max_tries),
        attempts = options$max_tries, last = last)
}

#' A reply's body as text ("" when it has none)
#' @noRd
uniprotBodyText <- function(response) {
    if (!httr2::resp_has_body(response)) return("")
    httr2::resp_body_string(response, encoding = "UTF-8")
}

#' A reply's JSON body as a list, or NULL when the body is not JSON (the caller then refuses on what is missing)
#' @noRd
uniprotJson <- function(response) {
    text <- uniprotBodyText(response)
    if (!nzchar(trimws(text)) || !jsonlite::validate(text)) return(NULL)
    jsonlite::fromJSON(text, simplifyVector = FALSE)
}

#' Refuse a reply that is neither transient nor 200: the status and UniProt's own `messages`
#' @noRd
uniprotRefuseStatus <- function(response, what) {
    messages <- unlist(uniprotJson(response)$messages, use.names = FALSE)
    status <- httr2::resp_status(response)
    uniprotRefuse("uniprot_request_invalid",
        sprintf("%s: HTTP status %d %s", what, status, substr(paste(messages, collapse = "; "), 1L, 200L)),
        status = status)
}

#' A paged TSV answer, read to its last page
#'
#' The next page is the address in the reply's `Link` header (`rel="next"`), as UniProt documents; the last page
#' has none. A page that is not 200 refuses, so a table is whole or absent. `X-Total-Results` is compared with the
#' rows read and a difference is counted in `total_mismatches` (reported, not refused: its meaning for mapping
#' results is not documented).
#' @param client A UniProt client.
#' @param request The httr2 request of the first page.
#' @param what A few words naming the request.
#' @return A data frame of character columns, named as the TSV's header.
#' @noRd
uniprotPagedTsv <- function(client, request, what) {
    pages <- list()
    total <- NA_integer_
    repeat {
        response <- uniprotPerform(client, request, what)
        if (httr2::resp_status(response) != 200L) uniprotRefuseStatus(response, what)
        text <- uniprotBodyText(response)
        if (!nzchar(trimws(text))) uniprotRefuse("uniprot_response_invalid", sprintf("%s: an empty page", what))
        pages[[length(pages) + 1L]] <- utils::read.delim(text = text, header = TRUE, sep = "\t", quote = "",
            colClasses = "character", check.names = FALSE, na.strings = character(0), stringsAsFactors = FALSE)
        total <- suppressWarnings(as.integer(httr2::resp_header(response, "X-Total-Results") %||% NA_character_))
        uniprotWait(client, client$options$pace_seconds, counted = FALSE)
        following <- httr2::resp_link_url(response, "next")
        if (is.null(following)) break
        request <- httr2::request(following)
    }
    if (length(unique(lapply(pages, names))) != 1L) {
        uniprotRefuse("uniprot_response_invalid", sprintf("%s: the pages have different columns", what))
    }
    table <- do.call(rbind, pages)
    rownames(table) <- NULL
    if (length(total) == 1L && !is.na(total) && nrow(table) != total) {
        client$total_mismatches <- client$total_mismatches + 1L
    }
    table
}

# --- The cache: one file per request and release ---

#' The release the client works with: the one its replies named, asked for once when no reply has come yet
#' @noRd
uniprotRelease <- function(client) {
    if (is.na(client$release)) {
        request <- httr2::request(paste0(client$options$host, "/configure/idmapping/fields")) |>
            httr2::req_method("HEAD")
        uniprotPerform(client, request, "release")
        if (is.na(client$release)) {
            uniprotRefuse("uniprot_response_invalid", "the reply did not name its release")
        }
    }
    client$release
}

#' The cache file of a request under the current release, or NULL without a cache folder
#'
#' The key is the SHA-256 of the release and the request's parts (for a mapping: source, target, result fields,
#' taxon and the sorted identifiers), so another release or another identifier set is another file.
#' @noRd
uniprotCacheFile <- function(client, request) {
    if (is.null(client$options$cache_dir)) return(NULL)
    release <- uniprotRelease(client)
    parts <- vapply(request, function(part) paste(as.character(part), collapse = ","), "")
    key <- digest::digest(paste(c(release, parts), collapse = "\n"), algo = "sha256", serialize = FALSE)
    file.path(client$options$cache_dir, sprintf("uniprot-%s-%s.rds", release, key))
}

#' The stored answer of a request, or NULL (no cache, no file, an unreadable file, or another request or release)
#' @noRd
uniprotCacheRead <- function(client, request) {
    file <- uniprotCacheFile(client, request)
    if (is.null(file) || !file.exists(file)) return(NULL)
    stored <- tryCatch(readRDS(file), error = function(e) NULL)
    if (!is.list(stored) || !identical(stored$release, client$release) || !identical(stored$request, request) ||
        !is.data.frame(stored$table)) {
        return(NULL)
    }
    client$cache_hits <- client$cache_hits + 1L
    stored$table
}

#' Store a complete answer (written beside its place, then renamed: a reader never sees half a file)
#' @noRd
uniprotCacheWrite <- function(client, request, table) {
    file <- uniprotCacheFile(client, request)
    if (is.null(file)) return(invisible(NULL))
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    temporary <- sprintf("%s.%d.tmp", file, Sys.getpid())
    saveRDS(list(release = client$release, request = request, table = table), temporary)
    file.rename(temporary, file)
    invisible(NULL)
}

# --- ID mapping jobs ---

#' The short text of a failed job: the error's code and the start of its message
#'
#' The message of UniProt's code 50 carries the whole error page of the service behind it; only its first words
#' are kept.
#' @noRd
uniprotJobError <- function(body) {
    error <- if (length(body$errors)) body$errors[[1L]] else list()
    message <- as.character(error$message %||% "no message")
    message <- sub("[: ]+$", "", substr(sub("[<\"].*$", "", message), 1L, 120L))
    sprintf("job error %s, %s", as.character(error$code %||% "without code"), message)
}

#' Wait for a submitted job: `list(finished = TRUE)`, or `list(finished = FALSE, detail)` for a job that ended in ERROR
#'
#' The status is asked after `poll_seconds[1]`, then after waits growing by half up to `poll_seconds[2]`, for at
#' most `job_wait_seconds`; the redirect of a finished job is not followed (it would download the first page of
#' full entries). A job still unfinished then refuses `uniprot_job_timeout`: submitting a running job again does
#' not restart it.
#' @noRd
uniprotIdMappingWait <- function(client, job, what) {
    options <- client$options
    request <- httr2::request(paste0(options$host, "/idmapping/status/", job)) |>
        httr2::req_options(followlocation = FALSE)
    waited <- 0
    interval <- options$poll_seconds[[1L]]
    while (waited < options$job_wait_seconds) {
        uniprotWait(client, interval, counted = FALSE)
        waited <- waited + interval
        interval <- min(interval * 1.5, options$poll_seconds[[2L]])
        response <- uniprotPerform(client, request, what)
        status <- httr2::resp_status(response)
        body <- uniprotJson(response)
        state <- body$jobStatus
        if (status == 303L || identical(state, "FINISHED") || !is.null(body$results) || !is.null(body$failedIds)) {
            return(list(finished = TRUE))
        }
        if (identical(state, "ERROR")) return(list(finished = FALSE, detail = uniprotJobError(body)))
        if (!(identical(state, "NEW") || identical(state, "RUNNING"))) {
            uniprotRefuse("uniprot_response_invalid", sprintf("%s: a status reply (HTTP %d) without a job status", what, status))
        }
    }
    uniprotRefuse("uniprot_job_timeout", sprintf("%s: not finished after %d seconds", what, round(options$job_wait_seconds)))
}

#' Run one ID mapping job to the end and return its id
#'
#' `POST /idmapping/run`, then `uniprotIdMappingWait()`. A job that ends in `ERROR` (UniProt's own back end did not
#' answer) is submitted again after `uniprotBackoffSeconds(submission, job_backoff_seconds)`: UniProt runs a failed
#' job again when the same request arrives, and gives the stored result of a finished one. After
#' `job_max_submissions` it refuses `uniprot_job_failed`.
#' @param client A UniProt client.
#' @param ids Identifiers of one job.
#' @param from,to UniProt's database names.
#' @param tax_id A taxon for the pairs that take one, or NULL.
#' @return The job id.
#' @noRd
uniprotIdMappingJob <- function(client, ids, from, to, tax_id = NULL) {
    options <- client$options
    what <- sprintf("identifier mapping %s to %s", from, to)
    form <- list(ids = paste(ids, collapse = ","), from = from, to = to)
    if (!is.null(tax_id)) form$taxId <- as.character(tax_id)
    request <- do.call(httr2::req_body_form, c(list(httr2::request(paste0(options$host, "/idmapping/run"))), form))
    last <- "no answer"
    for (submission in seq_len(options$job_max_submissions)) {
        client$job_submissions <- client$job_submissions + 1L
        response <- uniprotPerform(client, request, what)
        if (httr2::resp_status(response) != 200L) uniprotRefuseStatus(response, what)
        job <- uniprotJson(response)$jobId
        if (!is.character(job) || length(job) != 1L || !grepl("^[A-Za-z0-9_-]+$", job)) {
            uniprotRefuse("uniprot_response_invalid", sprintf("%s: the reply named no job", what))
        }
        outcome <- uniprotIdMappingWait(client, job, what)
        if (outcome$finished) return(job)
        last <- outcome$detail
        client$job_errors <- client$job_errors + 1L
        if (submission < options$job_max_submissions) {
            uniprotWait(client, uniprotBackoffSeconds(submission, options$job_backoff_seconds))
        }
    }
    uniprotRefuse("uniprot_job_failed",
        sprintf("%s: %s, at each of %d submissions", what, last, options$job_max_submissions),
        submissions = options$job_max_submissions, last = last)
}

#' The identifiers a finished job accounts for without a pair
#'
#' `failedIds` of its JSON results (not mapped), and the `from` of each `suggestedIds` entry: an identifier whose
#' target belongs to another data set than the one asked (for RefSeq_Protein to UniProtKB, a protein that is in
#' UniParc only). Both lists are written whole beside the results, whatever the page size.
#' @noRd
uniprotIdMappingFailed <- function(client, job, what) {
    request <- httr2::request(paste0(client$options$host, "/idmapping/results/", job)) |>
        httr2::req_url_query(size = 1L)
    response <- uniprotPerform(client, request, what)
    if (httr2::resp_status(response) != 200L) uniprotRefuseStatus(response, what)
    body <- uniprotJson(response)
    if (!is.list(body) || is.null(body$results)) {
        uniprotRefuse("uniprot_response_invalid", sprintf("%s: results without a result list", what))
    }
    uniprotWait(client, client$options$pace_seconds, counted = FALSE)
    suggested <- vapply(body$suggestedIds, function(entry) {
        value <- if (is.list(entry)) entry$from else entry
        if (length(value)) as.character(value)[[1L]] else NA_character_
    }, "")
    c(as.character(unlist(body$failedIds, use.names = FALSE)), suggested[!is.na(suggested)])
}

#' The pairs of one set of identifiers, from a job that accounts for every one of them
#'
#' A job that was really answered names each identifier in a pair, in `failedIds` or in `suggestedIds`. When the
#' pairs do not cover the set, those lists are read (and, with `db`, the plain pairs: an entry missing from the data
#' set drops a pair there). A job that leaves identifiers unaccounted for is not used at all, and the set is asked again after a
#' wait with its identifiers rotated by one more place: UniProt returns the stored answer of a finished job for
#' the same request, and the order is part of the request. After `incomplete_max_tries`, or when no other order
#' is left, it refuses `uniprot_result_incomplete`.
#' @param client A UniProt client.
#' @param ids The identifiers of one chunk.
#' @param from,to,db,fields,tax_id As `uniprotMapIds()`.
#' @param what A few words naming the request.
#' @return A data frame `from`, `to`.
#' @noRd
uniprotMapChunk <- function(client, ids, from, to, db, fields, tax_id, what) {
    options <- client$options
    tries <- min(options$incomplete_max_tries, length(ids))
    missing <- length(ids)
    for (attempt in seq_len(tries)) {
        asked <- if (attempt == 1L) ids else c(ids[-seq_len(attempt - 1L)], ids[seq_len(attempt - 1L)])
        job <- uniprotIdMappingJob(client, asked, from, to, tax_id)
        plain <- paste0(options$host, "/idmapping/results/", job)
        address <- if (is.null(db)) plain else paste0(options$host, "/idmapping/", db, "/results/", job)
        results <- httr2::request(address) |>
            httr2::req_url_query(format = "tsv", fields = fields, size = UNIPROT_PAGE_SIZE)
        table <- uniprotPagedTsv(client, results, what)
        if (ncol(table) < 2L) uniprotRefuse("uniprot_response_invalid", sprintf("%s: results without two columns", what))
        pairs <- data.frame(from = table[[1L]], to = table[[2L]], stringsAsFactors = FALSE)
        accounted <- pairs$from
        if (!all(toupper(ids) %in% toupper(accounted))) {
            accounted <- c(accounted, uniprotIdMappingFailed(client, job, what))
            if (!is.null(db)) {
                plain_pairs <- uniprotPagedTsv(client, httr2::request(plain) |>
                    httr2::req_url_query(format = "tsv", size = UNIPROT_PAGE_SIZE), what)
                accounted <- c(accounted, plain_pairs[[1L]])
            }
        }
        missing <- sum(!(toupper(ids) %in% toupper(accounted)))
        if (missing == 0L) return(pairs)
        client$incomplete_jobs <- client$incomplete_jobs + 1L
        if (attempt < tries) uniprotWait(client, uniprotBackoffSeconds(attempt, options$job_backoff_seconds))
    }
    uniprotRefuse("uniprot_result_incomplete",
        sprintf("%s: %d of %d identifiers neither mapped nor reported as not mapped, at each of %d attempts", what,
            missing, length(ids), tries),
        attempts = tries, unaccounted = missing)
}

#' Map identifiers through UniProt's ID mapping
#'
#' The identifiers are de-duplicated and sorted (C order), cut into jobs of `chunk_size`, and each job's pairs are
#' read from the paged results (`/idmapping/results/<job>`, or `/idmapping/<db>/results/<job>` with `fields`: the
#' pairs as UniProt's own entries carry them). A job must account for every identifier (`uniprotMapChunk()`). A
#' chunk answered before under the same release is read from the cache; a finished chunk is stored at once, so a
#' later failure loses only the chunks not yet done. Any failure refuses: the result is every pair or nothing.
#' @param client A UniProt client.
#' @param ids Identifiers.
#' @param from,to UniProt's database names (`https://rest.uniprot.org/configure/idmapping/fields`).
#' @param db NULL, or `uniprotkb`, `uniref` or `uniparc` for the results as entries of that data set.
#' @param fields With `db`: the one return field that holds the target identifier.
#' @param tax_id A taxon for the pairs that take one, or NULL.
#' @return A data frame `from`, `to`: one row per mapped pair; an identifier without a target has no row.
#' @noRd
uniprotMapIds <- function(client, ids, from, to, db = NULL, fields = NULL, tax_id = NULL) {
    stopifnot(is.character(from), length(from) == 1L, is.character(to), length(to) == 1L)
    ids <- as.character(ids)
    ids <- sort(unique(ids[!is.na(ids) & nzchar(ids)]), method = "radix")
    if (!length(ids)) return(data.frame(from = character(), to = character(), stringsAsFactors = FALSE))
    what <- sprintf("identifier mapping %s to %s", from, to)
    chunks <- split(ids, ceiling(seq_along(ids) / client$options$chunk_size))
    parts <- lapply(chunks, function(chunk) {
        request <- list(kind = "idmapping", from = from, to = to, db = db, fields = fields, tax_id = tax_id, ids = chunk)
        stored <- uniprotCacheRead(client, request)
        if (!is.null(stored)) return(stored)
        pairs <- uniprotMapChunk(client, chunk, from, to, db, fields, tax_id, what)
        uniprotCacheWrite(client, request, pairs)
        pairs
    })
    pairs <- unique(do.call(rbind, unname(parts)))
    rownames(pairs) <- NULL
    pairs
}

#' One search of a UniProt data set, every page of it
#'
#' For look-ups that ID mapping does not offer. Sequential and paced; stored in the cache like a mapping.
#' @param client A UniProt client.
#' @param dataset `uniprotkb`, `uniref` or `uniparc`.
#' @param query The query string.
#' @param fields The return fields.
#' @return A data frame of character columns, one row per entry found.
#' @noRd
uniprotSearch <- function(client, dataset, query, fields) {
    stopifnot(is.character(dataset), length(dataset) == 1L, is.character(query), length(query) == 1L,
        is.character(fields), length(fields) >= 1L)
    request <- list(kind = "search", dataset = dataset, query = query, fields = fields)
    stored <- uniprotCacheRead(client, request)
    if (!is.null(stored)) return(stored)
    search <- httr2::request(paste0(client$options$host, "/", dataset, "/search")) |>
        httr2::req_url_query(query = query, format = "tsv", fields = paste(fields, collapse = ","),
            size = UNIPROT_PAGE_SIZE)
    table <- uniprotPagedTsv(client, search, sprintf("%s search", dataset))
    uniprotCacheWrite(client, request, table)
    table
}
